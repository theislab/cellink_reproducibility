#!/usr/bin/env python
from __future__ import annotations

import argparse
import shutil
import sys
import time
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from gwas_traits import DISEASE_TRAITS  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]


def copy_fallback(fallback_dir, dest: Path) -> bool:
    src = Path(fallback_dir) / dest.name if fallback_dir else None
    if src is None or not src.is_file():
        return False
    tmp = dest.with_name(dest.name + ".fallback.part")
    shutil.copyfile(src, tmp)
    tmp.rename(dest)
    print(f"[fallback] {dest.name}: GWAS Catalog refused the download; copied {src}", flush=True)
    return True


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--out", default=str(ROOT / "results" / "gwas_enrichment" / "disease_sumstats"))
    p.add_argument("--traits", nargs="*", default=None, help="restrict to these traits (default: all)")
    p.add_argument("--attempts", type=int, default=4)
    p.add_argument("--fallback-dir", default=None,
                   help="local copies, used when the GWAS Catalog refuses a download")
    args = p.parse_args()

    from cellink.resources import get_gwas_catalog_study_summary_stats

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    traits = {t: a for t, a in DISEASE_TRAITS["ukb"].items() if not args.traits or t in args.traits}
    print(f"[download] {len(traits)} traits -> {out_dir}", flush=True)

    ok, failed, fallback = [], [], []
    for trait, accession in traits.items():
        dest = out_dir / f"{trait}.{accession}.tsv.gz"
        for attempt in range(1, args.attempts + 1):
            try:
                path = get_gwas_catalog_study_summary_stats(accession, dest=dest, return_path=True, genome_build="GRCh38")
                print(f"[ok] {trait} ({accession}) -> {path} ({Path(path).stat().st_size / 1e6:.1f} MB)", flush=True)
                ok.append(trait)
                break
            except Exception as e:  # noqa: BLE001
                print(f"[retry {attempt}/{args.attempts}] {trait} ({accession}): {e}", flush=True)
                if attempt == args.attempts:
                    traceback.print_exc()
                    if copy_fallback(args.fallback_dir, dest):
                        fallback.append(trait)
                    else:
                        failed.append(trait)
                else:
                    time.sleep(60 * attempt)

    print(f"[summary] ok={len(ok)} fallback={len(fallback)} {fallback} failed={len(failed)} / {len(traits)} {failed}",
          flush=True)
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
