from __future__ import annotations

import argparse
import json
import time
import urllib.error
import urllib.request
from pathlib import Path

import pandas as pd

FAVOR_API = "https://api.genohub.org/v1/variants/{chrom}-{pos}-{a0}-{a1}"
USER_AGENT = "Mozilla/5.0 (X11; Linux x86_64) cellink_reproducibility/xcl1_xcl2_favor_annotation.py"

TARGET_VARIANTS = {
    "cs1_anchor": "1:168544200:A:G",
    "cs3_top_pick": "1:168543115:A:G",
    "cs3_tied_1": "1:168539807:A:G",
    "cs3_tied_2": "1:168541324:A:G",
    "cs3_tied_3": "1:168541967:C:G",
    "cs3_nontied_1": "1:168544315:G:T",
    "cs3_nontied_2": "1:168545576:C:T",
    "cs3_nontied_3": "1:168548146:A:G",
    "cs3_nontied_4": "1:168548667:A:G",
    "cs3_nontied_5": "1:168559668:C:G",
}

# FAVOR fields worth surfacing directly (the API returns ~80 columns; most are not relevant here)
KEEP_FIELDS = [
    "rsid", "genecode_comprehensive_category", "genecode_comprehensive_info", "min_dist_tss",
    "min_dist_tse", "cage_promoter", "cage_enhancer", "genehancer", "super_enhancer",
    "linsight", "fathmm_xf", "gerp_s", "priphylop", "verphylop",
    "encodeh3k4me1_sum", "encodeh3k4me3_sum", "encodeh3k27ac_sum", "encode_dnase_sum",
    "remap_overlap_tf", "bravo_af",
]


def fetch_favor(chrom: str, pos: str, a0: str, a1: str, timeout: float = 30.0, retries: int = 5) -> dict | None:
    url = FAVOR_API.format(chrom=chrom, pos=pos, a0=a0, a1=a1)
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.load(resp)
        except urllib.error.HTTPError as exc:
            # wrong orientation gives 404
            if exc.code == 404:
                return None
            last = exc
        except (urllib.error.URLError, TimeoutError, ConnectionError) as exc:
            last = exc
        time.sleep(2 ** attempt)
    raise RuntimeError(f"FAVOR API unreachable for {url} after {retries} attempts") from last


def fetch_favor_either_orientation(variant_id: str) -> dict:
    chrom, pos, a0, a1 = variant_id.split(":")
    for x, y in [(a0, a1), (a1, a0)]:
        result = fetch_favor(chrom, pos, x, y)
        if result is not None:
            result["_queried_orientation"] = f"{x}-{y}"
            return result
    return {"_queried_orientation": None, "_error": "no orientation returned a real FAVOR record"}


def main() -> int:
    """Uses FAVOR's lightweight per-variant REST API (https://api.genohub.org) instead of cellink.tl.run_favor's ~33GB-per-chromosome bulk database, since a0/a1 ordering doesn't reliably match GRCh38 ref/alt (same issue as xcl1_xcl2_gtex_opentargets_crossref.py, so both orderings are tried) and the API 403s a bare urllib request without a browser-like User-Agent header (set explicitly below)."""
    p = argparse.ArgumentParser()
    p.add_argument("--out", default=str(
        Path(__file__).resolve().parents[3] / "results" / "finemap" / "_supplementary"
        / "xcl1_xcl2_favor_annotation.csv"))
    p.add_argument("--delay-s", type=float, default=0.3)
    args = p.parse_args()

    rows = []
    for label, vid in TARGET_VARIANTS.items():
        record = fetch_favor_either_orientation(vid)
        row = {"label": label, "variant_id": vid}
        row.update({f: record.get(f) for f in KEEP_FIELDS})
        row["_queried_orientation"] = record.get("_queried_orientation")
        row["_error"] = record.get("_error")
        rows.append(row)
        print(f"[favor] {label} ({vid}): orientation={row['_queried_orientation']} "
              f"super_enhancer={row.get('super_enhancer')} genehancer={row.get('genehancer')} "
              f"cage_enhancer={row.get('cage_enhancer')} cage_promoter={row.get('cage_promoter')}")
        time.sleep(args.delay_s)

    out = pd.DataFrame(rows)
    n_ok = out["_error"].isna().sum()
    print(f"\n[favor] {n_ok}/{len(out)} variants returned a real FAVOR record")

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out, index=False)
    print(f"[favor] wrote {args.out}")

    print("\n=== real regulatory-annotation summary ===")
    for _, r in out.iterrows():
        hits = [name for name, val in [("super_enhancer", r.get("super_enhancer")),
                                        ("genehancer", r.get("genehancer")),
                                        ("cage_enhancer", r.get("cage_enhancer")),
                                        ("cage_promoter", r.get("cage_promoter")),
                                        ("remap_overlap_tf", r.get("remap_overlap_tf"))]
                if pd.notna(val)]
        print(f"  {r['label']} ({r['variant_id']}): {', '.join(hits) if hits else 'no FAVOR regulatory-element hit'} "
              f"| LINSIGHT={r.get('linsight')} FATHMM-XF={r.get('fathmm_xf')} GERP={r.get('gerp_s')}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
