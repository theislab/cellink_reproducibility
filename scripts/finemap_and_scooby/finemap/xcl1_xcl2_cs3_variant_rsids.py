from __future__ import annotations

import argparse
import time
from pathlib import Path

import pandas as pd
import requests

CS3_VARIANTS = [
    "1:168539807:A:G",
    "1:168541324:A:G",
    "1:168541967:C:G",
    "1:168543115:A:G",
    "1:168544315:G:T",
    "1:168545576:C:T",
    "1:168548146:A:G",
    "1:168548667:A:G",
    "1:168559668:C:G",
]


def pick_rsid(hits: list[dict], pos: int, ref: str, alt: str) -> str | None:
    rs = [h for h in hits if h.get("id", "").startswith("rs")]
    # same position and alleles first
    exact = [h for h in rs if h.get("start") == pos and h.get("end") == pos + len(ref) - 1
             and {ref, alt} <= set(h.get("alleles", []))]
    same_start = [h for h in rs if h.get("start") == pos]
    best = exact or same_start or rs
    return best[0]["id"] if best else None


def fetch_rsid(variant_id: str, retries: int = 5) -> str | None:
    chrom, pos, ref, alt = variant_id.split(":")
    url = f"https://rest.ensembl.org/overlap/region/human/{chrom}:{pos}-{pos}"
    last_exc = None
    for attempt in range(retries):
        try:
            r = requests.get(url, params={"feature": "variation", "content-type": "application/json"}, timeout=30)
            r.raise_for_status()
            return pick_rsid(r.json(), int(pos), ref, alt)
        except requests.exceptions.RequestException as exc:
            last_exc = exc
            time.sleep(2 ** attempt)
    raise RuntimeError(f"Ensembl REST API unreachable for {variant_id} after {retries} attempts") from last_exc


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--root", default=str(Path(__file__).resolve().parents[3]))
    p.add_argument("--out-dir", default=None, help="default: <root>/results/finemap/_supplementary")
    p.add_argument("--variants", default=",".join(CS3_VARIANTS),
                    help="comma-separated variant_ids to fetch rsids for (default: the cs3 candidate set)")
    p.add_argument("--out-name", default="xcl2_cs3_variant_rsids.csv",
                    help="output filename under results/finemap/_supplementary/")
    args = p.parse_args()
    variants = [v.strip() for v in args.variants.split(",") if v.strip()]
    out_dir = Path(args.out_dir) if args.out_dir else Path(args.root) / "results" / "finemap" / "_supplementary"
    out_dir.mkdir(parents=True, exist_ok=True)

    rows = []
    for vid in variants:
        rsid = fetch_rsid(vid)
        rows.append({"variant_id": vid, "rsid": rsid})
        print(f"{vid}: {rsid}")
        time.sleep(0.2)

    out = pd.DataFrame(rows)
    out_path = out_dir / args.out_name
    out.to_csv(out_path, index=False)
    print(f"wrote {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
