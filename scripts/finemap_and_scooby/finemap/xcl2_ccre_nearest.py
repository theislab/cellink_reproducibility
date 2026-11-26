from __future__ import annotations

import argparse
import time
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[3]
SUPP = ROOT / "results" / "finemap" / "_supplementary"
API = "https://api.genome.ucsc.edu/getData/track"
TRACK = "encodeCcreCombined"
ANCHOR = ("1:168544200:A:G", "rs61801331")


def ccres_near(chrom: str, pos: int, window: int, retries: int = 5) -> tuple[pd.DataFrame, dict]:
    params = {"genome": "hg38", "track": TRACK, "chrom": f"chr{chrom}",
              "start": max(0, pos - window), "end": pos + window}
    for attempt in range(retries):
        try:
            r = requests.get(API, params=params, timeout=120)
            r.raise_for_status()
            break
        except requests.exceptions.RequestException:
            if attempt == retries - 1:
                raise
            time.sleep(2 ** attempt)
    d = r.json()
    return pd.DataFrame(d.get(TRACK, [])), {"bigDataUrl": d["bigDataUrl"], "downloadTime": d["downloadTime"]}


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--window", type=int, default=20_000)
    p.add_argument("--rsid-dir", default=str(SUPP), help="holds xcl2_cs{2,3}_variant_rsids.csv")
    p.add_argument("--out", default=str(SUPP / "xcl2_ccre_nearest.csv"))
    args = p.parse_args()

    rsid_dir = Path(args.rsid_dir)
    variants = pd.concat([
        pd.DataFrame([ANCHOR], columns=["variant_id", "rsid"]).assign(credible_set="cs1"),
        pd.read_csv(rsid_dir / "xcl2_cs2_variant_rsids.csv").assign(credible_set="cs2"),
        pd.read_csv(rsid_dir / "xcl2_cs3_variant_rsids.csv").assign(credible_set="cs3"),
    ], ignore_index=True)

    rows = []
    for v in variants.itertuples():
        chrom, pos = v.variant_id.split(":")[0], int(v.variant_id.split(":")[1])
        cc, meta = ccres_near(chrom, pos, args.window)
        # 1-based pos, half-open BED
        inside = (cc["chromStart"] < pos) & (pos <= cc["chromEnd"])
        gap = (cc["chromStart"] - pos).where(cc["chromStart"] >= pos, pos - cc["chromEnd"] - 1)
        cc = cc.assign(bp_outside=gap.where(~inside, 0)).sort_values("bp_outside")
        top = cc.iloc[0]
        rows.append({
            "variant_id": v.variant_id, "rsid": v.rsid, "credible_set": v.credible_set,
            "nearest_ccre": top["name"], "ccre_class": top["ccre"], "ccre_start0": top["chromStart"],
            "ccre_end": top["chromEnd"], "inside": bool(inside.loc[top.name]), "bp_outside": int(top["bp_outside"]),
            "track": TRACK, "bigDataUrl": meta["bigDataUrl"], "downloadTime": meta["downloadTime"],
        })
    out = pd.DataFrame(rows)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out, index=False)
    print(out[["rsid", "credible_set", "nearest_ccre", "ccre_class", "inside", "bp_outside"]].to_string(index=False))
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
