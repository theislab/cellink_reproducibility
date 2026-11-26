#!/usr/bin/env python
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[3]
IN_CSV = ROOT / "results/finemap/_scooby5088_epoch10_full_rescore/aggregated/auprc_population_with_ld_scooby5088.csv"
OUT_CSV = ROOT / "results/finemap/_scooby5088_epoch10_full_rescore/aggregated/percelltype_correlation_scooby5088_ukbonly.csv"


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--population", default=str(IN_CSV))
    parser.add_argument("--out", default=str(OUT_CSV))
    args = parser.parse_args()

    df = pd.read_csv(args.population)
    pos = df[~df["is_control"]].dropna(subset=["eqtl_slope"]).copy()

    rows = []
    for ct, g in pos.groupby("celltype"):
        gg = g.dropna(subset=["max_abs_l2fc", "borzoi_trackmatched_abs_l2fc", "scooby_healthy_max_abs_l2fc", "eqtl_slope"])
        if len(gg) < 5:
            continue
        r_new, _ = spearmanr(gg["max_abs_l2fc"], gg["eqtl_slope"].abs())
        r_borzoi, _ = spearmanr(gg["borzoi_trackmatched_abs_l2fc"], gg["eqtl_slope"].abs())
        r_onek1k, _ = spearmanr(gg["scooby_healthy_max_abs_l2fc"], gg["eqtl_slope"].abs())
        rows.append(dict(cohort="ukb_european", celltype=ct, n=len(gg),
                          r_scooby5088_mag=r_new, r_borzoi_mag=r_borzoi, r_scooby_onek1k_mag=r_onek1k))
    res = pd.DataFrame(rows)
    print(f"[percelltype_scooby5088] {len(res)} ukb_european cell types")
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    res.to_csv(args.out, index=False)
    print(f"[percelltype_scooby5088] wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
