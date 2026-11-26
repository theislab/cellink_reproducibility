#!/usr/bin/env python
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from scooby_borzoi_convergence_lib import COVERAGE_MIN, write_coverage  # noqa: E402

ROOT = Path(__file__).resolve().parents[3]
BASELINE = ROOT / "results" / "finemap" / "_borzoi_auprc_baseline"
RESCORE = ROOT / "results" / "finemap" / "_scooby5088_epoch10_full_rescore"


def _fmt_cs(x) -> str:
    return "" if pd.isna(x) else str(int(x))


def _lookup_new_scores(df: pd.DataFrame, scores_root: Path) -> tuple[pd.DataFrame, int]:
    """Replace max_abs_l2fc with the 5,088-donor checkpoint's score of each row."""
    df = df.copy()
    df["cs_fmt"] = df["cs_id"].apply(_fmt_cs) if "cs_id" in df.columns else ""
    pos_cache: dict[tuple, pd.DataFrame | None] = {}
    ctrl_cache: dict[tuple, pd.DataFrame | None] = {}
    new_max = []
    for row in df.itertuples(index=False):
        if row.is_control:
            key = (row.cohort, row.celltype, row.gene)
            if key not in ctrl_cache:
                p = scores_root / row.cohort / row.celltype / f"scooby_controls_{row.gene}.csv"
                ctrl_cache[key] = (pd.read_csv(p, usecols=["variant_id", "max_abs_l2fc"]).set_index("variant_id")
                                   if p.exists() else None)
            tbl = ctrl_cache[key]
        else:
            key = (row.cohort, row.celltype, row.gene, row.cs_fmt)
            if key not in pos_cache:
                p = scores_root / row.cohort / row.celltype / f"scooby_variant_effects_{row.gene}_cs{row.cs_fmt}.csv"
                pos_cache[key] = (pd.read_csv(p, usecols=["variant_id", "is_control", "max_abs_l2fc"])
                                  .query("is_control == False").set_index("variant_id") if p.exists() else None)
            tbl = pos_cache[key]
        new_max.append(float(tbl.loc[row.variant_id, "max_abs_l2fc"]) if tbl is not None and row.variant_id in tbl.index
                       else float("nan"))
    df["max_abs_l2fc"] = new_max
    df = df.drop(columns=["cs_fmt"])
    n_found = int(df["max_abs_l2fc"].notna().sum())
    print(f"[build_auprc_population_scooby5088] {n_found}/{len(df)} rows resolved a 5,088-donor score")
    return df, n_found


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--population", default=str(BASELINE / "auprc_population_with_ld.csv"))
    parser.add_argument("--scores-root", default=str(RESCORE / "safe_results_root" / "finemap"))
    parser.add_argument("--out", default=str(RESCORE / "aggregated" / "auprc_population_with_ld_scooby5088.csv"))
    parser.add_argument("--coverage-out",
                        default=str(ROOT / "results" / "finemap" / "_supplementary" / "score_coverage_s2b_population.csv"))
    parser.add_argument("--min-coverage", type=float, default=COVERAGE_MIN)
    args = parser.parse_args()

    pop = pd.read_csv(args.population)
    print(f"[build_auprc_population_scooby5088] population scaffold: {len(pop):,} rows")
    pop_new, n_found = _lookup_new_scores(pop, Path(args.scores_root))
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    pop_new.to_csv(args.out, index=False)
    print(f"[build_auprc_population_scooby5088] wrote {args.out}")
    pos = ~pop_new["is_control"].astype(bool)
    write_coverage([
        {"table": "S2b population rows with a 5,088-donor scooby score", "n_scored": n_found, "n_total": len(pop_new)},
        {"table": "S2b positives with a 5,088-donor scooby score",
         "n_scored": int(pop_new.loc[pos, "max_abs_l2fc"].notna().sum()), "n_total": int(pos.sum())},
    ], args.coverage_out, args.min_coverage)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
