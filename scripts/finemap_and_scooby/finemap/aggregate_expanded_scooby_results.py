#!/usr/bin/env python
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from scooby_borzoi_convergence_lib import (  # noqa: E402
    COVERAGE_MIN,
    build_pip_threshold_population,
    is_snv,
    load_credible_sets,
    match_credible_sets,
    write_coverage,
)

ROOT = Path(__file__).resolve().parents[3]
RESCORE = ROOT / "results" / "finemap_genomewide_expanded_scooby5088_rescore"
KEY = ["cohort", "celltype", "gene", "variant_id"]
SCORE_COLS = ["max_abs_l2fc", "checkpoint_sanity_check_degenerate"]


def _load_scored(finemap_root: Path, cohort: str, combined: str, loose: str, cols: list[str]) -> pd.DataFrame:
    frames = []
    for f in sorted((finemap_root / cohort).glob(f"_batch_combined/{combined}_*.parquet")):
        frames.append(pd.read_parquet(f, columns=cols).assign(cohort=cohort))
    for f in sorted((finemap_root / cohort).glob(f"*/{loose}")):
        frames.append(pd.read_csv(f, usecols=lambda c: c in set(cols)).assign(cohort=cohort))
    print(f"[aggregate_expanded] {len(frames)} {combined} files", flush=True)
    df = pd.concat(frames, ignore_index=True)
    df["checkpoint_sanity_check_degenerate"] = df["checkpoint_sanity_check_degenerate"].fillna(False).astype(bool)
    return df


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--finemap-root", default=str(RESCORE / "safe_results_root" / "finemap"),
                        help="scored scooby tree")
    parser.add_argument("--credible-sets-root", default=str(ROOT / "results" / "finemap_genomewide_expanded"))
    parser.add_argument("--scored-credible-sets-root", default=None,
                        help="credible sets the scores were computed for; used for matching")
    parser.add_argument("--out-dir", default=str(RESCORE / "aggregated"))
    parser.add_argument("--pip-threshold", type=float, default=0.9)
    parser.add_argument("--track-map-csv",
                        default=str(ROOT / "results" / "finemap" / "_borzoi_auprc_baseline" / "celltype_borzoi_track_mapping.csv"))
    parser.add_argument("--cohort", default="ukb_european")
    parser.add_argument("--celltypes", nargs="*", default=None)
    parser.add_argument("--coverage-out",
                        default=str(ROOT / "results" / "finemap" / "_supplementary" / "score_coverage_expanded_population.csv"))
    parser.add_argument("--min-coverage", type=float, default=COVERAGE_MIN)
    args = parser.parse_args()

    finemap_root = Path(args.finemap_root)
    track_map = pd.read_csv(args.track_map_csv)
    celltypes = set(track_map.loc[track_map["match_quality"] != "no_match", "celltype"])
    if args.celltypes:
        celltypes &= set(args.celltypes)
    print(f"[aggregate_expanded] {len(celltypes)} track-matched cell types, cohort {args.cohort}", flush=True)

    scored = _load_scored(finemap_root, args.cohort, "scooby_variant_effects_combined", "scooby_variant_effects_*_cs*.csv",
                          ["celltype", "gene", "cs_id", "variant_id"] + SCORE_COLS)
    controls = _load_scored(finemap_root, args.cohort, "scooby_controls_combined", "scooby_controls_*.csv",
                            ["celltype", "gene", "variant_id"] + SCORE_COLS)
    controls = controls.drop_duplicates(KEY)
    scored["cs_id"] = scored["cs_id"].astype(str)

    units = [(args.cohort, ct) for ct in sorted(scored["celltype"].unique())]
    credible_sets = load_credible_sets(args.credible_sets_root, units)
    scored_cs = scored[["celltype", "gene", "cs_id"]].drop_duplicates().assign(cohort=args.cohort)
    scored_sets = (load_credible_sets(args.scored_credible_sets_root, units).merge(scored_cs)
                   if args.scored_credible_sets_root else scored)
    matched = match_credible_sets(scored_sets, credible_sets)
    members = credible_sets.merge(matched[["cohort", "celltype", "gene", "cs_id"]],
                                  on=["cohort", "celltype", "gene", "cs_id"])
    members = members[is_snv(members["variant_id"])]
    members = members.merge(scored.drop(columns="cs_id").drop_duplicates(KEY), on=KEY, how="left")
    high = (members["pip"] > args.pip_threshold) & members["celltype"].isin(celltypes)
    coverage = [
        {"table": "scored expanded credible sets with a matching credible set", "n_scored": len(matched),
         "n_total": len(scored_cs)},
        {"table": f"PIP>{args.pip_threshold} SNV credible-set members with a scooby score",
         "n_scored": int(members.loc[high, "max_abs_l2fc"].notna().sum()), "n_total": int(high.sum())},
    ]

    members = members.dropna(subset=["max_abs_l2fc"])
    members = members[~members["checkpoint_sanity_check_degenerate"].astype(bool)]
    controls = controls[~controls["checkpoint_sanity_check_degenerate"]]
    both = pd.concat([members.assign(is_control=False), controls.assign(is_control=True)], ignore_index=True)
    population = build_pip_threshold_population(both, pip_threshold=args.pip_threshold, key_cols=["cohort", "gene"])
    population = population[population["celltype"].isin(celltypes)]
    population = population[["cohort", "celltype", "gene", "cs_id", "variant_id", "pip", "is_control"] + SCORE_COLS]
    pos = population[~population["is_control"]]
    print(f"[aggregate_expanded] AUPRC population: {len(pos):,} positives / {pos['gene'].nunique():,} genes, "
          f"{int(population['is_control'].sum()):,} controls", flush=True)

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    population.to_csv(out_dir / "auprc_population_scooby5088_expanded.csv", index=False)
    print(f"[aggregate_expanded] wrote {out_dir / 'auprc_population_scooby5088_expanded.csv'}", flush=True)
    write_coverage(coverage, args.coverage_out, args.min_coverage)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
