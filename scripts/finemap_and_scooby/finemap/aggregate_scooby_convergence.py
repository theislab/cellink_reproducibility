#!/usr/bin/env python
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from scooby_borzoi_convergence_lib import (  # noqa: E402
    COVERAGE_MIN,
    load_credible_sets,
    match_credible_sets,
    write_coverage,
)
from scooby_borzoi_convergence_lib import pip_rank_pct as _pip_rank_pct  # noqa: E402

ROOT = Path(__file__).resolve().parents[3]
RESCORE = ROOT / "results" / "finemap" / "_scooby5088_epoch10_full_rescore"
SCORE_COLS = ["cohort", "celltype", "gene", "cs_id", "variant_id", "max_abs_l2fc", "checkpoint_sanity_check_degenerate"]


def load_scored_members(finemap_root: Path, cohorts: list[str] | None) -> pd.DataFrame:
    files = sorted(finemap_root.glob("*/*/scooby_variant_effects_*_cs*.csv"))
    if cohorts:
        files = [f for f in files if f.relative_to(finemap_root).parts[0] in cohorts]
    print(f"[aggregate_scooby_convergence] {len(files)} scored credible-set files", flush=True)
    frames = [pd.read_csv(f, usecols=SCORE_COLS) for f in files]
    df = pd.concat(frames, ignore_index=True)
    df["cs_id"] = df["cs_id"].astype(str)
    df["checkpoint_sanity_check_degenerate"] = df["checkpoint_sanity_check_degenerate"].fillna(False).astype(bool)
    return df


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--results-root", default=str(RESCORE / "safe_results_root"),
                        help="scored tree; scores are read from <results-root>/finemap")
    parser.add_argument("--credible-sets-root", default=str(ROOT / "results" / "finemap"))
    parser.add_argument("--scored-credible-sets-root", default=None,
                        help="credible sets the scores were computed for; adds membership checks")
    parser.add_argument("--cohorts", nargs="*", default=None)
    parser.add_argument("--out", default=str(RESCORE / "aggregated" / "scooby_convergence_all_cohorts.csv"))
    parser.add_argument("--coverage-out",
                        default=str(ROOT / "results" / "finemap" / "_supplementary" / "score_coverage_scooby_convergence.csv"))
    parser.add_argument("--min-coverage", type=float, default=COVERAGE_MIN)
    args = parser.parse_args()

    finemap_root = Path(args.results_root) / "finemap"
    scored = load_scored_members(finemap_root, args.cohorts)
    key = ["cohort", "celltype", "gene"]
    scored_cs = scored[key + ["cs_id"]].drop_duplicates()
    units = list(scored_cs[["cohort", "celltype"]].drop_duplicates().itertuples(index=False))
    credible_sets = load_credible_sets(args.credible_sets_root, units)
    coverage = []
    if args.scored_credible_sets_root:
        scored_sets = load_credible_sets(args.scored_credible_sets_root, units).merge(scored_cs, on=key + ["cs_id"])
    else:
        scored_sets = scored[key + ["cs_id", "variant_id"]]
    matched = match_credible_sets(scored_sets, credible_sets)
    members = credible_sets.merge(matched[key + ["cs_id"]], on=key + ["cs_id"], how="inner")
    coverage.append({"table": "scored credible sets with a matching credible set", "n_scored": len(matched),
                     "n_total": len(scored_cs)})
    if args.scored_credible_sets_root:
        pairs = matched.rename(columns={"cs_id": "matched_cs_id", "scored_cs_id": "cs_id"})
        scored_m = scored_sets.merge(pairs, on=key + ["cs_id"])
        matched_m = members.merge(pairs.rename(columns={"cs_id": "scored_cs_id", "matched_cs_id": "cs_id"}),
                                  on=key + ["cs_id"])
        scored_keys = set(zip(scored_m["cohort"], scored_m["celltype"], scored_m["gene"], scored_m["matched_cs_id"],
                              scored_m["variant_id"]))
        matched_keys = set(zip(matched_m["cohort"], matched_m["celltype"], matched_m["gene"], matched_m["cs_id"],
                               matched_m["variant_id"]))
        coverage += [
            {"table": "credible-set members that are scored-set members", "n_scored": len(matched_keys & scored_keys),
             "n_total": len(matched_keys)},
            {"table": "scored-set members kept in the matched credible set", "n_scored": len(scored_keys & matched_keys),
             "n_total": len(scored_keys)},
        ]
    score_pool = scored.drop(columns="cs_id").drop_duplicates(key + ["variant_id"])
    members = members.merge(score_pool, on=key + ["variant_id"], how="left")
    coverage.append({"table": "credible-set members with a score (unscorable members included)",
                     "n_scored": int(members["max_abs_l2fc"].notna().sum()), "n_total": len(members), "enforced": False})
    members = members.dropna(subset=["max_abs_l2fc"])

    controls_cache: dict[tuple[str, str, str], pd.DataFrame] = {}
    rows = []
    n_skipped = {"degenerate": 0, "no_controls": 0, "too_few_controls": 0}
    for (cohort, celltype, gene, cs_id), cs in members.groupby(key + ["cs_id"]):
        if cs["checkpoint_sanity_check_degenerate"].any():
            n_skipped["degenerate"] += 1
            continue
        if (cohort, celltype, gene) not in controls_cache:
            ctrl_path = finemap_root / cohort / celltype / f"scooby_controls_{gene}.csv"
            controls_cache[(cohort, celltype, gene)] = pd.read_csv(ctrl_path) if ctrl_path.exists() else pd.DataFrame()
        controls = controls_cache[(cohort, celltype, gene)]
        if controls.empty:
            n_skipped["no_controls"] += 1
            continue
        controls = controls[~controls["checkpoint_sanity_check_degenerate"].fillna(False).astype(bool)]
        if len(controls) < 5:
            n_skipped["too_few_controls"] += 1
            continue
        cs_sorted = cs.sort_values("max_abs_l2fc", ascending=False)
        top = cs_sorted.iloc[0]
        rows.append({
            "cohort": cohort, "celltype": celltype, "gene": gene, "cs_id": cs_id,
            "n_cs_variants": len(cs), "n_controls": len(controls),
            "top_variant_id": top["variant_id"], "top_max_abs_l2fc": top["max_abs_l2fc"],
            "top_pip": top["pip"], "null_pct": float((controls["max_abs_l2fc"] < top["max_abs_l2fc"]).mean()),
            "pip_rank_pct": _pip_rank_pct(cs_sorted, top["variant_id"]),
        })

    d = pd.DataFrame(rows).dropna(subset=["null_pct", "pip_rank_pct"])
    print(f"[aggregate_scooby_convergence] {len(d)} credible sets with a usable null_pct/pip_rank_pct "
          f"(skipped: {n_skipped})", flush=True)
    if len(d):
        from scipy.stats import wilcoxon

        w_stat, w_p = wilcoxon(d["pip_rank_pct"] - 0.5)
        print(f"[aggregate_scooby_convergence] {(d['null_pct'] >= 0.95).mean():.1%} exceed 95th pctile null; "
              f"pip_rank_pct mean={d['pip_rank_pct'].mean():.3f}; Wilcoxon vs 0.5: W={w_stat:.1f}, P={w_p:.2e}",
              flush=True)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    d.to_csv(args.out, index=False)
    print(f"[aggregate_scooby_convergence] wrote {args.out}", flush=True)
    write_coverage(coverage, args.coverage_out, args.min_coverage)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
