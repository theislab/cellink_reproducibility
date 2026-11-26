#!/usr/bin/env python
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd
from sklearn.metrics import average_precision_score

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "common"))
from cohort_config import DEFAULT_DATA_ROOT, hidata_path  # noqa: E402
from scooby_borzoi_convergence_lib import compute_max_ld_per_control  # noqa: E402

from cellink.io import read_zarr_hd  # noqa: E402

ROOT = Path(__file__).resolve().parents[3]
BASELINE = ROOT / "results" / "finemap" / "_borzoi_auprc_baseline"
LD_THRESHOLD = 0.1


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--population", default=str(BASELINE / "notebook_auprc_comparison_v3_complete.csv"))
    parser.add_argument("--out", default=str(BASELINE / "auprc_population_with_ld.csv"))
    parser.add_argument("--data-root", default=str(DEFAULT_DATA_ROOT))
    args = parser.parse_args()

    pop = pd.read_csv(args.population)
    print(f"[ld_prune] population: {len(pop)} rows, {pop['is_control'].sum()} controls, "
          f"{(~pop['is_control']).sum()} positives, {pop['gene'].nunique()} genes")

    print("[ld_prune] loading shared ukb_european HiData (genotype side only)")
    hd = read_zarr_hd(str(hidata_path("ukb_european", args.data_root)))
    G = hd.G
    print(f"[ld_prune] genotype panel: {G.shape[0]} donors x {G.shape[1]} variants")

    pop = compute_max_ld_per_control(pop, G, progress_every=20)

    ctrl = pop[pop["is_control"]]
    n_total_ctrl = len(ctrl)
    n_resolved = ctrl["max_ld_r2_vs_positive"].notna().sum()
    n_high_ld = (ctrl["max_ld_r2_vs_positive"] >= LD_THRESHOLD).sum()
    print(f"\n[ld_prune] {n_resolved}/{n_total_ctrl} controls had a resolvable LD computation")
    print(f"[ld_prune] {n_high_ld}/{n_resolved} controls ({n_high_ld/max(n_resolved,1):.1%}) have "
          f"r^2>={LD_THRESHOLD} against at least one real positive variant in the same gene")

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    pop.to_csv(args.out, index=False)

    # recompute AUPRC restricted to LD-pruned population (drop high-LD controls; keep all positives)
    high_ld_idx = pop[pop["is_control"] & (pop["max_ld_r2_vs_positive"] >= LD_THRESHOLD)].index
    pruned = pop.drop(index=high_ld_idx)
    print(f"\n[ld_prune] pruned population: {len(pruned)} rows (dropped {len(high_ld_idx)} high-LD controls)")

    y = (~pruned["is_control"]).astype(int)
    for score_col, label in [("max_abs_l2fc", "scooby"), ("borzoi_trackmatched_abs_l2fc", "borzoi_trackmatched")]:
        valid = pruned.dropna(subset=[score_col])
        y_valid = (~valid["is_control"]).astype(int)
        auprc_before = average_precision_score((~pop.dropna(subset=[score_col])["is_control"]).astype(int),
                                                 pop.dropna(subset=[score_col])[score_col])
        auprc_after = average_precision_score(y_valid, valid[score_col])
        print(f"[ld_prune] {label}: AUPRC before LD-pruning={auprc_before:.4f}, after={auprc_after:.4f} "
              f"(n={len(valid)})")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
