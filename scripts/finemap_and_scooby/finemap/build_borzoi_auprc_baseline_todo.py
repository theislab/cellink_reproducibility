#!/usr/bin/env python
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from scooby_borzoi_convergence_lib import build_pip_threshold_population  # noqa: E402

COHORTS = ["ukb_european", "gh_pakistani", "gh_bangladeshi"]

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONCORDANCE = ROOT / "results" / "finemap" / "_scooby_eqtl_concordance.csv"
DEFAULT_OUT_DIR = ROOT / "results" / "finemap" / "_borzoi_auprc_baseline"


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--concordance-csv", default=str(DEFAULT_CONCORDANCE))
    p.add_argument("--out-dir", default=str(DEFAULT_OUT_DIR))
    p.add_argument(
        "--pip-threshold", type=float, default=0.9,
        help=(
            "PIP cutoff for a credible-set member to count as a real positive (pos = pip > threshold). "
            "Default 0.9 reproduces the exact original population byte-for-byte. A lower threshold (e.g. "
            "0.8) admits more real credible-set-member rows as positives; these variants are already "
            "scored by Scooby (every CS member gets a max_abs_l2fc regardless of its own pip), so no new "
            "Scooby scoring is needed, but any NEWLY-admitted (gene, variant_id) pair not already in a "
            "higher-threshold run's variants_todo.csv will need a fresh Borzoi score; pass a different "
            "--out-dir so this doesn't overwrite the primary-threshold population.",
        ),
    )
    args = p.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    eqtl_conc = pd.read_csv(args.concordance_csv)
    print(f"[build_borzoi_todo] loaded {len(eqtl_conc)} total rows from {args.concordance_csv}")
    eqtl_conc = eqtl_conc[eqtl_conc["cohort"].isin(COHORTS)].copy()
    print(f"[build_borzoi_todo] {len(eqtl_conc)} rows after COHORTS filter {COHORTS}")

    population = build_pip_threshold_population(eqtl_conc, pip_threshold=args.pip_threshold, key_cols=["gene"])
    pos90 = population[~population["is_control"]]
    neg90 = population[population["is_control"]]

    print(f"[build_borzoi_todo] pos90: n={len(pos90)} rows across {pos90['gene'].nunique()} genes")
    print(f"[build_borzoi_todo] neg90: n={len(neg90)} rows across {neg90['gene'].nunique()} genes")
    print(f"[build_borzoi_todo] genes_both: {pos90['gene'].nunique()}")

    population_path = out_dir / "population_rows.csv"
    population.to_csv(population_path, index=False)
    print(f"[build_borzoi_todo] wrote {len(population)} population rows -> {population_path}")

    unique_pairs = population[["gene", "variant_id"]].drop_duplicates().reset_index(drop=True)
    unique_pairs[["chrom", "pos", "a0", "a1"]] = unique_pairs["variant_id"].str.split(":", expand=True)
    unique_pairs["pos"] = unique_pairs["pos"].astype(int)
    non_snv = unique_pairs[(unique_pairs["a0"].str.len() != 1) | (unique_pairs["a1"].str.len() != 1)]
    if len(non_snv):
        print(f"[build_borzoi_todo] WARNING: dropping {len(non_snv)} non-SNV variant_ids (indels); predict_variant_effect assumes single-base alleles")
        unique_pairs = unique_pairs[~unique_pairs.index.isin(non_snv.index)]

    overlap = set(zip(pos90["gene"], pos90["variant_id"])) & set(zip(neg90["gene"], neg90["variant_id"]))
    print(f"[build_borzoi_todo] {len(overlap)} (gene, variant_id) pairs appear as BOTH a positive (in one celltype) and "
          f"a negative (in a different celltype); expected since Borzoi has no per-celltype signal, "
          f"these will get an identical score in both roles")

    todo_path = out_dir / "variants_todo.csv"
    unique_pairs.to_csv(todo_path, index=False)
    print(f"[build_borzoi_todo] wrote {len(unique_pairs)} unique (gene, variant_id) pairs to score -> {todo_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
