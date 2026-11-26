#!/usr/bin/env python
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import polars as pl

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from cohort_config import DEFAULT_RESULTS_ROOT, read_celltype_list, load_cohort, results_dir  # noqa: E402

_PI = np.pi


def acat_per_gene(nominal: pl.DataFrame, celltype: str) -> pl.DataFrame:
    # equal-weight ACAT (Liu 2019)
    df = nominal.filter(pl.col("pval").is_not_null() & pl.col("pval").is_not_nan())
    df = df.with_columns(pl.col("pval").clip(1e-300, 1.0 - 1e-16))
    df = df.with_columns(
        pl.when(pl.col("pval") < 1e-15)
        .then(1.0 / (pl.col("pval") * _PI))
        .otherwise(((0.5 - pl.col("pval")) * _PI).tan())
        .alias("tan_component")
    )
    agg = df.group_by("gene").agg([
        pl.col("tan_component").mean().alias("T"),
        pl.len().alias("n_snps_tested"),
    ])
    agg = agg.with_columns(
        pl.when(pl.col("T") > 1e15)
        .then(1.0 / (pl.col("T") * _PI))
        .otherwise(0.5 - (pl.col("T").arctan() / _PI))
        .alias("acat_pval")
    )
    return agg.select(["gene", "n_snps_tested", "acat_pval"]).with_columns(pl.lit(celltype).alias("celltype"))


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cohort", required=True, help="e.g. ukb_european, gh_combined")
    parser.add_argument("--celltypes", nargs="*", default=None,
                         help="restrict to these celltypes (default: every celltype with a tensorqtl.parquet present)")
    parser.add_argument("--results-root", default=str(DEFAULT_RESULTS_ROOT))
    parser.add_argument("--fdr", type=float, default=0.05)
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()

    results_root = Path(args.results_root)
    out_path = results_dir("eqtl", args.cohort, results_root=str(results_root)) / "acat_qvalue_all_celltypes.parquet"
    if out_path.exists() and not args.overwrite:
        print(f"[aggregate_acat_qvalue] {out_path} exists; use --overwrite to redo. Skipping.")
        return 0

    if args.celltypes:
        celltypes = args.celltypes
    else:
        cohort_for_celltype_list = "gh" if args.cohort == "gh_combined" else args.cohort
        celltypes = read_celltype_list(load_cohort(cohort_for_celltype_list))

    per_celltype_acat = []
    for celltype in celltypes:
        nominal_path = results_root / "eqtl" / args.cohort / celltype / "tensorqtl.parquet"
        if not nominal_path.exists():
            print(f"[aggregate_acat_qvalue] {args.cohort}/{celltype}: no tensorqtl.parquet, skipping", flush=True)
            continue
        nominal_df = pl.read_parquet(nominal_path, columns=["gene", "pval"])
        acat_df = acat_per_gene(nominal_df, celltype)
        print(f"[aggregate_acat_qvalue] {args.cohort}/{celltype}: {len(acat_df):,} genes ACAT-combined "
              f"from {len(nominal_df):,} nominal SNP-gene rows", flush=True)
        per_celltype_acat.append(acat_df)

    if not per_celltype_acat:
        print(f"[aggregate_acat_qvalue] no celltypes had usable input for {args.cohort}; nothing written.")
        return 0

    all_df = pl.concat(per_celltype_acat, how="vertical")
    all_df = all_df.with_columns(pl.lit(args.cohort).alias("cohort"))

    import tensorqtl.rfunc as rfunc  # noqa: E402  (needs R_HOME on PATH)

    qval, pi0 = rfunc.qvalue(all_df["acat_pval"].to_numpy())
    all_df = all_df.with_columns(pl.Series("qval", qval))
    n_sig_pairs = int((all_df["qval"] <= args.fdr).sum())
    n_sig_genes = all_df.filter(pl.col("qval") <= args.fdr)["gene"].n_unique()
    print(f"[aggregate_acat_qvalue] {args.cohort}: pi0={pi0:.3f}, "
          f"{n_sig_pairs:,}/{len(all_df):,} (gene, celltype) pairs significant @ FDR {args.fdr}, "
          f"{n_sig_genes:,} distinct genes ({all_df['celltype'].n_unique()} celltypes pooled)", flush=True)

    all_df.write_parquet(out_path)
    print(f"[aggregate_acat_qvalue] wrote {out_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
