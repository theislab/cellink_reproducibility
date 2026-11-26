#!/usr/bin/env python
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import polars as pl

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from cohort_config import DEFAULT_RESULTS_ROOT, results_dir  # noqa: E402


def ivw_meta_analyze(pak: pl.DataFrame, ban: pl.DataFrame) -> pl.DataFrame:
    """IVW fixed-effects meta-analysis."""
    key = ["gene", "variant_id"]
    m = pak.join(ban, on=key, how="full", suffix="_ban", coalesce=True)
    m = m.rename({"beta": "beta_pak", "se": "se_pak", "n_samples": "n_samples_pak"})

    has_pak = m["beta_pak"].is_not_null() & m["se_pak"].is_not_null() & (m["se_pak"] > 0)
    has_ban = m["beta_ban"].is_not_null() & m["se_ban"].is_not_null() & (m["se_ban"] > 0)
    both = has_pak & has_ban

    w_pak = 1.0 / (pl.col("se_pak") ** 2)
    w_ban = 1.0 / (pl.col("se_ban") ** 2)

    m = m.with_columns([
        pl.when(both)
        .then((w_pak * pl.col("beta_pak") + w_ban * pl.col("beta_ban")) / (w_pak + w_ban))
        .when(has_pak)
        .then(pl.col("beta_pak"))
        .when(has_ban)
        .then(pl.col("beta_ban"))
        .otherwise(None)
        .alias("beta"),
        pl.when(both)
        .then((1.0 / (w_pak + w_ban)).sqrt())
        .when(has_pak)
        .then(pl.col("se_pak"))
        .when(has_ban)
        .then(pl.col("se_ban"))
        .otherwise(None)
        .alias("se"),
        (has_pak.cast(pl.Int8) + has_ban.cast(pl.Int8)).alias("n_ancestries"),
        (pl.col("n_samples_pak").fill_null(0) + pl.col("n_samples_ban").fill_null(0)).alias("n_samples"),
    ])

    z = (m["beta"] / m["se"]).to_numpy()
    from scipy.stats import norm
    pval = 2.0 * norm.sf(np.abs(z))
    m = m.with_columns(pl.Series("pval", pval))

    out = m.select(key + ["beta", "se", "pval", "n_ancestries", "n_samples"])
    out = out.with_columns([
        pl.lit("tensorqtl").alias("tool"),
        pl.lit("gh_combined").alias("cohort"),
    ])
    # drop untested pairs
    return out.filter(pl.col("n_ancestries") > 0)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--celltype", required=True)
    parser.add_argument("--results-root", default=str(DEFAULT_RESULTS_ROOT))
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()

    pak_path = Path(args.results_root) / "eqtl" / "gh_pakistani" / args.celltype / "tensorqtl.parquet"
    ban_path = Path(args.results_root) / "eqtl" / "gh_bangladeshi" / args.celltype / "tensorqtl.parquet"
    out_dir = results_dir("eqtl", "gh_combined", args.celltype, results_root=args.results_root)
    out_path = out_dir / "tensorqtl.parquet"

    if out_path.exists() and not args.overwrite:
        print(f"[meta_analyze_gh_ancestry] {out_path} exists; use --overwrite to redo. Skipping.")
        return 0
    if not pak_path.exists() or not ban_path.exists():
        print(f"[meta_analyze_gh_ancestry] missing input(s) for {args.celltype} "
              f"(pak_exists={pak_path.exists()}, ban_exists={ban_path.exists()}); skipping.")
        return 0

    pak = pl.read_parquet(pak_path, columns=["gene", "variant_id", "beta", "se", "n_samples"])
    ban = pl.read_parquet(ban_path, columns=["gene", "variant_id", "beta", "se", "n_samples"])
    print(f"[meta_analyze_gh_ancestry] {args.celltype}: {len(pak):,} Pakistani rows, {len(ban):,} Bangladeshi rows", flush=True)

    out = ivw_meta_analyze(pak, ban)
    both_n = int((out["n_ancestries"] == 2).sum())
    print(f"[meta_analyze_gh_ancestry] {args.celltype}: {len(out):,} meta-analyzed rows "
          f"({both_n:,} in both ancestries, {len(out) - both_n:,} single-ancestry carry-through)", flush=True)
    out.write_parquet(out_path)
    print(f"[meta_analyze_gh_ancestry] wrote {out_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
