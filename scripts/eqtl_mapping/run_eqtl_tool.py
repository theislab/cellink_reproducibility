#!/usr/bin/env python
from __future__ import annotations

import argparse
import json
import resource
import shutil
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from cohort_config import DEFAULT_CONFIG_PATH, DEFAULT_DATA_ROOT, QC_MIN_DONORS, load_cohort, results_dir  # noqa: E402
from hidata_helpers import drop_donors_missing_sex, load_hidata_for_celltype, sex_is_usable  # noqa: E402

N_GENO_PCS = 20


def _irnt(x: np.ndarray) -> np.ndarray:
    """Inverse rank-normal transform."""
    from scipy.stats import rankdata, norm

    ranks = rankdata(x, method="average", nan_policy="omit")
    n = np.sum(~np.isnan(x))
    p = (ranks - 0.5) / n
    out = np.full_like(x, np.nan, dtype=float)
    mask = ~np.isnan(x)
    out[mask] = norm.ppf(p[mask])
    return out


def _prep_tensorqtl_input(C_sub):
    a = C_sub.copy()
    X = a.X.toarray() if hasattr(a.X, "toarray") else np.asarray(a.X)
    a.X = np.apply_along_axis(_irnt, 0, X)
    return a


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cohort", required=True)
    parser.add_argument("--celltype", required=True)
    parser.add_argument("--tool", default="tensorqtl", choices=["tensorqtl"])
    parser.add_argument("--tensorqtl-mode", default="cis_nominal", choices=["cis_nominal", "cis", "cis_independent", "trans"])
    parser.add_argument("--config", default=str(DEFAULT_CONFIG_PATH))
    parser.add_argument("--data-root", default=str(DEFAULT_DATA_ROOT))
    parser.add_argument("--n-pcs", type=int, default=20)
    parser.add_argument("--window", type=int, default=1_000_000)
    parser.add_argument("--min-genes-expressed-frac", type=float, default=0.20)
    parser.add_argument("--max-genes", type=int, default=None, help="keep the first genes by position (tests only)")
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()

    from cellink.tl.external import run_tensorqtl
    from hidata import HiData

    load_cohort(args.cohort, args.config)

    out_dir = results_dir("eqtl", args.cohort, args.celltype, results_root=Path(args.data_root).parent / "results")
    mode = args.tensorqtl_mode
    suffix = "" if mode == "cis_nominal" else f"_{mode}"
    out_parquet = out_dir / f"tensorqtl{suffix}.parquet"
    manifest_path = out_dir / f"tensorqtl{suffix}.manifest.json"
    if out_parquet.exists() and not args.overwrite:
        print(f"[run_eqtl_tool] {out_parquet} exists; use --overwrite to redo. Skipping.")
        return 0
    cis_path = out_dir / "tensorqtl_cis.parquet"
    if mode == "cis_independent" and not cis_path.exists():
        raise FileNotFoundError(f"{cis_path} not found; run --tensorqtl-mode cis first.")

    t0 = time.time()
    peak_rss_start = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss

    print(f"[run_eqtl_tool] loading shared HiData (cohort={args.cohort}) sliced to {args.celltype}")
    hd_ct = load_hidata_for_celltype(args.cohort, args.celltype, args.data_root)
    C_sub = hd_ct.C
    n_donors = C_sub.n_obs

    n_donors_ge10cells = int((C_sub.obs["n_cells"].to_numpy() >= 10).sum())
    print(f"[run_eqtl_tool] celltype={args.celltype}: {n_donors} pseudobulk donors, "
          f"{n_donors_ge10cells} with >=10 cells")
    if n_donors_ge10cells < QC_MIN_DONORS:
        print(f"[run_eqtl_tool] only {n_donors_ge10cells} donors with >=10 cells for {args.celltype} "
              f"(flagship requires >={QC_MIN_DONORS}); skipping.")
        return 0

    X = C_sub.X.toarray() if hasattr(C_sub.X, "toarray") else np.asarray(C_sub.X)
    n_expressed = (X > 0).sum(axis=0)
    expressed_frac = n_expressed / X.shape[0]
    keep_genes = (n_expressed >= 50) & (expressed_frac >= args.min_genes_expressed_frac)
    C_sub = C_sub[:, keep_genes].copy()
    print(f"[run_eqtl_tool] {C_sub.n_vars} genes pass expression filter "
          f"(>=50 individuals AND >={args.min_genes_expressed_frac:.0%}, of {len(keep_genes)})")
    if args.max_genes is not None:
        chrom = pd.to_numeric(C_sub.var["chrom"], errors="coerce").fillna(99)
        order = np.lexsort((pd.to_numeric(C_sub.var["start"], errors="coerce").fillna(0), chrom))
        C_sub = C_sub[:, np.sort(order[: args.max_genes])].copy()
        print(f"[run_eqtl_tool] --max-genes {args.max_genes}: testing {C_sub.n_vars} genes")
    n_genes_tested = C_sub.n_vars

    C_input = _prep_tensorqtl_input(C_sub)

    G = hd_ct.G.copy()
    if "gPCs" in G.obsm:
        G.obsm["gPCs"] = G.obsm["gPCs"][:, :N_GENO_PCS]
    encode_sex = sex_is_usable(G)
    if encode_sex:
        G = drop_donors_missing_sex(G)
    hd_sub = HiData(G=G, C=C_input, group_id="donor_id")

    geno_pcs_available = "gPCs" in hd_sub.G.obsm

    cis_maf_threshold = max(0.001, 5.0 / n_donors)
    print(f"[run_eqtl_tool] cis-family maf_threshold={cis_maf_threshold:.5f} at n_donors={n_donors}")

    work_dir = out_dir / f"_work_{mode}"
    work_dir.mkdir(parents=True, exist_ok=True)
    kw = dict(
        n_pcs=args.n_pcs, window=args.window, prefix=str(work_dir / f"tensorqtl_{args.cohort}_{args.celltype}"),
        encode_sex=encode_sex, encode_age=False, additional_covariates=["gPCs"] if geno_pcs_available else None, use_python_api=True,
    )
    if mode == "cis":
        df = run_tensorqtl(hd_sub, mode="cis", maf_threshold=cis_maf_threshold, **kw)
    elif mode == "cis_independent":
        # index must be gene IDs
        cis_df = pd.read_parquet(cis_path).set_index("phenotype_id")
        df = run_tensorqtl(hd_sub, mode="cis_independent", cis_output=cis_df, maf_threshold=cis_maf_threshold, **kw)
    elif mode == "trans":
        df = run_tensorqtl(hd_sub, mode="trans", pval_threshold=1e-5, maf_threshold=0.05, batch_size=20000, **kw)
    else:
        res = run_tensorqtl(hd_sub, mode="cis_nominal", **kw)
        df = res[0] if isinstance(res, tuple) else res
        df = df.rename(columns={"phenotype_id": "gene", "slope": "beta", "slope_se": "se", "pval_nominal": "pval"})
        df["maf"] = np.minimum(df["af"], 1 - df["af"])

    shutil.rmtree(work_dir, ignore_errors=True)
    elapsed = time.time() - t0
    peak_rss_end = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss

    if mode == "cis_nominal":
        keep_cols = [c for c in ["gene", "variant_id", "beta", "se", "pval", "af", "maf"] if c in df.columns]
        df = df[keep_cols].copy()
    elif "phenotype_id" not in df.columns:
        # keep gene ID index
        df = df.rename_axis(df.index.name or "phenotype_id").reset_index()
    df["tool"] = "tensorqtl"
    df["cohort"] = args.cohort
    df["celltype"] = args.celltype
    df["n_samples"] = int(n_donors)
    df.to_parquet(out_parquet, index=False)

    manifest = {
        "cohort": args.cohort, "celltype": args.celltype, "tool": "tensorqtl",
        "n_donors": int(n_donors), "n_donors_ge10cells": n_donors_ge10cells, "n_genes_tested": int(n_genes_tested), "n_pairs": int(len(df)),
        "elapsed_seconds": elapsed, "peak_rss_kb_delta": int(peak_rss_end - peak_rss_start),
        "n_pcs": args.n_pcs, "window": args.window, "tensorqtl_mode": mode,
    }
    with open(manifest_path, "w") as f:
        json.dump(manifest, f, indent=2)

    print(f"[run_eqtl_tool] DONE celltype={args.celltype}: {len(df)} pairs in {elapsed:.1f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
