#!/usr/bin/env python
from __future__ import annotations

import argparse
import importlib.util
import shutil
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "common"))
from cohort_config import DEFAULT_CONFIG_PATH, DEFAULT_DATA_ROOT, load_cohort, results_dir  # noqa: E402
from hidata_helpers import (  # noqa: E402
    drop_donors_missing_sex,
    load_hidata_for_celltype,
    load_genotype,
    load_single_celltype_expression,
    sex_is_usable,
)


_spec = importlib.util.spec_from_file_location(
    "run_eqtl_tool", Path(__file__).resolve().parents[2] / "eqtl_mapping" / "run_eqtl_tool.py"
)
run_eqtl_tool = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(run_eqtl_tool)


def prepare_celltype(cohort: str, celltype: str, data_root: str, n_pcs: int, min_expressed_frac: float):
    """Expression-filtered, IRNT'd HiData for one (cohort, celltype), genotypes still lazy."""
    from hidata import HiData

    load_cohort(cohort, DEFAULT_CONFIG_PATH)
    if celltype == "wholeatlas":
        print(f"[dense_trans] loading {celltype} pseudobulk expression for {cohort}")
        C_sub = load_single_celltype_expression(cohort, celltype)
        G = None
    else:
        print(f"[dense_trans] loading shared HiData (cohort={cohort}) sliced to {celltype}")
        hd_ct = load_hidata_for_celltype(cohort, celltype, data_root)
        C_sub = hd_ct.C
        G = hd_ct.G.copy()

    X = C_sub.X.toarray() if hasattr(C_sub.X, "toarray") else np.asarray(C_sub.X)
    n_expressed = (X > 0).sum(axis=0)
    expressed_frac = n_expressed / X.shape[0]
    keep_genes = (n_expressed >= 50) & (expressed_frac >= min_expressed_frac)
    C_sub = C_sub[:, keep_genes].copy()
    print(f"[dense_trans] {C_sub.n_vars} genes pass expression filter (of {len(keep_genes)})")

    C_input = run_eqtl_tool._prep_tensorqtl_input(C_sub)

    if G is None:
        print(f"[dense_trans] loading genotype (cohort={cohort}, n_geno_pcs={n_pcs})")
        G = load_genotype(cohort, data_root, stratum="common", n_geno_pcs=n_pcs)
    elif "gPCs" in G.obsm:
        G.obsm["gPCs"] = G.obsm["gPCs"][:, :n_pcs]
    encode_sex = sex_is_usable(G)
    if encode_sex:
        G = drop_donors_missing_sex(G)
    return HiData(G=G, C=C_input, group_id="donor_id"), encode_sex


def scan_variant(hd_sub, encode_sex: bool, variant: str, maf_threshold: float, n_pcs: int, window: int,
                 work_dir: Path) -> pd.DataFrame:
    """Dense trans scan of one variant against every expressed gene, ranked by P."""
    from cellink.tl.external import run_tensorqtl
    from hidata import HiData

    var_mask = np.asarray(hd_sub.G.var_names == variant)
    n_hits = int(var_mask.sum())
    if n_hits != 1:
        raise RuntimeError(f"expected exactly 1 match for variant_id=={variant!r}, found {n_hits}")
    G_target = hd_sub.G[:, var_mask].copy()
    hd_final = HiData(G=G_target, C=hd_sub.C, group_id="donor_id")
    print(f"[dense_trans] subset genotype to 1 variant ({variant}); "
          f"n_donors={hd_final.G.n_obs}, n_genes={hd_final.C.n_vars}")

    geno_pcs_available = "gPCs" in hd_final.G.obsm
    print(f"[dense_trans] gPCs available: {geno_pcs_available}")

    g = np.asarray(hd_final.G.X, dtype=float).ravel()
    g[g < 0] = np.nan
    af = np.nanmean(g) / 2
    if min(af, 1 - af) < maf_threshold:
        print(f"[dense_trans] {variant}: MAF {min(af, 1 - af):.4f} < {maf_threshold}, not tested")
        return pd.DataFrame(columns=["rank_by_pval", "variant_id", "phenotype_id", "pval", "b", "b_se", "af",
                                     "chrom", "start", "end"])

    work_dir.mkdir(parents=True, exist_ok=True)
    print("[dense_trans] calling run_tensorqtl(mode='trans', pval_threshold=1.0), full dense scan")
    df = run_tensorqtl(
        hd_final,
        mode="trans",
        pval_threshold=1.0,
        maf_threshold=maf_threshold,
        batch_size=20000,
        n_pcs=n_pcs,
        window=window,
        prefix=str(work_dir / "tqtl_trans_dense"),
        encode_sex=encode_sex,
        encode_age=False,
        additional_covariates=["gPCs"] if geno_pcs_available else None,
        use_python_api=True,
    )
    shutil.rmtree(work_dir, ignore_errors=True)

    gene_pos = hd_final.C.var[["chrom", "start", "end"]].copy()
    gene_pos.index.name = "phenotype_id"
    df = df.merge(gene_pos, left_on="phenotype_id", right_index=True, how="left")
    df = df.sort_values("pval").reset_index(drop=True)
    df.insert(0, "rank_by_pval", np.arange(1, len(df) + 1))
    return df


def summarize(df: pd.DataFrame) -> dict:
    if len(df) == 0:
        return {"n_tested": 0, "n_p_lt_1e5": 0, "min_p": 1.0,
                "top_hit": "none (variant MAF<0.05 in this celltype, untestable)"}
    top = df.iloc[0]
    return {"n_tested": len(df), "n_p_lt_1e5": int((df["pval"] < 1e-5).sum()), "min_p": float(top["pval"]),
            "top_hit": f"{top['phenotype_id']} (trans, chr{top['chrom']})"}


def run_batch(args) -> int:
    targets = pd.read_csv(args.variants_csv, dtype=str)
    out_parquet = Path(args.out_parquet)
    out_parquet.parent.mkdir(parents=True, exist_ok=True)
    work_root = Path(args.work_dir) if args.work_dir else out_parquet.parent / "_scratch"
    scans, rows = [], []
    for (cohort, celltype), group in targets.groupby(["cohort", "celltype"], sort=False):
        hd_sub, encode_sex = prepare_celltype(cohort, celltype, args.data_root, args.n_pcs,
                                              args.min_genes_expressed_frac)
        for _, t in group.iterrows():
            t0 = time.time()
            df = scan_variant(hd_sub, encode_sex, t["variant"], args.maf_threshold, args.n_pcs, args.window,
                              work_root / f"{t['gene']}")
            print(f"[dense_trans] {t['gene']} {t['variant']} {cohort}/{celltype}: {len(df)} genes in "
                  f"{time.time() - t0:.1f}s", flush=True)
            scans.append(df.assign(gene=t["gene"], variant=t["variant"], cohort=cohort, celltype=celltype))
            rows.append({"gene": t["gene"], "variant": t["variant"], **summarize(df)})
    shutil.rmtree(work_root, ignore_errors=True)
    pd.concat(scans, ignore_index=True).to_parquet(out_parquet, index=False)
    summary = pd.DataFrame(rows).set_index("gene").loc[targets["gene"].drop_duplicates()].reset_index()
    summary.to_csv(args.summary_csv, index=False)
    print(f"[dense_trans] wrote {len(scans)} scans -> {out_parquet} and {args.summary_csv}")
    return 0


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--variant", default=None, help="target variant_id, e.g. 1:168544200:A:G")
    p.add_argument("--cohort", default="ukb_european")
    p.add_argument("--celltype", default="wholeatlas")
    p.add_argument("--data-root", default=str(DEFAULT_DATA_ROOT))
    p.add_argument("--gene-of-interest", default=None, help="gene to highlight in the printed summary")
    p.add_argument("--n-pcs", type=int, default=20)
    p.add_argument("--window", type=int, default=1_000_000)
    p.add_argument("--min-genes-expressed-frac", type=float, default=0.20)
    p.add_argument("--maf-threshold", type=float, default=0.05,
                    help="minimum MAF for the target variant to be tested; lower this for a real, "
                         "low-frequency (but not vanishingly rare) variant that the 0.05 default excludes")
    p.add_argument("--out-csv", default=None)
    p.add_argument("--variants-csv", default=None,
                    help="batch mode: CSV with gene, variant, cohort, celltype; one scan per row")
    p.add_argument("--out-parquet", default=None, help="batch mode: all scans in one table")
    p.add_argument("--summary-csv", default=None, help="batch mode: one summary row per gene")
    p.add_argument("--work-dir", default=None,
                    help="scratch dir for the tensorQTL trans-scan intermediates; defaults to a "
                         "'_scratch' subdir next to the output")
    args = p.parse_args()

    if args.variants_csv:
        return run_batch(args)
    if not args.variant:
        p.error("--variant or --variants-csv is required")

    out_csv = Path(args.out_csv) if args.out_csv else (
        results_dir("finemap", args.cohort, args.celltype, "_dense_trans_scan",
                    results_root=Path(args.data_root).parent / "results") / "dense_trans_scan.csv"
    )
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    work_dir = Path(args.work_dir) if args.work_dir else (out_csv.parent / "_scratch")

    t0 = time.time()
    hd_sub, encode_sex = prepare_celltype(args.cohort, args.celltype, args.data_root, args.n_pcs,
                                          args.min_genes_expressed_frac)
    df = scan_variant(hd_sub, encode_sex, args.variant, args.maf_threshold, args.n_pcs, args.window, work_dir)
    elapsed = time.time() - t0
    print(f"[dense_trans] run_tensorqtl returned {len(df)} rows in {elapsed:.1f}s")
    df.to_csv(out_csv, index=False)
    print(f"[dense_trans] saved {len(df)} rows to {out_csv}")

    print("\n===== SUMMARY =====")
    print(f"total genes in output: {len(df)}")
    if args.gene_of_interest:
        goi_row = df[df["phenotype_id"] == args.gene_of_interest]
        if len(goi_row) == 1:
            print(f"{args.gene_of_interest}: rank={int(goi_row['rank_by_pval'].iloc[0])}, pval={goi_row['pval'].iloc[0]:.6e}")
        else:
            print(f"{args.gene_of_interest}: NOT FOUND ({len(goi_row)} rows); likely excluded by the cis-window "
                  "filter, or by the upstream gene-expression filter.")
    print(f"genes with pval < 1e-5: {int((df['pval'] < 1e-5).sum())}")
    print(f"genes with pval < 1e-3: {int((df['pval'] < 1e-3).sum())}")
    print(f"genes with pval < 0.05: {int((df['pval'] < 0.05).sum())}")
    print(f"elapsed total: {elapsed:.1f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
