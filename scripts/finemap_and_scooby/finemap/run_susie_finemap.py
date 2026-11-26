#!/usr/bin/env python
from __future__ import annotations

import argparse
import pickle
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "common"))
from cohort_config import DEFAULT_CONFIG_PATH, DEFAULT_DATA_ROOT, eqtl_cohort_dir, results_dir  # noqa: E402
from hidata_helpers import drop_donors_missing_sex, load_hidata_for_celltype, sex_is_usable  # noqa: E402

N_GENO_PCS = 20


def _irnt(x: np.ndarray) -> np.ndarray:
    from scipy.stats import norm, rankdata

    ranks = rankdata(x, method="average", nan_policy="omit")
    n = np.sum(~np.isnan(x))
    p = (ranks - 0.5) / n
    out = np.full_like(x, np.nan, dtype=float)
    mask = ~np.isnan(x)
    out[mask] = norm.ppf(p[mask])
    return out


def _select_genes(tensorqtl_path: Path, gene_selection: str, n_genes: int, sig_threshold: float, tag: str) -> list[str]:
    tqtl = pd.read_parquet(tensorqtl_path, columns=["gene", "pval"])
    best_per_gene = tqtl.loc[tqtl.groupby("gene")["pval"].idxmin()]
    if gene_selection == "top-n":
        genes = best_per_gene.nsmallest(n_genes, "pval")["gene"].tolist()
        print(f"[{tag}] selecting top {n_genes} genes from {tensorqtl_path}")
        print(f"[{tag}] {len(genes)} genes selected, P range [{best_per_gene['pval'].min():.2e}, "
              f"{best_per_gene.nsmallest(n_genes, 'pval')['pval'].max():.2e}]")
    else:
        genes = best_per_gene.loc[best_per_gene["pval"] < sig_threshold, "gene"].tolist()
        print(f"[{tag}] {len(genes)} genes with best-SNP P<{sig_threshold:.0e} (of {best_per_gene.shape[0]} tested)")
    return genes


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cohort", required=True)
    parser.add_argument("--celltype", required=True)
    parser.add_argument("--data-root", default=str(DEFAULT_DATA_ROOT))
    parser.add_argument("--config", default=str(DEFAULT_CONFIG_PATH))
    parser.add_argument("--gene-selection", choices=["top-n", "genomewide-significant"], default="top-n",
                         help="'top-n' (default): the original top-N-by-P population. "
                              "'genomewide-significant': every gene with a best-SNP P<--sig-threshold, "
                              "writing to a separate output subdir (default results/finemap_genomewide_expanded/) "
                              "so the top-n population is never touched.")
    parser.add_argument("--n-genes", type=int, default=50, help="Top-N genes by best-SNP TensorQTL P (--gene-selection top-n only), matching run_burden_test.py's _top_common_genes")
    parser.add_argument("--sig-threshold", type=float, default=5e-8, help="--gene-selection genomewide-significant only")
    parser.add_argument("--output-subdir", default=None,
                         help="Results subdir name under --data-root's sibling results/. "
                              "Default: 'finemap' for top-n, 'finemap_genomewide_expanded' for genomewide-significant.")
    parser.add_argument("--n-pcs", type=int, default=20)
    parser.add_argument("--window", type=int, default=1_000_000)
    parser.add_argument("--max-effects", type=int, default=10, help="SuSiE's L (max number of independent causal signals per gene)")
    parser.add_argument("--limit", type=int, default=None, help="cap gene count (timing pilots only)")
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()

    tag = "run_susie_finemap" if args.gene_selection == "top-n" else "expanded"
    output_subdir = args.output_subdir or ("finemap" if args.gene_selection == "top-n" else "finemap_genomewide_expanded")

    results_root = str(Path(args.data_root).parent / "results")
    out_dir = results_dir(output_subdir, args.cohort, args.celltype, results_root=results_root)
    out_path = out_dir / "susie_credible_sets.parquet"
    if out_path.exists() and not args.overwrite:
        print(f"[{tag}] {out_path} exists; use --overwrite to redo. Skipping.")
        return 0

    tensorqtl_path = Path(results_root) / "eqtl" / eqtl_cohort_dir(args.cohort) / args.celltype / "tensorqtl.parquet"
    if not tensorqtl_path.exists():
        raise FileNotFoundError(f"{tensorqtl_path} not found; run run_eqtl_tool.py --tool tensorqtl first.")

    genes = _select_genes(tensorqtl_path, args.gene_selection, args.n_genes, args.sig_threshold, tag)
    if args.limit is not None:
        genes = genes[: args.limit]
        print(f"[{tag}] --limit {args.limit}: using first {len(genes)} genes (timing pilot)")

    t0 = time.time()
    print(f"[{tag}] loading shared HiData (cohort={args.cohort}) sliced to {args.celltype}")
    hd_ct = load_hidata_for_celltype(args.cohort, args.celltype, args.data_root)
    C_sub = hd_ct.C
    C_sub = C_sub[:, C_sub.var_names.isin(genes)].copy()
    print(f"[{tag}] {C_sub.n_vars}/{len(genes)} target genes present in this celltype's expression")

    X = C_sub.X.toarray() if hasattr(C_sub.X, "toarray") else np.asarray(C_sub.X)
    C_sub.X = np.apply_along_axis(_irnt, 0, X)

    from hidata import HiData

    G = hd_ct.G.copy()
    if "gPCs" in G.obsm:
        G.obsm["gPCs"] = G.obsm["gPCs"][:, :N_GENO_PCS]
    encode_sex = sex_is_usable(G)
    if encode_sex:
        G = drop_donors_missing_sex(G)
    hd_sub = HiData(G=G, C=C_sub, group_id="donor_id")
    n_donors_finemap = hd_sub.G.n_obs
    finemap_maf_threshold = max(0.001, 5.0 / n_donors_finemap)
    print(f"[{tag}] maf_threshold={finemap_maf_threshold:.5f} "
          f"(flagship's MAF>0.1%/MAC>=10 floors at n_donors={n_donors_finemap})")

    work_dir = out_dir / "_work"
    work_dir.mkdir(parents=True, exist_ok=True)
    prefix = str(work_dir / f"susie_{args.cohort}_{args.celltype}")

    cis_output = pd.DataFrame({"phenotype_id": C_sub.var_names})
    cis_output_path = str(work_dir / "cis_output.parquet")
    cis_output.to_parquet(cis_output_path, index=False)

    from cellink.tl.external import run_tensorqtl

    print(f"[{tag}] running SuSiE (L={args.max_effects}) on {C_sub.n_vars} genes")
    t_susie0 = time.time()
    geno_pcs_available = "gPCs" in hd_sub.G.obsm
    susie_dict, susie_summary = run_tensorqtl(
        hd_sub,
        mode="cis_susie",
        n_pcs=args.n_pcs,
        window=args.window,
        prefix=prefix,
        cis_output=cis_output_path,
        max_effects=args.max_effects,
        encode_sex=encode_sex,
        encode_age=False,
        maf_threshold=finemap_maf_threshold,
        additional_covariates=["gPCs"] if geno_pcs_available else None,
        use_python_api=True,
    )
    t_susie1 = time.time()

    with open(out_dir / "susie_raw.pickle", "wb") as f:
        pickle.dump(susie_dict, f)

    susie_summary["cohort"] = args.cohort
    susie_summary["celltype"] = args.celltype
    susie_summary.to_parquet(out_path, index=False)

    n_genes_with_cs = susie_summary.loc[susie_summary.get("cs_id", pd.Series(dtype=object)).notna(), "phenotype_id"].nunique() if "cs_id" in susie_summary.columns else None
    total_t = time.time() - t0
    susie_t = t_susie1 - t_susie0
    print(f"[{tag}] DONE: {len(susie_summary)} rows, {n_genes_with_cs} genes with >=1 credible set -> {out_path}")
    print(f"[{tag}] TIMING: total={total_t:.1f}s, susie_call={susie_t:.1f}s, "
          f"genes={C_sub.n_vars}, sec/gene={susie_t / max(C_sub.n_vars, 1):.3f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
