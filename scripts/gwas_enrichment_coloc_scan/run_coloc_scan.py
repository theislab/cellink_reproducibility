#!/usr/bin/env python
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from gwas_traits import DISEASE_TRAITS  # noqa: E402

from cellink.tl import coloc_abf  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
EQTL_ROOT = ROOT / "results" / "eqtl"
MATCHED_DIR = ROOT / "results" / "gwas_enrichment" / "matched_snp_tables"
OUT_DIR = ROOT / "results" / "gwas_enrichment" / "coloc_scan"

MIN_SNPS = 100



def main() -> int:
    global EQTL_ROOT, MATCHED_DIR, OUT_DIR
    p = argparse.ArgumentParser()
    p.add_argument("--cohort", required=True)
    p.add_argument("--celltype", required=True)
    p.add_argument("--results-root", default=str(ROOT / "results"))
    args = p.parse_args()
    results_root = Path(args.results_root)
    EQTL_ROOT = results_root / "eqtl"
    MATCHED_DIR = results_root / "gwas_enrichment" / "matched_snp_tables"
    OUT_DIR = results_root / "gwas_enrichment" / "coloc_scan"
    cohort, celltype = args.cohort, args.celltype

    eqtl_path = EQTL_ROOT / cohort / celltype / "tensorqtl.parquet"
    if not eqtl_path.exists():
        print(f"[stageB] no tensorqtl.parquet for {cohort}/{celltype}, nothing to do", flush=True)
        return 0
    eqtl = pd.read_parquet(eqtl_path, columns=["gene", "variant_id", "beta", "se"])
    usable = np.isfinite(eqtl["beta"]) & np.isfinite(eqtl["se"]) & (eqtl["se"] > 0)
    print(f"[stageB] {cohort}/{celltype}: dropped {int((~usable).sum()):,} eQTL rows with missing beta/se or se <= 0",
          flush=True)
    eqtl = eqtl[usable].copy()
    eqtl["beta"] = eqtl["beta"].astype(np.float32)
    eqtl["se"] = eqtl["se"].astype(np.float32)
    chrom_rest = eqtl["variant_id"].str.partition(":")
    pos_rest = chrom_rest[2].str.partition(":")
    eqtl["chrom"] = chrom_rest[0].astype("category")
    eqtl["pos"] = pos_rest[0].astype(np.int32)
    eqtl["gene"] = eqtl["gene"].astype("category")
    eqtl = eqtl.drop(columns=["variant_id"])
    del chrom_rest, pos_rest
    print(f"[stageB] {cohort}/{celltype}: {len(eqtl):,} eQTL rows, {eqtl['gene'].nunique():,} genes", flush=True)

    priors = pd.read_csv(OUT_DIR / cohort / "trait_priors.csv").set_index("trait")["prior_var2"]
    all_results = []
    traits = list(DISEASE_TRAITS["ukb"])
    for trait in traits:
        matched_path = MATCHED_DIR / cohort / f"{trait}.parquet"
        if not matched_path.exists():
            print(f"[stageB] skip {trait}: no matched-SNP table at {matched_path} (Stage A not run yet?)", flush=True)
            continue
        matched = pd.read_parquet(matched_path, columns=["chrom", "pos", "beta_gwas", "se_gwas"])
        matched["chrom"] = matched["chrom"].astype("category")
        matched["pos"] = matched["pos"].astype(np.int32)
        matched["beta_gwas"] = matched["beta_gwas"].astype(np.float32)
        matched["se_gwas"] = matched["se_gwas"].astype(np.float32)
        merged = eqtl.merge(matched, on=["chrom", "pos"], how="inner")
        del matched
        if merged.empty:
            del merged
            continue
        prior_var2 = float(priors[trait])

        rows = []
        for gene, g in merged.groupby("gene", sort=False):
            if len(g) < MIN_SNPS:
                continue
            pp = coloc_abf(g["beta"].values, g["se"].values, g["beta_gwas"].values, g["se_gwas"].values,
                            prior_var2=prior_var2)
            rows.append({"gene": gene, "trait": trait, "n_snps": len(g), **pp})
        n_genes_matched = merged["gene"].nunique()
        del merged
        if rows:
            all_results.extend(rows)
        print(f"[stageB] {cohort}/{celltype}/{trait}: {n_genes_matched:,} genes with >=1 matched SNP, "
              f"{len(rows)} genes with >={MIN_SNPS} tested", flush=True)

    out_dir = OUT_DIR / cohort / celltype
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "coloc_scan.parquet"
    out = pd.DataFrame(all_results)
    if len(out):
        out["cohort"], out["celltype"] = cohort, celltype
    out.to_parquet(out_path, index=False)
    n_sig = int((out["PP4"] > 0.8).sum()) if len(out) else 0
    print(f"[stageB] DONE {cohort}/{celltype}: {len(out):,} (gene,trait) tests, {n_sig} with PP4>0.8 -> {out_path}",
          flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
