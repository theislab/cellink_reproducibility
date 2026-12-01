#!/usr/bin/env python
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from cohort_config import (  # noqa: E402
    DEFAULT_CONFIG_PATH,
    DEFAULT_DATA_ROOT,
    QC_MIN_CELLS,
    QC_MIN_DONORS,
    celltype_qc_path,
    hidata_path,
    load_cohort,
    read_celltype_list,
)
from hidata_helpers import attach_gene_positions, celltype_donor_qc, load_genotype, load_sample2genotype  # noqa: E402


def build_expression_modality(cohort_cfg: dict, s2g: pd.DataFrame, min_donors_per_celltype: int, n_hvgs: int | None,
                              only_celltypes: list[str] | None = None):
    import anndata as ad
    import scanpy as sc

    pb_dir = Path(cohort_cfg["pseudobulk_dir"])
    celltypes = read_celltype_list(cohort_cfg)
    if only_celltypes:
        celltypes = [ct for ct in celltypes if ct in only_celltypes]
    donor_to_genotype = dict(zip(s2g["donor_uid"], s2g["genotype_id"], strict=False))

    hvg_genes = None
    adatas = []
    kept_celltypes = []
    skipped_qc = []
    for ct in celltypes:
        h5ad_path = pb_dir / f"{ct}.agg_mean.h5ad"
        if not h5ad_path.exists():
            print(f"  [skip] {ct}: {h5ad_path} not found")
            continue
        a = ad.read_h5ad(h5ad_path)
        a.obs_names = a.obs_names.astype(str)
        has_genotype = a.obs_names.map(donor_to_genotype).notna()
        a = a[has_genotype].copy()
        if a.n_obs < min_donors_per_celltype:
            print(f"  [skip] {ct}: only {a.n_obs} donors with matched genotype (< {min_donors_per_celltype})")
            n_cells = pd.to_numeric(a.obs["N_cells"], errors="coerce") if "N_cells" in a.obs else pd.Series(dtype=float)
            skipped_qc.append({"celltype": ct, "n_pseudobulk_donors": a.n_obs,
                               "n_donors_ge10_cells": int((n_cells >= QC_MIN_CELLS).sum())})
            continue

        if n_hvgs is not None:
            if hvg_genes is None:
                a_hvg = a.copy()
                sc.pp.highly_variable_genes(a_hvg, n_top_genes=min(n_hvgs, a_hvg.n_vars), flavor="seurat")
                hvg_genes = a_hvg.var_names[a_hvg.var["highly_variable"]].tolist()
                print(f"  derived {len(hvg_genes)} HVGs from {ct} (n_hvgs={n_hvgs})")
            a = a[:, a.var_names.isin(hvg_genes)].copy()

        a.obs["donor_id"] = a.obs_names.values
        a.obs["genotype_id"] = a.obs_names.map(donor_to_genotype).values
        a.obs["celltype"] = ct
        a.obs["n_cells"] = a.obs["N_cells"].values if "N_cells" in a.obs else np.nan
        a.obs_names = [f"{ct}::{d}" for d in a.obs_names]
        adatas.append(a)
        kept_celltypes.append(ct)

    if not adatas:
        raise RuntimeError("No cell types had enough donors with matched genotypes, check sample2genotype mapping.")

    C = ad.concat(adatas, join="outer", index_unique=None)
    print(f"  concatenated C: {C.shape}, cell types kept: {len(kept_celltypes)}/{len(celltypes)}")
    attach_gene_positions(C)
    return C, kept_celltypes, skipped_qc


def _load_genetic_pcs(cohort_cfg: dict) -> pd.DataFrame:
    path = cohort_cfg["genetic_pcs"]
    df = pd.read_csv(path, sep=r"\s+", dtype={0: str, 1: str})
    df.columns = [c.lstrip("#") for c in df.columns]
    df["genotype_id"] = df["FID"].astype(str) + "_" + df["IID"].astype(str)
    df = df.set_index("IID")
    pc_cols = [c for c in df.columns if c.upper().startswith("PC")]
    return df[pc_cols]


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cohort", required=True)
    parser.add_argument("--config", default=str(DEFAULT_CONFIG_PATH))
    parser.add_argument("--data-root", default=str(DEFAULT_DATA_ROOT))
    parser.add_argument("--stratum", default="common", choices=["common", "rare"])
    parser.add_argument("--min-donors-per-celltype", type=int, default=20)
    parser.add_argument("--n-hvgs", type=int, default=0, help="Cap gene content to top-N HVGs; 0/negative = no cap (default: full gene panel, matching cellink's own cis-eQTL/fine-mapping gene inclusion)")
    parser.add_argument("--celltypes", nargs="*", default=None, help="restrict to these cell types (tests)")
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()

    from cellink.io import write_zarr_hd
    from hidata import HiData

    cohort_cfg = load_cohort(args.cohort, args.config)
    out_path = hidata_path(args.cohort, args.data_root)
    if out_path.exists() and not args.overwrite:
        print(f"[build_hidata] {out_path} exists; use --overwrite to rebuild. Skipping.")
        return 0

    t0 = time.time()

    print(f"[build_hidata] loading + re-keying genotype (cohort={args.cohort}, stratum={args.stratum})")
    G = load_genotype(args.cohort, args.data_root, args.stratum, config_path=args.config)

    print("[build_hidata] loading sample2genotype mapping + genetic PCs")
    s2g = load_sample2genotype(cohort_cfg)
    pcs = _load_genetic_pcs(cohort_cfg)
    G.obsm["gPCs"] = pcs.reindex(G.obs["iid"]).to_numpy()

    print("[build_hidata] building expression (pseudobulk) modality")
    n_hvgs = args.n_hvgs if args.n_hvgs and args.n_hvgs > 0 else None
    C, celltypes, skipped_qc = build_expression_modality(cohort_cfg, s2g, args.min_donors_per_celltype, n_hvgs, args.celltypes)

    print(f"[build_hidata] G: {G.shape}, C: {C.shape}")
    n_missing_pcs = int(pd.isna(G.obsm["gPCs"]).any(axis=1).sum())
    if n_missing_pcs:
        print(f"[build_hidata] WARNING: {n_missing_pcs} donors have no genetic PCs")
    hd = HiData(G=G, C=C, group_id="donor_id")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    write_zarr_hd(hd, str(out_path))

    qc = celltype_donor_qc(hd.C.obs, args.cohort)
    if skipped_qc:
        qc = pd.concat([qc, pd.DataFrame(skipped_qc).assign(cohort=args.cohort)[qc.columns]], ignore_index=True)
    qc["passes_qc"] = qc["n_donors_ge10_cells"] >= QC_MIN_DONORS
    qc.to_csv(celltype_qc_path(args.cohort, args.data_root), index=False)

    elapsed = time.time() - t0
    print(f"[build_hidata] DONE in {elapsed:.1f}s -> {out_path}")
    print(f"[build_hidata] n_donors(G)={hd.G.n_obs} n_pseudobulk_rows(C)={hd.C.n_obs} celltypes={celltypes}")
    print(f"[build_hidata] {int(qc['passes_qc'].sum())}/{len(qc)} cell types pass the QC gate")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
