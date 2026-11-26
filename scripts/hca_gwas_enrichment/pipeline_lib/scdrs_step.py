from __future__ import annotations

import logging

import anndata as ad
import numpy as np
import scanpy as sc

from cellink.tl.external import run_scdrs

from .io_utils import _cap_cells_per_type

logger = logging.getLogger(__name__)

MAX_CELLS_PER_TYPE_FOR_SCDRS = 4000
MAX_TOTAL_CELLS_FOR_SCDRS = 60_000


def _precompute_pca(adata: ad.AnnData, n_top_genes: int = 2000, n_pcs: int = 50):
    tmp = adata.copy()
    tmp.X = tmp.layers["counts"].copy()
    sc.pp.normalize_total(tmp, target_sum=1e4)
    sc.pp.log1p(tmp)
    sc.pp.highly_variable_genes(tmp, n_top_genes=min(n_top_genes, tmp.n_vars - 1))
    tmp = tmp[:, tmp.var.highly_variable].copy()
    sc.pp.scale(tmp, max_value=10)
    sc.tl.pca(tmp, n_comps=min(n_pcs, tmp.n_vars - 1, tmp.n_obs - 1))
    return tmp.obsm["X_pca"]


def run_scdrs_for_trait(
    adata: ad.AnnData,
    gene_set: dict,
    trait: str,
    n_ctrl: int = 1000,
    n_pcs: int = 50,
) -> tuple:
    """Runs scDRS on one condition-filtered adata; returns (score_df, ct_results)."""
    if adata.n_obs > adata.obs["cell_type"].value_counts().clip(upper=MAX_CELLS_PER_TYPE_FOR_SCDRS).sum():
        adata = _cap_cells_per_type(adata, "cell_type", MAX_CELLS_PER_TYPE_FOR_SCDRS)
    if adata.n_obs > MAX_TOTAL_CELLS_FOR_SCDRS:
        rng = np.random.default_rng(0)
        idx = rng.choice(adata.n_obs, size=MAX_TOTAL_CELLS_FOR_SCDRS, replace=False)
        adata = adata[np.sort(idx)].copy()
        logger.info(f"  scDRS: further downsampled to total cap {MAX_TOTAL_CELLS_FOR_SCDRS:,} cells")
    scdrs_adata = adata.copy()
    scdrs_adata.obsm["X_pca"] = _precompute_pca(scdrs_adata, n_pcs=n_pcs)
    # run_scdrs normalizes integer counts itself
    scdrs_adata.X = scdrs_adata.layers["counts"].copy()

    logger.info(f"scDRS[{trait}]: {scdrs_adata.n_obs:,} cells, {scdrs_adata.n_vars:,} genes (sparse)")
    dict_df_score, downstream = run_scdrs(
        scdrs_adata,
        gene_sets=gene_set,
        n_pcs=n_pcs,
        n_ctrl=n_ctrl,
        weight_opt="vs",
        ctrl_match_key="mean_var",
        n_mean_bin=20,
        n_var_bin=20,
        flag_return_ctrl_raw_score=False,
        flag_return_ctrl_norm_score=True,
        encode_sex=True,
        encode_age=True,
        group_analysis=["cell_type"],
        corr_analysis=["n_genes"],
        gene_analysis=False,
        knn_n_neighbors=15,
        knn_n_pcs=20,
        min_genes=250,
        min_cells=50,
        min_overlap_genes=10,
        save_results=False,
    )
    score_df = dict_df_score[trait]
    ct_results = downstream[trait]["group_cell_type"]
    return score_df, ct_results
