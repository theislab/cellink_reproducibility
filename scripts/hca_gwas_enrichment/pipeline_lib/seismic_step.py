from __future__ import annotations

import logging

import anndata as ad
import numpy as np
import pandas as pd

from cellink.tl.external import run_seismic_torch

logger = logging.getLogger(__name__)

MAX_TOTAL_CELLS_FOR_SEISMIC = 150_000


def run_seismic_for_trait(adata: ad.AnnData, magma_genes_out: str) -> pd.DataFrame:
    """Runs seismic on one condition-filtered adata (raw counts in X); returns cell_type/pvalue/FDR."""
    if adata.n_obs > MAX_TOTAL_CELLS_FOR_SEISMIC:
        rng = np.random.default_rng(0)
        idx = rng.choice(adata.n_obs, size=MAX_TOTAL_CELLS_FOR_SEISMIC, replace=False)
        adata = adata[np.sort(idx)].copy()
        logger.info(f"  Seismic: downsampled to total cap {MAX_TOTAL_CELLS_FOR_SEISMIC:,} cells")

    logger.info(f"Seismic: {adata.n_obs:,} cells, {adata.n_vars:,} genes")
    return run_seismic_torch(
        adata.copy(),
        magma_file=magma_genes_out,
        cell_type_col="cell_type",
        species="human",
        layer=None,
        min_genes=250,
        min_cells=50,
        magma_gene_col="GENE",
        magma_z_col="ZSTAT",
        device="cpu",
        save_results=False,
    )
