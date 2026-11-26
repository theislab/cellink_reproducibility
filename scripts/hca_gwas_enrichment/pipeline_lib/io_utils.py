from __future__ import annotations

import logging
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

logger = logging.getLogger(__name__)


def safe_stratum_dirname(stratum: str) -> str:
    """Sanitize a stratum string for use as a directory name; a space breaks ldsc.py's argument parsing."""
    return stratum.replace(" ", "_")


def load_atlas(
    h5ad_path: str | Path,
    cell_type_col: str,
    condition_col: str,
    counts_source: str = "raw",
    min_cells_per_celltype: int = 50,
    max_cells_per_celltype: int | None = None,
    seed: int = 0,
    extra_stratify_col: str | None = None,
    cell_type_overrides: dict | None = None,
    exclude_cell_types: list[str] | None = None,
    drop_flagged_cells: list[str] | None = None,
    donor_col: str | None = None,
    min_donors_per_celltype: int = 0,
    min_gene_detection_frac: float | None = None,
) -> ad.AnnData:
    """Loads an HCA atlas h5ad, caps dominant cell types, and returns adata.X = adata.layers["counts"] = raw counts (sparse).

    Optional QC (all off by default):
      cell_type_overrides      {"col": obs column, "values": [...]}: cells whose `col` is in `values` take that label instead
      exclude_cell_types       labels dropped before testing
      drop_flagged_cells       obs columns whose truthy cells (1/True) are dropped, e.g. ambient-RNA or doublet flags
      min_donors_per_celltype  a cell type needs this many distinct `donor_col` values to be kept
      min_gene_detection_frac  keeps genes detected in >= this fraction of cells of at least one cell type, in every stratum
    With extra_stratify_col, the cell and donor floors and the cap apply per (cell type, stratum), not atlas-wide.
    """
    logger.info(f"Loading atlas: {h5ad_path}")
    adata = _read_atlas(h5ad_path, counts_source)
    logger.info(f"  {adata.n_obs:,} cells x {adata.n_vars:,} genes")

    if cell_type_col not in adata.obs.columns:
        raise ValueError(f"cell_type_col '{cell_type_col}' not in obs: {sorted(adata.obs.columns)}")

    # Subset before copying (memory)
    adata.obs["cell_type"] = adata.obs[cell_type_col].astype(str)
    if cell_type_overrides:
        src = adata.obs[cell_type_overrides["col"]].astype(str)
        hit = src.isin(cell_type_overrides["values"])
        adata.obs.loc[hit, "cell_type"] = src[hit]
        logger.info(f"  Relabelled {int(hit.sum()):,} cells from {cell_type_overrides['col']}: {cell_type_overrides['values']}")
    if condition_col in adata.obs.columns:
        adata.obs["condition"] = adata.obs[condition_col].astype(str)
    else:
        adata.obs["condition"] = "all"
    if extra_stratify_col is not None:
        if extra_stratify_col not in adata.obs.columns:
            raise ValueError(f"extra_stratify_col '{extra_stratify_col}' not in obs: {sorted(adata.obs.columns)}")
        adata.obs["condition"] = adata.obs["condition"] + "__" + adata.obs[extra_stratify_col].astype(str)
    adata.obs_names_make_unique()

    keep_cell = np.ones(adata.n_obs, dtype=bool)
    for col in drop_flagged_cells or []:
        flagged = adata.obs[col].astype(str).str.lower().isin(["1", "1.0", "true"]).to_numpy()
        logger.info(f"  Dropping {int((flagged & keep_cell).sum()):,} cells flagged in {col!r}")
        keep_cell &= ~flagged
    if exclude_cell_types:
        excluded = adata.obs["cell_type"].isin(exclude_cell_types).to_numpy()
        logger.info(f"  Excluding {int((excluded & keep_cell).sum()):,} cells of {exclude_cell_types}")
        keep_cell &= ~excluded

    group_cols = ["cell_type", "condition"] if extra_stratify_col is not None else ["cell_type"]
    by = group_cols if len(group_cols) > 1 else group_cols[0]
    obs = adata.obs.loc[keep_cell, group_cols + ([donor_col] if donor_col else [])]
    sizes = obs.groupby(by, observed=True).size()
    keep_groups = sizes[sizes >= min_cells_per_celltype]
    if donor_col and min_donors_per_celltype:
        donors = obs.groupby(by, observed=True)[donor_col].nunique()
        keep_groups = keep_groups[donors.reindex(keep_groups.index) >= min_donors_per_celltype]
    keep_groups = set(keep_groups.index)
    dropped = set(sizes.index) - keep_groups
    if dropped:
        logger.info(f"  Dropping {len(dropped)} {'/'.join(group_cols)} groups with < {min_cells_per_celltype} cells"
                    f"{f' or < {min_donors_per_celltype} donors' if min_donors_per_celltype else ''}: {sorted(dropped)[:20]}")

    rng = np.random.default_rng(seed)
    keep_idx = []
    n_capped = 0
    for ct, idx in adata.obs.groupby(by, observed=True).indices.items():
        idx = idx[keep_cell[idx]]
        if ct not in keep_groups:
            continue
        if max_cells_per_celltype is not None and len(idx) > max_cells_per_celltype:
            idx = rng.choice(idx, size=max_cells_per_celltype, replace=False)
            n_capped += 1
        keep_idx.append(idx)
    keep_idx = np.sort(np.concatenate(keep_idx))
    if n_capped:
        logger.info(f"  Subsampled {n_capped} cell type(s) to <= {max_cells_per_celltype:,} cells each "
                     f"({adata.n_obs:,} -> {len(keep_idx):,} total cells)")
    adata = adata[keep_idx].copy()

    counts = _resolve_raw_counts(adata, counts_source)
    adata.layers["counts"] = counts
    adata.X = counts
    adata.raw = None  # free the second matrix

    adata = _ensure_gene_symbols(adata)
    if min_gene_detection_frac:
        adata = _filter_detected_genes(adata, min_gene_detection_frac)

    logger.info(f"  After QC/capping: {adata.n_obs:,} cells x {adata.n_vars:,} genes, {adata.obs['cell_type'].nunique()} cell types")
    return adata


def _read_atlas(h5ad_path: str | Path, counts_source: str) -> ad.AnnData:
    """Reads obs, var and raw only when raw counts are used; X stays empty."""
    import h5py
    from anndata.io import read_elem

    with h5py.File(h5ad_path, "r") as f:
        if counts_source != "raw" or "raw" not in f:
            return ad.read_h5ad(h5ad_path)
        obs, var = read_elem(f["obs"]), read_elem(f["var"])
        raw = ad.AnnData(X=read_elem(f["raw/X"]), obs=obs, var=read_elem(f["raw/var"]))
    adata = ad.AnnData(X=sparse.csr_matrix((len(obs), len(var)), dtype=np.float32), obs=obs, var=var)
    adata.raw = raw
    return adata


def _filter_detected_genes(adata: ad.AnnData, min_frac: float) -> ad.AnnData:
    """Keeps genes detected in >= min_frac of cells of at least one cell type, within every stratum.

    Specificity divides a cell type's mean by the sum over cell types, so a gene seen in a handful of cells of one
    type scores ~1 and outranks real markers; this drops such genes before any method sees them.
    """
    X = sparse.csr_matrix(adata.layers["counts"])
    keep = np.ones(adata.n_vars, dtype=bool)
    for cond, cidx in adata.obs.groupby("condition", observed=True).indices.items():
        ok = np.zeros(adata.n_vars, dtype=bool)
        for ct, idx in adata.obs.iloc[cidx].groupby("cell_type", observed=True).indices.items():
            ok |= np.asarray((X[cidx[idx]] > 0).mean(axis=0)).ravel() >= min_frac
        keep &= ok
    logger.info(f"  Keeping {int(keep.sum()):,} of {adata.n_vars:,} genes detected in >= {min_frac:.1%} of cells "
                f"of at least one cell type in every stratum")
    adata = adata[:, keep].copy()
    adata.X = adata.layers["counts"]
    return adata


def _ensure_gene_symbols(adata: ad.AnnData) -> ad.AnnData:
    """Renames var_names to gene symbols if they look like Ensembl IDs and feature_name is available."""
    looks_ensembl = adata.var_names.str.startswith("ENSG").mean() > 0.5
    if not looks_ensembl:
        return adata

    if "feature_name" not in adata.var.columns:
        logger.warning(
            "var_names look like Ensembl IDs but no 'feature_name' column exists to map "
            "to gene symbols. MAGMA/scDRS/Seismic/S-LDSC gene matching will likely fail."
        )
        return adata

    n_before = adata.n_vars
    adata.var_names = adata.var["feature_name"].astype(str)
    adata.var_names_make_unique()
    logger.info(f"  Converted var_names from Ensembl IDs to gene symbols (feature_name), {n_before} genes")
    return adata


def _resolve_raw_counts(adata: ad.AnnData, counts_source: str):
    """Returns a sparse raw-counts matrix without densifying it; falls back to adata.X if adata.raw is None."""
    if counts_source == "raw" and adata.raw is None:
        logger.warning("counts_source='raw' but adata.raw is None, falling back to adata.X")
        counts_source = "X"

    if counts_source == "raw":
        X = adata.raw.X
        if not adata.raw.var_names.equals(adata.var_names):
            # Align raw to var axis
            shared = adata.var_names.intersection(adata.raw.var_names)
            if len(shared) == 0:
                raise ValueError("adata.raw shares no genes with adata.var_names")
            X = adata.raw[:, shared].X
            adata._inplace_subset_var(shared)
    elif counts_source == "X":
        X = adata.X
    elif counts_source == "counts":
        if "counts" not in adata.layers:
            raise ValueError("counts_source='counts' but adata.layers['counts'] missing")
        X = adata.layers["counts"]
    else:
        raise ValueError(f"Unknown counts_source: {counts_source}")

    if not sparse.issparse(X):
        X = sparse.csr_matrix(X)
    X = X.copy()

    sample = X[: min(200, X.shape[0])].data
    if sample.size and (np.any(sample < 0) or not np.allclose(sample, np.round(sample), atol=0.01)):
        logger.warning(
            f"counts_source='{counts_source}' does not look like raw integer counts "
            f"(sample values e.g. {np.round(sample[:5], 3)}). scDRS/Seismic assume raw counts; "
            "results may be unreliable. Check atlases.yaml for this atlas."
        )
    return X


def retry_on_error(fn, *args, attempts: int = 8, backoff: float = 20, max_backoff: float = 60, **kwargs):
    """Calls fn(*args, **kwargs), retrying on any exception with exponential backoff."""
    last_exc = None
    for attempt in range(attempts):
        try:
            return fn(*args, **kwargs)
        except Exception as exc:
            last_exc = exc
            if attempt == attempts - 1:
                raise
            wait = min(backoff * (1.5 ** attempt), max_backoff)
            logger.warning(f"{fn.__name__} failed (attempt {attempt + 1}/{attempts}), retrying in {wait:.0f}s: {exc}")
            time.sleep(wait)
    raise last_exc


def _cap_cells_per_type(adata: ad.AnnData, col: str, max_n: int, seed: int = 0) -> ad.AnnData:
    """Downsample cells within each group of `col` to at most max_n, keep the rest untouched."""
    rng = np.random.default_rng(seed)
    keep_idx = []
    n_capped = 0
    for ct, idx in adata.obs.groupby(col, observed=True).indices.items():
        if len(idx) > max_n:
            idx = rng.choice(idx, size=max_n, replace=False)
            n_capped += 1
        keep_idx.append(idx)
    keep_idx = np.sort(np.concatenate(keep_idx))
    if n_capped:
        logger.info(f"  Subsampled {n_capped} cell type(s) to <= {max_n:,} cells each "
                     f"({adata.n_obs:,} -> {len(keep_idx):,} total cells)")
    return adata[keep_idx].copy()


def lognorm_copy(adata: ad.AnnData) -> ad.AnnData:
    """Return a sparse, log-normalised COPY of adata (starting from layers['counts'])."""
    import scanpy as sc

    a = adata.copy()
    a.X = a.layers["counts"].copy()
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    return a


def atlas_load_kwargs(cfg: dict, defaults: dict) -> dict:
    """load_atlas keyword arguments from one atlases.yaml entry plus its defaults block (everything but h5ad_path)."""
    get = lambda k, d=None: cfg.get(k, defaults.get(k, d))
    return dict(
        cell_type_col=cfg["cell_type_col"], condition_col=cfg["condition_col"], counts_source=cfg["counts_source"],
        min_cells_per_celltype=get("min_cells_per_celltype", 50), max_cells_per_celltype=get("max_cells_per_celltype"),
        extra_stratify_col=cfg.get("extra_stratify_col"), cell_type_overrides=cfg.get("cell_type_overrides"),
        exclude_cell_types=cfg.get("exclude_cell_types"), drop_flagged_cells=cfg.get("drop_flagged_cells"),
        donor_col=cfg.get("donor_col"), min_donors_per_celltype=get("min_donors_per_celltype", 0),
        min_gene_detection_frac=get("min_gene_detection_frac"),
    )


def subset_condition(adata: ad.AnnData, condition: str) -> ad.AnnData:
    if condition not in set(adata.obs["condition"]):
        raise ValueError(f"Condition {condition!r} not in atlas: {sorted(set(adata.obs['condition']))}")
    return adata[adata.obs["condition"] == condition].copy()


def write_atlas_cache(adata: ad.AnnData, path: str | Path) -> None:
    """Writes load_atlas's result (counts only) so later steps skip the full h5ad."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    obs, var = adata.obs.copy(), adata.var.copy()
    # index names clash with columns
    obs.index.name = var.index.name = None
    out = ad.AnnData(X=adata.layers["counts"], obs=obs, var=var)
    tmp = path.with_name(path.name + ".part")
    out.write_h5ad(tmp, compression="lzf")
    tmp.rename(path)


def read_atlas_cache(path: str | Path) -> ad.AnnData:
    """Reads write_atlas_cache's file back into load_atlas's layout (X = layers["counts"] = raw counts)."""
    adata = ad.read_h5ad(path)
    for col in ("cell_type", "condition"):
        adata.obs[col] = adata.obs[col].astype(str)
    adata.layers["counts"] = adata.X
    logger.info(f"Atlas cache {path}: {adata.n_obs:,} cells x {adata.n_vars:,} genes, "
                f"{adata.obs['cell_type'].nunique()} cell types")
    return adata
