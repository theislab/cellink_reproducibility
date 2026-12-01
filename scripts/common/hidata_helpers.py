from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from cohort_config import (
    DEFAULT_CONFIG_PATH,
    QC_MIN_CELLS,
    genotype_zarr_path,
    hidata_path,
    load_cohort,
    read_celltype_list,
)

_PVAR_COLUMNS = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]


def load_sample2genotype(cohort_cfg: dict) -> pd.DataFrame:
    s2g_cfg = cohort_cfg["sample2genotype"]
    df = pd.read_csv(s2g_cfg["path"], sep="\t", dtype=str)
    df = df.rename(columns={s2g_cfg["donor_col"]: "donor_uid", s2g_cfg["genotype_col"]: "genotype_id"})
    return df[["donor_uid", "genotype_id"]].drop_duplicates()


def rename_pvar_columns(G) -> None:
    if "chrom" in G.var.columns and "a0" in G.var.columns:
        G.var["variant_id"] = G.var_names.astype(str)
        # tensorqtl needs string chrom
        G.var["chrom"] = G.var["chrom"].astype(str)
        return

    n = G.var.shape[1]
    cols = _PVAR_COLUMNS[:n] if n <= len(_PVAR_COLUMNS) else _PVAR_COLUMNS + list(G.var.columns[len(_PVAR_COLUMNS) :])
    G.var.columns = cols
    G.var["chrom"] = G.var["CHROM"].astype(str)
    G.var["pos"] = pd.to_numeric(G.var["POS"], errors="coerce")
    G.var["a0"] = G.var["REF"].astype(str)
    G.var["a1"] = G.var["ALT"].astype(str)
    G.var["variant_id"] = G.var["ID"].astype(str)
    G.var_names = G.var["variant_id"].values
    G.var_names_make_unique()


def celltype_donor_qc(C_obs: pd.DataFrame, cohort: str) -> pd.DataFrame:
    """Pseudobulk donors and donors with >=10 cells per cell type, from HiData C.obs."""
    n_cells = pd.to_numeric(C_obs["n_cells"], errors="coerce").to_numpy()
    df = pd.DataFrame({"celltype": C_obs["celltype"].astype(str).to_numpy(), "ge10": n_cells >= QC_MIN_CELLS})
    qc = df.groupby("celltype", sort=True).agg(n_pseudobulk_donors=("ge10", "size"), n_donors_ge10_cells=("ge10", "sum"))
    qc = qc.reset_index()
    qc.insert(0, "cohort", cohort)
    return qc


def load_genotype(
    cohort: str, data_root: str, stratum: str = "common", n_geno_pcs: int = 10, config_path: str | Path = DEFAULT_CONFIG_PATH
):
    """Load and re-key (to donor_id) the genotype AnnData for one cohort; also attaches precomputed genetic PCs to G.obsm["gPCs"]."""
    from cellink.io import read_pgen_zarr

    cohort_cfg = load_cohort(cohort, config_path)
    zarr_path = genotype_zarr_path(cohort, stratum, data_root)
    G = read_pgen_zarr(str(zarr_path))
    G.obs_names = G.obs_names.astype(str)
    rename_pvar_columns(G)

    s2g = load_sample2genotype(cohort_cfg)
    genotype_to_donor = dict(zip(s2g["genotype_id"], s2g["donor_uid"], strict=False))
    match_key = G.obs["iid"].astype(str) if "iid" in G.obs.columns else G.obs_names.to_series().astype(str)
    keep = match_key.map(lambda g: g in genotype_to_donor).to_numpy()
    G = G[keep].copy()
    matched_key = match_key[keep]
    G.obs["genotype_id"] = matched_key.values
    G.obs["donor_id"] = [genotype_to_donor[g] for g in matched_key]
    G.obs_names = G.obs["donor_id"].values
    G.obs_names_make_unique()

    if "sex" in G.obs.columns and not G.obs["sex"].notna().any():
        print("  NOTE: sex is entirely missing for this cohort's genotype data (e.g. G&H psam SEX=NA "
              "for all samples); not usable as a covariate or PLINK export field here.")

    attach_genetic_pcs(G, cohort_cfg, n_pcs=n_geno_pcs)
    return G


def sex_is_usable(G) -> bool:
    """Whether G.obs['sex'] has real signal; if usable and passing encode_sex=True, also call drop_donors_missing_sex(G) first."""
    return "sex" in G.obs.columns and G.obs["sex"].notna().any()


def drop_donors_missing_sex(G):
    """Drop donors with missing sex; needed only right before encode_sex=True on a tensorqtl wrapper, since run_tensorqtl rejects a sex covariate with missing values; not applied inside load_genotype, so non-sex-covariate callers keep the full donor set."""
    if "sex" not in G.obs.columns or not G.obs["sex"].notna().any():
        return G
    n_before = G.n_obs
    G = G[G.obs["sex"].notna()].copy()
    if G.n_obs < n_before:
        print(f"  dropped {n_before - G.n_obs} donor(s) with missing sex (needed for sex-covariate PLINK export)")
    return G


def attach_genetic_pcs(G, cohort_cfg: dict, n_pcs: int = 10) -> bool:
    """Attach precomputed genetic PCs to G.obsm["gPCs"]. Returns False if the configured path doesn't exist."""
    path = cohort_cfg.get("genetic_pcs")
    if not path or not Path(path).exists():
        print(f"  NOTE: no genetic_pcs file configured/found ({path}); gPCs not attached.")
        return False

    pcs = pd.read_csv(path, sep="\t", dtype={"#FID": str, "IID": str})
    pcs.columns = [c.lstrip("#") for c in pcs.columns]
    pcs = pcs.set_index("IID")
    pc_cols = [c for c in pcs.columns if c.startswith("PC")][:n_pcs]
    pcs = pcs[pc_cols]

    key = G.obs["genotype_id"].astype(str) if "genotype_id" in G.obs.columns else G.obs["iid"].astype(str)
    aligned = pcs.reindex(key.values)
    n_missing = aligned[pc_cols[0]].isna().sum()
    if n_missing:
        print(f"  WARNING: {n_missing}/{G.n_obs} donors have no genetic PCs in {path} (filling with 0).")
        aligned = aligned.fillna(0.0)
    G.obsm["gPCs"] = aligned.to_numpy()
    return True


_GENE_LOC_CACHE = {}


def attach_gene_positions(C) -> None:
    """Attach chrom/start/end (GRCh38) to C.var."""
    from cellink.tl.external import get_magma_gene_loc

    if "GRCh38" not in _GENE_LOC_CACHE:
        gene_loc_path = get_magma_gene_loc(genome_build="GRCh38")
        gene_loc = pd.read_csv(gene_loc_path, sep="\t", header=None, names=["ensembl_id", "chrom", "start", "end"])
        _GENE_LOC_CACHE["GRCh38"] = gene_loc.drop_duplicates("ensembl_id").set_index("ensembl_id")
    gene_loc = _GENE_LOC_CACHE["GRCh38"]

    ensembl_ids = C.var["ensembl_id"] if "ensembl_id" in C.var.columns else C.var_names.to_series()
    pos = gene_loc.reindex(ensembl_ids.values)
    C.var["chrom"] = pos["chrom"].astype(str).values
    C.var["start"] = pos["start"].values
    C.var["end"] = pos["end"].values


def _load_wholeatlas_expression(cohort: str, cohort_cfg: dict) -> "ad.AnnData":  # noqa: F821
    """Build a cell-count-weighted average pseudobulk across all per-celltype `{ct}.agg_mean.h5ad` files."""
    import anndata as ad
    import numpy as np

    celltypes = read_celltype_list(cohort_cfg)
    pb_dir = Path(cohort_cfg["pseudobulk_dir"])

    weighted_sum = None
    weight_total = None
    donor_index = None
    gene_index = None
    n_loaded = 0
    for ct in celltypes:
        h5ad_path = pb_dir / f"{ct}.agg_mean.h5ad"
        if not h5ad_path.exists():
            continue
        a = ad.read_h5ad(h5ad_path)
        a.obs_names = a.obs_names.astype(str)
        if "N_cells" not in a.obs:
            continue
        n_cells = a.obs["N_cells"].to_numpy(dtype=float)
        n_cells = np.nan_to_num(n_cells, nan=0.0)

        if donor_index is None:
            donor_index = a.obs_names
            gene_index = a.var_names
            weighted_sum = pd.DataFrame(0.0, index=donor_index, columns=gene_index)
            weight_total = pd.Series(0.0, index=donor_index)

        common_genes = gene_index.intersection(a.var_names)
        if len(common_genes) < len(gene_index):
            weighted_sum = weighted_sum.loc[:, common_genes]
            gene_index = common_genes

        x = a[:, common_genes].X
        x = x.toarray() if hasattr(x, "toarray") else np.asarray(x)
        df = pd.DataFrame(x, index=a.obs_names, columns=common_genes)
        w = pd.Series(n_cells, index=a.obs_names)

        # absent donors get zero weight
        all_donors = weighted_sum.index.union(a.obs_names)
        if len(all_donors) > len(weighted_sum.index):
            weighted_sum = weighted_sum.reindex(all_donors, fill_value=0.0)
            weight_total = weight_total.reindex(all_donors, fill_value=0.0)

        weighted_sum.loc[df.index, df.columns] += df.mul(w, axis=0)
        weight_total.loc[w.index] += w
        n_loaded += 1

    if n_loaded == 0:
        raise FileNotFoundError(f"No per-celltype .agg_mean.h5ad files found under {pb_dir} to build wholeatlas from")

    keep = weight_total > 0
    mean_expr = weighted_sum.loc[keep].div(weight_total.loc[keep], axis=0)
    a_out = ad.AnnData(X=mean_expr.to_numpy(), obs=pd.DataFrame(index=mean_expr.index), var=pd.DataFrame(index=mean_expr.columns))
    a_out.obs["N_cells"] = weight_total.loc[keep].to_numpy()
    print(f"[load_wholeatlas_expression] pooled {n_loaded}/{len(celltypes)} celltypes -> {a_out.n_obs} donors x {a_out.n_vars} genes")
    return a_out


def load_single_celltype_expression(cohort: str, celltype: str, s2g: pd.DataFrame | None = None):
    """Load one cell type's pseudobulk AnnData with donor_id/genotype_id attached and gene positions resolved; celltype="wholeatlas" means all cells, weighted across every celltype."""
    import anndata as ad

    cohort_cfg = load_cohort(cohort)
    if s2g is None:
        s2g = load_sample2genotype(cohort_cfg)
    donor_to_genotype = dict(zip(s2g["donor_uid"], s2g["genotype_id"], strict=False))

    if celltype == "wholeatlas":
        a = _load_wholeatlas_expression(cohort, cohort_cfg)
    else:
        h5ad_path = Path(cohort_cfg["pseudobulk_dir"]) / f"{celltype}.agg_mean.h5ad"
        a = ad.read_h5ad(h5ad_path)
    a.obs_names = a.obs_names.astype(str)
    has_genotype = a.obs_names.map(donor_to_genotype).notna()
    a = a[has_genotype].copy()
    a.obs["donor_id"] = a.obs_names.values
    a.obs["genotype_id"] = a.obs_names.map(donor_to_genotype).values
    a.obs["celltype"] = celltype
    a.obs["n_cells"] = a.obs["N_cells"].values if "N_cells" in a.obs else float("nan")

    attach_gene_positions(a)
    return a


def load_hidata_for_celltype(cohort: str, celltype: str, data_root: str):
    """Load one cell type's slice of the shared, once-built cohort HiData (see hidata_construction/build_hidata.py); read_zarr_hd reads G/C lazily so selecting one cell type here never materializes any other cell type's data."""
    from cellink.io import read_zarr_hd

    path = hidata_path(cohort, data_root)
    if not path.exists():
        raise FileNotFoundError(
            f"{path} not found; build it first via "
            f"scripts/hidata_construction/build_hidata.py --cohort {cohort}"
        )
    hd = read_zarr_hd(str(path))
    return hd.sel(C_obs=(hd.C.obs["celltype"] == celltype).to_numpy())

