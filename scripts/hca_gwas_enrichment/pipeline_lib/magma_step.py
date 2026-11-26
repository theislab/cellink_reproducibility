from __future__ import annotations

import logging
import shutil
from pathlib import Path

import pandas as pd

from cellink.resources import get_gwas_catalog_study_summary_stats
from cellink.tl.external import download_magma_references, run_magma_pipeline

from .io_utils import retry_on_error

logger = logging.getLogger(__name__)

GWAS_COL_MAP = {
    "chromosome": "CHR",
    "base_pair_location": "BP",
    "p_value": "P",
    "P-value": "P",
    "P_SLEEPDURATION": "P",
}

# run_magma_pipeline's expected column names
_RAW_COL_ALIASES = {
    "chromosome": ["Chromosome", "CHR"],
    "base_pair_location": ["Position", "BP"],
    "effect_allele": ["Allele1", "EA"],
    "other_allele": ["Allele2", "NEA"],
}


def _normalize_raw_gwas_columns(df: pd.DataFrame) -> pd.DataFrame:
    rename = {}
    for target, sources in _RAW_COL_ALIASES.items():
        if target in df.columns:
            continue
        for src in sources:
            if src in df.columns:
                rename[src] = target
                break
    return df.rename(columns=rename) if rename else df


def get_magma_genes_out(
    gwas_id: str,
    n_samples: int,
    magma_bin: str,
    genome_build: str,
    out_dir: Path,
    trait: str,
    n_jobs: int = 1,
) -> str:
    """Runs the MAGMA gene-level test on one GWAS; returns the .genes.out path."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    out_prefix = str(out_dir / f"{trait.lower()}_magma")

    logger.info(f"Loading GWAS summary stats: {gwas_id} (n={n_samples:,}, {genome_build})")
    gwas_df = retry_on_error(get_gwas_catalog_study_summary_stats, gwas_id, genome_build=genome_build)
    logger.info(f"  {len(gwas_df):,} variants")
    gwas_df = _normalize_raw_gwas_columns(gwas_df)

    rsid_candidates = ["rsid", "hm_rsid", "rs_id", "rsID", "variant_id", "SNP"]
    snp_col = next((c for c in rsid_candidates if c in gwas_df.columns and gwas_df[c].notna().any()), None)

    common = dict(
        output_prefix=out_prefix,
        genome_build=genome_build,
        gene_id_type="gene_name",
        window_size=(35, 10),
        n_samples=n_samples,
        col_mapping=GWAS_COL_MAP,
        config_file="magma",
        magma_bin=magma_bin,
        n_jobs=n_jobs,
        seed=1,
    )
    if snp_col is not None:
        if snp_col != "SNP":
            gwas_df = gwas_df.rename(columns={snp_col: "SNP"})
        result = run_magma_pipeline(gwas_df, ld_source="reference_panel", reference_panel="EUR", **common)
    else:
        logger.warning(f"  No rsID column for {gwas_id}, falling back to CHR_POS bim matching")
        result = run_magma_pipeline(
            gwas_df, ld_source="external", external_ld_prefix=_make_chrpos_bim(out_dir, genome_build), **common,
        )
    for ext in (".snp_loc.txt", ".p_val.txt"):
        Path(out_prefix + ext).unlink(missing_ok=True)
    logger.info(f"MAGMA done -> {result}")
    return str(result)


def _make_chrpos_bim(out_dir: Path, genome_build: str) -> str:
    """Rewrite MAGMA's combined 1000G EUR .bim to CHR_POS_A1_A2 IDs (cached)."""
    if genome_build != "GRCh37":
        # g1000_eur.bim is GRCh37
        raise ValueError(f"CHR_POS matching needs GRCh37 GWAS positions (g1000_eur.bim), got {genome_build}")
    new_bim = out_dir / "g1000_eur_chrpos.bim"
    new_prefix = str(new_bim)[: -len(".bim")]
    if new_bim.exists():
        return new_prefix

    _, ref_prefix = download_magma_references(
        genome_build=genome_build, reference_panel="EUR", gene_id_type="gene_name", config_file="magma",
    )
    ref_prefix = Path(ref_prefix)
    bim = pd.read_csv(ref_prefix.with_suffix(".bim"), sep="\t", header=None,
                      names=["CHR", "SNP", "CM", "BP", "A1", "A2"], dtype=str)
    bim["SNP"] = bim["CHR"] + "_" + bim["BP"] + "_" + bim["A1"].str.upper() + "_" + bim["A2"].str.upper()
    bim.to_csv(new_bim, sep="\t", index=False, header=False)

    for ext in (".bed", ".fam"):
        src = ref_prefix.with_suffix(ext)
        dst = new_bim.with_suffix(ext)
        if src.exists() and not dst.exists():
            try:
                dst.symlink_to(src.resolve())
            except OSError:
                shutil.copy2(src, dst)
    return new_prefix


def build_gene_set(genes_out: str, trait: str, top_n: int) -> dict:
    df = pd.read_csv(genes_out, sep=r"\s+")
    top = df.nsmallest(top_n, "P") if "P" in df.columns else df.head(top_n)
    logger.info(f"  Gene set '{trait}': {len(top)} genes")
    return {trait: (top["GENE"].tolist(), top["ZSTAT"].tolist())}
