#!/usr/bin/env python3
from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

from cellink.resources import (
    get_1000genomes_ld_scores, get_1000genomes_ld_weights, get_1000genomes_plink_files,
    get_gwas_catalog_study_summary_stats,
)
from cellink.resources._utils import get_data_home
from cellink.tl.external import download_magma_references

logger = logging.getLogger("fetch_references")

CACHEABLE = [
    "magma_references/NCBI38.gene.loc",
    "magma_references/GRCh38_gene_name_primary_assembly.gene.loc",
    "magma_references/g1000_eur.bed",
    "magma_references/g1000_eur.bim",
    "magma_references/g1000_eur.fam",
    "magma_references/g1000_eur.synonyms",
    "1000genomes_ld_scores_EUR/1000G_Phase3_baselineLD_v2.2_ldscores.tgz",
    "1000genomes_ld_weights_EUR/1000G_Phase3_weights_hm3_no_MHC.tgz",
    "1000genomes_plink_EUR/1000G_Phase3_plinkfiles.tgz",
]


def link_from_caches(data_home: Path, caches: list[Path]) -> list[str]:
    """Symlinks files cellink would otherwise download from caches into data_home."""
    lines = []
    for rel in CACHEABLE:
        dest = data_home / rel
        src = next((c / rel for c in caches if (c / rel).is_file()), None)
        if dest.exists() or src is None:
            lines.append(f"{rel}\t{'present' if dest.exists() else 'download'}")
            continue
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.symlink_to(src.resolve())
        lines.append(f"{rel}\tlinked from {src.resolve()}")
    return lines


def main():
    logging.basicConfig(level=logging.INFO, format="%(asctime)s  %(levelname)s  %(name)s: %(message)s",
                        stream=sys.stdout, force=True)
    p = argparse.ArgumentParser()
    p.add_argument("--cache_dirs", type=Path, nargs="*", default=[], help="other CELLINK_DATA folders")
    p.add_argument("--gwas_ids", nargs="+", required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()

    data_home = get_data_home()
    lines = link_from_caches(data_home, [c for c in a.cache_dirs if c.is_dir()])
    gene_loc, magma_ref = download_magma_references(
        genome_build="GRCh38", reference_panel="EUR", gene_id_type="gene_name", config_file="magma",
    )
    ld_path, ld_prefix = get_1000genomes_ld_scores(config_path="1000genomes", population="EUR", return_path=True)
    w_path, w_prefix = get_1000genomes_ld_weights(config_path="1000genomes", population="EUR", return_path=True)
    plink_dir, plink_prefix = get_1000genomes_plink_files(config_path="1000genomes", population="EUR")
    lines += [
        f"magma_gene_loc\t{gene_loc}", f"magma_ld_reference\t{magma_ref}",
        f"ldsc_baseline\t{Path(ld_path) / ld_prefix}", f"ldsc_weights\t{Path(w_path) / w_prefix}",
        f"plink_1000G_EUR\t{Path(plink_dir) / plink_prefix}",
    ]
    for gwas_id in a.gwas_ids:
        path = get_gwas_catalog_study_summary_stats(gwas_id, genome_build="GRCh38", return_path=True)
        lines.append(f"{gwas_id}\t{path}")
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(f"CELLINK_DATA\t{data_home}\n" + "\n".join(lines) + "\n")
    logger.info("references ready:\n" + a.out.read_text())


if __name__ == "__main__":
    main()
