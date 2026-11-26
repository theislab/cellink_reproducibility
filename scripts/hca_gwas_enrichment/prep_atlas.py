#!/usr/bin/env python3
from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).parent))
from pipeline_lib.io_utils import (
    atlas_load_kwargs, load_atlas, read_atlas_cache, subset_condition, write_atlas_cache,
)
from pipeline_lib.sldsc_step import (
    CHROMOSOMES, CONTROL, FLAVORS, REFERENCE_BUILD, finish_control, ldsc_runner, run_ldscore_part,
    sclinker_genescores, specificity_scores, write_binary_genesets, write_cts,
)

CONFIG_DIR = Path(__file__).parent / "configs"
logger = logging.getLogger("prep_atlas")


def cache(a):
    cfg_all = yaml.safe_load(open(a.atlases_config))
    cfg, defaults = cfg_all["atlases"][a.atlas], cfg_all.get("defaults", {})
    adata = load_atlas(h5ad_path=Path(a.atlas_dir) / cfg["h5ad"], **atlas_load_kwargs(cfg, defaults))
    if a.cell_types:
        missing = set(a.cell_types) - set(adata.obs["cell_type"])
        if missing:
            raise ValueError(f"--cell_types not in atlas: {sorted(missing)}")
        adata = adata[adata.obs["cell_type"].isin(a.cell_types)].copy()
    write_atlas_cache(adata, a.out)


def gene_coords(a):
    from cellink.tl.external import generate_gene_coord_file

    tmp = a.out.with_name(a.out.name + ".part")
    generate_gene_coord_file(
        tmp, genome_build=REFERENCE_BUILD, gene_identifier_mode="name", remove_version_suffix=True,
        add_chr_prefix=True, overwrite=True,
    )
    tmp.rename(a.out)


def scores(a):
    cfg_all = yaml.safe_load(open(a.atlases_config))
    cfg, defaults = cfg_all["atlases"][a.atlas], cfg_all.get("defaults", {})
    floor = cfg.get("min_cells_per_celltype", defaults.get("min_cells_per_celltype", 50))
    sub = subset_condition(read_atlas_cache(a.atlas_h5ad), a.condition)
    counts = sub.obs["cell_type"].value_counts()
    sub = sub[sub.obs["cell_type"].isin(counts[counts >= floor].index)].copy()
    logger.info(f"{a.condition}: {sub.n_obs:,} cells, {sub.obs['cell_type'].nunique()} cell types")
    a.prep_dir.mkdir(parents=True, exist_ok=True)
    if a.source == "specificity":
        adata_filtered, spec = specificity_scores(sub)
        write_binary_genesets(spec, adata_filtered, a.prep_dir / "genesets_binary")
        spec.to_csv(a.prep_dir / "specificity_scores.csv")
    else:
        sclinker_genescores(sub).to_csv(a.prep_dir / "sclinker_genescores.csv")


def ldscores(a):
    from cellink.resources import get_1000genomes_plink_files

    plink_dir, plink_prefix = get_1000genomes_plink_files(config_path="1000genomes", population="EUR")
    run_ldscore_part(
        a.flavor, a.prep_dir, str(a.gene_coords.resolve()), str(plink_dir), plink_prefix,
        ldsc_runner(a.singularity_image), part=a.part, nparts=a.nparts, threads=a.threads,
        chromosomes=a.chromosomes,
    )
    if a.done:
        a.done.write_text(f"{a.flavor} part {a.part}/{a.nparts}\n")


def cts(a):
    write_cts(a.flavor, a.prep_dir, chromosomes=a.chromosomes)


def control(a):
    finish_control(a.prep_dir, chromosomes=a.chromosomes)


def parse_args():
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="step", required=True)
    s = sub.add_parser("cache", help="load_atlas once and write the capped counts")
    s.add_argument("--atlas", required=True)
    s.add_argument("--atlas_dir", required=True, help="download_hca_atlases.py output dir")
    s.add_argument("--atlases_config", default=str(CONFIG_DIR / "atlases.yaml"))
    s.add_argument("--cell_types", nargs="*", default=None, help="keep only these (tests)")
    s.add_argument("--out", type=Path, required=True)
    s = sub.add_parser("gene_coords", help="GRCh37 gene coordinates for the 1000G annotations")
    s.add_argument("--out", type=Path, required=True)
    s = sub.add_parser("scores", help="per-gene scores of one source")
    s.add_argument("--source", choices=["specificity", "sclinker"], required=True)
    s.add_argument("--atlas", required=True)
    s.add_argument("--atlases_config", default=str(CONFIG_DIR / "atlases.yaml"))
    s.add_argument("--atlas_h5ad", type=Path, required=True)
    s.add_argument("--condition", default="normal")
    s.add_argument("--prep_dir", type=Path, required=True, help="sldsc_prep/<condition>")
    for name in ("ldscores", "cts"):
        s = sub.add_parser(name)
        if name == "cts":
            s.add_argument("--flavor", choices=FLAVORS, required=True)
        s.add_argument("--prep_dir", type=Path, required=True)
        s.add_argument("--chromosomes", type=int, nargs="+", default=list(CHROMOSOMES))
    s = sub.add_parser("control", help="check and record the control LD scores")
    s.add_argument("--prep_dir", type=Path, required=True)
    s.add_argument("--chromosomes", type=int, nargs="+", default=list(CHROMOSOMES))
    s = sub.choices["ldscores"]
    s.add_argument("--flavor", choices=(*FLAVORS, CONTROL), required=True)
    s.add_argument("--gene_coords", type=Path, required=True)
    s.add_argument("--singularity_image", required=True)
    s.add_argument("--part", type=int, default=0)
    s.add_argument("--nparts", type=int, default=1)
    s.add_argument("--threads", type=int, default=8)
    s.add_argument("--done", type=Path, default=None)
    return p.parse_args()


def main():
    logging.basicConfig(level=logging.INFO, format="%(asctime)s  %(levelname)s  %(name)s: %(message)s",
                        stream=sys.stdout, force=True)
    a = parse_args()
    {"cache": cache, "gene_coords": gene_coords, "scores": scores, "ldscores": ldscores, "cts": cts,
     "control": control}[a.step](a)
    logger.info(f"{a.step} done")


if __name__ == "__main__":
    main()
