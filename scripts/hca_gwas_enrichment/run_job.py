#!/usr/bin/env python3
from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from pipeline_lib.combine_step import (
    build_safe_to_real_ctmap, combine_methods, remap_sldsc_names,
    scdrs_pvals_from_ct_results, seismic_pvals_from_assoc, sldsc_pvals_from_results,
)
from pipeline_lib.gwas_ldsc_utils import standardise_gwas_for_ldsc, write_std_gwas
from pipeline_lib.io_utils import read_atlas_cache, retry_on_error, subset_condition
from pipeline_lib.sldsc_step import FLAVORS, ldsc_runner

logger = logging.getLogger("run_job")
GENOME_BUILD = "GRCh38"


def magma(a):
    from pipeline_lib.magma_step import get_magma_genes_out

    get_magma_genes_out(
        gwas_id=a.gwas_id, n_samples=a.n_samples, magma_bin=a.magma_bin, genome_build=GENOME_BUILD,
        out_dir=a.trait_dir, trait=a.trait, n_jobs=a.threads,
    )


def scdrs(a):
    from pipeline_lib.magma_step import build_gene_set
    from pipeline_lib.scdrs_step import run_scdrs_for_trait

    gene_set = build_gene_set(a.genes_out, a.trait, a.magma_top_n)
    sub = subset_condition(read_atlas_cache(a.atlas_h5ad), a.condition)
    score_df, ct = run_scdrs_for_trait(sub, gene_set, a.trait, n_ctrl=a.n_ctrl)
    cols = ["raw_score", "norm_score", "pval", "nlog10_pval", "zscore"]
    score_df[cols].to_csv(a.trait_dir / f"scdrs_{a.condition}_scores.csv.gz")
    ct.to_csv(a.trait_dir / f"scdrs_{a.condition}_ct.csv")


def seismic(a):
    from pipeline_lib.seismic_step import run_seismic_for_trait

    sub = subset_condition(read_atlas_cache(a.atlas_h5ad), a.condition)
    assoc = run_seismic_for_trait(sub, a.genes_out)
    assoc.to_csv(a.trait_dir / f"seismic_{a.condition}_assoc.csv", index=False)


def munge(a):
    from cellink.resources import get_gwas_catalog_study_summary_stats
    from cellink.tl.external import munge_sumstats

    gwas_df = retry_on_error(get_gwas_catalog_study_summary_stats, a.gwas_id, genome_build=GENOME_BUILD)
    gwas_std, signed = standardise_gwas_for_ldsc(gwas_df)
    if "SNP" not in gwas_std.columns or "P" not in gwas_std.columns:
        raise ValueError(f"Could not standardise {a.gwas_id} for LDSC: {list(gwas_std.columns)[:15]}")
    if signed is None:
        raise ValueError(f"{a.gwas_id} has no signed statistic (BETA/OR/Z), which munge_sumstats.py needs")
    std_path = a.trait_dir / f"{a.gwas_id}_std.tsv.gz"
    write_std_gwas(gwas_std, std_path)
    tmp_prefix = str((a.trait_dir / f"{a.gwas_id}_munging").resolve())
    munge_sumstats(
        sumstats_file=str(std_path.resolve()), out_prefix=tmp_prefix, n_samples=a.n_samples,
        merge_alleles=None, info_min=0.9, maf_min=0.01, signed_sumstats=signed,
        drop_allna_columns=True, run=True, runner=ldsc_runner(a.singularity_image),
    )
    std_path.unlink()
    Path(f"{tmp_prefix}.sanitized_input.tsv").unlink(missing_ok=True)
    Path(f"{tmp_prefix}.log").rename(a.trait_dir / f"{a.gwas_id}_munged.log")
    Path(f"{tmp_prefix}.sumstats.gz").rename(a.trait_dir / f"{a.gwas_id}_munged.sumstats.gz")


def sldsc(a):
    from cellink.resources import get_1000genomes_ld_scores, get_1000genomes_ld_weights
    from pipeline_lib.sldsc_step import run_heritability_regression

    runner = ldsc_runner(a.singularity_image)
    ld_path, ld_pref = get_1000genomes_ld_scores(config_path="1000genomes", population="EUR", return_path=True)
    w_path, w_pref = get_1000genomes_ld_weights(config_path="1000genomes", population="EUR", return_path=True)
    for flavor in a.flavors:
        df = run_heritability_regression(
            cts_txt=str(a.prep_dir / f"cts_{flavor}.txt"), sumstats_file=str(a.munged.resolve()),
            out_prefix=str((a.trait_dir / f"sldsc_{flavor}_{a.condition}_h2").resolve()),
            ref_ld_chr=str(Path(ld_path) / ld_pref), w_ld_chr=str(Path(w_path) / w_pref),
            runner=runner, max_workers=a.threads,
        )
        df.to_csv(a.trait_dir / f"sldsc_{flavor}_{a.condition}_results.csv", index=False)


def combine(a):
    d, c = a.trait_dir, a.condition
    ct = pd.read_csv(d / f"scdrs_{c}_ct.csv", index_col=0)
    assoc = pd.read_csv(d / f"seismic_{c}_assoc.csv")
    method_pvals = {"scDRS": scdrs_pvals_from_ct_results(ct), "Seismic": seismic_pvals_from_assoc(assoc)}
    safe_to_real = build_safe_to_real_ctmap(ct.index.dropna().tolist())
    for flavor in FLAVORS:
        df = remap_sldsc_names(pd.read_csv(d / f"sldsc_{flavor}_{c}_results.csv"), safe_to_real)
        method_pvals[f"SLDSC_{flavor}"] = sldsc_pvals_from_results(df, f"SLDSC_{flavor}")
    ref = set(method_pvals["scDRS"].index)
    for name, pv in method_pvals.items():
        if set(pv.index) != ref:
            raise ValueError(f"{name} cell types differ from scDRS's: {sorted(set(pv.index) ^ ref)[:10]}")
    combined = combine_methods(method_pvals)
    combined.to_csv(d / f"combined_cauchy_{c}.csv")
    combined.to_csv(d / "combined_cauchy.csv")
    logger.info(f"combined_cauchy.csv: {len(combined)} cell types")


def parse_args():
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="step", required=True)
    steps = {}
    for name in ("magma", "scdrs", "seismic", "munge", "sldsc", "combine"):
        s = sub.add_parser(name)
        s.add_argument("--trait_dir", type=Path, required=True)
        s.add_argument("--threads", type=int, default=1)
        steps[name] = s
    for name in ("magma", "scdrs", "seismic"):
        steps[name].add_argument("--trait", required=True)
    for name in ("magma", "munge"):
        steps[name].add_argument("--gwas_id", required=True)
        steps[name].add_argument("--n_samples", type=int, required=True)
    for name in ("scdrs", "seismic"):
        steps[name].add_argument("--atlas_h5ad", type=Path, required=True)
        steps[name].add_argument("--genes_out", required=True)
    for name in ("scdrs", "seismic", "sldsc", "combine"):
        steps[name].add_argument("--condition", default="normal")
    for name in ("munge", "sldsc"):
        steps[name].add_argument("--singularity_image", required=True)
    steps["magma"].add_argument("--magma_bin", required=True, help="MAGMA v1.10 binary")
    steps["scdrs"].add_argument("--magma_top_n", type=int, default=1000)
    steps["scdrs"].add_argument("--n_ctrl", type=int, default=1000)
    steps["sldsc"].add_argument("--munged", type=Path, required=True)
    steps["sldsc"].add_argument("--prep_dir", type=Path, required=True, help="sldsc_prep/<condition>")
    steps["sldsc"].add_argument("--flavors", nargs="+", choices=FLAVORS, default=list(FLAVORS))
    return p.parse_args()


def main():
    logging.basicConfig(level=logging.INFO, format="%(asctime)s  %(levelname)s  %(name)s: %(message)s",
                        stream=sys.stdout, force=True)
    a = parse_args()
    a.trait_dir.mkdir(parents=True, exist_ok=True)
    {"magma": magma, "scdrs": scdrs, "seismic": seismic, "munge": munge, "sldsc": sldsc, "combine": combine}[a.step](a)
    logger.info(f"{a.step} done")


if __name__ == "__main__":
    main()
