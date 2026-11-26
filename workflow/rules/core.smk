import csv
import sys

CORE = config.get("core", {})
CORE_COHORTS = config["cohorts"]
CORE_PERM_COHORTS = CORE.get("cis_permutation_cohorts", ["ukb_european"])
CORE_COLOC_COHORTS = CORE.get("coloc_cohorts", ["ukb_european"])
CORE_ACAT_COHORTS = ["ukb_european", "gh_combined"]
CORE_ENCODING = CORE.get("genotype_encoding", "2bit")
CORE_XCL2_ANCHOR = "1:168544200:A:G"
CORE_RESOLVED_TRANS = "scripts/common/resolved_trans_scan_variants.csv"
CORE_ONEK1K = "data/external/onek1k_cellink_data"
CORE_R = ' export PATH="$(dirname $PY):$PATH" &&'
CORE_COHORT_RE = "ukb_european|gh_pakistani|gh_bangladeshi"
CORE_CT_RE = "[^/]+"

sys.path.insert(0, "scripts/common")
from gwas_traits import DISEASE_TRAITS

CORE_TRAITS = DISEASE_TRAITS["ukb"]
CORE_SUMSTATS = [f"data/gwas_enrichment/disease_sumstats/{t}.{a}.tsv.gz" for t, a in CORE_TRAITS.items()]


def core_celltypes(cohort):
    """QC-passing cell types of a cohort, read after its HiData checkpoint."""
    if cohort == "gh_combined":
        return sorted(set(core_celltypes("gh_pakistani")) & set(core_celltypes("gh_bangladeshi")))
    qc = checkpoints.core_build_hidata.get(cohort=cohort).output.qc
    with open(qc) as f:
        return sorted(r["celltype"] for r in csv.DictReader(f) if r["passes_qc"] == "True")


def core_eqtl(cohort, mode="cis_nominal"):
    suffix = "" if mode == "cis_nominal" else f"_{mode}"
    return [f"data/eqtl/{cohort}/{ct}/tensorqtl{suffix}.parquet" for ct in core_celltypes(cohort)]


def core_resolved_trans_inputs(wildcards):
    with open(CORE_RESOLVED_TRANS) as f:
        rows = list(csv.DictReader(f))
    cohorts = sorted({r["cohort"] for r in rows if r["celltype"] != "wholeatlas"})
    out = [f"data/hidata/{c}.hd.zarr" for c in cohorts]
    if any(r["celltype"] == "wholeatlas" for r in rows):
        out.append("data/genotypes/ukb_european/common.zarr")
    return out


def core_mem(ukb_mb, gh_mb):
    return lambda wildcards, attempt: (ukb_mb if wildcards.cohort == "ukb_european" else gh_mb) * attempt


def core_perm_threads(wildcards):
    return 8


def core_universe_celltype(cohort):
    cts = core_celltypes(cohort)
    return "B_exhausted" if "B_exhausted" in cts else cts[0]


rule core_convert_genotypes:
    wildcard_constraints:
        cohort=CORE_COHORT_RE,
    output:
        zarr=directory("data/genotypes/{cohort}/common.zarr"),
        manifest="data/genotypes/{cohort}/common.manifest.json",
    log:
        "data/logs/smk/core_convert_genotypes/{cohort}.log",
    threads: 4
    resources:
        queue="normal",
        mem_mb=lambda wildcards, attempt: 32000 * attempt,
        runtime=600,
    params:
        encoding=CORE_ENCODING,
    shell:
        ENV + " $PY scripts/hidata_construction/convert_pgen_to_zarr.py --cohort {wildcards.cohort}"
        " --stratum common --genotype-encoding {params.encoding} --overwrite > {log} 2>&1"


checkpoint core_build_hidata:
    wildcard_constraints:
        cohort=CORE_COHORT_RE,
    input:
        "data/genotypes/{cohort}/common.zarr",
    output:
        hd=directory("data/hidata/{cohort}.hd.zarr"),
        qc="data/hidata/{cohort}.celltype_qc.csv",
    log:
        "data/logs/smk/core_build_hidata/{cohort}.log",
    threads: 2
    resources:
        queue="long",
        mem_mb=lambda wildcards, attempt: 160000 * attempt,
        runtime=2880,
    shell:
        ENV + " $PY scripts/hidata_construction/build_hidata.py --cohort {wildcards.cohort}"
        " --stratum common --overwrite > {log} 2>&1"


rule core_donor_qc_table:
    input:
        expand("data/hidata/{cohort}.celltype_qc.csv", cohort=CORE_COHORTS),
    output:
        "data/eqtl/_supplementary/donor_qc_by_celltype.csv",
    log:
        "data/logs/smk/core_donor_qc_table/all.log",
    params:
        cohorts=" ".join(CORE_COHORTS),
    threads: 1
    resources:
        queue="normal",
        mem_mb=2000,
        runtime=30,
    shell:
        ENV + " $PY scripts/eqtl_mapping/donor_qc_by_celltype.py --cohorts {params.cohorts} > {log} 2>&1"


rule core_eqtl_cis_nominal:
    wildcard_constraints:
        cohort=CORE_COHORT_RE,
        celltype=CORE_CT_RE,
    input:
        "data/hidata/{cohort}.hd.zarr",
    output:
        parquet="data/eqtl/{cohort}/{celltype}/tensorqtl.parquet",
        manifest="data/eqtl/{cohort}/{celltype}/tensorqtl.manifest.json",
    log:
        "data/logs/smk/core_eqtl_cis_nominal/{cohort}/{celltype}.log",
    threads: 2
    resources:
        queue="long",
        mem_mb=core_mem(192000, 96000),
        runtime=1440,
    shell:
        ENV + " $PY scripts/eqtl_mapping/run_eqtl_tool.py --cohort {wildcards.cohort} --celltype {wildcards.celltype}"
        " --tool tensorqtl --tensorqtl-mode cis_nominal --overwrite > {log} 2>&1"


rule core_eqtl_cis:
    wildcard_constraints:
        cohort=CORE_COHORT_RE,
        celltype=CORE_CT_RE,
    input:
        "data/hidata/{cohort}.hd.zarr",
    output:
        parquet="data/eqtl/{cohort}/{celltype}/tensorqtl_cis.parquet",
        manifest="data/eqtl/{cohort}/{celltype}/tensorqtl_cis.manifest.json",
    log:
        "data/logs/smk/core_eqtl_cis/{cohort}/{celltype}.log",
    threads: core_perm_threads
    resources:
        queue="week",
        mem_mb=core_mem(192000, 96000),
        runtime=4320,
    shell:
        ENV + CORE_R + " $PY scripts/eqtl_mapping/run_eqtl_tool.py --cohort {wildcards.cohort}"
        " --celltype {wildcards.celltype} --tool tensorqtl --tensorqtl-mode cis --overwrite > {log} 2>&1"


rule core_eqtl_cis_independent:
    wildcard_constraints:
        cohort=CORE_COHORT_RE,
        celltype=CORE_CT_RE,
    input:
        hd="data/hidata/{cohort}.hd.zarr",
        cis="data/eqtl/{cohort}/{celltype}/tensorqtl_cis.parquet",
    output:
        parquet="data/eqtl/{cohort}/{celltype}/tensorqtl_cis_independent.parquet",
        manifest="data/eqtl/{cohort}/{celltype}/tensorqtl_cis_independent.manifest.json",
    log:
        "data/logs/smk/core_eqtl_cis_independent/{cohort}/{celltype}.log",
    threads: core_perm_threads
    resources:
        queue="week",
        mem_mb=core_mem(192000, 96000),
        runtime=8640,
    shell:
        ENV + CORE_R + " $PY scripts/eqtl_mapping/run_eqtl_tool.py --cohort {wildcards.cohort}"
        " --celltype {wildcards.celltype} --tool tensorqtl --tensorqtl-mode cis_independent --overwrite > {log} 2>&1"


rule core_meta_gh:
    wildcard_constraints:
        celltype=CORE_CT_RE,
    input:
        pak="data/eqtl/gh_pakistani/{celltype}/tensorqtl.parquet",
        ban="data/eqtl/gh_bangladeshi/{celltype}/tensorqtl.parquet",
    output:
        "data/eqtl/gh_combined/{celltype}/tensorqtl.parquet",
    log:
        "data/logs/smk/core_meta_gh/{celltype}.log",
    threads: 4
    resources:
        queue="normal",
        mem_mb=lambda wildcards, attempt: 48000 * attempt,
        runtime=240,
    shell:
        ENV + " $PY scripts/eqtl_mapping/meta_analyze_gh_ancestry.py --celltype {wildcards.celltype}"
        " --overwrite > {log} 2>&1"


rule core_acat_qvalue:
    wildcard_constraints:
        cohort="ukb_european|gh_combined",
    input:
        lambda w: core_eqtl(w.cohort),
    output:
        "data/eqtl/{cohort}/acat_qvalue_all_celltypes.parquet",
    log:
        "data/logs/smk/core_acat_qvalue/{cohort}.log",
    params:
        celltypes=lambda w: " ".join(core_celltypes(w.cohort)),
    threads: 4
    resources:
        queue="normal",
        mem_mb=lambda wildcards, attempt: 32000 * attempt,
        runtime=240,
    shell:
        ENV + CORE_R + " $PY scripts/eqtl_mapping/aggregate_acat_qvalue.py --cohort {wildcards.cohort}"
        " --celltypes {params.celltypes} --overwrite > {log} 2>&1"


rule core_egene_counts:
    wildcard_constraints:
        cohort=CORE_COHORT_RE + "|gh_combined",
    input:
        lambda w: core_eqtl(w.cohort),
    output:
        "data/finemap/_supplementary/egene_counts_by_celltype_{cohort}.csv",
    log:
        "data/logs/smk/core_egene_counts/{cohort}.log",
    params:
        celltypes=lambda w: " ".join(core_celltypes(w.cohort)),
    threads: 2
    resources:
        queue="normal",
        mem_mb=16000,
        runtime=120,
    shell:
        ENV + " $PY scripts/eqtl_mapping/compute_egene_counts_by_celltype.py --cohort {wildcards.cohort}"
        " --celltypes {params.celltypes} --overwrite > {log} 2>&1"


rule core_egene_set_cache:
    input:
        lambda w: [f for c in CORE_COHORTS + ["gh_combined"] for f in core_eqtl(c)],
    output:
        "data/gwas_enrichment/coloc_scan/_egene_set_cache.csv",
    log:
        "data/logs/smk/core_egene_set_cache/all.log",
    threads: 2
    resources:
        queue="normal",
        mem_mb=16000,
        runtime=240,
    shell:
        ENV + " $PY scripts/eqtl_mapping/compute_egene_set_cache.py --overwrite > {log} 2>&1"


rule core_susie_topn:
    wildcard_constraints:
        cohort=CORE_COHORT_RE,
        celltype=CORE_CT_RE,
    input:
        hd="data/hidata/{cohort}.hd.zarr",
        eqtl="data/eqtl/{cohort}/{celltype}/tensorqtl.parquet",
    output:
        cs="data/finemap/{cohort}/{celltype}/susie_credible_sets.parquet",
        raw="data/finemap/{cohort}/{celltype}/susie_raw.pickle",
    log:
        "data/logs/smk/core_susie_topn/{cohort}/{celltype}.log",
    threads: 4
    resources:
        queue="normal",
        mem_mb=core_mem(192000, 96000),
        runtime=720,
    shell:
        ENV + " $PY scripts/finemap_and_scooby/finemap/run_susie_finemap.py --cohort {wildcards.cohort}"
        " --celltype {wildcards.celltype} --gene-selection top-n --n-genes 50 --overwrite > {log} 2>&1"


rule core_susie_expanded:
    wildcard_constraints:
        cohort=CORE_COHORT_RE,
        celltype=CORE_CT_RE,
    input:
        hd="data/hidata/{cohort}.hd.zarr",
        eqtl="data/eqtl/{cohort}/{celltype}/tensorqtl.parquet",
    output:
        cs="data/finemap_genomewide_expanded/{cohort}/{celltype}/susie_credible_sets.parquet",
        raw="data/finemap_genomewide_expanded/{cohort}/{celltype}/susie_raw.pickle",
    log:
        "data/logs/smk/core_susie_expanded/{cohort}/{celltype}.log",
    threads: 4
    resources:
        queue="long",
        mem_mb=core_mem(192000, 96000),
        runtime=2880,
    shell:
        ENV + " $PY scripts/finemap_and_scooby/finemap/run_susie_finemap.py --cohort {wildcards.cohort}"
        " --celltype {wildcards.celltype} --gene-selection genomewide-significant --sig-threshold 5e-8"
        " --overwrite > {log} 2>&1"


rule core_dense_trans_xcl2_anchor:
    input:
        "data/genotypes/ukb_european/common.zarr",
    output:
        "data/finemap/ukb_european/wholeatlas/_dense_trans_scan/xcl2_anchor_variant_dense_trans_scan.csv",
    log:
        "data/logs/smk/core_dense_trans_xcl2_anchor/ukb_european.log",
    params:
        variant=CORE_XCL2_ANCHOR,
    threads: 2
    resources:
        queue="normal",
        mem_mb=lambda wildcards, attempt: 48000 * attempt,
        runtime=360,
    shell:
        ENV + " $PY scripts/finemap_and_scooby/finemap/dense_trans_scan_lead_variant.py --variant {params.variant}"
        " --cohort ukb_european --celltype wholeatlas --gene-of-interest ENSG00000181638 --out-csv {output}"
        " > {log} 2>&1"


rule core_dense_trans_resolved:
    input:
        variants=CORE_RESOLVED_TRANS,
        data=core_resolved_trans_inputs,
    output:
        scans="data/finemap/_supplementary/_resolved_variant_trans_scans/resolved_variant_dense_trans_scans.parquet",
        summary="data/finemap/_supplementary/xcl1_xcl2_strategy_resolved_trans_scan_summary.csv",
    log:
        "data/logs/smk/core_dense_trans_resolved/all.log",
    threads: 2
    resources:
        queue="normal",
        mem_mb=lambda wildcards, attempt: 64000 * attempt,
        runtime=720,
    shell:
        ENV + " $PY scripts/finemap_and_scooby/finemap/dense_trans_scan_lead_variant.py"
        " --variants-csv {input.variants} --out-parquet {output.scans} --summary-csv {output.summary} > {log} 2>&1"


rule core_download_gwas:
    output:
        CORE_SUMSTATS,
    params:
        fallback=INPUTS["qtl_results"] + "/gwas_enrichment/disease_sumstats",
    log:
        "data/logs/smk/core_download_gwas/all.log",
    threads: 1
    resources:
        queue="normal",
        mem_mb=8000,
        runtime=600,
    shell:
        ENV + " $PY scripts/gwas_enrichment_coloc_scan/download_gwas_sumstats.py"
        " --out data/gwas_enrichment/disease_sumstats --fallback-dir {params.fallback} > {log} 2>&1"


rule core_gwas_loci_counts:
    input:
        CORE_SUMSTATS,
    output:
        "data/gwas_enrichment/coloc_scan/_gwas_loci_counts_cache.csv",
    log:
        "data/logs/smk/core_gwas_loci_counts/all.log",
    threads: 2
    resources:
        queue="normal",
        mem_mb=lambda wildcards, attempt: 8000 * attempt,
        runtime=240,
    shell:
        ENV + " $PY scripts/gwas_enrichment_coloc_scan/count_gwas_loci.py --overwrite > {log} 2>&1"


rule core_matched_snp_tables:
    wildcard_constraints:
        cohort=CORE_COHORT_RE,
    input:
        sumstats=CORE_SUMSTATS,
        eqtl=lambda w: f"data/eqtl/{w.cohort}/{core_universe_celltype(w.cohort)}/tensorqtl.parquet",
    output:
        tables=expand("data/gwas_enrichment/matched_snp_tables/{{cohort}}/{trait}.parquet", trait=CORE_TRAITS),
        priors="data/gwas_enrichment/coloc_scan/{cohort}/trait_priors.csv",
    log:
        "data/logs/smk/core_matched_snp_tables/{cohort}.log",
    threads: 2
    resources:
        queue="normal",
        mem_mb=lambda wildcards, attempt: 64000 * attempt,
        runtime=480,
    shell:
        ENV + " $PY scripts/gwas_enrichment_coloc_scan/build_gwas_matched_snp_table.py --cohort {wildcards.cohort}"
        " --all-traits > {log} 2>&1"


rule core_coloc_scan:
    wildcard_constraints:
        cohort=CORE_COHORT_RE,
        celltype=CORE_CT_RE,
    input:
        eqtl="data/eqtl/{cohort}/{celltype}/tensorqtl.parquet",
        matched=expand("data/gwas_enrichment/matched_snp_tables/{{cohort}}/{trait}.parquet", trait=CORE_TRAITS),
        priors="data/gwas_enrichment/coloc_scan/{cohort}/trait_priors.csv",
    output:
        "data/gwas_enrichment/coloc_scan/{cohort}/{celltype}/coloc_scan.parquet",
    log:
        "data/logs/smk/core_coloc_scan/{cohort}/{celltype}.log",
    threads: 2
    resources:
        queue="normal",
        mem_mb=lambda wildcards, attempt: 64000 * attempt,
        runtime=360,
    shell:
        ENV + " $PY scripts/gwas_enrichment_coloc_scan/run_coloc_scan.py --cohort {wildcards.cohort}"
        " --celltype {wildcards.celltype} > {log} 2>&1"


rule core_master_coloc:
    input:
        lambda w: [
            f"data/gwas_enrichment/coloc_scan/{c}/{ct}/coloc_scan.parquet"
            for c in CORE_COLOC_COHORTS
            for ct in core_celltypes(c)
        ],
    output:
        "data/gwas_enrichment/coloc_scan/_master_coloc_scan.parquet",
    log:
        "data/logs/smk/core_master_coloc/all.log",
    params:
        cohorts=" ".join(CORE_COLOC_COHORTS),
    threads: 2
    resources:
        queue="normal",
        mem_mb=lambda wildcards, attempt: 48000 * attempt,
        runtime=120,
    shell:
        ENV + " $PY scripts/gwas_enrichment_coloc_scan/build_master_coloc_scan.py --cohorts {params.cohorts}"
        " > {log} 2>&1"


rule core_onek1k_celltype_qc:
    input:
        f"{CORE_ONEK1K}/onek1k/onek1k_cellxgene.h5ad",
    output:
        "data/finemap/_supplementary/onek1k_celltype_mapping_and_qc.csv",
    log:
        "data/logs/smk/core_onek1k_celltype_qc/onek1k.log",
    threads: 1
    resources:
        queue="normal",
        mem_mb=16000,
        runtime=60,
    shell:
        ENV + " $PY scripts/finemap_and_scooby/finemap/build_onek1k_celltype_qc.py --h5ad {input} --out {output}"
        " > {log} 2>&1"


rule core_onek1k_xcl1_xcl2_nominal:
    input:
        f"{CORE_ONEK1K}/onek1k/onek1k_cellxgene.h5ad",
    output:
        "data/finemap/_supplementary/xcl1_xcl2_onek1k_all19_irnt.csv",
    log:
        "data/logs/smk/core_onek1k_xcl1_xcl2_nominal/onek1k.log",
    params:
        data_home=CORE_ONEK1K,
    threads: 4
    resources:
        queue="normal",
        mem_mb=lambda wildcards, attempt: 64000 * attempt,
        runtime=240,
    shell:
        ENV + " $PY scripts/finemap_and_scooby/finemap/onek1k_xcl1_xcl2_nominal_irnt.py --data-home {params.data_home}"
        " --celltype 'CD8 TEM' --out {output} > {log} 2>&1"


def core_all_inputs(wildcards):
    out = []
    for c in CORE_COHORTS:
        out += core_eqtl(c)
        out += [f"data/finemap/{c}/{ct}/susie_credible_sets.parquet" for ct in core_celltypes(c)]
        out += [f"data/finemap_genomewide_expanded/{c}/{ct}/susie_credible_sets.parquet" for ct in core_celltypes(c)]
    for c in CORE_PERM_COHORTS:
        out += core_eqtl(c, "cis_independent")
    out += core_eqtl("gh_combined")
    out += [f"data/eqtl/{c}/acat_qvalue_all_celltypes.parquet" for c in CORE_ACAT_COHORTS]
    out += [
        "data/finemap/_supplementary/egene_counts_by_celltype_ukb_european.csv",
        "data/gwas_enrichment/coloc_scan/_egene_set_cache.csv",
        "data/gwas_enrichment/coloc_scan/_gwas_loci_counts_cache.csv",
        "data/gwas_enrichment/coloc_scan/_master_coloc_scan.parquet",
        "data/finemap/ukb_european/wholeatlas/_dense_trans_scan/xcl2_anchor_variant_dense_trans_scan.csv",
        "data/finemap/_supplementary/xcl1_xcl2_strategy_resolved_trans_scan_summary.csv",
        "data/finemap/_supplementary/onek1k_celltype_mapping_and_qc.csv",
        "data/finemap/_supplementary/xcl1_xcl2_onek1k_all19_irnt.csv",
    ]
    return out


rule core_all:
    input:
        "data/eqtl/_supplementary/donor_qc_by_celltype.csv",
        core_all_inputs,
