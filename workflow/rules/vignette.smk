import yaml as _vyaml

VIG = "scripts/finemap_and_scooby/finemap"
VSUPP = "data/finemap/_supplementary"
VRC = f"{VSUPP}/xcl1_xcl2_read_control"
VSCORES = f"{INPUTS['repro_data']}/finemap/_supplementary"
VCOHORTS = config["cohorts"]
XCL2_SCAN_TAG = "ENSG00000143185_T_CD8_EM_ukb_european"
N_BAM_SHARDS = 8
CS2_VARIANTS = ("1:168535491:A:G,1:168536795:C:T,1:168535779:A:C,1:168537296:C:T,"
                "1:168541843:A:G,1:168532356:C:T,1:168528503:A:G")
CHIPATLAS = {"cs2": "1:168535779:A:C", "cs3": "1:168543115:A:G"}
with open("configs/cohorts.yaml") as _fh:
    _VCOHORTS = _vyaml.safe_load(_fh)
VUKB = _VCOHORTS["ukb_european"]
VUKB_ALL = _VCOHORTS["ukb"]
VBAM_ROOTS = " ".join(f"/lustre/scratch124/humgen/projects_v2/cardinal_analysis/cardinal_three_prime/ukb_return/{p}_ukbb_donors_bam"
                      for p in ("purePools", "mixedPools"))


def vig_celltypes(cohort):
    return core_celltypes(cohort)


def vig_files(fname, kind="eqtl", cohorts=None):
    return [f"data/{kind}/{c}/{ct}/{fname}" for c in (cohorts or VCOHORTS) for ct in vig_celltypes(c)]


localrules: stage_vignette_scores


rule stage_vignette_scores:
    input:
        ag=f"{VSCORES}/alphagenome_xcl1_xcl2_candidates.csv",
        scan=f"{VSCORES}/full_cis_window_scan_scooby5088_{XCL2_SCAN_TAG}.csv",
    output:
        ag=f"{VSUPP}/alphagenome_xcl1_xcl2_candidates.csv",
        scan=f"{VSUPP}/full_cis_window_scan_scooby5088_{XCL2_SCAN_TAG}.csv",
    log:
        "data/logs/smk/stage_vignette_scores/stage_vignette_scores.log",
    shell:
        "(cp --no-preserve=mode,ownership {input.ag} {output.ag} && "
        "cp --no-preserve=mode,ownership {input.scan} {output.scan}) > {log} 2>&1"


rule xcl_tau:
    input:
        hd="data/hidata/ukb_european.hd.zarr",
    output:
        f"{VSUPP}/xcl1_xcl2_strategy_tau_all_genes_ukb_european.csv",
    threads: 4
    resources:
        queue="normal",
        mem_mb=lambda wildcards, attempt: 96000 * attempt,
        runtime=180,
    log:
        "data/logs/smk/xcl_tau/xcl_tau.log",
    shell:
        ENV + " $PY " + VIG + "/compute_tau_all_genes.py --cohort ukb_european --out {output} > {log} 2>&1"


rule xcl_pipband_tauonly:
    input:
        cs=lambda w: vig_files("susie_credible_sets.parquet", "finemap"),
        tau=rules.xcl_tau.output,
    output:
        f"{VSUPP}/xcl1_xcl2_strategy_pipband_tauonly_ranking.csv",
    threads: 1
    resources:
        queue="normal",
        mem_mb=16000,
        runtime=60,
    log:
        "data/logs/smk/xcl_pipband_tauonly/xcl_pipband_tauonly.log",
    shell:
        ENV + " $PY " + VIG + "/xcl1_xcl2_selection_strategy_pipband_tauonly.py --tau-file {input.tau} "
        "--out-dir " + VSUPP + " > {log} 2>&1"


rule xcl_pipband_paralog:
    input:
        cs=lambda w: vig_files("susie_credible_sets.parquet", "finemap"),
        eqtl=lambda w: vig_files("tensorqtl.parquet", cohorts=["ukb_european"]),
        tau=rules.xcl_tau.output,
    output:
        stage4=f"{VSUPP}/xcl1_xcl2_strategy_pipband_paralog_stage4.csv",
        ranking=f"{VSUPP}/xcl1_xcl2_strategy_pipband_paralog_ranking.csv",
    threads: 1
    resources:
        queue="normal",
        mem_mb=16000,
        runtime=480,
    log:
        "data/logs/smk/xcl_pipband_paralog/xcl_pipband_paralog.log",
    shell:
        ENV + " $PY " + VIG + "/xcl1_xcl2_selection_strategy_pipband_paralog.py --tau-file {input.tau} "
        "--eqtl-root data/eqtl --out-dir " + VSUPP + " > {log} 2>&1"


rule xcl_paralog_effect:
    input:
        cs=lambda w: vig_files("susie_credible_sets.parquet", "finemap"),
        eqtl=lambda w: vig_files("tensorqtl.parquet"),
        tau=rules.xcl_tau.output,
        stage4=rules.xcl_pipband_paralog.output.stage4,
    output:
        f"{VSUPP}/xcl1_xcl2_paralog_effect_matched_celltype.csv",
    threads: 1
    resources:
        queue="normal",
        mem_mb=16000,
        runtime=120,
    log:
        "data/logs/smk/xcl_paralog_effect/xcl_paralog_effect.log",
    shell:
        ENV + " $PY " + VIG + "/xcl1_xcl2_paralog_effect_matched_celltype.py --tau-file {input.tau} "
        "--stage4-csv {input.stage4} --eqtl-root data/eqtl --out {output} > {log} 2>&1"


rule xcl_selection_ranking:
    input:
        tauonly=rules.xcl_pipband_tauonly.output,
        paralog=rules.xcl_paralog_effect.output,
        trans=f"{VSUPP}/xcl1_xcl2_strategy_resolved_trans_scan_summary.csv",
    output:
        f"{VSUPP}/xcl1_xcl2_selection_strategy_celltype_paralog_trans_ranking.csv",
    threads: 1
    resources:
        queue="normal",
        mem_mb=4000,
        runtime=30,
    log:
        "data/logs/smk/xcl_selection_ranking/xcl_selection_ranking.log",
    shell:
        ENV + " $PY " + VIG + "/xcl1_xcl2_selection_strategy_celltype_paralog_trans.py --in-dir " + VSUPP
        + " --trans-summary {input.trans} --out {output} > {log} 2>&1"


rule xcl_candidate_ld:
    input:
        hd="data/hidata/ukb_european.hd.zarr",
    output:
        f"{VSUPP}/xcl2_{{pairs}}_output.csv",
    wildcard_constraints:
        pairs="cs2cs3_ld_vs_anchor|cs2_vs_cs3_candidate_ld",
    params:
        preset=lambda wc: {"cs2cs3_ld_vs_anchor": "cs2cs3_vs_anchor", "cs2_vs_cs3_candidate_ld": "cs2_vs_cs3"}[wc.pairs],
    threads: 4
    resources:
        queue="normal",
        mem_mb=lambda wildcards, attempt: 96000 * attempt,
        runtime=180,
    log:
        "data/logs/smk/xcl_candidate_ld/{pairs}.log",
    shell:
        ENV + " $PY " + VIG + "/candidate_literature_ld_and_conditional.py --pairs {params.preset} "
        "--output {output} > {log} 2>&1"


rule xcl_effect_by_celltype:
    input:
        lambda w: vig_files("tensorqtl.parquet", cohorts=["ukb_european"]),
    output:
        f"{VSUPP}/xcl1_xcl2_effect_by_celltype.csv",
    threads: 1
    resources:
        queue="normal",
        mem_mb=8000,
        runtime=60,
    log:
        "data/logs/smk/xcl_effect_by_celltype/xcl_effect_by_celltype.log",
    shell:
        ENV + " $PY " + VIG + "/xcl1_xcl2_effect_by_celltype.py --cohort ukb_european --eqtl-root data/eqtl "
        "--out {output} > {log} 2>&1"


rule xcl_conditional:
    input:
        effect=rules.xcl_effect_by_celltype.output,
        indep=lambda w: vig_files("tensorqtl_cis_independent.parquet", cohorts=["ukb_european"]),
    output:
        f"{VSUPP}/xcl1_xcl2_conditional.csv",
    threads: 1
    resources:
        queue="normal",
        mem_mb=lambda wildcards, attempt: 32000 * attempt,
        runtime=60,
    log:
        "data/logs/smk/xcl_conditional/xcl_conditional.log",
    shell:
        ENV + " $PY " + VIG + "/xcl1_xcl2_conditional.py --cohort ukb_european --effect-csv {input.effect} "
        "--eqtl-root data/eqtl --work-dir " + VRC + " --out {output} > {log} 2>&1"


rule xcl_nominal_all19:
    input:
        hd=expand("data/hidata/{cohort}.hd.zarr", cohort=VCOHORTS),
    output:
        f"{VSUPP}/xcl1_xcl2_ukb_gh_nominal_all19.csv",
    threads: 4
    resources:
        queue="normal",
        mem_mb=lambda wildcards, attempt: 96000 * attempt,
        runtime=240,
    log:
        "data/logs/smk/xcl_nominal_all19/xcl_nominal_all19.log",
    shell:
        ENV + " $PY " + VIG + "/xcl1_xcl2_ukb_gh_nominal_all19.py --out {output} > {log} 2>&1"


rule xcl_bam_manifest:
    output:
        f"{VSUPP}/_mismapping_control/genotype_stratified_read_tally.csv",
    params:
        pgen=VUKB["genotype"]["common"]["pgen_prefix"],
        s2g=VUKB_ALL["sample2genotype"]["path"],
        bams=VBAM_ROOTS,
    threads: 1
    resources:
        queue="normal",
        mem_mb=8000,
        runtime=480,
    log:
        "data/logs/smk/xcl_bam_manifest/xcl_bam_manifest.log",
    shell:
        ENV + " $PY " + VIG + "/xcl1_xcl2_mismapping_control.py "
        "--pgen-prefix {params.pgen} --sample2genotype {params.s2g} "
        "--bam-roots {params.bams} --samtools-bin /software/team301/samtools/samtools "
        "--plink2-bin /nfs/users/nfs_l/la17/miniforge3/bin/plink2 --n-per-genotype-group 100000 "
        "--work-dir " + VSUPP + "/_mismapping_control > {log} 2>&1"


rule xcl_bam_reads:
    input:
        rules.xcl_bam_manifest.output,
    output:
        reads=f"{VRC}/reads_shard{{shard}}.parquet",
        status=f"{VRC}/bam_status_shard{{shard}}.csv",
    wildcard_constraints:
        shard=r"\d\d",
    threads: 8
    resources:
        queue="normal",
        mem_mb=8000,
        runtime=120,
    log:
        "data/logs/smk/xcl_bam_reads/{shard}.log",
    shell:
        ENV + " $PY " + VIG + "/xcl1_xcl2_bam_reads.py --manifest {input} --shard-index $((10#{wildcards.shard})) "
        "--n-shards " + str(N_BAM_SHARDS) + " --workers {threads} --out-dir " + VRC + " > {log} 2>&1"


rule xcl_read_control:
    input:
        reads=expand(f"{VRC}/reads_shard{{shard:02d}}.parquet", shard=range(N_BAM_SHARDS)),
        status=expand(f"{VRC}/bam_status_shard{{shard:02d}}.csv", shard=range(N_BAM_SHARDS)),
        effect=rules.xcl_effect_by_celltype.output,
    output:
        [f"{VRC}/{f}" for f in ("paralog_ties.csv", "fold_change_by_read_set.csv", "validation_vs_official_counts.csv",
                                "read_set_fraction_kept.csv", "association_by_read_set.csv", "locus.raw")],
    threads: 4
    resources:
        queue="normal",
        mem_mb=lambda wildcards, attempt: 48000 * attempt,
        runtime=lambda wildcards, attempt: 60 * attempt,
    log:
        "data/logs/smk/xcl_read_control/xcl_read_control.log",
    shell:
        ENV + " $PY " + VIG + "/xcl1_xcl2_read_control.py --cohort ukb_european --effect-csv {input.effect} "
        "--out-dir " + VRC + " > {log} 2>&1"


rule xcl_exon_identity:
    output:
        f"{VSUPP}/xcl1_xcl2_exon_identity.csv",
    threads: 1
    resources:
        queue="normal",
        mem_mb=4000,
        runtime=30,
    log:
        "data/logs/smk/xcl_exon_identity/xcl_exon_identity.log",
    shell:
        ENV + " $PY " + VIG + "/xcl1_xcl2_exon_identity.py --out {output} > {log} 2>&1"


rule xcl_rsids:
    output:
        f"{VSUPP}/xcl2_{{cs}}_variant_rsids.csv",
    wildcard_constraints:
        cs="cs2|cs3",
    params:
        variants=lambda wc: f"--variants {CS2_VARIANTS}" if wc.cs == "cs2" else "",
    threads: 1
    resources:
        queue="normal",
        mem_mb=2000,
        runtime=30,
    log:
        "data/logs/smk/xcl_rsids/{cs}.log",
    shell:
        ENV + " $PY " + VIG + "/xcl1_xcl2_cs3_variant_rsids.py {params.variants} --out-dir " + VSUPP
        + " --out-name xcl2_{wildcards.cs}_variant_rsids.csv > {log} 2>&1"


rule xcl_chipatlas:
    output:
        f"{VSUPP}/xcl2_{{cs}}_{{assay}}_chipatlas_overlap.csv",
    wildcard_constraints:
        cs="cs2|cs3",
        assay="h3k4me3|dnase",
    params:
        variant=lambda wc: CHIPATLAS[wc.cs],
    threads: 1
    resources:
        queue="normal",
        mem_mb=4000,
        runtime=60,
    log:
        "data/logs/smk/xcl_chipatlas/{cs}_{assay}.log",
    shell:
        ENV + " $PY " + VIG + "/xcl2_cs3_{wildcards.assay}_chipatlas.py --variant-id {params.variant} --out-dir "
        + VSUPP + " --out-name xcl2_{wildcards.cs}_{wildcards.assay}_chipatlas_overlap.csv > {log} 2>&1"


rule xcl_favor:
    output:
        f"{VSUPP}/xcl1_xcl2_favor_annotation.csv",
    threads: 1
    resources:
        queue="normal",
        mem_mb=2000,
        runtime=30,
    log:
        "data/logs/smk/xcl_favor/xcl_favor.log",
    shell:
        ENV + " $PY " + VIG + "/xcl1_xcl2_favor_annotation.py --out {output} > {log} 2>&1"


rule xcl_ccre:
    input:
        expand(f"{VSUPP}/xcl2_{{cs}}_variant_rsids.csv", cs=["cs2", "cs3"]),
    output:
        f"{VSUPP}/xcl2_ccre_nearest.csv",
    threads: 1
    resources:
        queue="normal",
        mem_mb=2000,
        runtime=30,
    log:
        "data/logs/smk/xcl_ccre/xcl_ccre.log",
    shell:
        ENV + " $PY " + VIG + "/xcl2_ccre_nearest.py --rsid-dir " + VSUPP + " --out {output} > {log} 2>&1"


rule xcl_gtex_crossref:
    input:
        f"{INPUTS['repro_data']}/external/xcl1_xcl2_gtex_opentargets",
    output:
        f"{VSUPP}/xcl1_xcl2_gtex_opentargets_crossref.csv",
    threads: 1
    resources:
        queue="normal",
        mem_mb=2000,
        runtime=30,
    log:
        "data/logs/smk/xcl_gtex_crossref/xcl_gtex_crossref.log",
    shell:
        ENV + " $PY " + VIG + "/xcl1_xcl2_gtex_opentargets_crossref.py --data-dir {input} --out {output} > {log} 2>&1"


rule xcl_informed_susie:
    input:
        hd="data/hidata/ukb_european.hd.zarr",
        track_map="data/finemap/_borzoi_auprc_baseline/celltype_borzoi_track_mapping.csv",
        staged="data/_staged/scoring_outputs.flag",
        scooby=rules.stage_vignette_scores.output.scan,
        borzoi=f"{VSCORES}/full_cis_window_scan_borzoi_allcategories_{XCL2_SCAN_TAG}.csv",
        categories=f"{VSCORES}/borzoi_track_category_map_allcategories_ENSG00000143185.csv",
    output:
        susie=f"{VSUPP}/xcl2_track_matched_vs_scooby5088_informed_susie.csv",
        coverage=f"{VSUPP}/score_coverage_informed_susie.csv",
    threads: 4
    resources:
        queue="normal",
        mem_mb=lambda wildcards, attempt: 96000 * attempt,
        runtime=lambda wildcards, attempt: 120 * attempt,
    log:
        "data/logs/smk/xcl_informed_susie/xcl_informed_susie.log",
    shell:
        ENV + " $PY " + VIG + "/xcl2_informed_susie.py --scooby-scan {input.scooby} --borzoi-scan {input.borzoi} "
        "--category-map {input.categories} --out {output.susie} --coverage-out {output.coverage} > {log} 2>&1"


rule vignette_all:
    input:
        rules.stage_vignette_scores.output,
        "data/_staged/scoring_outputs.flag",
        rules.xcl_selection_ranking.output,
        expand(f"{VSUPP}/xcl2_{{pairs}}_output.csv", pairs=["cs2cs3_ld_vs_anchor", "cs2_vs_cs3_candidate_ld"]),
        rules.xcl_effect_by_celltype.output,
        rules.xcl_conditional.output,
        rules.xcl_nominal_all19.output,
        rules.xcl_read_control.output,
        rules.xcl_exon_identity.output,
        expand(f"{VSUPP}/xcl2_{{cs}}_variant_rsids.csv", cs=["cs2", "cs3"]),
        expand(f"{VSUPP}/xcl2_{{cs}}_{{assay}}_chipatlas_overlap.csv", cs=["cs2", "cs3"], assay=["h3k4me3", "dnase"]),
        rules.xcl_favor.output,
        rules.xcl_ccre.output,
        rules.xcl_gtex_crossref.output,
        rules.xcl_informed_susie.output,
