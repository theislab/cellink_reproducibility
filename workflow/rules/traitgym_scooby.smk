TGS = "scripts/finemap_and_scooby"
TGS_INPUTS = INPUTS["repro_data"]
TGS_SUPP = "data/finemap/_supplementary"
TGS_BASE = "data/finemap/_borzoi_auprc_baseline"
TGS_RESCORE = "data/finemap/_scooby5088_epoch10_full_rescore"
TGS_EXP = "data/finemap_genomewide_expanded_scooby5088_rescore"
TGS_TGM = f"{TGS_EXP}/traitgym_matched"
TGS_RES = "data/traitgym_resources"
TGS_TRACK_MAP = f"{TGS_BASE}/celltype_borzoi_track_mapping.csv"
TGS_STAGED = "data/_staged/scoring_outputs.flag"
TGS_HD = "data/hidata/ukb_european.hd.zarr"
TGS_SINGULARITY = "/software/singularity/3.11.4/bin/singularity"
# GPU scoring outputs
TGS_LINKS = {
    f"{TGS_RESCORE}/safe_results_root": f"{TGS_INPUTS}/finemap/_scooby5088_epoch10_full_rescore/safe_results_root",
    f"{TGS_EXP}/safe_results_root": f"{TGS_INPUTS}/finemap_genomewide_expanded_scooby5088_rescore/safe_results_root",
    f"{TGS_EXP}/aggregated/_borzoi_trackmatched_scoring":
        f"{TGS_INPUTS}/finemap_genomewide_expanded_scooby5088_rescore/aggregated/_borzoi_trackmatched_scoring",
    f"{TGS_TGM}/scooby_scores": f"{TGS_INPUTS}/finemap_genomewide_expanded_scooby5088_rescore/traitgym_matched/scooby_scores",
    f"{TGS_TGM}/borzoi_scores": f"{TGS_INPUTS}/finemap_genomewide_expanded_scooby5088_rescore/traitgym_matched/borzoi_scores",
    f"{TGS_BASE}/_fig2c_full_members": f"{TGS_INPUTS}/finemap/_borzoi_auprc_baseline/_fig2c_full_members",
}


def tgs_credible_sets(root, cohorts, fname="susie_credible_sets.parquet"):
    return [f"data/{root}/{c}/{ct}/{fname}" for c in cohorts for ct in core_celltypes(c)]


localrules: stage_scoring_outputs, borzoi_track_mapping


rule stage_scoring_outputs:
    input:
        links=list(TGS_LINKS.values()),
        v3=f"{TGS_INPUTS}/finemap/_borzoi_auprc_baseline/notebook_auprc_comparison_v3_complete.csv",
    output:
        flag=TGS_STAGED,
        v3=f"{TGS_BASE}/notebook_auprc_comparison_v3_complete.csv",
    params:
        links=" ".join(f"{src}={dst}" for dst, src in TGS_LINKS.items()),
    log:
        "data/logs/smk/stage_scoring_outputs/stage_scoring_outputs.log",
    threads: 1
    resources:
        queue="normal",
        mem_mb=1000,
        runtime=10,
    shell:
        """
        (for pair in {params.links}; do
            src=${{pair%%=*}}; dst=${{pair#*=}}
            mkdir -p "$(dirname "$dst")" && ln -sfn "$src" "$dst" && ls -d "$dst/"
        done
        cp --no-preserve=mode,ownership {input.v3} {output.v3}
        touch {output.flag}) > {log} 2>&1
        """


rule borzoi_track_mapping:
    output:
        TGS_TRACK_MAP,
    log:
        "data/logs/smk/borzoi_track_mapping/borzoi_track_mapping.log",
    threads: 1
    resources:
        queue="normal",
        mem_mb=2000,
        runtime=10,
    shell:
        ENV + " $PY " + TGS + "/finemap/build_celltype_borzoi_track_mapping.py --out {output} > {log} 2>&1"


rule scooby_convergence:
    input:
        staged=TGS_STAGED,
        cs=lambda w: tgs_credible_sets("finemap", config["cohorts"]),
    output:
        conv=f"{TGS_RESCORE}/aggregated/scooby_convergence_all_cohorts.csv",
        coverage=f"{TGS_SUPP}/score_coverage_scooby_convergence.csv",
    params:
        scored_cs=f"{TGS_INPUTS}/finemap",
    log:
        "data/logs/smk/scooby_convergence/scooby_convergence.log",
    threads: 1
    resources:
        queue="normal",
        mem_mb=16000,
        runtime=120,
    shell:
        ENV + " $PY " + TGS + "/finemap/aggregate_scooby_convergence.py --results-root " + TGS_RESCORE + "/safe_results_root"
        " --credible-sets-root data/finemap --scored-credible-sets-root {params.scored_cs}"
        " --out {output.conv} --coverage-out {output.coverage} > {log} 2>&1"


rule expanded_population:
    input:
        staged=TGS_STAGED,
        track_map=TGS_TRACK_MAP,
        cs=lambda w: tgs_credible_sets("finemap_genomewide_expanded", ["ukb_european"]),
    output:
        table=f"{TGS_EXP}/aggregated/auprc_population_scooby5088_expanded.csv",
        coverage=f"{TGS_SUPP}/score_coverage_expanded_population.csv",
    params:
        scored_cs=f"{TGS_INPUTS}/finemap_genomewide_expanded",
    log:
        "data/logs/smk/expanded_population/expanded_population.log",
    threads: 1
    resources:
        queue="normal",
        mem_mb=lambda wildcards, attempt: 32000 * attempt,
        runtime=120,
    shell:
        ENV + " $PY " + TGS + "/finemap/aggregate_expanded_scooby_results.py --track-map-csv {input.track_map}"
        " --credible-sets-root data/finemap_genomewide_expanded --scored-credible-sets-root {params.scored_cs}"
        " --out-dir " + TGS_EXP + "/aggregated"
        " --coverage-out {output.coverage} > {log} 2>&1"


rule expanded_trackmatched_population:
    input:
        table=rules.expanded_population.output.table,
        staged=TGS_STAGED,
        track_map=TGS_TRACK_MAP,
        hd=TGS_HD,
    output:
        table=f"{TGS_EXP}/aggregated/auprc_population_expanded_trackmatched_ldpruned.csv",
        coverage=f"{TGS_SUPP}/score_coverage_expanded_borzoi.csv",
    log:
        "data/logs/smk/expanded_trackmatched_population/expanded_trackmatched_population.log",
    threads: 4
    resources:
        queue="long",
        mem_mb=lambda wildcards, attempt: 96000 * attempt,
        runtime=2880,
    shell:
        ENV + " $PY " + TGS + "/finemap/build_fig2bc_expanded_complete.py --population {input.table} --out {output.table}"
        " --coverage-out {output.coverage} > {log} 2>&1"


rule traitgym_pool:
    input:
        table=rules.expanded_trackmatched_population.output.table,
        staged=TGS_STAGED,
        track_map=TGS_TRACK_MAP,
        gtf=f"{TGS_RES}/Homo_sapiens.GRCh38.107.chr.gtf.gz",
        cs=lambda w: tgs_credible_sets("finemap_genomewide_expanded", ["ukb_european"]),
        raw=lambda w: tgs_credible_sets("finemap_genomewide_expanded", ["ukb_european"], "susie_raw.pickle"),
    output:
        positives=f"{TGS_TGM}/positive_scores.parquet",
        pool=f"{TGS_TGM}/pool.parquet",
        vep_input=f"{TGS_TGM}/vep_input.tsv.gz",
    log:
        "data/logs/smk/traitgym_pool/traitgym_pool.log",
    threads: 2
    resources:
        queue="long",
        mem_mb=lambda wildcards, attempt: 64000 * attempt,
        runtime=720,
    shell:
        ENV + " $PY " + TGS + "/traitgym_matched/build_pool.py --population {input.table}"
        " --finemap-root data/finemap_genomewide_expanded --out-dir " + TGS_TGM + " > {log} 2>&1"


rule traitgym_vep:
    input:
        vep_input=rules.traitgym_pool.output.vep_input,
        sif=f"{TGS_RES}/ensembl-vep_release_109.1.sif",
        cache=f"{TGS_RES}/vep_cache",
    output:
        f"{TGS_TGM}/vep_output.tsv.gz",
    log:
        "data/logs/smk/traitgym_vep/traitgym_vep.log",
    threads: 16
    resources:
        queue="normal",
        mem_mb=lambda wildcards, attempt: 32000 * attempt,
        runtime=240,
    shell:
        "export SINGULARITY_CACHEDIR=${{TMPDIR:-/tmp}} SINGULARITY_TMPDIR=${{TMPDIR:-/tmp}} && "
        + TGS_SINGULARITY + " exec -B /lustre/scratch124 {input.sif} vep -i {input.vep_input} -o {output}"
        " --fork {threads} --cache --dir_cache {input.cache} --format ensembl --most_severe --compress_output gzip"
        " --tab --distance 1000 --offline --force_overwrite --no_stats > {log} 2>&1"


rule traitgym_match:
    input:
        pool=rules.traitgym_pool.output.pool,
        vep=rules.traitgym_vep.output,
        population=rules.expanded_population.output.table,
        staged=TGS_STAGED,
        track_map=TGS_TRACK_MAP,
        ldscore=f"{TGS_RES}/UKBB.EUR.ldscore.tsv",
        ccre=f"{TGS_RES}/GRCh38-cCREs.bed",
        gtf=f"{TGS_RES}/Homo_sapiens.GRCh38.107.chr.gtf.gz",
    output:
        matched=f"{TGS_TGM}/matched.parquet",
        todo_scooby=f"{TGS_TGM}/todo_scooby.csv",
        todo_borzoi=f"{TGS_TGM}/todo_borzoi.csv",
    log:
        "data/logs/smk/traitgym_match/traitgym_match.log",
    threads: 2
    resources:
        queue="long",
        mem_mb=lambda wildcards, attempt: 160000 * attempt,
        runtime=720,
    shell:
        ENV + " $PY " + TGS + "/traitgym_matched/match_controls.py --out-dir " + TGS_TGM +
        " --population {input.population} > {log} 2>&1"


rule traitgym_positive_exclusions:
    input:
        pool=rules.traitgym_pool.output.pool,
        vep=rules.traitgym_vep.output,
        matched=rules.traitgym_match.output.matched,
        ldscore=f"{TGS_RES}/UKBB.EUR.ldscore.tsv",
        ccre=f"{TGS_RES}/GRCh38-cCREs.bed",
    output:
        f"{TGS_TGM}/positive_exclusions.csv",
    log:
        "data/logs/smk/traitgym_positive_exclusions/traitgym_positive_exclusions.log",
    threads: 2
    resources:
        queue="long",
        mem_mb=lambda wildcards, attempt: 128000 * attempt,
        runtime=480,
    shell:
        ENV + " $PY " + TGS + "/traitgym_matched/count_positive_exclusions.py --out-dir " + TGS_TGM + " > {log} 2>&1"


rule traitgym_auprc:
    input:
        matched=rules.traitgym_match.output.matched,
        positives=rules.traitgym_pool.output.positives,
        population=rules.expanded_population.output.table,
        staged=TGS_STAGED,
        track_map=TGS_TRACK_MAP,
    output:
        scores=f"{TGS_TGM}/traitgym_matched_scores.csv",
        auprc=f"{TGS_TGM}/auprc_traitgym_matched.csv",
        coverage=f"{TGS_SUPP}/score_coverage_traitgym_matched.csv",
    log:
        "data/logs/smk/traitgym_auprc/traitgym_auprc.log",
    threads: 1
    resources:
        queue="normal",
        mem_mb=lambda wildcards, attempt: 32000 * attempt,
        runtime=240,
    shell:
        ENV + " $PY " + TGS + "/traitgym_matched/auprc.py --out-dir " + TGS_TGM + " --population {input.population}"
        " --coverage-out {output.coverage} > {log} 2>&1"


rule s2b_population_ld:
    input:
        v3=rules.stage_scoring_outputs.output.v3,
        hd=TGS_HD,
    output:
        f"{TGS_BASE}/auprc_population_with_ld.csv",
    log:
        "data/logs/smk/s2b_population_ld/s2b_population_ld.log",
    threads: 4
    resources:
        queue="normal",
        mem_mb=lambda wildcards, attempt: 96000 * attempt,
        runtime=600,
    shell:
        ENV + " $PY " + TGS + "/finemap/auprc_ld_pruned_controls.py --population {input.v3} --out {output} > {log} 2>&1"


rule s2b_population_scooby5088:
    input:
        table=rules.s2b_population_ld.output,
        staged=TGS_STAGED,
    output:
        table=f"{TGS_RESCORE}/aggregated/auprc_population_with_ld_scooby5088.csv",
        coverage=f"{TGS_SUPP}/score_coverage_s2b_population.csv",
    log:
        "data/logs/smk/s2b_population_scooby5088/s2b_population_scooby5088.log",
    threads: 1
    resources:
        queue="normal",
        mem_mb=8000,
        runtime=60,
    shell:
        ENV + " $PY " + TGS + "/finemap/build_auprc_population_scooby5088.py --population {input.table}"
        " --scores-root " + TGS_RESCORE + "/safe_results_root/finemap --out {output.table}"
        " --coverage-out {output.coverage} > {log} 2>&1"


rule s2b_percelltype_correlation:
    input:
        rules.s2b_population_scooby5088.output.table,
    output:
        f"{TGS_RESCORE}/aggregated/percelltype_correlation_scooby5088_ukbonly.csv",
    log:
        "data/logs/smk/s2b_percelltype_correlation/s2b_percelltype_correlation.log",
    threads: 1
    resources:
        queue="normal",
        mem_mb=4000,
        runtime=30,
    shell:
        ENV + " $PY " + TGS + "/finemap/build_percelltype_correlation_scooby5088.py --population {input} --out {output}"
        " > {log} 2>&1"


rule traitgym_scooby_all:
    input:
        TGS_STAGED,
        rules.scooby_convergence.output,
        rules.s2b_percelltype_correlation.output,
        rules.s2b_population_scooby5088.output.coverage,
        rules.expanded_population.output.coverage,
        rules.expanded_trackmatched_population.output.coverage,
        rules.traitgym_auprc.output,
        rules.traitgym_positive_exclusions.output,
        rules.traitgym_pool.output.positives,
