import os

import yaml

HCA_SRC = "scripts/hca_gwas_enrichment"
HCA = {
    "out_root": "data/hca_gwas_results",
    "log_root": "data/logs/smk",
    "atlas": "heoca_endoderm",
    "condition": "normal",
    "traits": None,
    "cell_types": [],
    "chromosomes": list(range(1, 23)),
    "ld_parts": 10,
    "control_parts": 3,
    "ld_threads": 8,
    "atlas_dir": f"{INPUTS['hca_inputs']}/hca_atlases",
    "reference_caches": [f"{INPUTS['hca_inputs']}/cellink_data", "~/cellink_data"],
    "ldsc_image": "/lustre/scratch124/humgen/projects_v2/cardinal_analysis/analysis/la17/cellink/docs/tutorials/ldsc_zijingliu.sif",
    "magma_bin": "/lustre/scratch124/humgen/projects_v2/cardinal_analysis/analysis/la17/cellink_analysis/gwas_associations/magma/magma",
}
HCA.update(config.get("hca", {}))

with open(f"{HCA_SRC}/configs/traits.yaml") as _f:
    HCA_TRAITS = {t["short"]: t for t in yaml.safe_load(_f)["organoid"]}
if HCA["traits"]:
    HCA_TRAITS = {k: HCA_TRAITS[k] for k in HCA["traits"]}

HCA_FLAVORS = ["binary", "continuous_specificity", "continuous_sclinker"]
HCA_DIR = f"{HCA['out_root']}/{HCA['atlas']}"
HCA_COND = HCA["condition"]
HCA_PREP = f"{HCA_DIR}/sldsc_prep/{HCA_COND}"
HCA_H5AD = f"{HCA_DIR}/atlas_counts.h5ad"
HCA_REFS = f"{HCA['out_root']}/references.tsv"
HCA_LOG = HCA["log_root"]
HCA_CONTROL = f"{HCA_PREP}/control_ldscores.txt"
HCA_CHROMS = " ".join(str(c) for c in HCA["chromosomes"])
SING = " export PATH=/software/singularity/3.11.4/bin:$PATH SINGULARITY_BIND=/lustre/scratch124 &&"
THR = " export OMP_NUM_THREADS={threads} MKL_NUM_THREADS={threads} OPENBLAS_NUM_THREADS={threads} &&"


def hca_genes_out(w):
    return f"{HCA_DIR}/{w.trait}/{w.trait.lower()}_magma.genes.out"


def hca_munged(w):
    return f"{HCA_DIR}/{w.trait}/{HCA_TRAITS[w.trait]['gwas_id']}_munged.sumstats.gz"


def hca_ld_parts(flavor):
    return HCA["control_parts"] if flavor == "control" else HCA["ld_parts"]


def hca_flavor_scores(w):
    return {
        "control": f"{HCA_PREP}/genesets_binary",
        "binary": f"{HCA_PREP}/genesets_binary",
        "continuous_specificity": f"{HCA_PREP}/specificity_scores.csv",
        "continuous_sclinker": f"{HCA_PREP}/sclinker_genescores.csv",
    }[w.flavor]


wildcard_constraints:
    trait="[A-Za-z0-9]+",
    lc="[a-z0-9]+",
    gwas_id="GCST[0-9]+",
    flavor="|".join(HCA_FLAVORS + ["control"]),
    part=r"\d+",


rule hca_references:
    output:
        HCA_REFS,
    log:
        f"{HCA_LOG}/hca_references/references.log",
    params:
        caches=" ".join(os.path.expanduser(c) for c in HCA["reference_caches"]),
        gwas=" ".join(t["gwas_id"] for t in HCA_TRAITS.values()),
    threads: 1
    resources:
        queue="normal",
        mem_mb=16000,
        runtime=240,
    shell:
        ENV + " $PY " + HCA_SRC + "/fetch_references.py --cache_dirs {params.caches}"
        " --gwas_ids {params.gwas} --out {output} > {log} 2>&1"


rule hca_atlas_cache:
    output:
        HCA_H5AD,
    log:
        f"{HCA_LOG}/hca_atlas_cache/{HCA['atlas']}.log",
    params:
        cell_types=" ".join(f"'{c}'" for c in HCA["cell_types"]),
        ct_flag="--cell_types" if HCA["cell_types"] else "",
    threads: 2
    resources:
        queue="normal",
        mem_mb=lambda wildcards, attempt: 128000 * attempt,
        runtime=180,
    shell:
        ENV + THR + " $PY " + HCA_SRC + "/prep_atlas.py cache --atlas " + HCA["atlas"]
        + " --atlas_dir " + HCA["atlas_dir"] + " {params.ct_flag} {params.cell_types} --out {output} > {log} 2>&1"


rule hca_magma:
    input:
        refs=HCA_REFS,
    output:
        f"{HCA_DIR}/{{trait}}/{{lc}}_magma.genes.out",
    log:
        f"{HCA_LOG}/hca_magma/{{trait}}_{{lc}}.log",
    params:
        gwas_id=lambda w: HCA_TRAITS[w.trait]["gwas_id"],
        n=lambda w: HCA_TRAITS[w.trait]["n_samples"],
    threads: 4
    resources:
        queue="normal",
        mem_mb=24000,
        runtime=120,
    shell:
        ENV + THR + " $PY " + HCA_SRC + "/run_job.py magma --trait_dir " + HCA_DIR + "/{wildcards.trait}"
        " --trait {wildcards.trait} --gwas_id {params.gwas_id} --n_samples {params.n} --threads {threads}"
        " --magma_bin " + HCA["magma_bin"] + " > {log} 2>&1"


rule hca_scdrs:
    input:
        atlas=HCA_H5AD,
        genes_out=hca_genes_out,
    output:
        ct=f"{HCA_DIR}/{{trait}}/scdrs_{HCA_COND}_ct.csv",
        scores=f"{HCA_DIR}/{{trait}}/scdrs_{HCA_COND}_scores.csv.gz",
    log:
        f"{HCA_LOG}/hca_scdrs/{{trait}}.log",
    threads: 4
    resources:
        queue="normal",
        mem_mb=lambda wildcards, attempt: 96000 * attempt,
        runtime=360,
    shell:
        ENV + THR + " $PY " + HCA_SRC + "/run_job.py scdrs --trait_dir " + HCA_DIR + "/{wildcards.trait}"
        " --trait {wildcards.trait} --atlas_h5ad {input.atlas} --genes_out {input.genes_out}"
        " --condition " + HCA_COND + " > {log} 2>&1"


rule hca_seismic:
    input:
        atlas=HCA_H5AD,
        genes_out=hca_genes_out,
    output:
        f"{HCA_DIR}/{{trait}}/seismic_{HCA_COND}_assoc.csv",
    log:
        f"{HCA_LOG}/hca_seismic/{{trait}}.log",
    threads: 4
    resources:
        queue="normal",
        mem_mb=lambda wildcards, attempt: 96000 * attempt,
        runtime=180,
    shell:
        ENV + THR + " $PY " + HCA_SRC + "/run_job.py seismic --trait_dir " + HCA_DIR + "/{wildcards.trait}"
        " --trait {wildcards.trait} --atlas_h5ad {input.atlas} --genes_out {input.genes_out}"
        " --condition " + HCA_COND + " > {log} 2>&1"


rule hca_gene_coords:
    output:
        f"{HCA_DIR}/sldsc_prep/gene_coords.txt",
    log:
        f"{HCA_LOG}/hca_gene_coords/{HCA['atlas']}.log",
    threads: 1
    resources:
        queue="normal",
        mem_mb=8000,
        runtime=120,
    shell:
        ENV + " $PY " + HCA_SRC + "/prep_atlas.py gene_coords --out {output} > {log} 2>&1"


rule hca_sldsc_specificity:
    input:
        atlas=HCA_H5AD,
    output:
        scores=f"{HCA_PREP}/specificity_scores.csv",
        genesets=directory(f"{HCA_PREP}/genesets_binary"),
    log:
        f"{HCA_LOG}/hca_sldsc_specificity/{HCA['atlas']}_{HCA_COND}.log",
    threads: 2
    resources:
        queue="normal",
        mem_mb=lambda wildcards, attempt: 160000 * attempt,
        runtime=240,
    shell:
        ENV + THR + " $PY " + HCA_SRC + "/prep_atlas.py scores --source specificity --atlas " + HCA["atlas"]
        + " --atlas_h5ad {input.atlas} --condition " + HCA_COND + " --prep_dir " + HCA_PREP + " > {log} 2>&1"


rule hca_sldsc_sclinker:
    input:
        atlas=HCA_H5AD,
    output:
        f"{HCA_PREP}/sclinker_genescores.csv",
    log:
        f"{HCA_LOG}/hca_sldsc_sclinker/{HCA['atlas']}_{HCA_COND}.log",
    threads: 2
    resources:
        queue="normal",
        mem_mb=lambda wildcards, attempt: 160000 * attempt,
        runtime=480,
    shell:
        ENV + THR + " $PY " + HCA_SRC + "/prep_atlas.py scores --source sclinker --atlas " + HCA["atlas"]
        + " --atlas_h5ad {input.atlas} --condition " + HCA_COND + " --prep_dir " + HCA_PREP + " > {log} 2>&1"


rule hca_sldsc_ldscores:
    input:
        refs=HCA_REFS,
        coords=f"{HCA_DIR}/sldsc_prep/gene_coords.txt",
        scores=hca_flavor_scores,
    output:
        temp(f"{HCA_PREP}/_ldscore_parts/{{flavor}}.{{part}}.done"),
    log:
        f"{HCA_LOG}/hca_sldsc_ldscores/{{flavor}}_{{part}}.log",
    params:
        nparts=lambda w: hca_ld_parts(w.flavor),
    threads: HCA["ld_threads"]
    resources:
        queue="normal",
        mem_mb=16000,
        runtime=360,
    shell:
        ENV + SING + " export OMP_NUM_THREADS=1 && $PY " + HCA_SRC + "/prep_atlas.py ldscores"
        " --flavor {wildcards.flavor} --prep_dir " + HCA_PREP + " --gene_coords {input.coords}"
        " --chromosomes " + HCA_CHROMS + " --singularity_image " + HCA["ldsc_image"]
        + " --part {wildcards.part} --nparts {params.nparts} --threads {threads} --done {output} > {log} 2>&1"


rule hca_sldsc_control:
    input:
        expand(f"{HCA_PREP}/_ldscore_parts/control.{{part}}.done", part=range(HCA["control_parts"])),
    output:
        HCA_CONTROL,
    log:
        f"{HCA_LOG}/hca_sldsc_control/{HCA['atlas']}_{HCA_COND}.log",
    threads: 1
    resources:
        queue="normal",
        mem_mb=4000,
        runtime=60,
    shell:
        ENV + " $PY " + HCA_SRC + "/prep_atlas.py control --prep_dir " + HCA_PREP
        + " --chromosomes " + HCA_CHROMS + " > {log} 2>&1"


rule hca_sldsc_cts:
    input:
        parts=expand(f"{HCA_PREP}/_ldscore_parts/{{{{flavor}}}}.{{part}}.done", part=range(HCA["ld_parts"])),
        control=HCA_CONTROL,
    output:
        f"{HCA_PREP}/cts_{{flavor}}.txt",
    wildcard_constraints:
        flavor="|".join(HCA_FLAVORS),
    log:
        f"{HCA_LOG}/hca_sldsc_cts/{{flavor}}.log",
    threads: 1
    resources:
        queue="normal",
        mem_mb=4000,
        runtime=60,
    shell:
        ENV + " $PY " + HCA_SRC + "/prep_atlas.py cts --flavor {wildcards.flavor} --prep_dir " + HCA_PREP
        + " --chromosomes " + HCA_CHROMS + " > {log} 2>&1"


rule hca_munge:
    input:
        refs=HCA_REFS,
    output:
        f"{HCA_DIR}/{{trait}}/{{gwas_id}}_munged.sumstats.gz",
    log:
        f"{HCA_LOG}/hca_munge/{{trait}}_{{gwas_id}}.log",
    params:
        n=lambda w: HCA_TRAITS[w.trait]["n_samples"],
    threads: 1
    resources:
        queue="normal",
        mem_mb=lambda wildcards, attempt: 32000 * attempt,
        runtime=120,
    shell:
        ENV + SING + " $PY " + HCA_SRC + "/run_job.py munge --trait_dir " + HCA_DIR + "/{wildcards.trait}"
        " --gwas_id {wildcards.gwas_id} --n_samples {params.n} --singularity_image " + HCA["ldsc_image"]
        + " > {log} 2>&1"


rule hca_sldsc_regression:
    input:
        refs=HCA_REFS,
        munged=hca_munged,
        cts=expand(f"{HCA_PREP}/cts_{{flavor}}.txt", flavor=HCA_FLAVORS),
        control=HCA_CONTROL,
    output:
        expand(f"{HCA_DIR}/{{{{trait}}}}/sldsc_{{flavor}}_{HCA_COND}_results.csv", flavor=HCA_FLAVORS),
    log:
        f"{HCA_LOG}/hca_sldsc_regression/{{trait}}.log",
    threads: 8
    resources:
        queue="normal",
        mem_mb=lambda wildcards, attempt: 64000 * attempt,
        runtime=240,
    shell:
        ENV + SING + " export OMP_NUM_THREADS=1 && $PY " + HCA_SRC + "/run_job.py sldsc --trait_dir "
        + HCA_DIR + "/{wildcards.trait} --munged {input.munged} --prep_dir " + HCA_PREP
        + " --condition " + HCA_COND + " --threads {threads} --singularity_image " + HCA["ldsc_image"]
        + " > {log} 2>&1"


rule hca_combine:
    input:
        f"{HCA_DIR}/{{trait}}/scdrs_{HCA_COND}_ct.csv",
        f"{HCA_DIR}/{{trait}}/seismic_{HCA_COND}_assoc.csv",
        expand(f"{HCA_DIR}/{{{{trait}}}}/sldsc_{{flavor}}_{HCA_COND}_results.csv", flavor=HCA_FLAVORS),
    output:
        f"{HCA_DIR}/{{trait}}/combined_cauchy.csv",
        f"{HCA_DIR}/{{trait}}/combined_cauchy_{HCA_COND}.csv",
    log:
        f"{HCA_LOG}/hca_combine/{{trait}}.log",
    threads: 1
    resources:
        queue="normal",
        mem_mb=4000,
        runtime=30,
    shell:
        ENV + " $PY " + HCA_SRC + "/run_job.py combine --trait_dir " + HCA_DIR + "/{wildcards.trait}"
        " --condition " + HCA_COND + " > {log} 2>&1"


rule hca_all:
    input:
        expand(f"{HCA_DIR}/{{trait}}/combined_cauchy.csv", trait=HCA_TRAITS),
