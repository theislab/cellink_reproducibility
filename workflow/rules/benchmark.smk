LA17 = "/lustre/scratch124/humgen/projects_v2/cardinal_analysis/analysis/la17"
BENCH_SRC = f"{LA17}/cellink_analysis/qtl_section/_scratch_cellink_bench"
BENCH_UKB_PGEN = ("/lustre/scratch124/humgen/projects_v2/cardinal_analysis/analysis/core_dataset/genotypes/UKB/pgen/"
                  "maf0.01/hard_calls_all/GRCh38_ukb_processed_autosomes")
BENCH_TOOLS_ENV = (f"export CELLINK_PYTHON=$PY HAIL_PYTHON={LA17}/envs/hail_bench/bin/python "
                   "PLINK2=/nfs/users/nfs_l/la17/miniforge3/bin/plink2 &&")
BENCH_SNAP = ("{{ hostname; lscpu | grep 'Model name'; nproc; "
              "$PY -m pip show cellink-tools hidata | grep -E '^(Name|Version):'; }}")
BENCH_ROOT = "data/software_benchmark/chr21"
OUTOFCORE_ROOT = "data/software_benchmark/outofcore"
OUTOFCORE_STORES = ["chr21", "chr1", "chr1to6", "autosomes"]
SUPP = "data/finemap/_supplementary"
BENCH_INPUTS = [
    "real_chr21_subset_pgen.pgen", "real_chr21_subset_pgen.pvar", "real_chr21_subset_pgen.psam",
    "real_chr21_subset.bed", "real_chr21_subset.bim", "real_chr21_subset.fam",
    "real_chr21_subset_vcf.vcf.gz", "real_chr21_subset_vcf.vcf.gz.tbi",
    "real_chr21_subset_bgen.bgen", "real_chr21_subset_bgen.sample", "real_chr21_subset_bgen.bgen.metadata2.mmm",
    "sgkit_vcf2zarr.zarr", "sgkit_donor_major.zarr", "hail_chr21.mt",
]


rule benchmark_prepare:
    output:
        directory(f"{BENCH_ROOT}/cellink_chr21.zarr"),
    params:
        root=BENCH_ROOT,
        src=BENCH_SRC,
        inputs=" ".join(BENCH_INPUTS),
    threads: 4
    resources:
        queue="normal",
        mem_mb=16000,
        runtime=120,
    log:
        "data/logs/smk/benchmark_prepare/benchmark_prepare.log",
    shell:
        ENV + " " + BENCH_TOOLS_ENV + " mkdir -p {params.root} && "
        "for f in {params.inputs}; do ln -sfn {params.src}/$f {params.root}/$f; done && "
        "scripts/software_benchmark/prepare_data.sh {params.root} {params.src}/real_chr21_subset_pgen > {log} 2>&1"


rule benchmark_run:
    input:
        f"{BENCH_ROOT}/cellink_chr21.zarr",
    output:
        f"{SUPP}/software_benchmark_raw_trials.csv",
    params:
        root=BENCH_ROOT,
    threads: 16
    resources:
        queue="long",
        mem_mb=32000,
        runtime=360,
        select="model==Intel_Platinum",
    log:
        "data/logs/smk/benchmark_run/benchmark_run.log",
    shell:
        ENV + " " + BENCH_TOOLS_ENV + " " + BENCH_SNAP + " > {log} && "
        "scripts/software_benchmark/run_benchmark.sh {params.root} {output} 10 >> {log} 2>&1"


rule benchmark_conversion:
    input:
        f"{BENCH_ROOT}/cellink_chr21.zarr",
        f"{SUPP}/software_benchmark_raw_trials.csv",
    output:
        f"{SUPP}/pgen_to_zarr_conversion_timing_raw_trials.csv",
    params:
        root=BENCH_ROOT,
    threads: 16
    resources:
        queue="long",
        mem_mb=32000,
        runtime=240,
        select="model==Intel_Platinum",
    log:
        "data/logs/smk/benchmark_conversion/benchmark_conversion.log",
    shell:
        ENV + " " + BENCH_TOOLS_ENV + " " + BENCH_SNAP + " > {log} && "
        "$PY scripts/software_benchmark/time_pgen_to_zarr_conversion.py {params.root} {output} 10 >> {log} 2>&1"


rule outofcore_prepare:
    output:
        [directory(f"{OUTOFCORE_ROOT}/{s}/cellink.zarr") for s in OUTOFCORE_STORES],
    params:
        root=OUTOFCORE_ROOT,
        pgen=BENCH_UKB_PGEN,
    threads: 4
    resources:
        queue="long",
        mem_mb=lambda wildcards, attempt: 110000 * attempt,
        runtime=480,
    log:
        "data/logs/smk/outofcore_prepare/outofcore_prepare.log",
    shell:
        ENV + " " + BENCH_TOOLS_ENV + " "
        "scripts/software_benchmark/outofcore/prepare_stores.sh $PWD/{params.root} {params.pgen} > {log} 2>&1"


rule outofcore_peak_memory:
    input:
        [f"{OUTOFCORE_ROOT}/{s}/cellink.zarr" for s in OUTOFCORE_STORES],
    output:
        f"{SUPP}/outofcore_peak_memory_trials.tsv",
    params:
        root=OUTOFCORE_ROOT,
    threads: 4
    resources:
        queue="long",
        mem_mb=lambda wildcards, attempt: 110000 * attempt,
        runtime=720,
    log:
        "data/logs/smk/outofcore_peak_memory/outofcore_peak_memory.log",
    shell:
        ENV + " " + BENCH_TOOLS_ENV + " " + BENCH_SNAP + " > {log} && "
        "$PY scripts/software_benchmark/outofcore/run_peak_memory.py {params.root} {output} 3 >> {log} 2>&1"


rule benchmark_all:
    input:
        f"{SUPP}/software_benchmark_raw_trials.csv",
        f"{SUPP}/pgen_to_zarr_conversion_timing_raw_trials.csv",
        f"{SUPP}/outofcore_peak_memory_trials.tsv",
