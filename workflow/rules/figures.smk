rule scooby_training_counts:
    output:
        "data/scooby_finetune/training_donor_counts.csv",
    params:
        run_dir=INPUTS["scooby_pilot"] + "/ukb_train_fullcohort5088",
    log:
        "data/logs/smk/scooby_training_counts/scooby_training_counts.log",
    threads: 1
    resources:
        queue="normal",
        mem_mb=16000,
        runtime=120,
    shell:
        ENV + " $PY scripts/scooby_finetune/count_training_donors.py --run-dir {params.run_dir}"
        " --out {output} > {log} 2>&1"


rule paper_figures:
    input:
        rules.core_all.input,
        rules.vignette_all.input,
        rules.traitgym_scooby_all.input,
        rules.hca_all.input,
        rules.benchmark_all.input,
        rules.entry_points_all.input,
        "data/scooby_finetune/training_donor_counts.csv",
        nb="paper_figures/make_paper_figures.ipynb",
    output:
        flag="data/paper_figures/done.flag",
        nb="data/paper_figures/make_paper_figures.executed.ipynb",
    log:
        "data/logs/smk/paper_figures/paper_figures.log",
    threads: 4
    resources:
        queue="normal",
        mem_mb=lambda wildcards, attempt: 64000 * attempt,
        runtime=240,
    shell:
        ENV + """ cd paper_figures && \
        $PY -m nbconvert --to notebook --execute \
            --ExecutePreprocessor.timeout=7200 \
            --ExecutePreprocessor.kernel_name=python3 \
            --output-dir ../data/paper_figures \
            --output make_paper_figures.executed.ipynb \
            make_paper_figures.ipynb > ../{log} 2>&1 && \
        cd .. && rm -rf data/paper_figures/figures && \
        cp -r paper_figures/figures data/paper_figures/figures && \
        touch {output.flag}
        """
