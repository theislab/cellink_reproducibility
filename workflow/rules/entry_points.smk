import os

ONEK1K_HOME = os.path.abspath(CORE_ONEK1K)


rule entry_points:
    output:
        csv="data/entry_point_lines/preparation_lines.csv",
        summary="data/entry_point_lines/summary.json",
        traces=directory("data/entry_point_lines/traces"),
    params:
        out="data/entry_point_lines",
        onek1k=ONEK1K_HOME,
    threads: 4
    resources:
        queue="normal",
        mem_mb=lambda wildcards, attempt: 64000 * attempt,
        runtime=480,
    log:
        "data/logs/smk/entry_points/entry_points.log",
    shell:
        ENV + " $PY scripts/entry_point_lines/count_preparation_lines.py --out-dir {params.out} "
        "--onek1k-home {params.onek1k} > {log} 2>&1"


rule entry_points_all:
    input:
        "data/entry_point_lines/preparation_lines.csv",
        "data/entry_point_lines/summary.json",
