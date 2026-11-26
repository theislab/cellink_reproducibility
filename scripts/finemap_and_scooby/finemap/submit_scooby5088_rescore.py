#!/usr/bin/env python
from __future__ import annotations

import csv
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPRO_ROOT = HERE.parents[2]
assert REPRO_ROOT.name == "cellink_reproducibility", REPRO_ROOT

CHECKPOINT = "/lustre/scratch124/humgen/projects_v2/cardinal_analysis/analysis/la17/cellink_analysis/scooby_finetune_pilot/ukb_train_fullcohort5088/checkpoints/scooby_epoch10_CONVERTED_pretrained"
EMBEDDING = "/lustre/scratch124/humgen/projects_v2/cardinal_analysis/analysis/la17/cellink_analysis/scooby_finetune_pilot/ukb_train_fullcohort5088/embedding.pq"
SCOOBY_TRAIN_ENV = "/nfs/users/nfs_l/la17/cardinal_analysis/analysis/la17/envs/scooby_train/bin"
FAKE_DATA_ROOT = REPRO_ROOT / "results" / "finemap_genomewide_expanded_scooby5088_rescore" / "fake_read_root" / "data"

CONFIGS = {
    ("scooby", "original"): dict(
        rescore_subdir="finemap/_scooby5088_epoch10_full_rescore", worker="scooby_variant_effects.py",
        extra_args=f"--scooby-model {CHECKPOINT} --cardinal-embedding-path {EMBEDDING} --cardinal-architecture",
        data_root_override=None, no_save_profiles=False,
        gpu="num=1", overwrite_logs=False, max_concurrent=8, job_prefix="sc5088resc_", wait_for_drain=True,
    ),
    ("scooby", "genomewide_expanded"): dict(
        rescore_subdir="finemap_genomewide_expanded_scooby5088_rescore", worker="scooby_variant_effects.py",
        extra_args=f"--scooby-model {CHECKPOINT} --cardinal-embedding-path {EMBEDDING} --cardinal-architecture",
        data_root_override=FAKE_DATA_ROOT, no_save_profiles=True,
        gpu="num=1:mode=exclusive_process:gmem=16G", overwrite_logs=True, max_concurrent=8,
        job_prefix="gwexp_sc5088_", wait_for_drain=False,
    ),
    ("borzoi", "genomewide_expanded"): dict(
        rescore_subdir="finemap_genomewide_expanded_borzoi_rescore", worker="borzoi_variant_effects.py",
        extra_args="", data_root_override=FAKE_DATA_ROOT, no_save_profiles=True,
        gpu="num=1:mode=exclusive_process:gmem=16G", overwrite_logs=True, max_concurrent=40,
        job_prefix="gwexp_borzoi_", wait_for_drain=False,
    ),
}


def log(progress_file: Path, msg: str) -> None:
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(progress_file, "a") as fh:
        fh.write(line + "\n")


def bjobs_running_count(prefix: str, progress_file: Path) -> int:
    try:
        out = subprocess.run(
            ["bjobs", "-noheader", "-J", f"{prefix}*"],
            capture_output=True, text=True, timeout=30,
        ).stdout
    except Exception as e:
        log(progress_file, f"WARNING: bjobs poll failed ({e}), assuming 0 running")
        return 0
    return len([l for l in out.splitlines() if l.strip()])


def submit_shard(cfg: dict, log_dir: Path, out_results_root: Path, shard_id: str, cohort: str, shard_path: str) -> str:
    out_log = log_dir / f"{shard_id}.out"
    err_log = log_dir / f"{shard_id}.err"
    worker_args = [f"--cohort {cohort}", f"--batch-csv {shard_path}"]
    if cfg["data_root_override"]:
        worker_args.append(f"--data-root {cfg['data_root_override']}")
    if cfg["extra_args"]:
        worker_args.append(cfg["extra_args"])
    worker_args.append(f"--out-results-root {out_results_root}")
    if cfg["no_save_profiles"]:
        worker_args.append("--no-save-profiles")
    worker_args.append("--overwrite")
    cmd = (
        f"export PATH={SCOOBY_TRAIN_ENV}:$PATH && "
        f"python scripts/finemap_and_scooby/finemap/{cfg['worker']} " + " ".join(worker_args)
    )
    out_flag, err_flag = ("-oo", "-eo") if cfg["overwrite_logs"] else ("-o", "-e")
    bsub_cmd = [
        "bsub", "-q", "gpu", "-G", "cardinal_analysis", "-gpu", cfg["gpu"], "-M", "32000",
        "-R", "select[mem>32000] rusage[mem=32000]",
        out_flag, str(out_log), err_flag, str(err_log),
        "-J", f"{cfg['job_prefix']}{shard_id}",
        cmd,
    ]
    res = subprocess.run(bsub_cmd, capture_output=True, text=True, cwd=REPRO_ROOT)
    if res.returncode != 0:
        return f"ERROR: {res.stderr.strip()}"
    return res.stdout.strip()


def main() -> int:
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("--model", choices=["scooby", "borzoi"], default="scooby")
    p.add_argument("--population", choices=["original", "genomewide_expanded"], default="original")
    args = p.parse_args()

    key = (args.model, args.population)
    if key not in CONFIGS:
        raise SystemExit(f"no config for --model {args.model} --population {args.population}")
    cfg = CONFIGS[key]

    rescore_dir = REPRO_ROOT / "results" / cfg["rescore_subdir"]
    shard_index = rescore_dir / "shard_index.csv"
    log_dir = rescore_dir / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    out_results_root = rescore_dir / "safe_results_root"
    out_results_root.mkdir(parents=True, exist_ok=True)
    progress_file = rescore_dir / "progress.log"

    with open(shard_index) as fh:
        shards = list(csv.DictReader(fh))
    log(progress_file, f"loaded {len(shards)} shards ({sum(int(s['n_cs']) for s in shards)} credible sets total)")
    log(progress_file, f"writing ALL output under {out_results_root} (production results/data roots are read-only inputs, never touched)")

    submitted = []
    for i, shard in enumerate(shards):
        while bjobs_running_count(cfg["job_prefix"], progress_file) >= cfg["max_concurrent"]:
            time.sleep(45)
        res = submit_shard(cfg, log_dir, out_results_root, shard["shard_id"], shard["cohort"], shard["path"])
        submitted.append(shard["shard_id"])
        log(progress_file, f"submitted ({i + 1}/{len(shards)}) {shard['shard_id']} ({shard['cohort']}, {shard['n_cs']} CS): {res}")

    if cfg["wait_for_drain"]:
        log(progress_file, "all shards submitted, waiting for the last ones to drain...")
        while bjobs_running_count(cfg["job_prefix"], progress_file) > 0:
            time.sleep(45)
        log(progress_file, "DONE: all shards finished (check individual .err logs for per-shard failures)")
    else:
        log(progress_file, f"all {len(shards)} shards submitted")
    return 0


if __name__ == "__main__":
    sys.exit(main())
