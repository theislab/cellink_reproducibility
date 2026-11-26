#!/usr/bin/env python
from __future__ import annotations

import math
import subprocess
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REPRO = HERE.parents[2]
sys.path.insert(0, str(HERE.parent / "finemap"))
from build_fig2bc_expanded_complete import BASELINE_DIR, EXPANDED_ROOT  # noqa: E402

OUT = EXPANDED_ROOT.parent / "traitgym_matched"
SCOOBY_ENV = "/nfs/users/nfs_l/la17/cardinal_analysis/analysis/la17/envs/scooby_train/bin"
CELLINK_PY = sys.executable
GPU = "num=1:mode=exclusive_process:gmem=16G"
ROWS_PER_SHARD = 1500


def bsub(name: str, cmd: str, gpu: bool = True, depend: str | None = None) -> str:
    args = ["bsub", "-G", "cardinal_analysis", "-q", "gpu" if gpu else "normal", "-J", name,
            "-o", str(OUT / "logs" / f"{name}.%J.log"), "-M", "32000", "-R", "select[mem>32000] rusage[mem=32000]"]
    if gpu:
        args += ["-gpu", GPU]
    if depend:
        args += ["-w", depend]
    res = subprocess.run(args + [cmd], capture_output=True, text=True, cwd=REPRO, check=True)
    return res.stdout.strip()


def submit_shards(prefix: str, todo_csv: Path, out_dir: Path, worker: str, extra: str = "") -> int:
    n_rows = len(pd.read_csv(todo_csv, usecols=["variant_id"]))
    n_shards = max(1, math.ceil(n_rows / ROWS_PER_SHARD)) if n_rows else 0
    out_dir.mkdir(parents=True, exist_ok=True)
    for i in range(n_shards):
        cmd = (f"export PATH={SCOOBY_ENV}:$PATH && python {worker} --todo-csv {todo_csv} "
               f"--out {out_dir / f'shard{i:03d}.csv'} --shard-index {i} --n-shards {n_shards} {extra}")
        print(bsub(f"{prefix}{i:03d}", cmd), flush=True)
    print(f"[submit] {prefix}: {n_rows:,} rows in {n_shards} shards", flush=True)
    return n_shards


def main() -> int:
    (OUT / "logs").mkdir(parents=True, exist_ok=True)
    n_sc = submit_shards("tgm_sc_", OUT / "todo_scooby.csv", OUT / "scooby_scores",
                         HERE / "score_scooby_variant_list.py")
    n_bz = submit_shards("tgm_bz_", OUT / "todo_borzoi.csv", OUT / "borzoi_scores",
                         HERE.parent / "finemap" / "score_borzoi_auprc_baseline.py",
                         f"--target-track-csv {BASELINE_DIR / '_fig2c_full_members' / 'target_tracks_rebuilt.csv'}")
    depend = " && ".join(d for d, n in (("ended(tgm_sc_*)", n_sc), ("ended(tgm_bz_*)", n_bz)) if n) or None
    print(bsub("tgm_auprc", f"{CELLINK_PY} {HERE / 'auprc.py'}", gpu=False, depend=depend), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
