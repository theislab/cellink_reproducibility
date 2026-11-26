import json
import os
import socket
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

STORES = ["chr21", "chr1", "chr1to6", "autosomes"]
DONOR_SUBSETS = [500, 1500, 3000]
LOADINGS = ["all_at_once", "chunk_by_chunk"]
THREADS = 4
COLUMNS = ["store", "variants", "donors", "chunk_donors", "chunk_variants", "loading", "trial", "peak_memory_gb",
           "threads", "wall_s", "allele_frequency_sum", "host"]


def allele_frequencies(loading, store, n_donors):
    import cellink.io as cio
    import dask

    dask.config.set(num_workers=THREADS)
    D = cio.read_pgen_zarr(store, backend="zarr" if loading == "all_at_once" else "dask", n_threads=THREADS,
                           var_columns=[])
    af = D.X[:n_donors].mean(axis=0, dtype=np.float64) / 2
    print(float(np.sum(af.compute() if loading == "chunk_by_chunk" else af)))


def trial(loading, store, n_donors):
    subprocess.run(["vmtouch", "-q", "-e", str(store)], check=True)
    t0 = time.perf_counter()
    p = subprocess.Popen([sys.executable, __file__, "--trial", loading, str(store), str(n_donors)], stdout=subprocess.PIPE,
                         text=True)
    out = p.stdout.read()
    _, status, usage = os.wait4(p.pid, 0)
    if status != 0:
        raise RuntimeError(f"{loading} {store} {n_donors} donors failed ({status})")
    return usage.ru_maxrss * 1024 / 1e9, time.perf_counter() - t0, float(out.split()[-1])


def main(data_root, out_tsv, n_trials, stores=STORES):
    runs = [(s, None) for s in stores] + [("autosomes", n) for n in DONOR_SUBSETS if "autosomes" in stores]
    out_tsv = Path(out_tsv)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with open(out_tsv, "w") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for name, n in runs:
            store = Path(data_root) / name / "cellink.zarr"
            meta = json.load(open(store / "X" / "zarr.json"))
            n_all, n_variants = meta["shape"]
            chunk = meta["chunk_grid"]["configuration"]["chunk_shape"]
            for loading in LOADINGS:
                for k in range(1, n_trials + 1):
                    peak, wall, af_sum = trial(loading, store, n or n_all)
                    row = [name, n_variants, n or n_all, *chunk, loading, k, f"{peak:.4f}", THREADS, f"{wall:.2f}",
                           f"{af_sum:.6f}", socket.gethostname()]
                    fh.write("\t".join(map(str, row)) + "\n")
                    fh.flush()
                    print(f"{name} {n or n_all} donors {loading} trial {k}: {peak:.2f} GB, {wall:.0f} s", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "--trial":
        allele_frequencies(sys.argv[2], sys.argv[3], int(sys.argv[4]))
    else:
        main(sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 3,
             sys.argv[4].split(",") if len(sys.argv) > 4 else STORES)
