#!/usr/bin/env python
import argparse
import sys
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse
from anndata.experimental import read_elem

parser = argparse.ArgumentParser()
parser.add_argument("--suffix", choices=["plus", "minus", "both"], default="both",
                     help="which strand to merge (run plus/minus as separate parallel jobs)")
args = parser.parse_args()

POOLS_DIR = Path(
    "/lustre/scratch124/humgen/projects_v2/cardinal_analysis/analysis/la17/cellink_analysis/"
    "scooby_finetune_pilot/ukb_train_fullcohort5088/pools"
)
POOL_IDS_FILE = POOLS_DIR.parent / "pool_ids.txt"
OUT = POOLS_DIR.parent

pool_ids = [l.strip() for l in POOL_IDS_FILE.read_text().splitlines() if l.strip()]
print(f"{len(pool_ids)} pools listed in {POOL_IDS_FILE}")

missing = []
for pool_id in pool_ids:
    p_plus = POOLS_DIR / f"snapatac_{pool_id}_plus.h5ad"
    p_minus = POOLS_DIR / f"snapatac_{pool_id}_minus.h5ad"
    if not (p_plus.exists() and p_minus.exists()):
        missing.append(pool_id)
if missing:
    print(f"ERROR: {len(missing)}/{len(pool_ids)} pools missing output, refusing to merge a partial cohort: {missing}")
    sys.exit(1)


def streaming_merge(suffix):
    paths = [POOLS_DIR / f"snapatac_{pid}_{suffix}.h5ad" for pid in pool_ids]

    total_nnz = 0
    total_obs = 0
    n_var = None
    for p in paths:
        with h5py.File(p, "r") as f:
            shape = f["obsm/fragment_single"].attrs["shape"]
            n_var = int(shape[1]) if n_var is None else n_var
            assert int(shape[1]) == n_var, f"var dimension mismatch in {p}"
            total_nnz += f["obsm/fragment_single/indptr"][-1]
            total_obs += int(shape[0])
    print(f"[{suffix}] pass 1 done: total_obs={total_obs}, total_nnz={total_nnz}, n_var={n_var}")

    data_dtype = None
    idx_dtype = None
    with h5py.File(paths[0], "r") as f:
        data_dtype = f["obsm/fragment_single/data"].dtype
        idx_dtype = f["obsm/fragment_single/indices"].dtype

    final_data = np.empty(total_nnz, dtype=data_dtype)
    final_indices = np.empty(total_nnz, dtype=idx_dtype)
    final_indptr = np.empty(total_obs + 1, dtype=np.int64)
    final_indptr[0] = 0
    obs_names = []

    nnz_offset = 0
    obs_offset = 0
    ref_seqs = None
    var_df = None
    for pid, p in zip(pool_ids, paths):
        with h5py.File(p, "r") as f:
            n_obs_pool = int(f["obsm/fragment_single"].attrs["shape"][0])
            nnz_pool = int(f["obsm/fragment_single/indptr"][-1])
            f["obsm/fragment_single/data"].read_direct(final_data, np.s_[0:nnz_pool], np.s_[nnz_offset:nnz_offset + nnz_pool])
            f["obsm/fragment_single/indices"].read_direct(final_indices, np.s_[0:nnz_pool], np.s_[nnz_offset:nnz_offset + nnz_pool])
            pool_indptr = f["obsm/fragment_single/indptr"][1:]
            final_indptr[obs_offset + 1:obs_offset + 1 + n_obs_pool] = pool_indptr + nnz_offset
            obs_names.extend(f["obs/_index"][:].astype(str).tolist())
            if ref_seqs is None:
                var_df = read_elem(f["var"])
                ref_seqs = read_elem(f["uns/reference_sequences"])
            nnz_offset += nnz_pool
            obs_offset += n_obs_pool
        print(f"[{suffix}] merged {pid}: n_obs={n_obs_pool}, nnz={nnz_pool}, cumulative_obs={obs_offset}, cumulative_nnz={nnz_offset}")

    merged_x = scipy.sparse.csr_matrix((final_data, final_indices, final_indptr), shape=(total_obs, n_var))
    merged = ad.AnnData(X=scipy.sparse.csr_matrix((total_obs, 0)))
    merged.obsm["fragment_single"] = merged_x
    merged.var = var_df
    merged.obs_names = obs_names
    merged.uns["reference_sequences"] = ref_seqs
    return merged


if args.suffix in ("plus", "both"):
    print("\n=== merging plus ===")
    out_plus = OUT / "snapatac_ukb_fullcohort_plus.h5ad"
    if out_plus.exists():
        print(f"{out_plus} already exists -- skipping (delete it first to force a redo)")
    else:
        merged_plus = streaming_merge("plus")
        merged_plus.write(str(out_plus))
        print(f"wrote {out_plus} ({out_plus.stat().st_size/1e9:.2f}GB)")
        del merged_plus

if args.suffix in ("minus", "both"):
    print("\n=== merging minus ===")
    out_minus = OUT / "snapatac_ukb_fullcohort_minus.h5ad"
    if out_minus.exists():
        print(f"{out_minus} already exists -- skipping (delete it first to force a redo)")
    else:
        merged_minus = streaming_merge("minus")
        merged_minus.write(str(out_minus))
        print(f"wrote {out_minus} ({out_minus.stat().st_size/1e9:.2f}GB)")

print("\nDONE")
