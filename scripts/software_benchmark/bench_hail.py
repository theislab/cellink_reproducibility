import os
import sys
import time

import numpy as np
import hail as hl

PATTERN = sys.argv[1]
MT_PATH = sys.argv[2]

N_DONORS = 4783
N_VARIANTS = 134987
N_SCATTERED = 50

# Logs next to the matrix table (inside DATA_ROOT) rather than /tmp, since a fixed path would collide across concurrent users/runs on a shared node.
hl.init(log=os.path.join(os.path.dirname(MT_PATH.rstrip("/")), "hail_bench.log"), quiet=True, idempotent=True)

rng = np.random.default_rng(0)
idx_variants_scattered = sorted(int(i) for i in rng.choice(N_VARIANTS, N_SCATTERED, replace=False).tolist())
idx_donors_scattered = sorted(rng.choice(N_DONORS, N_SCATTERED, replace=False).tolist())

mt = hl.read_matrix_table(MT_PATH)
mt = mt.add_row_index()
sample_ids = mt.s.collect()

if PATTERN == "row":
    def fn():
        sub = mt.filter_cols(mt.s == sample_ids[0])
        return sub.GT.n_alt_alleles().collect()
elif PATTERN == "col":
    def fn():
        sub = mt.filter_rows(mt.row_idx == 0)
        return sub.GT.n_alt_alleles().collect()
elif PATTERN == "sv":
    def fn():
        idx_set = hl.literal(set(idx_variants_scattered), dtype=hl.tset(hl.tint64))
        sub = mt.filter_rows(idx_set.contains(mt.row_idx))
        return sub.GT.n_alt_alleles().collect()
elif PATTERN == "sd":
    def fn():
        chosen = {sample_ids[i] for i in idx_donors_scattered}
        sub = mt.filter_cols(hl.literal(chosen).contains(mt.s))
        return sub.GT.n_alt_alleles().collect()
else:
    raise ValueError(f"unknown pattern {PATTERN!r}")

t0 = time.perf_counter()
fn()
t_ms = (time.perf_counter() - t0) * 1000
print(f"RESULT,hail,{PATTERN},{t_ms:.3f}")
