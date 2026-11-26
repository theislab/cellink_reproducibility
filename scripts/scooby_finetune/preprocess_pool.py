#!/usr/bin/env python
import argparse
import time
from pathlib import Path

import anndata as ad
import scipy.sparse
import snapatac2_scooby as sp

parser = argparse.ArgumentParser()
parser.add_argument("--pool-dir", required=True, help="Directory containing one pool's donor BAMs")
parser.add_argument("--out-dir", required=True, help="Where to write this pool's merged plus/minus h5ads")
args = parser.parse_args()

POOL_DIR = Path(args.pool_dir)
POOL_ID = POOL_DIR.name
OUT = Path(args.out_dir)
OUT.mkdir(parents=True, exist_ok=True)
PER_DONOR_DIR = OUT / "per_donor"
PER_DONOR_DIR.mkdir(exist_ok=True)

out_plus = OUT / f"snapatac_{POOL_ID}_plus.h5ad"
out_minus = OUT / f"snapatac_{POOL_ID}_minus.h5ad"
if out_plus.exists() and out_minus.exists():
    print(f"[{POOL_ID}] {out_plus} and {out_minus} already exist -- skipping (delete both to recompute)")
    raise SystemExit(0)

bam_paths = sorted(POOL_DIR.glob("*.bam"))
print(f"found {len(bam_paths)} donor BAMs in {POOL_DIR}")

plus_adatas, minus_adatas, donor_ids = [], [], []

for bam_path in bam_paths:
    donor_id = bam_path.stem  # e.g. {pool_id}.donor{n}
    print(f"\n=== {donor_id} ({bam_path.stat().st_size/1e6:.0f}MB) ===")
    t0 = time.time()
    frag_prefix = str(PER_DONOR_DIR / f"{donor_id}.fragments.bed.gz")
    plus_path = str(PER_DONOR_DIR / f"{donor_id}.fragments.bed.plus.gz")
    minus_path = str(PER_DONOR_DIR / f"{donor_id}.fragments.bed.minus.gz")
    if Path(plus_path).exists() and Path(minus_path).exists():
        print(f"[{donor_id}] fragment files already exist, skipping make_fragment_file")
        stats = {"sequenced_reads": None, "frac_confidently_mapped": float("nan")}
    else:
        stats = sp.pp.make_fragment_file(
            bam_file=str(bam_path), output_file=frag_prefix,
            barcode_tag="CB", umi_tag="UB", umi_regex=None,
            stranded=True, is_paired=False, shift_left=0, shift_right=0, xf_filter=True,
        )
    cov_plus = sp.pp.import_fragments(plus_path, chrom_sizes=sp.genome.hg38, min_num_fragments=0, n_jobs=-1)
    cov_minus = sp.pp.import_fragments(minus_path, chrom_sizes=sp.genome.hg38, min_num_fragments=0, n_jobs=-1)
    cov_plus.obs_names = [f"{POOL_ID}.{donor_id}_{bc}" for bc in cov_plus.obs_names]
    cov_minus.obs_names = [f"{POOL_ID}.{donor_id}_{bc}" for bc in cov_minus.obs_names]
    print(f"[{donor_id}] n_cells={cov_plus.n_obs}, sequenced_reads={stats.get('sequenced_reads')}, "
          f"frac_confidently_mapped={stats.get('frac_confidently_mapped')}, took {time.time()-t0:.1f}s")
    plus_adatas.append(cov_plus)
    minus_adatas.append(cov_minus)
    donor_ids.append(donor_id)

print(f"\nmerging {len(plus_adatas)} donors for pool {POOL_ID}...")
ref_seqs = plus_adatas[0].uns["reference_sequences"].copy()

merged_plus = ad.AnnData(X=scipy.sparse.csr_matrix((sum(a.n_obs for a in plus_adatas), 0)))
merged_plus.obsm["fragment_single"] = scipy.sparse.vstack([a.obsm["fragment_single"] for a in plus_adatas]).tocsr()
merged_plus.var = plus_adatas[0].var.copy()
merged_plus.obs_names = sum([list(a.obs_names) for a in plus_adatas], [])
merged_plus.uns["reference_sequences"] = ref_seqs

merged_minus = ad.AnnData(X=scipy.sparse.csr_matrix((sum(a.n_obs for a in minus_adatas), 0)))
merged_minus.obsm["fragment_single"] = scipy.sparse.vstack([a.obsm["fragment_single"] for a in minus_adatas]).tocsr()
merged_minus.var = minus_adatas[0].var.copy()
merged_minus.obs_names = sum([list(a.obs_names) for a in minus_adatas], [])
merged_minus.uns["reference_sequences"] = ref_seqs

print(f"merged plus:  n_obs={merged_plus.n_obs}, nnz={merged_plus.obsm['fragment_single'].nnz}")
print(f"merged minus: n_obs={merged_minus.n_obs}, nnz={merged_minus.obsm['fragment_single'].nnz}")

merged_plus.write(str(out_plus))
merged_minus.write(str(out_minus))
print(f"wrote {out_plus} ({out_plus.stat().st_size/1e6:.1f}MB)")
print(f"wrote {out_minus} ({out_minus.stat().st_size/1e6:.1f}MB)")

with open(OUT / f"{POOL_ID}.donor_manifest.txt", "w") as f:
    for d in donor_ids:
        f.write(d + "\n")

print("\nDONE")
