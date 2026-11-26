#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATA_ROOT="${1:?Usage: prepare_data.sh <data_root> <source_pgen_prefix>}"
SRC_PGEN="${2:?Usage: prepare_data.sh <data_root> <source_pgen_prefix>}"

CELLINK_PYTHON="${CELLINK_PYTHON:-$PY}"
HAIL_PYTHON="${HAIL_PYTHON:?Set HAIL_PYTHON to a python with hail installed (see README: needs its own env)}"
PLINK2="${PLINK2:-plink2}"

mkdir -p "${DATA_ROOT}"
cd "${DATA_ROOT}"

echo "=== PGEN (canonical source; also used directly by pgenlib) ==="
if [[ ! -f real_chr21_subset_pgen.pgen ]]; then
  cp "${SRC_PGEN}.pgen" real_chr21_subset_pgen.pgen
  cp "${SRC_PGEN}.pvar" real_chr21_subset_pgen.pvar
  cp "${SRC_PGEN}.psam" real_chr21_subset_pgen.psam
fi

echo "=== PLINK1 BED (for bed_reader, pandas_plink, Hail) ==="
if [[ ! -f real_chr21_subset.bed ]]; then
  "${PLINK2}" --pfile real_chr21_subset_pgen --make-bed --out real_chr21_subset
fi

echo "=== VCF (for cyvcf2) ==="
if [[ ! -f real_chr21_subset_vcf.vcf.gz ]]; then
  "${PLINK2}" --pfile real_chr21_subset_pgen --export vcf bgz --out real_chr21_subset_vcf
  tabix -p vcf real_chr21_subset_vcf.vcf.gz
fi

echo "=== BGEN (for bgen_reader) ==="
if [[ ! -f real_chr21_subset_bgen.bgen ]]; then
  "${PLINK2}" --pfile real_chr21_subset_pgen --export bgen-1.3 --out real_chr21_subset_bgen
fi

echo "=== cellink zarr (2-bit genotypes, chunks of all donors x 1,024 variants) ==="
if [[ ! -d cellink_chr21.zarr ]]; then
  "${CELLINK_PYTHON}" -c "
import cellink.io as cio
cio.stream_pgen_to_zarr('real_chr21_subset_pgen.pgen', 'cellink_chr21.zarr',
                         chunk_samples=4783, chunk_variants=1024, return_adata=False)
"
fi

echo "=== sgkit from VCF (bio2zarr vcf_to_zarr) ==="
if [[ ! -d sgkit_vcf2zarr.zarr ]]; then
  "${CELLINK_PYTHON}" -c "
import bio2zarr.vcf as bv
bv.convert(['real_chr21_subset_vcf.vcf.gz'], 'sgkit_vcf2zarr.zarr',
           samples_chunk_size=4783, variants_chunk_size=1024, show_progress=True)
"
fi

echo "=== sgkit donor-major rechunk (chunking-fairness check; plain zarr, no sgkit import needed) ==="
if [[ ! -d sgkit_donor_major.zarr ]]; then
  "${CELLINK_PYTHON}" -c "
import zarr
from zarr.codecs import BloscCodec, BloscShuffle

N_DONORS, N_VARIANTS, SMALL_CHUNK = 4783, 134987, 64
src = zarr.open('sgkit_vcf2zarr.zarr/call_genotype', mode='r')
assert src.shape == (N_VARIANTS, N_DONORS, 2), src.shape

dst_root = zarr.open_group('sgkit_donor_major.zarr', mode='w')
dst = dst_root.create_dataset('call_genotype', shape=src.shape, chunks=(N_VARIANTS, SMALL_CHUNK, 2),
                               dtype=src.dtype, compressors=(BloscCodec(cname='zstd', clevel=7, shuffle=BloscShuffle.bitshuffle),))
n_blocks = (N_DONORS + SMALL_CHUNK - 1) // SMALL_CHUNK
for i in range(n_blocks):
    s, e = i * SMALL_CHUNK, min((i + 1) * SMALL_CHUNK, N_DONORS)
    dst[:, s:e, :] = src[:, s:e, :]
zarr.consolidate_metadata(dst_root.store)
print('wrote sgkit_donor_major.zarr')
"
fi

echo "=== Hail MatrixTable checkpoint (needs the Hail venv, see README) ==="
if [[ ! -d hail_chr21.mt ]]; then
  "${HAIL_PYTHON}" -c "
import hail as hl
hl.init(log='hail_prepare.log', quiet=True, idempotent=True)  # cwd is DATA_ROOT (see 'cd' above)
mt = hl.import_plink(bed='real_chr21_subset.bed', bim='real_chr21_subset.bim', fam='real_chr21_subset.fam',
                      reference_genome=None)
mt.checkpoint('hail_chr21.mt', overwrite=True)
"
fi

echo "All data prepared in ${DATA_ROOT}"
