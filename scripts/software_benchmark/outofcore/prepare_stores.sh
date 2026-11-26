#!/usr/bin/env bash
set -euo pipefail

DATA_ROOT="${1:?Usage: prepare_stores.sh <data_root> <source_pgen_prefix>}"
SRC_PGEN="${2:?Usage: prepare_stores.sh <data_root> <source_pgen_prefix>}"

CELLINK_PYTHON="${CELLINK_PYTHON:-$PY}"
PLINK2="${PLINK2:-plink2}"
THREADS="${LSB_DJOB_NUMPROC:-4}"
N_DONORS=$(($(wc -l < "${SRC_PGEN}.psam") - 1))

for spec in chr21:21 chr1:1 chr1to6:1-6 autosomes:1-22; do
  name="${spec%%:*}"
  chroms="${spec#*:}"
  out="${DATA_ROOT}/${name}"
  [[ -d "${out}/cellink.zarr" ]] && continue
  echo "=== ${name} (chromosomes ${chroms}, ${N_DONORS} donors) ==="
  mkdir -p "${out}"
  pgen="${SRC_PGEN}"
  if [[ "${chroms}" != 1-22 ]]; then
    "${PLINK2}" --pfile "${SRC_PGEN}" --chr "${chroms}" --make-pgen --threads "${THREADS}" --out "${out}/geno"
    pgen="${out}/geno"
  fi
  "${CELLINK_PYTHON}" -c "
import cellink.io as cio
cio.stream_pgen_to_zarr('${pgen}.pgen', '${out}/cellink.zarr', chunk_samples=${N_DONORS}, chunk_variants=1024,
                        return_adata=False)
"
  rm -f "${out}"/geno.{pgen,pvar,psam}
done
