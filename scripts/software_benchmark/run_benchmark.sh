#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATA_ROOT="${1:?Usage: run_benchmark.sh <data_root> <output_csv> [n_trials]}"
OUT_CSV="${2:?Usage: run_benchmark.sh <data_root> <output_csv> [n_trials]}"
N_TRIALS="${3:-10}"

CELLINK_PYTHON="${CELLINK_PYTHON:-$PY}"
HAIL_PYTHON="${HAIL_PYTHON:?Set HAIL_PYTHON to a python with hail installed (see README: needs its own env)}"

echo "tool,pattern,time_ms,trial" > "${OUT_CSV}"

evict() {
  local p
  for p in "$@"; do
    vmtouch -e "$(readlink -f "$p")" > /dev/null
  done
}

run_trial() {
  local tool="$1" pattern="$2" trial="$3"
  local line
  case "$tool" in
    cellink)      evict "${DATA_ROOT}/cellink_chr21.zarr" ;;
    pgenlib)      evict "${DATA_ROOT}/real_chr21_subset_pgen.pgen" "${DATA_ROOT}/real_chr21_subset_pgen.pvar" "${DATA_ROOT}/real_chr21_subset_pgen.psam" ;;
    bed_reader|pandas_plink) evict "${DATA_ROOT}/real_chr21_subset.bed" "${DATA_ROOT}/real_chr21_subset.bim" "${DATA_ROOT}/real_chr21_subset.fam" ;;
    cyvcf2)       evict "${DATA_ROOT}/real_chr21_subset_vcf.vcf.gz" "${DATA_ROOT}/real_chr21_subset_vcf.vcf.gz.tbi" ;;
    bgen_reader)  evict "${DATA_ROOT}/real_chr21_subset_bgen.bgen" "${DATA_ROOT}/real_chr21_subset_bgen.sample" "${DATA_ROOT}/real_chr21_subset_bgen.bgen.metadata2.mmm" ;;
    sgkit_vcf2zarr) evict "${DATA_ROOT}/sgkit_vcf2zarr.zarr" ;;
    hail)         evict "${DATA_ROOT}/hail_chr21.mt" ;;
    sgkit_donor_major) evict "${DATA_ROOT}/sgkit_donor_major.zarr" ;;
  esac

  case "$tool" in
    hail)
      line=$(timeout 300 "${HAIL_PYTHON}" "${SCRIPT_DIR}/bench_hail.py" "${pattern}" "${DATA_ROOT}/hail_chr21.mt" 2>/dev/null | grep "^RESULT" || echo "")
      ;;
    *)
      line=$(timeout 300 "${CELLINK_PYTHON}" "${SCRIPT_DIR}/bench_one_tool.py" "${tool}" "${pattern}" "${DATA_ROOT}" 2>/dev/null | grep "^RESULT" || echo "")
      ;;
  esac

  if [[ -n "$line" ]]; then
    # line is RESULT,<tool>,<pattern>,<time_ms>
    echo "${line#RESULT,},${trial}" >> "${OUT_CSV}"
  else
    echo "${tool},${pattern},NA,${trial}" >> "${OUT_CSV}"
  fi
  echo "  ${tool} / ${pattern} / trial ${trial}: $(echo "$line" | cut -d, -f4)"
}

read -r -a TOOLS <<< "${BENCH_TOOLS:-cellink pgenlib bed_reader pandas_plink cyvcf2 bgen_reader sgkit_vcf2zarr sgkit_donor_major hail}"
PATTERNS=(row col sv sd)

for trial in $(seq 1 "${N_TRIALS}"); do
  for tool in "${TOOLS[@]}"; do
    for pattern in "${PATTERNS[@]}"; do
      run_trial "${tool}" "${pattern}" "${trial}"
    done
  done
done

echo "Done. Raw per-trial results written to ${OUT_CSV}"
