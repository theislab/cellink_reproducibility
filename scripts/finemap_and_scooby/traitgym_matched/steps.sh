#!/bin/bash
set -euo pipefail

S=$(dirname "$(readlink -f "$0")")
REPRO=$(readlink -f "$S/../../..")
RES=$REPRO/data/traitgym_resources
OUT=$REPRO/data/finemap_genomewide_expanded_scooby5088_rescore/traitgym_matched
PY=${PY:?source env/cellink.sh first}
SINGULARITY=/software/singularity/3.11.4/bin/singularity
export SINGULARITY_CACHEDIR=$RES/.singularity_cache
export SINGULARITY_TMPDIR=${TMPDIR:-/tmp}

case "$1" in
    annot)
        $PY "$S/fetch_resources.py" annotation ;;
    ldscore)
        $PY "$S/fetch_resources.py" ldscore
        if [ ! -x "$RES/hail_venv/bin/python" ]; then
            $PY -m venv "$RES/hail_venv"
            PIP_CACHE_DIR=$RES/.pip_cache "$RES/hail_venv/bin/pip" install -q hail==0.2.130.post1
        fi
        mkdir -p "$RES/hail_tmp"
        PYSPARK_SUBMIT_ARGS="--driver-memory 48g pyspark-shell" \
            "$RES/hail_venv/bin/python" "$S/ldscore_to_tsv.py" "$RES/UKBB.EUR.ldscore.ht" "$RES/UKBB.EUR.ldscore.tsv" "$RES/hail_tmp" ;;
    vepcache)
        $PY "$S/fetch_resources.py" vep ;;
    pool)
        $PY "$S/build_pool.py" ;;
    vep)
        $SINGULARITY exec -B /lustre/scratch124 "$RES/ensembl-vep_release_109.1.sif" vep \
            -i "$OUT/vep_input.tsv.gz" -o "$OUT/vep_output.tsv.gz" --fork "${LSB_DJOB_NUMPROC:-16}" --cache --dir_cache "$RES/vep_cache" \
            --format ensembl --most_severe --compress_output gzip --tab --distance 1000 --offline --force_overwrite ;;
    match)
        $PY "$S/match_controls.py" ;;
    submit)
        $PY "$S/submit_scoring.py" ;;
esac
