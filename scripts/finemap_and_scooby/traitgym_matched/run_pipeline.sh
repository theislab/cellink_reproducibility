#!/bin/bash
set -euo pipefail
set -f

S=$(dirname "$(readlink -f "$0")")
REPRO=$(readlink -f "$S/../../..")
L=$REPRO/data/finemap_genomewide_expanded_scooby5088_rescore/traitgym_matched/logs
mkdir -p "$L" "$REPRO/data/traitgym_resources/.singularity_cache"

submit() {
    local name=$1 queue=$2 cores=$3 mem=$4 depend=$5
    bsub -G cardinal_analysis -q "$queue" -J "tgm_$name" -n "$cores" -M "$mem" -R "select[mem>$mem]" -R "rusage[mem=$mem]" \
        -R "span[hosts=1]" ${depend:+-w "$depend"} -o "$L/$name.%J.log" \
        "sg cardinal_analysis -c 'bash $S/steps.sh $name'" | grep -o '<[0-9]*>' | head -1 | tr -d '<>'
}

annot=$(submit annot normal 1 4000 "")
ldscore=$(submit ldscore long 8 64000 "")
vepcache=$(submit vepcache long 2 8000 "")
pool=$(submit pool long 2 128000 "done($annot)")
vep=$(submit vep long 16 32000 "done($vepcache) && done($pool)")
match=$(submit match long 2 160000 "done($ldscore) && done($vep)")
scoring=$(submit submit normal 1 4000 "done($match)")
echo "annot=$annot ldscore=$ldscore vepcache=$vepcache pool=$pool vep=$vep match=$match submit=$scoring"
