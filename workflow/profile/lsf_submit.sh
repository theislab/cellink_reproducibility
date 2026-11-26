#!/bin/bash
set -euo pipefail
q=$1; n=$2; m=$3; t=$4; name=$5; sel=$6; script=$7
extra=""
[ "$sel" != "none" ] && extra=" && $sel"
mkdir -p data/logs/lsf
out=$(bsub -G cardinal_analysis -q "$q" -n "$n" -R "select[mem>$m$extra] rusage[mem=$m] span[hosts=1]" -M "$m" -W "$t" \
  -J "smk_$name" -o "data/logs/lsf/$name.%J.log" -e "data/logs/lsf/$name.%J.log" "$script")
echo "$out" | grep -o "<[0-9]*>" | head -1 | tr -d "<>"
