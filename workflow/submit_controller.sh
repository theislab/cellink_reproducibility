#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
source env/cellink.sh
SMK=/lustre/scratch124/humgen/projects_v2/cardinal_analysis/analysis/la17/cellink_analysis/cellink_paper_data/snakemake_venv/bin/snakemake
stamp=$(date -u +%Y%m%dT%H%M%SZ)
prov=data/provenance/$stamp
mkdir -p data/logs/controller "$prov"
{
  echo "launch_utc: $stamp"
  echo "packages: $($PY -m pip show cellink-tools hidata | grep -E '^(Name|Version):' | paste -sd' ')"
  echo "repo: $(git rev-parse HEAD) ($(git branch --show-current)) + uncommitted changes in repo_snapshot.tar.gz"
  echo "python: $($PY --version 2>&1)"
  echo "snakemake: $($SMK --version)"
  echo "args: $*"
} > "$prov/PROVENANCE.txt"
git status --short > "$prov/repo_status.txt"
git diff > "$prov/repo_tracked_changes.diff"
git ls-files --others --exclude-standard -- scripts workflow env paper_figures | tar -czf "$prov/repo_snapshot.tar.gz" -T - workflow env scripts paper_figures/make_paper_figures.ipynb
$PY -m pip freeze > "$prov/pip_freeze_cellink_env.txt" 2>/dev/null
if [ "${LOCAL:-0}" = 1 ]; then
  # runs on this node, no queue wait
  setsid nohup $SMK -s workflow/Snakefile --profile workflow/profile "$@" \
    > "data/logs/controller/snakemake.local.$stamp.log" 2>&1 < /dev/null &
  echo "controller pid $! log data/logs/controller/snakemake.local.$stamp.log"
else
  bsub -G cardinal_analysis -q week -n 1 -M 8000 \
    -R "select[mem>8000] rusage[mem=8000] span[hosts=1]" \
    -J cellink_snakemake -o data/logs/controller/snakemake.%J.log \
    "$SMK -s workflow/Snakefile --profile workflow/profile $*"
fi
echo "provenance: $prov"
