export CONDA_ENV=${CELLINK_ENV:?set CELLINK_ENV to the environment built from environment/environment.yml}
export PY=$CONDA_ENV/bin/python
export PATH=$CONDA_ENV/bin:$PATH
export R_HOME=$CONDA_ENV/lib/R
export REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
export CELLINK_DATA=/lustre/scratch124/humgen/projects_v2/cardinal_analysis/analysis/la17/cellink_analysis/cellink_paper_data/cellink_data
export PYTHONUNBUFFERED=1
export NUMPY_MADVISE_HUGEPAGE=0
