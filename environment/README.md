# Environment

`environment.yml` installs cellink (`cellink-tools` 0.3.0) and HiData (`hidata` 0.1.0) from PyPI on Python 3.12,
with every other package pinned.

```
mamba env create -p <path> -f environment/environment.yml
<path>/bin/python -m pip install --no-deps pandas-plink==2.3.2 dask-ml==2025.1.0
export CELLINK_ENV=<path>
source env/cellink.sh
```

pandas-plink (a reader in the Fig. 2a benchmark) declares numpy<2 and dask-ml 2025.1.0 (needed by sgkit with this
scikit-learn) declares dask>=2025.1; both run on the pinned versions, so they are installed without their dependencies. Every script and Snakemake rule runs on `$PY` from `env/cellink.sh`.
