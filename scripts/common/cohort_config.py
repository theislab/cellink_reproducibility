from __future__ import annotations

import functools
import json
from pathlib import Path

import yaml

QTL_SECTION_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG_PATH = QTL_SECTION_ROOT / "scripts" / "hidata_construction" / "configs" / "cohorts.yaml"
DEFAULT_DATA_ROOT = QTL_SECTION_ROOT / "data"
DEFAULT_RESULTS_ROOT = QTL_SECTION_ROOT / "results"
RESTRICTED_IDS_PATH = QTL_SECTION_ROOT / "configs" / "restricted_ids.json"


@functools.lru_cache(maxsize=None)
def _load_all(config_path: str) -> dict:
    with open(config_path) as f:
        return yaml.safe_load(f)


def load_cohort(cohort: str, config_path: str | Path = DEFAULT_CONFIG_PATH) -> dict:
    cfg = _load_all(str(config_path))
    if cohort not in cfg:
        raise KeyError(f"Unknown cohort {cohort!r}. Known cohorts: {sorted(cfg)}. Edit {config_path} to add one.")
    return cfg[cohort]


def list_cohorts(config_path: str | Path = DEFAULT_CONFIG_PATH) -> list[str]:
    return sorted(_load_all(str(config_path)))


def restricted_ids(key: str, path: str | Path = RESTRICTED_IDS_PATH) -> list[str]:
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f'{path} is not shipped; create it with a "{key}" list')
    with open(path) as f:
        return json.load(f)[key]


def genotype_zarr_path(cohort: str, stratum: str, data_root: str | Path = DEFAULT_DATA_ROOT) -> Path:
    return Path(data_root) / "genotypes" / cohort / f"{stratum}.zarr"


def hidata_path(cohort: str, data_root: str | Path = DEFAULT_DATA_ROOT) -> Path:
    return Path(data_root) / "hidata" / f"{cohort}.hd.zarr"


def celltype_qc_path(cohort: str, data_root: str | Path = DEFAULT_DATA_ROOT) -> Path:
    return Path(data_root) / "hidata" / f"{cohort}.celltype_qc.csv"


QC_MIN_CELLS = 10
QC_MIN_DONORS = 100


def results_dir(*parts: str, results_root: str | Path = DEFAULT_RESULTS_ROOT) -> Path:
    p = Path(results_root).joinpath(*parts)
    p.mkdir(parents=True, exist_ok=True)
    return p


def read_celltype_list(cohort_cfg: dict) -> list[str]:
    with open(cohort_cfg["celltype_list"]) as f:
        return [line.strip() for line in f if line.strip()]


EQTL_COHORT_DIR_OVERRIDE = {
    "gh": "gh_combined",
    "ukb": "ukb_european",
}


def eqtl_cohort_dir(cohort: str) -> str:
    return EQTL_COHORT_DIR_OVERRIDE.get(cohort, cohort)
