#!/usr/bin/env python
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from cohort_config import DEFAULT_DATA_ROOT, DEFAULT_RESULTS_ROOT, celltype_qc_path  # noqa: E402

COLUMNS = ["cohort", "celltype", "n_pseudobulk_donors", "n_donors_ge10_cells"]


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--cohorts", nargs="+", required=True)
    p.add_argument("--data-root", default=str(DEFAULT_DATA_ROOT))
    p.add_argument("--results-root", default=str(DEFAULT_RESULTS_ROOT))
    args = p.parse_args()

    qc = pd.concat([pd.read_csv(celltype_qc_path(c, args.data_root)) for c in args.cohorts], ignore_index=True)
    out = Path(args.results_root) / "eqtl" / "_supplementary" / "donor_qc_by_celltype.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    qc[COLUMNS].to_csv(out, index=False)
    n_pass = int((qc["n_donors_ge10_cells"] >= 100).sum())
    print(f"[donor_qc] {len(qc)} (cohort, celltype) rows, {n_pass} pass the >=100-donor gate -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
