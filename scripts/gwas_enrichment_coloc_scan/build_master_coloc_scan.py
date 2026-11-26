#!/usr/bin/env python
from __future__ import annotations

import argparse
import os
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
SCAN_DIR = ROOT / "results" / "gwas_enrichment" / "coloc_scan"


def main() -> int:
    global SCAN_DIR
    p = argparse.ArgumentParser()
    p.add_argument("--cohorts", nargs="+", default=["ukb_european"])
    p.add_argument("--results-root", default=str(ROOT / "results"))
    args = p.parse_args()
    SCAN_DIR = Path(args.results_root) / "gwas_enrichment" / "coloc_scan"

    parts = []
    for cohort in args.cohorts:
        files = sorted((SCAN_DIR / cohort).glob("*/coloc_scan.parquet"))
        if not files:
            raise FileNotFoundError(f"no coloc_scan.parquet under {SCAN_DIR / cohort}; run run_coloc_scan.py first")
        parts += [pd.read_parquet(f) for f in files]
        print(f"[master] {cohort}: {len(files)} celltypes", flush=True)
    master = pd.concat([d for d in parts if len(d)], ignore_index=True)

    out = SCAN_DIR / "_master_coloc_scan.parquet"
    tmp = out.with_suffix(".parquet.tmp")
    master.to_parquet(tmp, index=False)
    os.replace(tmp, out)
    print(f"[master] {len(master):,} (gene, trait, cohort, celltype) tests, {master['trait'].nunique()} traits, "
          f"{master['gene'].nunique():,} genes -> {out}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
