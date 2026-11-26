#!/usr/bin/env python
from __future__ import annotations

import argparse
import glob
import sys
from pathlib import Path

import pyarrow.parquet as pq
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from cohort_config import DEFAULT_RESULTS_ROOT  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--results-root", default=str(DEFAULT_RESULTS_ROOT))
    parser.add_argument("--threshold", type=float, default=5e-8)
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()

    results_root = Path(args.results_root)
    out_path = results_root / "gwas_enrichment" / "coloc_scan" / "_egene_set_cache.csv"
    if out_path.exists() and not args.overwrite:
        print(f"[compute_egene_set_cache] {out_path} exists; use --overwrite to redo. Skipping.")
        return 0

    rows = []
    for eqtl_file in glob.glob(str(results_root / "eqtl" / "*" / "*" / "tensorqtl.parquet")):
        parts = eqtl_file.split("/")
        cohort, celltype = parts[-3], parts[-2]
        table = pq.read_table(eqtl_file, columns=["gene", "pval"], filters=[("pval", "<", args.threshold)])
        for gene in set(table.column("gene").to_pylist()):
            rows.append((cohort, celltype, gene))
        print(f"[compute_egene_set_cache] {cohort}/{celltype}: {len(set(table.column('gene').to_pylist())):,} eGenes so far", flush=True)

    egene_set = set(rows)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(egene_set, columns=["cohort", "celltype", "gene"]).to_csv(out_path, index=False)
    print(f"[compute_egene_set_cache] wrote {len(egene_set):,} (cohort,celltype,gene) triples to {out_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
