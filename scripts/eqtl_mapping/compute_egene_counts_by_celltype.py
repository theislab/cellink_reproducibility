#!/usr/bin/env python
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import polars as pl

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from cohort_config import DEFAULT_RESULTS_ROOT, read_celltype_list, load_cohort, results_dir  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cohort", required=True, help="e.g. ukb_european, gh_combined")
    parser.add_argument("--celltypes", nargs="*", default=None,
                         help="restrict to these celltypes (default: every celltype with a tensorqtl.parquet present)")
    parser.add_argument("--results-root", default=str(DEFAULT_RESULTS_ROOT))
    parser.add_argument("--threshold", type=float, default=5e-8)
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()

    results_root = Path(args.results_root)
    out_dir = results_dir("finemap", "_supplementary", results_root=str(results_root))
    out_path = out_dir / f"egene_counts_by_celltype_{args.cohort}.csv"
    if out_path.exists() and not args.overwrite:
        print(f"[compute_egene_counts] {out_path} exists; use --overwrite to redo. Skipping.")
        return 0

    if args.celltypes:
        celltypes = args.celltypes
    else:
        cohort_for_celltype_list = "gh" if args.cohort == "gh_combined" else args.cohort
        celltypes = read_celltype_list(load_cohort(cohort_for_celltype_list))

    rows = []
    for celltype in celltypes:
        nominal_path = results_root / "eqtl" / args.cohort / celltype / "tensorqtl.parquet"
        if not nominal_path.exists():
            print(f"[compute_egene_counts] {args.cohort}/{celltype}: no tensorqtl.parquet, skipping", flush=True)
            continue
        n_egenes = (
            pl.scan_parquet(nominal_path)
            .select(["gene", "pval"])
            .filter(pl.col("pval") < args.threshold)
            .select(pl.col("gene").n_unique())
            .collect()
            .item()
        )
        print(f"[compute_egene_counts] {args.cohort}/{celltype}: {n_egenes:,} eGenes (p<{args.threshold})", flush=True)
        rows.append({"cohort": args.cohort, "celltype": celltype, "threshold": args.threshold, "n_egenes": n_egenes})

    if not rows:
        print(f"[compute_egene_counts] no celltypes had usable input for {args.cohort}; nothing written.")
        return 0

    pl.DataFrame(rows).write_csv(out_path)
    print(f"[compute_egene_counts] wrote {out_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
