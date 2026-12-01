#!/usr/bin/env python
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from cohort_config import DEFAULT_CONFIG_PATH, DEFAULT_DATA_ROOT, genotype_zarr_path, load_cohort  # noqa: E402


def _dir_size_bytes(path: Path) -> int:
    return sum(f.stat().st_size for f in path.rglob("*") if f.is_file())


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cohort", required=True, help="Cohort key in configs/cohorts.yaml (e.g. ukb, gh)")
    parser.add_argument("--stratum", required=True, choices=["common", "rare"], help="MAF-stratified variant set")
    parser.add_argument("--config", default=str(DEFAULT_CONFIG_PATH))
    parser.add_argument("--data-root", default=str(DEFAULT_DATA_ROOT))
    parser.add_argument("--max-variants", type=int, default=None, help="Cap variants (pilot/debug runs)")
    parser.add_argument("--chunk-variants", type=int, default=4096)
    parser.add_argument("--chunk-samples", type=int, default=4096)
    parser.add_argument("--memory-limit-gb", type=float, default=24.0)
    parser.add_argument("--genotype-encoding", default="2bit", choices=["2bit", "int8"])
    parser.add_argument("--hard-call-threshold", type=float, default=0.5,
                        help="Dense strata: call each dosage within this distance of a genotype; 0.5 calls all")
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()

    from cellink.io import stream_pgen_to_zarr

    cohort_cfg = load_cohort(args.cohort, args.config)
    stratum_cfg = cohort_cfg["genotype"][args.stratum]
    pgen_prefix = stratum_cfg["pgen_prefix"]
    sparse = bool(stratum_cfg["sparse"])

    out_path = genotype_zarr_path(args.cohort, args.stratum, args.data_root)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    manifest_path = out_path.parent / f"{args.stratum}.manifest.json"

    if out_path.exists() and not args.overwrite:
        print(f"[convert_pgen_to_zarr] {out_path} already exists; use --overwrite to redo. Skipping.")
        return 0

    print(f"[convert_pgen_to_zarr] cohort={args.cohort} stratum={args.stratum} sparse={sparse} "
          f"encoding={args.genotype_encoding} hard_call_threshold={args.hard_call_threshold}")
    print(f"[convert_pgen_to_zarr] pgen_prefix={pgen_prefix}")
    print(f"[convert_pgen_to_zarr] output={out_path}")

    t0 = time.time()
    stream_pgen_to_zarr(
        pgen_prefix,
        str(out_path),
        max_variants=args.max_variants,
        chunk_samples=args.chunk_samples,
        chunk_variants=args.chunk_variants,
        memory_limit_gb=args.memory_limit_gb,
        sparse=sparse,
        sparse_format="csc",
        return_adata=False,
        genotype_encoding=args.genotype_encoding,
        hard_call_threshold=None if sparse else args.hard_call_threshold,
    )
    elapsed = time.time() - t0

    out_size = _dir_size_bytes(out_path)
    pgen_size = Path(pgen_prefix + ".pgen").stat().st_size

    manifest = {
        "cohort": args.cohort,
        "stratum": args.stratum,
        "sparse": sparse,
        "genotype_encoding": args.genotype_encoding,
        "hard_call_threshold": None if sparse else args.hard_call_threshold,
        "pgen_prefix": pgen_prefix,
        "output_zarr": str(out_path),
        "elapsed_seconds": elapsed,
        "pgen_size_bytes": pgen_size,
        "zarr_size_bytes": out_size,
        "chunk_variants": args.chunk_variants,
        "chunk_samples": args.chunk_samples,
        "memory_limit_gb": args.memory_limit_gb,
        "max_variants": args.max_variants,
    }
    with open(manifest_path, "w") as f:
        json.dump(manifest, f, indent=2)

    print(f"[convert_pgen_to_zarr] DONE in {elapsed:.1f}s -> {out_path} ({out_size / 1e9:.2f} GB)")
    print(f"[convert_pgen_to_zarr] manifest -> {manifest_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
