#!/usr/bin/env python
from __future__ import annotations

import argparse
import gzip
import subprocess
import sys
from io import BytesIO
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from gwas_traits import DISEASE_TRAITS  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
SUMSTATS_DIR = ROOT / "results" / "gwas_enrichment" / "disease_sumstats"
OUT_CSV = ROOT / "results" / "gwas_enrichment" / "coloc_scan" / "_gwas_loci_counts_cache.csv"

CLUMP_WINDOW_BP = 500_000  # distance-based, not LD
PVAL_THRESH = 5e-8


def _header_indices(path: Path) -> tuple[int, int, int]:
    with gzip.open(path, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
    idx = {name: i + 1 for i, name in enumerate(header)}
    for need in ("chromosome", "base_pair_location", "p_value"):
        if need not in idx:
            raise KeyError(f"{path}: missing column {need!r} in header {header}")
    return idx["chromosome"], idx["base_pair_location"], idx["p_value"]


def _extract_significant(path: Path, chr_i: int, pos_i: int, pval_i: int) -> pd.DataFrame:
    awk_prog = (f'NR>1 && ${pval_i} != "NA" && ${pval_i}+0 < {PVAL_THRESH} '
                f'{{print ${chr_i}"\\t"${pos_i}"\\t"${pval_i}}}')
    zcat = subprocess.Popen(["zcat", str(path)], stdout=subprocess.PIPE)
    awk = subprocess.Popen(["awk", "-F", "\t", awk_prog], stdin=zcat.stdout, stdout=subprocess.PIPE)
    zcat.stdout.close()
    out, _ = awk.communicate()
    zcat.wait()
    if not out.strip():
        return pd.DataFrame(columns=["chrom", "pos", "pval"])
    df = pd.read_csv(BytesIO(out), sep="\t", header=None, names=["chrom", "pos", "pval"], dtype={"chrom": str})
    df["pos"] = pd.to_numeric(df["pos"], errors="coerce")
    df["pval"] = pd.to_numeric(df["pval"], errors="coerce")
    return df.dropna()


def _greedy_clump(df: pd.DataFrame, window: int = CLUMP_WINDOW_BP) -> int:
    if df.empty:
        return 0
    n_loci = 0
    for _, sub in df.groupby("chrom"):
        positions = sub.sort_values("pval")["pos"].to_numpy()
        used = np.zeros(len(positions), dtype=bool)
        for i in range(len(positions)):
            if used[i]:
                continue
            n_loci += 1
            used = used | (np.abs(positions - positions[i]) <= window)
    return n_loci


def main() -> int:
    global SUMSTATS_DIR, OUT_CSV
    p = argparse.ArgumentParser()
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("--results-root", default=str(ROOT / "results"))
    args = p.parse_args()
    SUMSTATS_DIR = Path(args.results_root) / "gwas_enrichment" / "disease_sumstats"
    OUT_CSV = Path(args.results_root) / "gwas_enrichment" / "coloc_scan" / "_gwas_loci_counts_cache.csv"
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)

    if OUT_CSV.exists() and not args.overwrite:
        print(f"{OUT_CSV} already exists, pass --overwrite to redo", flush=True)
        return 0

    results = []
    for trait, accession in DISEASE_TRAITS["ukb"].items():
        fpath = next(SUMSTATS_DIR.glob(f"{trait}.{accession}.tsv.gz"), None)
        if fpath is None:
            print(f"[count_gwas_loci][MISSING] {trait} {accession} under {SUMSTATS_DIR}", flush=True)
            results.append({"trait": trait, "accession": accession, "n_sig_snps": None, "n_loci_clumped": None})
            continue
        chr_i, pos_i, pval_i = _header_indices(fpath)
        sig = _extract_significant(fpath, chr_i, pos_i, pval_i)
        n_sig = len(sig)
        n_loci = _greedy_clump(sig)
        print(f"[count_gwas_loci] {trait} ({accession}): n_sig_snps={n_sig:,} n_loci_clumped={n_loci}", flush=True)
        results.append({"trait": trait, "accession": accession, "n_sig_snps": n_sig, "n_loci_clumped": n_loci})
        pd.DataFrame(results).to_csv(OUT_CSV, index=False)

    print(f"wrote {OUT_CSV}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
