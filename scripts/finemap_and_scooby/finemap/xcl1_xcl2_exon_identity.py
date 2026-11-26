from __future__ import annotations

import argparse
import gzip
import re
import subprocess
from pathlib import Path

import edlib
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
REF = "/software/cellgen/cellgeni/refdata_10x/refdata-gex-GRCh38-2020-A"
SAMTOOLS = "/software/team301/samtools/samtools"
COMP = str.maketrans("ACGTN", "TGCAN")


def features(gtf: str, gene: str) -> dict[str, list[tuple[str, int, int, str]]]:
    out = {"exon": [], "CDS": []}
    opener = gzip.open if gtf.endswith(".gz") else open
    with opener(gtf, "rt") as f:
        for line in f:
            x = line.split("\t")
            if len(x) > 8 and x[2] in out and re.search(rf'gene_name "{gene}"', x[8]):
                out[x[2]].append((x[0], int(x[3]), int(x[4]), x[6]))
    return {k: sorted(set(v), key=lambda e: e[1] if e[3] == "+" else -e[1]) for k, v in out.items()}


def seq(fasta: str, chrom: str, start: int, end: int, strand: str) -> str:
    s = subprocess.run([SAMTOOLS, "faidx", fasta, f"{chrom}:{start}-{end}"], capture_output=True, text=True, check=True).stdout
    s = "".join(s.split("\n")[1:]).upper()
    return s if strand == "+" else s[::-1].translate(COMP)


def identity(a: str, b: str) -> tuple[float, int]:
    short, long_ = sorted((a, b), key=len)
    # shorter aligned within longer
    r = edlib.align(short, long_, mode="HW" if len(short) < len(long_) else "NW", task="path")
    m = edlib.getNiceAlignment(r, short, long_)["matched_aligned"]
    return m.count("|") / len(m), len(m)


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--ref", default=REF)
    p.add_argument("--out", default=str(ROOT / "results" / "finemap" / "_supplementary" / "xcl1_xcl2_exon_identity.csv"))
    args = p.parse_args()
    gtf, fasta = f"{args.ref}/genes/genes.gtf", f"{args.ref}/fasta/genome.fa"
    x1, x2 = features(gtf, "XCL1"), features(gtf, "XCL2")

    rows = []
    for kind in ("CDS", "exon"):
        assert len(x1[kind]) == len(x2[kind]), kind
        for k, (e1, e2) in enumerate(zip(x1[kind], x2[kind]), 1):
            s1, s2 = seq(fasta, *e1), seq(fasta, *e2)
            ident, cols = identity(s1, s2)
            rows.append({"feature": kind, "exon": k, "xcl1_bp": len(s1), "xcl2_bp": len(s2),
                         "aligned_columns": cols, "identity_pct": round(100 * ident, 1)})
    out = pd.DataFrame(rows)
    out.to_csv(args.out, index=False)
    print(out.to_string(index=False))
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
