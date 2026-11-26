import argparse
import re
import subprocess
import sys
from multiprocessing import Pool
from pathlib import Path

import edlib
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "common"))
from cohort_config import DEFAULT_DATA_ROOT, results_dir  # noqa: E402

SAMTOOLS = "/software/team301/samtools/samtools"
FASTA = "/software/cellgen/cellgeni/refdata_10x/refdata-gex-GRCh38-2020-A/fasta/genome.fa"
XCL2_WINDOW = "chr1:168539500-168546600"
XCL1_WINDOW = "chr1:168574000-168583000"
MANIFEST = DEFAULT_DATA_ROOT / "finemap" / "_supplementary" / "_mismapping_control" / "genotype_stratified_read_tally.csv"
RC = str.maketrans("ACGTN", "TGCAN")


def fetch(region):
    out = subprocess.run([SAMTOOLS, "faidx", FASTA, region], capture_output=True, text=True, check=True).stdout
    return "".join(out.split("\n")[1:]).upper()


REF = {}


def distance(seq, ref):
    # strand-aware, inverted copies
    return min(edlib.align(seq, ref, mode="HW", task="distance")["editDistance"],
               edlib.align(seq.translate(RC)[::-1], ref, mode="HW", task="distance")["editDistance"])


def read_donor(task):
    donor, bam = task
    proc = subprocess.run([SAMTOOLS, "view", bam, XCL2_WINDOW, XCL1_WINDOW], capture_output=True, text=True)
    warn = proc.stderr.lower()
    if proc.returncode != 0 or "trunc" in warn or "eof" in warn:
        return donor, [], proc.stderr.strip()[:200]
    seen, rows = set(), []
    for line in proc.stdout.splitlines():
        f = line.split("\t")
        flag = int(f[1])
        key = (f[0], flag, f[3])
        if key in seen or flag & 256:
            continue
        seen.add(key)
        tags = {t[:2]: t[5:] for t in f[11:]}
        row = dict(donor_uid=donor, pos=int(f[3]), cigar=f[5], flag=flag, mapq=int(f[4]), GN=tags.get("GN", ""),
                   NH=int(tags.get("NH", "0")), xf=int(tags.get("xf", "-1")), CB=tags.get("CB", ""), UB=tags.get("UB", ""))
        if "N" not in f[5]:
            row["d_xcl1"], row["d_xcl2"] = distance(f[9], REF["XCL1"]), distance(f[9], REF["XCL2"])
        rows.append(row)
    return donor, rows, ""


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--shard-index", type=int, default=0)
    p.add_argument("--n-shards", type=int, default=1)
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--manifest", default=str(MANIFEST), help="donor_uid, bam_path table")
    p.add_argument("--max-donors", type=int, default=None, help="testing only")
    p.add_argument("--out-dir", default=None)
    args = p.parse_args()
    REF["XCL1"], REF["XCL2"] = fetch(XCL1_WINDOW), fetch(XCL2_WINDOW)
    manifest = pd.read_csv(args.manifest).iloc[args.shard_index :: args.n_shards]
    if args.max_donors:
        manifest = manifest.head(args.max_donors)
    out_dir = Path(args.out_dir) if args.out_dir else results_dir("finemap", "_supplementary", "xcl1_xcl2_read_control")
    out_dir.mkdir(parents=True, exist_ok=True)
    rows, status = [], []
    with Pool(args.workers) as pool:
        for i, (donor, recs, err) in enumerate(pool.imap_unordered(read_donor, zip(manifest.donor_uid, manifest.bam_path))):
            rows += recs
            status.append(dict(donor_uid=donor, n_reads=len(recs), error=err))
            if (i + 1) % 50 == 0:
                print(f"{i + 1}/{len(manifest)}", flush=True)
    pd.DataFrame(rows).to_parquet(out_dir / f"reads_shard{args.shard_index:02d}.parquet", index=False)
    pd.DataFrame(status).to_csv(out_dir / f"bam_status_shard{args.shard_index:02d}.csv", index=False)
    print(f"shard {args.shard_index}: {len(manifest)} donors, {len(rows):,} reads, "
          f"{sum(bool(s['error']) for s in status)} BAM errors", flush=True)


if __name__ == "__main__":
    main()
