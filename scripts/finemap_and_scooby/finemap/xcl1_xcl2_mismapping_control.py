import argparse
import random
import re
import subprocess
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ANCHOR_VARIANT = "1:168544200:A:G"
REGION = "chr1:168540000-168583000"
GN_RE = re.compile(rb"GN:Z:(\S+)")
NH_RE = re.compile(rb"NH:i:(\d+)")


def build_donor_bam_list(pgen_prefix: str, sample2genotype: str, bam_roots: list[str], samtools_bin: str,
                          plink2_bin: str, work_dir: Path) -> pd.DataFrame:
    work_dir.mkdir(parents=True, exist_ok=True)
    raw_out = work_dir / "xcl_variant.raw"
    subprocess.run(
        [plink2_bin, "--pfile", pgen_prefix, "--snps", ANCHOR_VARIANT, "--export", "A", "--out", str(raw_out.with_suffix(""))],
        check=True, capture_output=True,
    )
    geno = {}
    with open(raw_out) as f:
        next(f)
        for line in f:
            parts = line.rstrip("\n").split("\t")
            iid, gt = parts[1], parts[-1]
            if gt != "NA":
                geno[iid] = int(round(float(gt)))

    donor2iid = {}
    with open(sample2genotype) as f:
        next(f)
        for line in f:
            parts = line.rstrip("\n").split("\t")
            donor2iid[parts[0]] = parts[1]

    bam_map = {}
    for root in bam_roots:
        for path in Path(root).glob("*/*/*.bam"):
            m = re.match(r"(.+)\.(donor\d+)\.bam$", path.name)
            if not m:
                continue
            bam_map[(path.parent.parent.name, path.parent.name, m.group(2))] = str(path)

    rows = []
    for donor_uid, iid in donor2iid.items():
        if iid not in geno:
            continue
        parts = donor_uid.split("--")
        if len(parts) != 3:
            continue
        key = tuple(parts)
        if key in bam_map:
            rows.append({"donor_uid": donor_uid, "iid": iid, "genotype": geno[iid], "bam_path": bam_map[key]})
    return pd.DataFrame(rows)


def tally_bam(bam_path: str, samtools_bin: str) -> dict:
    proc = subprocess.Popen([samtools_bin, "view", bam_path, REGION], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    out = {"XCL1": Counter(), "XCL2": Counter()}
    total_reads = 0
    for line in proc.stdout:
        total_reads += 1
        gn_m = GN_RE.search(line)
        if not gn_m:
            continue
        gn = gn_m.group(1).decode()
        if gn not in out:
            continue
        nh_m = NH_RE.search(line)
        nh = int(nh_m.group(1)) if nh_m else 1
        out[gn]["total"] += 1
        if nh > 1:
            out[gn]["nh_gt1"] += 1
    proc.wait()
    return {
        "xcl1_total": out["XCL1"]["total"], "xcl1_nh_gt1": out["XCL1"]["nh_gt1"],
        "xcl2_total": out["XCL2"]["total"], "xcl2_nh_gt1": out["XCL2"]["nh_gt1"],
        "region_total_reads": total_reads,
    }


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--pgen-prefix", required=True)
    p.add_argument("--sample2genotype", required=True)
    p.add_argument("--bam-roots", nargs="+", required=True)
    p.add_argument("--samtools-bin", default="samtools")
    p.add_argument("--plink2-bin", default="plink2")
    p.add_argument("--n-per-genotype-group", type=int, default=30)
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--work-dir", default=str(Path(__file__).resolve().parents[3] / "results" / "finemap"
                                             / "_supplementary" / "_mismapping_control"))
    args = p.parse_args()

    work_dir = Path(args.work_dir)
    matched = build_donor_bam_list(args.pgen_prefix, args.sample2genotype, args.bam_roots,
                                    args.samtools_bin, args.plink2_bin, work_dir)
    print(f"[mismapping_control] {len(matched)} donors with both genotype and a BAM available; "
          f"genotype distribution: {matched['genotype'].value_counts().to_dict()}")

    rng = random.Random(args.seed)
    selected = pd.concat([
        matched[matched["genotype"] == gt].sample(
            n=min(args.n_per_genotype_group, (matched["genotype"] == gt).sum()), random_state=args.seed
        )
        for gt in [0, 1, 2]
    ]).reset_index(drop=True)
    print(f"[mismapping_control] selected {len(selected)} donors, {args.n_per_genotype_group} per genotype group")

    records = []
    for i, row in selected.iterrows():
        try:
            tally = tally_bam(row["bam_path"], args.samtools_bin)
        except Exception as e:
            print(f"[mismapping_control] {row['donor_uid']}: ERROR {e}", file=sys.stderr)
            continue
        records.append({**row.to_dict(), **tally})
        print(f"[mismapping_control] [{i + 1}/{len(selected)}] {row['donor_uid']} gt={row['genotype']} "
              f"XCL1={tally['xcl1_total']}(nh>1:{tally['xcl1_nh_gt1']}) XCL2={tally['xcl2_total']}(nh>1:{tally['xcl2_nh_gt1']})")

    results = pd.DataFrame(records)
    out_path = work_dir / "genotype_stratified_read_tally.csv"
    results.to_csv(out_path, index=False)
    print(f"[mismapping_control] wrote {len(results)} rows -> {out_path}")

    for gene in ["xcl1", "xcl2"]:
        results[f"{gene}_nh_frac"] = results[f"{gene}_nh_gt1"] / results[f"{gene}_total"]
        results[f"{gene}_unique"] = results[f"{gene}_total"] - results[f"{gene}_nh_gt1"]

    print("\n=== per-genotype-group means ===")
    summary = results.groupby("genotype")[
        ["xcl1_total", "xcl1_nh_gt1", "xcl1_unique", "xcl1_nh_frac", "xcl2_total", "xcl2_nh_gt1", "xcl2_unique", "xcl2_nh_frac"]
    ].mean()
    print(summary.to_string())

    for gene in ["xcl1", "xcl2"]:
        groups = [results.loc[results["genotype"] == gt, f"{gene}_nh_frac"].dropna() for gt in [0, 1, 2]]
        f_frac, p_frac = stats.f_oneway(*groups)
        groups_abs = [results.loc[results["genotype"] == gt, f"{gene}_nh_gt1"].dropna() for gt in [0, 1, 2]]
        f_abs, p_abs = stats.f_oneway(*groups_abs)
        print(f"{gene}: ANOVA across genotype: NH>1 fraction p={p_frac:.2e}, absolute NH>1 count p={p_abs:.3f}")

    rho1, p1 = stats.spearmanr(results["region_total_reads"], results["xcl1_nh_frac"])
    rho2, p2 = stats.spearmanr(results["region_total_reads"], results["xcl2_nh_frac"])
    print(f"\nNH>1 fraction vs. total sequencing depth (all 90 donors, pooled across genotype): "
          f"XCL1 rho={rho1:.2f} (p={p1:.1e}), XCL2 rho={rho2:.2f} (p={p2:.1e})")

    ratio_by_gt = results.groupby("genotype").apply(lambda g: g["xcl1_total"].sum() / g["xcl2_total"].sum())
    print(f"\nraw BAM-level XCL1/XCL2 read-count ratio by genotype (no eQTL pipeline involved): "
          f"{ratio_by_gt.to_dict()}")


if __name__ == "__main__":
    main()
