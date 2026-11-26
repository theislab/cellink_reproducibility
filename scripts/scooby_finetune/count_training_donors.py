from __future__ import annotations

import argparse
import glob
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parents[2]
PILOT = Path("/lustre/scratch124/humgen/projects_v2/cardinal_analysis/analysis/la17/cellink_analysis/scooby_finetune_pilot/ukb_train_fullcohort5088")
BAMS = "/lustre/scratch124/humgen/projects_v2/cardinal_analysis/cardinal_three_prime/ukb_return"


def pool(slot: str) -> str:
    return slot.split(".")[0]


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--run-dir", default=str(PILOT))
    p.add_argument("--bam-root", default=BAMS)
    p.add_argument("--out", default=str(ROOT / "results" / "scooby_finetune" / "training_donor_counts.csv"))
    args = p.parse_args()

    rows = []
    for f in glob.glob(f"{args.bam_root}/*Pools_ukbb_donors_bam/*/*/*_gt_assign_gtcheck_donor_assignments.csv"):
        a = pd.read_csv(f)
        slot = Path(f).name.replace("_gt_assign_gtcheck_donor_assignments.csv", "")
        rows.append((slot, a["donor_gt"].iloc[0] if len(a) else None))
    assign = pd.DataFrame(rows, columns=["slot", "donor_gt"]).drop_duplicates("slot").set_index("slot")
    pools_all = {Path(d).name for d in glob.glob(f"{args.bam_root}/*Pools_ukbb_donors_bam/*/CRD_*")}

    obs = pq.read_table(Path(args.run_dir) / "embedding.pq", columns=["obs_names"]).column("obs_names").to_pandas().astype(str)
    # pool.pool.donorN_barcode
    cells = obs.str.rsplit("_", n=1).str[0].str.split(".", n=1).str[1].value_counts()
    gt = assign["donor_gt"].reindex(cells.index)
    pools_used = {pool(s) for s in cells.index}

    out = pd.DataFrame([
        ("pools_demultiplexed", len(pools_all)),
        ("donor_assignment_files", len(assign)),
        ("pools_in_training", len(pools_used)),
        ("pools_failed_preprocessing", len(pools_all - pools_used)),
        ("donor_slots_in_training", len(cells)),
        ("slots_without_assignment", int(gt.isna().sum())),
        ("unique_donors_in_training", int(gt.dropna().nunique())),
        ("donors_in_more_than_one_pool", int((gt.dropna().value_counts() > 1).sum())),
        ("cells_in_training", int(cells.sum())),
    ], columns=["metric", "value"])
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out, index=False)
    print(out.to_string(index=False))
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
