import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "common"))
from cohort_config import results_dir  # noqa: E402

GENES = {"ENSG00000143185": "XCL2", "ENSG00000143184": "XCL1"}
VARIANTS = {"1:168544200:A:G": "rs61801331", "1:168535779:A:C": "rs77045810"}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--cohort", default="ukb_european")
    p.add_argument("--eqtl-root", default=None, help="default: results/eqtl")
    p.add_argument("--out", default=None)
    args = p.parse_args()

    eqtl_dir = Path(args.eqtl_root) / args.cohort if args.eqtl_root else results_dir("eqtl", args.cohort)
    rows = []
    for path in sorted(eqtl_dir.glob("*/tensorqtl.parquet")):
        d = pd.read_parquet(path, columns=["gene", "variant_id", "beta", "se", "pval"],
                            filters=[("variant_id", "in", list(VARIANTS)), ("gene", "in", list(GENES))])
        rows.append(d.assign(celltype=path.parent.name))
    out = pd.concat(rows, ignore_index=True)
    # both paralogs tested only
    out = out[out.groupby(["variant_id", "celltype"])["gene"].transform("nunique") == len(GENES)]
    out["gene_sym"] = out["gene"].map(GENES)
    out["rsid"] = out["variant_id"].map(VARIANTS)

    out_path = Path(args.out) if args.out else (
        results_dir("finemap", "_supplementary") / "xcl1_xcl2_effect_by_celltype.csv"
    )
    out.to_csv(out_path, index=False)
    print(out.groupby("rsid")["celltype"].nunique().to_string())
    print(f"wrote {out_path}")


if __name__ == "__main__":
    main()
