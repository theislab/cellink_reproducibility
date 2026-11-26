import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "common"))
from cohort_config import DEFAULT_DATA_ROOT, hidata_path, load_cohort, read_celltype_list, results_dir  # noqa: E402
from hidata_helpers import load_single_celltype_expression  # noqa: E402

from cellink.io import read_zarr_hd  # noqa: E402


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--cohort", default="ukb_european")
    p.add_argument("--data-root", default=str(DEFAULT_DATA_ROOT))
    p.add_argument("--out", default=None)
    args = p.parse_args()

    cohort_cfg = load_cohort(args.cohort)
    celltypes = read_celltype_list(cohort_cfg)

    hd = read_zarr_hd(str(hidata_path(args.cohort, args.data_root)))
    genes = hd.C.var_names
    X = hd.C.X
    X = np.asarray(X.todense()) if hasattr(X, "todense") else np.asarray(X)
    celltype_col = hd.C.obs["celltype"].to_numpy()

    mean_expr = pd.DataFrame(index=celltypes, columns=genes, dtype=float)
    for ct in celltypes:
        mask = celltype_col == ct
        if not mask.any():
            print(f"[compute_tau] {ct} not in the shared HiData; loading it directly")
            a = load_single_celltype_expression(args.cohort, ct)
            common = genes.intersection(a.var_names)
            x = a[:, common].X
            x = np.asarray(x.todense()) if hasattr(x, "todense") else np.asarray(x)
            mean_expr.loc[ct, common] = x.mean(axis=0)
            continue
        mean_expr.loc[ct] = X[mask].mean(axis=0)
    print(f"[compute_tau] mean expression matrix: {mean_expr.shape[0]} celltypes x {mean_expr.shape[1]} genes")

    x_hat = mean_expr.div(mean_expr.max(axis=0), axis=1)
    tau = (1 - x_hat).sum(axis=0) / (mean_expr.shape[0] - 1)
    tau.name = "tau"
    tau.index.name = "gene"
    n_undefined = tau.isna().sum()
    if n_undefined:
        print(f"[compute_tau] {n_undefined} genes have zero expression everywhere; tau left undefined (NaN)")

    out_path = Path(args.out) if args.out else (
        results_dir("finemap", "_supplementary") / f"xcl1_xcl2_strategy_tau_all_genes_{args.cohort}.csv"
    )
    tau.to_csv(out_path)
    print(f"wrote tau for {len(tau)} genes to {out_path}")


if __name__ == "__main__":
    main()
