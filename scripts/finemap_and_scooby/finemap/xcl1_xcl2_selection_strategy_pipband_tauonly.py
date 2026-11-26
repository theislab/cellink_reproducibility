from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from xcl1_xcl2_selection_strategy import (  # noqa: E402
    exclude_mhc_and_17q21,
    load_all_credible_sets,
)


def stage0_pip_band(all_cs: pd.DataFrame, min_variants: int, min_tied: int,
                     pip_lo: float, pip_hi: float) -> pd.DataFrame:
    return all_cs[
        (all_cs["n_tied_at_top"] >= min_tied)
        & (all_cs["n_variants"] >= min_variants)
        & (all_cs["top_pip"] >= pip_lo)
        & (all_cs["top_pip"] < pip_hi)
    ].copy()


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--root", default=str(Path(__file__).resolve().parents[3]),
                    help="repo root; credible sets are read from <root>/results/finemap")
    p.add_argument("--tau-file", default=None)
    p.add_argument("--out-dir", default=None, help="default: <root>/results/finemap/_supplementary")
    p.add_argument("--min-variants", type=int, default=5)
    p.add_argument("--min-tied", type=int, default=2)
    p.add_argument("--pip-lo", type=float, default=0.1)
    p.add_argument("--pip-hi", type=float, default=0.5)
    p.add_argument(
        "--full-gtf",
        default="/lustre/scratch125/humgen/resources_v2/GENCODE/release_33/gencode.v33.primary_assembly.annotation.gtf.gz",
    )
    args = p.parse_args()

    root = Path(args.root) / "results" / "finemap"
    tau_file = Path(args.tau_file) if args.tau_file else root / "_supplementary" / "xcl1_xcl2_strategy_tau_all_genes_ukb_european.csv"

    all_cs = load_all_credible_sets(root)
    print(f"stage -1, all credible sets, live 3-cohort data: {len(all_cs)} sets, {all_cs['gene'].nunique()} genes")

    stage0_raw = stage0_pip_band(all_cs, args.min_variants, args.min_tied, args.pip_lo, args.pip_hi)
    print(f"stage 0, PIP band [{args.pip_lo}, {args.pip_hi}), >={args.min_tied} tied, >={args.min_variants} total: "
          f"{len(stage0_raw)} credible sets, {stage0_raw['gene'].nunique()} genes")
    stage0 = exclude_mhc_and_17q21(stage0_raw, Path(args.full_gtf))
    print(f"stage 0, after MHC/chr17q21.31 exclusion: {len(stage0)} credible sets, {stage0['gene'].nunique()} genes")

    taus = pd.read_csv(tau_file, index_col=0).iloc[:, 0]
    taus.index.name = "gene"
    ranked = stage0.merge(taus.rename("tau"), left_on="gene", right_index=True, how="left")
    ranked = ranked.sort_values("tau", ascending=False).reset_index(drop=True)
    ranked["rank"] = ranked.index + 1

    print(f"\n=== RANKED BY TAU ALONE, credible-set level: {len(ranked)} eligible credible sets, "
          f"{ranked['gene'].nunique()} distinct genes ===")
    print(ranked[["rank", "gene", "cohort", "celltype", "cs_id", "n_variants", "n_tied_at_top", "top_pip", "tau"]]
          .to_string(index=False))

    xcl2_rows = ranked[ranked["gene"] == "ENSG00000143185"]
    if len(xcl2_rows):
        print(f"\nXCL2's own eligible credible set(s) under this scheme:")
        print(xcl2_rows[["rank", "cohort", "celltype", "cs_id", "top_pip", "n_tied_at_top", "tau"]].to_string(index=False))
    else:
        print("\nXCL2 has NO credible set eligible under this PIP band + tie threshold.")

    out_dir = Path(args.out_dir) if args.out_dir else root / "_supplementary"
    out_dir.mkdir(parents=True, exist_ok=True)
    ranked.to_csv(out_dir / "xcl1_xcl2_strategy_pipband_tauonly_ranking.csv", index=False)
    print(f"\nwrote {out_dir / 'xcl1_xcl2_strategy_pipband_tauonly_ranking.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
