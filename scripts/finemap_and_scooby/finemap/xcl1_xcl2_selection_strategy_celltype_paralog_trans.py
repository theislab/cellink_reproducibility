from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def percentile_rank(series: pd.Series, lower_is_better: bool) -> pd.Series:
    return series.rank(ascending=not lower_is_better, pct=True)


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--root", default=str(Path(__file__).resolve().parents[3] / "results" / "finemap"))
    p.add_argument("--in-dir", default=None, help="default: <root>/_supplementary")
    p.add_argument("--trans-summary", default=None,
                   help="default: <in-dir>/xcl1_xcl2_strategy_resolved_trans_scan_summary.csv")
    p.add_argument("--out", default=None)
    args = p.parse_args()
    root = Path(args.root)
    in_dir = Path(args.in_dir) if args.in_dir else root / "_supplementary"

    pipband = pd.read_csv(in_dir / "xcl1_xcl2_strategy_pipband_tauonly_ranking.csv")
    pip_lo, pip_hi = pipband["top_pip"].min(), pipband["top_pip"].max()
    print(f"eligibility (PIP-band [{pip_lo:.2g},{pip_hi:.2g}), >=2 tied, >=5 total, MHC/chr17q21.31 excluded): "
          f"{len(pipband)} credible sets, {pipband['gene'].nunique()} genes")

    paralog = pd.read_csv(in_dir / "xcl1_xcl2_paralog_effect_matched_celltype.csv")
    df = pipband[["gene", "cohort", "celltype", "cs_id", "top_pip", "tau"]].merge(
        paralog[["gene", "cohort", "celltype", "cs_id", "paralog", "identity", "matched_pval"]]
        .rename(columns={"matched_pval": "paralog_pval"}),
        on=["gene", "cohort", "celltype", "cs_id"], how="left",
    )

    trans = pd.read_csv(args.trans_summary or in_dir / "xcl1_xcl2_strategy_resolved_trans_scan_summary.csv")
    trans["gene_id"] = trans["gene"].str.extract(r"(ENSG\d+)")
    df = df.merge(trans.set_index("gene_id")[["min_p", "top_hit"]].rename(columns={"min_p": "trans_pval"}),
                  left_on="gene", right_index=True, how="left")

    eligible = df.dropna(subset=["paralog_pval", "trans_pval"]).copy()
    print(f"real paralog exists (>=70% identity) AND real trans-confirmed anchor: "
          f"{len(eligible)} credible sets, {eligible['gene'].nunique()} genes")

    for axis, lower_better in [("tau", False), ("paralog_pval", True), ("trans_pval", True)]:
        eligible[f"_pct_{axis}"] = percentile_rank(eligible[axis], lower_better)
    eligible["combined_score"] = eligible[["_pct_tau", "_pct_paralog_pval", "_pct_trans_pval"]].mean(axis=1)
    eligible = eligible.sort_values("combined_score", ascending=False).reset_index(drop=True)
    eligible["rank"] = eligible.index + 1

    print(f"\n=== FINAL RANKING (tau + paralog + trans, equal-weight percentile average) ===")
    print(eligible[["rank", "gene", "cohort", "celltype", "cs_id", "tau", "paralog", "identity",
                     "paralog_pval", "trans_pval", "top_hit", "combined_score"]].to_string(index=False))

    out_path = Path(args.out) if args.out else root / "_supplementary" / "xcl1_xcl2_selection_strategy_celltype_paralog_trans_ranking.csv"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    eligible.drop(columns=[c for c in eligible.columns if c.startswith("_pct_")]).to_csv(out_path, index=False)
    print(f"\nwrote {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
