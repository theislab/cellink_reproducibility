from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--root", default=str(Path(__file__).resolve().parents[3]))
    p.add_argument("--stage4-csv", default=None)
    p.add_argument("--tau-file", default=None)
    p.add_argument("--eqtl-root", default=None, help="default: <root>/results/eqtl")
    p.add_argument("--out", default=None)
    p.add_argument("--identity-threshold", type=float, default=0.70)
    args = p.parse_args()

    root = Path(args.root) / "results" / "finemap"
    stage4_file = Path(args.stage4_csv) if args.stage4_csv else root / "_supplementary" / "xcl1_xcl2_strategy_pipband_paralog_stage4.csv"
    eqtl_root = Path(args.eqtl_root) if args.eqtl_root else root.parent / "eqtl"

    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from xcl1_xcl2_selection_strategy import exclude_mhc_and_17q21
    from xcl1_xcl2_selection_strategy_pipband_tauonly import stage0_pip_band
    from xcl1_xcl2_selection_strategy_pipband_paralog import load_all_credible_sets_with_members

    all_cs = load_all_credible_sets_with_members(root)
    stage0_raw = stage0_pip_band(all_cs, 5, 2, 0.1, 0.5)
    stage0 = exclude_mhc_and_17q21(stage0_raw, Path(
        "/lustre/scratch125/humgen/resources_v2/GENCODE/release_33/gencode.v33.primary_assembly.annotation.gtf.gz"))
    print(f"PIP-band + tie eligible: {len(stage0)} credible sets, {stage0['gene'].nunique()} genes")

    tau_file = Path(args.tau_file) if args.tau_file else root / "_supplementary" / "xcl1_xcl2_strategy_tau_all_genes_ukb_european.csv"
    taus = pd.read_csv(tau_file, index_col=0).iloc[:, 0]
    taus.index.name = "gene"
    stage0 = stage0.merge(taus.rename("tau"), left_on="gene", right_index=True, how="left")

    stage4 = pd.read_csv(stage4_file)
    paralog_lookup = stage4.set_index("gene")[["paralog", "identity"]]
    has_paralog = paralog_lookup[paralog_lookup["identity"] >= args.identity_threshold]
    print(f"{len(has_paralog)} of {stage4['gene'].nunique()} genes have a real paralog (identity>={args.identity_threshold:.0%})")

    stage0 = stage0.merge(has_paralog, left_on="gene", right_index=True, how="inner")
    print(f"-> {len(stage0)} PIP-band credible sets whose gene also has a real paralog")

    rows = []
    for (cohort, celltype), grp in stage0.groupby(["cohort", "celltype"]):
        f = eqtl_root / cohort / celltype / "tensorqtl.parquet"
        if not f.exists():
            for _, r in grp.iterrows():
                rows.append({**r.to_dict(), "matched_pval": None, "matched_beta": None})
            continue
        paralogs_needed = grp["paralog"].dropna().unique().tolist()
        all_variants = sorted(set(v for vs in grp["tied_variants"] for v in vs))
        hits = pd.read_parquet(f, columns=["gene", "variant_id", "beta", "pval"],
                                filters=[("gene", "in", paralogs_needed), ("variant_id", "in", all_variants)])
        for _, r in grp.iterrows():
            sub = hits[(hits["gene"] == r["paralog"]) & (hits["variant_id"].isin(r["tied_variants"]))]
            if len(sub):
                best = sub.loc[sub["pval"].idxmin()]
                rows.append({**r.to_dict(), "matched_pval": best["pval"], "matched_beta": best["beta"]})
            else:
                rows.append({**r.to_dict(), "matched_pval": None, "matched_beta": None})

    out = pd.DataFrame(rows).drop(columns=["tied_variants"])
    out_resolved = out[out["matched_pval"].notna()].copy()
    out_resolved = out_resolved.sort_values("matched_pval").reset_index(drop=True)
    out_resolved["rank"] = out_resolved.index + 1

    print(f"\n{len(out_resolved)} of {len(out)} credible sets have a real, matched-celltype reciprocal-effect "
          f"p-value (no cross-celltype search)")
    print(f"\n=== RANKED BY MATCHED-CELLTYPE RECIPROCAL-EFFECT P-VALUE (most significant first) ===")
    print(out_resolved[["rank", "gene", "cohort", "celltype", "cs_id", "tau", "paralog", "identity", "matched_pval"]]
          .head(20).to_string(index=False))

    xcl2_rows = out_resolved[out_resolved["gene"] == "ENSG00000143185"]
    print("\nXCL2's own row(s):")
    print(xcl2_rows[["rank", "cohort", "celltype", "cs_id", "tau", "paralog", "identity", "matched_pval"]].to_string(index=False)
          if len(xcl2_rows) else "not resolved (no matched-celltype data)")

    out_path = Path(args.out) if args.out else root / "_supplementary" / "xcl1_xcl2_paralog_effect_matched_celltype.csv"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(out_path, index=False)
    print(f"\nwrote {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
