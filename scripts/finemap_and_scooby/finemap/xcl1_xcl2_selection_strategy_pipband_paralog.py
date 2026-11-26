from __future__ import annotations

import argparse
import glob
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from xcl1_xcl2_selection_strategy import (  # noqa: E402
    exclude_mhc_and_17q21,
    stage4_reciprocal_paralog_effect,
)
from xcl1_xcl2_selection_strategy_pipband_tauonly import stage0_pip_band  # noqa: E402


def load_all_credible_sets_with_members(root: Path) -> pd.DataFrame:
    rows = []
    for cohort in ["ukb_european", "gh_pakistani", "gh_bangladeshi"]:
        for f in sorted(glob.glob(str(root / cohort / "*" / "susie_credible_sets.parquet"))):
            celltype = Path(f).parent.name
            df = pd.read_parquet(f)
            df["cs_id"] = df["cs_id"].astype(str)
            for (gene, cs_id), g in df.groupby(["phenotype_id", "cs_id"]):
                top = g["pip"].max()
                tied = g.loc[np.abs(g["pip"] - top) < 1e-4, "variant_id"].tolist()
                rows.append({
                    "cohort": cohort, "celltype": celltype, "gene": gene, "cs_id": cs_id,
                    "n_variants": len(g), "top_pip": top, "n_tied_at_top": len(tied),
                    "tied_variants": tied,
                })
    return pd.DataFrame(rows)


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--root", default=str(Path(__file__).resolve().parents[3]))
    p.add_argument("--tau-file", default=None)
    p.add_argument("--out-dir", default=None, help="default: <root>/results/finemap/_supplementary")
    p.add_argument("--genes", default=None, help="comma-separated subset (testing)")
    p.add_argument("--min-variants", type=int, default=5)
    p.add_argument("--min-tied", type=int, default=2)
    p.add_argument("--pip-lo", type=float, default=0.15)
    p.add_argument("--pip-hi", type=float, default=0.4)
    p.add_argument("--full-gtf", default="/lustre/scratch125/humgen/resources_v2/GENCODE/release_33/gencode.v33.primary_assembly.annotation.gtf.gz")
    p.add_argument("--gtf-coding-genes", default="/lustre/scratch124/humgen/projects_v2/cardinal_analysis/analysis/core_dataset/Manuel_beta_test/annotations/gencode.v49.annotation.gtf.coding_genes.tsv")
    p.add_argument("--fasta", default="/lustre/scratch127/cellgen/cellgeni/cram_cache/GRCh38.primary_assembly.genome.fa")
    p.add_argument("--neighbor-window-bp", type=int, default=200_000)
    p.add_argument("--identity-threshold", type=float, default=0.70)
    p.add_argument("--cis-pval", type=float, default=1e-5)
    p.add_argument("--eqtl-root", default=None)
    p.add_argument("--samtools-bin", default="/software/team301/samtools/samtools")
    args = p.parse_args()

    root = Path(args.root) / "results" / "finemap"
    tau_file = Path(args.tau_file) if args.tau_file else root / "_supplementary" / "xcl1_xcl2_strategy_tau_all_genes_ukb_european.csv"
    eqtl_root = Path(args.eqtl_root) if args.eqtl_root else root.parent / "eqtl"

    all_cs = load_all_credible_sets_with_members(root)
    print(f"stage -1, all credible sets, live 3-cohort data: {len(all_cs)} sets, {all_cs['gene'].nunique()} genes")

    stage0_raw = stage0_pip_band(all_cs, args.min_variants, args.min_tied, args.pip_lo, args.pip_hi)
    print(f"stage 0, PIP band [{args.pip_lo}, {args.pip_hi}), >={args.min_tied} tied, >={args.min_variants} total: "
          f"{len(stage0_raw)} credible sets, {stage0_raw['gene'].nunique()} genes")
    stage0 = exclude_mhc_and_17q21(stage0_raw, Path(args.full_gtf))
    print(f"stage 0, after MHC/chr17q21.31 exclusion: {len(stage0)} credible sets, {stage0['gene'].nunique()} genes")
    if args.genes:
        stage0 = stage0[stage0["gene"].isin(args.genes.split(","))]

    exploded_rows = []
    for _, row in stage0.iterrows():
        for v in row["tied_variants"]:
            exploded_rows.append({"gene": row["gene"], "top_variant": v})
    final_for_paralog = pd.DataFrame(exploded_rows).drop_duplicates()
    print(f"\nrunning stage4 (real samtools faidx paralog check) for "
          f"{final_for_paralog['gene'].nunique()} genes, {len(final_for_paralog)} (gene, tied-variant) rows "
          f"-- this is the real compute step, expect ~60-120 minutes")

    stage4 = stage4_reciprocal_paralog_effect(
        final_for_paralog, Path(args.gtf_coding_genes), Path(args.full_gtf), Path(args.fasta),
        args.neighbor_window_bp, args.identity_threshold, eqtl_root, args.cis_pval, args.samtools_bin,
    )
    print(f"\nstage 4 (real): resolved variant also affects an annotated PARALOG "
          f"(coding-sequence identity >={args.identity_threshold:.0%} within "
          f"{args.neighbor_window_bp/1000:.0f}kb, P<{args.cis_pval}):")
    print(stage4.sort_values("reciprocal_cis_p", na_position="last").to_string(index=False))

    stage4_pass = set(stage4.loc[stage4["stage4"] == "PASS", "gene"])
    print(f"\n{len(stage4_pass)} of {stage4['gene'].nunique()} pip-band-eligible genes pass the real paralog filter: "
          f"{sorted(stage4_pass)}")

    taus = pd.read_csv(tau_file, index_col=0).iloc[:, 0]
    taus.index.name = "gene"

    survivors = stage0[stage0["gene"].isin(stage4_pass)].copy()
    survivors = survivors.merge(taus.rename("tau"), left_on="gene", right_index=True, how="left")
    survivors = survivors.merge(
        stage4[["gene", "paralog", "identity", "reciprocal_cis_p"]].drop_duplicates("gene"),
        on="gene", how="left",
    )
    survivors = survivors.sort_values("tau", ascending=False).reset_index(drop=True)
    survivors["rank"] = survivors.index + 1

    print(f"\n=== FINAL RANKING: PIP-band + tie eligible, real paralog-effect PASS, ranked by tau: "
          f"{len(survivors)} credible sets, {survivors['gene'].nunique()} genes ===")
    print(survivors[["rank", "gene", "cohort", "celltype", "cs_id", "top_pip", "tau",
                      "paralog", "identity", "reciprocal_cis_p"]].to_string(index=False))

    xcl2_rows = survivors[survivors["gene"] == "ENSG00000143185"]
    if len(xcl2_rows):
        print("\nXCL2's own eligible credible set(s) under this scheme:")
        print(xcl2_rows[["rank", "cohort", "celltype", "cs_id", "top_pip", "tau", "reciprocal_cis_p"]].to_string(index=False))
    else:
        print("\nXCL2 does not survive the real paralog-effect filter under this scheme (should not happen; XCL2/XCL1 "
              "is a confirmed 98.9%-identity paralog pair with reciprocal_cis_p=0.0 in the original strategy's own run).")

    out_dir = Path(args.out_dir) if args.out_dir else root / "_supplementary"
    out_dir.mkdir(parents=True, exist_ok=True)
    stage4.drop(columns=[c for c in ["tied_variants"] if c in stage4.columns]).to_csv(
        out_dir / "xcl1_xcl2_strategy_pipband_paralog_stage4.csv", index=False)
    survivors.drop(columns=["tied_variants"]).to_csv(
        out_dir / "xcl1_xcl2_strategy_pipband_paralog_ranking.csv", index=False)
    print(f"\nwrote {out_dir / 'xcl1_xcl2_strategy_pipband_paralog_stage4.csv'}")
    print(f"wrote {out_dir / 'xcl1_xcl2_strategy_pipband_paralog_ranking.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
