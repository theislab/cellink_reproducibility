import argparse
import glob
import shutil
from pathlib import Path

import numpy as np
import pandas as pd


def load_all_credible_sets(root: Path) -> pd.DataFrame:
    rows = []
    for cohort_dir, cohort in [
        ("ukb_european", "ukb_european"),
        ("gh_pakistani", "gh_pakistani"),
        ("gh_bangladeshi", "gh_bangladeshi"),
    ]:
        for f in sorted(glob.glob(str(root / cohort_dir / "*" / "susie_credible_sets.parquet"))):
            celltype = Path(f).parent.name
            df = pd.read_parquet(f)
            for (gene, cs_id), g in df.groupby(["phenotype_id", "cs_id"]):
                top = g["pip"].max()
                n_tied = int((np.abs(g["pip"] - top) < 1e-4).sum())
                rows.append(
                    {
                        "cohort": cohort,
                        "celltype": celltype,
                        "gene": gene,
                        "cs_id": cs_id,
                        "n_variants": len(g),
                        "top_pip": top,
                        "n_tied_at_top": n_tied,
                    }
                )
    return pd.DataFrame(rows)


# strategy is trying to find.
EXCLUDED_REGIONS = [
    ("6", 28_000_000, 34_000_000),  # extended MHC
    ("17", 43_000_000, 47_000_000),  # chr17q21.31 inversion (MAPT/KANSL1/CRHR1)
]


def _all_gene_coordinates(full_gtf: Path) -> pd.DataFrame:
    import gzip
    import re

    opener = gzip.open if str(full_gtf).endswith(".gz") else open
    pattern = re.compile(r'gene_id "(ENSG\d+)')
    rows = []
    with opener(full_gtf, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            m = pattern.search(fields[8])
            if not m:
                continue
            rows.append({"ensembl": m.group(1), "chrom_num": fields[0].replace("chr", ""),
                         "start": int(fields[3]), "end": int(fields[4])})
    return pd.DataFrame(rows)


def exclude_mhc_and_17q21(stage0: pd.DataFrame, full_gtf: Path) -> pd.DataFrame:
    genes = _all_gene_coordinates(full_gtf)
    excluded_genes = set()
    for chrom, start, end in EXCLUDED_REGIONS:
        hit = genes[(genes["chrom_num"] == chrom) & (genes["start"] < end) & (genes["end"] > start)]
        excluded_genes |= set(hit["ensembl"])
    n_before = stage0["gene"].nunique()
    out = stage0[~stage0["gene"].isin(excluded_genes)].copy()
    print(f"excluded {n_before - out['gene'].nunique()}/{n_before} genes in MHC/chr17q21.31 "
          f"(every biotype checked against --full-gtf, not just protein-coding; see EXCLUDED_REGIONS)")
    return out


def stage0_exact_ties(all_cs: pd.DataFrame, min_variants: int, min_tied: int) -> pd.DataFrame:
    return all_cs[(all_cs["n_tied_at_top"] >= min_tied) & (all_cs["n_variants"] >= min_variants)].copy()


def annotate_tau(stage0: pd.DataFrame, tau_file: Path) -> pd.DataFrame:
    taus = pd.read_csv(tau_file, index_col=0).iloc[:, 0]
    taus.index.name = "gene"
    return stage0.merge(taus.rename("tau"), left_on="gene", right_index=True, how="left")


def stage2_resolved_elsewhere(root: Path, genes: list[str], resolved_pip: float) -> pd.DataFrame:
    rows = []
    for cohort_dir, cohort in [
        ("ukb_european", "ukb_european"),
        ("gh_pakistani", "gh_pakistani"),
        ("gh_bangladeshi", "gh_bangladeshi"),
    ]:
        for f in sorted(glob.glob(str(root / cohort_dir / "*" / "susie_credible_sets.parquet"))):
            celltype = Path(f).parent.name
            df = pd.read_parquet(f)
            df = df[df["phenotype_id"].isin(genes)]
            if len(df) == 0:
                continue
            for (gene, cs_id), g in df.groupby(["phenotype_id", "cs_id"]):
                top = g["pip"].max()
                if top >= resolved_pip:
                    top_row = g.loc[g["pip"].idxmax()]
                    rows.append(
                        {
                            "cohort": cohort,
                            "celltype": celltype,
                            "gene": gene,
                            "cs_id": cs_id,
                            "top_variant": top_row["variant_id"],
                            "pip": top,
                        }
                    )
    return pd.DataFrame(rows)


def stage3_trans_confirmed(resolved: pd.DataFrame, trans_summary_file: Path, trans_pval: float) -> pd.DataFrame:
    summary = pd.read_csv(trans_summary_file) if trans_summary_file.exists() else pd.DataFrame(columns=["gene", "n_p_lt_1e5"])
    summary["gene"] = summary["gene"].str.extract(r"(ENSG\d+)")
    n_hits_by_gene = summary.set_index("gene")["n_p_lt_1e5"]

    out_rows = []
    for _, r in resolved.iterrows():
        n_hits = n_hits_by_gene.get(r["gene"])
        status = "PENDING" if n_hits is None or pd.isna(n_hits) else ("PASS" if n_hits >= 1 else "FAIL")
        out_rows.append({**r.to_dict(), "n_trans_hits": n_hits, "status": status})
    return pd.DataFrame(out_rows)


_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def _revcomp(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def _load_exons(full_gtf: Path, ensembl_ids: set[str]) -> dict:
    import gzip
    import re

    opener = gzip.open if str(full_gtf).endswith(".gz") else open
    exons: dict[str, list[tuple[str, int, int, str]]] = {g: [] for g in ensembl_ids}
    pattern = re.compile(r'gene_id "(ENSG\d+)')
    with opener(full_gtf, "rt") as f:
        for line in f:
            if line.startswith("#") or "\texon\t" not in line:
                continue
            fields = line.rstrip("\n").split("\t")
            m = pattern.search(fields[8])
            if m and m.group(1) in exons:
                exons[m.group(1)].append((fields[0], int(fields[3]), int(fields[4]), fields[6]))
    return {g: sorted(set(v)) for g, v in exons.items()}


def stage4_reciprocal_paralog_effect(final: pd.DataFrame, gtf_coding_genes: Path, full_gtf: Path, fasta: Path,
                                      neighbor_window_bp: int, identity_threshold: float,
                                      eqtl_root: Path, cis_pval: float, samtools_bin: str) -> pd.DataFrame:
    import subprocess

    genes = pd.read_csv(gtf_coding_genes, sep="\t")
    genes = genes.rename(columns={"gene_name": "symbol", "gene_id": "ensembl_versioned"})
    genes["ensembl"] = genes["ensembl_versioned"].str.split(".").str[0]

    def fetch(chrom: str, start: int, end: int, strand: str) -> str:
        out = subprocess.run([samtools_bin, "faidx", str(fasta), f"{chrom}:{start}-{end}"],
                              capture_output=True, text=True, check=True).stdout
        seq = "".join(out.split("\n")[1:]).upper()
        return _revcomp(seq) if strand == "-" else seq

    def best_window_identity(a: str, b: str) -> float:
        shorter, longer = sorted([a, b], key=len)
        if not shorter:
            return 0.0
        best = 0
        step = max(1, len(shorter) // 20)
        for offset in range(0, max(1, len(longer) - len(shorter) + 1), step):
            window = longer[offset:offset + len(shorter)]
            matches = sum(1 for x, y in zip(shorter, window) if x == y)
            best = max(best, matches / len(shorter))
        return best

    def exon_identity(ens_a: str, ens_b: str, exon_coords: dict) -> float:
        exons_a, exons_b = exon_coords.get(ens_a, []), exon_coords.get(ens_b, [])
        if not exons_a or not exons_b:
            return 0.0
        seqs_a = [fetch(*e) for e in exons_a]
        seqs_b = [fetch(*e) for e in exons_b]
        return max((best_window_identity(sa, sb) for sa in seqs_a for sb in seqs_b), default=0.0)

    pass_genes = sorted(final["gene"].unique())
    neighbor_candidates: dict[str, list[str]] = {}
    for gene in pass_genes:
        row = genes[genes["ensembl"] == gene]
        if row.empty:
            neighbor_candidates[gene] = []
            continue
        chrom, start, end = row.iloc[0][["chrom", "start", "end"]]
        nb = genes[(genes["chrom"] == chrom) & (genes["ensembl"] != gene)
                   & (genes["start"] < end + neighbor_window_bp) & (genes["end"] > start - neighbor_window_bp)]
        neighbor_candidates[gene] = nb["ensembl"].tolist()

    all_ids = set(pass_genes) | {n for ns in neighbor_candidates.values() for n in ns}
    exon_coords = _load_exons(full_gtf, all_ids)

    rows = []
    for gene, grp in final.groupby("gene"):
        candidates = neighbor_candidates[gene]
        if not candidates:
            rows.append({"gene": gene, "paralog": None, "identity": None, "reciprocal_cis_p": None, "stage4": "NO_ANNOTATION"})
            continue
        best_paralog, best_identity = None, 0.0
        for nb in candidates:
            ident = exon_identity(gene, nb, exon_coords)
            if ident > best_identity:
                best_identity, best_paralog = ident, nb
        if best_paralog is None or best_identity < identity_threshold:
            rows.append({"gene": gene, "paralog": best_paralog, "identity": best_identity,
                         "reciprocal_cis_p": None, "stage4": "NO_NEARBY_PARALOG"})
            continue
        variants = grp["top_variant"].unique()
        min_p = None
        for ct_dir in sorted((eqtl_root / "ukb_european").glob("*")):
            f = ct_dir / "tensorqtl.parquet"
            if not f.exists():
                continue
            hits = pd.read_parquet(f, filters=[("gene", "=", best_paralog), ("variant_id", "in", list(variants))])
            if len(hits):
                min_p = hits["pval"].min() if min_p is None else min(min_p, hits["pval"].min())
        stage4 = "PASS" if (min_p is not None and min_p < cis_pval) else "FAIL_NO_RECIPROCAL_EFFECT"
        rows.append({"gene": gene, "paralog": best_paralog, "identity": best_identity,
                     "reciprocal_cis_p": min_p, "stage4": stage4})
    return pd.DataFrame(rows)


def rank_candidates_combined(stage1: pd.DataFrame, tau_file: Path, resolved: pd.DataFrame,
                              trans_summary_file: Path, stage4_table: pd.DataFrame) -> pd.DataFrame:
    from cellink.at import compute_acat

    taus = pd.read_csv(tau_file, index_col=0).iloc[:, 0]
    tau_percentile = taus.rank(pct=True)
    p_tau_by_gene = (1 - tau_percentile).to_dict()

    trans_summary = pd.read_csv(trans_summary_file) if trans_summary_file.exists() else pd.DataFrame(columns=["gene", "n_p_lt_1e5", "min_p"])
    trans_summary["gene"] = trans_summary["gene"].str.extract(r"(ENSG\d+)")
    p_trans_by_gene = trans_summary.set_index("gene")["min_p"].to_dict() if "min_p" in trans_summary.columns else {}

    resolved_best = resolved.sort_values("pip", ascending=False).drop_duplicates("gene", keep="first").set_index("gene")
    p_paralog_by_gene = stage4_table.set_index("gene")["reciprocal_cis_p"].to_dict()

    genes = sorted(stage1["gene"].unique())
    rows = []
    for gene in genes:
        p_tau = p_tau_by_gene.get(gene, 1.0)
        p_trans = p_trans_by_gene.get(gene)
        p_paralog = p_paralog_by_gene.get(gene)
        has_anchor = gene in resolved_best.index
        trans_tested = has_anchor and p_trans is not None and not pd.isna(p_trans)

        if has_anchor and not trans_tested:
            rows.append({
                "gene": gene, "has_resolved_anchor": True, "p_tau": p_tau,
                "p_trans": None, "p_paralog": p_paralog_by_gene.get(gene), "status": "PENDING_TRANS_SCAN",
                "combined_acat_p": None,
            })
            continue

        p_trans_final = p_trans if trans_tested else 1.0
        p_paralog_final = p_paralog if (has_anchor and p_paralog is not None and not pd.isna(p_paralog)) else 1.0
        pvs = np.array([[np.clip(p_tau, 1e-300, 1.0), np.clip(p_trans_final, 1e-300, 1.0), np.clip(p_paralog_final, 1e-300, 1.0)]])
        combined = float(compute_acat(pvs)[0])
        rows.append({
            "gene": gene, "has_resolved_anchor": has_anchor,
            "p_tau": p_tau, "p_trans": p_trans_final, "p_paralog": p_paralog_final,
            "status": "RANKED",
            "combined_acat_p": combined,
        })
    return pd.DataFrame(rows).sort_values("combined_acat_p", na_position="last").reset_index(drop=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--root", default=str(Path(__file__).resolve().parents[3]),
                    help="cellink_reproducibility repo root (results/finemap is derived from this)")
    p.add_argument("--tau-file", default=None)
    p.add_argument("--tau-threshold", type=float, default=0.90)
    p.add_argument("--min-variants", type=int, default=5)
    p.add_argument("--min-tied", type=int, default=2)
    p.add_argument("--resolved-pip", type=float, default=0.999)
    p.add_argument("--trans-summary-file", default=None)
    p.add_argument("--trans-pval", type=float, default=1e-5)
    p.add_argument("--gtf-coding-genes", default="/lustre/scratch124/humgen/projects_v2/cardinal_analysis/analysis/core_dataset/Manuel_beta_test/annotations/gencode.v49.annotation.gtf.coding_genes.tsv")
    p.add_argument("--full-gtf", default="/lustre/scratch125/humgen/resources_v2/GENCODE/release_33/gencode.v33.primary_assembly.annotation.gtf.gz")
    p.add_argument("--fasta", default="/lustre/scratch127/cellgen/cellgeni/cram_cache/GRCh38.primary_assembly.genome.fa")
    p.add_argument("--neighbor-window-bp", type=int, default=200_000)
    p.add_argument("--identity-threshold", type=float, default=0.70)
    p.add_argument("--cis-pval", type=float, default=1e-5)
    p.add_argument("--eqtl-root", default=None)
    p.add_argument(
        "--samtools-bin",
        default=shutil.which("samtools") or "/software/team301/samtools/samtools",
        help="path to a samtools binary (needs faidx); defaults to $PATH, falling back to the "
             "cluster install this pipeline was developed against",
    )
    args = p.parse_args()

    root = Path(args.root) / "results" / "finemap"
    tau_file = Path(args.tau_file) if args.tau_file else root / "_supplementary" / "xcl1_xcl2_strategy_tau_all_genes_ukb_european.csv"
    trans_summary_file = (
        Path(args.trans_summary_file) if args.trans_summary_file
        else root / "_supplementary" / "xcl1_xcl2_strategy_resolved_trans_scan_summary.csv"
    )

    all_cs = load_all_credible_sets(root)
    print(f"stage -1, all credible sets, live 3-cohort data: {len(all_cs)} sets, {all_cs['gene'].nunique()} genes")

    stage0_raw = stage0_exact_ties(all_cs, args.min_variants, args.min_tied)
    print(f"stage 0, exact PIP tie (>={args.min_tied} candidates tied at top, >={args.min_variants} total candidates): "
          f"{len(stage0_raw)} sets, {stage0_raw['gene'].nunique()} genes")
    stage0 = exclude_mhc_and_17q21(stage0_raw, Path(args.full_gtf))
    print(f"stage 0, after MHC/chr17q21.31 exclusion: {len(stage0)} sets, {stage0['gene'].nunique()} genes")

    stage1 = annotate_tau(stage0, tau_file)
    eligible_genes = sorted(stage1["gene"].unique())
    print(f"eligible population for ranking (every stage-0 gene, tau attached but NOT filtered): "
          f"{len(eligible_genes)} genes: {eligible_genes}")

    resolved = stage2_resolved_elsewhere(root, eligible_genes, args.resolved_pip)
    print(f"has a resolved (PIP >= {args.resolved_pip}) credible set anywhere (a data-availability "
          f"requirement to compute the trans/paralog dimensions at all, not a competitive threshold): "
          f"{resolved['gene'].nunique() if len(resolved) else 0} of {len(eligible_genes)} genes")

    final = stage3_trans_confirmed(resolved, trans_summary_file, args.trans_pval)
    print(f"\nstage 3, resolved variant's trans effect (dense scan, P < {args.trans_pval}):")
    print(final[["gene", "cohort", "celltype", "top_variant", "pip", "n_trans_hits", "status"]].to_string(index=False))

    passed = final[final["status"] == "PASS"]
    print(f"\n{passed['gene'].nunique()} genes PASS stages 0-3 (of {final['gene'].nunique()} reaching stage 2; "
          f"{(final['status'] == 'PENDING').sum()} rows still PENDING a trans scan)")
    print("stage 0-3 PASS genes:", sorted(passed["gene"].unique()))

    shared = passed.groupby("top_variant")["gene"].apply(lambda s: sorted(set(s)))
    print("\nresolved variants shared by more than one stage-0-3-PASSing gene (descriptive, not a filter):")
    for variant, genes in shared[shared.apply(len) > 1].items():
        print(f"  {variant}: {genes}")

    stage4 = stage4_reciprocal_paralog_effect(
        final, Path(args.gtf_coding_genes), Path(args.full_gtf), Path(args.fasta), args.neighbor_window_bp,
        args.identity_threshold, Path(args.eqtl_root) if args.eqtl_root else root.parent / "eqtl",
        args.cis_pval, args.samtools_bin,
    )
    print(f"\nstage 4, resolved variant also affects an annotated PARALOG (coding-sequence identity "
          f">={args.identity_threshold:.0%} within {args.neighbor_window_bp/1000:.0f}kb, P<{args.cis_pval}), "
          f"not merely a spatial neighbor:")
    print(stage4.to_string(index=False))
    stage4_pass = stage4[stage4["stage4"] == "PASS"]
    print(f"\n{len(stage4_pass)} of {stage4['gene'].nunique()} stage-0-3 survivors pass stage 4: "
          f"{stage4_pass['gene'].tolist()}")

    ranking = rank_candidates_combined(stage1, tau_file, resolved, trans_summary_file, stage4)
    n_pending = (ranking["status"] == "PENDING_TRANS_SCAN").sum()
    ranked_only = ranking[ranking["status"] == "RANKED"].copy()
    ranked_only["rank"] = np.arange(1, len(ranked_only) + 1)
    print(f"\n=== COMBINED RANKING: {len(ranked_only)} fully-tested genes (of {len(ranking)} stage-1-eligible; "
          f"{n_pending} still PENDING a trans scan and excluded from ranking, not scored as neutral) ===")
    print(ranked_only[["rank", "gene", "has_resolved_anchor", "p_tau", "p_trans", "p_paralog", "combined_acat_p"]].to_string(index=False))
    if n_pending:
        print(f"\ngenes with a resolved anchor still PENDING a trans scan (not ranked): "
              f"{sorted(ranking.loc[ranking['status'] == 'PENDING_TRANS_SCAN', 'gene'])}")

    out_dir = root / "_supplementary"
    all_cs.to_csv(out_dir / "xcl1_xcl2_strategy_v2_all_credible_sets.csv", index=False)
    final.to_csv(out_dir / "xcl1_xcl2_strategy_v2_final_survivors.csv", index=False)
    stage4.to_csv(out_dir / "xcl1_xcl2_strategy_v2_stage4_paralog_check.csv", index=False)
    ranking.to_csv(out_dir / "xcl1_xcl2_strategy_v2_combined_ranking.csv", index=False)
    ranked_only.to_csv(out_dir / "xcl1_xcl2_strategy_v2_combined_ranking_tested_only.csv", index=False)
    return final, stage4, ranking


if __name__ == "__main__":
    main()
