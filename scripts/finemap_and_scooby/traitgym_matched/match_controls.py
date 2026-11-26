#!/usr/bin/env python
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import polars as pl
from liftover import get_lifter
from scipy.spatial.distance import cdist
from sklearn.preprocessing import RobustScaler

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts" / "finemap_and_scooby" / "finemap"))
from build_fig2bc_expanded_complete import (  # noqa: E402
    EXPANDED_ROOT,
    load_celltype_to_col,
    load_trackmatched_lookup,
)

RES = ROOT / "data" / "traitgym_resources"
OUT = EXPANDED_ROOT.parent / "traitgym_matched"
K = 9
MATCH_FEATURES = ["maf", "ld_score", "tss_dist"]
NON_EXONIC = ["intergenic_variant", "intron_variant", "upstream_gene_variant", "downstream_gene_variant"]
CRE_CLASSES = ["PLS", "pELS", "dELS", "DNase-H3K4me3", "CTCF-only"]
CRE_FLANK_CLASSES = [f"{c}_flank" for c in CRE_CLASSES]
TARGET_CONSEQUENCES = (
    NON_EXONIC + CRE_CLASSES + CRE_FLANK_CLASSES
    + ["5_prime_UTR_variant", "3_prime_UTR_variant", "non_coding_transcript_exon_variant"]
)


def merge_intervals(df: pd.DataFrame) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    out = {}
    for chrom, g in df.sort_values(["chrom", "start"]).groupby("chrom"):
        starts, ends = g["start"].to_numpy(), g["end"].to_numpy()
        keep_start, keep_end = [starts[0]], [ends[0]]
        for s, e in zip(starts[1:], ends[1:]):
            if s <= keep_end[-1]:
                keep_end[-1] = max(keep_end[-1], e)
            else:
                keep_start.append(s)
                keep_end.append(e)
        out[chrom] = (np.asarray(keep_start), np.asarray(keep_end))
    return out


def covered(V: pd.DataFrame, intervals: dict) -> np.ndarray:
    """As bioframe.coverage > 0."""
    hit = np.zeros(len(V), dtype=bool)
    for chrom, idx in V.groupby("chrom").indices.items():
        if chrom not in intervals:
            continue
        starts, ends = intervals[chrom]
        start0 = V["pos"].to_numpy()[idx] - 1
        i = np.searchsorted(starts, start0, side="right") - 1
        hit[idx] = (i >= 0) & (start0 < ends[np.clip(i, 0, None)])
    return hit


def add_cre_consequences(V: pd.DataFrame) -> pd.DataFrame:
    bed = pd.read_csv(RES / "GRCh38-cCREs.bed", sep="\t", header=None, usecols=[0, 1, 2, 5],
                      names=["chrom", "start", "end", "classes"])
    bed["chrom"] = bed["chrom"].str.replace("chr", "")
    for c in CRE_CLASSES:
        cre = bed[bed["classes"].str.contains(c)]
        flank = cre.assign(start=(cre["start"] - 500).clip(lower=0), end=cre["end"] + 500)
        hit = covered(V, merge_intervals(flank))
        V.loc[V["consequence"].isin(NON_EXONIC) & hit, "consequence"] = f"{c}_flank"
    for c in CRE_CLASSES:
        hit = covered(V, merge_intervals(bed[bed["classes"].str.contains(c)]))
        V.loc[V["consequence"].isin(CRE_FLANK_CLASSES) & hit, "consequence"] = c
    return V


def add_tss_distance(V: pd.DataFrame) -> pd.DataFrame:
    """Nearest protein-coding TSS, bioframe.closest."""
    gtf = pd.read_csv(
        RES / "Homo_sapiens.GRCh38.107.chr.gtf.gz", sep="\t", comment="#", header=None,
        usecols=[0, 2, 3, 4, 6, 8], names=["chrom", "feature", "start", "end", "strand", "attribute"],
        dtype={"chrom": str},
    )
    tx = gtf[(gtf["feature"] == "transcript") & gtf["attribute"].str.contains('transcript_biotype "protein_coding"')]
    tss = pd.DataFrame({"chrom": tx["chrom"], "start": np.where(tx["strand"] == "+", tx["start"], tx["end"] - 1)})
    tss_dist = np.full(len(V), np.nan)
    for chrom, idx in V.groupby("chrom").indices.items():
        s = np.sort(tss.loc[tss["chrom"] == chrom, "start"].to_numpy())
        pos = V["pos"].to_numpy()[idx]
        i = np.searchsorted(s, pos - 1, side="left")
        right = np.where(i < len(s), np.clip(s[np.clip(i, None, len(s) - 1)] - pos, 0, None), np.inf)
        left = np.where(i > 0, pos - s[np.clip(i - 1, 0, None)] - 2, np.inf)
        tss_dist[idx] = np.minimum(left, right)
    V["tss_dist"] = tss_dist
    return V


def load_panukb_ldscore() -> pd.DataFrame:
    """Pan-UKB EUR, lifted to hg38."""
    ld = (
        pl.read_csv(RES / "UKBB.EUR.ldscore.tsv", separator="\t",
                    schema_overrides={"chrom": pl.Utf8, "pos": pl.Int64})
        .filter(pl.col("ref").is_in(list("ACGT")), pl.col("alt").is_in(list("ACGT")))
        .with_columns(pl.when(pl.col("AF") < 0.5).then(pl.col("AF")).otherwise(1 - pl.col("AF")).alias("maf"))
        .select(["chrom", "pos", "ref", "alt", "maf", "ld_score"])
        .to_pandas()
    )
    converter = get_lifter("hg19", "hg38")
    new_pos = np.full(len(ld), -1, dtype=np.int64)
    for k, (chrom, pos) in enumerate(zip(ld["chrom"].to_numpy(), ld["pos"].to_numpy())):
        try:
            res = converter[chrom][int(pos)]
        except Exception:
            continue
        if len(res) == 1 and res[0][0].replace("chr", "") == chrom:
            new_pos[k] = res[0][1]
    ld["pos"] = new_pos
    ld = ld[ld["pos"] != -1]
    ld["allele_key"] = np.where(ld["ref"] < ld["alt"], ld["ref"] + ld["alt"], ld["alt"] + ld["ref"])
    return ld.drop_duplicates(["chrom", "pos", "allele_key"])[["chrom", "pos", "allele_key", "maf", "ld_score"]]


def load_vep(out: Path = OUT) -> pd.DataFrame:
    vep = pd.read_csv(out / "vep_output.tsv.gz", sep="\t", header=None, comment="#", usecols=[0, 6],
                      names=["variant", "consequence"])
    parts = vep["variant"].str.split("_", expand=True)
    alleles = parts[2].str.split("/", expand=True)
    return pd.DataFrame({"chrom": parts[0], "pos": parts[1].astype(np.int64), "ref": alleles[0], "alt": alleles[1],
                         "consequence": vep["consequence"]})


def match_columns_k(df: pd.DataFrame, covariates: list[str], k: int) -> pd.DataFrame:
    """TraitGym's greedy per-chromosome matching."""
    all_pos, all_neg = [], []
    for chrom in df["chrom"].unique():
        df_c = df[df["chrom"] == chrom]
        pos, neg = df_c[df_c["label"]], df_c[~df_c["label"]]
        if len(pos) * k > len(neg):
            print(f"WARNING: subsampling positive set (chrom {chrom})")
            pos = pos.sample(len(neg) // k, random_state=42)
        D = cdist(pos[covariates], neg[covariates])
        closest = []
        for i in range(len(pos)):
            js = np.argsort(D[i])[:k].tolist()
            closest += js
            D[:, js] = np.inf
        all_pos.append(pos)
        all_neg.append(neg.iloc[closest])
    pos = pd.concat(all_pos, ignore_index=True)
    pos["match_group"] = np.arange(len(pos))
    neg = pd.concat(all_neg, ignore_index=True)
    neg["match_group"] = np.repeat(pos["match_group"].to_numpy(), k)
    return pd.concat([pos, neg], ignore_index=True)


def annotated_pool(out: Path) -> pd.DataFrame:
    pool = pd.read_parquet(out / "pool.parquet")
    V = pool.merge(load_vep(out), on=["chrom", "pos", "ref", "alt"], how="inner")
    V["allele_key"] = np.where(V["ref"] < V["alt"], V["ref"] + V["alt"], V["alt"] + V["ref"])
    V = V.merge(load_panukb_ldscore(), on=["chrom", "pos", "allele_key"], how="inner").drop(columns="allele_key")
    V = add_cre_consequences(V.reset_index(drop=True))
    V = V[V["consequence"].isin(TARGET_CONSEQUENCES)].reset_index(drop=True)
    V = add_tss_distance(V)
    print(f"[match] annotated: {V['label'].sum():,} positives, {(~V['label']).sum():,} negative candidates", flush=True)
    return V.sort_values(["celltype", "chrom", "pos"]).reset_index(drop=True)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out-dir", default=str(OUT))
    parser.add_argument("--population", default=str(EXPANDED_ROOT / "auprc_population_scooby5088_expanded.csv"))
    args = parser.parse_args()
    out = Path(args.out_dir)

    V = annotated_pool(out)
    matched = []
    for celltype, V_ct in V.groupby("celltype"):
        for c in V_ct.loc[V_ct["label"], "consequence"].unique():
            V_c = V_ct[V_ct["consequence"] == c].copy()
            scaled = [f"{f}_scaled" for f in MATCH_FEATURES]
            for f in MATCH_FEATURES:
                V_c[f"{f}_scaled"] = RobustScaler().fit_transform(V_c[[f]].to_numpy())
            V_c = match_columns_k(V_c, scaled, K).drop(columns=scaled)
            V_c["match_group"] = f"{celltype}_{c}_" + V_c["match_group"].astype(str)
            matched.append(V_c)
    matched = pd.concat(matched, ignore_index=True)
    matched.to_parquet(out / "matched.parquet", index=False)
    print(f"[match] {matched['label'].sum():,} positives, {(~matched['label']).sum():,} matched negatives", flush=True)
    print(matched.groupby("label")[MATCH_FEATURES].median(), flush=True)

    neg = matched[~matched["label"]]
    scored = pd.read_csv(args.population, usecols=["celltype", "gene", "variant_id"])
    done = set(zip(scored["celltype"], scored["gene"], scored["variant_id"]))
    todo = neg[[k not in done for k in zip(neg["celltype"], neg["gene"], neg["variant_id"])]]
    todo = todo.rename(columns={"ref": "a0", "alt": "a1"})[["celltype", "gene", "variant_id", "chrom", "pos", "a0", "a1"]]
    todo.drop_duplicates().to_csv(out / "todo_scooby.csv", index=False)

    celltype_to_col = load_celltype_to_col()
    lookup = load_trackmatched_lookup()
    has_borzoi = [
        (g, v) in lookup.index and pd.notna(lookup.at[(g, v), celltype_to_col[ct]])
        for ct, g, v in zip(neg["celltype"], neg["gene"], neg["variant_id"])
    ]
    todo_b = neg[~np.asarray(has_borzoi)].rename(columns={"ref": "a0", "alt": "a1"})
    todo_b = todo_b[["gene", "variant_id", "chrom", "pos", "a0", "a1"]].drop_duplicates(["gene", "variant_id"])
    todo_b.assign(cohort="ukb_european").to_csv(out / "todo_borzoi.csv", index=False)
    print(f"[match] to score: {len(todo):,} scooby rows, {len(todo_b):,} Borzoi (gene, variant) pairs", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
