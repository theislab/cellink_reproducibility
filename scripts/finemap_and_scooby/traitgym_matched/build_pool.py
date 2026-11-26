#!/usr/bin/env python
from __future__ import annotations

import argparse
import gzip
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts" / "finemap_and_scooby" / "finemap"))
from build_fig2bc_expanded_complete import EXPANDED_ROOT, FINEMAP_EXPANDED_ROOT, load_celltype_to_col  # noqa: E402

RES = ROOT / "data" / "traitgym_resources"
OUT = EXPANDED_ROOT.parent / "traitgym_matched"
COHORT = "ukb_european"
NEG_PIP = 0.01
SCORABLE_BP = 95_000
NUCLEOTIDES = set("ACGT")


def load_exons() -> dict[str, tuple[np.ndarray, np.ndarray]]:
    gtf = pd.read_csv(
        RES / "Homo_sapiens.GRCh38.107.chr.gtf.gz", sep="\t", comment="#", header=None, usecols=[2, 3, 4, 8],
        names=["feature", "start", "end", "attribute"],
    )
    exon = gtf[gtf["feature"] == "exon"]
    exon = exon.assign(gene=exon["attribute"].str.extract(r'gene_id "([^"]+)"', expand=False))
    out = {}
    for gene, g in exon.groupby("gene"):
        iv = g[["start", "end"]].drop_duplicates().sort_values("start").to_numpy()
        merged = [list(iv[0])]
        for start, end in iv[1:]:
            if start <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], end)
            else:
                merged.append([start, end])
        merged = np.asarray(merged)
        out[gene] = (merged[:, 0], merged[:, 1])
    return out


def exon_distance(pos: np.ndarray, starts: np.ndarray, ends: np.ndarray) -> np.ndarray:
    i = np.searchsorted(starts, pos, side="right") - 1
    left = np.where(i >= 0, np.clip(pos - ends[np.clip(i, 0, None)], 0, None), np.inf)
    j = np.clip(i + 1, 0, len(starts) - 1)
    right = np.where(i + 1 < len(starts), starts[j] - pos, np.inf)
    return np.minimum(left, right)


def iter_pips(finemap_root: Path, celltype: str):
    with open(finemap_root / COHORT / celltype / "susie_raw.pickle", "rb") as fh:
        susie = pickle.load(fh)
    for gene, entry in susie.items():
        if entry is not None and "pip" in entry:
            yield gene, entry["pip"]["pip"]


def split_variant_ids(df: pd.DataFrame) -> pd.DataFrame:
    parts = df["variant_id"].str.split(":", expand=True)
    df = df.assign(chrom=parts[0], pos=parts[1].astype(np.int64), ref=parts[2], alt=parts[3])
    return df[df["ref"].isin(NUCLEOTIDES) & df["alt"].isin(NUCLEOTIDES)]


def excluded_variants(finemap_root: Path, celltypes: list[str]) -> pd.Index:
    """PIP>=0.01 or credible-set variants."""
    excluded = set()
    for celltype in celltypes:
        for _, pip in iter_pips(finemap_root, celltype):
            excluded.update(pip.index[pip.to_numpy() >= NEG_PIP])
        cs = pd.read_parquet(finemap_root / COHORT / celltype / "susie_credible_sets.parquet", columns=["variant_id"])
        excluded.update(cs["variant_id"])
        print(f"[pool] {celltype}: {len(excluded):,} excluded variants so far", flush=True)
    return pd.Index(list(excluded))


def negative_candidates(finemap_root: Path, celltype: str, excluded: pd.Index, exons: dict) -> pd.DataFrame:
    """PIP<0.01 variants, nearest-exon gene."""
    parts = []
    for gene, pip in iter_pips(finemap_root, celltype):
        if gene not in exons:
            continue
        ids = pip.index[pip.to_numpy() < NEG_PIP]
        ids = ids[~ids.isin(excluded)]
        if len(ids):
            parts.append(pd.DataFrame({"gene": gene, "variant_id": ids}))
    df = split_variant_ids(pd.concat(parts, ignore_index=True))
    df["exon_dist"] = np.inf
    for gene, idx in df.groupby("gene").groups.items():
        df.loc[idx, "exon_dist"] = exon_distance(df.loc[idx, "pos"].to_numpy(), *exons[gene])
    df = df[df["exon_dist"] <= SCORABLE_BP]
    df = df.sort_values(["variant_id", "exon_dist", "gene"]).drop_duplicates("variant_id")
    return df.assign(celltype=celltype, label=False)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--population", default=str(EXPANDED_ROOT / "auprc_population_expanded_trackmatched_ldpruned.csv"))
    parser.add_argument("--finemap-root", default=str(FINEMAP_EXPANDED_ROOT))
    parser.add_argument("--out-dir", default=str(OUT))
    parser.add_argument("--celltypes", nargs="*", default=None)
    args = parser.parse_args()
    finemap_root, out = Path(args.finemap_root), Path(args.out_dir)

    out.mkdir(parents=True, exist_ok=True)
    celltypes = sorted(load_celltype_to_col())
    all_celltypes = sorted(p.name for p in (finemap_root / COHORT).iterdir() if (p / "susie_raw.pickle").exists())
    if args.celltypes:
        celltypes = [c for c in celltypes if c in args.celltypes]
        all_celltypes = [c for c in all_celltypes if c in args.celltypes]
    exons = load_exons()

    pop = pd.read_csv(args.population, dtype={"cs_id": str})
    pop = pop[pop["celltype"].isin(celltypes)]
    positives = pop.loc[~pop["is_control"], ["celltype", "gene", "variant_id", "pip", "max_abs_l2fc",
                                              "borzoi_trackmatched_abs_l2fc"]]
    positives.to_parquet(out / "positive_scores.parquet", index=False)
    positives = split_variant_ids(positives[["celltype", "gene", "variant_id"]]).assign(label=True)
    print(f"[pool] {len(positives):,} positives (PIP>0.9 SNVs) in {len(celltypes)} track-matched cell types", flush=True)

    excluded = excluded_variants(finemap_root, all_celltypes)
    pool = [positives]
    for celltype in celltypes:
        neg = negative_candidates(finemap_root, celltype, excluded, exons)
        print(f"[pool] {celltype}: {len(neg):,} scorable negative candidates", flush=True)
        pool.append(neg)
    pool = pd.concat(pool, ignore_index=True)
    pool.to_parquet(out / "pool.parquet", index=False)

    variants = pool[["chrom", "pos", "ref", "alt"]].drop_duplicates().sort_values(["chrom", "pos"])
    with gzip.open(out / "vep_input.tsv.gz", "wt") as fh:
        for chrom, pos, ref, alt in variants.itertuples(index=False):
            fh.write(f"{chrom}\t{pos}\t{pos}\t{ref}/{alt}\t+\n")
    print(f"[pool] wrote {len(pool):,} rows, {len(variants):,} unique variants for VEP", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
