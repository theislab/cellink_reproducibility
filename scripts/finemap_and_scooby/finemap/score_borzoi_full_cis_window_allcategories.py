#!/usr/bin/env python
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch

sys.path.insert(0, str(Path(__file__).resolve().parent))
from borzoi_variant_effects import DEFAULT_FASTA, fetch_gene_exons, resolve_snp_and_exon_bins  # noqa: E402


def load_exon_cache(gene: str, results_root: str) -> list[tuple[int, int]]:
    """Same cache file score_borzoi_full_cis_window.py reads/writes."""
    cache_path = Path(results_root) / "finemap" / "_gene_exons" / f"{gene}.csv"
    if not cache_path.exists():
        return fetch_gene_exons(gene, results_root)
    df = pd.read_csv(cache_path)
    return list(zip(df["start"], df["end"]))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--cohort", required=True)
    parser.add_argument("--celltype", required=True)
    parser.add_argument("--gene", required=True, help="Ensembl gene ID")
    parser.add_argument(
        "--variant-population-csv", default=None,
        help="CSV with a variant_id column (+ optional pval/maf) giving the variant set to score. "
             "Default: this gene/celltype/cohort's existing RNA-only Borzoi scan "
             "(full_cis_window_scan_borzoi_<gene>_<celltype>_<cohort>.csv), so the all-categories scan "
             "covers the IDENTICAL 717-variant population already scored for the RNA-only/L2-norm version "
             "; required for an apples-to-apples three-way prior comparison.",
    )
    parser.add_argument("--out", default=None,
                         help="Output CSV path (default: <results-root>/finemap/_supplementary/"
                              "full_cis_window_scan_borzoi_allcategories_<gene>_<celltype>_<cohort>.csv)")
    parser.add_argument("--borzoi-model", default="johahi/borzoi-replicate-0", help="HF repo id for the Borzoi checkpoint")
    parser.add_argument("--fasta-file", default=DEFAULT_FASTA)
    parser.add_argument("--results-root", default=str(Path(__file__).resolve().parents[3] / "data"),
                         help="Root containing finemap/_gene_exons and finemap/_supplementary")
    parser.add_argument("--checkpoint-every", type=int, default=50)
    parser.add_argument("--overwrite", action="store_true")
    parser.add_argument("--allow-cpu", action="store_true",
                         help="run on CPU if no GPU is available, instead of raising. Intended only for "
                              "small one-off jobs; the real 717-variant scan should use the LSF gpu queue.")
    args = parser.parse_args()

    results_root = Path(args.results_root)
    default_pop_csv = results_root / "finemap" / "_supplementary" / f"full_cis_window_scan_borzoi_{args.gene}_{args.celltype}_{args.cohort}.csv"
    pop_csv = Path(args.variant_population_csv) if args.variant_population_csv else default_pop_csv
    out_path = Path(args.out) if args.out else (
        results_root / "finemap" / "_supplementary" / f"full_cis_window_scan_borzoi_allcategories_{args.gene}_{args.celltype}_{args.cohort}.csv"
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)

    if not pop_csv.exists():
        raise FileNotFoundError(
            f"{pop_csv} not found; run score_borzoi_full_cis_window.py (the RNA-only scan) for "
            f"{args.gene}/{args.celltype}/{args.cohort} first, so both scans share the identical variant "
            f"population, or pass --variant-population-csv explicitly."
        )
    todo_src = pd.read_csv(pop_csv, dtype={"variant_id": str}).drop_duplicates(subset="variant_id").reset_index(drop=True)
    print(f"[score_borzoi_full_cis_window_allcategories] variant population: {pop_csv} ({len(todo_src)} variants)")

    parts = todo_src["variant_id"].str.split(":", expand=True)
    todo = pd.DataFrame({
        "gene": args.gene,
        "variant_id": todo_src["variant_id"],
        "chrom": parts[0],
        "pos": parts[1].astype(int),
        "a0": parts[2],
        "a1": parts[3],
    })
    keep_extra = [c for c in ("pval", "maf") if c in todo_src.columns]
    extra_df = todo_src[["variant_id", *keep_extra]] if keep_extra else None

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"[score_borzoi_full_cis_window_allcategories] device={device}")
    if device.type != "cuda" and not args.allow_cpu:
        raise RuntimeError("No GPU available; run this via the LSF gpu queue, not interactively "
                            "(or pass --allow-cpu for a small one-off job).")

    from embpy.models.dna_models import BorzoiWrapper
    from embpy.tl.genomics import SequenceProvider, SNPEmbedder  # noqa: F401

    fasta_kwargs = {}
    if args.fasta_file and Path(args.fasta_file).exists():
        fasta_kwargs["fasta_file"] = args.fasta_file
        print(f"[score_borzoi_full_cis_window_allcategories] using local reference: {args.fasta_file}")
    else:
        print("[score_borzoi_full_cis_window_allcategories] local fasta not found, falling back to Ensembl REST API")
    provider = SequenceProvider(**fasta_kwargs)

    wrapper = BorzoiWrapper(args.borzoi_model)
    wrapper.load(device)
    print(f"[score_borzoi_full_cis_window_allcategories] loaded {wrapper.model_name} | bin size = {wrapper.BIN_SIZE} bp | "
          f"seq len = {wrapper.SEQUENCE_LENGTH}")

    embedder = SNPEmbedder(wrapper, pooling_strategy="mean")
    track_meta = BorzoiWrapper.get_track_metadata()
    n_tracks = len(track_meta)
    track_cols = [f"{i:05d}__{ident}" for i, ident in enumerate(track_meta["identifier"])]
    print(f"[score_borzoi_full_cis_window_allcategories] capturing ALL {n_tracks} Borzoi tracks per variant "
          f"(no track_indices subsetting; it would not save any compute here)")
    cat_counts = track_meta["description"].str.split(":", n=1).str[0].value_counts()
    print(f"[score_borzoi_full_cis_window_allcategories] track category counts: {cat_counts.to_dict()}")

    exon_intervals = load_exon_cache(args.gene, str(results_root))
    if not exon_intervals:
        raise ValueError(f"No cached exon intervals for {args.gene} under {results_root}; run "
                          f"score_full_cis_window.py (or fetch_gene_exons) first.")

    if out_path.exists() and not args.overwrite:
        existing = pd.read_csv(out_path)
        print(f"[score_borzoi_full_cis_window_allcategories] {out_path} exists with {len(existing)} rows; resuming "
              f"(skipping already-scored variant_ids). Use --overwrite to redo from scratch.")
        done_ids = set(existing["variant_id"])
        records = existing.to_dict("records")
    else:
        done_ids = set()
        records = []

    todo_remaining = todo[~todo["variant_id"].isin(done_ids)].reset_index(drop=True)
    print(f"[score_borzoi_full_cis_window_allcategories] {len(todo_remaining)}/{len(todo)} variants remain to score "
          f"({len(done_ids)} already done)")

    n_ok, n_skip, n_fail = 0, 0, 0
    t0 = time.time()

    for i, row in todo_remaining.iterrows():
        variant_id = row["variant_id"]
        chrom = f"chr{row['chrom']}" if not str(row["chrom"]).startswith("chr") else str(row["chrom"])
        pos = int(row["pos"])
        try:
            window, snp_offset = provider.get_window(chrom, pos, context=wrapper.SEQUENCE_LENGTH)
        except Exception as e:
            print(f"[score_borzoi_full_cis_window_allcategories] {variant_id}: sequence fetch failed ({e}), skipping")
            n_fail += 1
            continue
        window_start = pos - snp_offset

        resolved = resolve_snp_and_exon_bins(
            chrom=chrom, pos=pos, a0=row["a0"], a1=row["a1"], window=window,
            snp_offset=snp_offset, window_start=window_start, exon_intervals=exon_intervals,
            bin_size=wrapper.BIN_SIZE, profile_offset_bp=wrapper.profile_offset_bp,
            num_bins=wrapper.model.crop.target_length, context_window=wrapper.SEQUENCE_LENGTH,
            variant_id=variant_id,
        )
        if resolved is None:
            n_skip += 1
            continue
        snp, bin_indices = resolved

        try:
            vep = embedder.predict_variant_effect(snp, chromosome_sequence=window, bin_indices=bin_indices, undo_squashed_scale=True)
        except Exception as e:
            print(f"[score_borzoi_full_cis_window_allcategories] {wrapper.model_name} {variant_id}: Borzoi prediction failed ({e}), skipping")
            n_fail += 1
            continue

        all_scores = np.asarray(vep.effect_scores[0], dtype=np.float32)
        assert len(all_scores) == n_tracks, f"{variant_id}: expected {n_tracks} track scores, got {len(all_scores)}"

        rec = {"gene": args.gene, "variant_id": variant_id, "n_exon_bins": len(bin_indices), "borzoi_model": wrapper.model_name}
        rec.update(zip(track_cols, all_scores.tolist()))
        records.append(rec)
        n_ok += 1

        if (n_ok + n_skip + n_fail) % args.checkpoint_every == 0:
            elapsed = time.time() - t0
            rate = (n_ok + n_skip + n_fail) / elapsed if elapsed > 0 else 0.0
            print(f"[score_borzoi_full_cis_window_allcategories] progress: {n_ok} ok, {n_skip} skipped, {n_fail} failed / "
                  f"{len(todo_remaining)} assigned ({rate:.2f} variants/sec, {elapsed / 60:.1f} min elapsed)", flush=True)
            tmp = out_path.with_suffix(".tmp.csv")
            pd.DataFrame(records).to_csv(tmp, index=False)
            tmp.replace(out_path)

    out = pd.DataFrame(records)
    if extra_df is not None and len(out):
        out = out.merge(extra_df, on="variant_id", how="left")
    out.to_csv(out_path, index=False)
    elapsed = time.time() - t0
    n_covered = out["variant_id"].isin(todo["variant_id"]).sum() if len(out) else 0
    print(f"[score_borzoi_full_cis_window_allcategories] DONE: {n_ok} ok, {n_skip} skipped (no exon bins in window), "
          f"{n_fail} failed, {len(out)} total rows, {n_covered}/{len(todo)} of the target population covered "
          f"-> {out_path} ({elapsed / 60:.1f} min this run)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
