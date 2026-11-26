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
from borzoi_variant_effects import (  # noqa: E402
    DEFAULT_FASTA,
    resolve_snp_and_exon_bins,
)


def load_exon_cache(gene: str, results_root: str) -> list[tuple[int, int]]:
    """Read a gene's cached exon intervals (written by fetch_gene_exons in borzoi_variant_effects.py; confirmed present for all 241 genes, so no Ensembl REST call is needed here)."""
    cache_path = Path(results_root) / "finemap" / "_gene_exons" / f"{gene}.csv"
    if not cache_path.exists():
        from borzoi_variant_effects import fetch_gene_exons

        return fetch_gene_exons(gene, results_root)
    df = pd.read_csv(cache_path)
    return list(zip(df["start"], df["end"]))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--todo-csv", required=True, help="CSV with columns gene,variant_id,chrom,pos,a0,a1 (from build_borzoi_auprc_baseline_todo.py)")
    parser.add_argument("--out", required=True, help="Output CSV path for this shard")
    parser.add_argument("--shard-index", type=int, default=0, help="0-based shard index")
    parser.add_argument("--n-shards", type=int, default=1, help="Total number of shards the todo list is split into")
    parser.add_argument("--borzoi-model", default="johahi/borzoi-replicate-0", help="HF repo id for the Borzoi checkpoint")
    parser.add_argument("--fasta-file", default=DEFAULT_FASTA)
    parser.add_argument("--results-root", default=str(Path(__file__).resolve().parents[2] / "results"))
    parser.add_argument("--checkpoint-every", type=int, default=50)
    parser.add_argument("--overwrite", action="store_true")
    parser.add_argument("--allow-cpu", action="store_true",
                         help="run on CPU if no GPU is available, instead of raising. Intended only for "
                              "small one-off jobs (a handful of variants); large todo-csvs should still use "
                              "the LSF gpu queue.")
    parser.add_argument(
        "--immune-keyword-regex",
        default=None,
        help=(
            "If given, also restrict a SECOND max(|log2FC|) statistic to RNA tracks whose "
            "description matches this regex (case-insensitive), saved as an extra "
            "'borzoi_immune_max_abs_l2fc' column, e.g. for the "
            "'is Borzoi's advantage just from tissue-irrelevant tracks' check: "
            "'PBMC|T[ -]?cell|B[ -]?cell|\\bNK\\b|natural killer|monocyte|\\bCD4\\b|\\bCD8\\b|"
            "lymphocyte|leukocyte|\\bblood\\b|immune|macrophage|dendritic|mononuclear'"
        ),
    )
    parser.add_argument(
        "--target-track-csv",
        default=None,
        help=(
            "CSV with columns label,description. Reproduces the 'track-matched Borzoi' methodology of "
            "the Scooby paper (ONE specific pre-identified track per cell type/tissue, not a max "
            "over any panel). For each row, resolves `description` to its real (possibly duplicated "
            "across sex/donor replicates) global track index/indices in BorzoiWrapper.get_track_metadata() "
            "and saves mean(|log2FC|) across those replicate indices as an extra 'borzoi_{label}' column, "
            "one |log2FC| value per named track, per variant, so downstream merging can pick whichever "
            "single track matches each row's own celltype (see build_celltype_borzoi_track_mapping.py)."
        ),
    )
    args = parser.parse_args()

    out_path = Path(args.out)
    if out_path.exists() and not args.overwrite:
        existing = pd.read_csv(out_path)
        print(f"[score_borzoi_auprc] {out_path} exists with {len(existing)} rows; use --overwrite to redo from scratch. "
              f"Resuming (skipping already-scored (gene, variant_id) pairs).")
        done_pairs = set(zip(existing["gene"], existing["variant_id"]))
        records = existing.to_dict("records")
    else:
        done_pairs = set()
        records = []

    todo = pd.read_csv(args.todo_csv, dtype={"chrom": str})
    todo = todo.iloc[args.shard_index :: args.n_shards].reset_index(drop=True)
    print(f"[score_borzoi_auprc] shard {args.shard_index}/{args.n_shards}: {len(todo)} (gene, variant_id) pairs assigned "
          f"({len(done_pairs)} already scored)")

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"[score_borzoi_auprc] device={device}")
    if device.type != "cuda" and not args.allow_cpu:
        raise RuntimeError("No GPU available; run this via the LSF gpu queue, not interactively "
                            "(or pass --allow-cpu for a small one-off job).")

    from embpy.models.dna_models import BorzoiWrapper
    from embpy.tl.genomics import SNPContext, SNPEmbedder, SequenceProvider, genomic_to_bin_indices  # noqa: F401

    fasta_kwargs = {}
    if args.fasta_file and Path(args.fasta_file).exists():
        fasta_kwargs["fasta_file"] = args.fasta_file
        print(f"[score_borzoi_auprc] using local reference: {args.fasta_file}")
    else:
        print("[score_borzoi_auprc] local fasta not found, falling back to Ensembl REST API")
    provider = SequenceProvider(**fasta_kwargs)

    wrapper = BorzoiWrapper(args.borzoi_model)
    wrapper.load(device)
    print(f"[score_borzoi_auprc] loaded {wrapper.model_name} | bin size = {wrapper.BIN_SIZE} bp | seq len = {wrapper.SEQUENCE_LENGTH}")

    embedder = SNPEmbedder(wrapper, pooling_strategy="mean")
    track_meta = BorzoiWrapper.get_track_metadata()
    rna_track_idx = track_meta.index[track_meta["description"].str.startswith("RNA:")].tolist()
    print(f"[score_borzoi_auprc] {len(rna_track_idx)} RNA tracks out of {len(track_meta)} total Borzoi tracks")

    immune_local_idx = None  # positions WITHIN rna_track_idx/rna_scores, not global track_meta indices
    if args.immune_keyword_regex:
        rna_meta = track_meta.loc[rna_track_idx]
        is_immune = rna_meta["description"].str.contains(args.immune_keyword_regex, case=False, regex=True, na=False)
        immune_local_idx = np.flatnonzero(is_immune.to_numpy())
        print(f"[score_borzoi_auprc] immune-keyword filter matched {len(immune_local_idx)}/{len(rna_track_idx)} RNA tracks "
              f"(regex={args.immune_keyword_regex!r})")

    target_tracks = None  # label -> local indices (positions within rna_track_idx/rna_scores)
    if args.target_track_csv:
        target_spec = pd.read_csv(args.target_track_csv)
        rna_meta = track_meta.loc[rna_track_idx].reset_index(drop=True)
        target_tracks = {}
        for _, r in target_spec.iterrows():
            local_idx = np.flatnonzero((rna_meta["description"] == r["description"]).to_numpy())
            if len(local_idx) == 0:
                raise ValueError(f"target track description {r['description']!r} (label={r['label']!r}) "
                                  f"not found among Borzoi's own {len(rna_track_idx)} RNA track descriptions; "
                                  f"check build_celltype_borzoi_track_mapping.py against the live track metadata.")
            target_tracks[r["label"]] = local_idx
            print(f"[score_borzoi_auprc] target track '{r['label']}' = {r['description']!r} -> "
                  f"{len(local_idx)} replicate track(s) (averaged)")

    exon_cache: dict[str, list[tuple[int, int]]] = {}
    n_ok, n_skip, n_fail = 0, 0, 0
    t0 = time.time()

    for i, row in todo.iterrows():
        gene, variant_id = row["gene"], row["variant_id"]
        if (gene, variant_id) in done_pairs:
            continue

        if gene not in exon_cache:
            try:
                exon_cache[gene] = load_exon_cache(gene, args.results_root)
            except Exception as e:
                print(f"[score_borzoi_auprc] {gene}: exon fetch failed ({e}), skipping all variants for this gene")
                exon_cache[gene] = []
        exon_intervals = exon_cache[gene]
        if not exon_intervals:
            n_skip += 1
            continue

        chrom = f"chr{row['chrom']}" if not str(row["chrom"]).startswith("chr") else str(row["chrom"])
        pos = int(row["pos"])
        try:
            window, snp_offset = provider.get_window(chrom, pos, context=wrapper.SEQUENCE_LENGTH)
        except Exception as e:
            print(f"[score_borzoi_auprc] {variant_id} ({gene}): sequence fetch failed ({e}), skipping")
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
            print(f"[score_borzoi_auprc] {wrapper.model_name} {variant_id} ({gene}): Borzoi prediction failed ({e}), skipping")
            n_fail += 1
            continue

        rna_scores = vep.effect_scores[0][rna_track_idx]
        borzoi_max_abs_l2fc = float(np.max(np.abs(rna_scores)))
        borzoi_mean_abs_l2fc = float(np.mean(np.abs(rna_scores)))
        borzoi_l2norm_all_rna = float(np.linalg.norm(rna_scores))
        order = np.argsort(-np.abs(rna_scores))[:3]
        top3_desc = [track_meta.iloc[rna_track_idx[j]]["description"] for j in order]

        rec = {
            "gene": gene, "variant_id": variant_id, "n_exon_bins": len(bin_indices),
            "borzoi_max_abs_l2fc": borzoi_max_abs_l2fc, "borzoi_mean_abs_l2fc": borzoi_mean_abs_l2fc,
            "borzoi_l2norm_all_rna": borzoi_l2norm_all_rna,
            "borzoi_top3_rna_tracks": ";".join(top3_desc), "borzoi_model": wrapper.model_name,
        }
        if immune_local_idx is not None:
            if len(immune_local_idx):
                immune_scores = rna_scores[immune_local_idx]
                rec["borzoi_immune_max_abs_l2fc"] = float(np.max(np.abs(immune_scores)))
                rec["borzoi_immune_mean_abs_l2fc"] = float(np.mean(np.abs(immune_scores)))
            else:
                rec["borzoi_immune_max_abs_l2fc"] = np.nan
                rec["borzoi_immune_mean_abs_l2fc"] = np.nan
        if target_tracks is not None:
            for label, local_idx in target_tracks.items():
                rec[f"borzoi_{label}"] = float(np.mean(np.abs(rna_scores[local_idx])))
                rec[f"borzoi_{label}_signed"] = float(np.mean(rna_scores[local_idx]))
        records.append(rec)
        n_ok += 1

        if (n_ok + n_skip + n_fail) % args.checkpoint_every == 0:
            elapsed = time.time() - t0
            rate = (n_ok + n_skip + n_fail) / elapsed if elapsed > 0 else 0.0
            print(f"[score_borzoi_auprc] progress: {n_ok} ok, {n_skip} skipped, {n_fail} failed / {len(todo)} assigned "
                  f"({rate:.2f} variants/sec, {elapsed / 60:.1f} min elapsed)", flush=True)
            tmp = out_path.with_suffix(".tmp.csv")
            pd.DataFrame(records).to_csv(tmp, index=False)
            tmp.replace(out_path)

    pd.DataFrame(records).to_csv(out_path, index=False)
    elapsed = time.time() - t0
    print(f"[score_borzoi_auprc] DONE shard {args.shard_index}/{args.n_shards}: {n_ok} ok, {n_skip} skipped "
          f"(no exon bins in window), {n_fail} failed, {len(records)} total rows -> {out_path} ({elapsed / 60:.1f} min)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
