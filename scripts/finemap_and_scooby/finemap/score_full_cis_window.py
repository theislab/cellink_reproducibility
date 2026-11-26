#!/usr/bin/env python
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq
import torch

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "common"))
from cohort_config import DEFAULT_DATA_ROOT, eqtl_cohort_dir  # noqa: E402
from scooby_variant_effects import (  # noqa: E402
    CARDINAL_UKB_SCOOBY_CELL_EMB_DIM,
    CARDINAL_UKB_SCOOBY_N_TRACKS,
    DEFAULT_CARDINAL_UKB_EMBEDDING_PATH,
    DEFAULT_CARDINAL_UKB_SCOOBY_CHECKPOINT,
    DEFAULT_FASTA,
    _sample_real_cardinal_cell_embeddings,
    fetch_gene_exons,
    score_variants,
    stable_seed,
)

N_PSEUDOBULK_CELLS = 20


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True)
    ap.add_argument("--celltype", required=True)
    ap.add_argument("--gene", required=True)
    ap.add_argument("--maf-min", type=float, default=0.0, help="min MAF filter (0 = score every tested variant)")
    ap.add_argument("--safe-margin-bp", type=int, default=122_000,
                     help="restrict to variants within this many bp of the gene's own exon-span midpoint "
                          "(matches sample_control_variants's own scorable radius: real controls up to "
                          "85kb from the midpoint score, >=122kb away silently fail). "
                          "Pass 0 to disable and attempt every tensorQTL-tested variant regardless (mostly wasted GPU time).")
    ap.add_argument("--limit", type=int, default=None, help="score only the first N variants (smoke-testing)")
    ap.add_argument("--scooby-model", default=DEFAULT_CARDINAL_UKB_SCOOBY_CHECKPOINT,
                     help="scooby checkpoint")
    ap.add_argument("--cardinal-embedding-path", default=DEFAULT_CARDINAL_UKB_EMBEDDING_PATH)
    ap.add_argument("--output-tag", default="", help="Inserted into the output filename/log prefix, e.g. 'scooby5088'")
    ap.add_argument("--overwrite", action="store_true", help="ignore any existing partial output and rescore everything")
    args = ap.parse_args()

    tag_prefix = f"{args.output_tag}_" if args.output_tag else ""
    log_tag = f"score_full_cis_window_{args.output_tag}" if args.output_tag else "score_full_cis_window"

    results_root = str(Path(DEFAULT_DATA_ROOT).parent / "results")
    tqtl_path = Path(results_root) / "eqtl" / eqtl_cohort_dir(args.cohort) / args.celltype / "tensorqtl.parquet"
    tbl = pq.read_table(tqtl_path, columns=["gene", "variant_id", "maf", "pval"], filters=[("gene", "=", args.gene)]).to_pandas()
    tbl[["chrom", "pos", "a0", "a1"]] = tbl["variant_id"].str.split(":", expand=True)
    tbl = tbl[(tbl["a0"].str.len() == 1) & (tbl["a1"].str.len() == 1)]  # true SNVs only, matching the rest of this pipeline
    tbl["pos"] = tbl["pos"].astype(int)
    tbl = tbl[tbl["maf"] >= args.maf_min].reset_index(drop=True)
    n_before_margin = len(tbl)

    exon_intervals = fetch_gene_exons(args.gene, results_root)
    if args.safe_margin_bp > 0:
        midpoint = (min(s for s, _ in exon_intervals) + max(e for _, e in exon_intervals)) / 2
        tbl = tbl[(tbl["pos"] - midpoint).abs() <= args.safe_margin_bp].reset_index(drop=True)
        print(f"[{log_tag}] restricted to within {args.safe_margin_bp:,}bp of the gene's exon-span "
              f"midpoint ({midpoint:.0f}): {len(tbl)}/{n_before_margin} variants (the rest are outside scooby's "
              f"scorable window)", flush=True)

    if args.limit:
        # keep rs2248374/rs2548224 in the smoke-test slice if present, so the test is meaningful
        anchor = tbl[tbl["pos"].isin([96900192, 96936716])]
        tbl = pd.concat([anchor, tbl[~tbl.index.isin(anchor.index)].head(args.limit)]).reset_index(drop=True)
    tbl["pip"] = 0.0
    tbl["note"] = f"full_cis_window_scan{('_' + args.output_tag) if args.output_tag else ''}"
    tbl["alt_hint"] = None
    print(f"[{log_tag}] {args.gene}/{args.celltype}/{args.cohort}: {len(tbl)} real tested variants to score "
          f"(min pval in window={tbl['pval'].min():.2e}) with checkpoint {args.scooby_model}", flush=True)

    from embpy.models.scooby_models import ScoobyWrapper
    from embpy.tl.genomics import SNPEmbedder, SequenceProvider

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    if device.type != "cuda":
        import os

        n_threads = os.cpu_count() or 1
        torch.set_num_threads(n_threads)
        print(f"[{log_tag}] no GPU available; falling back to CPU ({n_threads} threads)")

    fasta_kwargs = {}
    if Path(DEFAULT_FASTA).exists():
        fasta_kwargs["fasta_file"] = DEFAULT_FASTA
    provider = SequenceProvider(**fasta_kwargs)
    scooby_kwargs = {
        "cell_emb_dim": CARDINAL_UKB_SCOOBY_CELL_EMB_DIM,
        "n_tracks": CARDINAL_UKB_SCOOBY_N_TRACKS,
        "use_transform_borzoi_emb": False,
    }
    wrapper = ScoobyWrapper(args.scooby_model, **scooby_kwargs)
    wrapper.load(device)
    print(f"[{log_tag}] loaded {wrapper.model_name}", flush=True)
    track_meta = wrapper.get_track_metadata()
    rna_track_idx = track_meta.index[track_meta["identifier"].str.startswith("RNA:")].tolist()

    cell_embs, n_real = _sample_real_cardinal_cell_embeddings(
        args.celltype, N_PSEUDOBULK_CELLS, args.cardinal_embedding_path, seed=stable_seed(f"{args.cohort}:{args.celltype}"),
    )

    out_dir = Path(results_root) / "finemap" / "_supplementary"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / f"full_cis_window_scan_{tag_prefix}{args.gene}_{args.celltype}_{args.cohort}.csv"
    tbl_full = tbl

    all_records = []
    if out_path.exists() and not args.overwrite:
        prior = pd.read_csv(out_path)
        prior_ids = set(prior["variant_id"])
        all_records = prior.to_dict("records")
        n_before = len(tbl)
        tbl = tbl[~tbl["variant_id"].isin(prior_ids)]
        print(f"[{log_tag}] resuming: {len(prior_ids)} variants already scored in "
              f"{out_path}, {len(tbl)}/{n_before} remain", flush=True)

    n_done = 0
    for start in range(0, len(tbl), 200):
        chunk = tbl.iloc[start:start + 200]
        records = score_variants(
            chunk, SNPEmbedder(wrapper, pooling_strategy="mean"), wrapper, provider, track_meta,
            rna_track_idx, exon_intervals, args.gene, cell_embs, Path("/tmp"), save_profiles=False,
            tag=f"full_window{('_' + args.output_tag) if args.output_tag else ''}",
        )
        all_records.extend(records)
        n_done += len(chunk)
        pd.DataFrame(all_records).to_csv(out_path, index=False)
        print(f"[{log_tag}] {n_done}/{len(tbl)} variants scored this run "
              f"({len(records)} succeeded this chunk; {len(all_records)} total rows checkpointed)", flush=True)

    out = pd.DataFrame(all_records)
    out = out.merge(tbl_full[["variant_id", "pval", "maf"]], on="variant_id", how="left")
    out.to_csv(out_path, index=False)
    print(f"[{log_tag}] wrote {len(out)}/{len(tbl_full)} scored rows -> {out_path}", flush=True)

    out_sorted = out.sort_values("max_abs_l2fc", ascending=False).reset_index(drop=True)
    print("\n=== TOP 10 BY PREDICTED EFFECT ===")
    print(out_sorted.head(10)[["variant_id", "max_abs_l2fc", "pval"]].to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
