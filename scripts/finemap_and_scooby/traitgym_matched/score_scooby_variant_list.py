#!/usr/bin/env python
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch

FINEMAP = Path(__file__).resolve().parents[1] / "finemap"
sys.path.insert(0, str(FINEMAP))
import scooby_variant_effects as sve  # noqa: E402
from borzoi_variant_effects import DEFAULT_FASTA, fetch_gene_exons  # noqa: E402
from submit_scooby5088_rescore import CHECKPOINT, EMBEDDING  # noqa: E402

COHORT = "ukb_european"
RESULTS_ROOT = str(Path(__file__).resolve().parents[3] / "results")


def load_model(device):
    from embpy.models.scooby_models import ScoobyWrapper
    from embpy.tl.genomics import SNPEmbedder, SequenceProvider

    provider = SequenceProvider(fasta_file=DEFAULT_FASTA)
    wrapper = ScoobyWrapper(
        CHECKPOINT, cell_emb_dim=sve.CARDINAL_UKB_SCOOBY_CELL_EMB_DIM, n_tracks=sve.CARDINAL_UKB_SCOOBY_N_TRACKS,
        use_transform_borzoi_emb=False,
    )
    wrapper.load(device)
    track_meta = wrapper.get_track_metadata()
    rna_track_idx = track_meta.index[track_meta["identifier"].str.startswith("RNA:")].tolist()
    return provider, wrapper, SNPEmbedder(wrapper, pooling_strategy="mean"), track_meta, rna_track_idx


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--todo-csv", required=True, help="celltype,gene,variant_id,chrom,pos,a0,a1")
    p.add_argument("--out", required=True)
    p.add_argument("--shard-index", type=int, default=0)
    p.add_argument("--n-shards", type=int, default=1)
    p.add_argument("--n-pseudobulk-cells", type=int, default=20)
    p.add_argument("--cell-emb-dir", default=None, help="presampled <celltype>_<n>.npy, skips the embedding table")
    args = p.parse_args()

    todo = pd.read_csv(args.todo_csv, dtype={"chrom": str}).iloc[args.shard_index :: args.n_shards]
    out = Path(args.out)
    records = pd.read_csv(out).to_dict("records") if out.exists() else []
    done = {(r["celltype"], r["gene"], r["variant_id"]) for r in records}
    todo = todo[[k not in done for k in zip(todo["celltype"], todo["gene"], todo["variant_id"])]]
    print(f"[scooby_list] shard {args.shard_index}/{args.n_shards}: {len(todo):,} variants to score", flush=True)

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    provider, wrapper, embedder, track_meta, rna_track_idx = load_model(device)
    for celltype, ct_rows in todo.groupby("celltype"):
        presampled = Path(args.cell_emb_dir or "") / f"{celltype}_{args.n_pseudobulk_cells}.npy"
        if args.cell_emb_dir and presampled.exists():
            cell_embs = np.load(presampled)
        else:
            cell_embs, _ = sve._sample_real_cardinal_cell_embeddings(
                celltype, args.n_pseudobulk_cells, EMBEDDING, seed=sve.stable_seed(f"{COHORT}:{celltype}"),
            )
        degenerate = sve._warn_if_model_degenerate(wrapper, provider, cell_embs)
        for gene, rows in ct_rows.groupby("gene"):
            try:
                exons = fetch_gene_exons(gene, RESULTS_ROOT)
                recs = sve.score_variants(
                    rows.assign(pip=np.nan), embedder, wrapper, provider, track_meta, rna_track_idx, exons, gene,
                    cell_embs, None, False, tag="control",
                )
            except Exception as e:
                print(f"[scooby_list] FAILED {celltype}/{gene}: {e!r}", flush=True)
                continue
            for rec in recs:
                rec.update(cohort=COHORT, celltype=celltype, checkpoint_sanity_check_degenerate=degenerate)
            records += recs
            tmp = out.with_suffix(".tmp.csv")
            pd.DataFrame(records).to_csv(tmp, index=False)
            tmp.replace(out)
    print(f"[scooby_list] DONE shard {args.shard_index}: {len(records):,} rows -> {out}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
