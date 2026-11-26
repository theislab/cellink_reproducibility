#!/usr/bin/env python
from __future__ import annotations

import argparse
import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "common"))
from cohort_config import DEFAULT_CONFIG_PATH, DEFAULT_DATA_ROOT, results_dir  # noqa: E402


def stable_seed(s: str) -> int:
    """Deterministic string->uint32 seed. Python's hash() is randomized per-process, so it can't be used here."""
    return int(hashlib.md5(s.encode()).hexdigest(), 16) % (2**32)


def _resolve_snp_and_exon_bins_fallback(
    *, chrom, pos, a0, a1, window, snp_offset, window_start, exon_intervals,
    bin_size, profile_offset_bp, num_bins, context_window, strand="+", variant_id=None,
):
    """Fallback for resolve_snp_and_exon_bins when cellink isn't importable."""
    import logging

    from embpy.tl.genomics import SNPContext, genomic_to_bin_indices

    logger = logging.getLogger(__name__)
    label = variant_id or f"{chrom}:{pos}"
    actual_ref = window[snp_offset - 1 : snp_offset].upper()
    a0u, a1u = a0.upper(), a1.upper()
    if actual_ref == a0u:
        ref_allele, alt_allele = a0u, a1u
    elif actual_ref == a1u:
        ref_allele, alt_allele = a1u, a0u
    else:
        logger.warning(f"{label}: neither a0={a0u} nor a1={a1u} matches the true reference base ({actual_ref}), skipping.")
        return None

    snp = SNPContext(
        chrom=chrom, position=snp_offset, ref_allele=ref_allele, alt_alleles=[alt_allele],
        context_window=context_window, strand=strand, variant_id=variant_id,
    )
    bin_indices = genomic_to_bin_indices(
        exon_intervals, window_start=window_start, bin_size=bin_size,
        profile_offset_bp=profile_offset_bp, num_bins=num_bins,
    )
    if len(bin_indices) == 0:
        logger.warning(f"{label}: no exon bins fall inside the predicted (cropped) profile region, skipping")
        return None
    return snp, bin_indices


try:
    from cellink.tl.external import resolve_snp_and_exon_bins
except ImportError:
    resolve_snp_and_exon_bins = _resolve_snp_and_exon_bins_fallback

sys.path.insert(0, str(Path(__file__).resolve().parent))
from borzoi_variant_effects import (  # noqa: E402
    DEFAULT_FASTA,
    fetch_gene_exons,
    load_credible_set_variants,
    sample_control_variants,
)


DEFAULT_CARDINAL_UKB_SCOOBY_CHECKPOINT = str(
    Path(__file__).resolve().parents[4]
    / "scooby_finetune_pilot" / "ukb_train_fullcohort5088" / "checkpoints" / "scooby_epoch10_CONVERTED_pretrained"
)
DEFAULT_CARDINAL_UKB_EMBEDDING_PATH = str(
    Path(__file__).resolve().parents[4] / "scooby_finetune_pilot" / "ukb_train_fullcohort5088" / "embedding.pq"
)
CARDINAL_UKB_SCOOBY_CELL_EMB_DIM = 16  # matches build_embedding_from_atlas.py's N_COMPS / the training config
CARDINAL_UKB_SCOOBY_N_TRACKS = 2  # RNA-only (plus/minus strand), not multiome

_CARDINAL_EMBEDDING_CACHE: dict[str, pd.DataFrame] = {}


def _load_real_cardinal_embedding_table(embedding_path: str) -> pd.DataFrame | None:
    """Load and cache the real full-cohort UKB Scooby embedding table (embedding/obs_names/celltype_2 cols); returns None if not present."""
    if embedding_path in _CARDINAL_EMBEDDING_CACHE:
        return _CARDINAL_EMBEDDING_CACHE[embedding_path]
    if not Path(embedding_path).exists():
        return None
    df = pd.read_parquet(embedding_path)
    _CARDINAL_EMBEDDING_CACHE[embedding_path] = df
    return df


def _sample_real_cardinal_cell_embeddings(
    celltype: str, n_cells: int, embedding_path: str, seed: int
) -> tuple[np.ndarray, int] | None:
    """Sample n_cells real per-cell embeddings for celltype from the UKB Scooby embedding table; returns (embeddings, n_available_real_cells), or None if the table or celltype's real cells are missing."""
    df = _load_real_cardinal_embedding_table(embedding_path)
    if df is None:
        return None
    match = df[df["celltype_2"] == celltype]
    if not len(match):
        return None
    rng = np.random.default_rng(seed)
    chosen = rng.choice(len(match), size=n_cells, replace=len(match) < n_cells)
    vectors = np.stack(match.iloc[chosen]["embedding"].to_numpy()).astype(np.float32)
    return vectors, len(match)


CARDINAL_TO_ONEK1K_CELLTYPE = {
    "Monocyte_CD14": ("monocyte", True),
    "Monocyte_CD16": ("CD16+ monocyte", True),
    "T_CD8_CM": ("CD8+ TCM cell", True),
    "B_naive": ("B cell", False),
    "NK_CD16": ("NK cell", False),
    "T_CD4_naive": ("CD4+ T cell", False),
    "T_CD8_naive": ("CD8+ T cell", False),
    "T_CD4_Treg": ("Treg memory", False),
    "NK_CD56bright": ("CD56+ NK cell", True),
    "T_CD4_CM": ("CD4+ TCM cell", True),
    "T_CD4_EM": ("CD4+ TEM cell", True),
    "T_CD4_CTL": ("CD4+ CTL cell", True),
    "T_CD8_EM": ("CD8+ TEM cell", True),
    "T_CD8_EMRA": ("CD8+ TEM cell", False),  # no EMRA-specific category; nearest effector-memory match
    "T_MAIT": ("MAIT cell", True),
    "T_gd": ("gdT cell", True),
    "B_memory_IGHMlow": ("memory B cell", True),
    "B_memory_IGHMhigh": ("memory B cell", False),  # unswitched memory; OneK1K has no naive/switched split within memory B
    "B_CD5": ("B cell", False),  # no CD5+ B-cell category; nearest generic B-cell match
    "B_exhausted": ("memory B cell", False),  # no exhausted/atypical-memory category; nearest memory-B match
    "cDC2": ("dendritic cell", False),  # no cDC2-specific split
    "pDC": ("plasmacytoid dendritic cell", True),
}

DEFAULT_ONEK1K_EMBEDDING_DIR = (
    Path(__file__).resolve().parents[2] / "results" / "reference" / "onek1k_scooby_embedding"
)

_ONEK1K_EMBEDDING_CACHE: dict[str, tuple] = {}


def _load_onek1k_embedding_tables(embedding_dir: Path):
    """Load and cache the OneK1K per-cell embedding table and celltype->cellindex grouping; returns None if the files are missing."""
    key = str(embedding_dir)
    if key in _ONEK1K_EMBEDDING_CACHE:
        return _ONEK1K_EMBEDDING_CACHE[key]
    emb_path = embedding_dir / "embedding_no_val_genes.pq"
    ct_path = embedding_dir / "celltype_fixed.pq"
    if not (emb_path.exists() and ct_path.exists()):
        return None
    emb = pd.read_parquet(emb_path)
    ct = pd.read_parquet(ct_path)
    _ONEK1K_EMBEDDING_CACHE[key] = (emb, ct)
    return emb, ct


def _sample_cell_embeddings(
    cohort: str, celltype: str, cell_emb_dim: int, n_cells: int, embedding_dir: Path = DEFAULT_ONEK1K_EMBEDDING_DIR
) -> tuple[np.ndarray, str | None, bool | None]:
    """Sample n_cells embeddings for (cohort, celltype) for the OneK1K AUPRC replication check; returns real OneK1K embeddings when a mapping/table exists, else placeholder noise with a warning."""
    seed = stable_seed(f"{cohort}:{celltype}")
    rng = np.random.default_rng(seed)

    mapping = CARDINAL_TO_ONEK1K_CELLTYPE.get(celltype)
    tables = _load_onek1k_embedding_tables(embedding_dir) if mapping else None
    if mapping and tables is not None:
        onek1k_celltype, is_clean = mapping
        emb, ct = tables
        row = ct.loc[ct["celltype"] == onek1k_celltype]
        if len(row):
            cellindex = np.asarray(row.iloc[0]["cellindex"])
            chosen = rng.choice(cellindex, size=n_cells, replace=len(cellindex) < n_cells)
            vectors = np.stack(emb.iloc[chosen]["embedding"].to_numpy()).astype(np.float32)
            print(
                f"[scooby_variant_effects] {cohort}/{celltype}: sampled {n_cells} REAL OneK1K cell embeddings "
                f"from '{onek1k_celltype}' (n={len(cellindex):,} real cells available, "
                f"clean_match={is_clean}, dim={vectors.shape[1]})"
            )
            return vectors, onek1k_celltype, is_clean
        print(f"[scooby_variant_effects] WARNING: OneK1K celltype '{onek1k_celltype}' (mapped from {celltype}) not found in celltype_fixed.pq, falling back to placeholder noise")
    elif mapping and tables is None:
        print(f"[scooby_variant_effects] WARNING: real OneK1K embedding tables not found under {embedding_dir}, falling back to placeholder noise for {cohort}/{celltype}")
    else:
        print(f"[scooby_variant_effects] WARNING: no OneK1K celltype mapping defined for '{celltype}', falling back to placeholder noise")

    return rng.normal(size=(n_cells, cell_emb_dim)).astype(np.float32), None, None


def _warn_if_model_degenerate(wrapper, provider, cell_embs) -> bool:
    """Sanity check: runs one forward pass and warns (does not abort) if the model produces all-zero output."""
    window, _ = provider.get_window("chr12", 6536000, context=wrapper.SEQUENCE_LENGTH)  # GAPDH, near-universally expressed
    one_hot = wrapper._preprocess_sequence(window).to(wrapper.device)
    cell_emb_t = wrapper._prepare_cell_embeddings(cell_embs[: min(4, cell_embs.shape[0])]).to(wrapper.device)
    with torch.no_grad():
        conv_weights, conv_biases = wrapper.model.forward_cell_embs_only(cell_emb_t)
        raw = wrapper.model.forward_sequence_w_convs(one_hot, conv_weights, conv_biases)
    frac_nonzero = (raw.abs() > 0).float().mean().item()
    if frac_nonzero < 1e-6:
        print(
            "[scooby_variant_effects] *** WARNING: sanity check FAILED: this checkpoint produces "
            "BIT-EXACT-ZERO raw output (probed at GAPDH) for its own real cell embeddings. This is a "
            "KNOWN, UNRESOLVED issue (see _warn_if_model_degenerate docstring); effect scores from this "
            "run are almost certainly meaningless (garbage/zero), not a real signal. Proceeding anyway so "
            "output is still written for record-keeping, but treat all rows from this run as UNTRUSTED "
            "until this is root-caused/the checkpoint is retrained. ***"
        )
        return True
    return False


def score_variants(
    variants, embedder, wrapper, provider, track_meta, rna_track_idx, exon_intervals, gene, cell_embs, profile_dir, save_profiles, tag,
):
    """Score one DataFrame of variants with the loaded Scooby checkpoint, pseudobulked over `cell_embs`. `tag` is 'cs' or 'control'."""
    from embpy.tl.genomics.snp_utils import profile_variant_effect_score_l2

    records = []
    for _, row in variants.iterrows():
        chrom = f"chr{row['chrom']}" if not str(row["chrom"]).startswith("chr") else str(row["chrom"])
        pos = int(row["pos"])
        try:
            window, snp_offset = provider.get_window(chrom, pos, context=wrapper.SEQUENCE_LENGTH)
        except Exception as e:
            print(f"[scooby_variant_effects] {wrapper.model_name} {row['variant_id']} ({tag}): sequence fetch failed ({e}), skipping")
            continue
        window_start = pos - snp_offset

        resolved = resolve_snp_and_exon_bins(
            chrom=chrom,
            pos=pos,
            a0=row["a0"],
            a1=row["a1"],
            window=window,
            snp_offset=snp_offset,
            window_start=window_start,
            exon_intervals=exon_intervals,
            bin_size=wrapper.BIN_SIZE,
            profile_offset_bp=wrapper.profile_offset_bp,
            num_bins=wrapper.model.crop.target_length,
            context_window=wrapper.SEQUENCE_LENGTH,
            variant_id=row["variant_id"],
        )
        if resolved is None:
            print(f"[scooby_variant_effects] {row['variant_id']} ({tag}): skipped, see cellink log above for the reason")
            continue
        snp, bin_indices = resolved

        try:
            vep = embedder.predict_variant_effect(
                snp, chromosome_sequence=window, bin_indices=bin_indices,
                cell_embeddings=cell_embs, aggregate="pseudobulk", undo_squashed_scale=True,
            )
        except Exception as e:
            msg = str(e)
            if "CUDA error" in msg or "device-side assert" in msg:
                # a CUDA assert permanently corrupts this process's context; fail loudly rather than silently scoring garbage
                raise RuntimeError(
                    f"CUDA context poisoned while scoring {row['variant_id']} ({tag}) with "
                    f"{wrapper.model_name}: {msg}"
                ) from e
            print(f"[scooby_variant_effects] {wrapper.model_name} {row['variant_id']} ({tag}): Scooby prediction failed ({e}), skipping")
            continue

        rna_scores = vep.effect_scores[0][rna_track_idx]
        max_abs_l2fc = float(np.max(np.abs(rna_scores)))
        mean_abs_l2fc = float(np.mean(np.abs(rna_scores)))
        order = np.argsort(-np.abs(rna_scores))
        top_tracks = [track_meta.iloc[rna_track_idx[i]]["identifier"] for i in order]
        top_l2fc = [float(rna_scores[i]) for i in order]
        top_track_local_idx = rna_track_idx[int(order[0])]

        # convention: TraitGym-style l2 score (L2 norm of per-bin log2FC, not summed first).
        rna_scores_l2 = profile_variant_effect_score_l2(
            vep.ref_profile[rna_track_idx], vep.alt_profiles[0][rna_track_idx], bin_indices=bin_indices,
        )
        max_l2norm = float(np.max(rna_scores_l2))
        mean_l2norm = float(np.mean(rna_scores_l2))
        order_l2 = np.argsort(-rna_scores_l2)
        top_tracks_l2norm = [track_meta.iloc[rna_track_idx[i]]["identifier"] for i in order_l2]
        top_l2norm_vals = [float(rna_scores_l2[i]) for i in order_l2]
        top_track_l2_local_idx = rna_track_idx[int(order_l2[0])]

        if save_profiles:
            lo, hi = max(0, bin_indices.min() - 20), min(vep.ref_profile.shape[1], bin_indices.max() + 20)
            save_kwargs = dict(
                bin_offset=lo,
                exon_bins=bin_indices - lo,
                # keys downstream readers expect
                ref_profile=vep.ref_profile[top_track_local_idx, lo:hi],
                alt_profile=vep.alt_profiles[0][top_track_local_idx, lo:hi],
                track_name=track_meta.iloc[top_track_local_idx]["identifier"],
            )
            if top_track_l2_local_idx != top_track_local_idx:
                save_kwargs.update(
                    ref_profile_l2=vep.ref_profile[top_track_l2_local_idx, lo:hi],
                    alt_profile_l2=vep.alt_profiles[0][top_track_l2_local_idx, lo:hi],
                    track_name_l2=track_meta.iloc[top_track_l2_local_idx]["identifier"],
                )
            # gene must be in the filename, or variants shared across genes (e.g. XCL1/XCL2) would overwrite each other.
            np.savez(profile_dir / f"{tag}__{gene}__{wrapper.model_name.replace('/', '_')}__{row['variant_id']}.npz", **save_kwargs)

        records.append(
            {
                "model": wrapper.model_name,
                "gene": gene,
                "variant_id": row["variant_id"],
                "pip": row["pip"],
                "is_control": tag == "control",
                "n_exon_bins": len(bin_indices),
                "n_pseudobulk_cells": cell_embs.shape[0],
                "max_abs_l2fc": max_abs_l2fc,
                "mean_abs_l2fc": mean_abs_l2fc,
                "top_tracks": ";".join(top_tracks),
                "top_l2fc": ";".join(f"{v:.5f}" for v in top_l2fc),
                "max_l2norm": max_l2norm,
                "mean_l2norm": mean_l2norm,
                "top_tracks_l2norm": ";".join(top_tracks_l2norm),
                "top_l2norm_vals": ";".join(f"{v:.5f}" for v in top_l2norm_vals),
                "l2norm_picks_different_track": top_track_l2_local_idx != top_track_local_idx,
            }
        )
        pip_str = f"{row['pip']:.4f}" if pd.notna(row["pip"]) else "NA"
        print(f"[scooby_variant_effects] {wrapper.model_name} {row['variant_id']} ({tag}, PIP={pip_str}): "
              f"max|l2fc|(sum)={max_abs_l2fc:.5f} (top track={top_tracks[0]}), "
              f"max_l2norm={max_l2norm:.5f} (top track={top_tracks_l2norm[0]})")
    return records


def _process_one_cs(
    cohort, celltype, gene, cs_id, args, results_root,
    wrapper, embedder, provider, track_meta, rna_track_idx,
    cell_embs_cache, exon_cache, using_cardinal_checkpoint,
    out_results_root=None,
):
    """Score one credible set with an already-loaded model (exon/embedding caches reused); out_results_root, if given, redirects only the output path so reads always use results_root and non-production-checkpoint output never overwrites production scores."""
    out_dir = results_dir("finemap", cohort, celltype, results_root=out_results_root or results_root)
    out_path = out_dir / f"scooby_variant_effects_{gene}_cs{cs_id}.csv"
    controls_path = out_dir / f"scooby_controls_{gene}.csv"
    if out_path.exists() and not args.overwrite:
        print(f"[scooby_variant_effects] {out_path} exists; use --overwrite to redo. Skipping.")
        return
    profile_dir = out_dir / "_scooby_profiles"
    profile_dir.mkdir(parents=True, exist_ok=True)

    variants = load_credible_set_variants(results_root, cohort, celltype, gene, cs_id).head(args.n_variants)
    if gene not in exon_cache:
        exon_cache[gene] = fetch_gene_exons(gene, results_root)
    exon_intervals = exon_cache[gene]

    need_controls = args.n_controls > 0 and (args.overwrite or not controls_path.exists())
    controls = pd.DataFrame()
    if need_controls:
        all_cs_variants = pd.read_parquet(Path(results_root) / "finemap" / cohort / celltype / "susie_credible_sets.parquet")
        exclude_ids = set(all_cs_variants.loc[all_cs_variants["phenotype_id"] == gene, "variant_id"])
        controls = sample_control_variants(results_root, cohort, celltype, gene, exclude_ids, args.n_controls, seed=stable_seed(gene), exon_intervals=exon_intervals)
        print(f"[scooby_variant_effects] sampled {len(controls)} control SNPs for {gene} (cached -> {controls_path})")
    elif controls_path.exists():
        print(f"[scooby_variant_effects] {controls_path} already exists; not re-scoring controls for this gene")

    print(f"[scooby_variant_effects] {gene} cs{cs_id}: {len(variants)} candidate SNPs, {len(controls)} new control SNPs, {len(exon_intervals)} exon intervals")

    ck = (cohort, celltype)
    if ck not in cell_embs_cache:
        if not using_cardinal_checkpoint:
            raise RuntimeError(
                f"{cohort}/{celltype}: not using the real Cardinal UKB checkpoint, so no real cell "
                f"embedding source is available. Refusing to score with meaningless placeholder noise."
            )
        real_result = _sample_real_cardinal_cell_embeddings(
            celltype, args.n_pseudobulk_cells, args.cardinal_embedding_path,
            seed=stable_seed(f"{cohort}:{celltype}"),
        )
        if real_result is None:
            raise RuntimeError(
                f"{cohort}/{celltype}: no real Cardinal UKB cell embeddings found in "
                f"{args.cardinal_embedding_path}. Refusing to score with meaningless placeholder noise."
            )
        cell_embs, n_real_available = real_result
        print(
            f"[scooby_variant_effects] pseudobulking over {cell_embs.shape[0]} REAL Cardinal UKB "
            f"'{celltype}' cell embeddings (n={n_real_available:,} real cells available in "
            f"{args.cardinal_embedding_path})"
        )
        checkpoint_is_degenerate = _warn_if_model_degenerate(wrapper, provider, cell_embs)
        cell_embs_cache[ck] = (cell_embs, checkpoint_is_degenerate)
    cell_embs, checkpoint_is_degenerate = cell_embs_cache[ck]

    cs_records = score_variants(variants, embedder, wrapper, provider, track_meta, rna_track_idx, exon_intervals, gene, cell_embs, profile_dir, args.save_profiles, tag="cs")
    control_records = []
    if len(controls):
        control_records = score_variants(controls, embedder, wrapper, provider, track_meta, rna_track_idx, exon_intervals, gene, cell_embs, profile_dir, args.save_profiles, tag="control")

    for rec in (*cs_records, *control_records):
        rec["checkpoint_sanity_check_degenerate"] = checkpoint_is_degenerate

    if control_records:
        ctrl_out = pd.DataFrame(control_records)
        ctrl_out["cohort"], ctrl_out["celltype"] = cohort, celltype
        tmp = controls_path.with_suffix(".tmp.csv")
        ctrl_out.to_csv(tmp, index=False)
        tmp.replace(controls_path)
        print(f"[scooby_variant_effects] wrote {len(ctrl_out)} control rows -> {controls_path}")

    if not cs_records:
        print("[scooby_variant_effects] no credible-set variants successfully scored; nothing to save for this cs_id.")
        return

    out = pd.DataFrame(cs_records).sort_values("max_abs_l2fc", ascending=False)
    out["cs_id"] = cs_id
    out["cohort"] = cohort
    out["celltype"] = celltype
    out.to_csv(out_path, index=False)

    from scipy.stats import spearmanr

    print(f"\n[scooby_variant_effects] DONE: {len(out)} (model, variant) rows -> {out_path}")
    if len(out) > 2:
        rho, p = spearmanr(out["pip"], out["max_abs_l2fc"])
        print(f"[scooby_variant_effects] {gene} cs{cs_id}: Spearman(PIP, effect) = {rho:.3f}, P={p:.3f} (n={len(out)}); top variant: {out.iloc[0]['variant_id']}")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cohort", required=True)
    parser.add_argument("--celltype", default=None, help="Required unless --batch-csv is given")
    parser.add_argument("--gene", default=None, help="Ensembl gene ID (the SuSiE phenotype_id); required unless --batch-csv is given")
    parser.add_argument("--cs-id", default=None, help="SuSiE credible set ID within this gene; required unless --batch-csv is given")
    parser.add_argument(
        "--batch-csv", default=None,
        help=(
            "Path to a CSV with columns celltype,gene,cs_id: score every row in one GPU job "
            "(one model load + one set of embedding-table loads shared across the whole batch), "
            "instead of the one-CS-per-bsub-job default. --cohort still applies to every row. "
            "Rows are processed independently and a failure on one row (e.g. the known 'no exon "
            "bins in window' structural failure) does not abort the rest of the batch."
        ),
    )
    parser.add_argument("--n-variants", type=int, default=200, help="Top-N credible-set variants by PIP to score")
    parser.add_argument("--n-controls", type=int, default=8, help="Matched control SNPs to sample per gene (cached across that gene's credible sets)")
    parser.add_argument(
        "--scooby-model", default=None,
        help=(
            "HF repo id or local path for the Scooby checkpoint. Default (None): the real Cardinal "
            f"full-cohort UKB fine-tune ({DEFAULT_CARDINAL_UKB_SCOOBY_CHECKPOINT}) when --cohort ukb "
            "(trained only on UKB, no equivalent G&H checkpoint exists), else 'lauradmartens/onek1k-scooby' "
            "(the published OneK1K substitute)."
        ),
    )
    parser.add_argument(
        "--cardinal-embedding-path", default=DEFAULT_CARDINAL_UKB_EMBEDDING_PATH,
        help="Real full-cohort UKB Scooby embedding.pq (celltype_2-labeled), used when the real Cardinal checkpoint is selected.",
    )
    parser.add_argument(
        "--n-pseudobulk-cells", type=int, default=20,
        help=(
            "Number of cells pseudobulked per variant. Real embedding source, in priority order: (1) real "
            "Cardinal per-cell embeddings for this exact celltype (when using the real Cardinal checkpoint), "
            "(2) synthetic placeholder noise as a last resort."
        ),
    )
    parser.add_argument("--fasta-file", default=DEFAULT_FASTA, help="Local indexed GRCh38 FASTA; falls back to Ensembl REST if unset/missing")
    parser.add_argument("--save-profiles", action="store_true", default=True)
    parser.add_argument("--no-save-profiles", action="store_true",
                         help="Skip writing per-variant profile files entirely -- see the matching "
                              "flag in borzoi_variant_effects.py for why this exists.")
    parser.add_argument("--data-root", default=str(DEFAULT_DATA_ROOT))
    parser.add_argument("--config", default=str(DEFAULT_CONFIG_PATH))
    parser.add_argument("--overwrite", action="store_true")
    parser.add_argument(
        "--out-results-root", default=None,
        help="Redirect only the output path here (reads still come from the real results root under "
             "--data-root's parent). Use this when scoring with a non-production checkpoint so its "
             "output can never land on top of the real, current-model scores.",
    )
    parser.add_argument(
        "--cardinal-architecture", action="store_true",
        help="Force the real-Cardinal-checkpoint architecture kwargs (cell_emb_dim/n_tracks/no Borzoi-emb "
             "transform) even though --scooby-model isn't the exact default path. Use this for scoring a "
             "different (e.g. newer) checkpoint from the same Cardinal training family.",
    )
    args = parser.parse_args()
    if args.no_save_profiles:
        args.save_profiles = False

    if args.batch_csv:
        batch = pd.read_csv(args.batch_csv, dtype={"cs_id": str})
        rows = list(batch[["celltype", "gene", "cs_id"]].itertuples(index=False, name=None))
        if not rows:
            print(f"[scooby_variant_effects] {args.batch_csv} has 0 rows; nothing to do.")
            return 0
        print(f"[scooby_variant_effects] batch mode: {len(rows)} credible sets from {args.batch_csv}, cohort={args.cohort}")
    else:
        if not (args.celltype and args.gene and args.cs_id):
            parser.error("--celltype/--gene/--cs-id are required unless --batch-csv is given")
        rows = [(args.celltype, args.gene, args.cs_id)]

    # ukb_european shares the UKB Cardinal checkpoint; gh_pakistani/gh_bangladeshi have none and fall through to OneK1K.
    using_cardinal_checkpoint = False
    is_ukb_family = args.cohort in ("ukb", "ukb_european")
    if args.scooby_model is None:
        if is_ukb_family and Path(DEFAULT_CARDINAL_UKB_SCOOBY_CHECKPOINT).exists():
            args.scooby_model = DEFAULT_CARDINAL_UKB_SCOOBY_CHECKPOINT
            using_cardinal_checkpoint = True
        else:
            if is_ukb_family:
                print(
                    f"[scooby_variant_effects] WARNING: real Cardinal UKB checkpoint not found at "
                    f"{DEFAULT_CARDINAL_UKB_SCOOBY_CHECKPOINT}; falling back to the published OneK1K substitute"
                )
            args.scooby_model = "lauradmartens/onek1k-scooby"
    elif args.scooby_model == DEFAULT_CARDINAL_UKB_SCOOBY_CHECKPOINT or args.cardinal_architecture:
        using_cardinal_checkpoint = True
    print(
        f"[scooby_variant_effects] using {'the REAL Cardinal UKB full-cohort fine-tune' if using_cardinal_checkpoint else 'checkpoint'} "
        f"'{args.scooby_model}'"
    )

    results_root = str(Path(args.data_root).parent / "results")
    print(f"[scooby_variant_effects] model={args.scooby_model}, {len(rows)} credible set(s) to score")

    from embpy.models.scooby_models import ScoobyWrapper
    from embpy.tl.genomics import SNPEmbedder, SequenceProvider

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"[scooby_variant_effects] device={device}")

    fasta_kwargs = {}
    if args.fasta_file and Path(args.fasta_file).exists():
        fasta_kwargs["fasta_file"] = args.fasta_file
        print(f"[scooby_variant_effects] using local reference: {args.fasta_file}")
    else:
        print("[scooby_variant_effects] local fasta not found, falling back to Ensembl REST API")
    provider = SequenceProvider(**fasta_kwargs)

    scooby_kwargs = {}
    if using_cardinal_checkpoint:
        scooby_kwargs = {
            "cell_emb_dim": CARDINAL_UKB_SCOOBY_CELL_EMB_DIM,
            "n_tracks": CARDINAL_UKB_SCOOBY_N_TRACKS,
            "use_transform_borzoi_emb": False,
        }
    wrapper = ScoobyWrapper(args.scooby_model, **scooby_kwargs)
    wrapper.load(device)
    print(f"[scooby_variant_effects] loaded {wrapper.model_name} | cell_emb_dim={wrapper.cell_emb_dim} | n_tracks={wrapper.n_tracks} | tracks={wrapper.TRACK_NAMES} | bin size = {wrapper.BIN_SIZE} bp | seq len = {wrapper.SEQUENCE_LENGTH}")

    embedder = SNPEmbedder(wrapper, pooling_strategy="mean")
    track_meta = wrapper.get_track_metadata()
    rna_track_idx = track_meta.index[track_meta["identifier"].str.startswith("RNA:")].tolist()

    cell_embs_cache: dict[tuple[str, str], tuple] = {}
    exon_cache: dict[str, object] = {}
    n_ok, n_failed = 0, 0
    for i, (celltype, gene, cs_id) in enumerate(rows):
        try:
            _process_one_cs(
                args.cohort, celltype, gene, cs_id, args, results_root,
                wrapper, embedder, provider, track_meta, rna_track_idx,
                cell_embs_cache, exon_cache, using_cardinal_checkpoint,
                out_results_root=args.out_results_root,
            )
            n_ok += 1
        except Exception as e:
            n_failed += 1
            print(f"[scooby_variant_effects] FAILED {args.cohort}/{celltype}/{gene}/cs{cs_id}: {e!r}; continuing with next row in batch")
            msg = str(e)
            is_quota_exceeded = "Disk quota exceeded" in msg or (isinstance(e, OSError) and getattr(e, "errno", None) == 122)
            if ("CUDA context poisoned" in msg or is_quota_exceeded) and args.batch_csv:
                # every remaining row would fail identically regardless of content; stop and write leftovers for a fresh-process retry
                leftover = pd.DataFrame(rows[i:], columns=["celltype", "gene", "cs_id"])
                leftover_path = Path(args.batch_csv).with_suffix(".leftover.csv")
                leftover.to_csv(leftover_path, index=False)
                reason = "storage quota exceeded" if is_quota_exceeded else "CUDA context poisoned"
                print(f"[scooby_variant_effects] {reason} -- stopping batch early. "
                      f"{len(leftover)} not-yet-scored row(s) written to {leftover_path} for retry "
                      f"in a fresh process.")
                break

    # consolidate before any GPU cleanup, since a stale CUDA error can surface on the next CUDA API call
    if args.batch_csv:
        from borzoi_variant_effects import _consolidate_batch_output

        _consolidate_batch_output(
            args.cohort, rows, args.out_results_root or results_root,
            "scooby_variant_effects", "scooby_controls", Path(args.batch_csv).stem,
        )

    print(f"[scooby_variant_effects] batch done: {n_ok} succeeded, {n_failed} failed, out of {len(rows)} credible sets")

    try:
        del wrapper
        if device.type == "cuda":
            torch.cuda.empty_cache()
    except Exception as e:
        print(f"[scooby_variant_effects] (harmless) GPU cleanup at process exit failed: {e!r}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
