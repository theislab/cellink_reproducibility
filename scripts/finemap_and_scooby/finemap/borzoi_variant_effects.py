#!/usr/bin/env python
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import requests
import torch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "common"))
from cohort_config import DEFAULT_CONFIG_PATH, DEFAULT_DATA_ROOT, eqtl_cohort_dir, results_dir  # noqa: E402

DEFAULT_FASTA = "/lustre/scratch124/humgen/projects_v2/cardinal_analysis/analysis/la17/cellink_analysis/qtl_section/results/reference/GRCh38_ensembl110_primary_assembly.fa"


def _resolve_snp_and_exon_bins_fallback(
    *, chrom, pos, a0, a1, window, snp_offset, window_start, exon_intervals,
    bin_size, profile_offset_bp, num_bins, context_window, strand="+", variant_id=None,
):
    """Fallback for cellink.tl.external.resolve_snp_and_exon_bins, used when cellink isn't importable (e.g. embpy_venv)."""
    import logging

    from embpy.tl.genomics import SNPContext, genomic_to_bin_indices

    logger = logging.getLogger(__name__)
    label = variant_id or f"{chrom}:{pos}"
    # snp_offset is 1-based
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


def fetch_gene_exons(gene: str, results_root: str, overwrite: bool = False) -> list[tuple[int, int]]:
    """Union of exon intervals (GRCh38, all transcripts) for one Ensembl gene ID; fetched via Ensembl REST and cached to disk."""
    cache_path = Path(results_root) / "finemap" / "_gene_exons" / f"{gene}.csv"
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    if cache_path.exists() and not overwrite:
        df = pd.read_csv(cache_path)
        return list(zip(df["start"], df["end"]))

    r = requests.get(
        f"https://rest.ensembl.org/overlap/id/{gene}?feature=exon;content-type=application/json", timeout=60
    )
    r.raise_for_status()
    exons = r.json()
    if not exons:
        raise ValueError(f"No exons returned by Ensembl REST for {gene}; check the gene ID is a valid Ensembl ID.")
    pairs = sorted(set((e["start"], e["end"]) for e in exons))
    pd.DataFrame(pairs, columns=["start", "end"]).to_csv(cache_path, index=False)
    return pairs


def load_credible_set_variants(results_root: str, cohort: str, celltype: str, gene: str, cs_id: str) -> pd.DataFrame:
    susie_path = Path(results_root) / "finemap" / cohort / celltype / "susie_credible_sets.parquet"
    if not susie_path.exists():
        raise FileNotFoundError(f"{susie_path} not found; run run_susie_finemap.py --cohort {cohort} --celltype {celltype} first.")
    susie = pd.read_parquet(susie_path)
    sub = susie[(susie["phenotype_id"] == gene) & (susie["cs_id"].astype(str) == str(cs_id))].copy()
    if sub.empty:
        raise ValueError(f"No credible set found for gene={gene!r} cs_id={cs_id!r} in {susie_path}")
    sub[["chrom", "pos", "a0", "a1"]] = sub["variant_id"].str.split(":", expand=True)
    sub = sub[(sub["a0"].str.len() == 1) & (sub["a1"].str.len() == 1)]  # true SNVs only, matching predict_variant_effect's single-base assumption
    sub["pos"] = sub["pos"].astype(int)
    return sub.sort_values("pip", ascending=False)


def sample_control_variants(
    results_root: str, cohort: str, celltype: str, gene: str, exclude_variant_ids: set[str], n_controls: int, seed: int,
    exon_intervals: list[tuple[int, int]] | None = None, safe_margin_bp: int = 100_000,
) -> pd.DataFrame:
    """Sample n_controls common SNPs from this gene's tensorqtl cis-window absent from its SuSiE credible sets, stratified into 3 distance-to-gene-body bins; if exon_intervals given, restrict to within safe_margin_bp of the exon boundaries."""
    tqtl_path = Path(results_root) / "eqtl" / eqtl_cohort_dir(cohort) / celltype / "tensorqtl.parquet"
    import pyarrow.parquet as pq

    # gh_combined's tensorqtl.parquet has no "maf" column (already MAF-filtered upstream)
    has_maf = "maf" in pq.read_schema(tqtl_path).names
    cols = ["gene", "variant_id", "maf"] if has_maf else ["gene", "variant_id"]
    tbl = pq.read_table(tqtl_path, columns=cols, filters=[("gene", "=", gene)]).to_pandas()
    tbl[["chrom", "pos", "a0", "a1"]] = tbl["variant_id"].str.split(":", expand=True)
    tbl = tbl[(tbl["a0"].str.len() == 1) & (tbl["a1"].str.len() == 1)]
    tbl["pos"] = tbl["pos"].astype(int)
    tbl = tbl[~tbl["variant_id"].isin(exclude_variant_ids)]
    if has_maf:
        tbl = tbl[tbl["maf"] >= 0.01]  # common variants only, matching the credible-set population
    if exon_intervals:
        gene_lo = min(s for s, _ in exon_intervals) - safe_margin_bp
        gene_hi = max(e for _, e in exon_intervals) + safe_margin_bp
        tbl = tbl[(tbl["pos"] >= gene_lo) & (tbl["pos"] <= gene_hi)]
    if tbl.empty:
        return tbl.assign(pip=np.nan)

    tbl["dist_bin"] = pd.qcut(tbl["pos"], q=min(3, tbl["pos"].nunique()), labels=False, duplicates="drop")
    rng = np.random.default_rng(seed)
    per_bin = max(1, n_controls // tbl["dist_bin"].nunique())
    picked = (
        tbl.groupby("dist_bin", group_keys=False)
        .apply(lambda g: g.sample(n=min(per_bin, len(g)), random_state=rng.integers(0, 2**32 - 1)))
    )
    if len(picked) < n_controls:
        remaining = tbl.drop(picked.index)
        extra = remaining.sample(n=min(n_controls - len(picked), len(remaining)), random_state=rng.integers(0, 2**32 - 1))
        picked = pd.concat([picked, extra])
    picked = picked.head(n_controls).copy()
    picked["pip"] = np.nan  # controls have no SuSiE PIP by construction
    return picked


def score_variants(variants, embedder, wrapper, provider, track_meta, rna_track_idx, exon_intervals, gene, profile_dir, save_profiles, tag):
    """Score one variants DataFrame (CS members or controls) against one loaded Borzoi model; tag ('cs'/'control') only labels logs/output filenames."""
    records = []
    for _, row in variants.iterrows():
        chrom = f"chr{row['chrom']}" if not str(row["chrom"]).startswith("chr") else str(row["chrom"])
        pos = int(row["pos"])
        try:
            window, snp_offset = provider.get_window(chrom, pos, context=wrapper.SEQUENCE_LENGTH)
        except Exception as e:
            print(f"[borzoi_variant_effects] {wrapper.model_name} {row['variant_id']} ({tag}): sequence fetch failed ({e}), skipping")
            continue
        window_start = pos - snp_offset

        # ref/alt orientation and bin-index clipping happen inside resolve_snp_and_exon_bins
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
            print(f"[borzoi_variant_effects] {row['variant_id']} ({tag}): skipped, see cellink log above for the reason")
            continue
        snp, bin_indices = resolved

        try:
            vep = embedder.predict_variant_effect(snp, chromosome_sequence=window, bin_indices=bin_indices, undo_squashed_scale=True)
        except Exception as e:
            msg = str(e)
            if "CUDA error" in msg or "device-side assert" in msg:
                # a CUDA assert permanently corrupts this process's context; fail loudly rather than silently scoring garbage
                raise RuntimeError(
                    f"CUDA context poisoned while scoring {row['variant_id']} ({tag}) with "
                    f"{wrapper.model_name}: {msg}"
                ) from e
            print(f"[borzoi_variant_effects] {wrapper.model_name} {row['variant_id']} ({tag}): Borzoi prediction failed ({e}), skipping")
            continue

        rna_scores = vep.effect_scores[0][rna_track_idx]
        max_abs_rna_l2fc = float(np.max(np.abs(rna_scores)))
        mean_abs_rna_l2fc = float(np.mean(np.abs(rna_scores)))
        order = np.argsort(-np.abs(rna_scores))[:5]
        top5_desc = [track_meta.iloc[rna_track_idx[i]]["description"] for i in order]
        top5_l2fc = [float(rna_scores[i]) for i in order]
        top_rna_track_local_idx = rna_track_idx[int(order[0])]

        if save_profiles:
            lo, hi = max(0, bin_indices.min() - 20), min(vep.ref_profile.shape[1], bin_indices.max() + 20)
            np.savez(
                profile_dir / f"{tag}__{wrapper.model_name.replace('/', '_')}__{row['variant_id']}.npz",
                ref_profile=vep.ref_profile[top_rna_track_local_idx, lo:hi],
                alt_profile=vep.alt_profiles[0][top_rna_track_local_idx, lo:hi],
                bin_offset=lo,
                exon_bins=bin_indices - lo,
                track_name=track_meta.iloc[top_rna_track_local_idx]["description"],
            )

        records.append(
            {
                "model": wrapper.model_name,
                "gene": gene,
                "variant_id": row["variant_id"],
                "pip": row["pip"],
                "is_control": tag == "control",
                "n_exon_bins": len(bin_indices),
                "max_abs_rna_l2fc": max_abs_rna_l2fc,
                "mean_abs_rna_l2fc": mean_abs_rna_l2fc,
                "top5_rna_tracks": ";".join(top5_desc),
                "top5_rna_l2fc": ";".join(f"{v:.5f}" for v in top5_l2fc),
            }
        )
        pip_str = f"{row['pip']:.4f}" if pd.notna(row["pip"]) else "NA"
        print(f"[borzoi_variant_effects] {wrapper.model_name} {row['variant_id']} ({tag}, PIP={pip_str}): max|RNA l2fc|={max_abs_rna_l2fc:.4f}, top track={top5_desc[0]}")
    return records


def _score_one_cs(
    *, cohort, celltype, gene, cs_id, n_variants, n_controls, results_root, out_results_root,
    model_names, wrappers_by_name, provider, save_profiles, overwrite,
):
    """One (cohort,celltype,gene,cs_id)'s worth of the original single-CS main() body, factored
    out so batch mode can call it per row while reusing already-loaded model wrappers."""
    out_dir = results_dir("finemap", cohort, celltype, results_root=out_results_root)
    out_path = out_dir / f"borzoi_variant_effects_{gene}_cs{cs_id}.csv"
    controls_path = out_dir / f"borzoi_controls_{gene}.csv"
    if out_path.exists() and not overwrite:
        print(f"[borzoi_variant_effects] {out_path} exists; use --overwrite to redo. Skipping.")
        return

    variants = load_credible_set_variants(results_root, cohort, celltype, gene, cs_id).head(n_variants)
    exon_intervals = fetch_gene_exons(gene, results_root)

    need_controls = n_controls > 0 and (overwrite or not controls_path.exists())
    controls = pd.DataFrame()
    if need_controls:
        all_cs_variants = pd.read_parquet(Path(results_root) / "finemap" / cohort / celltype / "susie_credible_sets.parquet")
        exclude_ids = set(all_cs_variants.loc[all_cs_variants["phenotype_id"] == gene, "variant_id"])
        controls = sample_control_variants(results_root, cohort, celltype, gene, exclude_ids, n_controls, seed=hash(gene) % (2**32), exon_intervals=exon_intervals)
        print(f"[borzoi_variant_effects] sampled {len(controls)} control SNPs for {gene} (cached -> {controls_path})")
    elif controls_path.exists():
        print(f"[borzoi_variant_effects] {controls_path} already exists; not re-scoring controls for this gene")

    print(f"[borzoi_variant_effects] {gene} cs{cs_id}: {len(variants)} candidate SNPs, {len(controls)} new control SNPs, {len(exon_intervals)} exon intervals, {len(model_names)} model(s): {model_names}")

    profile_dir = out_dir / "_borzoi_profiles"
    profile_dir.mkdir(parents=True, exist_ok=True)

    cs_records, control_records = [], []
    for model_name in model_names:
        wrapper, track_meta, rna_track_idx, embedder = wrappers_by_name[model_name]
        cs_records += score_variants(variants, embedder, wrapper, provider, track_meta, rna_track_idx, exon_intervals, gene, profile_dir, save_profiles, tag="cs")
        if len(controls):
            control_records += score_variants(controls, embedder, wrapper, provider, track_meta, rna_track_idx, exon_intervals, gene, profile_dir, save_profiles, tag="control")

    if control_records:
        ctrl_out = pd.DataFrame(control_records)
        ctrl_out["cohort"], ctrl_out["celltype"] = cohort, celltype
        tmp = controls_path.with_suffix(".tmp.csv")
        ctrl_out.to_csv(tmp, index=False)
        tmp.replace(controls_path)
        print(f"[borzoi_variant_effects] wrote {len(ctrl_out)} control rows -> {controls_path}")

    if not cs_records:
        print(f"[borzoi_variant_effects] {gene} cs{cs_id}: no credible-set variants successfully scored; nothing to save.")
        return

    out = pd.DataFrame(cs_records).sort_values(["model", "max_abs_rna_l2fc"], ascending=[True, False])
    out["cs_id"] = cs_id
    out["cohort"] = cohort
    out["celltype"] = celltype
    out.to_csv(out_path, index=False)
    print(f"[borzoi_variant_effects] {gene} cs{cs_id}: DONE, {len(out)} (model, variant) rows -> {out_path}")

    from scipy.stats import spearmanr

    for model_name, g in out.groupby("model"):
        if len(g) > 2:
            rho, p = spearmanr(g["pip"], g["max_abs_rna_l2fc"])
            print(f"[borzoi_variant_effects] {model_name}: Spearman(PIP, effect) = {rho:.3f}, P={p:.3f} (n={len(g)}); top variant: {g.sort_values('max_abs_rna_l2fc', ascending=False).iloc[0]['variant_id']}")

    top_per_model = out.sort_values("max_abs_rna_l2fc", ascending=False).groupby("model").head(1)
    n_models_agreeing = top_per_model["variant_id"].nunique()
    print(f"[borzoi_variant_effects] {gene} cs{cs_id}: cross-model agreement: {len(model_names)} models tested, "
          f"{n_models_agreeing} distinct top-variant call(s) ({'CONSISTENT' if n_models_agreeing == 1 else 'INCONSISTENT: treat as noisier evidence'})")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cohort", required=True)
    parser.add_argument("--celltype", default=None, help="Required unless --batch-csv is given")
    parser.add_argument("--gene", default=None, help="Ensembl gene ID (the SuSiE phenotype_id); required unless --batch-csv is given")
    parser.add_argument("--cs-id", default=None, help="SuSiE credible set ID within this gene; required unless --batch-csv is given")
    parser.add_argument(
        "--batch-csv", default=None,
        help=(
            "Path to a CSV with columns celltype,gene,cs_id: score every row in one job (one set of "
            "Borzoi model loads shared across the whole batch), instead of the one-CS-per-job default. "
            "--cohort still applies to every row. A failure on one row does not abort the rest of the batch."
        ),
    )
    parser.add_argument("--n-variants", type=int, default=200, help="Top-N credible-set variants by PIP to score (200 effectively means 'all' given observed credible set sizes)")
    parser.add_argument("--n-controls", type=int, default=8, help="Matched control SNPs to sample per gene (cached across that gene's credible sets)")
    parser.add_argument(
        "--borzoi-models",
        default="johahi/borzoi-replicate-0,johahi/borzoi-replicate-1",
        help="Comma-separated HF repo IDs; independently-trained replicate folds so a real effect should replicate across them",
    )
    parser.add_argument("--fasta-file", default=DEFAULT_FASTA, help="Local indexed GRCh38 FASTA; falls back to Ensembl REST if unset/missing")
    parser.add_argument("--save-profiles", action="store_true", default=True)
    parser.add_argument("--no-save-profiles", action="store_true",
                         help="Skip writing per-variant _borzoi_profiles/*.npz files entirely. These "
                              "are diagnostic-only (not read by any aggregator); at genome-wide scale "
                              "they can exhaust a shared filesystem's file-count quota well before its "
                              "space quota (confirmed: this flag's absence was the single largest "
                              "contributor to a real 'cardinal_analysis' group inode-quota exhaustion "
                              "during the genome-wide fine-mapping expansion rescore).")
    parser.add_argument("--data-root", default=str(DEFAULT_DATA_ROOT))
    parser.add_argument("--config", default=str(DEFAULT_CONFIG_PATH))
    parser.add_argument("--overwrite", action="store_true")
    parser.add_argument(
        "--out-results-root", default=None,
        help="Redirect only the output path here (reads still come from the results root under "
             "--data-root's parent). Use this when scoring a different fine-mapping population so its "
             "output can never land on top of the original.",
    )
    args = parser.parse_args()
    if args.no_save_profiles:
        args.save_profiles = False

    results_root = str(Path(args.data_root).parent / "results")
    out_results_root = args.out_results_root or results_root

    if args.batch_csv:
        batch = pd.read_csv(args.batch_csv, dtype={"cs_id": str})
        rows = list(batch[["celltype", "gene", "cs_id"]].itertuples(index=False, name=None))
        if not rows:
            print(f"[borzoi_variant_effects] {args.batch_csv} has 0 rows; nothing to do.")
            return 0
        print(f"[borzoi_variant_effects] batch mode: {len(rows)} credible sets from {args.batch_csv}, cohort={args.cohort}")
    else:
        if not (args.celltype and args.gene and args.cs_id):
            parser.error("--celltype/--gene/--cs-id are required unless --batch-csv is given")
        rows = [(args.celltype, args.gene, args.cs_id)]

    model_names = [m.strip() for m in args.borzoi_models.split(",")]
    print(f"[borzoi_variant_effects] {len(rows)} credible set(s) to score with model(s): {model_names}")

    from embpy.models.dna_models import BorzoiWrapper
    from embpy.tl.genomics import SNPEmbedder, SequenceProvider

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"[borzoi_variant_effects] device={device}")

    fasta_kwargs = {}
    if args.fasta_file and Path(args.fasta_file).exists():
        fasta_kwargs["fasta_file"] = args.fasta_file
        print(f"[borzoi_variant_effects] using local reference: {args.fasta_file}")
    else:
        print("[borzoi_variant_effects] local fasta not found, falling back to Ensembl REST API")
    provider = SequenceProvider(**fasta_kwargs)

    wrappers_by_name = {}
    for model_name in model_names:
        wrapper = BorzoiWrapper(model_name)
        wrapper.load(device)
        print(f"[borzoi_variant_effects] loaded {wrapper.model_name} | bin size = {wrapper.BIN_SIZE} bp | seq len = {wrapper.SEQUENCE_LENGTH}")
        track_meta = BorzoiWrapper.get_track_metadata()
        rna_track_idx = track_meta.index[track_meta["description"].str.startswith("RNA:")].tolist()
        embedder = SNPEmbedder(wrapper, pooling_strategy="mean")
        wrappers_by_name[model_name] = (wrapper, track_meta, rna_track_idx, embedder)

    n_ok, n_failed = 0, 0
    for i, (celltype, gene, cs_id) in enumerate(rows):
        try:
            _score_one_cs(
                cohort=args.cohort, celltype=celltype, gene=gene, cs_id=cs_id,
                n_variants=args.n_variants, n_controls=args.n_controls,
                results_root=results_root, out_results_root=out_results_root,
                model_names=model_names, wrappers_by_name=wrappers_by_name, provider=provider,
                save_profiles=args.save_profiles, overwrite=args.overwrite,
            )
            n_ok += 1
        except Exception as e:
            n_failed += 1
            print(f"[borzoi_variant_effects] FAILED {args.cohort}/{celltype}/{gene}/cs{cs_id}: {e!r}; continuing with next row in batch")
            msg = str(e)
            is_quota_exceeded = "Disk quota exceeded" in msg or (isinstance(e, OSError) and getattr(e, "errno", None) == 122)
            if ("CUDA context poisoned" in msg or is_quota_exceeded) and args.batch_csv:
                # every remaining row would fail identically regardless of content; stop and write leftovers for a fresh-process retry
                leftover = pd.DataFrame(rows[i:], columns=["celltype", "gene", "cs_id"])
                leftover_path = Path(args.batch_csv).with_suffix(".leftover.csv")
                leftover.to_csv(leftover_path, index=False)
                reason = "storage quota exceeded" if is_quota_exceeded else "CUDA context poisoned"
                print(f"[borzoi_variant_effects] {reason} -- stopping batch early. "
                      f"{len(leftover)} not-yet-scored row(s) written to {leftover_path} for retry "
                      f"in a fresh process.")
                break

    # consolidate before any GPU cleanup, since a stale CUDA error can surface on the next CUDA API call
    if args.batch_csv:
        _consolidate_batch_output(args.cohort, rows, out_results_root, "borzoi_variant_effects", "borzoi_controls", Path(args.batch_csv).stem)

    print(f"\n[borzoi_variant_effects] batch DONE: {n_ok} succeeded, {n_failed} failed, out of {len(rows)} credible set(s)")

    try:
        for model_name, (wrapper, *_rest) in wrappers_by_name.items():
            del wrapper
        if device.type == "cuda":
            torch.cuda.empty_cache()
    except Exception as e:
        print(f"[borzoi_variant_effects] (harmless) GPU cleanup at process exit failed: {e!r}")

    return 0


def _consolidate_batch_output(cohort, rows, out_results_root, cs_file_prefix, controls_file_prefix, shard_tag):
    """Batch-mode-only cleanup: replace this shard's many small per-CS/per-gene output files with
    one combined parquet each, then delete the originals. At genome-wide scale, one file per
    credible set is a real filesystem-inode cost (confirmed: this was the dominant contributor to
    a real 'cardinal_analysis' group inode-quota exhaustion). Purely a storage-layout change --
    every row of every original file is preserved, just concatenated. The single-CS (non-batch)
    invocation path is untouched and still writes its one file per call, unaffected by this."""
    cs_frames, controls_frames = [], []
    cs_paths_to_delete, controls_paths_to_delete = [], []
    genes_seen = set()
    for celltype, gene, cs_id in rows:
        out_dir = Path(results_dir("finemap", cohort, celltype, results_root=out_results_root))
        cs_path = out_dir / f"{cs_file_prefix}_{gene}_cs{cs_id}.csv"
        if cs_path.exists():
            try:
                cs_frames.append(pd.read_csv(cs_path))
                cs_paths_to_delete.append(cs_path)
            except Exception as e:
                print(f"[consolidate] could not read {cs_path}, leaving as-is: {e!r}")
        if gene not in genes_seen:
            genes_seen.add(gene)
            controls_path = out_dir / f"{controls_file_prefix}_{gene}.csv"
            if controls_path.exists():
                try:
                    controls_frames.append(pd.read_csv(controls_path))
                    controls_paths_to_delete.append(controls_path)
                except Exception as e:
                    print(f"[consolidate] could not read {controls_path}, leaving as-is: {e!r}")

    if not cs_frames and not controls_frames:
        return
    shard_out_dir = Path(results_dir("finemap", cohort, "_batch_combined", results_root=out_results_root))
    if cs_frames:
        combined = pd.concat(cs_frames, ignore_index=True)
        combined_path = shard_out_dir / f"{cs_file_prefix}_combined_{shard_tag}.parquet"
        combined.to_parquet(combined_path, index=False)
        for p in cs_paths_to_delete:
            p.unlink()
        print(f"[consolidate] combined {len(cs_paths_to_delete)} per-CS files ({len(combined)} rows) -> {combined_path}")
    if controls_frames:
        combined_ctrl = pd.concat(controls_frames, ignore_index=True)
        combined_ctrl_path = shard_out_dir / f"{controls_file_prefix}_combined_{shard_tag}.parquet"
        combined_ctrl.to_parquet(combined_ctrl_path, index=False)
        for p in controls_paths_to_delete:
            p.unlink()
        print(f"[consolidate] combined {len(controls_paths_to_delete)} per-gene control files "
              f"({len(combined_ctrl)} rows) -> {combined_ctrl_path}")


if __name__ == "__main__":
    raise SystemExit(main())
