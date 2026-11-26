#!/usr/bin/env python
import argparse
import re
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse


def _log_mem(label):
    import resource

    rss_gb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6
    print(f"[MEM] {label}: peak RSS so far = {rss_gb:.1f} GB", flush=True)


def gather_csr_rows(indptr_full, data_ds, indices_ds, row_positions_sorted, n_cols):
    breaks = np.where(np.diff(row_positions_sorted) != 1)[0] + 1
    run_starts = np.concatenate(([0], breaks))
    run_ends = np.concatenate((breaks, [len(row_positions_sorted)]))

    total_nnz = sum(
        int(indptr_full[row_positions_sorted[e - 1] + 1] - indptr_full[row_positions_sorted[s]])
        for s, e in zip(run_starts, run_ends)
    )
    idx_dtype = np.int32 if n_cols <= np.iinfo(np.int32).max else indices_ds.dtype
    final_data = np.empty(total_nnz, dtype=data_ds.dtype)
    final_indices = np.empty(total_nnz, dtype=idx_dtype)
    final_indptr = np.empty(len(row_positions_sorted) + 1, dtype=np.int64)
    final_indptr[0] = 0

    nnz_offset = 0
    row_offset = 0
    for s, e in zip(run_starts, run_ends):
        row_lo, row_hi = int(row_positions_sorted[s]), int(row_positions_sorted[e - 1])
        byte_lo, byte_hi = int(indptr_full[row_lo]), int(indptr_full[row_hi + 1])
        n_bytes = byte_hi - byte_lo
        final_data[nnz_offset:nnz_offset + n_bytes] = data_ds[byte_lo:byte_hi]
        final_indices[nnz_offset:nnz_offset + n_bytes] = indices_ds[byte_lo:byte_hi]
        run_row_indptr = indptr_full[row_lo:row_hi + 2] - byte_lo + nnz_offset
        final_indptr[row_offset + 1:row_offset + 1 + (e - s)] = run_row_indptr[1:]
        nnz_offset += n_bytes
        row_offset += e - s

    return scipy.sparse.csr_matrix((final_data, final_indices, final_indptr), shape=(len(row_positions_sorted), n_cols))


ROOT = Path("/lustre/scratch124/humgen/projects_v2/cardinal_analysis/analysis/la17/cellink_analysis/scooby_finetune_pilot")
FULLCOHORT = ROOT / "ukb_train_fullcohort5088"
ATLAS_H5AD = Path(
    "/lustre/scratch124/humgen/projects_v2/cardinal_analysis/analysis/core_dataset/freeze3/merged_h5ad/"
    "ukb-ContaminationFree-noDoublets-annotated-QCed-counts.h5ad"
)
N_COMPS = 16  # matches config cell_emb_dim

parser = argparse.ArgumentParser()
parser.add_argument("--suffix", choices=["plus", "minus", "both"], default="both",
                     help="which fragment-h5ad strand to rewrite in step 5 (run plus/minus as separate parallel jobs)")
parser.add_argument(
    "--embedding-method", choices=["scpoli", "pca"], default="scpoli",
    help=(
        "scpoli (default, RECOMMENDED): matches the real recipe the released Scooby "
        "checkpoints' embeddings were trained with (see cellink.tl.external._scooby module "
        "docstring) -- a KL-regularized conditional-VAE latent space, naturally small/bounded "
        "in scale. Requires the scpoli_embedding conda env (scarches + scvi-tools; NOT the "
        "snapatac2_scooby env this script otherwise runs under). "
        "pca: the ORIGINAL method this script used -- plain sc.pp.pca, kept only for "
        "backward-compat/comparison. Found (2026-07-20) to produce an embedding 10-20x "
        "larger in scale than what Scooby's cell_state_to_conv head was ever exercised "
        "against, which caused a real full-cohort training run to collapse via total "
        "softplus-saturation-induced gradient vanishing partway through epoch 0. Do not use "
        "this to train a checkpoint meant to be compared against the published ones."
    ),
)
args = parser.parse_args()

if (FULLCOHORT / "embedding.pq").exists():
    print(f"{FULLCOHORT / 'embedding.pq'} already exists -- skipping steps 1-4 (atlas match + PCA), "
          f"loading obs_names from it directly")
    our_cell_ids_sorted = pd.read_parquet(FULLCOHORT / "embedding.pq", columns=["obs_names"])["obs_names"].to_numpy()
else:
    our_cell_ids_sorted = None  # computed below

if our_cell_ids_sorted is None:
    with h5py.File(FULLCOHORT / "snapatac_ukb_fullcohort_plus.h5ad", "r") as f:
        our_obs_names = f["obs"]["_index"][:].astype(str).tolist()
    print(f"our fragment-coverage cohort: {len(our_obs_names)} cells")

    # obs: "{pool_id}.{pool_id}.{donor_id}_{barcode}-1"
    our_pattern = re.compile(r"^(?P<pool_id>[^.]+)\.(?P=pool_id)\.(?P<donor_id>donor\d+)_(?P<barcode>[ACGT]+-1)$")
    our_df = pd.DataFrame([our_pattern.match(x).groupdict() for x in our_obs_names], index=our_obs_names)
    our_df["join_key"] = our_df["pool_id"] + "__" + our_df["barcode"]
    # expected.
    n_dup = our_df["join_key"].duplicated(keep=False).sum()
    if n_dup:
        print(f"WARNING: dropping {n_dup} cells with a duplicate (pool_id, barcode) key "
              "(known race-condition artifact in one pool)")
        our_df = our_df[~our_df["join_key"].duplicated(keep=False)]
        our_obs_names = list(our_df.index)
    assert our_df["join_key"].is_unique

    ATLAS_OBS_TSV = Path(
        "/lustre/scratch124/humgen/projects_v2/cardinal_analysis/analysis/dv6/Data/"
        "freeze3__ukb-ContaminationFree-noDoublets-annotated-QCed-counts__adata_obs.tsv"
    )
    # unnamed first column is _index
    atlas_obs = pd.read_csv(ATLAS_OBS_TSV, sep="\t", usecols=["Unnamed: 0", "pool_id", "celltype_2"], low_memory=False)
    atlas_obs = atlas_obs.rename(columns={"Unnamed: 0": "_index"})
    # atlas _index: "{tranche_id}--{pool_id}--{barcode}-1"
    atlas_obs["barcode"] = atlas_obs["_index"].str.rsplit("--", n=1).str[-1]
    atlas_obs["join_key"] = atlas_obs["pool_id"].astype(str) + "__" + atlas_obs["barcode"]
    print(f"atlas obs: {len(atlas_obs)} cells total")

    n_atlas_dup = atlas_obs["join_key"].duplicated(keep=False).sum()
    if n_atlas_dup:
        print(f"WARNING: dropping {n_atlas_dup} atlas cells with a duplicate (pool_id, barcode) key")
        atlas_obs = atlas_obs[~atlas_obs["join_key"].duplicated(keep=False)]

    our_df_reset = our_df.reset_index().rename(columns={"index": "cell_id"})
    matched = our_df_reset.merge(atlas_obs[["join_key", "_index", "celltype_2"]], on="join_key", how="inner")
    matched = matched.set_index("cell_id")
    print(f"matched {len(matched)}/{len(our_obs_names)} of our cells to a real atlas barcode + celltype_2 label")
    print("celltype_2 value counts:")
    print(matched["celltype_2"].value_counts())

    matched_atlas_index = matched["_index"].tolist()

    print("opening atlas h5ad via h5py to pull real counts for matched cells only (direct CSR read, not anndata backed-indexing)...")

    with h5py.File(ATLAS_H5AD, "r") as f:
        atlas_obs_names_full = f["obs"]["_index"][:].astype(str)
        atlas_index_pos = pd.Series(np.arange(len(atlas_obs_names_full)), index=atlas_obs_names_full)
        subset_pos = atlas_index_pos.loc[matched_atlas_index].to_numpy()
        order = np.argsort(subset_pos)
        subset_pos_sorted = subset_pos[order]

        n_genes = int(f["X"].attrs["shape"][1])
        print(f"gathering {len(subset_pos_sorted):,} rows from atlas X")
        _log_mem("before gather_csr_rows")
        sub_x = gather_csr_rows(f["X"]["indptr"][:], f["X"]["data"], f["X"]["indices"], subset_pos_sorted, n_genes)
        _log_mem("after gather_csr_rows")
        var_names = f["var"]["ensembl_id"][:].astype(str)

    sub = ad.AnnData(X=sub_x)
    sub.var_names = var_names
    print(f"subset real counts: {sub.shape}, nnz={sub.X.nnz:,}")
    _log_mem("after AnnData(X=sub_x) construction")

    our_cell_ids_sorted = np.array(matched.index)[order]
    sub.obs_names = our_cell_ids_sorted
    sub.obs["celltype_2"] = matched["celltype_2"].to_numpy()[order]
    sub.obs["pool_id"] = matched["pool_id"].to_numpy()[order]
    _log_mem("after setting obs columns")

    if args.embedding_method == "scpoli":
        ad.read = ad.read_h5ad
        from cellink.tl.external import build_scooby_embedding_scpoli

        _log_mem("before build_scooby_embedding_scpoli")
        embedding = build_scooby_embedding_scpoli(
            sub, condition_key="pool_id", cell_type_key="celltype_2", latent_dim=N_COMPS,
            checkpoint_dir=str(FULLCOHORT / "scpoli_model"),
        )
        _log_mem("after build_scooby_embedding_scpoli")
        emb = np.stack(embedding["embedding"].to_numpy())
        print(f"scPoli embedding: {emb.shape}, mean={emb.mean():.4f}, std={emb.std():.4f}")
    else:
        # to avoid this).
        sc.pp.normalize_total(sub, target_sum=1e4)
        sc.pp.log1p(sub)
        sc.pp.highly_variable_genes(sub, n_top_genes=2000)
        sub_hvg = sub[:, sub.var["highly_variable"]].copy()
        sc.pp.pca(sub_hvg, n_comps=N_COMPS, svd_solver="arpack")
        emb = sub_hvg.obsm["X_pca"].astype(np.float32)
        print(f"PCA embedding: {emb.shape}")

    embedding_df = pd.DataFrame({"embedding": list(emb), "obs_names": sub.obs_names, "celltype_2": sub.obs["celltype_2"].to_numpy()})
    embedding_df.to_parquet(FULLCOHORT / "embedding.pq")
    print(f"wrote {FULLCOHORT / 'embedding.pq'} ({len(embedding_df)} cells x {emb.shape[1]} dims, with real celltype_2 labels, method={args.embedding_method})")

    n_cells = len(embedding_df)
    empty_csr = scipy.sparse.csr_matrix((n_cells, n_cells))
    scipy.sparse.save_npz(FULLCOHORT / "no_neighbors.npz", empty_csr)
    print(f"wrote {FULLCOHORT / 'no_neighbors.npz'} (empty {n_cells}x{n_cells})")
elif not (FULLCOHORT / "no_neighbors.npz").exists():
    n_cells = len(our_cell_ids_sorted)
    scipy.sparse.save_npz(FULLCOHORT / "no_neighbors.npz", scipy.sparse.csr_matrix((n_cells, n_cells)))
    print(f"embedding.pq existed but no_neighbors.npz didn't -- wrote it now (empty {n_cells}x{n_cells})")

# `self.embedding.iloc[idx_cells]` and `adata_plus.obsm['fragment_single'][idx_cells]`
# DIFFERENT cell's RNA target.
#
from anndata.experimental import read_elem

print("\nrewriting RNA h5ads to match embedding.pq's cell subset + order exactly...")


def rewrite_matched(suffix, cell_positions_sorted, restore_order, final_obs_names):
    out_path = FULLCOHORT / f"snapatac_ukb_fullcohort_matched_{suffix}.h5ad"
    if out_path.exists():
        print(f"[{suffix}] {out_path} already exists -- skipping (delete it first to force a redo)")
        return
    src = FULLCOHORT / f"snapatac_ukb_fullcohort_{suffix}.h5ad"
    with h5py.File(src, "r") as f:
        n_var = int(f["obsm/fragment_single"].attrs["shape"][1])
        print(f"[{suffix}] gathering {len(cell_positions_sorted):,} rows from obsm/fragment_single")
        gathered_x = gather_csr_rows(
            f["obsm/fragment_single/indptr"][:], f["obsm/fragment_single/data"], f["obsm/fragment_single/indices"],
            cell_positions_sorted, n_var,
        )
        var_df = read_elem(f["var"])
        ref_seqs = read_elem(f["uns/reference_sequences"])

    gathered_x = gathered_x[restore_order]

    matched_ad = ad.AnnData(X=scipy.sparse.csr_matrix((len(final_obs_names), 0)))
    matched_ad.obsm["fragment_single"] = gathered_x
    matched_ad.var = var_df
    matched_ad.obs_names = final_obs_names
    matched_ad.uns["reference_sequences"] = ref_seqs

    matched_ad.write(str(out_path))
    print(f"[{suffix}] wrote {out_path} ({out_path.stat().st_size/1e9:.2f}GB)")


# embedding.pq exactly.
with h5py.File(FULLCOHORT / "snapatac_ukb_fullcohort_plus.h5ad", "r") as f:
    merged_obs_names_full = f["obs"]["_index"][:].astype(str)
merged_index_pos = pd.Series(np.arange(len(merged_obs_names_full)), index=merged_obs_names_full)
cell_positions = merged_index_pos.loc[our_cell_ids_sorted].to_numpy()
sort_order = np.argsort(cell_positions)
cell_positions_sorted = cell_positions[sort_order]
restore_order = np.argsort(sort_order)
assert (np.array(our_cell_ids_sorted)[sort_order][restore_order] == np.array(our_cell_ids_sorted)).all()

if args.suffix in ("plus", "both"):
    rewrite_matched("plus", cell_positions_sorted, restore_order, our_cell_ids_sorted)
if args.suffix in ("minus", "both"):
    rewrite_matched("minus", cell_positions_sorted, restore_order, our_cell_ids_sorted)
print(f"(training config must point at these _matched_ files, not the raw snapatac_ukb_fullcohort_{{plus,minus}}.h5ad)")

print("\nDONE")
