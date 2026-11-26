# Scooby fine-tuning (checkpoint provenance)

Source code for the Cardinal UK Biobank scooby checkpoint used in the paper
(`scooby_epoch10_CONVERTED_pretrained`, run `ukb_fullcohort5088_allfixes`):
a LoRA fine-tune of scooby (Hingerl, Martens et al.) on the single-cell RNA of
all demultiplexed UK Biobank sequencing pools (pure UK Biobank pools and pools
shared with Genes & Health), so cell embeddings carry Cardinal `celltype_2`
labels. `../finemap_and_scooby/finemap/submit_scooby5088_rescore.py` scores
with this checkpoint.

Scripts, in pipeline order:

- **`preprocess_pool.py`**: SnapATAC2-scooby preprocessing of one pool's donor
  BAMs into a plus/minus stranded fragment h5ad pair. One job per pool.
- **`merge_all_pools.py`**: Merges the per-pool plus/minus h5ads listed in
  `pool_ids.txt` into one plus/minus h5ad pair.
- **`build_embedding_from_atlas.py`**: Builds the per-cell embedding with
  `cellink.tl.external.build_scooby_embedding_scpoli` (scPoli, the default
  `--embedding-method`) and reorders the merged RNA h5ads to the embedding's
  cell order.
- **`train_rna_only_ukb_pilot.py`**: Runs the fine-tune via
  `cellink.tl.external.train_scooby`, with
  `config_rna_only_ukb_fullcohort5088_allfixes.yaml`. The paper uses the
  epoch-10 checkpoint.
- **`convert_checkpoint_to_pretrained.py`**: Converts the accelerate LoRA
  checkpoint into a `Scooby.from_pretrained`-loadable checkpoint via
  `cellink.tl.external.convert_scooby_lora_checkpoint`.
  `--use-transform-borzoi-emb` must match the training config (`false`).
- **`count_training_donors.py`**: Counts the demultiplexed pools, the pools that
  reached training, the donor slots, the unique donors (genotype IDs from each slot's
  demultiplexing assignment) and the cells in the training embedding; writes
  `results/scooby_finetune/training_donor_counts.csv`.
