#!/usr/bin/env python
from __future__ import annotations

import re
import sys
from pathlib import Path

import yaml

from cellink.tl.external import UCSC_TO_ENSEMBL_CHR_MAP, configure_scooby_runner, train_scooby


def _find_latest_checkpoint(output_dir: str, run_name: str) -> str | None:
    root = Path(output_dir)
    if not root.is_dir():
        return None
    pattern = re.compile(rf"^scooby_(epoch_\d+_\d+|final)_{re.escape(run_name)}$")
    candidates = [p for p in root.iterdir() if p.is_dir() and pattern.match(p.name)]
    if not candidates:
        return None
    return str(max(candidates, key=lambda p: p.stat().st_mtime))


def train(config: dict) -> str:
    output_dir = config["output_dir"]
    run_name = config["run_name"]

    data = config["data"]
    model_cfg = config["model"]
    training_cfg = config["training"]

    if training_cfg.get("auto_resume"):
        final_dir = f"{output_dir}/scooby_final_{run_name}"
        if Path(final_dir).is_dir():
            # for nothing.
            print(f"[train_rna_only_ukb_pilot] {final_dir} already exists -- training already complete, skipping.")
            return final_dir

    configure_scooby_runner(device="auto")

    return train_scooby(
        rna_plus_path=data["rna_plus_path"],
        rna_minus_path=data["rna_minus_path"],
        embedding_path=data["embedding_path"],
        neighbors_path=data.get("neighbors_path"),
        output_dir=output_dir,
        run_name=run_name,
        sequences_path=data["sequences_path"],
        genome_path=data["genome_path"],
        # mismatch, not a hypothetical one).
        chr_bed_to_fasta_map=UCSC_TO_ENSEMBL_CHR_MAP,
        pretrained_model=model_cfg["pretrained_model"],
        cell_emb_dim=model_cfg["cell_emb_dim"],
        num_tracks=model_cfg["num_tracks"],
        context_length=data["context_length"],
        batch_size=training_cfg["batch_size"],
        lr=float(training_cfg["lr"]),
        wd=float(training_cfg["wd"]),
        clip_global_norm=training_cfg["clip_global_norm"],
        warmup_steps=training_cfg["warmup_steps"],
        num_epochs=training_cfg["num_epochs"],
        eval_every_n=training_cfg["eval_every_n"],
        total_weight=training_cfg["total_weight"],
        test_fold=data["test_fold"],
        val_fold=data["val_fold"],
        shift_augs=tuple(data["shift_augs"]),
        rc_aug=data["rc_aug"],
        cell_sample_size=64,
        val_cell_sample_size=32,
        clip_soft=5,
        num_workers=8,
        log_with="wandb",
        use_transform_borzoi_emb=training_cfg.get("use_transform_borzoi_emb", False),
        mixed_precision=training_cfg.get("mixed_precision", "bf16"),
        gradient_accumulation_steps=training_cfg.get("gradient_accumulation_steps", 1),
        resume_from_checkpoint=(
            _find_latest_checkpoint(output_dir, run_name) if training_cfg.get("auto_resume") else training_cfg.get("resume_from_checkpoint")
        ),
    )


if __name__ == "__main__":
    config_path = sys.argv[1] if len(sys.argv) > 1 else "config_rna_only.yaml"
    with open(config_path) as f:
        config = yaml.safe_load(f)
    print(f"[train_rna_only_ukb_pilot] loaded config from {config_path}")

    final_dir = train(config)
    print(f"[train_rna_only_ukb_pilot] training complete. Final state: {final_dir}")
