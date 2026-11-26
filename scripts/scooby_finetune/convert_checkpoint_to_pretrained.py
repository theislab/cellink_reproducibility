#!/usr/bin/env python
from __future__ import annotations

import argparse


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--checkpoint-dir", required=True)
    parser.add_argument("--pretrained-model", default="johahi/borzoi-replicate-0")
    parser.add_argument("--cell-emb-dim", type=int, default=16)
    parser.add_argument("--n-tracks", type=int, default=2)
    parser.add_argument("--use-transform-borzoi-emb", type=lambda s: s.lower() in ("1", "true", "yes"), default=False)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()

    from cellink.tl.external import configure_scooby_runner, convert_scooby_lora_checkpoint

    configure_scooby_runner(device="cpu")
    convert_scooby_lora_checkpoint(
        args.checkpoint_dir,
        args.output_dir,
        pretrained_model=args.pretrained_model,
        cell_emb_dim=args.cell_emb_dim,
        n_tracks=args.n_tracks,
        use_transform_borzoi_emb=args.use_transform_borzoi_emb,
        overwrite=args.overwrite,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
