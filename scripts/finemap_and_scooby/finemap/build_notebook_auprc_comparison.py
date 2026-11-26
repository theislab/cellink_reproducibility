#!/usr/bin/env python
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

JOIN_KEYS = ["cohort", "celltype", "gene", "cs_id", "variant_id", "is_control"]


def _load_combined_track_scores(base_dir: Path) -> pd.DataFrame:
    """Combines the 10-shard (borzoi_trk_<label> columns) and 20-shard (borzoi_trk0..13 columns) scoring passes, keyed by (gene, variant_id)."""
    target_tracks = pd.read_csv(base_dir / "target_tracks.csv").reset_index(drop=True)
    named_cols = [f"borzoi_trk_{lbl[len('trk_'):]}" for lbl in target_tracks["label"]]

    shards10 = sorted(base_dir.glob("trackmatch_scored_shard*of10.csv"))
    part10 = pd.concat([pd.read_csv(f) for f in shards10], ignore_index=True)[["gene", "variant_id"] + named_cols]

    shards20 = sorted(base_dir.glob("trackmatch_scored_shard*of20.csv"))
    part20_raw = pd.concat([pd.read_csv(f) for f in shards20], ignore_index=True)

    idx_cols = [c for c in part20_raw.columns if c.startswith("borzoi_trk") and c[len("borzoi_trk"):].isdigit()]
    idx_cols = sorted(idx_cols, key=lambda c: int(c[len("borzoi_trk"):]))
    rename_map = {f"borzoi_trk{i}": named_cols[i] for i in range(len(idx_cols))}
    part20 = part20_raw[["gene", "variant_id"] + idx_cols].rename(columns=rename_map)

    combined = pd.concat([part10, part20], ignore_index=True)
    combined = combined.drop_duplicates(subset=["gene", "variant_id"], keep="first")
    return combined.set_index(["gene", "variant_id"])[named_cols]


def _resolve_track_column(base_dir: Path) -> dict[str, str]:
    """Maps celltype -> named track column by matching celltype_borzoi_track_mapping.csv's borzoi_track_description against target_tracks.csv's description."""
    target_tracks = pd.read_csv(base_dir / "target_tracks.csv").reset_index(drop=True)
    desc_to_col = {desc: f"borzoi_trk_{lbl[len('trk_'):]}" for desc, lbl in zip(target_tracks["description"], target_tracks["label"])}
    track_map = pd.read_csv(base_dir / "celltype_borzoi_track_mapping.csv")
    track_map = track_map[track_map["match_quality"] != "no_match"]
    celltype_to_col = {}
    for _, row in track_map.iterrows():
        desc = row["borzoi_track_description"]
        if desc not in desc_to_col:
            raise KeyError(f"celltype {row['celltype']}'s matched track description {desc!r} "
                            f"not found in target_tracks.csv")
        celltype_to_col[row["celltype"]] = desc_to_col[desc]
    return celltype_to_col


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--dir", default=str(Path(__file__).resolve().parents[2] / "results" / "finemap" / "_borzoi_auprc_baseline"))
    p.add_argument("--out", default=None, help="default: <dir>/notebook_auprc_comparison_v2.csv")
    args = p.parse_args()
    base_dir = Path(args.dir)
    out_path = Path(args.out) if args.out else base_dir / "notebook_auprc_comparison_v2.csv"

    pop = pd.read_csv(base_dir / "population_rows.csv")
    print(f"[build_notebook_auprc_comparison] population_rows.csv: {len(pop):,} rows, {pop['cohort'].nunique()} cohorts")

    celltype_to_col = _resolve_track_column(base_dir)
    matched_celltypes = set(celltype_to_col)
    print(f"[build_notebook_auprc_comparison] {len(matched_celltypes)} celltypes with a real Borzoi track match")

    restricted = pop[(pop["cohort"] == "ukb_european") & (pop["celltype"].isin(matched_celltypes))].copy()
    print(f"[build_notebook_auprc_comparison] restricted to ukb_european + track-matched celltypes: {len(restricted):,} rows")

    track_scores_by_gv = _load_combined_track_scores(base_dir)

    def _lookup(row):
        col = celltype_to_col[row["celltype"]]
        key = (row["gene"], row["variant_id"])
        if key not in track_scores_by_gv.index:
            return float("nan")
        return track_scores_by_gv.loc[key, col]

    restricted["borzoi_trackmatched_abs_l2fc"] = restricted.apply(_lookup, axis=1)
    n_found = restricted["borzoi_trackmatched_abs_l2fc"].notna().sum()
    print(f"[build_notebook_auprc_comparison] resolved borzoi_trackmatched_abs_l2fc for {n_found:,}/{len(restricted):,} rows")

    healthy = pd.read_csv(base_dir / "scooby_healthy_vs_broken_final.csv")
    restricted = restricted.merge(healthy[JOIN_KEYS + ["scooby_healthy_max_abs_l2fc"]], on=JOIN_KEYS, how="left")

    print(f"[build_notebook_auprc_comparison] final: {len(restricted):,} rows, {restricted.shape[1]} columns")
    restricted.to_csv(out_path, index=False)
    print(f"[build_notebook_auprc_comparison] wrote {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
