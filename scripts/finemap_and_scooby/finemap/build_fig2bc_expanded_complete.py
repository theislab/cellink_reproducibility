#!/usr/bin/env python
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts" / "common"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from cohort_config import DEFAULT_DATA_ROOT, hidata_path  # noqa: E402
from scooby_borzoi_convergence_lib import COVERAGE_MIN, compute_max_ld_per_control, write_coverage  # noqa: E402

EXPANDED_ROOT = ROOT / "results" / "finemap_genomewide_expanded_scooby5088_rescore" / "aggregated"
FINEMAP_EXPANDED_ROOT = ROOT / "results" / "finemap_genomewide_expanded"
TRACKMATCHED_SHARD_DIR = EXPANDED_ROOT / "_borzoi_trackmatched_scoring"
BASELINE_DIR = ROOT / "data" / "finemap" / "_borzoi_auprc_baseline"
LD_THRESHOLD = 0.1


def load_celltype_to_col() -> dict[str, str]:
    target_tracks = pd.read_csv(BASELINE_DIR / "_fig2c_full_members" / "target_tracks_rebuilt.csv")
    desc_to_col = {desc: f"borzoi_{lbl}" for desc, lbl in zip(target_tracks["description"], target_tracks["label"])}
    track_map = pd.read_csv(BASELINE_DIR / "celltype_borzoi_track_mapping.csv")
    track_map = track_map[track_map["match_quality"] != "no_match"]
    out = {}
    for _, row in track_map.iterrows():
        desc = row["borzoi_track_description"]
        if desc in desc_to_col:
            out[row["celltype"]] = desc_to_col[desc]
    return out


def load_trackmatched_lookup() -> pd.DataFrame:
    files = sorted(TRACKMATCHED_SHARD_DIR.glob("shard*_of60.csv"))
    print(f"[fig2bc] loading {len(files)} real track-matched Borzoi shard files ...")
    parts = [pd.read_csv(f) for f in files]
    df = pd.concat(parts, ignore_index=True).drop_duplicates(subset=["gene", "variant_id"], keep="last")
    print(f"[fig2bc] {len(df):,} real (gene, variant_id) track-matched Borzoi rows")
    return df.set_index(["gene", "variant_id"])


def lookup_trackmatched(row, lookup, celltype_to_col):
    col = celltype_to_col.get(row["celltype"])
    if col is None:
        return np.nan
    key = (row["gene"], row["variant_id"])
    if key not in lookup.index:
        return np.nan
    val = lookup.loc[key]
    if isinstance(val, pd.DataFrame):  # duplicate index safety, shouldn't happen post-dedup
        val = val.iloc[0]
    return val.get(col, np.nan)


def build_auprc_population(celltype_to_col, trackmatched_lookup, population_csv, coverage: list) -> pd.DataFrame:
    pop = pd.read_csv(population_csv, dtype={"cs_id": str})
    print(f"[fig2bc][AUPRC] real expanded population: {len(pop):,} rows "
          f"({(~pop['is_control']).sum():,} positives, {pop['is_control'].sum():,} controls), "
          f"{pop['gene'].nunique():,} genes")

    matched_ct = set(celltype_to_col)
    restricted = pop[pop["celltype"].isin(matched_ct)].copy()
    print(f"[fig2bc][AUPRC] restricted to {len(matched_ct)} real track-matched celltypes: {len(restricted):,} rows, "
          f"{restricted['gene'].nunique():,} genes")

    restricted["borzoi_trackmatched_abs_l2fc"] = restricted.apply(
        lambda r: lookup_trackmatched(r, trackmatched_lookup, celltype_to_col), axis=1
    )
    n_resolved = restricted["borzoi_trackmatched_abs_l2fc"].notna().sum()
    print(f"[fig2bc][AUPRC] resolved real track-matched Borzoi score for {n_resolved:,}/{len(restricted):,} rows")
    has = restricted["borzoi_trackmatched_abs_l2fc"].notna()
    for label, m in (("positives", ~restricted["is_control"]), ("controls", restricted["is_control"])):
        coverage.append({"table": f"expanded population {label} with a track-matched Borzoi score",
                         "n_scored": int((has & m).sum()), "n_total": int(m.sum())})
    restricted = restricted.dropna(subset=["borzoi_trackmatched_abs_l2fc"])
    print(f"[fig2bc][AUPRC] after requiring a resolved Borzoi score: {len(restricted):,} rows, "
          f"{(~restricted['is_control']).sum():,} positives, {restricted['is_control'].sum():,} controls, "
          f"{restricted['gene'].nunique():,} genes")
    return restricted


def ld_prune_controls(pop: pd.DataFrame, data_root: str) -> pd.DataFrame:
    print("[fig2bc][LD] loading shared ukb_european HiData (genotype side only) ...")
    from cellink.io import read_zarr_hd

    hd = read_zarr_hd(str(hidata_path("ukb_european", data_root)))
    G = hd.G
    print(f"[fig2bc][LD] genotype panel: {G.shape[0]} donors x {G.shape[1]:,} variants")

    pop = compute_max_ld_per_control(pop, G, progress_every=500)
    print(f"[fig2bc][LD] {pop['gene'].nunique()}/{pop['gene'].nunique()} genes done (complete)")
    return pop


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--population", default=str(EXPANDED_ROOT / "auprc_population_scooby5088_expanded.csv"))
    parser.add_argument("--out", default=str(EXPANDED_ROOT / "auprc_population_expanded_trackmatched_ldpruned.csv"))
    parser.add_argument("--data-root", default=str(DEFAULT_DATA_ROOT))
    parser.add_argument("--coverage-out",
                        default=str(ROOT / "results" / "finemap" / "_supplementary" / "score_coverage_expanded_borzoi.csv"))
    parser.add_argument("--min-coverage", type=float, default=COVERAGE_MIN)
    args = parser.parse_args()

    celltype_to_col = load_celltype_to_col()
    print(f"[fig2bc] {len(celltype_to_col)} real track-matched celltypes: {sorted(celltype_to_col)}")
    coverage: list[dict] = []
    auprc_pop = build_auprc_population(celltype_to_col, load_trackmatched_lookup(), args.population, coverage)
    auprc_pop = ld_prune_controls(auprc_pop, args.data_root)
    n_ctrl = int(auprc_pop["is_control"].sum())
    n_high_ld = int((auprc_pop["is_control"] & (auprc_pop["max_ld_r2_vs_positive"] >= LD_THRESHOLD)).sum())
    print(f"[fig2bc][LD] {n_high_ld}/{n_ctrl} real controls have r^2>={LD_THRESHOLD} vs a same-gene positive")
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    auprc_pop.to_csv(args.out, index=False)
    print(f"[fig2bc] wrote {args.out} ({len(auprc_pop):,} rows)")
    write_coverage(coverage, args.coverage_out, args.min_coverage)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
