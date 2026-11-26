#!/usr/bin/env python
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from build_fig2bc_expanded_complete import BASELINE_DIR, load_celltype_to_col  # noqa: E402
from scooby_borzoi_convergence_lib import COVERAGE_MIN, write_coverage  # noqa: E402
from xcl2_borzoi_sniff_informed_susie import (  # noqa: E402
    CELLTYPE, COHORT, CS2_FLAGSHIP, CS2_SNPS, CS3_FLAGSHIP, CS3_SNPS, GENE, REPRO_ROOT, WINDOW,
    _build_hd_sub, _pip_series, _run_susie,
)

SUPP = REPRO_ROOT / "results" / "finemap" / "_supplementary"
SCOOBY_SCAN = SUPP / f"full_cis_window_scan_scooby5088_{GENE}_{CELLTYPE}_{COHORT}.csv"
BORZOI_SCAN = SUPP / f"full_cis_window_scan_borzoi_allcategories_{GENE}_{CELLTYPE}_{COHORT}.csv"
CATEGORY_MAP = SUPP / f"borzoi_track_category_map_allcategories_{GENE}.csv"
OUT_CSV = SUPP / "xcl2_track_matched_vs_scooby5088_informed_susie.csv"


def scooby_prior(scan_csv: Path) -> pd.Series:
    scan = pd.read_csv(scan_csv, usecols=["variant_id", "max_abs_l2fc"])
    return scan.set_index("variant_id")["max_abs_l2fc"]


def borzoi_track_matched_prior(scan_csv: Path, category_map: Path) -> pd.Series:
    targets = pd.read_csv(BASELINE_DIR / "_fig2c_full_members" / "target_tracks_rebuilt.csv")
    label = load_celltype_to_col()[CELLTYPE].removeprefix("borzoi_")
    description = targets.loc[targets["label"] == label, "description"].iloc[0]
    tracks = pd.read_csv(category_map)
    cols = tracks.loc[tracks["description"] == description, "track_col"].tolist()
    scan = pd.read_csv(scan_csv, usecols=["variant_id", *cols]).set_index("variant_id")
    print(f"[xcl2_informed_susie] Borzoi track '{description}': mean |log2FC| over {len(cols)} tracks")
    # same as track-matched lookup
    return scan[cols].abs().mean(axis=1)


def scan_coverage(name: str, tested: pd.Index, prior: pd.Series) -> dict:
    """Tested SNVs inside the scanned span with a prior."""
    parts = tested.to_series().str.split(":", expand=True)
    pos, scanned = parts[1].astype(int), prior.index.str.split(":").str[1].astype(int)
    snv = (parts[2].str.len() == 1) & (parts[3].str.len() == 1)
    in_span = tested[(snv & pos.between(scanned.min(), scanned.max())).to_numpy()]
    return {"table": f"XCL2 tested SNVs in the scanned span with a {name} prior",
            "n_scored": int(in_span.isin(prior.index).sum()), "n_total": len(in_span)}


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--scooby-scan", default=str(SCOOBY_SCAN))
    p.add_argument("--borzoi-scan", default=str(BORZOI_SCAN))
    p.add_argument("--category-map", default=str(CATEGORY_MAP))
    p.add_argument("--data-root", default=None, help="HiData root; default: repo data")
    p.add_argument("--out", default=str(OUT_CSV))
    p.add_argument("--coverage-out", default=str(SUPP / "score_coverage_informed_susie.csv"))
    p.add_argument("--min-coverage", type=float, default=COVERAGE_MIN)
    args = p.parse_args()

    hd_sub, encode_sex = _build_hd_sub(args.data_root)
    gene = hd_sub.C.var.loc[GENE]
    var = hd_sub.G.var
    # cis window plus margin
    in_cis = ((var["chrom"].astype(str).str.removeprefix("chr") == str(gene["chrom"]).removeprefix("chr"))
              & (var["pos"] >= int(gene["start"]) - WINDOW - 100_000) & (var["pos"] <= int(gene["end"]) + WINDOW + 100_000))
    hd_sub = hd_sub.sel(G_var=in_cis.to_numpy())
    print(f"[xcl2_informed_susie] n_donors={hd_sub.G.n_obs}, encode_sex={encode_sex}")
    pips = {}
    priors = [("flat", None), ("borzoi_track_matched", borzoi_track_matched_prior(Path(args.borzoi_scan), Path(args.category_map))),
              ("scooby5088_informed_CORRECTED", scooby_prior(Path(args.scooby_scan)))]
    for name, prior in priors:
        susie_dict, _ = _run_susie(hd_sub, encode_sex, prior_weights=None if prior is None else {GENE: prior})
        pips[name] = _pip_series(susie_dict)

    coverage = [scan_coverage(name, pips["flat"].index, prior) for name, prior in priors if prior is not None]
    candidates = CS2_SNPS + CS3_SNPS
    out = pd.DataFrame({
        "variant_id": candidates,
        "credible_set": ["cs2"] * len(CS2_SNPS) + ["cs3"] * len(CS3_SNPS),
        "is_flagship": [v in (CS2_FLAGSHIP, CS3_FLAGSHIP) for v in candidates],
        **{f"pip_{name}": pip.reindex(candidates).to_numpy() for name, pip in pips.items()},
    })
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out, index=False)
    print(out.to_string(index=False))
    print(f"[xcl2_informed_susie] wrote {args.out}")
    write_coverage(coverage, args.coverage_out, args.min_coverage)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
