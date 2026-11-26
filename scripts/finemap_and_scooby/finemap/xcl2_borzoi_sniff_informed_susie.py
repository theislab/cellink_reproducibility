#!/usr/bin/env python
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

GENE = "ENSG00000143185"  # XCL2
CELLTYPE = "T_CD8_EM"
COHORT = "ukb_european"
WINDOW = 1_000_000
MAX_EFFECTS = 10
N_GENO_PCS = 20

VARIANCE_THRESHOLD = 0.95
MAX_PCS_PER_CATEGORY = 20

REPRO_ROOT = Path(__file__).resolve().parents[3]

SCAN_CSV = REPRO_ROOT / "data" / "finemap" / "_supplementary" / f"full_cis_window_scan_borzoi_allcategories_{GENE}_{CELLTYPE}_{COHORT}.csv"
CATEGORY_MAP_CSV = REPRO_ROOT / "data" / "finemap" / "_supplementary" / f"borzoi_track_category_map_allcategories_{GENE}.csv"
OUT_CSV = REPRO_ROOT / "results" / "finemap" / "_supplementary" / "xcl2_borzoi_sniff_informed_susie.csv"

CS2_SNPS = [
    "1:168528503:A:G",
    "1:168532356:C:T",
    "1:168535491:A:G",
    "1:168535779:A:C",  # rs77045810, cs2 flagship
    "1:168536795:C:T",
    "1:168537296:C:T",
    "1:168541843:A:G",
]
CS3_SNPS = [
    "1:168539807:A:G",
    "1:168541324:A:G",
    "1:168541967:C:G",
    "1:168543115:A:G",  # rs145612363, cs3 flagship
    "1:168544315:G:T",
    "1:168545576:C:T",
    "1:168548146:A:G",
    "1:168548667:A:G",
    "1:168559668:C:G",
]
CS2_FLAGSHIP = "1:168535779:A:C"
CS3_FLAGSHIP = "1:168543115:A:G"


def _track_col(track_index: int, identifier: str) -> str:
    """Matches score_borzoi_full_cis_window_allcategories.py's own column-naming."""
    return f"{track_index:05d}__{identifier}"


def phase_categories() -> int:
    """embpy-env phase: derive each Borzoi track's assay category and write the (track_col, category) map the "susie" phase needs."""
    from embpy.models.dna_models import BorzoiWrapper

    tm = BorzoiWrapper.get_track_metadata().reset_index(drop=True)
    categories = BorzoiWrapper.get_track_categories(tm)

    out = pd.DataFrame({
        "track_index": np.arange(len(tm)),
        "identifier": tm["identifier"].values,
        "description": tm["description"].values,
        "category": categories.values,
    })
    out["track_col"] = [_track_col(i, ident) for i, ident in zip(out["track_index"], out["identifier"])]

    print("[xcl2_borzoi_sniff_informed_susie/categories] category counts:")
    print(out["category"].value_counts().to_string())

    CATEGORY_MAP_CSV.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(CATEGORY_MAP_CSV, index=False)
    print(f"[xcl2_borzoi_sniff_informed_susie/categories] wrote {CATEGORY_MAP_CSV} ({len(out)} tracks)")
    return 0


def _irnt(x: np.ndarray) -> np.ndarray:
    from scipy.stats import norm, rankdata

    ranks = rankdata(x, method="average", nan_policy="omit")
    n = np.sum(~np.isnan(x))
    p = (ranks - 0.5) / n
    out = np.full_like(x, np.nan, dtype=float)
    mask = ~np.isnan(x)
    out[mask] = norm.ppf(p[mask])
    return out


def _build_hd_sub(data_root=None):
    sys.path.insert(0, str(REPRO_ROOT / "scripts" / "common"))
    from cohort_config import DEFAULT_DATA_ROOT
    from hidata_helpers import drop_donors_missing_sex, load_hidata_for_celltype, sex_is_usable

    hd_ct = load_hidata_for_celltype(COHORT, CELLTYPE, str(data_root or DEFAULT_DATA_ROOT))
    C_sub = hd_ct.C
    C_sub = C_sub[:, C_sub.var_names.isin([GENE])].copy()
    if C_sub.n_vars == 0:
        raise ValueError(f"{GENE} not found in {CELLTYPE}'s C.var_names")
    X = C_sub.X.toarray() if hasattr(C_sub.X, "toarray") else np.asarray(C_sub.X)
    C_sub.X = np.apply_along_axis(_irnt, 0, X)

    from hidata import HiData

    G = hd_ct.G
    if "gPCs" in G.obsm and G.obsm["gPCs"].shape[1] != N_GENO_PCS:
        G = G.copy()
        G.obsm["gPCs"] = G.obsm["gPCs"][:, :N_GENO_PCS]
    encode_sex = sex_is_usable(G)
    if encode_sex:
        G = drop_donors_missing_sex(G)
    hd_sub = HiData(G=G, C=C_sub, group_id="donor_id")
    hd_sub.G.obs["donor_id"] = hd_sub.G.obs_names.values
    return hd_sub, encode_sex


def _run_susie(hd_sub, encode_sex, prior_weights):
    from cellink.tl.external import run_tensorqtl

    cis_output = pd.DataFrame({"phenotype_id": [GENE]})
    return run_tensorqtl(
        hd_sub, mode="cis_susie", cis_output=cis_output, window=WINDOW, max_effects=MAX_EFFECTS,
        encode_sex=encode_sex, encode_age=False, additional_covariates=["gPCs"],
        use_python_api=True, prior_weights=prior_weights,
    )


def _pip_series(susie_dict) -> pd.Series:
    if GENE not in susie_dict:
        return pd.Series(dtype=float)
    p = susie_dict[GENE]["pip"]
    return p["pip"] if isinstance(p, pd.DataFrame) else pd.Series(p)


def phase_susie() -> int:
    """cellink-env phase: build the PCA-informed prior (cellink.tl) and run SuSiE with and without it."""
    from cellink.tl import build_pca_informed_prior

    if not SCAN_CSV.exists():
        raise FileNotFoundError(f"{SCAN_CSV} not found; run "
                                 f"score_borzoi_full_cis_window_allcategories.py first.")
    if not CATEGORY_MAP_CSV.exists():
        raise FileNotFoundError(f"{CATEGORY_MAP_CSV} not found; run "
                                 f"`--phase categories` (embpy venv) first.")

    print(f"[xcl2_borzoi_sniff_informed_susie/susie] loading {SCAN_CSV} (wide file, may take a moment)")
    scan = pd.read_csv(SCAN_CSV)
    print(f"[xcl2_borzoi_sniff_informed_susie/susie] loaded {scan.shape[0]} variants x {scan.shape[1]} columns")

    cat_map = pd.read_csv(CATEGORY_MAP_CSV)
    missing_cols = set(cat_map["track_col"]) - set(scan.columns)
    if missing_cols:
        raise ValueError(f"{len(missing_cols)} expected track columns are missing from {SCAN_CSV} "
                          f"(e.g. {sorted(missing_cols)[:3]}); scan output and track category map are out of sync.")
    track_categories = cat_map.set_index("track_col")["category"]

    scores = scan.set_index("variant_id")
    prior = build_pca_informed_prior(
        scores, track_categories,
        variance_threshold=VARIANCE_THRESHOLD, max_pcs_per_category=MAX_PCS_PER_CATEGORY,
    )
    print(f"[xcl2_borzoi_sniff_informed_susie/susie] built prior over {len(prior)} variants "
          f"(sum={prior.sum():.6f})")

    hd_sub, encode_sex = _build_hd_sub()
    print(f"[xcl2_borzoi_sniff_informed_susie/susie] n_donors={hd_sub.G.n_obs}, encode_sex={encode_sex}")

    susie_dict_flat, susie_summary_flat = _run_susie(hd_sub, encode_sex, prior_weights=None)
    susie_dict_informed, susie_summary_informed = _run_susie(hd_sub, encode_sex, prior_weights={GENE: prior})

    for label, susie_dict, susie_summary in [
        ("flat/uniform prior", susie_dict_flat, susie_summary_flat),
        ("Borzoi-Sniff-informed prior", susie_dict_informed, susie_summary_informed),
    ]:
        print(f"\n=== {label} ===")
        if GENE not in susie_dict:
            print("  NO credible set for XCL2 (SuSiE did not converge to any CS)")
            continue
        res = susie_dict[GENE]
        print(f"  converged={res['converged']}, niter={res['niter']}")
        sub = susie_summary[susie_summary["phenotype_id"] == GENE] if len(susie_summary) else pd.DataFrame()
        for cs_id, grp in sub.groupby("cs_id"):
            top = grp.loc[grp["pip"].idxmax()]
            print(f"  cs{cs_id}: n_members={len(grp)}, top={top['variant_id']} (pip={top['pip']:.4f})")

    pip_flat = _pip_series(susie_dict_flat)
    pip_informed = _pip_series(susie_dict_informed)

    candidates = CS2_SNPS + CS3_SNPS
    out = pd.DataFrame({
        "variant_id": candidates,
        "credible_set": ["cs2"] * len(CS2_SNPS) + ["cs3"] * len(CS3_SNPS),
        "is_flagship": [v in (CS2_FLAGSHIP, CS3_FLAGSHIP) for v in candidates],
        "pip_flat": pip_flat.reindex(candidates).values,
        "pip_borzoi_sniff_informed": pip_informed.reindex(candidates).values,
    })
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(OUT_CSV, index=False)
    print(f"\n[xcl2_borzoi_sniff_informed_susie/susie] wrote {OUT_CSV}")
    print(out.to_string(index=False))

    for name, flagship in [("cs2", CS2_FLAGSHIP), ("cs3", CS3_FLAGSHIP)]:
        sub_out = out[out["credible_set"] == name]
        flagship_pip = sub_out.loc[sub_out["variant_id"] == flagship, "pip_borzoi_sniff_informed"].iloc[0]
        runner_up = sub_out.loc[sub_out["variant_id"] != flagship, "pip_borzoi_sniff_informed"].max()
        print(f"[{name}] flagship={flagship}: pip_borzoi_sniff_informed={flagship_pip:.4f}, "
              f"next-highest competing member={runner_up:.4f}")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--phase", required=True, choices=["categories", "susie"],
                         help="'categories' (run in the embpy venv): build the Borzoi track-category map. "
                              "'susie' (run in the cellink env): build the PCA-informed prior and run SuSiE.")
    args = parser.parse_args()
    if args.phase == "categories":
        return phase_categories()
    return phase_susie()


if __name__ == "__main__":
    raise SystemExit(main())
