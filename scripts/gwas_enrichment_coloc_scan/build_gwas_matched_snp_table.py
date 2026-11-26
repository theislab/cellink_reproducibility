#!/usr/bin/env python
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from gwas_traits import DISEASE_N_SAMPLES, DISEASE_TRAITS  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
EQTL_ROOT = ROOT / "results" / "eqtl"
SUMSTATS_DIR = ROOT / "results" / "gwas_enrichment" / "disease_sumstats"
OUT_DIR = ROOT / "results" / "gwas_enrichment" / "matched_snp_tables"

QUANTITATIVE_TRAITS = {"FEV1FVC", "FastingGlucose", "IntraocularPressure"}
CC_PRIOR_SD = 0.2
QUANT_PRIOR_SD = 0.15

REPRESENTATIVE_CELLTYPE = {
    "ukb_european": "B_exhausted",
    "gh_combined": "B_exhausted",
    "gh_bangladeshi": "B_exhausted",
    "gh_pakistani": "B_exhausted",
}


def _cohort_variant_universe(cohort: str) -> pd.DataFrame:
    celltype = REPRESENTATIVE_CELLTYPE.get(cohort)
    candidates = [celltype] if celltype else []
    candidates += [d.name for d in sorted((EQTL_ROOT / cohort).iterdir()) if d.is_dir()]
    for ct in candidates:
        f = EQTL_ROOT / cohort / ct / "tensorqtl.parquet"
        if f.exists():
            df = pd.read_parquet(f, columns=["variant_id", "maf"]).drop_duplicates(subset=["variant_id"])
            split = df["variant_id"].str.split(":", n=3, expand=True)
            df["chrom"] = split[0]
            df["pos"] = split[1].astype(np.int64)
            df["a0"] = split[2]
            df["a1"] = split[3]
            print(f"[stageA] {cohort} variant universe from {ct}: {len(df):,} unique variants", flush=True)
            return df.drop_duplicates(subset=["chrom", "pos"])
        print(f"[stageA] {cohort}/{ct} has no tensorqtl.parquet, trying next celltype", flush=True)
    raise FileNotFoundError(f"No tensorqtl.parquet found for any celltype under {cohort}")


def sdy_est(se: np.ndarray, maf: np.ndarray, n: int) -> float:
    """coloc's sdY.est: lm(2*N*maf*(1-maf) ~ 1/var(beta) - 1), sqrt of the slope."""
    keep = (maf > 0) & (maf < 1)
    oneover = 1.0 / se[keep] ** 2
    nvx = 2.0 * n * maf[keep] * (1.0 - maf[keep])
    coef = float(np.sum(oneover * nvx) / np.sum(oneover * oneover))
    if coef < 0:
        raise ValueError("sdY estimate is negative")
    return float(np.sqrt(coef))


def beta_se_from_odds_ratio(gwas: pd.DataFrame, trait: str) -> pd.DataFrame:
    """Fill missing beta with ln(OR) and missing SE from the 95% CI, (ln u - ln l) / (2 * 1.96)."""
    for col in ("beta", "standard_error"):
        if col not in gwas:
            gwas[col] = np.nan
    n_beta, n_se = int(gwas["beta"].isna().sum()), int(gwas["standard_error"].isna().sum())
    if "odds_ratio" in gwas:
        oratio = gwas["odds_ratio"].where(gwas["odds_ratio"] > 0)
        gwas["beta"] = gwas["beta"].fillna(np.log(oratio))
    if {"ci_lower", "ci_upper"} <= set(gwas.columns):
        lo, up = gwas["ci_lower"].where(gwas["ci_lower"] > 0), gwas["ci_upper"].where(gwas["ci_upper"] > 0)
        gwas["standard_error"] = gwas["standard_error"].fillna((np.log(up) - np.log(lo)) / (2 * 1.96))
    filled_b, filled_se = n_beta - int(gwas["beta"].isna().sum()), n_se - int(gwas["standard_error"].isna().sum())
    if filled_b or filled_se:
        print(f"[stageA] {trait}: beta from odds ratio for {filled_b:,} rows, SE from 95% CI for {filled_se:,} rows",
              flush=True)
    return gwas.drop(columns=[c for c in ("odds_ratio", "ci_lower", "ci_upper") if c in gwas])


def trait_prior(trait: str, matched: pd.DataFrame) -> dict:
    if trait not in QUANTITATIVE_TRAITS:
        return {"trait": trait, "type": "cc", "sdY": np.nan, "prior_var2": CC_PRIOR_SD**2}
    sdy = sdy_est(matched["se_gwas"].to_numpy(float), matched["maf"].to_numpy(float), DISEASE_N_SAMPLES[trait])
    return {"trait": trait, "type": "quant", "sdY": sdy, "prior_var2": (QUANT_PRIOR_SD * sdy) ** 2}


def build_one(cohort: str, trait: str, universe: pd.DataFrame) -> dict:
    accession = DISEASE_TRAITS["ukb"][trait]
    sumstats_path = next(SUMSTATS_DIR.glob(f"{trait}.{accession}.tsv.gz"), None)
    if sumstats_path is None:
        raise FileNotFoundError(f"No downloaded sumstats for {trait} ({accession}) under {SUMSTATS_DIR}")
    out_path = OUT_DIR / cohort / f"{trait}.parquet"
    out_path.parent.mkdir(parents=True, exist_ok=True)

    header = set(pd.read_csv(sumstats_path, sep="\t", nrows=0).columns)
    usecols = ["chromosome", "base_pair_location", "effect_allele", "other_allele"]
    usecols += [c for c in ("beta", "standard_error", "odds_ratio", "ci_lower", "ci_upper") if c in header]
    gwas = beta_se_from_odds_ratio(pd.read_csv(sumstats_path, sep="\t", usecols=usecols, dtype={"chromosome": str}), trait)
    gwas = gwas.dropna(subset=["beta", "standard_error", "base_pair_location"])
    bad_se = ~(np.isfinite(gwas["standard_error"]) & (gwas["standard_error"] > 0))
    n_bad_se = int(bad_se.sum())
    gwas = gwas[~bad_se]
    print(f"[stageA] {trait}: dropped {n_bad_se:,} GWAS rows with standard_error <= 0 or non-finite", flush=True)
    gwas["base_pair_location"] = gwas["base_pair_location"].astype(np.int64)
    gwas["effect_allele"] = gwas["effect_allele"].str.upper()
    gwas["other_allele"] = gwas["other_allele"].str.upper()

    merged = universe.merge(
        gwas, left_on=["chrom", "pos"], right_on=["chromosome", "base_pair_location"], how="inner"
    )
    same_orient = (merged["a0"] == merged["other_allele"]) & (merged["a1"] == merged["effect_allele"])
    flip_orient = (merged["a0"] == merged["effect_allele"]) & (merged["a1"] == merged["other_allele"])
    matched = merged[same_orient | flip_orient].copy()
    matched["beta_gwas"] = np.where(same_orient[same_orient | flip_orient], matched["beta"], -matched["beta"])
    matched["se_gwas"] = matched["standard_error"]
    out = matched[["chrom", "pos", "a0", "a1", "maf", "beta_gwas", "se_gwas"]].drop_duplicates(subset=["chrom", "pos"])
    out.to_parquet(out_path, index=False)
    print(f"[stageA] {cohort}/{trait}: {len(gwas):,} GWAS rows x {len(universe):,} cohort variants "
          f"-> {len(out):,} matched SNPs -> {out_path}", flush=True)
    prior = trait_prior(trait, out)
    print(f"[stageA] {trait}: type={prior['type']} sdY={prior['sdY']:.4f} prior_var2={prior['prior_var2']:.5f}", flush=True)
    return {**prior, "n_matched": len(out), "n_dropped_se": n_bad_se}


def main() -> int:
    global EQTL_ROOT, SUMSTATS_DIR, OUT_DIR
    p = argparse.ArgumentParser()
    p.add_argument("--cohort", required=True)
    p.add_argument("--trait", nargs="+", default=None)
    p.add_argument("--all-traits", action="store_true")
    p.add_argument("--results-root", default=str(ROOT / "results"))
    args = p.parse_args()
    results_root = Path(args.results_root)
    EQTL_ROOT = results_root / "eqtl"
    SUMSTATS_DIR = results_root / "gwas_enrichment" / "disease_sumstats"
    OUT_DIR = results_root / "gwas_enrichment" / "matched_snp_tables"

    traits = list(DISEASE_TRAITS["ukb"]) if args.all_traits else args.trait
    universe = _cohort_variant_universe(args.cohort)

    ok, failed, priors = [], [], []
    for trait in traits:
        try:
            priors.append(build_one(args.cohort, trait, universe))
            ok.append(trait)
        except Exception as e:  # noqa: BLE001
            print(f"[stageA][FAIL] {args.cohort}/{trait}: {e}", flush=True)
            failed.append(trait)
    priors_path = results_root / "gwas_enrichment" / "coloc_scan" / args.cohort / "trait_priors.csv"
    priors_path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(priors).to_csv(priors_path, index=False)
    print(f"[stageA] trait priors -> {priors_path}", flush=True)
    print(f"[stageA] done: ok={len(ok)} failed={len(failed)} ({failed})", flush=True)
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
