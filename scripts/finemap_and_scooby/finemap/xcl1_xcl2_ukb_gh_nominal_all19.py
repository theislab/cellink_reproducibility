#!/usr/bin/env python
from __future__ import annotations

import sys
import types
import importlib.abc
import importlib.machinery

_STUB_MODULES = {"dask_ml"}


class _StubFinder(importlib.abc.MetaPathFinder):
    def find_spec(self, fullname, path, target=None):
        if fullname in _STUB_MODULES or fullname.startswith("dask_ml."):
            return importlib.machinery.ModuleSpec(fullname, _StubLoader())
        return None


class _StubLoader(importlib.abc.Loader):
    def create_module(self, spec):
        mod = types.ModuleType(spec.name)
        mod.__path__ = []
        return mod

    def exec_module(self, module):
        pass


sys.meta_path.insert(0, _StubFinder())

import argparse
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "common"))
from cohort_config import DEFAULT_DATA_ROOT  # noqa: E402
from hidata_helpers import drop_donors_missing_sex, load_hidata_for_celltype, sex_is_usable  # noqa: E402

from hidata import HiData  # noqa: E402
from cellink.tl.external import run_tensorqtl  # noqa: E402

GENE_XCL1 = "ENSG00000143184"
GENE_XCL2 = "ENSG00000143185"
TARGET_GENES = [GENE_XCL1, GENE_XCL2]
N_GENO_PCS = 20  # as in run_eqtl_tool.py

DEFAULT_COHORTS = ["ukb_european", "gh_pakistani", "gh_bangladeshi"]
DEFAULT_CELLTYPE = "T_CD8_EM"  # this study's celltype_2 label for CD8 TEM; identical across UKB and both G&H sub-cohorts

# Same 19 candidates as xcl1_xcl2_ukb_gh_nominal_all19.csv (cs1 anchor + cs2's 7 tied + cs3's 9 tied + 2 flanking members) in UKB chrom:pos:ref:alt naming, which matches both G&H sub-cohorts' variant_id convention directly, so no cross-cohort remapping is needed (unlike OneK1K).
TARGET_VARIANTS_UKB = [
    "1:168528503:A:G", "1:168532356:C:T", "1:168535491:A:G", "1:168535779:A:C",
    "1:168536795:C:T", "1:168537296:C:T", "1:168539807:A:G", "1:168540749:A:ATAGAC",
    "1:168541324:A:G", "1:168541460:A:AT", "1:168541843:A:G", "1:168541967:C:G",
    "1:168543115:A:G", "1:168544200:A:G", "1:168544315:G:T", "1:168545576:C:T",
    "1:168548146:A:G", "1:168548667:A:G", "1:168559668:C:G",
]


def _irnt(x: np.ndarray) -> np.ndarray:
    """Inverse rank-normal transform (matches run_eqtl_tool.py's `_irnt`)."""
    from scipy.stats import norm, rankdata

    ranks = rankdata(x, method="average", nan_policy="omit")
    n = np.sum(~np.isnan(x))
    p = (ranks - 0.5) / n
    out = np.full_like(x, np.nan, dtype=float)
    mask = ~np.isnan(x)
    out[mask] = norm.ppf(p[mask])
    return out


def _chrom_pos(variant_id: str) -> str:
    """Robust to 'chrom:pos:a0:a1' vs 'chrom_pos_a0_a1' naming; matches on chrom+pos only."""
    parts = str(variant_id).replace(":", "_").split("_")
    return f"{parts[0]}_{parts[1]}"


def run_one_cohort(cohort: str, celltype: str, data_root: str, window: int) -> pd.DataFrame:
    print(f"[xcl1_xcl2_ukb_gh_nominal] === {cohort} / {celltype} ===")
    hd_ct = load_hidata_for_celltype(cohort, celltype, data_root)
    C_sub = hd_ct.C
    n_donors_total = C_sub.n_obs
    n_donors_ge10cells = int((C_sub.obs["n_cells"].to_numpy() >= 10).sum()) if "n_cells" in C_sub.obs else n_donors_total
    print(f"[xcl1_xcl2_ukb_gh_nominal] {cohort}: {n_donors_total} pseudobulk donors, "
          f"{n_donors_ge10cells} with >=10 cells for {celltype}")

    genes_present = [g for g in TARGET_GENES if g in C_sub.var_names]
    print(f"[xcl1_xcl2_ukb_gh_nominal] {cohort}: genes present {genes_present} (of {TARGET_GENES})")
    if not genes_present:
        print(f"[xcl1_xcl2_ukb_gh_nominal] {cohort}: NEITHER gene present; skipping cohort.")
        return pd.DataFrame()
    C_sub = C_sub[:, genes_present].copy()

    X = C_sub.X.toarray() if hasattr(C_sub.X, "toarray") else np.asarray(C_sub.X)
    X = np.asarray(X)  # materialize dask-backed X, if any
    print(f"[xcl1_xcl2_ukb_gh_nominal] {cohort}: applying rank-based inverse-normal transform (IRNT) to expression")
    C_sub.X = np.apply_along_axis(_irnt, 0, X)

    starts = C_sub.var["start"].astype(float)
    ends = C_sub.var["end"].astype(float)
    region_lo = int(starts.min()) - window - 10_000
    region_hi = int(ends.max()) + window + 10_000

    G = hd_ct.G
    chrom = G.var["chrom"].astype(str)
    pos = pd.to_numeric(G.var["pos"], errors="coerce")
    region_mask = (chrom == "1") & (pos >= region_lo) & (pos <= region_hi)
    print(f"[xcl1_xcl2_ukb_gh_nominal] {cohort}: restricting genotype to chr1 cis-window region "
          f"[{region_lo}, {region_hi}]: {G.shape[1]} -> {int(region_mask.sum())} variants")
    G = G[:, region_mask.to_numpy()].copy()

    if "gPCs" in G.obsm:
        gpcs = G.obsm["gPCs"]
        G.obsm["gPCs"] = gpcs.iloc[:, :N_GENO_PCS] if hasattr(gpcs, "iloc") else gpcs[:, :N_GENO_PCS]
    encode_sex = sex_is_usable(G)
    print(f"[xcl1_xcl2_ukb_gh_nominal] {cohort}: encode_sex={encode_sex}")
    if encode_sex:
        G = drop_donors_missing_sex(G)
    G.obs["donor_id"] = G.obs_names.values

    hd_sub = HiData(G=G, C=C_sub, group_id="donor_id")
    n_donors = hd_sub.G.n_obs
    maf_threshold = max(0.001, 5.0 / n_donors)
    geno_pcs_available = "gPCs" in hd_sub.G.obsm
    print(f"[xcl1_xcl2_ukb_gh_nominal] {cohort}: n_donors={n_donors} (after sex-covariate filtering), "
          f"maf_threshold={maf_threshold:.5f}, geno_pcs_available={geno_pcs_available}")

    with tempfile.TemporaryDirectory() as tmpdir:
        prefix = str(Path(tmpdir) / f"xcl1_xcl2_nominal_{cohort}")
        print(f"[xcl1_xcl2_ukb_gh_nominal] {cohort}: running cis_nominal on {len(genes_present)} gene(s)")
        res = run_tensorqtl(
            hd_sub,
            mode="cis_nominal",
            window=window,
            prefix=prefix,
            encode_sex=encode_sex,
            encode_age=False,
            maf_threshold=maf_threshold,
            additional_covariates=["gPCs"] if geno_pcs_available else None,
            use_python_api=True,
        )
    cis_qtl_pairs = res[0] if isinstance(res, tuple) else res

    cis_qtl_pairs = cis_qtl_pairs.copy()
    cis_qtl_pairs["chrom_pos"] = cis_qtl_pairs["variant_id"].map(_chrom_pos)
    target_chrom_pos = {_chrom_pos(v): v for v in TARGET_VARIANTS_UKB}

    rows = []
    for chrom_pos, target_vid in target_chrom_pos.items():
        sub = cis_qtl_pairs[cis_qtl_pairs["chrom_pos"] == chrom_pos]
        if sub.empty:
            print(f"[xcl1_xcl2_ukb_gh_nominal] {cohort}: {target_vid} NOT tested "
                  f"(outside cis window/MAF filter, or not genotyped)")
            continue
        for _, r in sub.iterrows():
            gene_name = "XCL1" if r["phenotype_id"] == GENE_XCL1 else "XCL2"
            rows.append({
                "cohort": cohort,
                "variant_id": target_vid,
                "gene": gene_name,
                "slope": r["slope"],
                "pval": r["pval_nominal"],
                "af": r["af"],
            })

    return pd.DataFrame(rows)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohorts", nargs="+", default=DEFAULT_COHORTS, choices=DEFAULT_COHORTS)
    ap.add_argument("--celltype", default=DEFAULT_CELLTYPE)
    ap.add_argument("--data-root", default=str(DEFAULT_DATA_ROOT))
    ap.add_argument("--window", type=int, default=1_000_000)
    ap.add_argument("--out", default=str(Path(__file__).resolve().parents[3] / "results" / "finemap" / "_supplementary"
                                         / "xcl1_xcl2_ukb_gh_nominal_all19.csv"))
    args = ap.parse_args()

    all_rows = []
    for cohort in args.cohorts:
        df = run_one_cohort(cohort, args.celltype, args.data_root, args.window)
        if not df.empty:
            all_rows.append(df)

    if not all_rows:
        print("[xcl1_xcl2_ukb_gh_nominal] no results for any cohort; nothing written.")
        return 1

    out_df = pd.concat(all_rows, ignore_index=True)
    cohort_order = {c: i for i, c in enumerate(args.cohorts)}
    out_df["_cohort_order"] = out_df["cohort"].map(cohort_order)
    out_df = (
        out_df.sort_values(["_cohort_order", "variant_id", "gene"])
        .drop(columns="_cohort_order")
        .reset_index(drop=True)
    )
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(out_path, index=False)
    print(f"[xcl1_xcl2_ukb_gh_nominal] wrote {len(out_df)} rows -> {out_path}")

    pd.set_option("display.width", 200)
    anchor = out_df[out_df["variant_id"] == "1:168544200:A:G"]
    if len(anchor):
        print("\n[xcl1_xcl2_ukb_gh_nominal] anchor (rs61801331) slopes/P-values by cohort:")
        print(anchor[["cohort", "gene", "slope", "pval"]].to_string(index=False))

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
