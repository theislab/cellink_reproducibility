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
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "common"))
from hidata_helpers import drop_donors_missing_sex, sex_is_usable  # noqa: E402

from cellink.resources import get_onek1k  # noqa: E402
from cellink.tl.external import run_tensorqtl  # noqa: E402
from hidata import HiData  # noqa: E402

GENE_XCL1 = "ENSG00000143184"
GENE_XCL2 = "ENSG00000143185"
TARGET_GENES = [GENE_XCL1, GENE_XCL2]
N_GENO_PCS = 20

# the 19 XCL1/XCL2 candidates
TARGET_VARIANTS_UKB = [
    "1:168528503:A:G", "1:168532356:C:T", "1:168535491:A:G", "1:168535779:A:C",
    "1:168536795:C:T", "1:168537296:C:T", "1:168539807:A:G", "1:168540749:A:ATAGAC",
    "1:168541324:A:G", "1:168541460:A:AT", "1:168541843:A:G", "1:168541967:C:G",
    "1:168543115:A:G", "1:168544200:A:G", "1:168544315:G:T", "1:168545576:C:T",
    "1:168548146:A:G", "1:168548667:A:G", "1:168559668:C:G",
]


def _irnt(x: np.ndarray) -> np.ndarray:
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


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--data-home", required=True)
    p.add_argument("--celltype", default="CD8 TEM")
    p.add_argument("--window", type=int, default=1_000_000)
    p.add_argument("--out", default="data/finemap/_supplementary/xcl1_xcl2_onek1k_all19_irnt.csv")
    args = p.parse_args()

    hd = get_onek1k(data_home=args.data_home)
    print(f"[onek1k_nominal_irnt] loaded: G={hd.G.shape}, C={hd.C.shape}")

    mask = (hd.C.obs["predicted.celltype.l2"] == args.celltype).to_numpy()
    print(f"[onek1k_nominal_irnt] {mask.sum()} cells of {len(mask)} match celltype '{args.celltype}'")
    C_sub = hd.C[mask].copy()

    genes_present = [g for g in TARGET_GENES if g in C_sub.var_names]
    print(f"[onek1k_nominal_irnt] genes present: {genes_present} (of {TARGET_GENES})")
    if not genes_present:
        print("[onek1k_nominal_irnt] NEITHER gene present; cannot proceed.")
        return 1
    C_sub = C_sub[:, genes_present].copy()

    GRCH38_GENE_COORDS = {
        GENE_XCL1: ("1", 168576605, 168582069),
        GENE_XCL2: ("1", 168540768, 168543997),
    }
    for col in ("chrom", "start", "end"):
        if col not in C_sub.var.columns:
            C_sub.var[col] = pd.Series(index=C_sub.var.index, dtype=object)
    for g in genes_present:
        chrom, start, end = GRCH38_GENE_COORDS[g]
        C_sub.var.loc[g, "chrom"] = chrom
        C_sub.var.loc[g, "start"] = start
        C_sub.var.loc[g, "end"] = end

    X = C_sub.X.toarray() if hasattr(C_sub.X, "toarray") else np.asarray(C_sub.X)
    print("[onek1k_nominal_irnt] applying rank-based inverse-normal transform (IRNT) to expression")
    C_sub.X = np.apply_along_axis(_irnt, 0, X)

    G = hd.G
    chrom = G.var["chrom"].astype(str)
    pos = G.var["pos"].astype("int64")
    region_mask = (chrom == "1") & (pos >= 168_540_768 - args.window - 10_000) & (pos <= 168_582_069 + args.window + 10_000)
    print(f"[onek1k_nominal_irnt] restricting genotype to chr1 cis-window region: "
          f"{G.shape[1]} -> {int(region_mask.sum())} variants")
    G = G[:, region_mask.to_numpy()].copy()

    if "gPCs" in G.obsm:
        gpcs = G.obsm["gPCs"]
        G.obsm["gPCs"] = gpcs.iloc[:, :N_GENO_PCS] if hasattr(gpcs, "iloc") else gpcs[:, :N_GENO_PCS]
    encode_sex = sex_is_usable(G)
    print(f"[onek1k_nominal_irnt] encode_sex={encode_sex}")
    if encode_sex:
        G = drop_donors_missing_sex(G)
    hd_sub = HiData(G=G, C=C_sub, group_id="donor_id")
    n_donors = hd_sub.G.n_obs
    maf_threshold = max(0.001, 5.0 / n_donors)
    geno_pcs_available = "gPCs" in hd_sub.G.obsm

    out_path = Path(args.out)
    work_dir = out_path.parent / f"_work_{out_path.stem}"
    work_dir.mkdir(parents=True, exist_ok=True)
    prefix = str(work_dir / "onek1k_xcl1_xcl2_nominal")
    print(f"[onek1k_nominal_irnt] running cis_nominal on {len(genes_present)} gene(s), n_donors={n_donors}")
    cis_qtl_pairs, _, _ = run_tensorqtl(
        hd_sub,
        mode="cis_nominal",
        window=args.window,
        prefix=prefix,
        encode_sex=encode_sex,
        encode_age=False,
        maf_threshold=maf_threshold,
        additional_covariates=["gPCs"] if geno_pcs_available else None,
        use_python_api=True,
    )
    shutil.rmtree(work_dir, ignore_errors=True)

    cis_qtl_pairs["chrom_pos"] = cis_qtl_pairs["variant_id"].map(_chrom_pos)
    target_chrom_pos = {_chrom_pos(v): v for v in TARGET_VARIANTS_UKB}

    rows = []
    for chrom_pos, ukb_vid in target_chrom_pos.items():
        sub = cis_qtl_pairs[cis_qtl_pairs["chrom_pos"] == chrom_pos]
        if sub.empty:
            print(f"[onek1k_nominal_irnt] {ukb_vid}: NOT tested in OneK1K's own cis window/MAF filter")
            continue
        for _, r in sub.iterrows():
            gene_name = "XCL1" if r["phenotype_id"] == GENE_XCL1 else "XCL2"
            rows.append({
                "variant_id": ukb_vid,
                "gene": gene_name,
                "onek1k_variant_id": r["variant_id"],
                "slope_irnt": r["slope"],
                "pval_irnt": r["pval_nominal"],
                "af": r["af"],
                "ma_count": r["ma_count"],
            })

    out_df = pd.DataFrame(rows).sort_values(["variant_id", "gene"]).reset_index(drop=True)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(out_path, index=False)
    print(f"[onek1k_nominal_irnt] wrote {len(out_df)} rows -> {out_path}")
    pd.set_option("display.width", 200)
    print(out_df.to_string(index=False))

    anchor = out_df[out_df["variant_id"] == "1:168544200:A:G"]
    if len(anchor):
        print("\n[onek1k_nominal_irnt] anchor (rs61801331), IRNT'd slopes now directly SD-comparable to UKB/G&H:")
        print(anchor[["gene", "slope_irnt", "pval_irnt"]].to_string(index=False))

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
