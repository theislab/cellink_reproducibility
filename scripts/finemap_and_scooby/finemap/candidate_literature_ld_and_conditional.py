#!/usr/bin/env python
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "common"))
from cohort_config import DEFAULT_DATA_ROOT, hidata_path  # noqa: E402

from cellink.io import read_zarr_hd  # noqa: E402

N_GENO_PCS = 5
_XCL2 = dict(gene="ENSG00000143185", symbol="XCL2", celltype="T_CD8_EM", cohort="ukb_european")
PAIRS = {
    "cs2cs3_vs_anchor": [
        {**_XCL2, "candidate_variant": "1:168535779:A:C", "literature_variant": "1:168544200:A:G",
         "literature_rsid": "rs61801331"},
        {**_XCL2, "candidate_variant": "1:168543115:A:G", "literature_variant": "1:168544200:A:G",
         "literature_rsid": "rs61801331"},
    ],
    "cs2_vs_cs3": [
        {**_XCL2, "candidate_variant": "1:168535779:A:C", "literature_variant": "1:168543115:A:G",
         "literature_rsid": "rs145612363"},
    ],
}


def main() -> int:
    ap = argparse.ArgumentParser()
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--input", help="CSV of variant pairs")
    src.add_argument("--pairs", choices=sorted(PAIRS), help="built-in variant pairs")
    ap.add_argument("--output", required=True)
    ap.add_argument("--data-root", default=str(DEFAULT_DATA_ROOT))
    args = ap.parse_args()

    rows = pd.read_csv(args.input) if args.input else pd.DataFrame(PAIRS[args.pairs])
    results = []
    hd_cache: dict[str, object] = {}
    expr_cache: dict[tuple[str, str], object] = {}

    for _, r in rows.iterrows():
        gene, symbol, celltype, cohort = r["gene"], r["symbol"], r["celltype"], r["cohort"]
        cand_v, lit_v = r["candidate_variant"], r["literature_variant"]
        lit_rsid = r.get("literature_rsid", "")
        print(f"\n=== {symbol} ({gene}), {cohort}/{celltype}: {cand_v} vs {lit_v} ({lit_rsid}) ===")

        try:
            if cohort not in hd_cache:
                print(f"[candidate_literature_ld] loading shared HiData ({cohort})")
                hd_cache[cohort] = read_zarr_hd(str(hidata_path(cohort, args.data_root)))
            hd = hd_cache[cohort]
            G = hd.G
            if "gPCs" in G.obsm and G.obsm["gPCs"].shape[1] != N_GENO_PCS:
                G = G.copy()
                G.obsm["gPCs"] = G.obsm["gPCs"][:, :N_GENO_PCS]

            if (cohort, celltype) not in expr_cache:
                mask = (hd.C.obs["celltype"] == celltype).to_numpy()
                if mask.any():
                    print(f"[candidate_literature_ld] slicing {celltype} pseudobulk expression ({cohort})")
                    expr_cache[(cohort, celltype)] = hd.C[mask].copy()
                else:
                    print(f"[candidate_literature_ld] {celltype} not in the shared HiData; loading it directly")
                    from hidata_helpers import load_single_celltype_expression

                    expr_cache[(cohort, celltype)] = load_single_celltype_expression(cohort, celltype)
            expr = expr_cache[(cohort, celltype)]

            if cand_v not in G.var_names or lit_v not in G.var_names:
                missing = [v for v in (cand_v, lit_v) if v not in G.var_names]
                print(f"[candidate_literature_ld] SKIP: variant(s) not in genotype panel: {missing}")
                results.append({**r.to_dict(), "status": "variant_not_in_panel", "missing": ";".join(missing)})
                continue

            idx_cand = G.var_names.get_loc(cand_v)
            idx_lit = G.var_names.get_loc(lit_v)
            geno = pd.DataFrame(
                {
                    "candidate": np.asarray(G.X[:, idx_cand]).ravel(),
                    "literature": np.asarray(G.X[:, idx_lit]).ravel(),
                },
                index=G.obs_names,
            )
            for col in ("candidate", "literature"):
                calls = geno[col].where(geno[col] >= 0)
                geno[col] = calls.fillna(calls.mean())
            for i in range(N_GENO_PCS):
                geno[f"gPC{i + 1}"] = G.obsm["gPCs"][:, i]

            mask = ~geno["candidate"].isna() & ~geno["literature"].isna()
            if mask.sum() < 50:
                print(f"[candidate_literature_ld] SKIP: only {mask.sum()} donors with both genotypes")
                results.append({**r.to_dict(), "status": "too_few_donors_geno"})
                continue
            ld_r = np.corrcoef(geno.loc[mask, "candidate"], geno.loc[mask, "literature"])[0, 1]
            print(f"[candidate_literature_ld] LD r={ld_r:.4f}, r^2={ld_r**2:.4f} (n={mask.sum()})")

            if gene not in expr.var_names:
                print(f"[candidate_literature_ld] SKIP: {gene} not in {celltype} expression matrix")
                results.append({**r.to_dict(), "status": "gene_not_in_expression", "ld_r2": ld_r**2})
                continue
            eidx = expr.var_names.get_loc(gene)
            y = pd.DataFrame({"y": np.asarray(expr.X[:, eidx]).ravel()}, index=expr.obs["donor_id"].values)

            merged = geno.join(y, how="inner").dropna()
            if len(merged) < 50:
                print(f"[candidate_literature_ld] SKIP: only {len(merged)} donors with genotype+expression")
                results.append({**r.to_dict(), "status": "too_few_donors_expr", "ld_r2": ld_r**2})
                continue

            pc_cols = [c for c in merged.columns if c.startswith("gPC")]

            def fit(cols):
                X = sm.add_constant(merged[cols + pc_cols])
                return sm.OLS(merged["y"], X).fit()

            m_cand = fit(["candidate"])
            m_lit = fit(["literature"])
            m_joint = fit(["candidate", "literature"])

            out = {
                **r.to_dict(),
                "status": "ok",
                "n_donors": len(merged),
                "ld_r2": ld_r**2,
                "candidate_alone_beta": m_cand.params["candidate"],
                "candidate_alone_p": m_cand.pvalues["candidate"],
                "literature_alone_beta": m_lit.params["literature"],
                "literature_alone_p": m_lit.pvalues["literature"],
                "candidate_joint_beta": m_joint.params["candidate"],
                "candidate_joint_p": m_joint.pvalues["candidate"],
                "literature_joint_beta": m_joint.params["literature"],
                "literature_joint_p": m_joint.pvalues["literature"],
                "candidate_survives_joint": m_joint.pvalues["candidate"] < 5e-8,
                "literature_survives_joint": m_joint.pvalues["literature"] < 5e-8,
            }
            print(f"[candidate_literature_ld] joint p: candidate={out['candidate_joint_p']:.2e}, "
                  f"literature={out['literature_joint_p']:.2e}")
            results.append(out)
        except Exception as exc:  # noqa: BLE001
            print(f"[candidate_literature_ld] ERROR: {exc}")
            results.append({**r.to_dict(), "status": f"error: {exc}"})

    out_df = pd.DataFrame(results)
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(args.output, index=False)
    print(f"\n[candidate_literature_ld] wrote {len(out_df)} rows -> {args.output}")
    n_ok = (out_df["status"] == "ok").sum() if "status" in out_df.columns else 0
    print(f"[candidate_literature_ld] {n_ok} / {len(out_df)} rows fully computed")
    return 0 if n_ok == len(out_df) else 1


if __name__ == "__main__":
    raise SystemExit(main())
