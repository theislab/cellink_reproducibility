from __future__ import annotations

import argparse
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

MAPPING = [
    ("Monocyte_CD14", "CD14 Mono", "clean", "direct label correspondence"),
    ("Monocyte_CD16", "CD16 Mono", "clean", "direct label correspondence"),
    ("T_CD8_CM", "CD8 TCM", "clean", "direct label correspondence"),
    ("B_naive", "B naive", "clean", "direct label correspondence"),
    ("T_CD4_naive", "CD4 Naive", "clean", "direct label correspondence"),
    ("T_CD8_naive", "CD8 Naive", "clean", "direct label correspondence"),
    ("T_CD4_Treg", "Treg", "clean", "direct label correspondence"),
    ("NK_CD56bright", "NK_CD56bright", "clean", "direct label correspondence"),
    ("T_CD4_CM", "CD4 TCM", "clean", "direct label correspondence"),
    ("T_CD4_EM", "CD4 TEM", "clean", "direct label correspondence"),
    ("T_CD4_CTL", "CD4 CTL", "clean", "direct label correspondence"),
    ("T_CD8_EM", "CD8 TEM", "clean", "direct label correspondence"),
    ("T_MAIT", "MAIT", "clean", "direct label correspondence"),
    ("T_gd", "gdT", "clean", "direct label correspondence"),
    ("pDC", "pDC", "clean", "direct label correspondence"),
    ("cDC2", "cDC2", "clean", "direct label correspondence"),
    ("NK_CD16", "NK", "approximate",
     "no separate label"),
    ("T_CD8_EMRA", "CD8 TEM", "approximate",
     "no EMRA-specific OneK1K category"),
    ("B_memory_IGHMlow", "B memory", "approximate",
     "approximate"),
    # four cell types unmapped
]

ALL_PROJECT_CELLTYPES = [
    "Basophil", "B_CD5", "B_exhausted", "B_memory_IGHMhigh", "B_memory_IGHMlow", "B_naive", "cDC2",
    "Monocyte_CD14", "Monocyte_CD16", "NK_CD16", "NK_CD56bright", "pDC", "T_CD4_CM", "T_CD4_CTL",
    "T_CD4_EM", "T_CD4_naive", "T_CD4_Treg", "T_CD8_CM", "T_CD8_EM", "T_CD8_EMRA", "T_CD8_naive",
    "T_gd", "T_MAIT",
]

QC_THRESHOLD = 100


def _read_categorical(grp: h5py.Group, name: str) -> np.ndarray:
    node = grp[name]
    if isinstance(node, h5py.Group):
        codes = node["codes"][:]
        cats = node["categories"][:]
        cats = np.array([c.decode() if isinstance(c, bytes) else c for c in cats])
        return np.asarray(pd.Categorical.from_codes(codes, categories=cats).astype(str))
    arr = node[:]
    return np.array([x.decode() if isinstance(x, bytes) else x for x in arr])


def compute_onek1k_per_celltype_qc(h5ad_path: Path) -> pd.DataFrame:
    with h5py.File(h5ad_path, "r") as f:
        donor = _read_categorical(f["obs"], "donor_id")
        celltype = _read_categorical(f["obs"], "predicted.celltype.l2")
    df = pd.DataFrame({"donor": donor, "celltype": celltype})
    per_donor_counts = df.groupby(["celltype", "donor"]).size().rename("n_cells").reset_index()
    summary = per_donor_counts.groupby("celltype").agg(
        n_donors_with_any_cell=("donor", "nunique"),
        n_donors_ge10_cells=("n_cells", lambda s: int((s >= 10).sum())),
    ).reset_index()
    return summary


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--h5ad", default=str(
        Path(__file__).resolve().parents[3] / "data" / "external" / "onek1k_cellink_data"
        / "onek1k" / "onek1k_cellxgene.h5ad"))
    p.add_argument("--out", default=str(
        Path(__file__).resolve().parents[3] / "results" / "finemap" / "_supplementary"
        / "onek1k_celltype_mapping_and_qc.csv"))
    args = p.parse_args()

    qc = compute_onek1k_per_celltype_qc(Path(args.h5ad))
    qc_map = qc.set_index("celltype")["n_donors_ge10_cells"].to_dict()
    n_total_donors = int(pd.Series(qc["n_donors_with_any_cell"]).max())
    print(f"[onek1k_qc] {n_total_donors} total OneK1K donors; {len(qc)} raw celltype.l2 labels present")

    rows = []
    for project_ct in ALL_PROJECT_CELLTYPES:
        match = next((m for m in MAPPING if m[0] == project_ct), None)
        if match is None:
            rows.append({"project_celltype": project_ct, "onek1k_celltype_l2": None,
                         "mapping_quality": "unmapped", "note": "no defensible single-population match",
                         "n_onek1k_donors_ge10_cells": 0, "passes_100_donor_gate": False})
            continue
        _, onek1k_label, quality, note = match
        n = qc_map.get(onek1k_label, 0)
        rows.append({"project_celltype": project_ct, "onek1k_celltype_l2": onek1k_label,
                     "mapping_quality": quality, "note": note,
                     "n_onek1k_donors_ge10_cells": n, "passes_100_donor_gate": n >= QC_THRESHOLD})

    out = pd.DataFrame(rows)
    pd.set_option("display.width", 200)
    print(out.to_string(index=False))
    n_mapped = out["onek1k_celltype_l2"].notna().sum()
    print(f"\n{n_mapped} of {len(ALL_PROJECT_CELLTYPES)} project celltypes have a usable OneK1K correspondence "
          f"({(out['mapping_quality'] == 'clean').sum()} clean, {(out['mapping_quality'] == 'approximate').sum()} "
          f"approximate); {len(ALL_PROJECT_CELLTYPES) - n_mapped} left unmapped on purpose.")
    print(f"{int(out['passes_100_donor_gate'].sum())} of those pass the >=100-donor gate.")

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out, index=False)
    print(f"\nwrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
