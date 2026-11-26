#!/usr/bin/env python
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
OUT_PATH = ROOT / "results" / "finemap" / "_borzoi_auprc_baseline" / "celltype_borzoi_track_mapping.csv"

MAPPING = [
    ("Monocyte_CD14", "RNA:CD14-positive monocyte", "clean",
     "Exact biosample match: Borzoi's own track is literally CD14-positive monocyte."),
    ("Monocyte_CD16", "RNA:CD14-positive monocyte", "parent_lineage",
     "No CD16+ (non-classical) monocyte track exists in Borzoi's RNA panel; only one monocyte "
     "track exists at all (CD14-positive/classical). Used as the nearest available myeloid-lineage "
     "parent."),
    ("NK_CD16", "RNA:natural killer cell male adult (37 years)", "parent_lineage",
     "No CD16-specific NK track exists. Two NK tracks exist in total: 'natural killer cell' and "
     "'immature natural killer cell'. CD16+ NK (the dominant circulating NK subset, mostly CD56dim) "
     "is the more mature/cytotoxic NK population, so the plain (non-'immature') NK track is the "
     "better-justified pick of the two."),
    ("NK_CD56bright", "RNA:immature natural killer cell", "parent_lineage",
     "No CD56bright-specific NK track exists. CD56bright NK cells are the less cytotoxic, more "
     "cytokine-producing, developmentally less mature NK subset relative to CD56dim/CD16+ NK; "
     "the 'immature natural killer cell' track is the better-justified pick of the two available "
     "NK tracks for this specific population, on that biological basis (not a guess)."),
    ("cDC2", None, "no_match",
     "No dendritic-cell RNA track of any kind exists in Borzoi's 1,543-track RNA panel (checked "
     "directly against all 701 unique descriptions); excluded from the track-matched comparison "
     "rather than force-matched to an unrelated myeloid progenitor/monocyte track."),
    ("pDC", None, "no_match",
     "Same as cDC2: no dendritic-cell RNA track exists at all. Excluded."),
    ("T_CD4_naive", "RNA:naive thymus-derived CD4-positive, alpha-beta T cell", "clean",
     "Exact biosample match."),
    ("T_CD4_CM", "RNA:CD4-positive, alpha-beta memory T cell", "parent_lineage",
     "Borzoi's CD4 panel only distinguishes naive vs. one generic 'memory' track (no central- vs. "
     "effector-memory split); this is the nearest available match, same track as T_CD4_EM below."),
    ("T_CD4_EM", "RNA:CD4-positive, alpha-beta memory T cell", "parent_lineage",
     "Same generic CD4 memory track as T_CD4_CM; Borzoi's panel cannot distinguish CM from EM."),
    ("T_CD4_Treg", "RNA:CD4-positive, CD25-positive, alpha-beta regulatory T cell", "clean",
     "Exact biosample match (CD25+ is the canonical Treg marker used in the track's own name)."),
    ("T_CD4_CTL", "RNA:activated CD4-positive, alpha-beta T cell male adult (20 years) treated with anti-CD3 and anti-CD28 coated beads", "parent_lineage",
     "No CD4-cytotoxic-lymphocyte-specific track exists. CD4 CTLs are an activated/effector-like "
     "CD4 state, so the in-vitro anti-CD3/CD28-activated CD4 T-cell track is the closest available "
     "functional-state match to a real CTL phenotype (vs. the resting/unstimulated generic CD4 "
     "track); explicitly an approximation, not a literal CTL marker match."),
    ("T_CD8_naive", "RNA:naive thymus-derived CD8-positive, alpha-beta T cell", "clean",
     "Exact biosample match."),
    ("T_CD8_CM", "RNA:CD8-positive, alpha-beta memory T cell", "parent_lineage",
     "Borzoi's CD8 panel only distinguishes naive vs. one generic 'memory' track (no CM/EM/EMRA "
     "split); nearest available match, same track as T_CD8_EM below."),
    ("T_CD8_EM", "RNA:CD8-positive, alpha-beta memory T cell", "parent_lineage",
     "Same generic CD8 memory track as T_CD8_CM."),
    ("T_CD8_EMRA", "RNA:CD8-positive, alpha-beta memory T cell", "parent_lineage",
     "EMRA (terminally-differentiated effector memory, CD45RA-re-expressing) is the least well "
     "represented of the three CD8-memory subtypes by this generic track; flagged as the "
     "weakest-justified 'parent_lineage' pick in this table, kept rather than dropped since it is "
     "still the closest lineage (CD8 memory, not CD8 naive) available."),
    ("T_MAIT", "RNA:T-cell male adult (42 years)", "parent_lineage",
     "MAIT cells are innate-like, largely CD4/CD8-unrestricted T cells with no dedicated Borzoi "
     "track. The plain, lineage-unspecified 'T-cell' track (not the CD4- or CD8-specific ones) is "
     "the nearest available match on that basis."),
    ("T_gd", "RNA:T-cell male adult (42 years)", "parent_lineage",
     "Gamma-delta T cells are also largely CD4/CD8-unrestricted with no dedicated track; same "
     "generic 'T-cell' track as T_MAIT, for the same reason."),
    ("B_naive", "RNA:naive B cell", "clean",
     "Exact biosample match."),
    ("B_memory_IGHMlow", "RNA:IgD-negative memory B cell", "parent_lineage",
     "IGHM-low memory B cells are the class-switched memory population (IgM/IgD down, "
     "consistent with 'IgD-negative'); the closest available match of the two B-cell-adjacent "
     "tracks on that basis."),
    ("B_memory_IGHMhigh", "RNA:naive B cell", "parent_lineage",
     "IGHM-high memory B cells are the UNSWITCHED memory population (IgM/IgD co-expressed, like "
     "naive B cells); transcriptionally closer to the naive-B track than to the 'IgD-negative "
     "(switched) memory B cell' track, which represents the opposite (switched) phenotype. This is "
     "a real, checkable immunological judgment call, not an arbitrary pick; flagged as such."),
    ("B_CD5", "RNA:B cell male adult (37 years)", "parent_lineage",
     "CD5+ B cells (a rare human B1-like/regulatory subset) have no dedicated track; the plain, "
     "subset-unspecified 'B cell' track is the nearest available parent lineage."),
    ("B_exhausted", "RNA:IgD-negative memory B cell", "parent_lineage",
     "Exhausted/atypical memory B cells are typically IgD-negative, class-switch-like in phenotype "
     "(though not literally the same population as conventional switched memory B); the "
     "'IgD-negative memory B cell' track is the closest available approximation, flagged as such."),
    ("Basophil", None, "no_match",
     "No basophil (or any granulocyte) RNA track of any kind exists in Borzoi's RNA panel; "
     "excluded from the track-matched comparison rather than force-matched."),
]


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", default=str(OUT_PATH))
    out_path = Path(parser.parse_args().out)
    rows = [{"celltype": ct, "borzoi_track_description": desc, "match_quality": q, "justification": j}
            for ct, desc, q, j in MAPPING]
    df = pd.DataFrame(rows)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_path, index=False)
    print(f"[build_celltype_track_mapping] {len(df)} celltypes mapped -> {out_path}")
    print(df["match_quality"].value_counts())
    no_match = df[df["match_quality"] == "no_match"]["celltype"].tolist()
    print(f"\nNO real Borzoi RNA track exists for: {no_match}; these celltypes' rows will be "
          f"EXCLUDED from the track-matched AUPRC, not force-matched.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
