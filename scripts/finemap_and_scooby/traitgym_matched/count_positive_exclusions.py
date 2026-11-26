from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import match_controls as mc  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out-dir", default=str(mc.OUT))
    out = Path(parser.parse_args().out_dir)

    pool = pd.read_parquet(out / "pool.parquet")
    pos = pool[pool["label"]].copy()
    V = pos.merge(mc.load_vep(out), on=["chrom", "pos", "ref", "alt"], how="inner")
    V["allele_key"] = np.where(V["ref"] < V["alt"], V["ref"] + V["alt"], V["alt"] + V["ref"])
    ld = mc.load_panukb_ldscore()[["chrom", "pos", "allele_key"]].assign(has_ld=True)
    V = V.merge(ld, on=["chrom", "pos", "allele_key"], how="left")
    V["has_ld"] = V["has_ld"].fillna(False).astype(bool)
    V = mc.add_cre_consequences(V.drop(columns="allele_key").reset_index(drop=True))
    target = V["consequence"].isin(mc.TARGET_CONSEQUENCES)
    matched = pd.read_parquet(out / "matched.parquet", columns=["label", "gene"])
    kept = matched[matched["label"]]

    res = pd.DataFrame([
        ("positives_pip_gt_0p9", len(pos)),
        ("positives_vep_annotated", len(V)),
        ("coding_or_splice_excluded", int((~target).sum())),
        ("no_panukb_ld_score_excluded", int((target & ~V["has_ld"]).sum())),
        ("annotated_for_matching", int((target & V["has_ld"]).sum())),
        ("subsampled_in_matching", int((target & V["has_ld"]).sum() - len(kept))),
        ("positives_matched", len(kept)),
        ("genes_matched", kept["gene"].nunique()),
    ], columns=["metric", "value"])
    res.to_csv(out / "positive_exclusions.csv", index=False)
    print(res.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
