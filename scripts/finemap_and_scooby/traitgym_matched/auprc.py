#!/usr/bin/env python
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm
from sklearn.metrics import average_precision_score

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "finemap"))
from build_fig2bc_expanded_complete import EXPANDED_ROOT, ROOT, load_celltype_to_col, load_trackmatched_lookup  # noqa: E402
from scooby_borzoi_convergence_lib import COVERAGE_MIN, write_coverage  # noqa: E402

OUT = EXPANDED_ROOT.parent / "traitgym_matched"
KEY = ["celltype", "gene", "variant_id"]
N_BOOT = 2000


def scooby_scores(population: Path, shard_dir: Path) -> pd.DataFrame:
    population_scores = pd.read_csv(population, usecols=KEY + ["max_abs_l2fc", "checkpoint_sanity_check_degenerate"])
    shards = [pd.read_csv(f) for f in sorted(shard_dir.glob("shard*.csv"))]
    df = pd.concat([population_scores, *shards], ignore_index=True)
    df = df[~df["checkpoint_sanity_check_degenerate"].fillna(False).astype(bool)]
    return df.drop_duplicates(KEY, keep="last")[KEY + ["max_abs_l2fc"]].rename(columns={"max_abs_l2fc": "scooby"})


def borzoi_scores(rows: pd.DataFrame, shard_dir: Path) -> pd.Series:
    lookup = load_trackmatched_lookup()
    shards = [pd.read_csv(f) for f in sorted(shard_dir.glob("shard*.csv"))]
    if shards:
        shards = pd.concat(shards, ignore_index=True).drop_duplicates(["gene", "variant_id"], keep="last")
        lookup = pd.concat([lookup.reset_index(), shards]).drop_duplicates(["gene", "variant_id"], keep="last")
        lookup = lookup.set_index(["gene", "variant_id"])
    celltype_to_col = load_celltype_to_col()
    out = pd.Series(np.nan, index=rows.index)
    for celltype, idx in rows.groupby("celltype").groups.items():
        col = lookup[celltype_to_col[celltype]]
        out.loc[idx] = col.reindex(pd.MultiIndex.from_frame(rows.loc[idx, ["gene", "variant_id"]])).to_numpy()
    return out


def chrom_weighted_auprc(df: pd.DataFrame, score: str) -> float:
    per_chrom = [(g["label"].sum(), average_precision_score(g["label"], g[score]))
                 for _, g in df.groupby("chrom") if 0 < g["label"].sum() < len(g)]
    weights, values = np.array(per_chrom).T
    return float(np.average(values, weights=weights))


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out-dir", default=str(OUT))
    parser.add_argument("--population", default=str(EXPANDED_ROOT / "auprc_population_scooby5088_expanded.csv"))
    parser.add_argument("--scooby-scores", default=str(OUT / "scooby_scores"), help="scored control shards")
    parser.add_argument("--borzoi-scores", default=str(OUT / "borzoi_scores"), help="scored control shards")
    parser.add_argument("--coverage-out",
                        default=str(ROOT / "results" / "finemap" / "_supplementary" / "score_coverage_traitgym_matched.csv"))
    parser.add_argument("--min-coverage", type=float, default=COVERAGE_MIN)
    args = parser.parse_args()
    out = Path(args.out_dir)

    matched = pd.read_parquet(out / "matched.parquet")
    positives = pd.read_parquet(out / "positive_scores.parquet").rename(
        columns={"max_abs_l2fc": "scooby", "borzoi_trackmatched_abs_l2fc": "borzoi"}).drop_duplicates(KEY)
    pos = matched[matched["label"]].merge(positives[KEY + ["scooby", "borzoi"]], on=KEY, how="left")
    neg = matched[~matched["label"]].merge(scooby_scores(Path(args.population), Path(args.scooby_scores)), on=KEY, how="left")
    neg["borzoi"] = borzoi_scores(neg, Path(args.borzoi_scores)).to_numpy()
    df = pd.concat([pos, neg], ignore_index=True)
    n_all = df["label"].value_counts().to_dict()
    both = df[["scooby", "borzoi"]].notna().all(axis=1)
    coverage = [{"table": f"matched {name} with scooby and Borzoi scores", "n_scored": int((both & m).sum()),
                 "n_total": int(m.sum())} for name, m in (("positives", df["label"]), ("negatives", ~df["label"]))]
    df = df[both]
    df.to_csv(out / "traitgym_matched_scores.csv", index=False)

    auprc = {m: average_precision_score(df["label"], df[m]) for m in ("scooby", "borzoi")}
    gene_of_group = df[df["label"]].set_index("match_group")["gene"]
    groups = pd.Series(np.arange(len(df))).groupby(df["match_group"].map(gene_of_group).to_numpy()).indices
    keys = np.array(list(groups))
    rng = np.random.default_rng(0)
    diffs = []
    for _ in range(N_BOOT):
        idx = np.concatenate([groups[k] for k in rng.choice(keys, len(keys))])
        b = df.iloc[idx]
        diffs.append(average_precision_score(b["label"], b["scooby"]) - average_precision_score(b["label"], b["borzoi"]))
    diffs = np.asarray(diffs)
    diff = auprc["scooby"] - auprc["borzoi"]

    res = pd.DataFrame([{
        "n_positives": int(df["label"].sum()), "n_negatives": int((~df["label"]).sum()),
        "n_positives_matched": n_all.get(True, 0), "n_negatives_matched": n_all.get(False, 0),
        "n_genes": len(keys),
        "auprc_scooby": auprc["scooby"], "auprc_borzoi": auprc["borzoi"], "auprc_chance": df["label"].mean(),
        "auprc_chrom_weighted_scooby": chrom_weighted_auprc(df, "scooby"),
        "auprc_chrom_weighted_borzoi": chrom_weighted_auprc(df, "borzoi"),
        "auprc_diff": diff, "diff_ci_low": np.quantile(diffs, 0.025), "diff_ci_high": np.quantile(diffs, 0.975),
        "diff_se": diffs.std(ddof=1), "p_two_sided": 2 * norm.sf(abs(diff) / diffs.std(ddof=1)),
    }])
    res.to_csv(out / "auprc_traitgym_matched.csv", index=False)
    print(res.T.to_string(), flush=True)
    write_coverage(coverage, args.coverage_out, args.min_coverage)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
