#!/usr/bin/env python
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd


def pip_rank_pct(cs_df: pd.DataFrame, top_variant_id: str) -> float:
    """Percentile rank (0=lowest, 1=highest PIP) of `top_variant_id` within its credible set."""
    n = len(cs_df)
    if n < 2:
        return np.nan
    ranks = cs_df["pip"].rank(method="average")
    r = ranks[cs_df["variant_id"] == top_variant_id]
    if r.empty:
        return np.nan
    return float((r.iloc[0] - 1) / (n - 1))


def build_convergence_table(members: pd.DataFrame, controls: pd.DataFrame, exclude_degenerate: bool = True) -> tuple[pd.DataFrame, dict]:
    """Per-credible-set scooby/null convergence stats: null_pct (vs. matched controls) and pip_rank_pct.

    `members` and `controls` need cohort/celltype/gene/variant_id/pip/max_abs_l2fc columns;
    `members` additionally needs cs_id. Returns (table, counts) where counts reports how many
    credible sets were skipped and why.
    """
    if exclude_degenerate:
        members = members[~members["checkpoint_sanity_check_degenerate"].fillna(False)]
        controls = controls[~controls["checkpoint_sanity_check_degenerate"].fillna(False)]
    ctrl_by_gene = {key: g for key, g in controls.groupby(["cohort", "celltype", "gene"])}

    rows = []
    counts = {"no_controls": 0, "too_few_controls": 0}
    for (cohort, celltype, gene, cs_id), cs in members.groupby(["cohort", "celltype", "gene", "cs_id"]):
        ctrl = ctrl_by_gene.get((cohort, celltype, gene))
        if ctrl is None or ctrl.empty:
            counts["no_controls"] += 1
            continue
        if len(ctrl) < 5:
            counts["too_few_controls"] += 1
            continue
        cs_sorted = cs.sort_values("max_abs_l2fc", ascending=False)
        top = cs_sorted.iloc[0]
        null_pct = float((ctrl["max_abs_l2fc"] < top["max_abs_l2fc"]).mean())
        rows.append({
            "cohort": cohort, "celltype": celltype, "gene": gene, "cs_id": cs_id,
            "n_cs_variants": len(cs), "n_controls": len(ctrl),
            "top_variant_id": top["variant_id"], "top_max_abs_l2fc": top["max_abs_l2fc"],
            "top_pip": top["pip"], "null_pct": null_pct,
            "pip_rank_pct": pip_rank_pct(cs_sorted, top["variant_id"]),
        })
    table = pd.DataFrame(rows).dropna(subset=["null_pct", "pip_rank_pct"])
    return table, counts


def build_pip_threshold_population(df: pd.DataFrame, pip_threshold: float = 0.9, key_cols: list[str] | None = None) -> pd.DataFrame:
    """Positives (real, non-control, pip>threshold) + controls, restricted to `key_cols` values with both.

    `key_cols` defaults to `["gene"]` (the original 544-gene population's own intersection key);
    pass `["cohort", "gene"]` for a cohort-matched intersection instead.
    """
    key_cols = key_cols or ["gene"]
    pos = df[(~df["is_control"]) & (df["pip"] > pip_threshold)].copy()
    neg = df[df["is_control"]].copy()
    if len(key_cols) == 1:
        col = key_cols[0]
        keys_both = set(pos[col]) & set(neg[col])
        pos = pos[pos[col].isin(keys_both)]
        neg = neg[neg[col].isin(keys_both)]
    else:
        pos_keys = list(zip(*[pos[c] for c in key_cols]))
        neg_keys = list(zip(*[neg[c] for c in key_cols]))
        keys_both = set(pos_keys) & set(neg_keys)
        pos = pos[[k in keys_both for k in pos_keys]]
        neg = neg[[k in keys_both for k in neg_keys]]
    pos["is_control"] = False
    neg["is_control"] = True
    return pd.concat([pos, neg], ignore_index=True)


def mean_impute(X) -> np.ndarray:
    """Missing calls (nan or <0) to the variant's mean, as tensorQTL does."""
    X = np.array(X, dtype=float)
    X[X < 0] = np.nan
    mu = np.nanmean(X, axis=0)
    rows, cols = np.nonzero(np.isnan(X))
    X[rows, cols] = mu[cols]
    return X


def compute_max_ld_per_control(pop: pd.DataFrame, G, progress_every: int | None = None) -> pd.DataFrame:
    """Per-gene, each control's max r^2 against any same-gene real positive, via the shared genotype panel `G`.

    Adds a `max_ld_r2_vs_positive` column (NaN for non-control rows); does not itself drop anything.
    """
    geno_variants = set(G.var_names)
    max_ld: dict[tuple, float] = {}
    n_genes_done = 0
    n_genes_total = pop["gene"].nunique()
    for gene, g in pop.groupby("gene"):
        pos_variants = g.loc[~g["is_control"], "variant_id"].unique().tolist()
        ctrl_variants = g.loc[g["is_control"], "variant_id"].unique().tolist()
        pos_in_panel = [v for v in pos_variants if v in geno_variants]
        ctrl_in_panel = [v for v in ctrl_variants if v in geno_variants]
        if not pos_in_panel or not ctrl_in_panel:
            for v in ctrl_variants:
                max_ld[(gene, v)] = np.nan
            continue
        pos_idx = [G.var_names.get_loc(v) for v in pos_in_panel]
        ctrl_idx = [G.var_names.get_loc(v) for v in ctrl_in_panel]
        pos_geno = mean_impute(G.X[:, pos_idx])
        ctrl_geno = mean_impute(G.X[:, ctrl_idx])
        for j, cv in enumerate(ctrl_in_panel):
            c = ctrl_geno[:, j]
            best_r2 = 0.0
            for i in range(pos_geno.shape[1]):
                p = pos_geno[:, i]
                mask = ~np.isnan(c) & ~np.isnan(p)
                if mask.sum() < 50:
                    continue
                if np.std(c[mask]) == 0 or np.std(p[mask]) == 0:
                    continue
                r = np.corrcoef(c[mask], p[mask])[0, 1]
                best_r2 = max(best_r2, r**2)
            max_ld[(gene, cv)] = best_r2
        for v in ctrl_variants:
            if v not in ctrl_in_panel:
                max_ld[(gene, v)] = np.nan

        n_genes_done += 1
        if progress_every and n_genes_done % progress_every == 0:
            print(f"[ld_prune] {n_genes_done}/{n_genes_total} genes done", flush=True)

    pop = pop.copy()
    pop["max_ld_r2_vs_positive"] = [
        max_ld.get((row.gene, row.variant_id), np.nan) if row.is_control else np.nan for row in pop.itertuples()
    ]
    return pop


COVERAGE_MIN = 0.95


def is_snv(variant_ids: pd.Series) -> np.ndarray:
    """chrom:pos:ref:alt ids with single-base alleles."""
    parts = variant_ids.astype(str).str.split(":", expand=True)
    return ((parts[2].str.len() == 1) & (parts[3].str.len() == 1)).to_numpy()


def match_credible_sets(scored: pd.DataFrame, credible_sets: pd.DataFrame) -> pd.DataFrame:
    """Credible set sharing most members with each scored one.

    Both tables need cohort/celltype/gene/cs_id/variant_id. Returns one row per matched
    credible set (`cs_id`) with the scored set it matches (`scored_cs_id`).
    """
    key = ["cohort", "celltype", "gene"]
    cs_sets = {k: g.groupby("cs_id")["variant_id"].apply(set).to_dict() for k, g in credible_sets.groupby(key)}
    rows = []
    for (cohort, celltype, gene, cs_id), g in scored.groupby(key + ["cs_id"]):
        scored_set = set(g["variant_id"])
        cands = cs_sets.get((cohort, celltype, gene), {})
        best = max(cands, key=lambda c: (len(cands[c] & scored_set), -len(cands[c] ^ scored_set), c == cs_id),
                   default=None)
        if best is not None and cands[best] & scored_set:
            rows.append({"cohort": cohort, "celltype": celltype, "gene": gene, "scored_cs_id": cs_id, "cs_id": best})
    cols = key + ["scored_cs_id", "cs_id"]
    return pd.DataFrame(rows, columns=cols).drop_duplicates(key + ["cs_id"])


def load_credible_sets(cs_root, units) -> pd.DataFrame:
    """SuSiE credible sets of the given (cohort, celltype) units."""
    frames = []
    for cohort, celltype in units:
        f = Path(cs_root) / cohort / celltype / "susie_credible_sets.parquet"
        if not f.exists():
            print(f"[credible sets] missing {f}", flush=True)
            continue
        d = pd.read_parquet(f, columns=["phenotype_id", "cs_id", "variant_id", "pip"])
        frames.append(d.rename(columns={"phenotype_id": "gene"}).assign(cohort=cohort, celltype=celltype))
    df = pd.concat(frames, ignore_index=True)
    df["cs_id"] = df["cs_id"].astype(str)
    return df


def write_coverage(rows: list[dict], out_csv, minimum: float = COVERAGE_MIN) -> None:
    """Write score coverage rows; exit 1 if any table falls below `minimum`.

    Each row needs `table`, `n_scored` and `n_total` (`enforced=False` reports only); model scores are joined to the
    fine-mapped credible sets, so a drop here means the credible sets differ from what was scored.
    """
    df = pd.DataFrame(rows)
    df["enforced"] = df["enforced"].fillna(True).astype(bool) if "enforced" in df else True
    df["coverage"] = df["n_scored"] / df["n_total"].where(df["n_total"] > 0)
    df["minimum"] = np.where(df["enforced"], minimum, np.nan)
    df["passes"] = ~df["enforced"] | (df["coverage"] >= minimum)
    Path(out_csv).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_csv, index=False)
    for r in df.itertuples():
        limit = f"minimum {minimum:.0%}" if r.enforced else "reported only"
        print(f"[coverage] {r.table}: {r.n_scored:,}/{r.n_total:,} ({r.coverage:.2%}, {limit})", flush=True)
    if not df["passes"].all():
        raise SystemExit(f"score coverage below {minimum:.0%}: {df.loc[~df['passes'], 'table'].tolist()} (see {out_csv})")
