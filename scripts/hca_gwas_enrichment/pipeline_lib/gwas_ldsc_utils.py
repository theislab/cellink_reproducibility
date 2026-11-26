from __future__ import annotations

import logging
import re
from pathlib import Path

import pandas as pd

logger = logging.getLogger(__name__)

_pos_to_rsid: dict | None = None
_rsid_to_pos: dict | None = None


def _load_bim_lookups() -> tuple[dict, dict]:
    """Build (chr, bp)->rsID and rsID->(chr, bp) from the cached 1000G EUR BIM files."""
    global _pos_to_rsid, _rsid_to_pos
    if _pos_to_rsid is not None:
        return _pos_to_rsid, _rsid_to_pos

    from cellink.resources import get_1000genomes_plink_files

    plink_dir, plink_prefix = get_1000genomes_plink_files(config_path="1000genomes", population="EUR")

    logger.info(f"Loading 1000G BIM files from {plink_dir} ...")
    frames = []
    for chrom in range(1, 23):
        f = Path(plink_dir) / f"{plink_prefix}{chrom}.bim"
        if not f.exists():
            continue
        bim = pd.read_csv(f, sep="\t", header=None, names=["CHR", "SNP", "CM", "BP", "A1", "A2"],
                           usecols=["CHR", "SNP", "BP"])
        frames.append(bim)
    if not frames:
        raise RuntimeError(f"No BIM files found in {plink_dir}")

    all_bim = pd.concat(frames, ignore_index=True)
    _pos_to_rsid = {(int(r.CHR), int(r.BP)): r.SNP for r in all_bim.itertuples(index=False)}
    _rsid_to_pos = {r.SNP: (int(r.CHR), int(r.BP)) for r in all_bim.itertuples(index=False)}
    logger.info(f"  Loaded {len(_pos_to_rsid):,} variants from BIM files.")
    return _pos_to_rsid, _rsid_to_pos


def _annotate_rsids_from_bim(df: pd.DataFrame) -> tuple[pd.DataFrame, float]:
    pos_to_rsid, _ = _load_bim_lookups()
    chr_col = next((c for c in df.columns if c.lower() in ("chr", "chromosome", "chrom")), None)
    bp_col = next((c for c in df.columns if c.lower() in ("bp", "base_pair_location", "pos", "position")), None)
    if chr_col is None or bp_col is None:
        logger.warning("  BIM annotation: no CHR or BP column found, cannot annotate rsIDs.")
        return df, 0.0

    chrs = pd.to_numeric(df[chr_col].astype(str).str.lstrip("chr"), errors="coerce")
    bps = pd.to_numeric(df[bp_col], errors="coerce")
    rsids = [pos_to_rsid.get((int(c), int(b))) if pd.notna(c) and pd.notna(b) else None
             for c, b in zip(chrs, bps)]
    df = df.copy()
    df["SNP"] = rsids
    return df, float(pd.Series(rsids).notna().mean())


# Sources in priority order
_RENAME_PRIORITY: dict[str, list[str]] = {
    "SNP": ["hm_rsid", "rs_id", "rsid", "rs_dbsnp147", "variant_id", "MarkerName"],
    "A1": ["hm_effect_allele", "effect_allele", "Allele1", "ALLELE1", "EA"],
    "A2": ["hm_other_allele", "other_allele", "Allele2", "ALLELE0", "NEA"],
    "P": ["hm_p_value", "p_value", "P-value", "P_SLEEPDURATION"],
    "BETA": ["hm_beta", "beta", "Effect", "BETA_SLEEPDURATION"],
    "OR": ["hm_odds_ratio", "odds_ratio"],
    "SE": ["hm_standard_error", "standard_error", "StdErr", "SE_SLEEPDURATION"],
    "Z": ["z_score", "zscore"],
    "N": ["n", "sample_size", "TotalSampleSize"],
    "FRQ": ["hm_effect_allele_frequency", "effect_allele_frequency", "A1FREQ"],
}


def _priority_rename(df: pd.DataFrame) -> pd.DataFrame:
    rename_map, to_drop = {}, []
    for target, sources in _RENAME_PRIORITY.items():
        chosen = False
        for src in sources:
            if src not in df.columns:
                continue
            nan_frac = df[src].isna().mean() if len(df) > 0 else 1.0
            if not chosen and nan_frac < 0.95:
                rename_map[src] = target
                chosen = True
            else:
                to_drop.append(src)
    df = df.drop(columns=[c for c in to_drop if c in df.columns], errors="ignore")
    df = df.rename(columns=rename_map)
    return _drop_ambiguous_synonyms(df, set(rename_map.values()))


# munge_sumstats.py duplicate aliases
_COLUMN_ALIASES: dict[str, set[str]] = {
    "P": {"p", "pvalue", "pval"},
    "BETA": {"beta", "b"},
    "OR": {"or", "oddsratio"},
    "SE": {"se", "stderr", "standarderror"},
    "Z": {"z", "zscore"},
    "N": {"n", "samplesize"},
    "FRQ": {"frq", "freq", "maf", "effectallelefrequency"},
}


def _drop_ambiguous_synonyms(df: pd.DataFrame, claimed_targets: set[str]) -> pd.DataFrame:
    to_drop = []
    for col in df.columns:
        if col in _RENAME_PRIORITY:  # our canonical target column
            continue
        norm = re.sub(r"[^a-z0-9]", "", col.lower())
        if any(norm in _COLUMN_ALIASES.get(target, ()) for target in claimed_targets):
            to_drop.append(col)
    if to_drop:
        logger.info(f"  Dropping ambiguous duplicate columns (collide with already-renamed targets): {to_drop}")
    return df.drop(columns=to_drop, errors="ignore")


def standardise_gwas_for_ldsc(df: pd.DataFrame) -> tuple[pd.DataFrame, tuple | None]:
    """Renames GWAS df to LDSC schema; returns (df, signed_sumstats) tuple like ("BETA", 0) for munge_sumstats(signed_sumstats=...)."""
    df = _priority_rename(df)

    for col in ("P", "BETA", "OR", "Z", "SE", "FRQ", "N"):
        if col in df.columns:
            if not isinstance(df[col], pd.Series):
                df[col] = df[df.columns[df.columns == col][0]]
            df[col] = pd.to_numeric(df[col], errors="coerce")

    if "P" in df.columns:
        df = df.dropna(subset=["P"])

    if "SNP" in df.columns:
        # Trailing rsID of composite IDs
        extracted = df["SNP"].astype(str).str.extract(r"(rs\d+)$", expand=False)
        has_embedded = extracted.notna()
        if has_embedded.any():
            logger.info(f"  Extracted embedded rsID from composite SNP identifiers for {has_embedded.sum()} rows")
            df.loc[has_embedded, "SNP"] = extracted[has_embedded]

    if "SNP" not in df.columns:
        df, rate = _annotate_rsids_from_bim(df)
        logger.info(f"  BIM rsID annotation (no SNP col): {rate:.1%} matched")
    else:
        sample = df["SNP"].dropna().head(200).astype(str)
        rs_frac = sample.str.match(r"^rs\d+$").mean() if len(sample) else 0.0
        if rs_frac < 0.5:
            logger.info(f"  SNP column looks like chr:pos IDs (rs-frac={rs_frac:.1%}), annotating from BIM ...")
            df, rate = _annotate_rsids_from_bim(df)
            logger.info(f"  BIM rsID annotation: {rate:.1%} matched")

    if "SNP" in df.columns:
        df = df.dropna(subset=["SNP"])

    if "FRQ" in df.columns and df["FRQ"].isna().mean() > 0.10:
        df = df.drop(columns=["FRQ"])

    if "BETA" in df.columns:
        signed = ("BETA", 0)
    elif "OR" in df.columns:
        signed = ("OR", 1)
    elif "Z" in df.columns:
        signed = ("Z", 0)
    else:
        signed = None
        logger.warning("  No effect-size column (BETA/OR/Z) found; munge_sumstats will run without --signed-sumstats.")

    return df, signed


def write_std_gwas(df: pd.DataFrame, path) -> None:
    """NaN written as 'NA', not empty string: munge_sumstats.py's delim_whitespace=True would misalign columns on empty-string NaNs."""
    df.to_csv(path, index=False, sep="\t", compression="gzip", na_rep="NA")
