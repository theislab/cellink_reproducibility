from __future__ import annotations

import logging

import numpy as np
import pandas as pd

from cellink.at import compute_acat

logger = logging.getLogger(__name__)


def combine_methods(method_pvals: dict[str, pd.Series]) -> pd.DataFrame:
    """Cauchy-combines per-cell-type p-values across methods; method indices need not match."""
    if not method_pvals:
        return pd.DataFrame()

    # NaN cell types break reindex
    method_pvals = {name: s[s.index.notna()] for name, s in method_pvals.items()}

    df = pd.DataFrame(method_pvals)
    pvals = df.to_numpy(dtype=float)
    df["p_cauchy"] = compute_acat(pvals)
    df["neg_log10_p_cauchy"] = -np.log10(df["p_cauchy"].clip(lower=1e-300))
    return df.sort_values("p_cauchy")


def scdrs_pvals_from_ct_results(ct_results: pd.DataFrame) -> pd.Series:
    return ct_results["assoc_mcp"].rename("scDRS")


def seismic_pvals_from_assoc(assoc: pd.DataFrame) -> pd.Series:
    return assoc.set_index("cell_type")["pvalue"].rename("Seismic")


def sldsc_pvals_from_results(results: pd.DataFrame, flavor_label: str) -> pd.Series:
    return results.set_index("Name")["Coefficient_P_value"].rename(flavor_label)


def build_safe_to_real_ctmap(real_cell_types) -> dict[str, str]:
    """Maps S-LDSC's sanitized cell-type names back to the real names scDRS/Seismic use."""
    from .sldsc_step import _safe_ct_name
    safe_to_real: dict[str, str] = {}
    for ct in real_cell_types:
        safe = _safe_ct_name(ct)
        if safe in safe_to_real and safe_to_real[safe] != ct:
            logger.warning(f"Cell-type name collision after sanitization: "
                            f"{safe_to_real[safe]!r} and {ct!r} both map to {safe!r}")
        safe_to_real[safe] = ct
    return safe_to_real


def remap_sldsc_names(results: pd.DataFrame, safe_to_real: dict[str, str]) -> pd.DataFrame:
    """Applies build_safe_to_real_ctmap's mapping to the "Name" column; unmapped names are left unchanged."""
    out = results.copy()
    out["Name"] = out["Name"].map(lambda n: safe_to_real.get(n, n))
    return out
