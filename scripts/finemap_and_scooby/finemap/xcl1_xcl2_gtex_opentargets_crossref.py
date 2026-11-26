from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

TARGET_VARIANTS = {
    "cs1_anchor": "1:168544200:A:G",
    "cs3_top_pick": "1:168543115:A:G",
    "cs3_tied_1": "1:168539807:A:G",
    "cs3_tied_2": "1:168541324:A:G",
    "cs3_tied_3": "1:168541967:C:G",
    "cs3_nontied_1": "1:168544315:G:T",
    "cs3_nontied_2": "1:168545576:C:T",
    "cs3_nontied_3": "1:168548146:A:G",
    "cs3_nontied_4": "1:168548667:A:G",
    "cs3_nontied_5": "1:168559668:C:G",
}


def _variant_to_gtex_ids(variant_id: str) -> tuple[list[str], list[str]]:
    """Real hg38 variant_id (chrom:pos:a0:a1) -> id spellings GTEx/Open Targets use, both allele orderings (rs61801331 is 1:168544200:A:G here but ...168544200_G_A in GTEx/Open Targets)."""
    chrom, pos, a0, a1 = variant_id.split(":")
    gtex_ids = [f"chr{chrom}_{pos}_{a0}_{a1}_b38", f"chr{chrom}_{pos}_{a1}_{a0}_b38"]
    ot_ids = [f"{chrom}_{pos}_{a0}_{a1}", f"{chrom}_{pos}_{a1}_{a0}"]
    return gtex_ids, ot_ids


def crossref_gtex(gtex_csv: Path, gtex_id_field: str = "Variant Id") -> pd.DataFrame:
    if not gtex_csv.exists():
        return pd.DataFrame()
    df = pd.read_csv(gtex_csv)
    rows = []
    for label, vid in TARGET_VARIANTS.items():
        gtex_ids, _ = _variant_to_gtex_ids(vid)
        hits = df[df[gtex_id_field].isin(gtex_ids)]
        for _, h in hits.iterrows():
            rows.append({"label": label, "variant_id": vid, "source": gtex_csv.name,
                         "tissue": h.get("Tissue"), "p_value": h.get("P-Value"), "nes": h.get("NES"),
                         "phenotype_id": h.get("Phenotype Id")})
    return pd.DataFrame(rows)


def crossref_opentargets_credible_sets(path: Path, gene_symbol: str) -> pd.DataFrame:
    """Handles both the JSON export (XCL1) and TSV export (XCL2) formats Open Targets gave us."""
    if not path.exists():
        return pd.DataFrame()
    if path.suffix == ".json":
        records = json.loads(path.read_text())
        df = pd.DataFrame(records)
        df = df.rename(columns={"leadVariant": "lead_variant_otfmt"})
    else:
        df = pd.read_csv(path, sep="\t")
        df = df.rename(columns={"leadVariant": "lead_variant_otfmt"})
    rows = []
    for label, vid in TARGET_VARIANTS.items():
        _, ot_ids = _variant_to_gtex_ids(vid)
        hits = df[df["lead_variant_otfmt"].isin(ot_ids)]
        for _, h in hits.iterrows():
            rows.append({"label": label, "variant_id": vid, "gene": gene_symbol, "study": h.get("study"),
                         "type": h.get("type"), "affected_tissue_cell": h.get("affectedTissueCell"),
                         "p_value": h.get("pValue"), "credible_set_size": h.get("credibleSetSize")})
    return pd.DataFrame(rows)


def main() -> int:
    """Cross-reference cs1/cs3's real tied candidate variants against externally
    provided GTEx (bulk eQTL and sQTL) and Open Targets (associated diseases, QTL
    credible sets) exports for XCL1 and XCL2.
    """
    p = argparse.ArgumentParser()
    p.add_argument("--data-dir", default=str(Path(__file__).resolve().parents[3] / "data" / "external"
                                              / "xcl1_xcl2_gtex_opentargets"))
    p.add_argument("--out", default=None)
    args = p.parse_args()
    data_dir = Path(args.data_dir)
    if not data_dir.is_dir():
        raise FileNotFoundError(f"{data_dir} not found (GTEx/Open Targets exports)")

    all_rows = []
    for gene, prefix in [("XCL1", "XCL1"), ("XCL2", "XCL2")]:
        eqtl = crossref_gtex(data_dir / f"GTEx_{prefix}_eqtl.csv")
        if len(eqtl):
            eqtl["gtex_modality"] = "eQTL"
            eqtl["gene"] = gene
            all_rows.append(eqtl)
        sqtl = crossref_gtex(data_dir / f"GTEx_{prefix}_sqtl.csv")
        if len(sqtl):
            sqtl["gtex_modality"] = "sQTL"
            sqtl["gene"] = gene
            all_rows.append(sqtl)

    gtex_out = pd.concat(all_rows, ignore_index=True) if all_rows else pd.DataFrame()
    print(f"[crossref] GTEx: {len(gtex_out)} real (variant, tissue) hits across both genes and both modalities")
    if len(gtex_out):
        summary = gtex_out.groupby(["label", "gene", "gtex_modality"]).size().rename("n_tissues").reset_index()
        print(summary.to_string(index=False))

    ot_rows = []
    xcl1_json = data_dir / "OT_ENSG00000143184_qtl_credible_sets.json"
    xcl2_tsv = data_dir / "OT_ENSG00000143185_qtl_credible_sets.tsv"
    if xcl1_json.exists():
        ot_rows.append(crossref_opentargets_credible_sets(xcl1_json, "XCL1"))
    if xcl2_tsv.exists():
        ot_rows.append(crossref_opentargets_credible_sets(xcl2_tsv, "XCL2"))
    ot_out = pd.concat([r for r in ot_rows if len(r)], ignore_index=True) if any(len(r) for r in ot_rows) else pd.DataFrame()
    print(f"\n[crossref] Open Targets QTL credible sets: {len(ot_out)} real hits")
    if len(ot_out):
        print(ot_out[["label", "gene", "study", "type", "affected_tissue_cell", "p_value"]].to_string(index=False))

    out_path = Path(args.out) if args.out else Path(__file__).resolve().parents[3] / "results" / "finemap" \
        / "_supplementary" / "xcl1_xcl2_gtex_opentargets_crossref.csv"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    combined = pd.concat([gtex_out.assign(source_db="GTEx"), ot_out.assign(source_db="OpenTargets")],
                          ignore_index=True) if len(gtex_out) or len(ot_out) else pd.DataFrame()
    combined.to_csv(out_path, index=False)
    print(f"\nwrote {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
