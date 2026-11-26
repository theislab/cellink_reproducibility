#!/usr/bin/env python
from __future__ import annotations

import argparse

import pandas as pd
from alphagenome.data import genome
from alphagenome.models import dna_output, variant_scorers

from embpy.models.alphagenome_models import AlphaGenomeWrapper

CANDIDATES = [
    {"cs": "cs1", "variant_id": "1:168544200:A:G", "rsid": "rs61801331", "flagship": True},
] + [
    {"cs": "cs2", "variant_id": v, "rsid": None, "flagship": v == "1:168535779:A:C"}
    for v in ["1:168535491:A:G", "1:168536795:C:T", "1:168535779:A:C", "1:168537296:C:T",
              "1:168541843:A:G", "1:168532356:C:T", "1:168528503:A:G"]
] + [
    {"cs": "cs3", "variant_id": v, "rsid": None, "flagship": v == "1:168543115:A:G"}
    for v in ["1:168539807:A:G", "1:168541324:A:G", "1:168541967:C:G", "1:168543115:A:G",
              "1:168544315:G:T", "1:168545576:C:T", "1:168548146:A:G", "1:168548667:A:G",
              "1:168559668:C:G"]
]
GENES = {"ENSG00000143185": "XCL2", "ENSG00000143184": "XCL1"}
IMMUNE_BIOSAMPLES = {
    "T_CD8_EM": "CD8-positive, alpha-beta memory T cell",
    "NK_CD16": "natural killer cell",
}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    w = AlphaGenomeWrapper()
    w.load()
    scorer = variant_scorers.GeneMaskLFCScorer(requested_output=dna_output.OutputType.RNA_SEQ)

    rows = []
    for cand in CANDIDATES:
        chrom, pos, ref, alt = cand["variant_id"].split(":")
        interval = w._default_interval(f"chr{chrom}", int(pos))
        variant = genome.Variant(chromosome=f"chr{chrom}", position=int(pos), reference_bases=ref,
                                  alternate_bases=alt, name=cand["rsid"] or cand["variant_id"])
        scored = w.client.score_variant(interval=interval, variant=variant, variant_scorers=[scorer],
                                         organism=w._organism_enum())
        df = variant_scorers.tidy_scores(scored)
        df = df[df["gene_id"].isin(GENES)].copy()
        df["gene_symbol"] = df["gene_id"].map(GENES)
        for gene_id, sym in GENES.items():
            gsub = df[df["gene_id"] == gene_id]
            if not len(gsub):
                rows.append({**cand, "gene": sym, "status": "gene_not_scored"})
                continue
            max_row = gsub.loc[gsub["raw_score"].abs().idxmax()]
            row = {
                **cand, "gene": sym, "status": "ok", "n_tracks": len(gsub),
                "max_abs_lfc": max_row["raw_score"], "max_track_biosample": max_row["biosample_name"],
                "max_track_assay": max_row["Assay title"],
            }
            for ct, biosample in IMMUNE_BIOSAMPLES.items():
                bsub = gsub[gsub["biosample_name"] == biosample]
                row[f"lfc_{ct}"] = bsub["raw_score"].abs().max() if len(bsub) else float("nan")
            rows.append(row)
            print(f"{cand['cs']} {cand['variant_id']}: {sym} max|lfc|={row['max_abs_lfc']:.4f} "
                  f"({row['max_track_biosample']}); T_CD8_EM={row.get('lfc_T_CD8_EM'):.4f}, "
                  f"NK_CD16={row.get('lfc_NK_CD16'):.4f}")

    out_df = pd.DataFrame(rows)
    out_df.to_csv(args.out, index=False)
    print(f"wrote {len(out_df)} rows -> {args.out}")

    print("\n=== does AlphaGenome's own top pick within each tied set match the flagship? ===")
    for cs, gene_id in [("cs2", "ENSG00000143185"), ("cs3", "ENSG00000143185")]:
        sub = out_df[(out_df["cs"] == cs) & (out_df["gene"] == GENES[gene_id]) & (out_df["status"] == "ok")]
        if not len(sub):
            continue
        top = sub.loc[sub["max_abs_lfc"].abs().idxmax()]
        flagship_row = sub[sub["flagship"]].iloc[0]
        print(f"{cs} ({GENES[gene_id]}): AlphaGenome's own top pick = {top['variant_id']} "
              f"(max|lfc|={top['max_abs_lfc']:.4f}); flagship = {flagship_row['variant_id']} "
              f"(max|lfc|={flagship_row['max_abs_lfc']:.4f}); "
              f"agreement: {top['variant_id'] == flagship_row['variant_id']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
