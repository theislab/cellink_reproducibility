# HiData construction

Builds cellink `HiData` objects from raw genotype and single-cell inputs
for the three cohorts used in the manuscript (`ukb_european`,
`gh_bangladeshi`, `gh_pakistani`). Upstream of everything in
`../../paper_figures/` and `../../data/`.

## Files

**`convert_pgen_to_zarr.py`**
Converts a cohort's PLINK2 PGEN genotypes into an AnnData Zarr v3 store via
cellink's `cellink.io.stream_pgen_to_zarr`, as 2-bit packed hard calls
(`--genotype-encoding`), each imputed dosage called as its nearest genotype
(`--hard-call-threshold 0.5`; the rare stratum keeps PLINK's hard calls). Produces two MAF-stratified variant sets per cohort:
"common" (MAF>=1%, used for cis-eQTL mapping and HiData) and "rare"
(MAC>=1, used for burden/SKAT testing).

```
python convert_pgen_to_zarr.py --cohort ukb_european --stratum common --overwrite
```

**`build_hidata.py`**
Builds and saves the multi-celltype `HiData` zarr store for one cohort
(`HiData(G=genotypes, C=pseudobulk, group_id="donor_id")`, written with
`cellink.io.write_zarr_hd` to `data/hidata/{cohort}.hd.zarr`), pairing the
"common" genotype Zarr with the cohort's per-celltype pseudobulk
`.agg_mean.h5ad` files. Every downstream script (eQTL mapping, fine-mapping)
reads this one store via `hidata_helpers.load_hidata_for_celltype`. Also writes
`{cohort}.celltype_qc.csv` next to it: per cell type, the pseudobulk donors,
the donors with >=10 cells and whether that count reaches 100, the gate for
eQTL mapping.

```
python build_hidata.py --cohort ukb_european --stratum common --overwrite
```

**`../common/resolved_trans_scan_variants.csv`**
The (gene, resolved variant, cohort, cell type) list of the dense trans scans
behind the XCL2 selection ranking.

**`../common/cohort_config.py`**
Shared cohort registry loader, used by every script directory in
`scripts/`. Every script here takes `--cohort <key>` and resolves all
paths (genotype PGEN prefixes, genetic PCs, pseudobulk directory,
sample-to-genotype mapping, celltype list) from `configs/cohorts.yaml`. A
new cohort only needs a new YAML entry.
`restricted_ids()` reads cohort identifiers kept out of the repository
from `configs/restricted_ids.json` at the repository root, the one input
that is not shipped.

**`../common/hidata_helpers.py`**
- `load_hidata_for_celltype(cohort, celltype, data_root)`: the canonical
  way for a per-celltype script to get its `HiData`.
- `celltype_donor_qc()`: the per-cell-type donor counts of the QC gate.
- `load_genotype()` / `load_single_celltype_expression()`: the raw loaders
  `build_hidata.py` itself uses; also used directly for the `rare`
  genotype stratum, which the shared store doesn't include.
- `sex_is_usable()` / `drop_donors_missing_sex()`: drops donors with
  missing sex, needed before passing `encode_sex=True` to tensorqtl.
- `load_sample2genotype()`: the donor-to-genotype-ID mapping table.
- `_load_wholeatlas_expression()`: cell-count-weighted mean across every
  cell type (`celltype="wholeatlas"`).

**`configs/cohorts.yaml`**
The cohort registry every script above reads. Paths are absolute on the
Sanger `/lustre/scratch124` cluster and won't resolve elsewhere; included
to document the schema and upstream dependencies of this pipeline.
