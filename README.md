# cellink: reproducibility

This folder is the reproducibility package for the cellink manuscript. 

## Structure

```
cellink_reproducibility/
  README.md                    this file
  paper_figures/
    make_paper_figures.ipynb    every manuscript figure panel and Supplementary Table S3
    _figure_style/              shared house-style module (fonts + palette)
  data/                         recreate locally by running the pipeline scripts below;
                                Fig. 2i also reads the HEOCA atlas and the
                                hca_gwas_enrichment/ results from their output folders
  scripts/                      upstream pipeline source code (see below)
```

## Pipeline scripts (`scripts/`)

`scripts/common/` (`cohort_config.py`, `hidata_helpers.py`) is a shared
module imported by every directory below. Run in this order; each directory
has its own README for the real commands.

1. **`hidata_construction/`**: builds the `HiData` zarr store, once
   per cohort.
2. **`eqtl_mapping/`**: `run_eqtl_tool.py` runs tensorQTL eQTL mapping;
   `meta_analyze_gh_ancestry.py` combines the two Genes & Health ancestries;
   `aggregate_acat_qvalue.py` turns that into the 14,019/9,519 eGene
   counts (Main text, Methods).
3. **`scooby_finetune/`**: how the scooby checkpoint used below was LoRA
   fine-tuned on the single-cell RNA of all demultiplexed Cardinal UK Biobank
   sequencing pools.
4. **`finemap_and_scooby/`** (`finemap/`): SuSiE fine-mapping and Scooby
   variant scoring, then
   `xcl1_xcl2_selection_strategy_celltype_paralog_trans.py`/the
   `aggregate_scooby_*.py` scripts turn that into the manuscript's figures
   and numbers.
5. **`hca_gwas_enrichment/`**: the genotype-free, cell-type-resolved GWAS
   enrichment pipeline (scDRS/seismic/S-LDSC).
6. **`gwas_enrichment_coloc_scan/`**: the genome-wide, every-(gene,celltype)
   disease-trait colocalization scan.
7. **`software_benchmark/`**: the genotype-access wall-clock comparison
   against 7 established/alternative libraries, and `outofcore/` the out-of-core peak-memory measurement.
8. **`entry_point_lines/`**: the per-call cellink preparation-line counts of
   Supplementary Table S5.