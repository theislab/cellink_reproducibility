# cis-eQTL mapping

**Stage 1: `run_eqtl_tool.py`.** Produces the primary cis-eQTL summary
statistics that fine-mapping and colocalization in `../finemap_and_scooby/`
start from. Gets its `HiData` via
`hidata_helpers.load_hidata_for_celltype` (see
`../hidata_construction/README.md`) and runs it through tensorQTL via
`run_tensorqtl(hd, ...)`.

```
python run_eqtl_tool.py --cohort ukb_european --celltype T_CD8_EM --tool tensorqtl --overwrite
```

Mean pseudobulk expression is PFlog1pPF-normalised then inverse rank normal
transformed per gene, and run through a linear model with 20 genetic PCs
(`--n-pcs`) and sex (where recorded) in a 1Mb cis window (`--window`).

`--tensorqtl-mode` selects the tensorQTL mapping mode:

- `cis_nominal` (default): every cis variant-gene pair (beta, se, pval, ALT allele frequency `af`, `maf`), written to
  `results/eqtl/{cohort}/{celltype}/tensorqtl.parquet`, the direct input to
  `../finemap_and_scooby/finemap/run_susie_finemap.py` and the ACAT eGene call.
- `cis`: permutation-based top association per gene, `tensorqtl_cis.parquet`.
- `cis_independent`: conditionally independent cis signals per gene, from
  `tensorqtl_cis.parquet`; writes `tensorqtl_cis_independent.parquet`, which
  `../finemap_and_scooby/finemap/xcl1_xcl2_conditional.py` conditions on.
- `trans`: genome-wide scan at P<1e-5, `tensorqtl_trans.parquet` (not used by the paper).

Cell types with fewer than 100 donors having >=10 cells are skipped. The
cis-family MAF floor is max(0.1%, 5/n donors); `cis_nominal` applies none
beyond the MAF>=1% of the genotype store.

**`donor_qc_by_celltype.py`**: concatenates the cohorts'
`data/hidata/{cohort}.celltype_qc.csv` into
`results/eqtl/_supplementary/donor_qc_by_celltype.csv` (cohort, celltype,
n_pseudobulk_donors, n_donors_ge10_cells), the donor counts of
Supplementary Fig. S2a.

```
python donor_qc_by_celltype.py --cohorts ukb_european gh_pakistani gh_bangladeshi
```

**`meta_analyze_gh_ancestry.py`**: Inverse-variance-weighted fixed-effects
meta-analysis of the Genes & Health Pakistani and Bangladeshi `cis_nominal`
tables per cell type, matched on (gene, variant). Cell types tested in only one
ancestry are skipped (Basophil, Bangladeshi only), so it covers 19 cell types. Writes
`results/eqtl/gh_combined/{celltype}/tensorqtl.parquet`, the input to the
Genes & Health eGene call below.

```
python meta_analyze_gh_ancestry.py --celltype T_CD8_EM
```

Depends on `../common/cohort_config.py` and `../common/hidata_helpers.py`.

## eGene counts

**Stage 2: `aggregate_acat_qvalue.py`.** The eGene-calling procedure the
Methods describes, separate from tensorQTL's own permutation q-value: ACAT
combines every SNP's nominal p-value into one gene-level p-value per (gene,
celltype), then a single Storey q-value is computed globally across every
(gene, celltype) pair pooled within a cohort.

```
python aggregate_acat_qvalue.py --cohort ukb_european
python aggregate_acat_qvalue.py --cohort gh_combined
```

Reads every celltype's `tensorqtl.parquet` for that cohort and writes
`results/eqtl/{cohort}/acat_qvalue_all_celltypes.parquet`. 

**`compute_egene_counts_by_celltype.py`**, a simpler, per-celltype descriptive
count (distinct genes with at least one nominal cis-SNP at p<5e-8), used by
the figure notebook's eGene-count panel (Supplementary Fig. S3a). Not the
flagship eGene call above; a different, cheaper quantity over the same input
files.

```
python compute_egene_counts_by_celltype.py --cohort ukb_european
```

Writes `results/finemap/_supplementary/egene_counts_by_celltype_{cohort}.csv`.

**`compute_egene_set_cache.py`**, builds the (cohort, celltype, gene) eGene
lookup set the notebook uses to restrict the GWAS-coloc scan to loci that are
also real cis-eQTLs in the SAME celltype. Scans every cohort/celltype's
`tensorqtl.parquet` under `results/eqtl/*/*/` for nominal p<5e-8 hits; each
file is 90-125M rows, so this is a slow, one-time precompute, not something
to run inline in the notebook.

```
python compute_egene_set_cache.py
```

Writes `results/gwas_enrichment/coloc_scan/_egene_set_cache.csv`. The
notebook's "Restrict to real eGene hits in the SAME celltype" cell just loads
this file and raises if it is missing, rather than falling back to
recomputing it inline.

Both scripts import `cohort_config.py` the same way `run_eqtl_tool.py` does.

