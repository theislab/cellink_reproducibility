# Genome-wide GWAS coloc scan

Code for the gene-agnostic, genome-wide Bayesian colocalization scan:

```
python download_gwas_sumstats.py
python build_gwas_matched_snp_table.py --cohort ukb_european --all-traits
python run_coloc_scan.py --cohort ukb_european --celltype T_CD8_EM
python build_master_coloc_scan.py --cohorts ukb_european
```

`download_gwas_sumstats.py` fetches each trait's GRCh38-harmonised GWAS Catalog
summary statistics with `cellink.resources.get_gwas_catalog_study_summary_stats`
into `results/gwas_enrichment/disease_sumstats/`. `build_gwas_matched_snp_table.py` drops GWAS rows with standard error <= 0 or non-finite and merges each trait's GWAS Catalog summary stats onto
one cohort's variant universe, with allele-orientation checking, and writes `coloc_scan/{cohort}/trait_priors.csv`: per trait its type and GWAS-side prior variance, W=0.2 for case-control traits and (0.15*sdY)^2 for quantitative ones, sdY estimated as coloc's `sdY.est` from the matched SNPs' standard errors, cohort MAF and GWAS N. `run_coloc_scan.py`
runs `coloc_abf` for every gene in one (cohort, celltype)'s tensorQTL output against
every trait's matched table; run it for every celltype. `build_master_coloc_scan.py`
concatenates the per-celltype tables into `_master_coloc_scan.parquet`, which
`make_paper_figures.ipynb` reads. `count_gwas_loci.py` counts each trait's
genome-wide-significant SNPs and independent loci, writing `_gwas_loci_counts_cache.csv`.
The traits are those in `scripts/common/gwas_traits.py`.
