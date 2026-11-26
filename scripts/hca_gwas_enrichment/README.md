# HCA / GWAS single-cell enrichment pipeline

Produces the genotype-free, cell-type-resolved GWAS trait enrichment of Fig. 2i
for `heoca_endoderm/{IBD,CrohnsDisease,NAFLD}` (NAFLD is the negative control),
over all 40 HEOCA cell types of the `normal` condition.

For each trait: MAGMA gene-level association (GRCh38 GWAS, 1000G EUR LD,
35 kb/10 kb windows), then three enrichment methods computed independently
(scDRS and seismic on the MAGMA genes, S-LDSC under three annotation flavors
built on GRCh37 gene coordinates to match the 1000G reference), combined into
one p-value per cell type by the Cauchy combination test. `combined_cauchy.csv`
is the per-cell-type table Fig. 2i reads.

The workflow rules in `workflow/rules/hca.smk` run every step below on LSF; see
`workflow/CONVENTIONS.md` for the output layout. External tools: MAGMA v1.10
(`--magma_bin`) and `ldsc` in a Singularity image (`--singularity_image`). The
S-LDSC regression reads the cell-type LD scores through absolute paths inside
the `cts_*.txt` files, so the container must see the output file system
(`SINGULARITY_BIND=/lustre/scratch124` on the Sanger farm).

## Files

- **`download_hca_atlases.py`**: downloads the HCA atlas collection (HEOCA
  included) from CELLxGENE into `hca_atlases/`.
- **`fetch_references.py`**: fills `$CELLINK_DATA` with the MAGMA gene
  locations and 1000G EUR panel, the 1000G baseline-LD scores, regression
  weights and PLINK files, and the GWAS summary statistics; files already in
  other cellink data folders (`--cache_dirs`) are linked instead of
  downloaded. Writes the resolved paths to `references.tsv`.
- **`prep_atlas.py`**: atlas-side preparation, one subcommand per step:
  - `cache`: loads the atlas once (raw counts, cell types with >= 50 cells,
    at most 30,000 cells per type, seed 0) into `atlas_counts.h5ad`;
  - `gene_coords`: GRCh37 gene coordinates (Ensembl BioMart, gene symbols);
  - `scores --source specificity`: per-cell-type expression specificity
    (`specificity_scores.csv`) and the top-10% gene sets of the binary flavor
    (`genesets_binary/`);
  - `scores --source sclinker`: sc-linker cell-type programs
    (`sclinker_genescores.csv`);
  - `ldscores`: annotations (+/-100 kb windows) and LD scores (1 cM window)
    for one part of the (cell type, chromosome) items of one flavor, or of
    the chromosomes of the all-genes control (`--flavor control`, every gene
    of `genesets_binary/Control.GeneSet`);
  - `control`: checks the control LD scores and writes their prefix to
    `control_ldscores.txt`;
  - `cts`: checks every item is complete, writes `cts_<flavor>.txt` (one
    `<cell type> <cell type prefix>,<control prefix>` line per cell type, as in
    LDSC-SEG) and drops the per-item files the regression does not read.
- **`run_job.py`**: trait-side steps, one subcommand per step: `magma`,
  `scdrs` (top 1,000 MAGMA genes, 1,000 controls), `seismic`, `munge` (ldsc
  `munge_sumstats.py`), `sldsc` (`--h2-cts` per cell type and flavor against
  baseline-LD v2.2 and the all-genes control) and `combine` (Cauchy
  combination, `combined_cauchy.csv`).
- **`pipeline_lib/`**: the library behind both scripts:
  - `io_utils.py`: atlas loading, capping and the atlas cache;
  - `magma_step.py`, `scdrs_step.py`, `seismic_step.py`, `sldsc_step.py`: the
    per-method steps;
  - `combine_step.py`: Cauchy combination of per-method p-values;
  - `gwas_ldsc_utils.py`: GWAS standardisation for `munge_sumstats.py`.
- **`configs/atlases.yaml`**, **`configs/traits.yaml`**: the atlas and the
  trait/GWAS registry (GWAS Catalog accession, sample size).
