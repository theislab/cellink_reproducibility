# Fine-mapping, sequence-model variant scoring, and downstream analysis

Scripts in `finemap/` and `traitgym_matched/`, grouped by pipeline stage. Each stage reads the outputs of
the stages above it, so the groups are in dependency order.

Two environments are involved: the `cellink` environment for genotype/expression
work (tensorQTL, SuSiE, LD, pseudobulk), and a dedicated `embpy` environment for
any script that runs a sequence-to-function model forward pass. Scripts needing
`embpy` are marked below. GPU-scoring scripts are intended for the LSF GPU
queue. AlphaGenome scripts additionally need a cloud API key sourced from the
repository's secrets file.

## 1. Genome-wide eQTL fine-mapping and expression specificity

- **`run_susie_finemap.py`**: Runs SuSiE fine-mapping over one cohort and cell
  type's genes, via cellink's tensorQTL wrapper in `cis_susie` mode. Produces the
  per-(cohort, celltype) credible sets every later stage keys off.
  `--gene-selection top-n` (default, top 50 by P) or `genomewide-significant`
  (P<5e-8, writes to `results/finemap_genomewide_expanded/` instead).
- **`compute_tau_all_genes.py`**: Computes the tau cell-type-specificity index for
  every gene in a cohort from per-celltype pseudobulk expression.

## 2. Candidate selection

- **`dense_trans_scan_lead_variant.py`**: Tests a single variant's effect against
  every gene genome-wide, rather than only against tensorQTL's pre-filtered trans
  hits. Run per candidate variant once it has cleared the other selection filters.
  With `--variants-csv` (default list `scripts/common/resolved_trans_scan_variants.csv`)
  it scans every listed variant in one job, writing all scans to one parquet and
  the per-gene summary `xcl1_xcl2_strategy_resolved_trans_scan_summary.csv`.
- **`xcl1_xcl2_selection_strategy_celltype_paralog_trans.py`**: Applies the
  three-criterion selection strategy (an ambiguous cell-type-specific credible
  set, an established trans effect from the locus's own resolved variant, and a
  reciprocal cis effect on a near-identical paralog) and ranks the genes clearing
  all three by tau, paralog reciprocal-effect P and trans P. Reads the outputs of
  the next two scripts and the trans-scan summary (`--trans-summary`).
- **`xcl1_xcl2_selection_strategy_pipband_tauonly.py`**: Ranks credible sets in the
  ambiguous PIP band by tau; writes `xcl1_xcl2_strategy_pipband_tauonly_ranking.csv`.
- **`xcl1_xcl2_paralog_effect_matched_celltype.py`**: Tests each candidate's
  tied variants on its closest paralog in the credible set's own cell type; writes
  `xcl1_xcl2_paralog_effect_matched_celltype.csv`.
- **`xcl1_xcl2_selection_strategy_pipband_paralog.py`**: Finds each PIP-band gene's
  closest paralog and its reciprocal cis effect; writes
  `xcl1_xcl2_strategy_pipband_paralog_stage4.csv`, which the paralog-effect script
  reads.
- **`xcl1_xcl2_selection_strategy.py`**: Shared, not run directly. Credible-set,
  tau, paralog and trans helpers for the selection scripts.
- **`candidate_literature_ld_and_conditional.py`**: Computes genotype-based LD and
  a joint conditional regression between a candidate variant and a second
  reference variant for the same gene. `--pairs` selects the built-in XCL2 pairs
  (credible sets 2 and 3 against the lead, and against each other).

## 3. Sequence-model variant scoring

- **`borzoi_variant_effects.py`**: Shared scoring library, not usually run
  directly. Provides credible-set variant loading, exon-bin resolution, and
  allele orientation used by every Borzoi and scooby scoring script here.
  Requires `embpy`.
- **`scooby_variant_effects.py`**: Scores every member of a credible set with
  scooby at single-cell resolution. Flags let output be redirected away from the
  production results tree and force a given checkpoint's architecture, so an
  alternative checkpoint's scores can never overwrite production's. Requires
  `embpy`.
- **`submit_scooby5088_rescore.py`**: Throttled LSF submission driver for the
  full per-credible-set rescore. `--model {scooby,borzoi}` picks the worker
  script; `--population {original,genomewide_expanded}` picks the fine-mapping
  population and output root.
- **`score_full_cis_window.py`**: Scores every tensorQTL-tested variant across a
  gene's whole cis-window with scooby, rather than only each credible set's tied
  members. `--scooby-model`/`--cardinal-embedding-path`/`--output-tag` override
  the checkpoint. Requires `embpy`.
- **`score_borzoi_full_cis_window.py`**: The same full-cis-window scan with plain
  Borzoi, RNA tracks only. Requires `embpy`.
- **`score_borzoi_full_cis_window_allcategories.py`**: Extends the Borzoi
  full-cis-window scan to every available track across all assay categories.
  Requires `embpy`.
- **`alphagenome_xcl1_xcl2_candidates.py`**: Scores a locus's resolved anchor and
  its tied credible-set candidates with AlphaGenome, giving a third independent
  sequence-to-function model alongside scooby and Borzoi, and reports whether
  AlphaGenome's own top pick within each tie agrees. Requires `embpy` and the
  AlphaGenome API key.

## 4. Benchmark population and model comparison

- **`build_celltype_borzoi_track_mapping.py`**: Maps each cohort cell type onto its
  best-matching Borzoi output track, recording match quality so unmatched cell
  types can be excluded from track-matched comparisons.
- **`scooby_borzoi_convergence_lib.py`**: Shared, not run directly. PIP-rank
  percentile, AUPRC population, control LD, matching of the fine-mapped credible
  sets to the scored ones, and the score coverage table. Coverage tables go to
  `results/finemap/_supplementary/score_coverage_*.csv`; a script exits with an
  error when an enforced coverage falls below 95%, because the model scores then
  do not cover the fine-mapped credible sets.
- **`build_borzoi_auprc_baseline_todo.py`**: Builds the positive/control benchmark
  population from the eQTL-concordance table at a given PIP threshold, and the
  deduplicated list of variants needing a Borzoi score (the scoring input).
- **`score_borzoi_auprc_baseline.py`**: Scores a shard of that variant list with
  Borzoi, optionally restricted to each row's own track-matched target track.
  Checkpoints progress so a shard can resume. Requires `embpy`.
- **`build_notebook_auprc_comparison.py`**: Joins the benchmark population with the
  track-matched Borzoi scores and the scooby scores into one comparison table,
  restricted to cell types with a genuine Borzoi track match.
- **`auprc_ld_pruned_controls.py`**: Adds each control variant's maximum LD
  against any same-gene positive to the Supplementary Fig. S2b population
  (`notebook_auprc_comparison_v3_complete.csv`, the scored population), and prints
  AUPRC before and after dropping controls above the clumping threshold.
- **`build_auprc_population_scooby5088.py`**: Puts the 5,088-donor checkpoint's
  scooby score on every row of the Supplementary Fig. S2b population, and writes
  the score coverage.
- **`build_percelltype_correlation_scooby5088.py`**: Per-cell-type Spearman
  correlation of scooby and track-matched Borzoi score magnitudes with the eQTL
  effect size (Supplementary Fig. S2b).
- **`aggregate_scooby_convergence.py`**: Per credible set, the PIP rank of scooby's
  top-scoring member and its score percentile against matched controls
  (Supplementary Fig. S3a-c). Credible sets come from `--credible-sets-root`; each
  is matched by shared members to the credible set scored in the 5,088-donor
  rescore tree (`--results-root`), whose scores it reuses. Writes
  `_scooby5088_epoch10_full_rescore/aggregated/scooby_convergence_all_cohorts.csv`
  and the membership and score coverage.
- **`aggregate_expanded_scooby_results.py`**: AUPRC population of the genome-wide
  expanded fine-mapping: PIP>0.9 SNV members of the credible sets under
  `--credible-sets-root` (positives) and the scored controls of the same genes,
  in UK Biobank's track-matched cell types, with scooby scores from the scored
  expanded tree; writes `auprc_population_scooby5088_expanded.csv` and the score
  coverage.
- **`build_fig2bc_expanded_complete.py`**: Adds the track-matched Borzoi score and
  each control's maximum LD to a positive to the expanded AUPRC population, and
  writes the Borzoi score coverage. The `traitgym_matched/` scripts import its
  loaders and read this population.

## 5. TraitGym-matched benchmark (`traitgym_matched/`)

- **`run_pipeline.sh`**: LSF dependency chain over the steps in `steps.sh`.
- **`steps.sh`**: One benchmark step per argument: resources, LD scores, VEP cache,
  candidate pool, VEP annotation, control matching, scoring submission.
- **`fetch_resources.py`**: Downloads TraitGym's matching resources: Ensembl 107 GTF,
  ENCODE V3 cCREs, Pan-UKB EUR LD scores and the Ensembl VEP 109 cache.
- **`ldscore_to_tsv.py`**: Converts the Pan-UKB EUR LD-score Hail table to TSV.
- **`build_pool.py`**: Builds the candidate pool: PIP>0.9 positives of the track-matched
  cell types, and per cell type every variant with PIP<0.01 for all fine-mapped genes,
  outside all credible sets and within 95 kb of the nearest gene's exons.
- **`match_controls.py`**: TraitGym's control matching: VEP consequences refined by ENCODE
  cCREs, then per cell type, consequence and chromosome the nine nearest unused candidates
  per positive on MAF, LD score and distance to the nearest protein-coding TSS.
- **`count_positive_exclusions.py`**: Counts the PIP>0.9 positives at each step of
  `match_controls.py` (coding/splice consequence, no Pan-UKB LD score, per-chromosome
  subsampling) with that script's own functions; writes `positive_exclusions.csv`.
- **`submit_scoring.py`**: Submits scooby and Borzoi GPU scoring shards for the matched
  controls, and `auprc.py` once they finish.
- **`score_scooby_variant_list.py`**: Scores a list of (cell type, gene, variant) rows with
  scooby, resuming from a shard's existing output. Requires `embpy`.
- **`auprc.py`**: scooby and track-matched Borzoi AUPRC on the matched set, TraitGym's
  chromosome-weighted AUPRC, and the scooby-Borzoi difference with a gene-level bootstrap
  (Fig. 2d); writes the share of matched variants with both scores.

## 6. Prior-informed fine-mapping

- **`xcl2_informed_susie.py`**: Runs SuSiE for XCL2 in CD8+ effector-memory T
  cells with a flat prior, a Borzoi prior from the cell-type-matched track, and a
  scooby prior (5,088-donor checkpoint), for both credible sets' candidates
  (Fig. 2e, Supplementary Fig. S3g); writes
  `xcl2_track_matched_vs_scooby5088_informed_susie.csv` and the prior coverage.
- **`xcl2_borzoi_sniff_informed_susie.py`**: SuSiE and HiData helpers for the
  informed runs; its `embpy` phase writes the Borzoi track-category map that
  `xcl2_informed_susie.py` uses.

## 7. Paralog effects and read-assignment controls

- **`xcl1_xcl2_effect_by_celltype.py`**: Collects the tensorQTL cis effects of
  rs61801331 and rs77045810 on XCL1 and XCL2 in every cell type testing both genes
  (Fig. 2f).
- **`xcl1_xcl2_mismapping_control.py`**: Tests at the BAM level whether an
  opposite-sign paralog effect could be reads being reassigned between two
  near-identical genes, by tallying uniquely-mapped and multi-mapped reads per
  donor stratified by genotype, using the aligner's own gene and
  multi-mapping tags. Also writes the per-donor BAM manifest.
- **`xcl1_xcl2_bam_reads.py`**: Extracts every XCL1/XCL2-tagged read from each donor's
  BAM with its alignment, CellRanger tags and edit distance to both genes'
  strand-matched reference sequence. Sharded over donors.
- **`xcl1_xcl2_read_control.py`**: Rebuilds per-donor, per-cell type XCL1/XCL2 counts
  from the reads CellRanger counted, checks them against the count matrix, and tests
  rs61801331 with all counted reads and with reads covering no common variant
  (Supplementary Fig. S3i, Supplementary Note 2). The pool with truncated BAMs it
  excludes is listed in `configs/restricted_ids.json` (`{"truncated_pools": [...]}`),
  which is not shipped.
- **`xcl1_xcl2_exon_identity.py`**: Percent identity between XCL1's and XCL2's
  strand-matched coding sequence and full exons, per exon, from the CellRanger
  GRCh38-2020-A reference the reads were counted against (Supplementary Note 2).
- **`xcl1_xcl2_conditional.py`**: Tests rs61801331, rs77045810 and rs145612363 on XCL1
  and XCL2, marginally and conditional on each gene's other conditionally independent
  cis-eQTLs (Supplementary Fig. S3h).

## 8. Independent-cohort replication

- **`fetch_and_preprocess_onek1k.py`**: Downloads and preprocesses the public
  OneK1K genotype and single-cell expression data into a `HiData` object, via
  cellink's own resource loader. Run before the other OneK1K scripts.
- **`build_onek1k_celltype_qc.py`**: Maps OneK1K's native cell-type labels onto
  the study's cell-type vocabulary, with per-label QC.
- **`onek1k_xcl1_xcl2_nominal_irnt.py`**: Runs nominal cis-eQTL tests for the full
  candidate variant set against both paralogs in OneK1K, using the same
  inverse-normal transform and tensorQTL settings as the primary cohorts, so
  effect sizes are directly comparable. Also performs the cross-cohort allele
  alignment check.
- **`xcl1_xcl2_ukb_gh_nominal_all19.py`**: The same nominal cis-eQTL scan for the
  candidate variant set in the UK Biobank-European and both Genes & Health
  sub-cohorts, from the prebuilt `HiData` stores and this study's canonical
  eQTL settings.

## 9. External annotation and cross-reference

- **`xcl1_xcl2_gtex_opentargets_crossref.py`**: Cross-references the candidate
  variants against externally supplied GTEx and Open Targets exports for both
  paralogs, reconciling each source's own reference/alternate allele convention.
- **`xcl1_xcl2_favor_annotation.py`**: Retrieves candidate cis-regulatory element
  and promoter-enhancer annotations for the candidate variants from the FAVOR
  database.
- **`xcl2_cs3_h3k4me3_chipatlas.py`**: Checks public CD8+ T-cell H3K4me3 ChIP-seq
  data via ChIP-Atlas for a peak overlapping a given variant, requiring
  replication across independent experiments rather than a single dataset.
  Parameterized by variant, so it can be re-invoked per candidate.
- **`xcl2_cs3_dnase_chipatlas.py`**: The same replication check using DNase-seq
  footprints instead of H3K4me3. Also parameterized by variant.
- **`xcl1_xcl2_cs3_variant_rsids.py`**: Resolves variant IDs to rsIDs from Ensembl REST,
  matched on position and alleles, for figure and table labelling. Parameterized by
  variant set.
- **`xcl2_ccre_nearest.py`**: Finds each XCL2 credible-set candidate's nearest ENCODE
  cCRE in the UCSC Genome Browser's `encodeCcreCombined` track (REST API) and its
  distance in bp; writes `xcl2_ccre_nearest.csv` with the track's download time.
