# Workflow conventions

- Run everything from the repo root:
  `../cellink_paper_data/snakemake_venv/bin/snakemake -s workflow/Snakefile --profile workflow/profile`;
  the full run is submitted as an LSF job with `workflow/submit_controller.sh` (extra args go to snakemake).
- `data/` (and `results/`, `logs/`) link to the output root
  `/lustre/scratch124/humgen/projects_v2/cardinal_analysis/analysis/la17/cellink_analysis/cellink_paper_data/data`.
  Every output goes under `data/`. Results made outside the workflow (`config["inputs"][...]`) are read-only inputs.
- Code: `source env/cellink.sh` activates `$CELLINK_ENV`, an environment built from
  `environment/environment.yml` with cellink-tools 0.3.0 and hidata 0.1.0 from PyPI; `$PY` is its python.
- API: `hidata.HiData(G=..., C=..., S=None, group_id=...)` holds the genotypes in `hd.G`;
  `hd.sel(G_obs=, G_var=, C_obs=, C_var=, S_obs=)` selects at each level.
  `cellink.io.read_zarr_hd(path, backend, n_threads)` and `hidata.read_zarr_hd(path, var_columns, lazy)` read a store.
- Each rule sets `threads`, `resources: queue=..., mem_mb=..., runtime=<minutes>` and
  `log: "data/logs/smk/<rule>/<wildcards>.log"`, and runs
  `shell: ENV + " $PY scripts/... > {log} 2>&1"` (`ENV` and `INPUTS` come from `rules/common.smk`).
  Queues: normal (<=12 h), long (<=48 h), week (<=7 d); the controller runs on week; GPU work is out of scope.
- Each rules file ends with a rule `<area>_all` collecting its final outputs.
- Scooby training and scooby scoring run outside the workflow; rules read their outputs from `INPUTS` paths.
- The group file quota is nearly full: write few, large files; never one file per gene.
- Code comments are at most 5 words, with no comment at a file's top; READMEs say what each script
  is, without history or change notes.

## Raw third-party inputs
- Downloads and tools that are inputs, not results, are linked read-only into `data/` and
  not fetched again (file quota): `data/external/onek1k_cellink_data` and
  `data/traitgym_resources/{UKBB.EUR.ldscore.ht,UKBB.EUR.ldscore.tsv,vep_cache,hail_venv,GRCh38-cCREs.bed,Homo_sapiens.GRCh38.107.chr.gtf.gz,ensembl-vep_release_109.1.sif}`,
  and `data/external/heoca_cellxgene/heoca_6725ee8e-ef5b-4e68-8901-61bd14a1fe73.h5ad` (raw HEOCA atlas; the notebook reads
  its cell-type and tissue labels and detection counts).
  Small fetchers (GTEx/OpenTargets, FAVOR, cCRE, ChIP-Atlas, rsIDs, GWAS catalog) run as rules.
- Rules list these paths as plain inputs; do not declare them as outputs.

## Host selection
- `resources: select="model==Intel_Platinum"` adds a term to the LSF `select[]` string
  (default `"none"`); used by the timing benchmark.

## HCA GWAS enrichment (`rules/hca.smk`)

- Final tables: `data/hca_gwas_results/heoca_endoderm/<trait>/combined_cauchy.csv` for
  `<trait>` in IBD, CrohnsDisease, NAFLD; 40 cell types,
  columns scDRS, Seismic, SLDSC_binary, SLDSC_continuous_specificity, SLDSC_continuous_sclinker,
  p_cauchy, neg_log10_p_cauchy. `rules.hca_all.input` lists the three files.
- Per-method tables next to them: `scdrs_normal_ct.csv`, `seismic_normal_assoc.csv`,
  `sldsc_<flavor>_normal_results.csv`, `<trait_lower>_magma.genes.out`.
- Shared inputs: `data/hca_gwas_results/references.tsv`, `heoca_endoderm/atlas_counts.h5ad`,
  `heoca_endoderm/sldsc_prep/` (gene coordinates, gene scores, `normal/cts_<flavor>.txt` with
  their LD scores in `normal/cts_<flavor>_ldscores/`, and the all-genes control every cts line
  conditions on, `normal/control_ldscores.txt` and `normal/cts_control_ldscores/`).
- The `hca` config key (defaults in `rules/hca.smk`) overrides out_root, traits, cell types,
  chromosomes and the LD-score split (`ld_parts` jobs per flavor, `control_parts` for the control,
  `ld_threads` each).

## Cell types (core.smk)
- `checkpoint core_build_hidata` writes `data/hidata/{cohort}.hd.zarr` and
  `data/hidata/{cohort}.celltype_qc.csv` (cohort, celltype, n_pseudobulk_donors, n_donors_ge10_cells,
  passes_qc); a cell type passes with >=100 donors having >=10 cells.
- In any rules file, `core_celltypes(cohort)` returns the passing cell types of `ukb_european`,
  `gh_pakistani`, `gh_bangladeshi`, or `gh_combined` (passing in both G&H ancestries); call it only inside
  input functions or `params` lambdas, since it waits for the checkpoint.
  `core_eqtl(cohort, mode="cis_nominal")` returns that cohort's `data/eqtl/{cohort}/{ct}/tensorqtl*.parquet` list.
- Paths the scripts write under `results/...` are declared as `data/...` (`results` links to `data`), e.g.
  `data/eqtl/{cohort}/{celltype}/tensorqtl.parquet`, `data/finemap/{cohort}/{celltype}/susie_credible_sets.parquet`.
