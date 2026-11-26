# Software benchmark

Genotype-access wall-clock comparison: `cellink` vs. 7 established/
alternative genetics-data libraries, on the real chr21 UK Biobank-European
subset (4,783 donors x 134,987 variants), 4 access patterns, 10 cold-cache
trials each.

## Access patterns

| name | definition |
|---|---|
| `row` | one donor, all variants |
| `col` | one variant, all donors |
| `sv`  | 50 scattered variants, all donors |
| `sd`  | 50 scattered donors, all variants (the manuscript's headline pattern, donor-subset filtering, the realistic access pattern for QTL mapping) |

The same fixed rng seed (0) is used everywhere so every tool is asked for
the *identical* 50 indices in every trial.

## Tools benchmarked

`cellink` (`read_pgen_zarr` with `backend="zarr"`, wrapped in a
`hidata.HiData` and subset with `HiData.sel(G_obs=...)`/`sel(G_var=...)`,
on the 2-bit genotype store `stream_pgen_to_zarr` writes by default, chunks of
all donors x 1,024 variants),
`pgenlib` (direct), `bed_reader`, `pandas-plink`, `cyvcf2`, `bgen-reader`,
`sgkit` (the zarr store bio2zarr builds from the VCF, and the same store
rechunked donor-major into 64-donor blocks), and `Hail` (`MatrixTable`,
checkpointed).

## Files

- **`prepare_data.sh`**: builds every per-tool input file that is missing from
  `<data_root>` (PGEN -> BED/VCF/BGEN via `plink2`; zarr stores for cellink and
  both sgkit layouts; a Hail `MatrixTable` checkpoint).
- **`bench_one_tool.py`**: times one (tool, pattern) read in a fresh process and
  prints `RESULT,<tool>,<pattern>,<time_ms>`.
- **`bench_hail.py`**: the same for Hail, run in its own environment (`HAIL_PYTHON`).
- **`run_benchmark.sh`**: runs all (tool, pattern, trial) combinations,
  evicting the OS page cache (`vmtouch -e`) before every trial so each read is a
  genuine first-touch; `BENCH_TOOLS` restricts the tools.
- **`time_pgen_to_zarr_conversion.py`**: times the PGEN to cellink Zarr
  conversion, 10 cold-cache trials.

```
./prepare_data.sh <data_root> <source_pgen_prefix>
./run_benchmark.sh <data_root> ../../data/finemap/_supplementary/software_benchmark_raw_trials.csv [n_trials=10]
python time_pgen_to_zarr_conversion.py <data_root> ../../data/finemap/_supplementary/pgen_to_zarr_conversion_timing_raw_trials.csv 10
```

## Snakemake rules (`workflow/rules/benchmark.smk`)

- `benchmark_prepare`: links the BED/VCF/BGEN/sgkit/Hail inputs from
  `qtl_section/_scratch_cellink_bench` into `data/software_benchmark/chr21/` and
  writes `cellink_chr21.zarr` there with the cellink of `env/cellink.sh`.
- `benchmark_run` and `benchmark_conversion`: one 16-core job each on an
  Intel_Platinum host (`select="model==Intel_Platinum"`, 32 GB, queue `long`),
  the conversion after the benchmark so the two never share a node's page cache.
  They write `data/finemap/_supplementary/software_benchmark_raw_trials.csv` and
  `pgen_to_zarr_conversion_timing_raw_trials.csv`; the log starts with the host,
  CPU model and the cellink and hidata versions.
- `benchmark_all` collects these and the out-of-core table below.

## Out-of-core access (Fig. 2b)

- **`outofcore/prepare_stores.sh`**: writes the 2-bit cellink stores of chromosome
  21, chromosome 1, chromosomes 1-6 and all autosomes of the genome-wide PGEN.
- **`outofcore/run_peak_memory.py`**: computes every variant's allele frequency
  from each store, read fully into memory or chunk by chunk, in a fresh process per
  trial, and records the peak resident memory (4 threads, 3 trials). It loads the
  variant index but no other variant annotation (`var_columns=[]`). An optional
  comma-separated store list limits the run. Writes
  `data/finemap/_supplementary/outofcore_peak_memory_trials.tsv`.

```
./outofcore/prepare_stores.sh <data_root> <genome_wide_pgen_prefix>
python outofcore/run_peak_memory.py <data_root> ../../data/finemap/_supplementary/outofcore_peak_memory_trials.tsv 3 [chr21,chr1,...]
```

Rules `outofcore_prepare` (4 cores, 32 GB) and `outofcore_peak_memory` (4 cores,
110 GB, queue `long`) run these on
`core_dataset/genotypes/UKB/pgen/maf0.01/hard_calls_all/GRCh38_ukb_processed_autosomes`,
with the stores in `data/software_benchmark/outofcore/`.
