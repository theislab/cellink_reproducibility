# cellink entry points and their preparation code (Supplementary Table S5)

- **`count_preparation_lines.py`**: Counts, for each of the 34 cellink calls in
  Supplementary Table S5, the distinct source lines (coverage.py executed
  statements) of cellink and hidata that run from the call until the underlying
  tool is reached: tensorQTL's mapping or SuSiE fit, the MAGMA or LDSC command line,
  scDRS, the scooby/Borzoi model or scPoli. A stub raises at that point. Functions
  that cellink implements natively (`HiData.sel`, `get_onek1k`, `coloc_abf`,
  `run_seismic_torch`, `compute_acat` and the S-LDSC
  annotation builders) are counted to completion.
  - Each call runs in its own process on small synthetic inputs, or on the real
    reference files and checkpoints where a call needs them. Reference data come
    from the cellink data cache, with downloads served from that cache.
  - Five calls query web APIs live: the GWAS Catalog study summary (row 8), and
    Ensembl gene annotation for the MAGMA references, the MAGMA gene locations,
    S-LDSC preprocessing and the gene-coordinate file (rows 16, 17, 22 and 25).
  - `get_onek1k` (row 7) loads the OneK1K data that `fetch_and_preprocess_onek1k.py`
    writes to `data/external/onek1k_cellink_data` (`--onek1k-home` points elsewhere)
    and needs a working sgkit import.
  - Both applications are traced on the cellink and hidata versions pinned in
    `environment/environment.yml`; the scooby and scpoli rows get a copy of them. `HiData` lives in
    hidata, so hidata lines count alongside cellink's: the selection of
    row 1, the pseudobulk aggregation inside `run_tensorqtl` (rows 2-6) and the
    HiData construction inside `get_onek1k` (row 7).
  - A call that checks its environment by running the Python interpreter
    (`python -c ...`, the tensorQTL q-value check) is told the check passed.
  - The scooby calls run in the `scooby_train` environment, the scPoli embedding in
    `scpoli_embedding`, and all others in the environment of `env/cellink.sh`.
  - Exits non-zero when a call crashes or raises before reaching its tool.
  - Writes:
    - `data/entry_point_lines/preparation_lines.csv`: one row per call, with the
      hidata share of its lines and the cellink and hidata versions
    - `data/entry_point_lines/summary.json`: number of calls, distinct entry
      points, and the union of distinct lines across all calls, a line shared by
      several calls counted once
    - `data/entry_point_lines/traces/`: the executed lines per call

Rule `entry_points` (`workflow/rules/entry_points.smk`, 4 cores, 64 GB) runs it on
the OneK1K data in `data/external/onek1k_cellink_data`; `entry_points_all`
collects its outputs.
