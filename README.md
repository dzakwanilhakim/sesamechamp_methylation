# HNSCC Methylation Preprocessing Pipeline

Headless pipeline derived from `1_SESAME_PIPELINE.Rmd` and `2_CHAMP_PIPELINE.Rmd`.
Two stages, each an `Rscript`, sharing a single `config.yml` and a structured logger.

```
hnscc-preproc/
├── config.yml                       # paths + all cutoffs
├── R/
│   ├── pipeline_helpers.R           # logger, config loader, CSV discovery
│   ├── utils_preprocessing.R        # YOUR existing helpers
│   ├── utils_basic_function.R       # YOUR existing helpers
│   └── utils.r                      # YOUR existing helpers
├── scripts/
│   ├── 00_setup.R                   # one-time install of Bioc + CRAN deps
│   ├── 01_sesame.R                  # IDAT → results/B_sesame.rda
│   └── 02_champ.R                   # B_sesame.rda → results/methylset_idat_clean.rda
├── data/
│   └── IDAT_DATA/                   # IDAT files + ONE .csv sample sheet
├── results/
├── logs/
├── qc/
└── run_pipeline.sh
```

## Sample sheet (single source of truth)

There is no external `.rda` samplesheet. Metadata lives in **one CSV inside `data/IDAT_DATA/`**.

Required columns:

| Column            | Notes                                                   |
|-------------------|---------------------------------------------------------|
| `Sample_Name`     | Final column name in the beta matrix; what ChAMP uses   |
| `Sentrix_ID`      | Includes GSM prefix, e.g. `GSM2319952_3998928045`       |
| `Sentrix_Position`| e.g. `R01C01`                                           |
| `Platform`        | Used implicitly by ChAMP; values: `450K`, `EPIC`        |

Any extra columns (sample type, tumor grade, batch, etc.) are passed through
into the final `pd_idat_clean`.

The pipeline reconstructs the SeSAMe IDAT prefix as
`paste(Sentrix_ID, Sentrix_Position, sep="_")`, e.g.
`GSM2319952_3998928045_R01C01`, and uses it to match `names(ssets)` from
`sesame_read()`. After processing, the beta matrix columns are renamed from
the IDAT prefix to `Sample_Name`.

The CSV must be the **only** `.csv` in `data/IDAT_DATA/`. Both stages fail
loudly if zero or more than one CSV is present, so the source of metadata
is never ambiguous.

## What you still need to provide

The three utility files referenced by the original Rmds:

- `R/utils_preprocessing.R`
- `R/utils_basic_function.R`
- `R/utils.r`

These define `sesame_read()`, `pOOBAH_ssets()`, `check_false_counts()`,
`betas_list_to_df()`, `sort_column()`, `sort_row()`, and `count_value()`.
The scripts source them via paths in `config.yml`.

And the data:

- `data/IDAT_DATA/*.idat`  — the IDAT files
- `data/IDAT_DATA/*.csv`   — exactly one sample sheet (columns above)

## Running on WSL

```bash
# 1. Install dependencies (once)
bash run_pipeline.sh setup

# 2. Run end-to-end
bash run_pipeline.sh

# Or stage-by-stage
bash run_pipeline.sh sesame
bash run_pipeline.sh champ
```

Each stage writes a timestamped log under `logs/` and the final `.rda`
under `results/`.

## WSL-specific notes

- **Filesystem location.** Keep the project under your Linux home
  (`~/hnscc-preproc`), not under `/mnt/c/`. IDAT I/O across the 9P
  filesystem boundary is roughly 10× slower than ext4 on WSL2.
- **Memory.** ChAMP's `champ.import()` is heavy. With hundreds of samples
  across 450K + EPIC, expect at least 32 GB RAM needed. If you hit OOM:
  - Process platforms separately (set `champ.arraytypes` to a single
    value in `config.yml` and run twice).
  - Bump WSL2 memory in `~/.wslconfig`:
    ```
    [wsl2]
    memory=48GB
    swap=16GB
    ```
- **R version.** Pipeline targets R ≥ 4.3 and Bioconductor 3.18. If your
  distro ships an older R, install from CRAN's apt repo or use `rig`.
- **First setup is slow.** Bioconductor installs (minutes to ~1 h
  depending on system libs). `sesameDataCache()` also downloads several
  hundred MB of annotation data.

## Configuration

All paths and cutoffs live in `config.yml`. Original Rmd parameters
preserved verbatim:

- `sesame.poobah_pval = 0.01`
- `sesame.dye_bias_method = "nonlinear"` (the Rmd chooses this in §4.2)
- `champ.filter.*` — every cutoff from the original `champ.filter()` call
- `champ.impute.SampleCutoff_primary = 0.10` — original code uses the
  0.10 result as `B_idat_clean`. The 0.05 result is also computed and
  reported in logs for comparison.

The CSV column names are configurable too (`sesame.sample_name_col`,
`sesame.sentrix_id_col`, `sesame.sentrix_pos_col`), in case your sample
sheet uses different headers.

## A note about the original `champ.filter()` call

The Rmd imports both 450K and EPIC via `champ.import()`, concatenates
the detection-p and beadcount matrices, but then calls
`champ.filter(..., arraytype = "450K")` on the merged matrix. Probe
annotations differ between platforms, so 450K filtering applied to a
matrix containing EPIC probes will mis-classify some EPIC-only probes
during the `filterSNPs` / `filterMultiHit` / `filterXY` steps.

This pipeline preserves that behavior to match your original output.
For platform-separate filtering, set `champ.arraytypes: ["450K"]` and
run, then `["EPIC"]` and run again with a different `champ_out` path.

## Logs

Each stage produces `logs/<stage>_<timestamp>.log` containing:

- Per-step `[STEP]` headers
- Per-step `[INFO] Done '...' in X.X s`
- Matrix dimensions at every transition
- Reconciliation report: prefixes in CSV vs. on disk
- Dropped-sample lists from `champ.impute()` at both cutoffs
- Full `sessionInfo()` at the end (for reproducibility)

## Reproducing a single stage

Stages are independent given their inputs:

- `scripts/01_sesame.R` only needs IDATs + the CSV in `IDAT_DATA/`.
- `scripts/02_champ.R` only needs `results/B_sesame.rda` + IDATs + the
  CSV in `IDAT_DATA/`.

Re-run stage 2 with different filter/impute cutoffs without re-running
SeSAMe — just edit `config.yml`:

```bash
bash run_pipeline.sh champ
```
