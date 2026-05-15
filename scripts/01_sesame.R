#!/usr/bin/env Rscript
# scripts/01_sesame.R
#
# Stage 1: SeSAMe-based IDAT preprocessing.
#
# Reads IDAT files, applies pOOBAH masking, NOOB normalization, and dye-bias
# correction, then exports a beta-value matrix (CpG x sample) restricted to
# CpGs common across all samples.
#
# Sample identification:
#   The IDAT directory must contain exactly one .csv with columns
#       Sample_Name, Sentrix_ID, Sentrix_Position
#   The SeSAMe-generated names of the SigDF list are IDAT prefixes
#       e.g. "GSM2319952_3998928045_R01C01"
#   We reconstruct the same prefix from the CSV as
#       paste(Sentrix_ID, Sentrix_Position, sep = "_")
#   and rename ssets to Sample_Name for the final beta matrix.
#
# Input:
#   data/IDAT_DATA/                (IDAT files + one .csv sample sheet)
#
# Output:
#   results/B_sesame.rda           (object: B_idat_sesame, data.frame)
#   qc/<sample>_qq_*.png           (optional, if sesame.qc_plots is true)
#   logs/01_sesame_<timestamp>.log
#
# Usage:
#   Rscript scripts/01_sesame.R [--config config.yml]

suppressPackageStartupMessages({
  library(optparse)
})

# ---- Parse args ----
opt_list <- list(
  make_option(c("-c", "--config"), type = "character", default = "config.yml",
              help = "Path to config.yml [default: %default]")
)
opt <- parse_args(OptionParser(option_list = opt_list))

# ---- Load helpers and config ----
source("R/pipeline_helpers.R")
cfg <- load_config(opt$config)

init_logger("01_sesame", cfg$paths$log_dir)
on.exit(close_logger(), add = TRUE)

# ---- Sanity checks ----
with_timing("sanity checks", {
  assert_dir(cfg$paths$idat_dir, "IDAT directory")
  assert_file(cfg$paths$utils_preprocessing, "utils_preprocessing")
  assert_file(cfg$paths$utils_basic, "utils_basic_function")
  log_info("IDAT dir: ", cfg$paths$idat_dir)
})

# ---- Load packages and user utilities ----
with_timing("load packages", {
  suppressPackageStartupMessages({
    library(sesame)
    library(sesameData)
  })
  tryCatch(sesameData::sesameDataCache(),
           error = function(e) log_warn("sesameDataCache: ",
                                        conditionMessage(e)))
  source(cfg$paths$utils_preprocessing)
  source(cfg$paths$utils_basic)
  log_info("Loaded sesame + user utilities")
})

# ---- Load sample sheet (CSV in IDAT_DATA) ----
samplesheet <- with_timing("load sample sheet", {
  required <- c(cfg$sesame$sample_name_col,
                cfg$sesame$sentrix_id_col,
                cfg$sesame$sentrix_pos_col)
  df <- read_idat_samplesheet(cfg$paths$idat_dir, required_cols = required)

  # Reconstruct IDAT prefix: Sentrix_ID already includes the GSM token,
  # so the prefix is just <Sentrix_ID>_<Sentrix_Position>.
  df$.idat_prefix <- paste(df[[cfg$sesame$sentrix_id_col]],
                           df[[cfg$sesame$sentrix_pos_col]],
                           sep = "_")

  if (anyDuplicated(df$.idat_prefix)) {
    dups <- df$.idat_prefix[duplicated(df$.idat_prefix)]
    stop("Duplicated IDAT prefixes in sample sheet:\n  ",
         paste(unique(dups), collapse = "\n  "))
  }
  if (anyDuplicated(df[[cfg$sesame$sample_name_col]])) {
    dups <- df[[cfg$sesame$sample_name_col]][
      duplicated(df[[cfg$sesame$sample_name_col]])]
    log_warn(sprintf(
      "Duplicated %s values in sample sheet (this WILL collide on rename): %s",
      cfg$sesame$sample_name_col,
      paste(unique(dups), collapse = ", ")))
  }
  log_info(sprintf("Sample sheet rows: %d", nrow(df)))
  df
})

# ---- 1. Read IDAT ----
ssets <- with_timing("sesame_read (IDAT -> SigDF list)", {
  out <- sesame_read(dataDir = cfg$paths$idat_dir)
  log_info(sprintf("Read %d IDAT prefixes", length(out)))
  out
})

# ---- Reconcile ssets names with sample sheet ----
with_timing("reconcile IDATs with sample sheet", {
  prefixes_on_disk <- names(ssets)
  prefixes_in_csv  <- samplesheet$.idat_prefix

  in_csv_not_on_disk <- setdiff(prefixes_in_csv, prefixes_on_disk)
  on_disk_not_in_csv <- setdiff(prefixes_on_disk, prefixes_in_csv)

  if (length(in_csv_not_on_disk)) {
    log_warn(sprintf(
      "%d sample(s) listed in CSV have no IDAT files on disk:",
      length(in_csv_not_on_disk)))
    for (p in utils::head(in_csv_not_on_disk, 10)) log_warn("  ", p)
    if (length(in_csv_not_on_disk) > 10)
      log_warn(sprintf("  ... and %d more",
                       length(in_csv_not_on_disk) - 10))
  }
  if (length(on_disk_not_in_csv)) {
    log_warn(sprintf(
      "%d IDAT prefix(es) on disk have no CSV row (will be DROPPED):",
      length(on_disk_not_in_csv)))
    for (p in utils::head(on_disk_not_in_csv, 10)) log_warn("  ", p)
    if (length(on_disk_not_in_csv) > 10)
      log_warn(sprintf("  ... and %d more",
                       length(on_disk_not_in_csv) - 10))
  }

  # Keep only ssets that have a row in the sample sheet.
  keep <- intersect(prefixes_on_disk, prefixes_in_csv)
  if (length(keep) == 0) {
    stop("No overlap between IDAT prefixes on disk and sample sheet. ",
         "Check that Sentrix_ID/Sentrix_Position reconstruct the IDAT prefix.")
  }
  ssets <<- ssets[keep]
  log_info(sprintf("Samples kept after reconciliation: %d", length(ssets)))
})

# ---- 2. pOOBAH ----
ssets_poobah <- with_timing(
  sprintf("pOOBAH masking (pval = %g)", cfg$sesame$poobah_pval), {
    initial_passed <- check_false_counts(ssets)
    log_info(sprintf("Initial passed-probe summary: median=%s",
                     stats::median(unlist(initial_passed))))
    out <- lapply(ssets, function(df) {
      pOOBAH_ssets(df, pval = cfg$sesame$poobah_pval)
    })
    passed <- check_false_counts(out)
    log_info(sprintf("Post-pOOBAH passed-probe summary: median=%s",
                     stats::median(unlist(passed))))
    out
  })

# ---- 3. NOOB normalization ----
ssets_noob <- with_timing("NOOB normalization", {
  lapply(ssets_poobah, noob)
})

# ---- 4. Dye-bias correction ----
if (isTRUE(cfg$sesame$qc_plots)) {
  with_timing("QC: dye-bias QQ plots", {
    dir.create(cfg$paths$qc_dir, showWarnings = FALSE, recursive = TRUE)
    set.seed(cfg$sesame$qc_seed)
    idx <- sample(seq_along(ssets_noob),
                  min(cfg$sesame$qc_n_samples, length(ssets_noob)))
    for (i in idx) {
      nm <- names(ssets_noob)[i]
      if (is.null(nm) || nm == "") nm <- sprintf("sample_%03d", i)
      sset <- ssets_noob[[i]]

      png(file.path(cfg$paths$qc_dir, sprintf("%s_qq_before.png", nm)),
          width = 600, height = 600)
      try(sesameQC_plotRedGrnQQ(sset), silent = TRUE)
      dev.off()

      png(file.path(cfg$paths$qc_dir,
                    sprintf("%s_qq_after_linear.png", nm)),
          width = 600, height = 600)
      try(sesameQC_plotRedGrnQQ(dyeBiasL(sset)), silent = TRUE)
      dev.off()

      png(file.path(cfg$paths$qc_dir,
                    sprintf("%s_qq_after_nonlinear.png", nm)),
          width = 600, height = 600)
      try(sesameQC_plotRedGrnQQ(dyeBiasNL(sset)), silent = TRUE)
      dev.off()
    }
    log_info(sprintf("Wrote %d QC plots to %s", 3 * length(idx),
                     cfg$paths$qc_dir))
  })
}

ssets_dyeBias <- with_timing(
  sprintf("dye-bias correction (%s)", cfg$sesame$dye_bias_method), {
    fn <- switch(cfg$sesame$dye_bias_method,
                 "linear"    = dyeBiasL,
                 "nonlinear" = dyeBiasNL,
                 stop("Unknown dye_bias_method: ", cfg$sesame$dye_bias_method))
    lapply(ssets_noob, fn)
  })

# Free memory before the next big step.
rm(ssets, ssets_poobah, ssets_noob); invisible(gc())

# ---- 5. Beta values + rename by Sample_Name + intersect CpGs ----
beta_df <- with_timing("getBetas + rename + intersect CpGs", {
  betas_processed <- lapply(ssets_dyeBias, getBetas)

  # Rename: ssets are keyed by IDAT prefix; map to Sample_Name via the CSV.
  prefix_to_name <- setNames(
    samplesheet[[cfg$sesame$sample_name_col]],
    samplesheet$.idat_prefix)

  new_names <- prefix_to_name[names(betas_processed)]
  if (anyNA(new_names)) {
    bad <- names(betas_processed)[is.na(new_names)]
    stop("Unmapped IDAT prefix(es) after rename: ",
         paste(utils::head(bad, 5), collapse = ", "),
         if (length(bad) > 5) sprintf(" (and %d more)", length(bad) - 5))
  }
  names(betas_processed) <- new_names
  log_info(sprintf("Renamed %d samples to Sample_Name", length(new_names)))

  # Intersect common CpGs across all samples.
  common_cpgs <- Reduce(intersect, lapply(betas_processed, names))
  log_info(sprintf("Common CpGs across all samples: %d", length(common_cpgs)))

  betas_intersected <- lapply(betas_processed, function(x) x[common_cpgs])
  out <- betas_list_to_df(betas_intersected)
  log_info(sprintf("Beta matrix: %d CpGs x %d samples",
                   nrow(out), ncol(out)))
  out
})

# ---- 6. Save ----
with_timing("save B_sesame.rda", {
  dir.create(dirname(cfg$paths$sesame_out), showWarnings = FALSE,
             recursive = TRUE)
  B_idat_sesame <- beta_df
  save(B_idat_sesame, file = cfg$paths$sesame_out)
  log_info("Wrote ", cfg$paths$sesame_out)
})

log_session_info()
log_info("=== Stage 01_sesame complete ===")
