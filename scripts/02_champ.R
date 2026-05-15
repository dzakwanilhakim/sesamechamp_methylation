#!/usr/bin/env Rscript
# scripts/02_champ.R
#
# Stage 2: ChAMP filtering + imputation.
#
# Uses champ.import()'s built-in sample-sheet auto-discovery: the CSV that
# already sits in data/IDAT_DATA/ is the source of metadata (pd), and
# colnames of detP/beadcount come straight from Sample_Name. No external
# .rda samplesheet is needed.
#
# Input:
#   results/B_sesame.rda           (from stage 01)
#   data/IDAT_DATA/                (IDAT files + one .csv sample sheet)
#
# Output:
#   results/methylset_idat_clean.rda
#       objects: B_idat_clean, pd_idat_clean, pd_exclude
#   logs/02_champ_<timestamp>.log
#
# Usage:
#   Rscript scripts/02_champ.R [--config config.yml]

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

init_logger("02_champ", cfg$paths$log_dir)
on.exit(close_logger(), add = TRUE)

# ---- Sanity checks ----
with_timing("sanity checks", {
  assert_dir(cfg$paths$idat_dir, "IDAT directory")
  assert_file(cfg$paths$sesame_out, "stage-1 output B_sesame.rda")
  assert_file(cfg$paths$utils_preprocessing, "utils_preprocessing")
  assert_file(cfg$paths$utils_basic, "utils_basic_function")
  assert_file(cfg$paths$utils_misc, "utils.r")
  # Verify exactly one CSV is present so champ.import() doesn't pick
  # the wrong one silently.
  csv_path <- find_idat_csv(cfg$paths$idat_dir)
  log_info("ChAMP will use sample sheet: ", csv_path)
})

# ---- Load packages and user utilities ----
with_timing("load packages", {
  suppressPackageStartupMessages({
    library(ChAMP)
  })
  source(cfg$paths$utils_preprocessing)
  source(cfg$paths$utils_basic)
  source(cfg$paths$utils_misc)
  log_info("Loaded ChAMP + user utilities")
})

# ---- Load stage-1 output ----
with_timing("load B_sesame.rda", {
  load(cfg$paths$sesame_out)    # provides B_idat_sesame
  if (!exists("B_idat_sesame"))
    stop("Expected 'B_idat_sesame' in ", cfg$paths$sesame_out)
  log_info(sprintf("Sesame beta matrix: %d CpGs x %d samples",
                   nrow(B_idat_sesame), ncol(B_idat_sesame)))
})

# ---- champ.import() per platform ----
# champ.import() auto-discovers the CSV in `directory` and uses Sample_Name
# as the column key for detP/beadcount. We get pd back from each import.

import_platform <- function(arraytype, idat_dir) {
  log_info(sprintf("champ.import: arraytype=%s, dir=%s", arraytype, idat_dir))
  champ.import(directory = idat_dir, arraytype = arraytype)
}

imports <- with_timing("champ.import per platform", {
  out <- list()
  for (at in cfg$champ$arraytypes) {
    out[[at]] <- import_platform(at, cfg$paths$idat_dir)
  }
  out
})

# Build per-platform detP / bead matrices keyed by Sample_Name
extract_mat <- function(imp, key) {
  m <- as.data.frame(imp[[key]])
  colnames(m) <- imp$pd$Sample_Name
  m
}

detP_list <- lapply(imports, extract_mat, key = "detP")
bead_list <- lapply(imports, extract_mat, key = "beadcount")

# Take pd from the FIRST imported platform's import call. champ.import()
# discovers the entire CSV (all samples) on each call, so any one is fine,
# but we union the platforms' pd's to be safe.
pd <- with_timing("assemble pd from champ imports", {
  pd_rows <- do.call(rbind, lapply(imports, function(im) im$pd))
  pd_rows <- pd_rows[!duplicated(pd_rows$Sample_Name), , drop = FALSE]
  rownames(pd_rows) <- NULL
  log_info(sprintf("pd rows: %d", nrow(pd_rows)))
  pd_rows
})

# Intersect CpGs across SeSAMe beta and every platform's detP.
intersected_cpg <- with_timing("intersect CpGs (beta x detP per platform)", {
  cpgs <- rownames(B_idat_sesame)
  for (dp in detP_list) cpgs <- intersect(cpgs, rownames(dp))
  log_info(sprintf("Intersected CpGs: %d", length(cpgs)))
  cpgs
})

cbind_match_rownames <- function(df1, df2) {
  matched_df2 <- df2[match(rownames(df1), rownames(df2)), , drop = FALSE]
  cbind(df1, matched_df2)
}

detP <- with_timing("assemble detP matrix", {
  parts <- lapply(detP_list, function(m)
    m[rownames(m) %in% intersected_cpg, , drop = FALSE])
  Reduce(cbind_match_rownames, parts)
})

bead <- with_timing("assemble bead matrix", {
  parts <- lapply(bead_list, function(m)
    m[rownames(m) %in% intersected_cpg, , drop = FALSE])
  Reduce(cbind_match_rownames, parts)
})

beta <- B_idat_sesame[rownames(B_idat_sesame) %in% intersected_cpg, ,
                      drop = FALSE]

# ---- Align column order (samples) and row order (CpGs) ----
with_timing("align rows and columns", {
  detP <<- sort_column(detP)
  bead <<- sort_column(bead)
  beta <<- sort_column(beta)

  sort_df_by_rownames <- function(df) df[order(rownames(df)), , drop = FALSE]
  detP <<- sort_df_by_rownames(detP)
  bead <<- sort_df_by_rownames(bead)
  beta <<- sort_df_by_rownames(beta)

  if (!identical(colnames(detP), colnames(beta)))
    stop("colnames(detP) != colnames(beta) after sort_column()")
  if (!identical(colnames(detP), colnames(bead)))
    stop("colnames(detP) != colnames(bead) after sort_column()")
  if (!identical(rownames(detP), rownames(beta)))
    stop("rownames(detP) != rownames(beta) after row sort")
  if (!identical(rownames(detP), rownames(bead)))
    stop("rownames(detP) != rownames(bead) after row sort")

  log_info(sprintf("Aligned matrices: %d CpGs x %d samples",
                   nrow(beta), ncol(beta)))
})

# ---- Align pd to beta column order ----
pd <- with_timing("align pd to beta column order", {
  pd2 <- sort_row(pd, "Sample_Name")
  # Restrict pd to samples that actually survived the matrix assembly
  # (champ.import sees all samples, but the beta matrix only has overlap).
  pd2 <- pd2[pd2$Sample_Name %in% colnames(beta), , drop = FALSE]
  pd2 <- sort_row(pd2, "Sample_Name")

  if (!identical(pd2$Sample_Name, colnames(beta))) {
    log_warn("pd$Sample_Name does not match colnames(beta) after sort_row.")
    n_show <- min(10, length(pd2$Sample_Name))
    for (i in seq_len(n_show)) {
      if (!identical(pd2$Sample_Name[i], colnames(beta)[i])) {
        log_warn(sprintf("  [%d] pd=%s  beta=%s", i,
                         pd2$Sample_Name[i], colnames(beta)[i]))
      }
    }
    stop("pd$Sample_Name vs colnames(beta) mismatch — halting.")
  }
  pd2
})

# ---- champ.filter() ----
filtered_methylset <- with_timing(
  sprintf("champ.filter (arraytype=%s)", cfg$champ$filter_arraytype), {
    fcfg <- cfg$champ$filter
    champ.filter(
      beta          = beta,
      pd            = pd,
      detP          = detP,
      beadcount     = bead,
      autoimpute    = fcfg$autoimpute,
      filterDetP    = fcfg$filterDetP,
      ProbeCutoff   = fcfg$ProbeCutoff,
      SampleCutoff  = fcfg$SampleCutoff,
      detPcut       = fcfg$detPcut,
      filterBeads   = fcfg$filterBeads,
      beadCutoff    = fcfg$beadCutoff,
      filterNoCG    = fcfg$filterNoCG,
      filterSNPs    = fcfg$filterSNPs,
      population    = NULL,
      filterMultiHit = fcfg$filterMultiHit,
      filterXY      = fcfg$filterXY,
      fixOutlier    = fcfg$fixOutlier,
      arraytype     = cfg$champ$filter_arraytype
    )
  })

filtered_beta <- as.matrix(filtered_methylset$beta)
pd <- filtered_methylset$pd
log_info(sprintf("Post-filter beta: %d CpGs x %d samples",
                 nrow(filtered_beta), ncol(filtered_beta)))

# ---- Clip 0/1 betas to (eps, 1-eps) ----
eps <- cfg$champ$beta_eps
filtered_beta[filtered_beta == 0] <- eps
filtered_beta[filtered_beta == 1] <- 1 - eps
log_info(sprintf("Clipped beta values with eps = %g", eps))

# ---- champ.impute() at two SampleCutoffs ----
impute_cfg <- cfg$champ$impute

imputed_primary <- with_timing(
  sprintf("champ.impute (SampleCutoff=%.2f, FINAL)",
          impute_cfg$SampleCutoff_primary), {
    champ.impute(beta         = filtered_beta,
                 pd           = pd,
                 method       = impute_cfg$method,
                 k            = impute_cfg$k,
                 ProbeCutoff  = impute_cfg$ProbeCutoff,
                 SampleCutoff = impute_cfg$SampleCutoff_primary)
  })

imputed_secondary <- with_timing(
  sprintf("champ.impute (SampleCutoff=%.2f, REPORT ONLY)",
          impute_cfg$SampleCutoff_secondary), {
    champ.impute(beta         = filtered_beta,
                 pd           = pd,
                 method       = impute_cfg$method,
                 k            = impute_cfg$k,
                 ProbeCutoff  = impute_cfg$ProbeCutoff,
                 SampleCutoff = impute_cfg$SampleCutoff_secondary)
  })

log_info(sprintf("Pre-impute beta:           %d x %d",
                 nrow(filtered_beta), ncol(filtered_beta)))
log_info(sprintf("Imputed (primary,   %.2f): %d x %d",
                 impute_cfg$SampleCutoff_primary,
                 nrow(imputed_primary$beta), ncol(imputed_primary$beta)))
log_info(sprintf("Imputed (secondary, %.2f): %d x %d",
                 impute_cfg$SampleCutoff_secondary,
                 nrow(imputed_secondary$beta), ncol(imputed_secondary$beta)))

namediff_primary   <- setdiff(colnames(filtered_beta),
                              colnames(imputed_primary$beta))
namediff_secondary <- setdiff(colnames(filtered_beta),
                              colnames(imputed_secondary$beta))

log_info(sprintf("Samples dropped at primary cutoff (%.2f): %d",
                 impute_cfg$SampleCutoff_primary, length(namediff_primary)))
if (length(namediff_primary))
  log_info("  ", paste(namediff_primary, collapse = ", "))

log_info(sprintf("Samples dropped at secondary cutoff (%.2f): %d",
                 impute_cfg$SampleCutoff_secondary, length(namediff_secondary)))
if (length(namediff_secondary))
  log_info("  ", paste(namediff_secondary, collapse = ", "))

# pd column for matching dropped samples: champ uses Sample_Name throughout
pd_diff_primary   <- pd[pd$Sample_Name %in% namediff_primary, , drop = FALSE]
pd_diff_secondary <- pd[pd$Sample_Name %in% namediff_secondary, , drop = FALSE]

if (exists("count_value")) {
  log_info("count_value summary for dropped samples (primary):")
  print(try(count_value(pd_diff_primary, 20), silent = TRUE))
  log_info("count_value summary for dropped samples (secondary):")
  print(try(count_value(pd_diff_secondary, 20), silent = TRUE))
}

# ---- Final outputs (using primary imputation) ----
B_idat_clean   <- imputed_primary$beta
pd_idat_clean  <- imputed_primary$pd
pd_exclude     <- pd_diff_primary

dist_col <- cfg$champ$log_distribution_col
if (!is.null(dist_col) && dist_col %in% colnames(pd_idat_clean)) {
  log_info(sprintf("%s distribution in final pd:", dist_col))
  tg <- table(pd_idat_clean[[dist_col]], useNA = "ifany")
  for (nm in names(tg)) log_info(sprintf("  %-20s %d", nm, tg[[nm]]))
}

with_timing("save methylset_idat_clean.rda", {
  dir.create(dirname(cfg$paths$champ_out), showWarnings = FALSE,
             recursive = TRUE)
  save(B_idat_clean, pd_idat_clean, pd_exclude,
       file = cfg$paths$champ_out)
  log_info("Wrote ", cfg$paths$champ_out)
})

log_session_info()
log_info("=== Stage 02_champ complete ===")
