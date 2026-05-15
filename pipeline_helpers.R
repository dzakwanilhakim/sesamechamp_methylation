# R/pipeline_helpers.R
# Shared utilities for the HNSCC preprocessing pipeline.
# Logging, config loading, and stage-timing helpers.

suppressPackageStartupMessages({
  library(yaml)
})

# ---- Config ------------------------------------------------------------------

load_config <- function(path = "config.yml") {
  if (!file.exists(path)) {
    stop("Config file not found: ", path,
         "\nRun Rscript from the project root, or pass --config <path>.")
  }
  yaml::read_yaml(path)
}

# ---- Logger ------------------------------------------------------------------
# Writes to both stdout AND a logfile under cfg$paths$log_dir.
# Levels: INFO, WARN, ERROR. STEP is a slightly louder INFO for stage transitions.

.LOG_STATE <- new.env(parent = emptyenv())
.LOG_STATE$con <- NULL
.LOG_STATE$path <- NULL

init_logger <- function(stage_name, log_dir) {
  dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)
  ts <- format(Sys.time(), "%Y%m%d_%H%M%S")
  path <- file.path(log_dir, sprintf("%s_%s.log", stage_name, ts))
  con <- file(path, open = "wt")
  .LOG_STATE$con <- con
  .LOG_STATE$path <- path
  log_info(sprintf("=== Stage '%s' started ===", stage_name))
  log_info(sprintf("Log file: %s", path))
  log_info(sprintf("Working directory: %s", getwd()))
  log_info(sprintf("R version: %s", R.version.string))
  invisible(path)
}

close_logger <- function() {
  if (!is.null(.LOG_STATE$con)) {
    try(close(.LOG_STATE$con), silent = TRUE)
    .LOG_STATE$con <- NULL
  }
}

.log_write <- function(level, msg) {
  line <- sprintf("[%s] %-5s %s",
                  format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                  level, msg)
  cat(line, "\n", sep = "")
  if (!is.null(.LOG_STATE$con)) {
    writeLines(line, .LOG_STATE$con)
    flush(.LOG_STATE$con)
  }
}

log_info  <- function(...) .log_write("INFO",  paste0(...))
log_warn  <- function(...) .log_write("WARN",  paste0(...))
log_error <- function(...) .log_write("ERROR", paste0(...))
log_step  <- function(...) {
  msg <- paste0(...)
  .log_write("STEP", paste(rep("-", 60), collapse = ""))
  .log_write("STEP", msg)
}

# ---- Timing helper -----------------------------------------------------------
# Usage: with_timing("step name", { ... code ... })

with_timing <- function(label, expr) {
  log_step(label)
  t0 <- Sys.time()
  res <- tryCatch(
    force(expr),
    error = function(e) {
      log_error(sprintf("FAILED at '%s': %s", label, conditionMessage(e)))
      close_logger()
      stop(e)
    }
  )
  dt <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  log_info(sprintf("Done '%s' in %.1f s", label, dt))
  invisible(res)
}

# ---- Safety checks -----------------------------------------------------------

assert_file <- function(path, what = "file") {
  if (!file.exists(path)) {
    stop(sprintf("Required %s not found: %s", what, path))
  }
}

assert_dir <- function(path, what = "directory") {
  if (!dir.exists(path)) {
    stop(sprintf("Required %s not found: %s", what, path))
  }
}

# ---- IDAT directory sample sheet ---------------------------------------------
# Both stages need to find the one CSV in the IDAT directory. Fails loudly
# if zero or more than one CSV is present, so the source of metadata is
# never ambiguous.

find_idat_csv <- function(idat_dir) {
  assert_dir(idat_dir, "IDAT directory")
  csvs <- list.files(idat_dir, pattern = "\\.csv$", full.names = TRUE,
                     ignore.case = TRUE)
  if (length(csvs) == 0) {
    stop(sprintf("No .csv sample sheet found in %s", idat_dir))
  }
  if (length(csvs) > 1) {
    stop(sprintf(
      "Multiple .csv files found in %s (expected exactly one):\n  %s",
      idat_dir, paste(csvs, collapse = "\n  ")))
  }
  csvs[[1]]
}

# Read the IDAT-directory sample sheet and validate required columns.

read_idat_samplesheet <- function(idat_dir, required_cols = character()) {
  path <- find_idat_csv(idat_dir)
  log_info(sprintf("Reading sample sheet: %s", path))
  df <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  missing <- setdiff(required_cols, colnames(df))
  if (length(missing)) {
    stop(sprintf(
      "Sample sheet %s is missing required column(s): %s\nFound columns: %s",
      path,
      paste(missing, collapse = ", "),
      paste(colnames(df), collapse = ", ")))
  }
  log_info(sprintf("Sample sheet rows: %d  columns: %s",
                   nrow(df), paste(colnames(df), collapse = ", ")))
  df
}

# ---- Session info dump -------------------------------------------------------

log_session_info <- function() {
  log_info("--- sessionInfo ---")
  si <- capture.output(sessionInfo())
  for (line in si) log_info(line)
  log_info("--- end sessionInfo ---")
}
