#!/usr/bin/env Rscript
# scripts/00_setup.R
#
# One-time install of all package dependencies for the HNSCC preprocessing
# pipeline. Run once per machine / R installation:
#
#   Rscript scripts/00_setup.R
#
# Requires R >= 4.3 (ChAMP and SeSAMe both need a recent Bioconductor).

# Bump this when you bump R / Bioconductor.
BIOC_VERSION <- "3.18"

# ---- CRAN ----
cran_pkgs <- c("yaml", "optparse", "BiocManager")
missing_cran <- setdiff(cran_pkgs, rownames(installed.packages()))
if (length(missing_cran)) {
  message("Installing CRAN packages: ", paste(missing_cran, collapse = ", "))
  install.packages(missing_cran, repos = "https://cloud.r-project.org")
}

# ---- Bioconductor ----
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}

current_bv <- as.character(BiocManager::version())
if (!startsWith(current_bv, BIOC_VERSION)) {
  message(sprintf("Switching Bioconductor: %s -> %s", current_bv, BIOC_VERSION))
  BiocManager::install(version = BIOC_VERSION, ask = FALSE, update = FALSE)
}

bioc_pkgs <- c(
  "sesame",
  "sesameData",
  "ChAMP",
  # ChAMP pulls in most of these as deps, but listing them makes failures
  # easier to diagnose:
  "minfi",
  "IlluminaHumanMethylation450kmanifest",
  "IlluminaHumanMethylation450kanno.ilmn12.hg19",
  "IlluminaHumanMethylationEPICmanifest",
  "IlluminaHumanMethylationEPICanno.ilm10b4.hg19"
)

missing_bioc <- setdiff(bioc_pkgs, rownames(installed.packages()))
if (length(missing_bioc)) {
  message("Installing Bioconductor packages: ",
          paste(missing_bioc, collapse = ", "))
  BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)
}

# ---- Cache SeSAMe annotation data ----
# Without this, every fresh run hits ExperimentHub and stalls.
message("Caching SeSAMe annotation data...")
suppressPackageStartupMessages(library(sesameData))
tryCatch(
  sesameDataCache(),
  error = function(e) message("WARN sesameDataCache failed: ", conditionMessage(e))
)

# ---- Sanity-check loads ----
message("\nSanity-loading packages:")
for (p in c("sesame", "ChAMP", "yaml")) {
  ok <- suppressWarnings(suppressPackageStartupMessages(
    requireNamespace(p, quietly = TRUE)))
  message(sprintf("  %-10s %s", p, if (ok) "OK" else "MISSING"))
}

message("\nSetup complete.")
