# src/000_source.R
#
# Purpose:
#   Load environment variables from .env, install any missing CRAN,
#   Bioconductor, or GitHub packages, and attach shared pipeline libraries.
#
# Sourced by:
#   src/000_source.sh (with RUN_SETUP=1) and all pipeline R scripts
#
# Input:
#   .env
#
# Output:
#   Environment variables loaded and required R packages installed and attached

# ==============================================================================
# Stage 1: environment setup
# Read .env while preserving any caller-supplied DATA_DIR override.
# ==============================================================================

# Step 1A: load environment variables
.caller_data_dir <- Sys.getenv("DATA_DIR", unset = "")
if (file.exists(".env")) readRenviron(".env")
if (nzchar(.caller_data_dir)) Sys.setenv(DATA_DIR = .caller_data_dir)
rm(.caller_data_dir)

# ==============================================================================
# Stage 2: package installation
# Install missing CRAN, Bioconductor, and GitHub packages from a single
# central manifest; refresh OmicsProcessing when RUN_SETUP=1.
# ==============================================================================

# Step 2A: install missing CRAN packages
cran_packages <- c(
  "remotes",
  "data.table", "dplyr", "tidyr", "survival", "ggplot2", "haven",
  "stringr", "tibble", "parallel", "scales", "nlme",
  # OmicsProcessing CRAN dependencies
  "lme4", "GGally", "ClustOfVar", "FactoMineR", "bigutilsr", "car",
  "doParallel", "foreach", "missMethods", "reshape2",
  # covariate imputation
  "mice", "ranger", "missForest",
  # association and multi-omics modelling
  "glmnet", "RGCCA", "clue",
  # causal diagram
  "dagitty", "ggdag",
  # figures
  "igraph", "ggraph", "tidygraph", "patchwork", "ggrepel", "ggstance", "cowplot"
)

installed_pkgs <- installed.packages()[, "Package"]

for (pkg in cran_packages) {
  if (!pkg %in% installed_pkgs) {
    install.packages(pkg, repos = "https://cloud.r-project.org",
      dependencies = c("Depends", "Imports", "LinkingTo"))
    installed_pkgs <- union(installed_pkgs, pkg)
  }
}

# Step 2B: install missing Bioconductor packages
# install before GitHub packages so OmicsProcessing Bioconductor dependencies are present
bioc_packages <- c(
  "pcaMethods", "impute", "imputeLCMD",
  "mixOmics"
)

if (length(setdiff(bioc_packages, installed_pkgs)) > 0) {
  if (!"BiocManager" %in% installed_pkgs) {
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
    installed_pkgs <- union(installed_pkgs, "BiocManager")
  }
  for (pkg in bioc_packages) {
    if (!pkg %in% installed_pkgs) {
      BiocManager::install(pkg, update = FALSE, ask = FALSE)
      installed_pkgs <- union(installed_pkgs, pkg)
    }
  }
}

# Step 2C: install or refresh GitHub packages
github_packages <- c(
  "IARCBiostat/OmicsProcessing",
  "NightingaleHealth/ggforestplot"
)

for (pkg in github_packages) {
  pkg_name <- basename(pkg)
  needs_install <- !(pkg_name %in% installed_pkgs)
  needs_refresh <- pkg_name == "OmicsProcessing" && identical(Sys.getenv("RUN_SETUP"), "1")
  if (needs_install || needs_refresh) {
    if (pkg_name == "OmicsProcessing") {
      # CRAN and Bioconductor dependencies are already installed in Steps 2A-2B;
      # skip Remotes parsing because remotes::install_github() rejects pak-style bioc:: entries
      remotes::install_github(pkg, dependencies = FALSE, upgrade = "never", quiet = TRUE)
    } else {
      remotes::install_github(pkg, upgrade = "never", quiet = TRUE)
    }
    installed_pkgs <- union(installed_pkgs, pkg_name)
  }
}

# ==============================================================================
# Stage 3: attach pipeline libraries
# Attach shared packages while keeping install-only or namespace-conflicting
# packages unloaded globally.
# ==============================================================================

# Step 3A: load shared packages and verify availability
# mixOmics, mice, missForest, ranger, clue, and remotes are loaded in individual scripts where needed
NOT_AUTO_LOADED <- c("mixOmics", "mice", "missForest", "ranger", "clue", "remotes")

load_packages <- setdiff(unique(c(cran_packages, basename(github_packages), bioc_packages)), NOT_AUTO_LOADED)
failed_packages <- c()

for (pkg in load_packages) {
  success <- tryCatch(
    {
      suppressPackageStartupMessages(library(pkg, character.only = TRUE))
      TRUE
    },
    error = function(e) FALSE
  )
  if (!success) failed_packages <- c(failed_packages, pkg)
}

if (length(failed_packages) > 0) {
  warning(paste(
    "The following packages could not be loaded:",
    paste(failed_packages, collapse = ", ")
  ))
}
