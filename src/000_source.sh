#!/bin/bash
# src/000_source.sh
#
# Purpose:
#   One-time serial environment setup: create SLURM log and analysis directories
#   and install all required R packages before submitting array jobs.
#
# Run:
#   Interactive: bash src/000_source.sh
#
# Input:
#   .env
#   src/**/*.sh (#SBATCH --output directives)
#   src/000_source.R
#
# Output:
#   log/ and analysis/ directory tree
#   Installed CRAN, Bioconductor, and GitHub R packages

# ==============================================================================
# Stage 1: environment and directory setup
# Load project environment variables and create SLURM log and analysis
# directories required before job submission.
# ==============================================================================

# Step 1A: load project environment
[ -n "${SLURM_SUBMIT_DIR}" ] && cd "${SLURM_SUBMIT_DIR}"
source .env

# Step 1B: create SLURM log directories from job scripts
echo "== [1/2] Creating analysis/ + log/ directories =="

# derive log directories from #SBATCH --output directives so SLURM submission never fails on missing paths
echo "   log directories (derived from #SBATCH --output in src/**/*.sh):"
LOG_DIRS=$(grep -rhoE '^#SBATCH --output=[^%]*' src --include="*.sh" \
           | sed 's|#SBATCH --output=||; s|/$||' | sort -u)
if [ -z "${LOG_DIRS}" ]; then
  echo "   WARNING: no #SBATCH --output lines found under src/ -- nothing created."
else
  for d in ${LOG_DIRS}; do
    mkdir -p "${d}"
    echo "     ${d}"
  done
fi

# Step 1C: create analysis output directories
echo "   analysis directories:"
mkdir -p \
  analysis/001_data-processing/001_multiomics-overlap \
  analysis/001_data-processing/002_metabolomics \
  analysis/001_data-processing/003_proteomics \
  analysis/001_data-processing/004_check \
  analysis/002_association \
  analysis/003_multi-omics/001_sPLS \
  analysis/003_multi-omics/002_CCA
echo "     analysis/{001_data-processing,002_association,003_multi-omics}/..."

# ==============================================================================
# Stage 2: R package installation
# Install missing R packages and refresh OmicsProcessing serially to avoid
# concurrent lockfile races across SLURM array tasks.
# ==============================================================================

# Step 2A: run package setup script
echo "== [2/2] Installing R packages =="
RUN_SETUP=1 ${RSCRIPT} src/000_source.R

echo "Setup complete -- safe to submit pipeline jobs now."
