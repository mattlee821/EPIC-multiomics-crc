#!/bin/bash
#SBATCH --job-name=002_impute-covariates
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00-00:30:00
#SBATCH --mem=4GB
#SBATCH --partition=high_p
#SBATCH --output=log/001_data-processing/001_multiomics-overlap/%x.out
#SBATCH --error=log/001_data-processing/001_multiomics-overlap/%x.err

# Purpose:
#   Run MICE-RF multiple imputation of missing Model 2 covariates.
#
# Run:
#   sbatch src/001_data-processing/001_multiomics-overlap/002_impute-covariates.sh

[ -n "${SLURM_SUBMIT_DIR}" ] && cd "${SLURM_SUBMIT_DIR}"
source .env

${RSCRIPT} src/001_data-processing/001_multiomics-overlap/002_impute-covariates.R
