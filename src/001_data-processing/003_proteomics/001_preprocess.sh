#!/bin/bash
#SBATCH --job-name=001_preprocess
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=00-02:00:00
#SBATCH --mem=8GB
#SBATCH --partition=high_p
#SBATCH --output=log/001_data-processing/003_proteomics/%x.out
#SBATCH --error=log/001_data-processing/003_proteomics/%x.err

# Purpose:
#   Run Olink Explore proteomics quality control, deduplication, outlier
#   removal, and standardization.
#
# Run:
#   sbatch src/001_data-processing/003_proteomics/001_preprocess.sh

[ -n "${SLURM_SUBMIT_DIR}" ] && cd "${SLURM_SUBMIT_DIR}"
source .env

${RSCRIPT} src/001_data-processing/003_proteomics/001_preprocess.R
