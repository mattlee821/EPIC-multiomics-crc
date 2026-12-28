#!/bin/bash
#SBATCH --job-name=001_data-process
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00-01:00:00
#SBATCH --mem=5GB
#SBATCH --partition=high_p
#SBATCH --output=log/001_data-processing/001_multiomics-overlap/%x.out
#SBATCH --error=log/001_data-processing/001_multiomics-overlap/%x.err

# Purpose:
#   Run overlap, metabolomics (POS/NEG), and proteomics cohort construction.
#
# Run:
#   sbatch src/001_data-processing/001_multiomics-overlap/001_data-process.sh

[ -n "${SLURM_SUBMIT_DIR}" ] && cd "${SLURM_SUBMIT_DIR}"
source .env

${RSCRIPT} src/001_data-processing/001_multiomics-overlap/001_data-process.R
