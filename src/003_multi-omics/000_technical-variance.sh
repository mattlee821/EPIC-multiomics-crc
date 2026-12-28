#!/bin/bash
#SBATCH --job-name=000_technical-variance
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00-01:00:00
#SBATCH --mem=8GB
#SBATCH --partition=high_p
#SBATCH --output=log/003_multi-omics/000_technical-variance/%x.out
#SBATCH --error=log/003_multi-omics/000_technical-variance/%x.err

# Purpose:
#   Run PC-PR2 technical and matching-factor variance decomposition across
#   pooled and within-pair metabolomics and proteomics blocks.
#
# Run:
#   sbatch src/003_multi-omics/000_technical-variance.sh

[ -n "${SLURM_SUBMIT_DIR}" ] && cd "${SLURM_SUBMIT_DIR}"
source .env

${RSCRIPT} src/003_multi-omics/000_technical-variance.R
