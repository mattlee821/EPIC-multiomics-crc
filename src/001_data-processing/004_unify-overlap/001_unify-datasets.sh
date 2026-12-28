#!/bin/bash
#SBATCH --job-name=001_unify-datasets
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00-00:30:00
#SBATCH --mem=8GB
#SBATCH --partition=high_p
#SBATCH --output=log/001_data-processing/004_unify-overlap/%x.out
#SBATCH --error=log/001_data-processing/004_unify-overlap/%x.err

# Purpose:
#   Unify post-QC metabolomics and proteomics datasets to their shared complete
#   matched-pair cohort.
#
# Run:
#   sbatch src/001_data-processing/004_unify-overlap/001_unify-datasets.sh

[ -n "${SLURM_SUBMIT_DIR}" ] && cd "${SLURM_SUBMIT_DIR}"
source .env
mkdir -p log/001_data-processing/004_unify-overlap

${RSCRIPT} src/001_data-processing/004_unify-overlap/001_unify-datasets.R
