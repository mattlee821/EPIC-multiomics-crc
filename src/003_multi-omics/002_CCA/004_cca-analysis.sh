#!/bin/bash
#SBATCH --job-name=004_cca-analysis
#SBATCH --array=0-1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=00-08:00:00
#SBATCH --mem=16GB
#SBATCH --partition=high_p
#SBATCH --output=log/003_multi-omics/002_CCA/%x_%a.out
#SBATCH --error=log/003_multi-omics/002_CCA/%x_%a.err

# Purpose:
#   SLURM array job for within-pair regularized RGCCA fitting and association
#   analyses across the clustered metabolomics arms (icc75 and icc50).
#
# Run:
#   sbatch src/003_multi-omics/002_CCA/004_cca-analysis.sh
#   sbatch --array=0 src/003_multi-omics/002_CCA/004_cca-analysis.sh

[ -n "${SLURM_SUBMIT_DIR}" ] && cd "${SLURM_SUBMIT_DIR}"
source .env
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1

combos=(
  "clustered 0.75"
  "clustered 0.50"
)
read -r MODE ICC_THRESHOLD <<< "${combos[$SLURM_ARRAY_TASK_ID]}"
export MODE ICC_THRESHOLD
echo "[array task ${SLURM_ARRAY_TASK_ID}] MODE=${MODE} ICC_THRESHOLD=${ICC_THRESHOLD}"

${RSCRIPT} src/003_multi-omics/002_CCA/004_cca-analysis.R
