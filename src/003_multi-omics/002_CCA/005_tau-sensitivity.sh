#!/bin/bash
#SBATCH --job-name=005_tau-sensitivity
#SBATCH --array=0-1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=01-00:00:00
#SBATCH --mem=16GB
#SBATCH --partition=high_p
#SBATCH --exclude=cn29
#SBATCH --output=log/003_multi-omics/002_CCA/%x_%a.out
#SBATCH --error=log/003_multi-omics/002_CCA/%x_%a.err

# Purpose:
#   SLURM array job for RGCCA ridge regularization (tau) sensitivity analysis
#   across the clustered metabolomics arms (icc75 and icc50).
#
# Run:
#   sbatch src/003_multi-omics/002_CCA/005_tau-sensitivity.sh
#   sbatch --array=0 src/003_multi-omics/002_CCA/005_tau-sensitivity.sh
#   sbatch --export=ALL,TAU_GRID=0.5,1,optimal src/003_multi-omics/002_CCA/005_tau-sensitivity.sh

[ -n "${SLURM_SUBMIT_DIR}" ] && cd "${SLURM_SUBMIT_DIR}"
source .env

combos=(
  "clustered 0.75"
  "clustered 0.50"
)
read -r MODE ICC_THRESHOLD <<< "${combos[$SLURM_ARRAY_TASK_ID]}"
export MODE ICC_THRESHOLD
export TAU_GRID=${TAU_GRID:-0.05,0.1,0.25,0.5,0.75,optimal,1}

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

echo "[array task ${SLURM_ARRAY_TASK_ID}] MODE=${MODE} ICC_THRESHOLD=${ICC_THRESHOLD} TAU_GRID=${TAU_GRID}"

${RSCRIPT} src/003_multi-omics/002_CCA/005_tau-sensitivity.R
