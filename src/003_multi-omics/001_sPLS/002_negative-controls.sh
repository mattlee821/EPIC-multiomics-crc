#!/bin/bash
#SBATCH --job-name=002_negative-controls
#SBATCH --array=0-1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --time=00-04:00:00
#SBATCH --mem=64GB
#SBATCH --partition=high_p
#SBATCH --exclude=cn29
#SBATCH --output=log/003_multi-omics/001_sPLS/%x_%a.out
#SBATCH --error=log/003_multi-omics/001_sPLS/%x_%a.err

# Purpose:
#   Run sPLS real-data label-permutation and synthetic negative/positive
#   control diagnostics across clustered-icc75 and clustered-icc50 arms.
#
# Run:
#   sbatch src/003_multi-omics/001_sPLS/002_negative-controls.sh

[ -n "${SLURM_SUBMIT_DIR}" ] && cd "${SLURM_SUBMIT_DIR}"
source .env

combos=(
  "clustered 0.75"
  "clustered 0.50"
)
read -r MODE ICC_THRESHOLD <<< "${combos[$SLURM_ARRAY_TASK_ID]}"
export MODE ICC_THRESHOLD
export N_CORES=${SLURM_CPUS_PER_TASK:-40}
export N_CORES_SIM=${SLURM_CPUS_PER_TASK:-40}

# prevent BLAS thread oversubscription across forked mclapply workers
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

echo "[array task ${SLURM_ARRAY_TASK_ID}] MODE=${MODE} ICC_THRESHOLD=${ICC_THRESHOLD} N_CORES=${N_CORES} N_CORES_SIM=${N_CORES_SIM}"

${RSCRIPT} src/003_multi-omics/001_sPLS/002_negative-controls.R
