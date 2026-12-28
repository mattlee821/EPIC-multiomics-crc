#!/bin/bash
#SBATCH --job-name=003_association-power
#SBATCH --array=0-1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --time=00-04:00:00
#SBATCH --mem=48GB
#SBATCH --partition=high_p
#SBATCH --exclude=cn29
#SBATCH --output=log/003_multi-omics/002_CCA/%x_%a.out
#SBATCH --error=log/003_multi-omics/002_CCA/%x_%a.err

# Purpose:
#   SLURM array job for RGCCA association-test power comparison across the
#   clustered metabolomics arms (requires 001_component-selection.sh first).
#
# Run:
#   sbatch src/003_multi-omics/002_CCA/003_association-power.sh
#   sbatch --array=0 src/003_multi-omics/002_CCA/003_association-power.sh

[ -n "${SLURM_SUBMIT_DIR}" ] && cd "${SLURM_SUBMIT_DIR}"
source .env

combos=(
  "clustered 0.75"
  "clustered 0.50"
)
read -r MODE ICC_THRESHOLD <<< "${combos[$SLURM_ARRAY_TASK_ID]}"
export MODE ICC_THRESHOLD
export N_CORES=${SLURM_CPUS_PER_TASK:-20}

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

echo "[array task ${SLURM_ARRAY_TASK_ID}] MODE=${MODE} ICC_THRESHOLD=${ICC_THRESHOLD} N_CORES=${N_CORES}"

${RSCRIPT} src/003_multi-omics/002_CCA/003_association-power.R
