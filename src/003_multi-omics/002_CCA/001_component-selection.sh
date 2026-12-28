#!/bin/bash
#SBATCH --job-name=001_component-selection
#SBATCH --array=0-1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --time=02-00:00:00
#SBATCH --mem=48GB
#SBATCH --partition=high_p
#SBATCH --exclude=cn29
#SBATCH --output=log/003_multi-omics/002_CCA/%x_%a.out
#SBATCH --error=log/003_multi-omics/002_CCA/%x_%a.err

# Purpose:
#   SLURM array job for RGCCA tau CV tuning and stepwise permutation component
#   selection across the clustered metabolomics arms (icc75 and icc50).
#
# Run:
#   sbatch src/003_multi-omics/002_CCA/001_component-selection.sh
#   sbatch --array=0 src/003_multi-omics/002_CCA/001_component-selection.sh

[ -n "${SLURM_SUBMIT_DIR}" ] && cd "${SLURM_SUBMIT_DIR}"
source .env

combos=(
  "clustered 0.75"
  "clustered 0.50"
)
read -r MODE ICC_THRESHOLD <<< "${combos[$SLURM_ARRAY_TASK_ID]}"
export MODE ICC_THRESHOLD
export NCOMP_CEILING=30
export N_NULL_REPS=${N_NULL_REPS:-500}
export N_ITER_MAX=100
export N_CORES=${SLURM_CPUS_PER_TASK:-20}

# Single-threaded BLAS per forked worker to avoid thread oversubscription
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

echo "[array task ${SLURM_ARRAY_TASK_ID}] MODE=${MODE} ICC_THRESHOLD=${ICC_THRESHOLD} NCOMP_CEILING=${NCOMP_CEILING} N_NULL_REPS=${N_NULL_REPS} N_ITER_MAX=${N_ITER_MAX} N_CORES=${N_CORES}"

${RSCRIPT} src/003_multi-omics/002_CCA/001_component-selection.R
