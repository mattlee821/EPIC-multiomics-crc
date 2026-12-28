#!/bin/bash
#SBATCH --job-name=005_detectable-effect-size
#SBATCH --array=0-2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --time=02-00:00:00
#SBATCH --mem=16GB
#SBATCH --partition=high_p
#SBATCH --exclude=cn29
#SBATCH --output=log/002_association/%x_%a.out
#SBATCH --error=log/002_association/%x_%a.err

# Purpose:
#   Submit Aim 1 detectable-effect-size (power) simulations across dataset arms
#   as a SLURM array job.
#
# Run:
#   sbatch src/002_association/005_detectable-effect-size.sh
#   sbatch --array=2 src/002_association/005_detectable-effect-size.sh
#   sbatch --export=ALL,N_SIM=500 src/002_association/005_detectable-effect-size.sh

[ -n "${SLURM_SUBMIT_DIR}" ] && cd "${SLURM_SUBMIT_DIR}"
source .env

# ICC_THRESHOLD is ignored for proteomics
combos=(
  "clustered 0.75"
  "clustered 0.50"
  "proteomics 0.75"
)
read -r MODE ICC_THRESHOLD <<< "${combos[$SLURM_ARRAY_TASK_ID]}"
export MODE ICC_THRESHOLD
export N_SIM=${N_SIM:-1000}
export N_CORES=${N_CORES:-20}  # must match --cpus-per-task
export SEED=821

# prevent BLAS thread oversubscription across forked workers
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

echo "[array task ${SLURM_ARRAY_TASK_ID}] MODE=${MODE} ICC_THRESHOLD=${ICC_THRESHOLD} N_SIM=${N_SIM} N_CORES=${N_CORES}"

${RSCRIPT} src/002_association/005_detectable-effect-size.R
