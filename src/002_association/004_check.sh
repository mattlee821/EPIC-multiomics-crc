#!/bin/bash
#SBATCH --job-name=004_check
#SBATCH --array=0-2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=03-00:00:00
#SBATCH --mem=16GB
#SBATCH --partition=high_p
#SBATCH --output=log/002_association/%x_%a.out
#SBATCH --error=log/002_association/%x_%a.err

# Purpose:
#   Submit Aim 1 QQ/lambda_GC calibration and 500-replicate within-matched-set
#   permutation-null checks across dataset arms as a SLURM array job.
#
# Run:
#   sbatch src/002_association/004_check.sh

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
echo "[array task ${SLURM_ARRAY_TASK_ID}] MODE=${MODE} ICC_THRESHOLD=${ICC_THRESHOLD}"

${RSCRIPT} src/002_association/004_check.R
