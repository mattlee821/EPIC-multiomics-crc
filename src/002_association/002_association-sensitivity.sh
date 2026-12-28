#!/bin/bash
#SBATCH --job-name=002_association-sensitivity
#SBATCH --array=0-2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00-08:00:00
#SBATCH --mem=8GB
#SBATCH --partition=high_p
#SBATCH --output=log/002_association/%x_%a.out
#SBATCH --error=log/002_association/%x_%a.err

# Purpose:
#   Submit Aim 1 stratified sensitivity and continuous follow-up-time
#   interaction analyses across dataset arms as a SLURM array job.
#
# Run:
#   sbatch src/002_association/002_association-sensitivity.sh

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

${RSCRIPT} src/002_association/002_association-sensitivity.R
