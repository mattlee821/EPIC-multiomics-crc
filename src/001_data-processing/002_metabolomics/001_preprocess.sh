#!/bin/bash
#SBATCH --job-name=001_preprocess
#SBATCH --array=0-3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=00-06:00:00
#SBATCH --mem=16GB
#SBATCH --partition=high_p
#SBATCH --output=log/001_data-processing/002_metabolomics/%x_%a.out
#SBATCH --error=log/001_data-processing/002_metabolomics/%x_%a.err

# Purpose:
#   Run LC-MS metabolomics preprocessing across POS/NEG modes and ICC thresholds
#   (0.50, 0.75) as a 4-task SLURM job array.
#
# Run:
#   sbatch src/001_data-processing/002_metabolomics/001_preprocess.sh

[ -n "${SLURM_SUBMIT_DIR}" ] && cd "${SLURM_SUBMIT_DIR}"
source .env

# Map SLURM array task index (0-3) to MODE and ICC_THRESHOLD
combos=(
  "pos 0.50"
  "pos 0.75"
  "neg 0.50"
  "neg 0.75"
)
read -r MODE ICC_THRESHOLD <<< "${combos[$SLURM_ARRAY_TASK_ID]}"
N_THREADS="${SLURM_CPUS_PER_TASK:-8}"
export MODE ICC_THRESHOLD N_THREADS
echo "[array task ${SLURM_ARRAY_TASK_ID}] MODE=${MODE} ICC_THRESHOLD=${ICC_THRESHOLD} N_THREADS=${N_THREADS}"

${RSCRIPT} src/001_data-processing/002_metabolomics/001_preprocess.R
