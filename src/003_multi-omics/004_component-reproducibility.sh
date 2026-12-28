#!/bin/bash
#SBATCH --job-name=004_component-reproducibility
#SBATCH --array=0-3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --time=02-00:00:00
#SBATCH --mem=48GB
#SBATCH --partition=high_p
#SBATCH --exclude=cn29
#SBATCH --output=log/003_multi-omics/004_component-reproducibility/%x_%a.out
#SBATCH --error=log/003_multi-omics/004_component-reproducibility/%x_%a.err

# Purpose:
#   Run component reproducibility profiling across sPLS and RGCCA for
#   clustered-icc75 and clustered-icc50 arms.
#
# Run:
#   sbatch src/003_multi-omics/004_component-reproducibility.sh

[ -n "${SLURM_SUBMIT_DIR}" ] && cd "${SLURM_SUBMIT_DIR}"
source .env

combos=(
  "cca  clustered 0.75"
  "cca  clustered 0.50"
  "spls clustered 0.75"
  "spls clustered 0.50"
)
read -r METHOD MODE ICC_THRESHOLD <<< "${combos[$SLURM_ARRAY_TASK_ID]}"
export METHOD MODE ICC_THRESHOLD
export SUBSAMPLE_FRACS=${SUBSAMPLE_FRACS:-0.50,0.70,0.85}
export PRIMARY_FRAC=${PRIMARY_FRAC:-0.85}
export N_SUB=${N_SUB:-300}
export N_NULL=${N_NULL:-100}
export N_CORES=${SLURM_CPUS_PER_TASK:-20}
export SEED=821

# prevent BLAS thread oversubscription across forked mclapply workers
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

echo "[array task ${SLURM_ARRAY_TASK_ID}] METHOD=${METHOD} MODE=${MODE} ICC_THRESHOLD=${ICC_THRESHOLD} SUBSAMPLE_FRACS=${SUBSAMPLE_FRACS} PRIMARY_FRAC=${PRIMARY_FRAC} N_SUB=${N_SUB} N_NULL=${N_NULL} N_CORES=${N_CORES}"

${RSCRIPT} src/003_multi-omics/004_component-reproducibility.R
