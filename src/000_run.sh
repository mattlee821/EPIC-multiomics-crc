# src/000_run.sh
#
# Purpose:
#   Ordered command menu for the EPIC colon adenocarcinoma multi-omics pipeline
#   across three analysis arms (clustered-icc75, clustered-icc50, proteomics).
#   Copy and run commands in sequence rather than executing this file directly.
#
# Run:
#   source .env
#   Then submit or run the commands below in stage order from the project root.
#
# Input:
#   .env
#   src/ pipeline scripts and output/ rendering scripts
#
# Output:
#   analysis/ intermediate and final outputs
#   output/manuscript/ tables and figures
#   output/presentation/ figures and rendered slides

: "${RSCRIPT:?run 'source .env' from the project root first}"

# ==============================================================================
# Stage 0: environment setup
# Create required log and analysis directories and install R packages serially
# before submitting any SLURM jobs.
# ==============================================================================

# Step 0A: create directories and install R packages
bash src/000_source.sh

# ==============================================================================
# Stage 1: data processing
# Build the overlap cohort, impute covariates, preprocess metabolomics and
# proteomics, cluster metabolomics features, unify post-QC participants, and
# run missingness/LOD diagnostics.
# ==============================================================================

# Step 1A: construct overlap and platform cohorts
EPIC_COHORT=$(sbatch --parsable src/001_data-processing/001_multiomics-overlap/001_data-process.sh)

# Step 1B: impute missing covariates via MICE-RF
EPIC_COV=$(sbatch --parsable --dependency=afterok:${EPIC_COHORT} \
  src/001_data-processing/001_multiomics-overlap/002_impute-covariates.sh)

# Step 1C: preprocess POS and NEG metabolomics arms
EPIC_METAB=$(sbatch --parsable --dependency=afterok:${EPIC_COV} \
  src/001_data-processing/002_metabolomics/001_preprocess.sh)

# Step 1D: build combined and clustered metabolomics arms (run after EPIC_METAB completes)
${RSCRIPT} src/001_data-processing/002_metabolomics/002_build-combined-arms.R
${RSCRIPT} src/001_data-processing/002_metabolomics/003_cluster-features.R
${RSCRIPT} src/001_data-processing/002_metabolomics/004_build-clustered-arms.R

# Step 1E: preprocess Olink Explore proteomics
EPIC_PROT=$(sbatch --parsable --dependency=afterok:${EPIC_COV} \
  src/001_data-processing/003_proteomics/001_preprocess.sh)

# Step 1F: unify post-QC overlap cohort across platforms (run after Step 1D and EPIC_PROT complete)
${RSCRIPT} src/001_data-processing/004_unify-overlap/001_unify-datasets.R

# Step 1G: run missingness and LOD diagnostic
${RSCRIPT} src/001_data-processing/004_check/002_missingness-lod.R

# ==============================================================================
# Stage 2: Aim 1 per-feature association
# Run conditional logistic regression screens, sensitivity and heterogeneity
# analyses, calibration checks, power simulations, and the causal DAG.
# ==============================================================================

# Step 2A: run main screen, log-standardized sensitivity, lag sensitivity, and heterogeneity
EPIC_ASSOC=$(sbatch --parsable src/002_association/001_association-analysis.sh)
# non-InvRank log-standardized sensitivity for clustered-icc75 and proteomics
sbatch --export=ALL,SCALE_TYPE=log_std --array=0,2 src/002_association/001_association-analysis.sh
sbatch src/002_association/002_association-sensitivity.sh
sbatch src/002_association/003_association-heterogeneity.sh

# Step 2B: run calibration checks
sbatch --dependency=afterok:${EPIC_ASSOC} src/002_association/004_check.sh

# Step 2C: estimate detectable effect sizes
sbatch src/002_association/005_detectable-effect-size.sh

# Step 2D: generate causal DAG for the adjusted model
${RSCRIPT} src/002_association/006_dag.R

# ==============================================================================
# Stage 3: Aim 2 multi-omics integration
# Audit technical variance, select sPLS and RGCCA component counts and
# regularisation, run negative controls and power checks, fit production models,
# and assess component reproducibility and tau sensitivity.
# ==============================================================================

# Step 3A: run technical and matching-factor variance audit
sbatch src/003_multi-omics/000_technical-variance.sh

# Step 3B: select component counts and RGCCA regularisation
# must complete before Steps 3C-3E, which read the recommended NCOMP and tau files
EPIC_SPLS_SEL=$(sbatch --parsable src/003_multi-omics/001_sPLS/001_component-selection.sh)
EPIC_CCA_SEL=$(sbatch --parsable src/003_multi-omics/002_CCA/001_component-selection.sh)

# Step 3C: run negative controls and association power simulations
sbatch --dependency=afterok:${EPIC_SPLS_SEL} src/003_multi-omics/001_sPLS/002_negative-controls.sh
sbatch --dependency=afterok:${EPIC_SPLS_SEL} src/003_multi-omics/001_sPLS/003_association-power.sh
sbatch --dependency=afterok:${EPIC_CCA_SEL}  src/003_multi-omics/002_CCA/002_negative-controls.sh
sbatch --dependency=afterok:${EPIC_CCA_SEL}  src/003_multi-omics/002_CCA/003_association-power.sh

# Step 3D: fit production sPLS and RGCCA models
EPIC_SPLS_FIT=$(sbatch --parsable --dependency=afterok:${EPIC_SPLS_SEL} \
  src/003_multi-omics/001_sPLS/004_spls-analysis.sh)
EPIC_CCA_FIT=$(sbatch --parsable --dependency=afterok:${EPIC_CCA_SEL} \
  src/003_multi-omics/002_CCA/004_cca-analysis.sh)

# Step 3E: assess component reproducibility and RGCCA tau sensitivity
sbatch --dependency=afterok:${EPIC_SPLS_FIT}:${EPIC_CCA_FIT} \
  src/003_multi-omics/004_component-reproducibility.sh
sbatch --dependency=afterok:${EPIC_CCA_FIT} \
  src/003_multi-omics/002_CCA/005_tau-sensitivity.sh

# ==============================================================================
# Stage 4: manuscript and presentation outputs
# Generate publication tables and figures and build the presentation slides once
# Stages 1-3 finish.
# ==============================================================================

# Step 4A: generate manuscript tables and figures
${RSCRIPT} output/manuscript/tables/tables.R
${RSCRIPT} output/manuscript/figures/figures.R

# Step 4B: build presentation figures and render slides
${RSCRIPT} output/presentation/build-presentation-figures.R
quarto render output/presentation/index.qmd
