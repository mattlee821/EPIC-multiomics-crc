# EPIC-multiomics-crc

Prediagnostic plasma untargeted LC-MS metabolomics and Olink Explore 1536 proteomics in a 1:1 matched nested case–control study of incident colon adenocarcinoma in the European Prospective Investigation into Cancer and Nutrition (EPIC).

## Structure

`src/` and `analysis/` mirror each other by stage:

```text
example.env                                          # environment variable template (copy to .env)
src/
├── 000_source.sh / 000_source.R                     # Stage 0: directory creation and R package setup
├── 000_colon-definition.R                           # colon adenocarcinoma ICD-10 and ICD-O-3 rules
├── 000_functions.R                                  # shared exclusions, Rubin pooling, within-pair helpers
├── 000_run.sh                                       # ordered stage-by-stage SLURM / R command list
├── 001_data-processing/
│   ├── 001_multiomics-overlap/                      # overlap cohort construction and MICE-RF covariate imputation
│   ├── 002_metabolomics/                            # POS/NEG LC-MS preprocessing, combining, and co-elution clustering
│   ├── 003_proteomics/                              # Olink Explore QC masking, deduplication, filtering, and scaling
│   ├── 004_unify-overlap/                           # post-QC cohort unification across metabolomics and proteomics
│   └── 004_check/                                   # pre-imputation missingness and LOD diagnostics
├── 002_association/                                 # Aim 1: per-feature models, sensitivity, heterogeneity, calibration, power, DAG
└── 003_multi-omics/                                 # Aim 2: within-pair PC-PR2, sPLS, RGCCA, controls, power, reproducibility
    ├── 001_sPLS/                                    # canonical sparse partial least squares pipeline
    └── 002_CCA/                                     # CV-tuned regularised RGCCA pipeline and tau sensitivity

analysis/
├── 001_data-processing/                             # cohorts, imputed covariates, processed arm RDS files, QC diagnostics
├── 002_association/                                 # per-arm Aim 1 results, calibration nulls, power simulations, DAGs
└── 003_multi-omics/                                 # PC-PR2 audit, sPLS and RGCCA fits, risk models, reproducibility results
```

## Analysis Overview

### Stage 0: Environment Setup (`src/000_source.sh`, `src/000_source.R`)
Creates `log/` and `analysis/` directories, loads `.env`, installs required CRAN, Bioconductor, and GitHub packages (`OmicsProcessing`, `ggforestplot`), and attaches shared libraries.

### Stage 1: Data Processing (`src/001_data-processing/` -> `analysis/001_data-processing/`)
- **Overlap cohort (`001_multiomics-overlap/001_data-process.R`):** Restricts clinical nested case–control records to incident colon adenocarcinomas (ICD-10 `C18.0`, `C18.2–C18.9`; WHO ICD-O-3 adenocarcinoma morphology), resolves duplicate IDs and shared controls, intersects participants present in both LC-MS metabolomics and Olink Explore proteomics (`424` participants; `212` complete 1:1 matched pairs), and checks within-pair plate and batch consistency.
- **Covariate imputation (`001_multiomics-overlap/002_impute-covariates.R`):** Imputes missing Model 2 covariates (`bmi_c`, `alc_re` on `log1p` scale, `smoke_stat`, `pa_index`, `l_school`) via `MICE-RF` (`m = 20`, `maxit = 10`, `ntree = 10`, `ranger`).
- **Metabolomics (`002_metabolomics/`):** Runs per-polarity (`pos`, `neg`) iterative 50%/50% missingness and `>= 70%` pooled sQC detection filtering, pre-imputation presence/absence screening, `log1p` transformation, batch-stratified PCA-LOF outlier removal, hybrid RF-LCMD imputation, additive SERRF drift normalisation with boundary-anchored 5-fold held-out sQC validation, post-normalisation log-scale ICC filtering (`ICC >= 0.75` primary; `ICC >= 0.50` sensitivity), inverse-rank normal and log-standardised scaling, cross-polarity assembly, and controls-only co-elution clustering (`rt_height = 0.07` min, `corr_thresh = 0.75`) yielding `434` (`clustered-icc75`) and `721` (`clustered-icc50`) cluster representatives.
- **Proteomics (`003_proteomics/001_preprocess.R`):** Applies cell-wise `QC_Warning` and `Assay_Warning` masking while retaining raw below-LOD NPX values, z-score averages the 4-panel control assays (`CXCL8`, `IL6`, `TNF`), applies iterative 80% missingness filtering and PCA-LOF outlier removal, and produces `1,445` unique proteins (unimputed inverse-rank and scaled NPX matrices for Aim 1; RF-imputed complete matrix at `<= 20%` missingness for Aim 2).
- **Post-QC unification and missingness checks (`004_unify-overlap/`, `004_check/`):** Intersects surviving matched pairs across all 3 arms to an identical cohort of `408` participants (`204` complete 1:1 matched pairs) and audits per-feature missingness, plate spread, LOD proportions, and discordant-pair differential missingness.

### Stage 2: Aim 1 Single-Feature Associations (`src/002_association/` -> `analysis/002_association/`)
- **Primary and scale-sensitivity screens (`001_association-analysis.R`):** Exact conditional logistic regression (`survival::clogit`) per feature under Model 1 (crude) and Model 2 (adjusted for recruitment age, BMI, alcohol, smoking, physical activity, and education; Rubin-pooled across `m = 20` imputations) with within-arm Benjamini–Hochberg FDR, proteomics `<= 50%` below-LOD FDR, and non-rank-normalised (`SCALE_TYPE=log_std`) sensitivity.
- **Sensitivity and heterogeneity (`002_association-sensitivity.R`, `003_association-heterogeneity.R`):** Stratified analyses excluding `< 2` and `< 5` years follow-up and stratifying by sex and anatomical subsite (proximal vs distal colon), continuous centred follow-up-time interactions, and unconstrained Rubin-pooled stratum-contrast heterogeneity tests with Barnard–Rubin degrees of freedom.
- **Calibration, power, and DAG (`004_check.R`, `005_detectable-effect-size.R`, `006_dag.R`):** Genomic-control inflation and 500-replicate within-matched-set label-permutation nulls, 1,000-replicate covariate-bearing detectable-effect-size simulations across an `8 x 3` OR by causal-count grid, and causal DAG definitions.

### Stage 3: Aim 2 Multi-Omics Integration (`src/003_multi-omics/` -> `analysis/003_multi-omics/`)
- **Within-pair decomposition (`000_technical-variance.R`):** Subtracts matched-pair means and scales columns to unit SD prior to integration, auditing pooled versus within-pair variance via `PC-PR2`.
- **Component selection and tuning (`001_sPLS/001_component-selection.R`, `002_CCA/001_component-selection.R`):** Tunes `RGCCA` block ridge shrinkage `tau` over 13 candidates via 5-fold matched-pair cross-validation and selects component counts `K` for both canonical `sPLS` (`keepX = keepY = 20`) and exact Woodbury dual-SVD `RGCCA` via stepwise residual-deflation 5-fold CV permutation testing (`500` whole-pair permutations, closed-testing FWER).
- **Controls, power, and production models (`002_negative-controls.R`, `003_association-power.R`, `004_spls-analysis.R`, `004_cca-analysis.R`):** Real-data label permutations (`200` replicates) and synthetic paired benchmarks (`100` replicates), followed by production fits testing all `K` retained components unscreened via multiply imputed global `K`-df omnibus LRT (Meng–Rubin `D3` and Li–Raghunathan–Rubin `D2`), per-component Model 1/Model 2/conditional ridge models, block-specific and mutually adjusted 2-block models, and pooled-projected control quartile models.
- **Reproducibility and `tau` sensitivity (`004_component-reproducibility.R`, `002_CCA/005_tau-sensitivity.R`):** Without-replacement matched-pair subsampling (`50%`, `70%`, `85%`; `300` replicates; `100` fraction-matched nulls), disjoint 50%/50% split-half validation (`200` splits), Hungarian 1-to-1 component matching, training-projected out-of-bag risk models, and `RGCCA` sensitivity across 7 alternative `tau` settings.

## Running on the Server

1. Create `.env` from `example.env` in the project root and set `RSCRIPT`, `DATA_DIR`, and raw input file paths:
   ```bash
   cp example.env .env
   ```
2. Source `.env` and run the initial setup script:
   ```bash
   source .env
   bash src/000_source.sh
   ```
3. Submit Stages 1–3 sequentially from `src/000_run.sh`.
