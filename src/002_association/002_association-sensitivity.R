# src/002_association/002_association-sensitivity.R
#
# Purpose:
#   Run Aim 1 stratified sensitivity analyses (subsite, sex, and >2y/>5y
#   follow-up lag exclusions) and continuous follow-up-time interaction models
#   using exact conditional logistic regression (Models 1 and 2, Rubin-pooled
#   across m = 20 MICE-RF covariate imputations).
#
# Run:
#   Interactive: MODE=clustered ICC_THRESHOLD=0.75 Rscript src/002_association/002_association-sensitivity.R
#                MODE=proteomics Rscript src/002_association/002_association-sensitivity.R
#   SLURM:       sbatch src/002_association/002_association-sensitivity.sh
#
# Input:
#   analysis/001_data-processing/002_metabolomics/<DATASET_NAME>/final.rds
#   analysis/001_data-processing/003_proteomics/final.rds (MODE=proteomics)
#   analysis/001_data-processing/001_multiomics-overlap/covariates-imputed-mids.rds
#
# Output:
#   analysis/002_association/<DATASET_NAME>/sensitivity_<cell>.csv
#   analysis/002_association/<DATASET_NAME>/sensitivity_combined.csv
#   analysis/002_association/<DATASET_NAME>/sensitivity_followup-interaction.csv

rm(list = ls())
set.seed(821)

source("src/000_source.R")
source("src/000_functions.R")

# ==============================================================================
# Stage 1: setup and model specification
# Configure dataset arm, input/output paths, threading, and regression formulas.
# ==============================================================================

# Step 1A: parse environment parameters and configure paths
MODE          <- tolower(Sys.getenv("MODE", unset = "pos"))
ICC_THRESHOLD <- as.numeric(Sys.getenv("ICC_THRESHOLD", unset = "0.50"))
N_CORES       <- suppressWarnings(as.integer(Sys.getenv("N_CORES", unset = Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))))
if (is.na(N_CORES) || N_CORES < 1L) N_CORES <- 1L
MIN_EVENTS_M2 <- 35L

stopifnot(MODE %in% c("pos", "neg", "combined", "clustered", "proteomics"))

DATASET_NAME <- get_dataset_name(MODE, "main", ICC_THRESHOLD)
cat(sprintf("DATASET_NAME = '%s' | N_CORES = %d\n", DATASET_NAME, N_CORES))

IN_DIR <- if (MODE == "proteomics") {
  "analysis/001_data-processing/003_proteomics"
} else {
  file.path("analysis/001_data-processing/002_metabolomics", DATASET_NAME)
}
OUT_DIR <- file.path("analysis/002_association", DATASET_NAME)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Step 1B: define model formulas and threading guard
MODE_LABEL   <- toupper(MODE)
OUTCOME_VAR  <- "cncr_caco_clrt"
STRATA_VAR   <- "match_caseset"
SITE_VAR     <- "siteclrt"
ADJUSTED_COV <- "age_recr + bmi_c + alc_re + smoke_stat + pa_index + l_school"

FML_M1    <- stats::as.formula(paste0(OUTCOME_VAR, " ~ .feat + strata(", STRATA_VAR, ")"))
FML_M2    <- stats::as.formula(paste0(OUTCOME_VAR, " ~ .feat + ", ADJUSTED_COV, " + strata(", STRATA_VAR, ")"))
FML_FU_M1 <- stats::as.formula(paste0(OUTCOME_VAR, " ~ .feat + .feat:set_followup_years_c + strata(", STRATA_VAR, ")"))
FML_FU_M2 <- stats::as.formula(paste0(OUTCOME_VAR, " ~ .feat + .feat:set_followup_years_c + ", ADJUSTED_COV, " + strata(", STRATA_VAR, ")"))

# prevent BLAS thread oversubscription across forked workers
if (N_CORES > 1L) {
  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
}

# ==============================================================================
# Stage 2: define data subsetting and modeling helpers
# Define helpers to load and subset aligned feature matrices and imputed
# covariate frames, fit stratified screens, and test follow-up interactions.
# ==============================================================================

# Step 2A: define data loading and matched-set subsetting helpers
build_base <- function() {
  final <- readRDS(file.path(IN_DIR, "final.rds"))
  feat_mat <- final$df
  feature_cols <- colnames(feat_mat)

  sample_base <- final$sample |>
    dplyr::mutate(idepic_bio = as.character(idepic_bio)) |>
    dplyr::filter(idepic_bio %in% rownames(feat_mat)) |>
    epic_complete_sets(strata = STRATA_VAR, outcome = OUTCOME_VAR) |>
    add_set_followup_years(strata = STRATA_VAR, outcome = OUTCOME_VAR, fu_col = "followup_years")

  feat_mat <- feat_mat[sample_base$idepic_bio, , drop = FALSE]
  stopifnot(identical(rownames(feat_mat), sample_base$idepic_bio))

  imp_list <- epic_load_imputed_covariate_list(sample_base, id_col = "idepic_bio")
  list(
    sample_base     = sample_base,
    imp_list        = imp_list,
    feat_mat        = feat_mat,
    feature_cols    = feature_cols,
    dataset_version = final$dataset_version
  )
}

subset_bundle <- function(base, keep_sample_df) {
  keep_sample_df <- epic_complete_sets(keep_sample_df, strata = STRATA_VAR, outcome = OUTCOME_VAR)
  keep_ids <- keep_sample_df$idepic_bio
  imp_sub <- lapply(base$imp_list, function(d_k) {
    d_k[match(keep_ids, d_k$idepic_bio), , drop = FALSE]
  })
  list(
    sample_base = keep_sample_df,
    imp_list    = imp_sub,
    feat_mat    = base$feat_mat[keep_ids, , drop = FALSE]
  )
}

subset_by_case_filter <- function(base, case_filter) {
  keep_sets <- base$sample_base |>
    dplyr::filter(.data[[OUTCOME_VAR]] == 1, case_filter) |>
    dplyr::pull(.data[[STRATA_VAR]]) |>
    unique()
  sub_df <- base$sample_base |> dplyr::filter(.data[[STRATA_VAR]] %in% keep_sets)
  subset_bundle(base, sub_df)
}

# Step 2B: define stratified conditional logistic regression screen
run_models_screen <- function(sub_bundle, feature_cols, cell_label, dataset_version) {
  sb <- sub_bundle$sample_base
  n_sub  <- dplyr::n_distinct(sb[[STRATA_VAR]])
  n_case <- sum(sb[[OUTCOME_VAR]] == 1)
  n_ctrl <- sum(sb[[OUTCOME_VAR]] == 0)
  cat(sprintf("  [%s | %s] subjects=%d cases=%d controls=%d matched_sets=%d\n",
              DATASET_NAME, cell_label, nrow(sb), n_case, n_ctrl, n_sub))
  if (n_sub == 0L || n_case == 0L) {
    cat("    -> zero valid matched sets / cases; skipping.\n")
    return(data.frame())
  }

  fmat <- sub_bundle$feat_mat
  ilist <- sub_bundle$imp_list

  fit_one <- function(feat) {
    vals <- as.numeric(fmat[, feat])
    if (anyNA(vals)) {
      d1 <- sb; d1$.feat <- vals
      d1 <- epic_complete_sets(d1[!is.na(d1$.feat), , drop = FALSE],
                               strata = STRATA_VAR, outcome = OUTCOME_VAR)
      kf <- d1$idepic_bio
      d2_list <- lapply(ilist, function(d_k) {
        sk <- d_k[match(kf, d_k$idepic_bio), , drop = FALSE]
        sk$.feat <- d1$.feat
        sk
      })
    } else {
      d1 <- sb; d1$.feat <- vals
      d2_list <- lapply(ilist, function(d_k) { d_k$.feat <- vals; d_k })
    }

    n_ev_f <- sum(d1[[OUTCOME_VAR]] == 1, na.rm = TRUE)
    r1 <- if (n_ev_f >= 5L) {
      clogit_fit_mi(FML_M1, list(d1), term = ".feat", method = "exact")
    } else {
      list(n = nrow(d1), nevent = as.integer(n_ev_f), beta = NA_real_, se = NA_real_,
           or = NA_real_, or_lower = NA_real_, or_upper = NA_real_, pval = NA_real_,
           fmi = NA_real_, warn = "insufficient_complete_pairs (< 5)")
    }
    r2 <- if (n_ev_f >= MIN_EVENTS_M2) {
      clogit_fit_mi(FML_M2, d2_list, term = ".feat", method = "exact")
    } else {
      list(n = nrow(d1), nevent = as.integer(n_ev_f), beta = NA_real_, se = NA_real_,
           or = NA_real_, or_lower = NA_real_, or_upper = NA_real_, pval = NA_real_,
           fmi = NA_real_, warn = sprintf("insufficient_complete_pairs (< %d)", MIN_EVENTS_M2))
    }
    data.frame(
      feature  = c(feat, feat),
      mode     = c(MODE_LABEL, MODE_LABEL),
      cell     = c(cell_label, cell_label),
      model    = c("model_1", "model_2"),
      n        = c(r1$n, r2$n),
      nevent   = c(r1$nevent, r2$nevent),
      beta     = c(r1$beta, r2$beta),
      se       = c(r1$se, r2$se),
      or       = c(r1$or, r2$or),
      or_lower = c(r1$or_lower, r2$or_lower),
      or_upper = c(r1$or_upper, r2$or_upper),
      pval     = c(r1$pval, r2$pval),
      fmi      = c(r1$fmi, r2$fmi),
      warn     = c(r1$warn, r2$warn),
      stringsAsFactors = FALSE
    )
  }

  out_list <- if (N_CORES > 1L) {
    parallel::mclapply(feature_cols, fit_one, mc.cores = N_CORES)
  } else {
    lapply(feature_cols, fit_one)
  }
  res <- dplyr::bind_rows(out_list)
  res$dataset_version <- dataset_version
  res <- res[order(res$model, res$pval), ]
  rownames(res) <- NULL
  res
}

# Step 2C: define continuous follow-up-time interaction screen
run_followup_interaction <- function(base) {
  sb <- base$sample_base
  case_fu <- sb$followup_years[sb[[OUTCOME_VAR]] == 1]
  if (anyNA(case_fu) || anyNA(sb$set_followup_years)) {
    stop(sprintf("[%s] NA follow-up years in matched sets", DATASET_NAME))
  }
  # center set-level follow-up at cohort median; main effect is absorbed by strata(match_caseset)
  med_fu <- stats::median(case_fu)
  sb$set_followup_years_c <- sb$set_followup_years - med_fu
  ilist <- lapply(base$imp_list, function(d_k) {
    d_k$set_followup_years_c <- sb$set_followup_years_c
    d_k
  })
  fmat <- base$feat_mat
  feature_cols <- base$feature_cols

  cat(sprintf("  [%s | followup-time_interaction] subjects=%d cases=%d matched_sets=%d median_fu=%.2fy\n",
              DATASET_NAME, nrow(sb), sum(sb[[OUTCOME_VAR]] == 1),
              dplyr::n_distinct(sb[[STRATA_VAR]]), med_fu))

  fit_one_fu <- function(feat) {
    vals <- as.numeric(fmat[, feat])
    if (anyNA(vals)) {
      d1 <- sb; d1$.feat <- vals
      d1 <- epic_complete_sets(d1[!is.na(d1$.feat), , drop = FALSE],
                               strata = STRATA_VAR, outcome = OUTCOME_VAR)
      kf <- d1$idepic_bio
      d2_list <- lapply(ilist, function(d_k) {
        sk <- d_k[match(kf, d_k$idepic_bio), , drop = FALSE]
        sk$.feat <- d1$.feat
        sk
      })
    } else {
      d1 <- sb; d1$.feat <- vals
      d2_list <- lapply(ilist, function(d_k) { d_k$.feat <- vals; d_k })
    }

    n_ev_f <- sum(d1[[OUTCOME_VAR]] == 1, na.rm = TRUE)
    i1 <- if (n_ev_f >= 10L) {
      clogit_interaction_mi(FML_FU_M1, list(d1), term = ".feat:set_followup_years_c", method = "exact")
    } else {
      data.frame(beta_int = NA_real_, se_int = NA_real_, z_het = NA_real_, pval_het = NA_real_,
                 fmi_int = NA_real_, n_int = nrow(d1), nevent_int = as.integer(n_ev_f),
                 warn_int = "insufficient_complete_pairs (< 10)", stringsAsFactors = FALSE)
    }
    i2 <- if (n_ev_f >= MIN_EVENTS_M2) {
      clogit_interaction_mi(FML_FU_M2, d2_list, term = ".feat:set_followup_years_c", method = "exact")
    } else {
      data.frame(beta_int = NA_real_, se_int = NA_real_, z_het = NA_real_, pval_het = NA_real_,
                 fmi_int = NA_real_, n_int = nrow(d1), nevent_int = as.integer(n_ev_f),
                 warn_int = sprintf("insufficient_complete_pairs (< %d)", MIN_EVENTS_M2), stringsAsFactors = FALSE)
    }

    data.frame(
      feature               = c(feat, feat),
      mode                  = c(MODE_LABEL, MODE_LABEL),
      model                 = c("model_1", "model_2"),
      n_int                 = c(i1$n_int, i2$n_int),
      nevent_int            = c(i1$nevent_int, i2$nevent_int),
      median_followup_years = c(med_fu, med_fu),
      beta_int_per_year     = c(i1$beta_int, i2$beta_int),
      se_int                = c(i1$se_int, i2$se_int),
      z_int                 = c(i1$z_het, i2$z_het),
      pval_int              = c(i1$pval_het, i2$pval_het),
      fmi_int               = c(i1$fmi_int, i2$fmi_int),
      warn_int              = c(i1$warn_int, i2$warn_int),
      stringsAsFactors      = FALSE
    )
  }

  out_list <- if (N_CORES > 1L) {
    parallel::mclapply(feature_cols, fit_one_fu, mc.cores = N_CORES)
  } else {
    lapply(feature_cols, fit_one_fu)
  }
  res <- dplyr::bind_rows(out_list)
  res$qval_int <- NA_real_
  is_m2 <- res$model == "model_2"
  res$qval_int[is_m2] <- stats::p.adjust(res$pval_int[is_m2], method = "BH")
  res$dataset_version <- base$dataset_version
  res <- res[order(res$model, res$qval_int, res$pval_int), ]
  rownames(res) <- NULL
  res
}

# ==============================================================================
# Stage 3: run stratified sensitivity analyses
# Load the dataset arm, run subsite, sex, and follow-up-lag subset screens,
# and write per-cell and combined CSV outputs.
# ==============================================================================

# Step 3A: load base cohort and imputed covariates
cat(sprintf("\n==================== SENSITIVITY (Models 1 & 2): %s ====================\n", DATASET_NAME))
base <- build_base()
feature_cols <- base$feature_cols
dv <- base$dataset_version
sb <- base$sample_base
all_results <- list()

# Step 3B: run subsite-stratified screens (proximal and distal)
cat("\n-- Subsite splits --\n")
n_unspec <- sum(
  sb[[OUTCOME_VAR]] == 1 &
  colon_case_eligible(sb[[SITE_VAR]], sb$Morpclrt, "colon") &
  !colon_case_eligible(sb[[SITE_VAR]], sb$Morpclrt, "proximal") &
  !colon_case_eligible(sb[[SITE_VAR]], sb$Morpclrt, "distal"),
  na.rm = TRUE
)
cat(sprintf("  [%s] Colon cases with unspecified/overlapping subsite (C18.8/C18.9): %d\n", DATASET_NAME, n_unspec))
for (subsite_name in c("proximal", "distal")) {
  sub_b <- subset_by_case_filter(base, colon_case_eligible(sb[[SITE_VAR]], sb$Morpclrt, subsite_name))
  res <- run_models_screen(sub_b, feature_cols, paste0("subsite_", subsite_name), dv)
  if (nrow(res) > 0L) all_results[[length(all_results) + 1L]] <- res
}

# Step 3C: run sex-stratified screens (male and female)
cat("\n-- Sex-stratified --\n")
for (sx in c(1, 2)) {
  sx_label <- ifelse(sx == 1, "male", "female")
  sub_b <- subset_bundle(base, sb |> dplyr::filter(sex == sx))
  res <- run_models_screen(sub_b, feature_cols, paste0("sex_", sx_label), dv)
  if (nrow(res) > 0L) all_results[[length(all_results) + 1L]] <- res
}

# Step 3D: run follow-up-lag exclusion screens (>2y and >5y)
cat("\n-- Follow-up-lag sensitivity (>2y and >5y) --\n")
case_fu <- sb$followup_years[sb[[OUTCOME_VAR]] == 1]
if (anyNA(case_fu)) stop(sprintf("[%s] %d case(s) have NA followup_years", DATASET_NAME, sum(is.na(case_fu))))
for (lag_yrs in c(2, 5)) {
  cell <- paste0("followup-lag_excl-lt", lag_yrs, "y")
  n_cases_before <- sum(sb[[OUTCOME_VAR]] == 1)
  sub_b <- subset_by_case_filter(base, sb$followup_years >= lag_yrs)
  n_cases_after <- sum(sub_b$sample_base[[OUTCOME_VAR]] == 1)
  cat(sprintf("  [%s] Cases excluded (<%dy): %d (before=%d, after=%d)\n",
              DATASET_NAME, lag_yrs, n_cases_before - n_cases_after, n_cases_before, n_cases_after))
  res <- run_models_screen(sub_b, feature_cols, cell, dv)
  if (nrow(res) > 0L) all_results[[length(all_results) + 1L]] <- res
}

# Step 3E: write stratified sensitivity outputs
combined <- dplyr::bind_rows(all_results)
for (cell in unique(combined$cell)) {
  sub <- combined |> dplyr::filter(cell == !!cell)
  out_path <- file.path(OUT_DIR, sprintf("sensitivity_%s.csv", cell))
  utils::write.csv(sub, out_path, row.names = FALSE)
  cat(sprintf("Written: %s (%d rows)\n", out_path, nrow(sub)))
}
utils::write.csv(combined, file.path(OUT_DIR, "sensitivity_combined.csv"), row.names = FALSE)

# ==============================================================================
# Stage 4: run continuous follow-up-time interaction analysis
# Fit continuous follow-up-time interaction models across all matched sets and
# write BH-FDR adjusted results.
# ==============================================================================

# Step 4A: fit interaction models and save results
cat("\n-- Continuous follow-up-time interaction (full matched cohort) --\n")
fu_int <- run_followup_interaction(base)
fu_path <- file.path(OUT_DIR, "sensitivity_followup-interaction.csv")
utils::write.csv(fu_int, fu_path, row.names = FALSE)
n_fu_sig <- sum(fu_int$qval_int < 0.05 & fu_int$model == "model_2", na.rm = TRUE)
n_fu_nom <- sum(fu_int$pval_int < 0.05 & fu_int$model == "model_2", na.rm = TRUE)
cat(sprintf("Written: %s (%d rows) | Model 2: %d nominal (p<0.05), %d FDR (q<0.05).\n",
            fu_path, nrow(fu_int), n_fu_nom, n_fu_sig))

cat(sprintf("\n# END: Aim 1 sensitivity & follow-up interaction complete for DATASET=%s.\n", DATASET_NAME))
