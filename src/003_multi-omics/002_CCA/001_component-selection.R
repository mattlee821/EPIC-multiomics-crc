# src/003_multi-omics/002_CCA/001_component-selection.R
#
# Purpose:
#   Select block-specific ridge regularization parameters (tau) via matched-set
#   cross-validation and determine the number of RGCCA components via stepwise
#   residual-deflation permutation testing with closed-testing FWER control.
#
# Run:
#   Interactive: MODE=clustered ICC_THRESHOLD=0.75 Rscript src/003_multi-omics/002_CCA/001_component-selection.R
#   SLURM:       sbatch src/003_multi-omics/002_CCA/001_component-selection.sh
#
# Input:
#   analysis/001_data-processing/002_metabolomics/<dataset>/final.rds
#   analysis/001_data-processing/003_proteomics/final.rds
#
# Output:
#   analysis/003_multi-omics/002_CCA/<dataset>/cca-tau-cv-tuning.csv
#   analysis/003_multi-omics/002_CCA/<dataset>/cca-component-selection_observed.csv
#   analysis/003_multi-omics/002_CCA/<dataset>/cca-component-selection_null.csv
#   analysis/003_multi-omics/002_CCA/<dataset>/cca-component-selection_summary.csv
#   analysis/003_multi-omics/002_CCA/<dataset>/cca-component-selection_recommended-ncomp.csv

rm(list = ls())
set.seed(821)

source("src/000_source.R")
suppressPackageStartupMessages(library(parallel))
source("src/000_functions.R")
source("src/003_multi-omics/002_CCA/cca-helpers.R")

# ==============================================================================
# Stage 1: setup and data loading
# Configure runtime parameters, align metabolomics and proteomics blocks on
# complete matched sets, and prepare analysis matrices.
# ==============================================================================

# Step 1A: parse environment configuration and thread settings
MODE          <- tolower(Sys.getenv("MODE", unset = "clustered"))
ICC_THRESHOLD <- as.numeric(Sys.getenv("ICC_THRESHOLD", unset = "0.75"))
stopifnot(MODE %in% c("pos", "neg", "combined", "clustered"))
DATASET_NAME  <- get_dataset_name(MODE, "main", ICC_THRESHOLD)

OUT_DIR <- file.path("analysis/003_multi-omics/002_CCA", DATASET_NAME)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

NCOMP_CEILING <- as.integer(Sys.getenv("NCOMP_CEILING", unset = "30"))
NCOMP_TUNE    <- as.integer(Sys.getenv("NCOMP_TUNE", unset = "5"))
N_FOLDS       <- as.integer(Sys.getenv("N_FOLDS", unset = "5"))
N_NULL_REPS   <- as.integer(Sys.getenv("N_NULL_REPS", unset = "500"))
ALPHA_STOP    <- as.numeric(Sys.getenv("ALPHA_STOP", unset = "0.05"))
N_LOOKAHEAD   <- as.integer(Sys.getenv("N_LOOKAHEAD", unset = "2"))
N_ITER_MAX    <- as.integer(Sys.getenv("N_ITER_MAX", unset = "100"))
TOL           <- as.numeric(Sys.getenv("TOL", unset = "1e-6"))
N_CORES       <- suppressWarnings(as.integer(Sys.getenv("N_CORES", unset = Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))))
if (is.na(N_CORES) || N_CORES < 1L) N_CORES <- 1L
N_CORES <- min(N_CORES, N_NULL_REPS)

if (N_CORES > 1L) {
  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
}

cat(sprintf("== Regularized RGCCA Tau Tuning & Stepwise Component Selection: %s x proteomics ==\n", DATASET_NAME))
cat(sprintf("  NCOMP_CEILING=%d | N_FOLDS=%d | N_NULL_REPS=%d | N_CORES=%d\n",
            NCOMP_CEILING, N_FOLDS, N_NULL_REPS, N_CORES))

# Step 1B: load and align metabolomics and proteomics blocks
metab_final   <- load_metabolomics_block(MODE, ICC_THRESHOLD)
protein_final <- load_proteomics_block(for_aim2 = TRUE)
common_ids_raw <- intersect(rownames(metab_final$df), rownames(protein_final$df))
common_sample <- metab_final$sample |>
  dplyr::mutate(idepic_bio = as.character(idepic_bio)) |>
  dplyr::filter(idepic_bio %in% common_ids_raw) |>
  epic_complete_sets(strata = "match_caseset", outcome = "cncr_caco_clrt")
common_ids <- intersect(common_ids_raw, common_sample$idepic_bio)

X_real <- as.matrix(metab_final$df[common_ids, , drop = FALSE])
Y_real <- as.matrix(protein_final$df[common_ids, , drop = FALSE])
strata_obs <- common_sample$match_caseset[match(common_ids, common_sample$idepic_bio)]
cat(sprintf("  n=%d subjects (%d matched sets), metabolomics p=%d, protein p=%d\n",
            length(common_ids), dplyr::n_distinct(strata_obs), ncol(X_real), ncol(Y_real)))

# ==============================================================================
# Stage 2: tune ridge regularization parameters
# Select block-specific RGCCA shrinkage parameters (tau) via decoupled 5-fold
# matched-set cross-validation.
# ==============================================================================

# Step 2A: run cross-validated tau grid search and save tuning table
# decoupled fold seed (1821 != component-selection seed 821) avoids same-fold tuning leakage
cat(sprintf("\n-- Step 1: 5-fold matched-set CV tuning of regularized RGCCA tau in (0, 1)^2 (ncomp_tune=%d, seed=1821) --\n",
            NCOMP_TUNE))
tau_cv <- tune_rgcca_tau_cv(X_real, Y_real, strata = strata_obs,
                            ncomp_tune = NCOMP_TUNE, n_folds = N_FOLDS,
                            seed = 1821L, n_iter_max = N_ITER_MAX, tol = TOL,
                            n_cores = N_CORES)
TAU_OPT <- tau_cv$tau_best
print(tau_cv$table, row.names = FALSE)
utils::write.csv(tau_cv$table, file.path(OUT_DIR, "cca-tau-cv-tuning.csv"), row.names = FALSE)
cat(sprintf("  Selected CV-tuned tau: metabolomics = %.4f, protein = %.4f (%s)\n",
            TAU_OPT["metabolomics"], TAU_OPT["protein"], tau_cv$best_label))

# ==============================================================================
# Stage 3: stepwise permutation component selection
# Evaluate held-out canonical correlations sequentially with rank-1 deflation
# against a global whole-pair permutation null to control FWER.
# ==============================================================================

# Step 3A: initialize matched-set folds and run sequential permutation testing
cat("\n-- Step 2: Stepwise residual-deflation component selection (closed-testing FWER) --\n")
folds <- init_within_pair_folds(X_real, Y_real, strata = strata_obs, n_folds = N_FOLDS, seed = 821L)

summary_rows <- list()
null_cols    <- list()
stopped      <- FALSE
n_past_stop  <- 0L
recommended_ncomp <- 0L

t_start <- Sys.time()
for (k in seq_len(NCOMP_CEILING)) {
  tk <- Sys.time()
  obs_fits <- lapply(folds, function(fd) {
    fit_one_step_cca_fold(fd$Xtr, fd$Ytr, fd$Xte, fd$Yte, tau = TAU_OPT,
                          n_iter_max = N_ITER_MAX, tol = TOL)
  })
  r_folds <- vapply(obs_fits, function(ft) if (is.null(ft)) NA_real_ else ft$r_te, numeric(1))
  r_obs_k <- mean(r_folds, na.rm = TRUE)

  # permute whole matched pairs once globally per replicate before slicing folds
  n_tot <- nrow(Y_real)
  p_y   <- ncol(Y_real)
  Y_full_by_fold <- lapply(folds, function(fd) {
    Ym <- matrix(NA_real_, nrow = n_tot, ncol = p_y, dimnames = list(NULL, colnames(fd$Ytr)))
    Ym[fd$tr_idx, ] <- fd$Ytr
    Ym[fd$te_idx, ] <- fd$Yte
    Ym
  })

  run_null_rep_k <- function(b) {
    perm_idx <- make_pair_permutation_index(strata_obs, seed = 200000L * k + b, sign_flip = TRUE)
    r_b <- vapply(seq_len(N_FOLDS), function(f) {
      fd <- folds[[f]]
      Ym <- Y_full_by_fold[[f]]
      Ytr_p <- Ym[perm_idx[fd$tr_idx], , drop = FALSE]
      Yte_p <- Ym[perm_idx[fd$te_idx], , drop = FALSE]
      rownames(Ytr_p) <- rownames(fd$Xtr)
      rownames(Yte_p) <- rownames(fd$Xte)
      ft <- fit_one_step_cca_fold(fd$Xtr, Ytr_p, fd$Xte, Yte_p, tau = TAU_OPT,
                                  n_iter_max = N_ITER_MAX, tol = TOL)
      if (is.null(ft)) NA_real_ else ft$r_te
    }, numeric(1))
    mean(r_b, na.rm = TRUE)
  }

  null_vals <- if (N_CORES > 1L) {
    unlist(parallel::mclapply(seq_len(N_NULL_REPS), run_null_rep_k, mc.cores = N_CORES))
  } else {
    vapply(seq_len(N_NULL_REPS), run_null_rep_k, numeric(1))
  }
  valid_null <- null_vals[is.finite(null_vals)]
  n_valid    <- length(valid_null)
  null_mean  <- if (n_valid > 0L) mean(valid_null) else NA_real_
  null_p95   <- if (n_valid > 0L) unname(stats::quantile(valid_null, probs = 0.95)) else NA_real_
  emp_p      <- if (n_valid > 0L && is.finite(r_obs_k)) (1 + sum(valid_null >= r_obs_k)) / (n_valid + 1) else NA_real_
  is_real_k  <- !stopped && is.finite(emp_p) && (emp_p < ALPHA_STOP) && (r_obs_k > null_p95)

  if (is_real_k) {
    recommended_ncomp <- k
  } else {
    stopped <- TRUE
    n_past_stop <- n_past_stop + 1L
  }

  cat(sprintf("  Comp %2d: obs held-out r = %6.3f | null mean = %6.3f, p95 = %6.3f | p = %.4f | %s (%.1fs)\n",
              k, r_obs_k, null_mean, null_p95, emp_p,
              if (is_real_k) "REAL" else "STOP/NULL",
              as.numeric(difftime(Sys.time(), tk, units = "secs"))))

  summary_rows[[k]] <- data.frame(
    component             = k,
    observed_held_out_cor = r_obs_k,
    null_mean             = null_mean,
    null_p95              = null_p95,
    empirical_pval        = emp_p,
    n_null_valid          = n_valid,
    judged_real           = is_real_k,
    stringsAsFactors      = FALSE
  )
  null_cols[[paste0("comp", k)]] <- null_vals

  if (stopped && n_past_stop >= N_LOOKAHEAD) break

  for (f in seq_len(N_FOLDS)) {
    ft <- obs_fits[[f]]
    if (is.null(ft)) next
    dx <- deflate_pair_blocks(folds[[f]]$Xtr, folds[[f]]$Xte, ft$tx_tr, ft$tx_te)
    dy <- deflate_pair_blocks(folds[[f]]$Ytr, folds[[f]]$Yte, ft$ty_tr, ft$ty_te)
    folds[[f]]$Xtr <- dx$tr; folds[[f]]$Xte <- dx$te
    folds[[f]]$Ytr <- dy$tr; folds[[f]]$Yte <- dy$te
  }
}

# Step 3B: compile summaries and write component-selection outputs
summary_df <- dplyr::bind_rows(summary_rows)
summary_df$fwer_pval <- cummax(ifelse(is.finite(summary_df$empirical_pval), summary_df$empirical_pval, 1.0))
null_df    <- as.data.frame(null_cols, stringsAsFactors = FALSE)
obs_df     <- summary_df[, c("component", "observed_held_out_cor"), drop = FALSE]
names(obs_df)[2] <- "held_out_cor"

utils::write.csv(obs_df,     file.path(OUT_DIR, "cca-component-selection_observed.csv"), row.names = FALSE)
utils::write.csv(null_df,    file.path(OUT_DIR, "cca-component-selection_null.csv"),     row.names = FALSE)
utils::write.csv(summary_df, file.path(OUT_DIR, "cca-component-selection_summary.csv"),  row.names = FALSE)

cat(sprintf("\nRecommended NCOMP (stepwise closed-testing FWER < %.2f): %d (total %.1f min)\n",
            ALPHA_STOP, recommended_ncomp, as.numeric(difftime(Sys.time(), t_start, units = "mins"))))

write_recommended_ncomp(
  method               = "cca",
  dataset_name         = DATASET_NAME,
  recommended_ncomp    = recommended_ncomp,
  n_real               = recommended_ncomp,
  ncomp_ceiling        = NCOMP_CEILING,
  n_null_reps          = N_NULL_REPS,
  n_subjects           = nrow(X_real),
  n_features_metab     = ncol(X_real),
  n_features_protein   = ncol(Y_real),
  tau_metabolomics     = TAU_OPT["metabolomics"],
  tau_protein          = TAU_OPT["protein"],
  tau_selection_method = paste0("5-fold matched-set CV (", tau_cv$best_label, ")")
)

cat("\n# END: Regularized RGCCA tau tuning & component selection complete.\n")
