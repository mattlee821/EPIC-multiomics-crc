# src/003_multi-omics/001_sPLS/002_negative-controls.R
#
# Purpose:
#   Evaluate false-positive calibration and positive-control recovery for
#   within-pair sPLS unscreened association tests using real-data within-pair
#   label permutations and synthetic two-block simulations.
#
# Run:
#   Interactive: MODE=clustered ICC_THRESHOLD=0.75 Rscript src/003_multi-omics/001_sPLS/002_negative-controls.R
#   SLURM:       sbatch src/003_multi-omics/001_sPLS/002_negative-controls.sh
#
# Input:
#   analysis/001_data-processing/002_metabolomics/<dataset>/final.rds
#   analysis/001_data-processing/003_proteomics/final.rds
#   analysis/001_data-processing/001_multiomics-overlap/covariates-imputed.txt
#   analysis/003_multi-omics/001_sPLS/<dataset>/spls-component-selection_recommended-ncomp.csv
#
# Output:
#   analysis/003_multi-omics/001_sPLS/<dataset>/spls-negative-controls_label-permutation.csv
#   analysis/003_multi-omics/001_sPLS/<dataset>/spls-negative-controls_synthetic-summary.csv

rm(list = ls())
set.seed(821)

source("src/000_source.R")
suppressPackageStartupMessages({
  library(mixOmics)
  library(parallel)
})
source("src/000_functions.R")
source("src/003_multi-omics/001_sPLS/spls-helpers.R")

# ==============================================================================
# Stage 1: setup and association test helpers
# Configure dataset and simulation parameters and define conditional and
# unconditional omnibus LRT plus BH-FDR test helpers.
# ==============================================================================

# Step 1A: configure paths, permutation counts, and parallel threads
MODE               <- tolower(Sys.getenv("MODE", unset = "clustered"))
ICC_THRESHOLD      <- as.numeric(Sys.getenv("ICC_THRESHOLD", unset = "0.75"))
stopifnot(MODE %in% c("pos", "neg", "combined", "clustered"))
DATASET_NAME       <- get_dataset_name(MODE, "main", ICC_THRESHOLD)
OUT_DIR            <- file.path("analysis/003_multi-omics/001_sPLS", DATASET_NAME)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

KEEP_PER_COMPONENT <- as.integer(Sys.getenv("KEEP_PER_COMPONENT", unset = "20"))
COV_TERMS          <- "age_recr + bmi_c + alc_re + smoke_stat + pa_index + l_school"
N_PERM             <- as.integer(Sys.getenv("N_PERM", unset = "200"))
N_SIM_REPS         <- as.integer(Sys.getenv("N_SIM_REPS", unset = "100"))
N_CORES            <- suppressWarnings(as.integer(Sys.getenv("N_CORES", unset = Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))))
if (is.na(N_CORES) || N_CORES < 1L) N_CORES <- 1L

if (N_CORES > 1L) {
  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
}

# Step 1B: define conditional and unconditional unscreened test helpers
run_unscreened_clogit <- function(comp_mat, y, strata, cov_df) {
  comp_cols <- colnames(comp_mat)
  df <- cbind(as.data.frame(comp_mat), cov_df)
  df$y <- y; df$strata <- strata
  rhs <- paste(paste0("`", comp_cols, "`"), collapse = " + ")

  fit0 <- tryCatch(survival::clogit(stats::as.formula(paste0("y ~ ", COV_TERMS, " + strata(strata)")), data = df, method = "exact"), error = function(e) NULL)
  fit1 <- tryCatch(survival::clogit(stats::as.formula(paste0("y ~ ", rhs, " + ", COV_TERMS, " + strata(strata)")), data = df, method = "exact"), error = function(e) NULL)
  lrt_p <- if (!is.null(fit0) && !is.null(fit1)) {
    stats::pchisq(max(0, 2 * (fit1$loglik[2] - fit0$loglik[2])), df = length(comp_cols), lower.tail = FALSE)
  } else NA_real_

  pvals <- vapply(comp_cols, function(cc) {
    fml <- stats::as.formula(paste0("y ~ `", cc, "` + ", COV_TERMS, " + strata(strata)"))
    fit <- tryCatch(survival::clogit(fml, data = df, method = "exact"), error = function(e) NULL)
    if (is.null(fit)) return(NA_real_)
    ct <- summary(fit)$coefficients
    rn <- if (paste0("`", cc, "`") %in% rownames(ct)) paste0("`", cc, "`") else cc
    if (rn %in% rownames(ct)) ct[rn, "Pr(>|z|)"] else NA_real_
  }, numeric(1))
  ok <- pvals[is.finite(pvals)]
  qvals <- if (length(ok) > 0L) stats::p.adjust(ok, method = "BH") else numeric(0)
  list(
    omnibus_pval  = lrt_p,
    n_nominal_sig = sum(ok < 0.05),
    n_fdr_sig     = sum(qvals < 0.05),
    min_pval      = if (length(ok) > 0L) min(ok) else NA_real_
  )
}

run_unscreened_unconditional <- function(comp_mat, y) {
  comp_cols <- colnames(comp_mat)
  df <- as.data.frame(comp_mat); df$y <- y
  rhs <- paste(paste0("`", comp_cols, "`"), collapse = " + ")
  fit0 <- tryCatch(stats::glm(y ~ 1, data = df, family = stats::binomial()), error = function(e) NULL)
  fit1 <- tryCatch(stats::glm(stats::as.formula(paste0("y ~ ", rhs)), data = df, family = stats::binomial()), error = function(e) NULL)
  lrt_p <- if (!is.null(fit0) && !is.null(fit1)) {
    a <- tryCatch(stats::anova(fit0, fit1, test = "Chisq"), error = function(e) NULL)
    if (!is.null(a)) a[["Pr(>Chi)"]][2] else NA_real_
  } else NA_real_

  pvals <- vapply(comp_cols, function(cc) {
    fit <- tryCatch(stats::glm(stats::as.formula(paste0("y ~ `", cc, "`")), data = df, family = stats::binomial()), error = function(e) NULL)
    if (is.null(fit)) return(NA_real_)
    ct <- summary(fit)$coefficients
    rn <- if (paste0("`", cc, "`") %in% rownames(ct)) paste0("`", cc, "`") else cc
    if (rn %in% rownames(ct)) ct[rn, "Pr(>|z|)"] else NA_real_
  }, numeric(1))
  ok <- pvals[is.finite(pvals)]
  qvals <- if (length(ok) > 0L) stats::p.adjust(ok, method = "BH") else numeric(0)
  list(omnibus_pval = lrt_p, n_nominal_sig = sum(ok < 0.05), n_fdr_sig = sum(qvals < 0.05))
}

# ==============================================================================
# Stage 2: real-data within-pair label-permutation control
# Fit within-pair sPLS on the matched cohort and evaluate false-positive rates
# under within-pair case-control label permutations.
# ==============================================================================

# Step 2A: load blocks, fit within-pair sPLS, and standardize scores
cat(sprintf("== 2a: sPLS real-data label-permutation control (%s) ==\n", DATASET_NAME))
metab_final   <- load_metabolomics_block(MODE, ICC_THRESHOLD)
protein_final <- load_proteomics_block(for_aim2 = TRUE)
common_ids_raw <- intersect(rownames(metab_final$df), rownames(protein_final$df))
common_sample <- metab_final$sample |>
  dplyr::mutate(idepic_bio = as.character(idepic_bio)) |>
  dplyr::filter(idepic_bio %in% common_ids_raw) |>
  epic_complete_sets(strata = "match_caseset", outcome = "cncr_caco_clrt")
common_ids <- intersect(common_ids_raw, common_sample$idepic_bio)
common_sample <- common_sample[match(common_ids, common_sample$idepic_bio), , drop = FALSE]

X_w <- scale(within_pair_decompose(metab_final$df[common_ids, , drop = FALSE], common_sample$match_caseset))
Y_w <- scale(within_pair_decompose(protein_final$df[common_ids, , drop = FALSE], common_sample$match_caseset))
X_w[is.na(X_w)] <- 0; Y_w[is.na(Y_w)] <- 0

NCOMP <- read_recommended_ncomp("spls", DATASET_NAME,
  n_features_metab = ncol(X_w), n_features_protein = ncol(Y_w), n_subjects = nrow(X_w))

spls_fit <- mixOmics::spls(X = X_w, Y = Y_w, ncomp = NCOMP, mode = "canonical",
                           keepX = rep(KEEP_PER_COMPONENT, NCOMP), keepY = rep(KEEP_PER_COMPONENT, NCOMP), scale = FALSE)
sc_raw <- joint_block_scores(spls_fit$variates$X, spls_fit$variates$Y)
comp_cols <- paste0("SPLS", seq_len(NCOMP))
sc_mat <- matrix(NA_real_, nrow = nrow(sc_raw), ncol = NCOMP, dimnames = list(common_ids, comp_cols))
for (k in seq_len(NCOMP)) sc_mat[, k] <- standardize_within_pair(sc_raw[, k], common_sample$match_caseset)$score

cov_df <- epic_use_imputed_covariates(common_sample, id_col = "idepic_bio") |>
  dplyr::select(age_recr, bmi_c, alc_re, smoke_stat, pa_index, l_school)

real_res <- run_unscreened_clogit(sc_mat, common_sample$cncr_caco_clrt, common_sample$match_caseset, cov_df)
cat(sprintf("  Real data: omnibus_p=%.4f | n_nominal=%d | n_fdr=%d | min_p=%.4f\n",
            real_res$omnibus_pval, real_res$n_nominal_sig, real_res$n_fdr_sig, real_res$min_pval))

# Step 2B: run within-pair label permutations and write results
perm_rows <- parallel::mclapply(seq_len(N_PERM), function(i) {
  tryCatch({
    set.seed(821L + i)
    y_p <- common_sample |>
      dplyr::group_by(match_caseset) |>
      dplyr::mutate(yp = sample(cncr_caco_clrt)) |>
      dplyr::ungroup() |>
      dplyr::pull(yp)
    r <- run_unscreened_clogit(sc_mat, y_p, common_sample$match_caseset, cov_df)
    data.frame(rep = i, omnibus_pval = r$omnibus_pval,
               n_nominal_sig = r$n_nominal_sig, n_fdr_sig = r$n_fdr_sig, min_pval = r$min_pval)
  }, error = function(e) {
    data.frame(rep = i, omnibus_pval = NA_real_, n_nominal_sig = NA_integer_, n_fdr_sig = NA_integer_, min_pval = NA_real_)
  })
}, mc.cores = min(N_CORES, N_PERM))
perm_df <- dplyr::bind_rows(perm_rows)
utils::write.csv(perm_df, file.path(OUT_DIR, "spls-negative-controls_label-permutation.csv"), row.names = FALSE)
cat(sprintf("  Null label perms (n=%d): omnibus p<0.05 = %.1f%% | >=1 FDR q<0.05 = %.1f%%\n",
            N_PERM, 100 * mean(perm_df$omnibus_pval < 0.05, na.rm = TRUE),
            100 * mean(perm_df$n_fdr_sig > 0, na.rm = TRUE)))

# ==============================================================================
# Stage 3: synthetic negative and positive controls
# Simulate paired two-block datasets with independent and latent-linked labels
# to check type I error and power.
# ==============================================================================

# Step 3A: run synthetic control replicates and write summary
sim_check <- function(label_mode, label_effect = 0.8, seed_base = 5000L) {
  rows <- parallel::mclapply(seq_len(N_SIM_REPS), function(i) {
    tryCatch({
      sim <- sim_two_block(n = nrow(X_w), p_x = ncol(X_w), p_y = ncol(Y_w),
                           n_signal_x = 20, n_signal_y = 20, signal_strength = 1.0,
                           label_mode = label_mode, label_effect = label_effect, seed = seed_base + i)
      fit <- mixOmics::spls(X = sim$X, Y = sim$Y, ncomp = NCOMP, mode = "canonical",
                            keepX = rep(KEEP_PER_COMPONENT, NCOMP), keepY = rep(KEEP_PER_COMPONENT, NCOMP))
      sc <- joint_block_scores(fit$variates$X, fit$variates$Y)
      colnames(sc) <- paste0("C", seq_len(NCOMP))
      r <- run_unscreened_unconditional(sc, sim$y_label)
      data.frame(rep = i, omnibus_pval = r$omnibus_pval, n_nominal_sig = r$n_nominal_sig, n_fdr_sig = r$n_fdr_sig)
    }, error = function(e) data.frame(rep = i, omnibus_pval = NA_real_, n_nominal_sig = NA_integer_, n_fdr_sig = NA_integer_))
  }, mc.cores = min(N_CORES, N_SIM_REPS))
  dplyr::bind_rows(rows)
}

neg_df <- sim_check("independent")
pos_df <- sim_check("from_z")
synthetic_summary <- data.frame(
  control                  = c("negative (independent label)", "positive (label from_z)"),
  n_reps                   = N_SIM_REPS,
  pct_omnibus_p05          = c(100 * mean(neg_df$omnibus_pval < 0.05, na.rm = TRUE),
                               100 * mean(pos_df$omnibus_pval < 0.05, na.rm = TRUE)),
  pct_reps_ge1_fdr_sig     = c(100 * mean(neg_df$n_fdr_sig > 0, na.rm = TRUE),
                               100 * mean(pos_df$n_fdr_sig > 0, na.rm = TRUE)),
  pct_reps_ge1_nominal_sig = c(100 * mean(neg_df$n_nominal_sig > 0, na.rm = TRUE),
                               100 * mean(pos_df$n_nominal_sig > 0, na.rm = TRUE))
)
print(synthetic_summary, row.names = FALSE)
utils::write.csv(synthetic_summary, file.path(OUT_DIR, "spls-negative-controls_synthetic-summary.csv"), row.names = FALSE)
cat("\n# END: sPLS negative-control diagnostics complete.\n")
