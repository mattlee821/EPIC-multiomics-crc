# src/002_association/004_check.R
#
# Purpose:
#   Assess Aim 1 Model 2 p-value calibration via genomic-control inflation
#   (QQ data and lambda_GC) and an exact within-matched-set label-permutation
#   null distribution for one dataset arm.
#
# Run:
#   Interactive: MODE=clustered ICC_THRESHOLD=0.75 Rscript src/002_association/004_check.R
#                MODE=proteomics Rscript src/002_association/004_check.R
#   SLURM:       sbatch src/002_association/004_check.sh
#
# Input:
#   analysis/002_association/<DATASET_NAME>/top-level_model-1-2.csv
#   analysis/001_data-processing/002_metabolomics/<DATASET_NAME>/final.rds
#   analysis/001_data-processing/003_proteomics/final.rds (MODE=proteomics)
#   analysis/001_data-processing/001_multiomics-overlap/covariates-imputed-mids.rds
#
# Output:
#   analysis/002_association/<DATASET_NAME>/check/01_qq-data_top-level-model2.csv
#   analysis/002_association/<DATASET_NAME>/check/05_permutation-null_lambda.csv
#   analysis/002_association/<DATASET_NAME>/check/05_permutation-null_exceedance.csv

rm(list = ls())
set.seed(821)

source("src/000_source.R")
source("src/000_functions.R")
suppressPackageStartupMessages({
  library(survival)
  library(data.table)
})

# ==============================================================================
# Stage 1: setup and calibration helper
# Configure dataset arm, permutation parameters, paths, and the genomic-control
# inflation helper.
# ==============================================================================

# Step 1A: parse environment parameters and configure paths
MODE          <- tolower(Sys.getenv("MODE", unset = "pos"))
ICC_THRESHOLD <- as.numeric(Sys.getenv("ICC_THRESHOLD", unset = "0.50"))
N_PERM        <- suppressWarnings(as.integer(Sys.getenv("N_PERM", unset = "500")))
if (is.na(N_PERM) || N_PERM < 10L) N_PERM <- 500L
N_CORES       <- suppressWarnings(as.integer(Sys.getenv("N_CORES", unset = Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))))
if (is.na(N_CORES) || N_CORES < 1L) N_CORES <- 1L

stopifnot(MODE %in% c("pos", "neg", "combined", "clustered", "proteomics"))

DATASET_NAME <- get_dataset_name(MODE, "main", ICC_THRESHOLD)
cat(sprintf("DATASET_NAME = '%s' | N_PERM = %d | N_CORES = %d\n", DATASET_NAME, N_PERM, N_CORES))

MODE_LABEL     <- toupper(MODE)
ASSOC_DIR      <- "analysis/002_association"
DATASET_DIR    <- file.path(ASSOC_DIR, DATASET_NAME)
DP_DATASET_DIR <- if (MODE == "proteomics") {
  "analysis/001_data-processing/003_proteomics"
} else {
  file.path("analysis/001_data-processing/002_metabolomics", DATASET_NAME)
}
OUT_DIR <- file.path(DATASET_DIR, "check")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Step 1B: define genomic-control lambda helper
lambda_gc <- function(pvals) {
  pvals <- pvals[!is.na(pvals) & pvals > 0 & pvals <= 1]
  if (length(pvals) == 0L) return(NA_real_)
  stats::median(stats::qchisq(pvals, df = 1, lower.tail = FALSE)) / stats::qchisq(0.5, df = 1)
}

# ==============================================================================
# Stage 2: compute observed QQ data and genomic-control inflation
# Load Model 2 top-level results, calculate QQ quantiles, genomic-control
# lambda_GC, and empirical Z-score dispersion diagnostics, and save results.
# ==============================================================================

# Step 2A: load Model 2 association results and compute QQ diagnostics
cat("\n# START: inflation/QQ lambda (Model 2)\n")

top_path <- file.path(DATASET_DIR, "top-level_model-1-2.csv")
if (!file.exists(top_path)) {
  stop("Missing top-level Model 1/2 results: ", top_path, " (run 001_association-analysis.R first)")
}
top_df <- utils::read.csv(top_path, stringsAsFactors = FALSE)
m2_sub <- top_df[top_df$model == "model_2" & !is.na(top_df$pval), , drop = FALSE]
p <- sort(m2_sub$pval)
n <- length(p)
expected <- -log10(stats::ppoints(n))
observed <- -log10(p)
ci_lower <- -log10(stats::qbeta(0.975, seq_len(n), n - seq_len(n) + 1))
ci_upper <- -log10(stats::qbeta(0.025, seq_len(n), n - seq_len(n) + 1))
lam_obs  <- lambda_gc(p)
pmin_obs <- if (n > 0L) min(p) else NA_real_

# empirical null Z-score dispersion diagnostics (Efron 2004/2010)
z_obs <- m2_sub$beta / m2_sub$se
z_obs <- z_obs[is.finite(z_obs)]
obs_z_mean   <- if (length(z_obs) > 0L) mean(z_obs) else NA_real_
obs_z_sd     <- if (length(z_obs) > 1L) stats::sd(z_obs) else NA_real_
obs_z_iqr_sd <- if (length(z_obs) > 1L) stats::IQR(z_obs) / (2 * stats::qnorm(0.75)) else NA_real_

# Step 2B: write QQ diagnostic table
qq_df <- data.frame(
  mode         = MODE_LABEL,
  expected     = expected,
  observed     = observed,
  ci_lower     = ci_lower,
  ci_upper     = ci_upper,
  lambda_gc    = lam_obs,
  obs_z_mean   = obs_z_mean,
  obs_z_sd     = obs_z_sd,
  obs_z_iqr_sd = obs_z_iqr_sd,
  stringsAsFactors = FALSE
)
qq_path <- file.path(OUT_DIR, "01_qq-data_top-level-model2.csv")
utils::write.csv(qq_df, qq_path, row.names = FALSE)
cat(sprintf("  %s (Model 2): n=%d features tested, lambda_GC = %.3f, p_min = %.3e, Z mean/SD/IQR-SD = %.3f / %.3f / %.3f -> %s\n",
            MODE_LABEL, n, lam_obs, pmin_obs, obs_z_mean, obs_z_sd, obs_z_iqr_sd, qq_path))
cat("# END: inflation/QQ lambda\n")

# ==============================================================================
# Stage 3: run within-matched-set label-permutation null
# Permute case/control labels within matched sets across N_PERM replicates,
# refit Model 2 across all features, and summarize null lambda_GC and
# exceedance p-values.
# ==============================================================================

# Step 3A: load feature matrix and aligned imputed covariates
cat("\n# START: permutation null (Model 2)\n")

OUTCOME_VAR  <- "cncr_caco_clrt"
STRATA_VAR   <- "match_caseset"
ADJUSTED_COV <- "age_recr + bmi_c + alc_re + smoke_stat + pa_index + l_school"
FML_M2       <- stats::as.formula(paste0(OUTCOME_VAR, " ~ .feat + ", ADJUSTED_COV, " + strata(", STRATA_VAR, ")"))

final <- readRDS(file.path(DP_DATASET_DIR, "final.rds"))
feat_mat     <- final$df
feature_cols <- colnames(feat_mat)

# use imputation #1 for speed; permuted outcomes are independent of covariates
sample_df <- final$sample |>
  dplyr::mutate(idepic_bio = as.character(idepic_bio)) |>
  dplyr::filter(idepic_bio %in% rownames(feat_mat)) |>
  epic_use_imputed_covariates(id_col = "idepic_bio") |>
  epic_complete_sets(strata = STRATA_VAR, outcome = OUTCOME_VAR)

feat_mat <- feat_mat[sample_df$idepic_bio, , drop = FALSE]
stopifnot(identical(rownames(feat_mat), sample_df$idepic_bio))

# Step 3B: define within-set permutation and Model 2 refit helpers
permute_within_pairs <- function(samp, seed) {
  set.seed(seed)
  out <- samp
  sets <- unique(out[[STRATA_VAR]])
  for (s in sets) {
    idx <- which(out[[STRATA_VAR]] == s)
    stopifnot(length(idx) >= 2L)
    out[[OUTCOME_VAR]][idx] <- sample(out[[OUTCOME_VAR]][idx])
  }
  out
}

fit_one_p <- function(df_perm, feat_vals) {
  df_perm$.feat <- feat_vals
  if (anyNA(feat_vals)) {
    df_perm <- epic_complete_sets(df_perm[!is.na(df_perm$.feat), , drop = FALSE],
                                  strata = STRATA_VAR, outcome = OUTCOME_VAR)
  }
  fit <- tryCatch(survival::clogit(FML_M2, data = df_perm, method = "exact"), error = function(e) NULL)
  if (is.null(fit)) return(NA_real_)
  ct <- summary(fit)$coefficients
  if (".feat" %in% rownames(ct)) unname(ct[".feat", "Pr(>|z|)"]) else NA_real_
}

cat(sprintf("  %s: %d features, %d subjects, %d matched pairs -- running %d permutations (%d cores)\n",
            MODE_LABEL, length(feature_cols), nrow(sample_df),
            dplyr::n_distinct(sample_df[[STRATA_VAR]]), N_PERM, N_CORES))

# prevent BLAS thread oversubscription across forked workers
if (N_CORES > 1L) {
  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
}

run_one_perm <- function(rep_i) {
  seed_i <- 821L + rep_i
  perm_samp <- permute_within_pairs(sample_df, seed = seed_i)
  t0 <- Sys.time()
  pvals <- vapply(feature_cols, function(f) fit_one_p(perm_samp, as.numeric(feat_mat[, f])), numeric(1))
  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  lam <- lambda_gc(pvals)
  pmin_r <- if (any(is.finite(pvals))) min(pvals, na.rm = TRUE) else NA_real_
  if (rep_i %% 25 == 0 || rep_i == N_PERM) {
    cat(sprintf("    rep %d/%d (seed=%d): lambda_GC = %.4f, p_min = %.3e, elapsed = %.1fs\n",
                rep_i, N_PERM, seed_i, lam, pmin_r, elapsed))
  }
  data.frame(
    mode = MODE_LABEL, rep = rep_i, seed = seed_i,
    n_features = length(feature_cols), n_tested = sum(!is.na(pvals)),
    lambda_gc = lam, p_min = pmin_r, elapsed_sec = round(elapsed, 1),
    stringsAsFactors = FALSE
  )
}

# Step 3C: execute permutation replicates and write null lambda distribution
perm_results <- if (N_CORES > 1L && .Platform$OS.type == "unix") {
  parallel::mclapply(seq_len(N_PERM), run_one_perm, mc.cores = min(N_CORES, N_PERM))
} else {
  lapply(seq_len(N_PERM), run_one_perm)
}

perm_df <- dplyr::bind_rows(perm_results)
perm_path <- file.path(OUT_DIR, "05_permutation-null_lambda.csv")
utils::write.csv(perm_df, perm_path, row.names = FALSE)
cat(sprintf("  Written: %s\n", perm_path))

# Step 3D: compute null exceedance statistics and write summary
valid <- perm_df$lambda_gc[!is.na(perm_df$lambda_gc) & perm_df$lambda_gc > 0]
n_valid <- length(valid)
valid_pmin <- perm_df$p_min[is.finite(perm_df$p_min) & perm_df$p_min > 0]
mirror_threshold <- if (is.finite(lam_obs) && lam_obs > 0) 1 / lam_obs else NA_real_
lower_thr <- min(lam_obs, mirror_threshold)

# one-sided upper/lower and two-sided log-scale exceedance probabilities vs. observed lambda_GC
exceedance_df <- data.frame(
  mode                            = MODE_LABEL,
  n_perm                          = n_valid,
  observed_lambda                 = lam_obs,
  null_lambda_median              = if (n_valid > 0) stats::median(valid) else NA_real_,
  null_lambda_q025                = if (n_valid > 0) as.numeric(stats::quantile(valid, 0.025)) else NA_real_,
  null_lambda_q975                = if (n_valid > 0) as.numeric(stats::quantile(valid, 0.975)) else NA_real_,
  multiplicative_mirror_threshold = mirror_threshold,
  p_null_lambda_gte_observed      = if (n_valid > 0 && is.finite(lam_obs)) (sum(valid >= lam_obs) + 1) / (n_valid + 1) else NA_real_,
  p_null_lambda_lte_observed      = if (n_valid > 0 && is.finite(lam_obs)) (sum(valid <= lam_obs) + 1) / (n_valid + 1) else NA_real_,
  p_null_lambda_lte_mirror        = if (n_valid > 0 && is.finite(lower_thr)) (sum(valid <= lower_thr) + 1) / (n_valid + 1) else NA_real_,
  p_null_two_sided                = if (n_valid > 0 && is.finite(lam_obs) && lam_obs > 0) (sum(abs(log(valid)) >= abs(log(lam_obs))) + 1) / (n_valid + 1) else NA_real_,
  obs_z_mean                      = obs_z_mean,
  obs_z_sd                        = obs_z_sd,
  obs_z_iqr_sd                    = obs_z_iqr_sd,
  obs_pmin                        = pmin_obs,
  null_pmin_median                = if (length(valid_pmin) > 0L) stats::median(valid_pmin) else NA_real_,
  p_null_pmin_lte_obs             = if (length(valid_pmin) > 0L && is.finite(pmin_obs)) (sum(valid_pmin <= pmin_obs) + 1) / (length(valid_pmin) + 1) else NA_real_,
  stringsAsFactors = FALSE
)
exc_path <- file.path(OUT_DIR, "05_permutation-null_exceedance.csv")
utils::write.csv(exceedance_df, exc_path, row.names = FALSE)
print(exceedance_df)
cat(sprintf("  Written: %s\n", exc_path))

cat("# END: permutation null\n")
cat(sprintf("\n004_check.R complete for DATASET=%s.\n", DATASET_NAME))
