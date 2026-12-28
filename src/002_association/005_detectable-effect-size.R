# src/002_association/005_detectable-effect-size.R
#
# Purpose:
#   Estimate detectable single-measurement odds ratios (statistical power) for
#   Aim 1 Adjusted Model 2 via matched-set Monte Carlo simulations with an
#   empirical covariate-bearing data-generating process.
#
# Run:
#   Interactive: MODE=clustered ICC_THRESHOLD=0.75 N_SIM=1000 N_CORES=20 Rscript src/002_association/005_detectable-effect-size.R
#                MODE=proteomics N_SIM=1000 N_CORES=20 Rscript src/002_association/005_detectable-effect-size.R
#   SLURM:       sbatch src/002_association/005_detectable-effect-size.sh
#
# Input:
#   analysis/001_data-processing/002_metabolomics/<DATASET_NAME>/final.rds
#   analysis/001_data-processing/003_proteomics/final.rds (MODE=proteomics)
#   analysis/001_data-processing/001_multiomics-overlap/covariates-imputed-mids.rds
#
# Output:
#   analysis/002_association/<DATASET_NAME>/detectable-effect-size.csv

rm(list = ls())
t0 <- Sys.time()
source("src/000_source.R")
source("src/000_functions.R")

# ==============================================================================
# Stage 1: setup and simulation grid
# Parse runtime parameters, effect-size and causal-count grids, and conditional
# logistic regression formulas.
# ==============================================================================

# Step 1A: parse environment parameters and simulation grids
MODE          <- tolower(Sys.getenv("MODE", unset = "clustered"))
ICC_THRESHOLD <- as.numeric(Sys.getenv("ICC_THRESHOLD", unset = "0.75"))
N_SIM         <- as.integer(Sys.getenv("N_SIM", unset = "1000"))
N_CORES       <- as.integer(Sys.getenv("N_CORES", unset = "1"))
SEED          <- as.integer(Sys.getenv("SEED", unset = "821"))

OR_GRID       <- as.numeric(strsplit(Sys.getenv("OR_GRID", unset = "1.1,1.2,1.3,1.5,1.75,2.0,2.5,3.0"), ",")[[1]])
N_CAUSAL_GRID <- as.integer(strsplit(Sys.getenv("N_CAUSAL_GRID", unset = "1,5,20"), ",")[[1]])

# Step 1B: define model formulas
OUTCOME_VAR  <- "cncr_caco_clrt"
STRATA_VAR   <- "match_caseset"
ADJUSTED_COV <- "age_recr + bmi_c + alc_re + smoke_stat + pa_index + l_school"

FML_NULL_COV <- stats::as.formula(paste0(OUTCOME_VAR, " ~ ", ADJUSTED_COV, " + strata(", STRATA_VAR, ")"))
FML_M2       <- stats::as.formula(paste0(OUTCOME_VAR, " ~ .feat + ", ADJUSTED_COV, " + strata(", STRATA_VAR, ")"))

# ==============================================================================
# Stage 2: load data and fit null covariate predictor
# Load feature matrices and imputed covariates, prepare a complete matrix for
# planted linear predictors, and fit the null covariate-only Model 2.
# ==============================================================================

# Step 2A: load analysis-ready feature matrix and covariates
if (MODE == "proteomics") {
  DATASET_NAME <- "proteomics"
  final <- readRDS("analysis/001_data-processing/003_proteomics/final.rds")
} else {
  DATASET_NAME <- get_dataset_name(MODE, "main", ICC_THRESHOLD)
  final <- load_metabolomics_block(MODE, ICC_THRESHOLD)
}
OUT_DIR <- file.path("analysis/002_association", DATASET_NAME)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# screen matrix; proteomics preserves MAR QC_Warning NAs
X <- as.matrix(final$df)
feature_cols <- colnames(X)

# complete-value copy used solely to evaluate planted linear predictors without NA
X_lp <- X
if (!is.null(final$df_imputed)) {
  imp_mat <- as.matrix(final$df_imputed)
  common_c <- intersect(colnames(X_lp), colnames(imp_mat))
  common_r <- intersect(rownames(X_lp), rownames(imp_mat))
  if (length(common_c) > 0L && length(common_r) > 0L) {
    X_lp[common_r, common_c] <- imp_mat[common_r, common_c, drop = FALSE]
  }
}
X_lp[is.na(X_lp)] <- 0

cov <- final$sample |>
  dplyr::mutate(idepic_bio = as.character(idepic_bio)) |>
  dplyr::filter(idepic_bio %in% rownames(X)) |>
  epic_use_imputed_covariates(id_col = "idepic_bio") |>
  epic_complete_sets(strata = STRATA_VAR, outcome = OUTCOME_VAR) |>
  dplyr::select(idepic_bio, dplyr::all_of(STRATA_VAR), dplyr::all_of(OUTCOME_VAR),
                age_recr, bmi_c, alc_re, smoke_stat, pa_index, l_school)

keep_ids <- intersect(rownames(X), cov$idepic_bio)
X    <- X[keep_ids, , drop = FALSE]
X_lp <- X_lp[keep_ids, , drop = FALSE]
cov  <- cov[match(keep_ids, cov$idepic_bio), , drop = FALSE]
rownames(cov) <- cov$idepic_bio
stopifnot(identical(rownames(cov), rownames(X)))

# Step 2B: fit null covariate-only Model 2 to obtain empirical eta_Z
null_cov_fit <- tryCatch(
  survival::clogit(FML_NULL_COV, data = cov, method = "exact"),
  error = function(e) {
    warning("Null covariate-only clogit failed (", conditionMessage(e), "); using eta_Z = 0.")
    NULL
  }
)
if (!is.null(null_cov_fit)) {
  eta_z <- as.numeric(stats::predict(null_cov_fit, newdata = cov, type = "lp"))
  if (any(!is.finite(eta_z))) eta_z[!is.finite(eta_z)] <- 0
  cat(sprintf("  Empirical Model 2 null covariate linear predictor eta_Z: SD = %.3f, range = [%.3f, %.3f]\n",
              stats::sd(eta_z), min(eta_z), max(eta_z)))
} else {
  eta_z <- rep(0, nrow(cov))
}

# Step 2C: index matched sets and log simulation settings
set_ids     <- unique(cov[[STRATA_VAR]])
set_members <- split(seq_len(nrow(cov)), cov[[STRATA_VAR]])
set_sizes   <- lengths(set_members)
cat(sprintf("== Detectable-effect-size simulation (Adjusted Model 2): %s ==\n", DATASET_NAME))
cat(sprintf("  %d subjects, %d features, %d matched sets (sizes: %s)\n",
            nrow(X), length(feature_cols), length(set_ids),
            paste(sprintf("%d:%d", as.integer(names(table(set_sizes))), as.integer(table(set_sizes))), collapse = " ")))
cat(sprintf("  N_SIM=%d, N_CORES=%d, OR grid: %s, n_causal grid: %s\n",
            N_SIM, N_CORES, paste(OR_GRID, collapse = ","), paste(N_CAUSAL_GRID, collapse = ",")))

# ==============================================================================
# Stage 3: run power simulations and save results
# Simulate matched case-control outcomes across the OR x n_causal grid, fit
# Adjusted Model 2 per feature, write power estimates, and report 80% thresholds.
# ==============================================================================

# Step 3A: define single-replicate simulation runner
simulate_once <- function(sim_id, or_true, n_causal) {
  set.seed(SEED + sim_id * 1000L + n_causal)
  causal_feats <- sample(feature_cols, n_causal)
  signs <- sample(c(-1, 1), n_causal, replace = TRUE)
  beta  <- log(or_true)
  lp    <- eta_z + as.numeric(X_lp[, causal_feats, drop = FALSE] %*% (signs * beta))

  y <- integer(nrow(cov))
  for (s in seq_along(set_members)) {
    idx <- set_members[[s]]
    p <- exp(lp[idx] - max(lp[idx]))
    p <- p / sum(p)
    y[idx[sample.int(length(idx), 1L, prob = p)]] <- 1L
  }
  df <- cov
  df[[OUTCOME_VAR]] <- y

  pvals <- vapply(feature_cols, function(f) {
    vals <- X[, f]
    df_f <- df
    df_f$.feat <- vals
    if (anyNA(vals)) {
      df_f <- epic_complete_sets(df_f[!is.na(df_f$.feat), , drop = FALSE],
                                 strata = STRATA_VAR, outcome = OUTCOME_VAR)
    }
    fit <- tryCatch(survival::clogit(FML_M2, data = df_f, method = "exact"), error = function(e) NULL)
    if (is.null(fit)) return(NA_real_)
    s <- summary(fit)$coefficients
    if (!(".feat" %in% rownames(s))) return(NA_real_)
    s[".feat", "Pr(>|z|)"]
  }, numeric(1))

  qvals <- stats::p.adjust(pvals, method = "BH")
  is_causal <- feature_cols %in% causal_feats
  data.frame(
    sim                       = sim_id,
    or_true                   = or_true,
    n_causal                  = n_causal,
    n_detected_fdr            = sum(qvals[is_causal] < 0.05, na.rm = TRUE),
    n_detected_nominal        = sum(pvals[is_causal] < 0.05, na.rm = TRUE),
    n_additional_detected_fdr = sum(qvals[!is_causal] < 0.05, na.rm = TRUE),
    stringsAsFactors          = FALSE
  )
}

# Step 3B: define grid-cell runner and threading guard
# prevent BLAS thread oversubscription across forked workers
if (N_CORES > 1L) {
  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
             VECLIB_MAXIMUM_THREADS = "1", NUMEXPR_NUM_THREADS = "1")
}

run_cell <- function(or_true, n_causal) {
  tc <- Sys.time()
  f <- function(i) tryCatch(simulate_once(i, or_true, n_causal), error = function(e) NULL)
  rows_raw <- if (N_CORES > 1L) parallel::mclapply(seq_len(N_SIM), f, mc.cores = N_CORES) else lapply(seq_len(N_SIM), f)
  ok_mask <- vapply(rows_raw, function(r) is.data.frame(r) && nrow(r) == 1L, logical(1))
  if (sum(!ok_mask) > 0L) {
    warning(sprintf("[OR=%.2f, n_causal=%d] %d / %d simulation workers failed/returned NULL",
                    or_true, n_causal, sum(!ok_mask), N_SIM))
  }
  rows <- dplyr::bind_rows(rows_raw[ok_mask])
  out <- data.frame(
    dataset                      = DATASET_NAME,
    model                        = "model_2",
    covariate_lp_included        = !is.null(null_cov_fit),
    n_features                   = length(feature_cols),
    n_sets                       = length(set_ids),
    or_true                      = or_true,
    or_usual_icc70               = round(or_true^(1 / 0.70), 3),
    or_usual_icc54               = round(or_true^(1 / 0.54), 3),
    n_causal                     = n_causal,
    n_sim                        = nrow(rows),
    power_fdr                    = mean(rows$n_detected_fdr / n_causal, na.rm = TRUE),
    power_fdr_any                = mean(rows$n_detected_fdr >= 1, na.rm = TRUE),
    power_nominal                = mean(rows$n_detected_nominal / n_causal, na.rm = TRUE),
    power_nominal_any            = mean(rows$n_detected_nominal >= 1, na.rm = TRUE),
    mean_additional_detected_fdr = mean(rows$n_additional_detected_fdr, na.rm = TRUE),
    stringsAsFactors             = FALSE
  )
  cat(sprintf("  [OR=%.2f, n_causal=%2d] recall(FDR)=%.3f  P(>=1 FDR)=%.3f  recall(p<0.05)=%.3f  mean additional=%.2f  (%.1f min)\n",
              or_true, n_causal, out$power_fdr, out$power_fdr_any, out$power_nominal, out$mean_additional_detected_fdr,
              as.numeric(difftime(Sys.time(), tc, units = "mins"))))
  out
}

# Step 3C: evaluate simulation grid and write results
grid <- expand.grid(or_true = OR_GRID, n_causal = N_CAUSAL_GRID)
res  <- dplyr::bind_rows(lapply(seq_len(nrow(grid)), function(i) run_cell(grid$or_true[i], grid$n_causal[i])))

out_file <- file.path(OUT_DIR, "detectable-effect-size.csv")
utils::write.csv(res, out_file, row.names = FALSE)
cat(sprintf("\nWritten: %s\n", out_file))

cat("\n== Minimum detectable single-measurement OR at 80% power (Adjusted Model 2, BH-FDR q<0.05) ==\n")
for (nc in N_CAUSAL_GRID) {
  sub <- res[res$n_causal == nc, ]
  sub <- sub[order(sub$or_true), ]
  hit_rec <- sub$or_true[sub$power_fdr >= 0.8]
  hit_any <- sub$or_true[sub$power_fdr_any >= 0.8]
  cat(sprintf("  n_causal=%2d: recall %s | P(>=1) %s\n", nc,
              if (length(hit_rec)) sprintf("OR >= %.2f", min(hit_rec)) else sprintf("NOT REACHED (max %.3f at OR=%.2f)", max(sub$power_fdr), sub$or_true[which.max(sub$power_fdr)]),
              if (length(hit_any)) sprintf("OR >= %.2f", min(hit_any)) else sprintf("NOT REACHED (max %.3f at OR=%.2f)", max(sub$power_fdr_any), sub$or_true[which.max(sub$power_fdr_any)])))
}
cat(sprintf("\nElapsed: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
cat("\n# END: detectable-effect-size simulation complete.\n")
