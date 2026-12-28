# src/001_data-processing/001_multiomics-overlap/002_impute-covariates.R
#
# Purpose:
#   Multiply impute missing Adjusted Model 2 covariates in the multi-omics
#   overlap cohort using Random Forest chained equations (MICE-RF; m = 20)
#   conditioned on case-control status and matching variables.
#
# Run:
#   Interactive: Rscript src/001_data-processing/001_multiomics-overlap/002_impute-covariates.R
#   SLURM:       sbatch src/001_data-processing/001_multiomics-overlap/002_impute-covariates.sh
#
# Input:
#   analysis/001_data-processing/001_multiomics-overlap/overlap-cohort.rds
#
# Output:
#   analysis/001_data-processing/001_multiomics-overlap/covariates-imputed-mids.rds
#   analysis/001_data-processing/001_multiomics-overlap/covariates-imputed.txt
#   analysis/001_data-processing/001_multiomics-overlap/covariates-imputed_summary.txt
#   analysis/001_data-processing/001_multiomics-overlap/covariates-imputed_convergence.csv

rm(list = ls())
set.seed(821)

source("src/000_source.R")
source("src/000_functions.R")
suppressPackageStartupMessages({
  library(mice)
  library(ranger)
})

# ==============================================================================
# Stage 1: setup and input data preparation
# Configure MICE-RF parameters and paths, load the overlap cohort, and format
# covariates and conditioning predictors.
# ==============================================================================

# Step 1A: configure parameters and paths
M_IMP   <- 20L
MAXIT   <- 10L
NTREE   <- 10L
SEED    <- 821L

OVERLAP_DIR <- "analysis/001_data-processing/001_multiomics-overlap"
IN_FILE     <- file.path(OVERLAP_DIR, "overlap-cohort.rds")
OUT_MIDS    <- file.path(OVERLAP_DIR, "covariates-imputed-mids.rds")
OUT_IMP     <- file.path(OVERLAP_DIR, "covariates-imputed.txt")
OUT_SUMM    <- file.path(OVERLAP_DIR, "covariates-imputed_summary.txt")
OUT_CONV    <- file.path(OVERLAP_DIR, "covariates-imputed_convergence.csv")

if (!file.exists(IN_FILE)) {
  stop("Overlap cohort not found: ", IN_FILE, " (run 001_data-process.R first)")
}

# Step 1B: load overlap cohort and construct conditioning predictors
ov <- readRDS(IN_FILE)
samp <- ov$sample

# propagate matched case follow-up time across each risk set
samp <- add_set_followup_years(samp, strata = "match_caseset",
                               outcome = "cncr_caco_clrt", fu_col = "followup_years")

# prefer study Center with per-cell Country fallback for sporadic missing cells
if ("Center" %in% names(samp)) {
  ctr_chr <- as.character(samp$Center)
  miss_ctr <- is.na(ctr_chr) | !nzchar(trimws(ctr_chr))
  if (any(miss_ctr) && "Country" %in% names(samp)) {
    ctr_chr[miss_ctr] <- paste0("Country:", as.character(samp$Country[miss_ctr]))
    cat(sprintf("  NOTE: filled %d sporadic missing Center cell(s) from Country (preserved Center for all other rows).\n",
                sum(miss_ctr)))
  }
  samp$geo_stratum <- ctr_chr
  geo_col <- "geo_stratum"
  geo_label <- if (any(miss_ctr)) "Center (with per-cell Country fallback)" else "Center"
} else {
  samp$geo_stratum <- as.character(samp$Country)
  geo_col <- "geo_stratum"
  geo_label <- "Country"
}
use_fu  <- "set_followup_years" %in% names(samp) && !anyNA(samp$set_followup_years) &&
           all(is.finite(samp$set_followup_years))

keep <- c(
  "idepic_bio", "cncr_caco_clrt", "age_recr", "sex",
  "bmi_c", "alc_re", "smoke_stat", "pa_index", "l_school",
  "fasting_c_misscat", geo_col
)
if (use_fu) keep <- c(keep, "set_followup_years")

missing_cols <- setdiff(keep, names(samp))
if (length(missing_cols) > 0) {
  stop("Required columns missing from overlap-cohort.rds$sample: ",
       paste(missing_cols, collapse = ", "))
}

d <- samp[, keep, drop = FALSE]
d$idepic_bio <- as.character(d$idepic_bio)
d <- unique(d)
if (anyDuplicated(d$idepic_bio)) {
  stop("A sample has conflicting covariate values across rows")
}

# Step 1C: recode missing-value labels and validate predictors
d$smoke_stat <- as.character(d$smoke_stat)
d$pa_index   <- as.character(d$pa_index)
d$l_school   <- as.character(d$l_school)

d$smoke_stat[d$smoke_stat %in% "Unknown"] <- NA_character_
d$pa_index[d$pa_index %in% "Missing"] <- NA_character_
d$l_school[d$l_school %in% "Not specified/Missing"] <- NA_character_

d$smoke_stat <- factor(d$smoke_stat, levels = c("Never", "Former", "Smoker"))
d$pa_index   <- factor(d$pa_index,   levels = c("Inactive", "Moderately inactive", "Moderately active", "Active"))
d$l_school   <- factor(d$l_school,   levels = c("None/Primary", "Secondary", "Technical/professional", "Longer education"))

for (v in c("sex", "cncr_caco_clrt", geo_col, "fasting_c_misscat")) {
  d[[v]] <- factor(d[[v]])
}
d <- droplevels(d)

imp_vars  <- c("bmi_c", "alc_re", "smoke_stat", "pa_index", "l_school")
pred_only <- c("age_recr", "sex", "fasting_c_misscat", geo_col, "cncr_caco_clrt",
               if (use_fu) "set_followup_years" else NULL)

miss <- vapply(c(imp_vars, pred_only), function(v) sum(is.na(d[[v]])), integer(1))
if (any(miss[pred_only] > 0)) {
  stop("Predictors with missing values: ",
       paste(names(miss[pred_only])[miss[pred_only] > 0], collapse = ", "))
}

# ==============================================================================
# Stage 2: multiple imputation via MICE-RF
# Impute missing Model 2 covariates using Random Forest chained equations on
# log1p-transformed alcohol intake and assemble m completed datasets.
# ==============================================================================

# Step 2A: prepare MICE modeling frame and imputation methods
# transform right-skewed alcohol intake to log1p scale before imputation
x <- d[, setdiff(names(d), "idepic_bio"), drop = FALSE]
if (any(!is.na(x$alc_re) & x$alc_re < 0)) {
  stop("Negative alc_re values found before log1p transformation")
}
x$log_alc <- log1p(x$alc_re)
x$alc_re  <- NULL

meth <- rep("", ncol(x))
names(meth) <- names(x)
imp_model_vars <- c("bmi_c", "log_alc", "smoke_stat", "pa_index", "l_school")
for (v in imp_model_vars) {
  if (anyNA(x[[v]])) meth[[v]] <- "rf"
}

cat(sprintf("Running MICE-RF (Match var: FCS): m = %d, maxit = %d, ntree = %d, n = %d\n",
            M_IMP, MAXIT, NTREE, nrow(x)))
cat(sprintf("  Conditioning predictors: %s\n", paste(pred_only, collapse = ", ")))
cat(sprintf("  Variables with missingness imputed by RF: %s\n",
            paste(names(meth)[meth == "rf"], collapse = ", ")))

# Step 2B: fit MICE-RF and extract completed datasets
if (all(meth == "")) {
  cat("  NOTE: 0 missing values across all 5 covariates; duplicating complete frame m times.\n")
  imp_fit <- NULL
  imputations <- replicate(
    M_IMP,
    data.frame(idepic_bio = d$idepic_bio, d[, imp_vars, drop = FALSE], stringsAsFactors = FALSE),
    simplify = FALSE
  )
} else {
  pred_mat <- mice::make.predictorMatrix(x)
  imp_fit <- mice::mice(
    data            = x,
    m               = M_IMP,
    method          = meth,
    predictorMatrix = pred_mat,
    maxit           = MAXIT,
    ntree           = NTREE,
    rfPackage       = "ranger",
    seed            = SEED,
    printFlag       = FALSE
  )

  obs_alc <- !is.na(d$alc_re)
  imputations <- vector("list", M_IMP)
  for (k in seq_len(M_IMP)) {
    comp <- mice::complete(imp_fit, action = k)
    # back-transform alcohol intake while preserving observed values verbatim
    alc_val <- pmax(0, expm1(comp$log_alc))
    alc_val[obs_alc] <- d$alc_re[obs_alc]

    out_k <- data.frame(
      idepic_bio = d$idepic_bio,
      bmi_c      = as.numeric(comp$bmi_c),
      alc_re     = as.numeric(alc_val),
      smoke_stat = factor(as.character(comp$smoke_stat), levels = c("Never", "Former", "Smoker")),
      pa_index   = factor(as.character(comp$pa_index),   levels = c("Inactive", "Moderately inactive", "Moderately active", "Active")),
      l_school   = factor(as.character(comp$l_school),   levels = c("None/Primary", "Secondary", "Technical/professional", "Longer education")),
      stringsAsFactors = FALSE
    )
    stopifnot(!anyNA(out_k))

    # verify observed values remain unchanged
    for (v in imp_vars) {
      obs <- !is.na(d[[v]])
      if (is.numeric(d[[v]])) {
        stopifnot(max(abs(out_k[[v]][obs] - d[[v]][obs])) < 1e-12)
      } else {
        stopifnot(all(as.character(out_k[[v]][obs]) == as.character(d[[v]][obs])))
      }
    }
    imputations[[k]] <- out_k
  }
}

# ==============================================================================
# Stage 3: diagnostics and output export
# Summarize observed versus imputed distributions, compute chain convergence
# diagnostics, and write output files.
# ==============================================================================

# Step 3A: summarize observed and imputed distributions
summ_rows <- lapply(imp_vars, function(v) {
  n_miss <- unname(miss[v])
  pct_miss <- round(100 * n_miss / nrow(d), 2)
  if (is.numeric(d[[v]])) {
    obs_stat <- sprintf("mean=%.2f (SD=%.2f)", mean(d[[v]], na.rm = TRUE), stats::sd(d[[v]], na.rm = TRUE))
    if (n_miss > 0) {
      imp_vals <- unlist(lapply(imputations, function(df_k) df_k[[v]][is.na(d[[v]])]))
      imp_stat <- sprintf("mean=%.2f (SD=%.2f)", mean(imp_vals), stats::sd(imp_vals))
    } else {
      imp_stat <- "none_imputed"
    }
  } else {
    tb_obs <- sort(table(d[[v]]), decreasing = TRUE)
    obs_stat <- sprintf("mode=%s (%.1f%%)", names(tb_obs)[1], 100 * tb_obs[1] / sum(tb_obs))
    if (n_miss > 0) {
      imp_vals <- unlist(lapply(imputations, function(df_k) as.character(df_k[[v]][is.na(d[[v]])])))
      tb_imp <- sort(table(imp_vals), decreasing = TRUE)
      imp_stat <- sprintf("mode=%s (%.1f%%)", names(tb_imp)[1], 100 * tb_imp[1] / sum(tb_imp))
    } else {
      imp_stat <- "none_imputed"
    }
  }
  data.frame(
    variable     = v,
    n            = nrow(d),
    missing      = n_miss,
    pct_missing  = pct_miss,
    m            = M_IMP,
    ntree        = NTREE,
    maxit        = MAXIT,
    observed_summary = obs_stat,
    imputed_summary  = imp_stat,
    stringsAsFactors = FALSE
  )
})
summ <- do.call(rbind, summ_rows)

# Step 3B: compute chain convergence diagnostics
conv_df <- NULL
if (!is.null(imp_fit) && !is.null(imp_fit$chainMean)) {
  cm <- imp_fit$chainMean
  cv <- imp_fit$chainVar
  it_use <- seq.int(max(1L, floor(MAXIT / 2L) + 1L), MAXIT)
  conv_rows <- lapply(names(meth)[meth != ""], function(vn) {
    m_mat <- cm[vn, it_use, , drop = TRUE]  # n_it x m
    v_mat <- cv[vn, it_use, , drop = TRUE]
    if (!is.matrix(m_mat)) m_mat <- matrix(m_mat, nrow = length(it_use))
    if (!is.matrix(v_mat)) v_mat <- matrix(v_mat, nrow = length(it_use))
    # Gelman-Rubin R-hat across parallel MICE chains over the second half of iterations
    n_it <- nrow(m_mat)
    chain_means <- colMeans(m_mat, na.rm = TRUE)
    chain_vars  <- apply(m_mat, 2L, stats::var, na.rm = TRUE)
    W <- mean(chain_vars, na.rm = TRUE)
    B <- n_it * stats::var(chain_means, na.rm = TRUE)
    var_plus <- ((n_it - 1) / n_it) * W + B / n_it
    rhat <- if (is.finite(W) && W > 0 && is.finite(var_plus)) sqrt(var_plus / W) else 1.0
    data.frame(
      variable          = vn,
      n_missing         = sum(is.na(x[[vn]])),
      stationary_iters  = paste0(min(it_use), "-", max(it_use)),
      mean_across_chains = round(mean(m_mat, na.rm = TRUE), 4),
      sd_chain_means    = round(stats::sd(chain_means, na.rm = TRUE), 4),
      mean_chain_sd     = if (any(is.finite(v_mat))) round(sqrt(mean(v_mat, na.rm = TRUE)), 4) else NA_real_,
      rhat_chain_mean   = round(rhat, 4),
      n_logged_events   = if (is.null(imp_fit$loggedEvents)) 0L else nrow(imp_fit$loggedEvents),
      stringsAsFactors  = FALSE
    )
  })
  conv_df <- do.call(rbind, conv_rows)
  utils::write.csv(conv_df, OUT_CONV, row.names = FALSE)
}

# Step 3C: bundle metadata and write outputs
mids_bundle <- list(
  imputations    = imputations,
  m              = M_IMP,
  maxit          = MAXIT,
  ntree          = NTREE,
  method         = "mice-rf (Match var: FCS)",
  rf_package     = "ranger",
  seed           = SEED,
  geo_predictor  = geo_label,
  used_followup  = use_fu,
  predictors     = pred_only,
  imputed_vars   = imp_vars,
  missing_counts = miss[imp_vars],
  summary        = summ,
  convergence    = conv_df,
  chain_mean     = if (!is.null(imp_fit)) imp_fit$chainMean else NULL,
  chain_var      = if (!is.null(imp_fit)) imp_fit$chainVar  else NULL,
  logged_events  = if (!is.null(imp_fit)) imp_fit$loggedEvents else NULL,
  mice_version   = as.character(utils::packageVersion("mice")),
  ranger_version = as.character(utils::packageVersion("ranger")),
  generated_at   = format(Sys.time(), "%Y-%m-%d %H:%M:%S")
)

saveRDS(mids_bundle, OUT_MIDS)
utils::write.table(imputations[[1]], OUT_IMP,  sep = "\t", quote = FALSE, row.names = FALSE)
utils::write.table(summ,             OUT_SUMM, sep = "\t", quote = FALSE, row.names = FALSE)

cat(sprintf("Written: %s (m = %d completed datasets)\n", OUT_MIDS, M_IMP))
cat(sprintf("Written: %s (imputation #1 for descriptive Table 1 / inspection)\n", OUT_IMP))
cat(sprintf("Written: %s\n", OUT_SUMM))
if (!is.null(conv_df)) {
  cat(sprintf("Written: %s\n", OUT_CONV))
  cat("\nMICE-RF chain convergence diagnostics:\n")
  print(conv_df, row.names = FALSE)
}
cat("\nImputation summary:\n")
print(summ, row.names = FALSE)
cat(sprintf("mice %s / ranger %s; %d participants\n",
            mids_bundle$mice_version, mids_bundle$ranger_version, nrow(d)))
cat("\n# END #\n")
