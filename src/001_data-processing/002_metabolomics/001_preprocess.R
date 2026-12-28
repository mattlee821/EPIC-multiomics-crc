# src/001_data-processing/002_metabolomics/001_preprocess.R
#
# Purpose:
#   Preprocess LC-MS metabolomics features for one polarity mode and ICC
#   threshold: run missingness audits and filtering, test pre-imputation
#   presence/absence associations, remove batch-stratified PCA-LOF sample
#   outliers, impute via hybrid RF-LCMD and sQC LCMD, normalize with
#   cross-validated SERRF, filter by post-normalization log-scale ICC, and
#   standardize feature matrices.
#
# Run:
#   Interactive: MODE=neg ICC_THRESHOLD=0.50 Rscript src/001_data-processing/002_metabolomics/001_preprocess.R
#   SLURM:       sbatch src/001_data-processing/002_metabolomics/001_preprocess.sh
#
# Input:
#   analysis/001_data-processing/002_metabolomics/<pos|neg>-icc<50|75>/cohort.rds
#   analysis/001_data-processing/001_multiomics-overlap/covariates-imputed-mids.rds
#
# Output:
#   analysis/001_data-processing/002_metabolomics/<pos|neg>-icc<50|75>/final.rds
#   analysis/001_data-processing/002_metabolomics/<pos|neg>-icc<50|75>/presence-absence.csv
#   analysis/001_data-processing/002_metabolomics/<pos|neg>-icc<50|75>/intermediate/*.rds
#   analysis/001_data-processing/002_metabolomics/<pos|neg>-icc<50|75>/intermediate/*.csv

rm(list = ls())
set.seed(821)

source("src/000_source.R")
source("src/000_functions.R")

# ==============================================================================
# Stage 1: setup and helper functions
# Parse runtime configuration, create output directories, and define metric,
# isotope-pair, and standardization helpers.
# ==============================================================================

# Step 1A: configure parameters and output directories
MODE          <- tolower(Sys.getenv("MODE", unset = "pos"))
ICC_THRESHOLD <- as.numeric(Sys.getenv("ICC_THRESHOLD", unset = "0.50"))
stopifnot(MODE %in% c("pos", "neg"))
stopifnot(is.finite(ICC_THRESHOLD), ICC_THRESHOLD >= 0, ICC_THRESHOLD < 1)

MISSING_PCT_FEATURE <- 0.50
MISSING_PCT_SAMPLE  <- 0.50
QC_MAX_MISSING      <- as.numeric(Sys.getenv("QC_MAX_MISSING", unset = "0.30"))
OOBE_THRESHOLD      <- as.numeric(Sys.getenv("OOBE_THRESHOLD", unset = "0.50"))
RF_NTREE            <- suppressWarnings(as.integer(Sys.getenv("RF_NTREE",   unset = "100")))
RF_MAXITER          <- suppressWarnings(as.integer(Sys.getenv("RF_MAXITER", unset = "10")))
if (is.na(RF_NTREE)   || RF_NTREE   < 5L) RF_NTREE   <- 100L
if (is.na(RF_MAXITER) || RF_MAXITER < 1L) RF_MAXITER <- 10L
SERRF_CV_FOLDS      <- suppressWarnings(as.integer(Sys.getenv("SERRF_CV_FOLDS", unset = "5")))
if (is.na(SERRF_CV_FOLDS) || SERRF_CV_FOLDS < 2L) SERRF_CV_FOLDS <- 5L

N_THREADS <- suppressWarnings(as.integer(Sys.getenv("N_THREADS", unset = Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))))
if (is.na(N_THREADS) || N_THREADS < 1L) N_THREADS <- 1L
REUSE_PRE_ICC_DIR <- Sys.getenv("REUSE_PRE_ICC_DIR", unset = "")

DATASET_NAME <- get_dataset_name(MODE, "main", ICC_THRESHOLD)
cat(sprintf("MODE=%s | ICC_THRESHOLD=%.2f | N_THREADS=%d | SERRF_CV_FOLDS=%d -> DATASET_NAME='%s'\n",
            MODE, ICC_THRESHOLD, N_THREADS, SERRF_CV_FOLDS, DATASET_NAME))

OUT_DIR          <- file.path("analysis/001_data-processing/002_metabolomics", DATASET_NAME)
INTERMEDIATE_DIR <- file.path(OUT_DIR, "intermediate")
dir.create(INTERMEDIATE_DIR, recursive = TRUE, showWarnings = FALSE)

# Step 1B: define metric, isotope-pair, and standardization helpers
# exact log-scale multiplicative RSD (%): sqrt(exp(Var(log_x)) - 1) * 100
rsd_from_log <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 3L) return(NA_real_)
  v <- stats::var(x)
  if (!is.finite(v) || v < 0) return(NA_real_)
  sqrt(max(0, exp(v) - 1)) * 100
}

parse_mz_rt_safe <- function(ids) {
  stripped <- sub(":[0-9]+$", "", ids)
  mz <- suppressWarnings(as.numeric(sub("@.*$", "", stripped)))
  rt <- suppressWarnings(as.numeric(sub("^.*@", "", stripped)))
  data.frame(feature = ids, mz = mz, rt = rt, stringsAsFactors = FALSE)
}

# candidate 13C isotope pairs: Delta m/z in [1.000, 1.007], |Delta RT| < 0.02 min
find_c13_isotope_pairs <- function(feature_ids, mz_low = 1.000, mz_high = 1.007, rt_tol = 0.02) {
  info <- parse_mz_rt_safe(feature_ids)
  ok <- is.finite(info$mz) & is.finite(info$rt)
  info <- info[ok, , drop = FALSE]
  if (nrow(info) < 2L) return(data.frame(f1 = character(0), f2 = character(0), stringsAsFactors = FALSE))
  ord <- order(info$rt)
  info <- info[ord, , drop = FALSE]
  n <- nrow(info)
  f1 <- character(0); f2 <- character(0)
  for (i in seq_len(n - 1L)) {
    j <- i + 1L
    while (j <= n && (info$rt[j] - info$rt[i]) < rt_tol) {
      dmz <- abs(info$mz[j] - info$mz[i])
      if (dmz >= mz_low && dmz <= mz_high) {
        if (info$mz[i] < info$mz[j]) {
          f1 <- c(f1, info$feature[i]); f2 <- c(f2, info$feature[j])
        } else {
          f1 <- c(f1, info$feature[j]); f2 <- c(f2, info$feature[i])
        }
      }
      j <- j + 1L
    }
  }
  data.frame(f1 = f1, f2 = f2, stringsAsFactors = FALSE)
}

invrank_standardize <- function(mat) {
  out <- as.data.frame(lapply(mat, function(x) {
    ok <- is.finite(x)
    res <- rep(NA_real_, length(x))
    n_ok <- sum(ok)
    if (n_ok >= 2L) {
      r <- rank(x[ok], ties.method = "average")
      z <- stats::qnorm((r - 0.5) / n_ok)
      s <- stats::sd(z)
      res[ok] <- if (is.na(s) || s == 0) rep(0, n_ok) else as.numeric((z - mean(z)) / s)
    } else if (n_ok == 1L) {
      res[ok] <- 0
    }
    res
  }), check.names = FALSE, stringsAsFactors = FALSE)
  rownames(out) <- rownames(mat)
  out
}

centre_scale_df <- function(mat) {
  out <- as.data.frame(lapply(mat, function(x) {
    s <- stats::sd(x, na.rm = TRUE)
    if (is.na(s) || s == 0) rep(0, length(x)) else as.numeric((x - mean(x, na.rm = TRUE)) / s)
  }), check.names = FALSE, stringsAsFactors = FALSE)
  rownames(out) <- rownames(mat)
  out
}

# ==============================================================================
# Stage 2: missingness filtering and presence-absence testing
# Load cohort data (or reuse pre-ICC intermediates from the same mode), run
# missingness audits, apply iterative missingness and sQC detection filters,
# and test pre-imputation presence/absence against case status.
# ==============================================================================

preprocess_dataset <- function() {
  cat(sprintf("\n==================== DATASET: %s ====================\n", DATASET_NAME))

  # Step 2A: optional reuse of pre-ICC intermediates from another ICC arm of the same mode
  if (nzchar(REUSE_PRE_ICC_DIR) && dir.exists(REUSE_PRE_ICC_DIR)) {
    ref_final <- readRDS(file.path(REUSE_PRE_ICC_DIR, "final.rds"))
    stopifnot(identical(toupper(ref_final$mode), toupper(MODE)))
    cat(sprintf("  [REUSE_PRE_ICC_DIR] Copying identical pre-ICC artifacts from %s and applying ICC >= %.2f...\n",
                REUSE_PRE_ICC_DIR, ICC_THRESHOLD))
    ref_int <- file.path(REUSE_PRE_ICC_DIR, "intermediate")
    for (fn in c("raw.rds", "differential-missingness-audit.csv", "batch-split-peak-audit.csv",
                 "post-serrf.rds", "serrf-info.rds", "imputation-info.rds", "icc-values.rds",
                 "outliers-removed.rds", "outlier-plots.rds")) {
      src_p <- file.path(ref_int, fn)
      if (file.exists(src_p)) file.copy(src_p, file.path(INTERMEDIATE_DIR, fn), overwrite = TRUE)
    }
    study_postnorm_df <- readRDS(file.path(INTERMEDIATE_DIR, "post-serrf.rds"))
    icc_vals          <- readRDS(file.path(INTERMEDIATE_DIR, "icc-values.rds"))
    filt_feats        <- names(icc_vals)
    icc_pass_feats    <- names(icc_vals)[!is.na(icc_vals) & icc_vals >= ICC_THRESHOLD]
    cat(sprintf("  Features passing post-norm log-ICC >= %.2f: %d / %d\n",
                ICC_THRESHOLD, length(icc_pass_feats), length(filt_feats)))
    saveRDS(icc_pass_feats, file.path(INTERMEDIATE_DIR, "icc-pass-feats.rds"))

    sample_out    <- ref_final$sample
    keep_ids      <- intersect(rownames(study_postnorm_df), as.character(sample_out$idepic_bio))
    sample_out    <- sample_out[match(keep_ids, as.character(sample_out$idepic_bio)), , drop = FALSE]
    rownames(sample_out) <- NULL
    study_log_icc <- study_postnorm_df[keep_ids, icc_pass_feats, drop = FALSE]
    stopifnot(identical(as.character(sample_out$idepic_bio), rownames(study_log_icc)))

    post_norm_log_df <- data.frame(idepic_bio = rownames(study_log_icc), study_log_icc,
                                   check.names = FALSE, stringsAsFactors = FALSE)
    rownames(post_norm_log_df) <- NULL
    saveRDS(post_norm_log_df, file.path(INTERMEDIATE_DIR, "post-norm-log.rds"))
    saveRDS(post_norm_log_df, file.path(INTERMEDIATE_DIR, "post-iccqc.rds"))

    df_out     <- invrank_standardize(study_log_icc)
    df_log_std <- centre_scale_df(study_log_icc)
    stopifnot(identical(rownames(df_out), as.character(sample_out$idepic_bio)))
    stopifnot(max(abs(vapply(df_out, mean, numeric(1)))) < 1e-10)
    stopifnot(max(abs(vapply(df_out, stats::sd, numeric(1)) - 1)) < 1e-10)
    saveRDS(df_out,     file.path(INTERMEDIATE_DIR, "final-invrank.rds"))
    saveRDS(df_log_std, file.path(INTERMEDIATE_DIR, "final-log-std.rds"))
    cat(sprintf("  Final post-preprocessing feature matrix: %d subjects (%d matched sets) x %d features.\n",
                nrow(df_out), dplyr::n_distinct(sample_out$match_caseset), ncol(df_out)))

    return(list(
      df = df_out, df_log_std = df_log_std, sample = sample_out,
      dataset_version = Sys.getenv("DATASET_VERSION"), mode = toupper(MODE),
      overlap_status = "main", dataset_name = DATASET_NAME,
      n_features_raw = ref_final$n_features_raw,
      n_features_post_miss = length(filt_feats),
      n_features_iccqc = length(icc_pass_feats),
      icc_threshold = ICC_THRESHOLD, icc_scale = ref_final$icc_scale,
      n_outliers_removed = ref_final$n_outliers_removed,
      outlier_ids = ref_final$outlier_ids,
      serrf_adopted = ref_final$serrf_adopted,
      presence_absence = ref_final$presence_absence,
      missing_pct_feature = MISSING_PCT_FEATURE, missing_pct_sample = MISSING_PCT_SAMPLE,
      imputation_method = ref_final$imputation_method
    ))
  }

  # Step 2B: load cohort data and run missingness audits
  cohort       <- readRDS(file.path(OUT_DIR, "cohort.rds"))
  sample_df    <- cohort$sample
  feat_df      <- cohort$features
  sqc_df       <- cohort$sqc
  feature_cols <- cohort$feature_cols
  n_features_raw <- length(feature_cols)

  sample_df$idepic_bio <- as.character(sample_df$idepic_bio)
  feat_df$idepic_bio   <- as.character(feat_df$idepic_bio)
  sqc_df$idepic_bio    <- paste0("QCPOOL_", seq_len(nrow(sqc_df)))

  if (!("batch" %in% colnames(feat_df))) feat_df$batch <- "B1"
  if (!("batch" %in% colnames(sqc_df)))  sqc_df$batch  <- "B1"
  feat_df$batch <- as.character(feat_df$batch)
  sqc_df$batch  <- as.character(sqc_df$batch)

  for (f in feature_cols) {
    feat_df[[f]] <- suppressWarnings(as.numeric(feat_df[[f]]))
    sqc_df[[f]]  <- suppressWarnings(as.numeric(sqc_df[[f]]))
  }

  saveRDS(feat_df[, c("idepic_bio", feature_cols), drop = FALSE],
          file.path(INTERMEDIATE_DIR, "raw.rds"))

  cat("\n-- Step 1: Missingness audits & iterative 50%/50% filter (filter_by_missingness) --\n")
  cc_vec <- sample_df$cncr_caco_clrt[match(feat_df$idepic_bio, sample_df$idepic_bio)]
  miss_overall <- colMeans(is.na(feat_df[, feature_cols, drop = FALSE]))
  miss_case    <- colMeans(is.na(feat_df[cc_vec == 1, feature_cols, drop = FALSE]))
  miss_ctrl    <- colMeans(is.na(feat_df[cc_vec == 0, feature_cols, drop = FALSE]))

  diff_miss_p <- vapply(feature_cols, function(f) {
    is_m <- is.na(feat_df[[f]])
    if (all(is_m) || !any(is_m)) return(NA_real_)
    tb <- table(factor(is_m, levels = c(FALSE, TRUE)), factor(cc_vec, levels = c(0, 1)))
    tryCatch(stats::fisher.test(tb)$p.value, error = function(e) NA_real_)
  }, numeric(1))
  diff_miss_audit <- data.frame(
    feature         = feature_cols,
    pct_miss_all    = round(100 * miss_overall, 2),
    pct_miss_case   = round(100 * miss_case, 2),
    pct_miss_ctrl   = round(100 * miss_ctrl, 2),
    fisher_pval     = diff_miss_p,
    flag_p_lt_0025  = !is.na(diff_miss_p) & diff_miss_p < 0.025,
    stringsAsFactors = FALSE
  )
  utils::write.csv(diff_miss_audit,
                   file.path(INTERMEDIATE_DIR, "differential-missingness-audit.csv"),
                   row.names = FALSE)
  cat(sprintf("  Differential missingness audit (Fisher P < 0.025): %d / %d raw features flagged.\n",
              sum(diff_miss_audit$flag_p_lt_0025), nrow(diff_miss_audit)))

  # flag batch-split peaks (>90% missing in one batch and <20% in another, n >= 5)
  batch_counts <- table(feat_df$batch)
  eval_batches <- names(batch_counts)[batch_counts >= 5L]
  if (length(eval_batches) >= 2L) {
    b_miss_mat <- sapply(eval_batches, function(b) {
      colMeans(is.na(feat_df[feat_df$batch == b, feature_cols, drop = FALSE]))
    })
    max_b_miss <- apply(b_miss_mat, 1, max)
    min_b_miss <- apply(b_miss_mat, 1, min)
    batch_split_audit <- data.frame(
      feature       = feature_cols,
      min_batch_miss = round(100 * min_b_miss, 2),
      max_batch_miss = round(100 * max_b_miss, 2),
      flag_batch_split = (max_b_miss > 0.90) & (min_b_miss < 0.20),
      stringsAsFactors = FALSE
    )
  } else {
    batch_split_audit <- data.frame(
      feature = feature_cols, min_batch_miss = NA_real_, max_batch_miss = NA_real_,
      flag_batch_split = FALSE, stringsAsFactors = FALSE
    )
  }
  utils::write.csv(batch_split_audit,
                   file.path(INTERMEDIATE_DIR, "batch-split-peak-audit.csv"),
                   row.names = FALSE)
  cat(sprintf("  Batch-split peak audit (>90%% missing in >=1 batch & <20%% in another): %d / %d raw features flagged.\n",
              sum(batch_split_audit$flag_batch_split), nrow(batch_split_audit)))

  # Step 2C: apply iterative missingness and pooled sQC detection filters
  feat_ro <- if ("run_order" %in% names(feat_df)) suppressWarnings(as.numeric(feat_df$run_order)) else seq_len(nrow(feat_df))
  sqc_ro  <- if ("run_order" %in% names(sqc_df))  suppressWarnings(as.numeric(sqc_df$run_order))  else seq_len(nrow(sqc_df))
  comb_raw <- dplyr::bind_rows(
    data.frame(idepic_bio = feat_df$idepic_bio, batch = as.character(feat_df$batch), run_order = feat_ro, is_qc = FALSE,
               feat_df[, feature_cols, drop = FALSE], check.names = FALSE, stringsAsFactors = FALSE),
    data.frame(idepic_bio = sqc_df$idepic_bio, batch = as.character(sqc_df$batch), run_order = sqc_ro, is_qc = TRUE,
               sqc_df[, feature_cols, drop = FALSE], check.names = FALSE, stringsAsFactors = FALSE)
  )
  rownames(comb_raw) <- comb_raw$idepic_bio

  comb_filt <- OmicsProcessing::filter_by_missingness(
    df           = comb_raw,
    row_thresh   = MISSING_PCT_SAMPLE,
    col_thresh   = MISSING_PCT_FEATURE,
    target_cols  = feature_cols,
    is_qc        = comb_raw$is_qc,
    filter_order = "iterative"
  )
  filt_feats <- intersect(feature_cols, colnames(comb_filt))
  n_study_before <- sum(!comb_raw$is_qc)
  n_study_after  <- sum(!comb_filt$is_qc)
  cat(sprintf("  filter_by_missingness (50%%/50%% iterative): %d -> %d features | %d -> %d study samples | %d sQC retained.\n",
              length(feature_cols), length(filt_feats), n_study_before, n_study_after, sum(comb_filt$is_qc)))

  # enforce pooled sQC detection filter (>= 70% sQC detection)
  qc_miss_rate <- colMeans(is.na(comb_filt[comb_filt$is_qc, filt_feats, drop = FALSE]))
  keep_qc_det  <- is.finite(qc_miss_rate) & qc_miss_rate <= QC_MAX_MISSING
  cat(sprintf("  Pooled sQC detection filter (<= %.0f%% missing in sQCs): %d -> %d features (dropped %d; %d were 100%% NA in sQCs).\n",
              100 * QC_MAX_MISSING, length(filt_feats), sum(keep_qc_det), sum(!keep_qc_det), sum(qc_miss_rate == 1)))
  filt_feats <- filt_feats[keep_qc_det]
  comb_filt  <- comb_filt[, c("idepic_bio", "batch", "run_order", "is_qc", filt_feats), drop = FALSE]

  study_ids_s1 <- comb_filt$idepic_bio[!comb_filt$is_qc]
  samp_s1 <- apply_exclusion_rule7(
    sample_df[sample_df$idepic_bio %in% study_ids_s1, , drop = FALSE],
    id_col = "idepic_bio", set_col = "match_caseset", outcome_col = "cncr_caco_clrt",
    label = paste0(DATASET_NAME, " post-missingness")
  )
  comb_filt <- comb_filt[comb_filt$is_qc | comb_filt$idepic_bio %in% samp_s1$idepic_bio, , drop = FALSE]
  rownames(comb_filt) <- comb_filt$idepic_bio

  # snapshot pre-imputation missingness for presence/absence testing
  feat_preimp_raw <- comb_filt[!comb_filt$is_qc, c("idepic_bio", filt_feats), drop = FALSE]

  # Step 2D: test pre-imputation presence/absence against case status
  cat("\n-- Step 1b: Presence/absence vs. case-status association (Adjusted Model 2, MICE-RF Rubin-pooled) --\n")
  pa_meta_base <- samp_s1 |>
    dplyr::filter(idepic_bio %in% feat_preimp_raw$idepic_bio) |>
    dplyr::select(idepic_bio, cncr_caco_clrt, match_caseset, age_recr) |>
    epic_complete_sets()

  pa_imp_list <- epic_load_imputed_covariate_list(pa_meta_base, id_col = "idepic_bio")
  pa_feat_aligned <- feat_preimp_raw[match(pa_meta_base$idepic_bio, feat_preimp_raw$idepic_bio), filt_feats, drop = FALSE]
  pa_ind_mat <- !is.na(as.matrix(pa_feat_aligned))
  storage.mode(pa_ind_mat) <- "integer"

  testable_feats <- filt_feats[colSums(pa_ind_mat) > 0L & colSums(pa_ind_mat) < nrow(pa_ind_mat)]
  cat(sprintf("  %d / %d post-missingness features have missingness variation (tested across m = %d imputations, %d threads).\n",
              length(testable_feats), length(filt_feats), length(pa_imp_list), N_THREADS))

  if (length(testable_feats) == 0L) {
    pa_results <- data.frame(
      feature = character(0), coef = numeric(0), se = numeric(0),
      pval = numeric(0), qval = numeric(0), fmi = numeric(0), stringsAsFactors = FALSE
    )
  } else {
    pa_worker <- function(f) {
      pa_vec <- pa_ind_mat[, f]
      d_list_f <- lapply(pa_imp_list, function(d_k) {
        d_k$.pa <- pa_vec
        d_k
      })
      fit <- clogit_fit_mi(
        cncr_caco_clrt ~ .pa + age_recr + bmi_c + alc_re + smoke_stat + pa_index + l_school + strata(match_caseset),
        data_list = d_list_f,
        term      = ".pa",
        method    = "exact"
      )
      data.frame(
        feature = f, coef = fit$beta, se = fit$se,
        pval = fit$pval, fmi = fit$fmi, stringsAsFactors = FALSE
      )
    }
    pa_rows <- if (N_THREADS > 1L && .Platform$OS.type == "unix") {
      parallel::mclapply(testable_feats, pa_worker, mc.cores = min(N_THREADS, length(testable_feats)))
    } else {
      lapply(testable_feats, pa_worker)
    }
    pa_results <- do.call(rbind, pa_rows)
    pa_results$qval <- stats::p.adjust(pa_results$pval, method = "BH")
    cat(sprintf("  Presence/absence clogit (Model 2): %d tested, %d significant at BH q < 0.05.\n",
                nrow(pa_results), sum(pa_results$qval < 0.05, na.rm = TRUE)))
  }

  # ==============================================================================
  # Stage 3: log transformation, outlier removal, and imputation
  # Transform intensities to log1p scale, remove batch-stratified PCA-LOF sample
  # outliers, and impute missing values with hybrid RF-LCMD and sQC LCMD.
  # ==============================================================================

  # Step 3A: apply log1p transformation and batch-stratified PCA-LOF outlier removal
  cat("\n-- Step 2: log1p() transformation & pre-InvRank batch-stratified outlier removal --\n")
  comb_log <- comb_filt
  for (f in filt_feats) {
    vals <- comb_log[[f]]
    if (any(!is.na(vals) & vals < 0)) {
      stop("Negative raw LC-MS intensities encountered in feature: ", f)
    }
    comb_log[[f]] <- log1p(vals)
  }

  # temporarily median-impute NAs on log scale when OmicsProcessing lacks impute_method = "median"
  ro_formals <- formals(OmicsProcessing::remove_outliers)
  supports_median <- FALSE
  if ("impute_method" %in% names(ro_formals)) {
    imp_choices <- tryCatch(as.character(eval(ro_formals$impute_method)), error = function(e) character(0))
    supports_median <- "median" %in% imp_choices
  }

  na_mask_orig <- is.na(comb_log[, filt_feats, drop = FALSE])
  comb_for_ro  <- comb_log
  if (!supports_median) {
    for (f in filt_feats) {
      v <- comb_for_ro[[f]]
      if (anyNA(v)) {
        med_v <- stats::median(v[!comb_for_ro$is_qc], na.rm = TRUE)
        if (!is.finite(med_v)) med_v <- stats::median(v, na.rm = TRUE)
        if (!is.finite(med_v)) med_v <- 0
        v[is.na(v)] <- med_v
        comb_for_ro[[f]] <- v
      }
    }
  }

  # fall back to unstratified PCA-LOF on older OmicsProcessing versions without dynamic seq_k guards
  study_batch_tab <- table(comb_for_ro$batch[!comb_for_ro$is_qc])
  cat("  Study samples per batch before outlier removal:\n")
  print(study_batch_tab)
  has_scale_pca <- "scale_pca" %in% names(ro_formals)
  use_ro_strata <- if (has_scale_pca) {
    "batch"
  } else if (any(study_batch_tab >= 5L & study_batch_tab <= 31L)) {
    cat("  NOTE: legacy OmicsProcessing without dynamic LOF seq_k guard detected; using strata = NULL.\n")
    NULL
  } else {
    "batch"
  }

  ro_args <- list(
    df                     = comb_for_ro,
    target_cols            = filt_feats,
    is_qc                  = comb_for_ro$is_qc,
    method                 = "pca-lof-overall",
    impute_method          = if (supports_median) "median" else NULL,
    restore_missing_values = supports_median,
    return_ggplots         = TRUE,
    strata                 = use_ro_strata
  )
  if (has_scale_pca) ro_args$scale_pca <- TRUE

  ro_res <- do.call(OmicsProcessing::remove_outliers, ro_args)
  comb_clean <- ro_res$df_filtered
  outlier_ids <- ro_res$excluded_ids
  cat(sprintf("  Pre-InvRank PCA-LOF outliers removed: %d (%s)\n",
              length(outlier_ids),
              if (length(outlier_ids) > 0) paste(outlier_ids, collapse = ", ") else "none"))

  # restore original NA mask if temporary median imputation was applied
  if (!supports_median) {
    keep_rows <- rownames(comb_clean)
    orig_idx  <- match(keep_rows, rownames(comb_log))
    for (j in seq_along(filt_feats)) {
      f <- filt_feats[j]
      comb_clean[[f]][na_mask_orig[orig_idx, j]] <- NA_real_
    }
  }
  saveRDS(ro_res$plot_samples_outlier, file.path(INTERMEDIATE_DIR, "outlier-pca-lof-plots.rds"))

  study_ids_s2 <- comb_clean$idepic_bio[!comb_clean$is_qc]
  samp_s2 <- apply_exclusion_rule7(
    samp_s1[samp_s1$idepic_bio %in% study_ids_s2, , drop = FALSE],
    id_col = "idepic_bio", set_col = "match_caseset", outcome_col = "cncr_caco_clrt",
    label = paste0(DATASET_NAME, " post-outliers")
  )
  comb_clean <- comb_clean[comb_clean$is_qc | comb_clean$idepic_bio %in% samp_s2$idepic_bio, , drop = FALSE]
  rownames(comb_clean) <- comb_clean$idepic_bio

  # drop any feature that became sparse or zero-variance after outlier removal
  study_rows_s2 <- !comb_clean$is_qc
  valid_s2 <- vapply(filt_feats, function(f) {
    v <- comb_clean[[f]][study_rows_s2]
    sum(is.finite(v)) >= 5L && stats::sd(v, na.rm = TRUE) > 0
  }, logical(1))
  if (any(!valid_s2)) {
    cat(sprintf("  Dropping %d features with <5 finite or zero-variance study values post-outlier removal.\n",
                sum(!valid_s2)))
    filt_feats <- filt_feats[valid_s2]
    comb_clean <- comb_clean[, c("idepic_bio", "batch", "run_order", "is_qc", filt_feats), drop = FALSE]
  }

  # Step 3B: run hybrid RF-LCMD imputation for study samples and LCMD for sQCs
  cat(sprintf("\n-- Step 3: Hybrid RF-LCMD imputation (NRMSE oobe_threshold = %.2f, n_cores = %d) --\n",
              OOBE_THRESHOLD, N_THREADS))
  study_miss_by_feat <- colSums(is.na(comb_clean[!comb_clean$is_qc, filt_feats, drop = FALSE]))
  n_na_study <- sum(study_miss_by_feat)
  n_na_qc    <- sum(is.na(comb_clean[comb_clean$is_qc,  filt_feats, drop = FALSE]))
  n_feats_with_na <- sum(study_miss_by_feat > 0L)
  cat(sprintf("  Missing cells before imputation: study = %d (across %d/%d features) | sQC = %d\n",
              n_na_study, n_feats_with_na, length(filt_feats), n_na_qc))

  if (n_na_study > 0L) {
    imp_res <- OmicsProcessing::hybrid_imputation(
      df             = comb_clean,
      target_cols    = filt_feats,
      is_qc          = comb_clean$is_qc,
      method         = "RF-LCMD",
      oobe_threshold = OOBE_THRESHOLD,
      control_RF     = list(
        ntree       = RF_NTREE,
        maxiter     = RF_MAXITER,
        n_cores     = N_THREADS,
        parallelize = if (N_THREADS > 1L) "variables" else "no",
        verbose     = FALSE
      ),
      control_LCMD   = list(log_transform = "never")
    )
    comb_imp <- imp_res$hybrid_rf_lcmd
    oob_vec  <- imp_res$oob
    has_na_f <- study_miss_by_feat > 0L
    n_rf_sel   <- sum(has_na_f & !is.na(oob_vec) & oob_vec < OOBE_THRESHOLD)
    n_lcmd_sel <- sum(has_na_f & (is.na(oob_vec) | oob_vec >= OOBE_THRESHOLD))
    cat(sprintf("  Hybrid imputation (missingness-bearing features only): RF = %d | LCMD = %d (out of %d with NA; %d complete).\n",
                n_rf_sel, n_lcmd_sel, n_feats_with_na, sum(!has_na_f)))
  } else {
    comb_imp <- comb_clean
    oob_vec  <- setNames(rep(NA_real_, length(filt_feats)), filt_feats)
    n_rf_sel <- 0L; n_lcmd_sel <- 0L
    cat("  0 missing study cells -- skipping hybrid_imputation().\n")
  }

  # impute sQC injections independently on log1p scale; retry finite-variance columns on error
  if (n_na_qc > 0L) {
    qc_sub <- comb_imp[comb_imp$is_qc, filt_feats, drop = FALSE]
    qc_imp <- tryCatch(
      OmicsProcessing::run_lcmd_imputation(
        df           = qc_sub,
        target_cols  = filt_feats,
        control_LCMD = list(log_transform = "never")
      ),
      error = function(e) {
        warning("Batch run_lcmd_imputation() on sQC rows failed (", conditionMessage(e),
                "); retrying isolated QRILC on finite-variance columns only.")
        ok_cols <- filt_feats[vapply(filt_feats, function(f) {
          v <- qc_sub[[f]]
          sum(is.finite(v)) >= 5L && isTRUE(stats::sd(v, na.rm = TRUE) > 0)
        }, logical(1))]
        out <- qc_sub
        if (length(ok_cols) >= 2L) {
          sub_imp <- OmicsProcessing::run_lcmd_imputation(
            df           = qc_sub[, ok_cols, drop = FALSE],
            target_cols  = ok_cols,
            control_LCMD = list(log_transform = "never")
          )
          out[, ok_cols] <- sub_imp[, ok_cols, drop = FALSE]
        }
        out
      }
    )
    comb_imp[comb_imp$is_qc, filt_feats] <- qc_imp[, filt_feats, drop = FALSE]
  }
  valid_post_imp <- vapply(filt_feats, function(f) {
    vs <- comb_imp[[f]][!comb_imp$is_qc]
    vq <- comb_imp[[f]][comb_imp$is_qc]
    !anyNA(vs) && !anyNA(vq) && all(is.finite(vs)) && all(is.finite(vq)) &&
      isTRUE(stats::sd(vs) > 0) && isTRUE(stats::sd(vq) > 0)
  }, logical(1))
  if (any(!valid_post_imp)) {
    cat(sprintf("  Dropping %d features with non-finite or zero-variance study/sQC values post-imputation.\n",
                sum(!valid_post_imp)))
    filt_feats <- filt_feats[valid_post_imp]
    comb_imp   <- comb_imp[, c("idepic_bio", "batch", "run_order", "is_qc", filt_feats), drop = FALSE]
  }
  stopifnot(!anyNA(comb_imp[, filt_feats, drop = FALSE]))
  saveRDS(list(oob = oob_vec, oobe_threshold = OOBE_THRESHOLD, n_rf = n_rf_sel, n_lcmd = n_lcmd_sel,
               n_features_with_na = n_feats_with_na),
          file.path(INTERMEDIATE_DIR, "imputation-info.rds"))

  # ==============================================================================
  # Stage 4: SERRF normalization and cross-validated QC evaluation
  # Fit SERRF drift normalization, evaluate held-out sQC cvRSD, D-ratio,
  # biological-trait R^2, and 13C isotope diagnostics, and adopt if criteria pass.
  # ==============================================================================

  # Step 4A: fit SERRF and run boundary-anchored cross-validated QC evaluation
  cat(sprintf("\n-- Step 4: SERRF normalization + %d-fold held-out QC cvRSD, 13C & bio-variance check --\n",
              SERRF_CV_FOLDS))
  serrf_formals <- names(formals(OmicsProcessing::normalise_SERRF))
  b_study <- table(comb_imp$batch[!comb_imp$is_qc])
  b_qc    <- table(comb_imp$batch[comb_imp$is_qc])
  shared_batches <- union(names(b_study), names(b_qc))
  b_study_cnt <- ifelse(shared_batches %in% names(b_study), as.integer(b_study[shared_batches]), 0L)
  b_qc_cnt    <- ifelse(shared_batches %in% names(b_qc),    as.integer(b_qc[shared_batches]),    0L)
  min_study_b <- min(b_study_cnt)
  min_qc_b    <- min(b_qc_cnt)
  use_strata  <- length(shared_batches) > 1L && min_study_b >= 5L && min_qc_b >= 8L
  strata_arg  <- if (use_strata) "batch" else NULL
  has_scale_mode <- "scale_mode" %in% serrf_formals
  cat(sprintf("  SERRF strata_col = %s (min study/batch = %d, min sQC/batch = %d) | scale_mode = %s.\n",
              if (is.null(strata_arg)) "NULL (unstratified guard)" else strata_arg,
              min_study_b, min_qc_b,
              if (has_scale_mode) "additive (log1p scale)" else "multiplicative (expm1->log1p fallback)"))

  feat_info_rt <- parse_mz_rt_safe(filt_feats)
  rt_vec <- setNames(feat_info_rt$rt, feat_info_rt$feature)

  run_serrf_call <- function(dat, cols, qc_flag, seed_val = 821L) {
    dat_in <- dat
    if (!has_scale_mode) {
      for (fc in cols) dat_in[[fc]] <- pmax(expm1(dat_in[[fc]]), 1e-6)
    }
    s_args <- list(
      df          = dat_in,
      target_cols = cols,
      is_qc       = qc_flag,
      strata_col  = strata_arg,
      seed        = seed_val
    )
    if (has_scale_mode) s_args$scale_mode <- "additive"
    if ("num_threads" %in% serrf_formals) s_args$num_threads <- N_THREADS
    if ("feature_rt" %in% serrf_formals && "exclude_rt_window" %in% serrf_formals) {
      s_args$feature_rt        <- rt_vec[cols]
      s_args$exclude_rt_window <- 0.10
    }
    res_s <- do.call(OmicsProcessing::normalise_SERRF, s_args)
    if (!has_scale_mode) {
      for (fc in cols) res_s[[fc]] <- log1p(pmax(res_s[[fc]], 0))
    }
    res_s
  }

  serrf_input <- comb_imp[, c("batch", "run_order", "is_qc", filt_feats), drop = FALSE]
  full_serrf <- tryCatch(
    run_serrf_call(serrf_input, filt_feats, serrf_input$is_qc, seed_val = 821L),
    error = function(e) { cat("  SERRF full fit failed:", conditionMessage(e), "\n"); NULL }
  )

  # anchor first and last sQC injections per batch in training during held-out QC CV
  qc_idx <- which(serrf_input$is_qc)
  n_qc   <- length(qc_idx)
  qc_heldout_mat <- matrix(NA_real_, nrow = n_qc, ncol = length(filt_feats),
                           dimnames = list(rownames(comb_imp)[qc_idx], filt_feats))
  cv_ok <- FALSE
  eval_local_idx <- integer(0)
  if (!is.null(full_serrf) && n_qc >= SERRF_CV_FOLDS * 2L) {
    set.seed(821)
    fold_id <- rep(0L, n_qc) # 0L = anchored boundary sQC (always kept in training)
    qc_batches <- serrf_input$batch[qc_idx]
    qc_ro      <- serrf_input$run_order[qc_idx]
    for (b in unique(qc_batches)) {
      bi <- which(qc_batches == b)
      ord_b <- bi[order(qc_ro[bi], bi)]
      if (length(ord_b) >= SERRF_CV_FOLDS + 2L) {
        interior <- ord_b[2:(length(ord_b) - 1L)]
        fold_id[interior] <- sample(rep(seq_len(SERRF_CV_FOLDS), length.out = length(interior)))
      } else if (length(ord_b) >= 3L) {
        interior <- ord_b[2:(length(ord_b) - 1L)]
        fold_id[interior] <- sample(seq_len(SERRF_CV_FOLDS), length(interior), replace = TRUE)
      }
    }
    eval_local_idx <- which(fold_id > 0L)
    cat(sprintf("  Boundary-anchored %d-fold QC CV: %d interior sQCs evaluated, %d batch-boundary sQCs anchored in training.\n",
                SERRF_CV_FOLDS, length(eval_local_idx), sum(fold_id == 0L)))

    fold_failures <- 0L
    for (kf in seq_len(SERRF_CV_FOLDS)) {
      test_local <- which(fold_id == kf)
      if (length(test_local) == 0L) next
      test_rows  <- qc_idx[test_local]
      is_qc_fold <- serrf_input$is_qc
      is_qc_fold[test_rows] <- FALSE  # evaluate held-out interior QCs as unseen targets
      fit_k <- tryCatch(
        run_serrf_call(serrf_input, filt_feats, is_qc_fold, seed_val = 821L + kf),
        error = function(e) {
          cat(sprintf("  SERRF CV fold %d failed: %s\n", kf, conditionMessage(e)))
          NULL
        }
      )
      if (is.null(fit_k)) {
        fold_failures <- fold_failures + 1L
      } else {
        qc_heldout_mat[test_local, ] <- as.matrix(fit_k[test_rows, filt_feats, drop = FALSE])
      }
    }
    qc_heldout_eval <- qc_heldout_mat[eval_local_idx, , drop = FALSE]
    cv_ok <- (fold_failures == 0L) && length(eval_local_idx) >= 10L && all(is.finite(qc_heldout_eval))
  }

  # Step 4B: evaluate cvRSD, D-ratio, biological R^2, and isotope diagnostics
  study_pre_mat <- as.matrix(comb_imp[!comb_imp$is_qc, filt_feats, drop = FALSE])
  qc_pre_mat    <- as.matrix(comb_imp[comb_imp$is_qc,  filt_feats, drop = FALSE])
  qc_pre_eval   <- if (length(eval_local_idx) > 0L) qc_pre_mat[eval_local_idx, , drop = FALSE] else qc_pre_mat

  cv_pre_sqc   <- apply(qc_pre_eval, 2, rsd_from_log)
  sd_qc_pre    <- apply(qc_pre_eval,   2, stats::sd, na.rm = TRUE)
  sd_study_pre <- apply(study_pre_mat, 2, stats::sd, na.rm = TRUE)
  d_ratio_pre  <- sd_qc_pre / sd_study_pre

  iso_pairs <- find_c13_isotope_pairs(filt_feats)
  calc_pair_cor <- function(mat, pairs) {
    if (nrow(pairs) == 0L) return(numeric(0))
    vapply(seq_len(nrow(pairs)), function(i) {
      suppressWarnings(stats::cor(mat[, pairs$f1[i]], mat[, pairs$f2[i]], method = "spearman", use = "complete.obs"))
    }, numeric(1))
  }
  iso_r_pre <- calc_pair_cor(study_pre_mat, iso_pairs)

  ctrl_bio_r2 <- function(mat) {
    ctrl_meta <- samp_s2[samp_s2$cncr_caco_clrt == 0, , drop = FALSE]
    ctrl_ids  <- intersect(rownames(mat), as.character(ctrl_meta$idepic_bio))
    if (length(ctrl_ids) < 30L) return(NA_real_)
    cm <- ctrl_meta[match(ctrl_ids, as.character(ctrl_meta$idepic_bio)), , drop = FALSE]
    cm <- epic_use_imputed_covariates(cm, id_col = "idepic_bio")
    X_c <- mat[ctrl_ids, , drop = FALSE]
    ok <- stats::complete.cases(cm[, c("sex", "bmi_c", "alc_re", "smoke_stat"), drop = FALSE])
    if (sum(ok) < 30L) return(NA_real_)
    design <- stats::model.matrix(~ factor(sex) + bmi_c + log1p(alc_re) + factor(smoke_stat), data = cm[ok, , drop = FALSE])
    qr_d   <- qr(design)
    Y_c    <- X_c[ok, , drop = FALSE]
    Y_cent <- sweep(Y_c, 2L, colMeans(Y_c), "-")
    tss    <- colSums(Y_cent^2)
    rss    <- colSums(qr.resid(qr_d, Y_c)^2)
    r2_v   <- ifelse(tss > 0, pmax(0, 1 - rss / tss), NA_real_)
    stats::median(r2_v, na.rm = TRUE)
  }
  bio_r2_pre  <- ctrl_bio_r2(study_pre_mat)
  bio_r2_post <- NA_real_

  serrf_adopted <- FALSE
  cv_post_sqc <- NULL
  cv_post_insample <- NULL
  d_ratio_post <- NULL
  iso_r_post <- numeric(0)
  rel_imp_heldout <- NA_real_

  if (!is.null(full_serrf) && cv_ok) {
    study_post_mat <- as.matrix(full_serrf[!serrf_input$is_qc, filt_feats, drop = FALSE])
    rownames(study_post_mat) <- rownames(comb_imp)[!comb_imp$is_qc]
    qc_insamp_mat  <- as.matrix(full_serrf[serrf_input$is_qc,  filt_feats, drop = FALSE])

    cv_post_sqc      <- apply(qc_heldout_eval, 2, rsd_from_log)
    cv_post_insample <- apply(qc_insamp_mat[eval_local_idx, , drop = FALSE], 2, rsd_from_log)
    d_ratio_post     <- apply(qc_heldout_eval, 2, stats::sd, na.rm = TRUE) /
                        apply(study_post_mat, 2, stats::sd, na.rm = TRUE)
    iso_r_post       <- calc_pair_cor(study_post_mat, iso_pairs)
    bio_r2_post      <- ctrl_bio_r2(study_post_mat)

    med_pre  <- stats::median(cv_pre_sqc,       na.rm = TRUE)
    med_post <- stats::median(cv_post_sqc,      na.rm = TRUE)
    med_in   <- stats::median(cv_post_insample, na.rm = TRUE)
    med_dr0  <- stats::median(d_ratio_pre,      na.rm = TRUE)
    med_dr1  <- stats::median(d_ratio_post,     na.rm = TRUE)
    rel_imp_heldout <- (med_pre - med_post) / med_pre

    cat(sprintf("  [SERRF %d features] median QC cvRSD: pre=%.2f%% | held-out %d-fold=%.2f%% (in-sample=%.2f%%) | rel reduction=%.1f%%\n",
                length(filt_feats), med_pre, SERRF_CV_FOLDS, med_post, med_in, 100 * rel_imp_heldout))
    cat(sprintf("  Median D-ratio (SD_QC / SD_study): pre=%.3f | post (held-out)=%.3f\n", med_dr0, med_dr1))
    cat(sprintf("  Control biological-trait median R^2 (sex+BMI+alc+smoke): pre=%.4f | post=%.4f\n", bio_r2_pre, bio_r2_post))
    if (length(iso_r_pre) > 0L) {
      cat(sprintf("  13C isotope pairs (n=%d) median Spearman r: pre=%.3f | post=%.3f\n",
                  length(iso_r_pre),
                  stats::median(iso_r_pre, na.rm = TRUE),
                  stats::median(iso_r_post, na.rm = TRUE)))
    }

    cv_improves  <- is.finite(rel_imp_heldout) && rel_imp_heldout >= 0.10
    dr_improves  <- is.finite(med_dr0) && is.finite(med_dr1) && (med_dr1 < med_dr0)
    bio_ok       <- !is.finite(bio_r2_pre) || !is.finite(bio_r2_post) ||
                    (bio_r2_pre <= 0) || (bio_r2_post >= 0.80 * bio_r2_pre)

    # 13C isotope-pair r is logged descriptively; removing shared cross-batch drift
    # lowers pooled r between M and M+1 even when held-out QC cvRSD and bio R^2 improve
    serrf_adopted <- cv_improves && dr_improves && bio_ok
  }
  cat(sprintf("  DECISION: SERRF %s for %s.\n", ifelse(serrf_adopted, "ADOPTED", "REJECTED"), DATASET_NAME))

  if (serrf_adopted) {
    study_postnorm_df <- as.data.frame(full_serrf[!serrf_input$is_qc, filt_feats, drop = FALSE])
    rownames(study_postnorm_df) <- rownames(comb_imp)[!comb_imp$is_qc]
    qc_postnorm_df <- as.data.frame(qc_heldout_eval)
  } else {
    study_postnorm_df <- as.data.frame(comb_imp[!comb_imp$is_qc, filt_feats, drop = FALSE])
    rownames(study_postnorm_df) <- rownames(comb_imp)[!comb_imp$is_qc]
    qc_postnorm_df <- as.data.frame(qc_pre_eval)
  }

  saveRDS(study_postnorm_df, file.path(INTERMEDIATE_DIR, "post-serrf.rds"))
  saveRDS(list(
    serrf_adopted    = serrf_adopted,
    scale_mode       = if (has_scale_mode) "additive" else "multiplicative_expm1_fallback",
    cv_folds         = SERRF_CV_FOLDS,
    cv_pre_sqc       = cv_pre_sqc,
    cv_post_sqc      = cv_post_sqc,
    cv_post_insample = cv_post_insample,
    rel_imp_heldout  = rel_imp_heldout,
    d_ratio_pre      = d_ratio_pre,
    d_ratio_post     = d_ratio_post,
    bio_r2_pre       = bio_r2_pre,
    bio_r2_post      = bio_r2_post,
    n_c13_pairs      = nrow(iso_pairs),
    isotope_r_pre    = iso_r_pre,
    isotope_r_post   = iso_r_post
  ), file.path(INTERMEDIATE_DIR, "serrf-info.rds"))

  # ==============================================================================
  # Stage 5: post-normalization ICC filtering and standardization
  # Compute post-normalization log-scale ICC using held-out normalized sQCs,
  # filter features at ICC_THRESHOLD, and generate standardized output matrices.
  # ==============================================================================

  # Step 5A: compute post-normalization log-scale ICC and filter features
  cat(sprintf("\n-- Step 5: Post-normalization log-scale calculate_ICC() & ICC >= %.2f filter --\n",
              ICC_THRESHOLD))
  mat_study_icc <- t(as.matrix(study_postnorm_df[, filt_feats, drop = FALSE]))
  mat_qc_icc    <- t(as.matrix(qc_postnorm_df[, filt_feats, drop = FALSE]))
  colnames(mat_study_icc) <- paste0("s", seq_len(ncol(mat_study_icc)))
  colnames(mat_qc_icc)    <- paste0("q", seq_len(ncol(mat_qc_icc)))
  df_icc <- cbind(mat_study_icc, mat_qc_icc)
  rownames(df_icc) <- filt_feats

  icc_vals <- OmicsProcessing::calculate_ICC(
    df_icc,
    id_samples = colnames(mat_study_icc),
    id_qc      = colnames(mat_qc_icc)
  )
  names(icc_vals) <- filt_feats
  cat("  Post-normalization log-scale ICC summary:\n")
  print(summary(icc_vals))
  saveRDS(icc_vals, file.path(INTERMEDIATE_DIR, "icc-values.rds"))

  icc_pass_feats <- names(icc_vals)[!is.na(icc_vals) & icc_vals >= ICC_THRESHOLD]
  cat(sprintf("  Features passing post-norm log-ICC >= %.2f: %d / %d\n",
              ICC_THRESHOLD, length(icc_pass_feats), length(filt_feats)))
  saveRDS(icc_pass_feats, file.path(INTERMEDIATE_DIR, "icc-pass-feats.rds"))

  sample_out <- samp_s2[samp_s2$idepic_bio %in% rownames(study_postnorm_df), , drop = FALSE]
  sample_out <- apply_exclusion_rule7(
    sample_out,
    id_col = "idepic_bio", set_col = "match_caseset", outcome_col = "cncr_caco_clrt",
    label = paste0(DATASET_NAME, " final")
  )
  keep_ids <- intersect(rownames(study_postnorm_df), sample_out$idepic_bio)
  sample_out <- sample_out[match(keep_ids, sample_out$idepic_bio), , drop = FALSE]
  rownames(sample_out) <- NULL

  study_log_icc <- study_postnorm_df[keep_ids, icc_pass_feats, drop = FALSE]
  stopifnot(identical(as.character(sample_out$idepic_bio), rownames(study_log_icc)))

  # persist post-normalization log-scale matrix for feature clustering and diagnostics
  post_norm_log_df <- data.frame(
    idepic_bio = rownames(study_log_icc),
    study_log_icc,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  rownames(post_norm_log_df) <- NULL
  saveRDS(post_norm_log_df, file.path(INTERMEDIATE_DIR, "post-norm-log.rds"))
  saveRDS(post_norm_log_df, file.path(INTERMEDIATE_DIR, "post-iccqc.rds"))

  # Step 5B: apply inverse-normal and log-scale standardization
  cat("\n-- Step 6: Direct-INT (InvRank) + exact unit standardization (plus log-std sensitivity) --\n")
  df_out     <- invrank_standardize(study_log_icc)
  df_log_std <- centre_scale_df(study_log_icc)

  stopifnot(identical(rownames(df_out), sample_out$idepic_bio))
  stopifnot(identical(rownames(df_log_std), sample_out$idepic_bio))
  stopifnot(max(abs(vapply(df_out, mean, numeric(1)))) < 1e-10)
  stopifnot(max(abs(vapply(df_out, stats::sd, numeric(1)) - 1)) < 1e-10)
  stopifnot(max(abs(vapply(df_log_std, mean, numeric(1)))) < 1e-10)

  saveRDS(df_out,     file.path(INTERMEDIATE_DIR, "final-invrank.rds"))
  saveRDS(df_log_std, file.path(INTERMEDIATE_DIR, "final-log-std.rds"))

  cat(sprintf("  Final post-preprocessing feature matrix: %d subjects (%d matched sets) x %d features.\n",
              nrow(df_out), dplyr::n_distinct(sample_out$match_caseset), ncol(df_out)))

  list(
    df                   = df_out,          # primary InvRank + exact unit-SD matrix
    df_log_std           = df_log_std,      # companion log-standardized sensitivity matrix
    sample               = sample_out,      # aligned identically to rownames(df)
    dataset_version      = Sys.getenv("DATASET_VERSION"),
    mode                 = toupper(MODE),
    overlap_status       = "main",
    dataset_name         = DATASET_NAME,
    n_features_raw       = n_features_raw,
    n_features_post_miss = length(filt_feats),
    n_features_iccqc     = length(icc_pass_feats),
    icc_threshold        = ICC_THRESHOLD,
    icc_scale            = "post-normalization log1p (held-out sQC)",
    n_outliers_removed   = length(outlier_ids),
    outlier_ids          = outlier_ids,
    serrf_adopted        = serrf_adopted,
    presence_absence     = pa_results,
    missing_pct_feature  = MISSING_PCT_FEATURE,
    missing_pct_sample   = MISSING_PCT_SAMPLE,
    imputation_method    = sprintf("RF-LCMD (hybrid, NRMSE oobe_threshold = %.2f)", OOBE_THRESHOLD)
  )
}

# ==============================================================================
# Stage 6: execute preprocessing and save outputs
# Run preprocessing for the configured mode and ICC threshold and write the
# final RDS object and presence/absence table.
# ==============================================================================

# Step 6A: run preprocessing and write outputs
res <- preprocess_dataset()

saveRDS(res, file.path(OUT_DIR, "final.rds"))
utils::write.csv(res$presence_absence, file.path(OUT_DIR, "presence-absence.csv"), row.names = FALSE)

cat(sprintf("\n# END: modular LC-MS preprocessing complete for DATASET=%s.\n", DATASET_NAME))
