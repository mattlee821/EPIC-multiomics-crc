# src/002_association/001_association-analysis.R
#
# Purpose:
#   Run Aim 1 conditional logistic regression discovery screens (Model 1 crude
#   and Model 2 covariate-adjusted, Rubin-pooled across m = 20 MICE-RF covariate
#   imputations) with BH-FDR adjustment for one dataset arm.
#
# Run:
#   Interactive: MODE=clustered ICC_THRESHOLD=0.75 Rscript src/002_association/001_association-analysis.R
#                MODE=proteomics Rscript src/002_association/001_association-analysis.R
#   SLURM:       sbatch src/002_association/001_association-analysis.sh
#
# Input:
#   analysis/001_data-processing/002_metabolomics/<DATASET_NAME>/final.rds
#   analysis/001_data-processing/003_proteomics/final.rds (MODE=proteomics)
#   analysis/001_data-processing/001_multiomics-overlap/covariates-imputed-mids.rds
#
# Output:
#   analysis/002_association/<DATASET_NAME>/top-level_model-1-2.csv
#   analysis/002_association/<DATASET_NAME>/sensitivity_non-invrank_model-1-2.csv (SCALE_TYPE=log_std)

rm(list = ls())
set.seed(821)

source("src/000_source.R")
source("src/000_functions.R")

# ==============================================================================
# Stage 1: setup and model specification
# Configure dataset arm, scaling option, paths, and conditional logistic
# regression formulas.
# ==============================================================================

# Step 1A: parse environment parameters and configure paths
MODE          <- tolower(Sys.getenv("MODE", unset = "pos"))
ICC_THRESHOLD <- as.numeric(Sys.getenv("ICC_THRESHOLD", unset = "0.50"))
SCALE_TYPE    <- tolower(Sys.getenv("SCALE_TYPE", unset = "invrank")) # invrank (primary) or log_std (sensitivity)
N_CORES       <- suppressWarnings(as.integer(Sys.getenv("N_CORES", unset = Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))))
if (is.na(N_CORES) || N_CORES < 1L) N_CORES <- 1L
MIN_EVENTS_M2 <- 35L # minimum events floor for 10-df Model 2

stopifnot(MODE %in% c("pos", "neg", "combined", "clustered", "proteomics"))
stopifnot(SCALE_TYPE %in% c("invrank", "log_std"))

DATASET_NAME <- get_dataset_name(MODE, "main", ICC_THRESHOLD)
cat(sprintf("DATASET_NAME = '%s' | SCALE_TYPE = '%s' | N_CORES = %d\n", DATASET_NAME, SCALE_TYPE, N_CORES))

IN_DIR <- if (MODE == "proteomics") {
  "analysis/001_data-processing/003_proteomics"
} else {
  file.path("analysis/001_data-processing/002_metabolomics", DATASET_NAME)
}
OUT_DIR <- file.path("analysis/002_association", DATASET_NAME)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Step 1B: define model formulas
MODE_LABEL   <- toupper(MODE)
OUTCOME_VAR  <- "cncr_caco_clrt"
STRATA_VAR   <- "match_caseset"
ADJUSTED_COV <- "age_recr + bmi_c + alc_re + smoke_stat + pa_index + l_school"

FML_M1 <- stats::as.formula(paste0(OUTCOME_VAR, " ~ .feat + strata(", STRATA_VAR, ")"))
FML_M2 <- stats::as.formula(paste0(OUTCOME_VAR, " ~ .feat + ", ADJUSTED_COV, " + strata(", STRATA_VAR, ")"))

# ==============================================================================
# Stage 2: fit association models and save results
# Load the feature matrix and imputed covariates, fit exact conditional logistic
# regression models per feature, compute BH-FDR q-values, and write results.
# ==============================================================================

# Step 2A: define top-level association screen runner
run_aim1_top_level <- function() {
  cat(sprintf("\n==================== AIM 1 TOP-LEVEL (Models 1 & 2): %s ====================\n", DATASET_NAME))
  final <- readRDS(file.path(IN_DIR, "final.rds"))

  if (SCALE_TYPE == "invrank") {
    # primary matrix; proteomics preserves MAR QC_Warning NAs for complete-pair filtering
    feat_mat <- final$df
  } else {
    feat_mat <- if (MODE == "proteomics") final$df_npx_std else final$df_log_std
    if (is.null(feat_mat)) {
      stop("Non-InvRank matrix (df_npx_std / df_log_std) missing in ", file.path(IN_DIR, "final.rds"))
    }
  }
  feature_cols <- colnames(feat_mat)
  cat(sprintf("  Feature matrix (%s): %d subjects x %d features (%d NA cells).\n",
              SCALE_TYPE, nrow(feat_mat), length(feature_cols), sum(is.na(feat_mat))))

  sample_base <- final$sample |>
    dplyr::mutate(idepic_bio = as.character(idepic_bio)) |>
    dplyr::filter(idepic_bio %in% rownames(feat_mat)) |>
    epic_complete_sets(strata = STRATA_VAR, outcome = OUTCOME_VAR)

  keep_ids <- sample_base$idepic_bio
  feat_mat <- feat_mat[keep_ids, , drop = FALSE]
  stopifnot(identical(rownames(feat_mat), sample_base$idepic_bio))

  imp_sample_list <- epic_load_imputed_covariate_list(sample_base, id_col = "idepic_bio")
  m_imp <- length(imp_sample_list)
  cat(sprintf("  Complete matched cohort: %d subjects, %d cases, %d matched sets | MICE-RF m = %d imputations.\n",
              nrow(sample_base), sum(sample_base[[OUTCOME_VAR]] == 1),
              dplyr::n_distinct(sample_base[[STRATA_VAR]]), m_imp))

  # prevent BLAS thread oversubscription across forked workers
  if (N_CORES > 1L) {
    Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
  }

  fit_one_feature <- function(feat) {
    vals <- as.numeric(feat_mat[, feat])
    has_na <- anyNA(vals)

    if (has_na) {
      d1 <- sample_base
      d1$.feat <- vals
      d1 <- epic_complete_sets(d1[!is.na(d1$.feat), , drop = FALSE],
                               strata = STRATA_VAR, outcome = OUTCOME_VAR)
      keep_f <- d1$idepic_bio
      d2_list <- lapply(imp_sample_list, function(d_k) {
        idx <- match(keep_f, d_k$idepic_bio)
        sub_k <- d_k[idx, , drop = FALSE]
        sub_k$.feat <- d1$.feat
        sub_k
      })
    } else {
      d1 <- sample_base
      d1$.feat <- vals
      d2_list <- lapply(imp_sample_list, function(d_k) {
        d_k$.feat <- vals
        d_k
      })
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
    parallel::mclapply(feature_cols, fit_one_feature, mc.cores = N_CORES)
  } else {
    lapply(seq_along(feature_cols), function(i) {
      if (i %% 200 == 0) cat(sprintf("  ... %d / %d features fit\n", i, length(feature_cols)))
      fit_one_feature(feature_cols[i])
    })
  }

  res_df <- dplyr::bind_rows(out_list)
  res_df$dataset_version <- final$dataset_version
  res_df$dataset_name    <- DATASET_NAME
  res_df$scale_type      <- SCALE_TYPE
  res_df$qval            <- NA_real_

  is_m2 <- res_df$model == "model_2"
  res_df$qval[is_m2] <- stats::p.adjust(res_df$pval[is_m2], method = "BH")

  # annotate proteomics results with % < LOD and secondary BH-FDR for <= 50% < LOD
  res_df$pct_below_lod <- NA_real_
  res_df$qval_lod50    <- NA_real_
  if (MODE == "proteomics") {
    lod_tbl <- final$lod_summary
    if (is.null(lod_tbl) && file.exists(file.path(IN_DIR, "intermediate", "lod-summary.csv"))) {
      lod_tbl <- utils::read.csv(file.path(IN_DIR, "intermediate", "lod-summary.csv"), stringsAsFactors = FALSE)
    }
    if (!is.null(lod_tbl) && all(c("feature", "pct_below_lod") %in% names(lod_tbl))) {
      res_df$pct_below_lod <- lod_tbl$pct_below_lod[match(res_df$feature, lod_tbl$feature)]
      keep_lod50 <- is_m2 & (is.na(res_df$pct_below_lod) | res_df$pct_below_lod <= 50)
      res_df$qval_lod50[keep_lod50] <- stats::p.adjust(res_df$pval[keep_lod50], method = "BH")
      cat(sprintf("  Proteomics LOD-50%% sensitivity FDR: %d / %d Model 2 proteins have <=50%% < LOD (%d FDR q<0.05).\n",
                  sum(keep_lod50 & !is.na(res_df$pval)), sum(is_m2 & !is.na(res_df$pval)),
                  sum(res_df$qval_lod50 < 0.05, na.rm = TRUE)))
    }
  }

  res_df <- res_df[order(res_df$model, res_df$qval, res_df$pval), ]
  rownames(res_df) <- NULL
  is_m2 <- res_df$model == "model_2"

  n_sig <- sum(res_df$qval < 0.05, na.rm = TRUE)
  cat(sprintf("\n  Model 2 (primary, Adjusted + BMI, Rubin-pooled m=%d, scale=%s), top-level, %s: %d tested, %d FDR-significant at q<0.05.\n",
              m_imp, SCALE_TYPE, DATASET_NAME, sum(is_m2 & !is.na(res_df$pval)), n_sig))
  cat("  Top 10 by q-value (Model 2):\n")
  print(utils::head(res_df[is_m2, c("feature", "or", "or_lower", "or_upper", "pval", "qval", "fmi")], 10))

  out_file <- if (SCALE_TYPE == "invrank") "top-level_model-1-2.csv" else "sensitivity_non-invrank_model-1-2.csv"
  out_path <- file.path(OUT_DIR, out_file)
  utils::write.csv(res_df, out_path, row.names = FALSE)
  cat(sprintf("  Written: %s\n", out_path))

  res_df
}

# Step 2B: execute screen
res <- run_aim1_top_level()

cat(sprintf("\n# END: Aim 1 top-level analysis (Models 1 & 2) complete for DATASET=%s.\n", DATASET_NAME))
