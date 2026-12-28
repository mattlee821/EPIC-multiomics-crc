# src/002_association/003_association-heterogeneity.R
#
# Purpose:
#   Run formal sex and anatomical subsite heterogeneity tests for one dataset
#   arm by fitting stratum-specific exact conditional logistic regression models
#   (Models 1 and 2) and Rubin-pooling the within-imputation stratum contrast
#   with BH-FDR adjustment.
#
# Run:
#   Interactive: MODE=clustered ICC_THRESHOLD=0.75 Rscript src/002_association/003_association-heterogeneity.R
#                MODE=proteomics Rscript src/002_association/003_association-heterogeneity.R
#   SLURM:       sbatch src/002_association/003_association-heterogeneity.sh
#
# Input:
#   analysis/001_data-processing/002_metabolomics/<DATASET_NAME>/final.rds
#   analysis/001_data-processing/003_proteomics/final.rds (MODE=proteomics)
#   analysis/001_data-processing/001_multiomics-overlap/covariates-imputed-mids.rds
#
# Output:
#   analysis/002_association/<DATASET_NAME>/heterogeneity-sex.csv
#   analysis/002_association/<DATASET_NAME>/heterogeneity-subsite.csv

rm(list = ls())
set.seed(821)

source("src/000_source.R")
source("src/000_functions.R")

# ==============================================================================
# Stage 1: setup and model specification
# Configure dataset arm, input/output paths, threading, and stratum-specific
# conditional logistic regression formulas.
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

# Step 1B: define model formulas, parameter counts, and threading guard
MODE_LABEL   <- toupper(MODE)
OUTCOME_VAR  <- "cncr_caco_clrt"
STRATA_VAR   <- "match_caseset"
SITE_VAR     <- "siteclrt"
ADJUSTED_COV <- "age_recr + bmi_c + alc_re + smoke_stat + pa_index + l_school"

FML_SINGLE <- list(
  model_1 = stats::as.formula(paste0(OUTCOME_VAR, " ~ .feat + strata(", STRATA_VAR, ")")),
  model_2 = stats::as.formula(paste0(OUTCOME_VAR, " ~ .feat + ", ADJUSTED_COV, " + strata(", STRATA_VAR, ")"))
)
N_PARAMS_MODEL <- c(model_1 = 1L, model_2 = 10L)

# prevent BLAS thread oversubscription across forked workers
if (N_CORES > 1L) {
  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
}

# ==============================================================================
# Stage 2: define data subsetting and heterogeneity helpers
# Define helpers to load and subset aligned feature and imputed covariate data
# and compute unconstrained Rubin-pooled contrasts across disjoint strata.
# ==============================================================================

# Step 2A: define data loading, subsetting, and feature-attachment helpers
build_base <- function() {
  final <- readRDS(file.path(IN_DIR, "final.rds"))
  feat_mat <- final$df
  feature_cols <- colnames(feat_mat)

  sample_base <- final$sample |>
    dplyr::mutate(idepic_bio = as.character(idepic_bio)) |>
    dplyr::filter(idepic_bio %in% rownames(feat_mat)) |>
    epic_complete_sets(strata = STRATA_VAR, outcome = OUTCOME_VAR)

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

subset_bundle <- function(base, keep_sample_df, extra_cols = NULL) {
  keep_sample_df <- epic_complete_sets(keep_sample_df, strata = STRATA_VAR, outcome = OUTCOME_VAR)
  keep_ids <- keep_sample_df$idepic_bio
  imp_sub <- lapply(base$imp_list, function(d_k) {
    sk <- d_k[match(keep_ids, d_k$idepic_bio), , drop = FALSE]
    if (!is.null(extra_cols)) {
      for (cn in extra_cols) sk[[cn]] <- keep_sample_df[[cn]]
    }
    sk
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

attach_feat <- function(bundle, feat) {
  vals <- as.numeric(bundle$feat_mat[, feat])
  if (anyNA(vals)) {
    d1 <- bundle$sample_base; d1$.feat <- vals
    d1 <- epic_complete_sets(d1[!is.na(d1$.feat), , drop = FALSE],
                             strata = STRATA_VAR, outcome = OUTCOME_VAR)
    kf <- d1$idepic_bio
    d2 <- lapply(bundle$imp_list, function(d_k) {
      sk <- d_k[match(kf, d_k$idepic_bio), , drop = FALSE]
      sk$.feat <- d1$.feat
      sk
    })
  } else {
    d1 <- bundle$sample_base; d1$.feat <- vals
    d2 <- lapply(bundle$imp_list, function(d_k) { d_k$.feat <- vals; d_k })
  }
  list(m1 = list(d1), m2 = d2)
}

# Step 2B: define stratum-contrast heterogeneity screen
heterogeneity_screen <- function(b_a, b_b, feature_cols, label_a, label_b, het_label, dataset_version) {
  # disjoint matched sets let stratum likelihoods factor cleanly with unconstrained confounder effects
  overlap_sets <- intersect(unique(b_a$sample_base[[STRATA_VAR]]), unique(b_b$sample_base[[STRATA_VAR]]))
  if (length(overlap_sets) > 0L) {
    stop(sprintf("[%s | %s] %d matched sets overlap between %s and %s -- strata are not disjoint!",
                 DATASET_NAME, het_label, length(overlap_sets), label_a, label_b))
  }
  cat(sprintf("  [%s | %s] group A (%s): n=%d cases=%d | group B (%s): n=%d cases=%d | contrast: %s - %s (unconstrained Rubin-pooled)\n",
              DATASET_NAME, het_label,
              label_a, nrow(b_a$sample_base), sum(b_a$sample_base[[OUTCOME_VAR]] == 1),
              label_b, nrow(b_b$sample_base), sum(b_b$sample_base[[OUTCOME_VAR]] == 1),
              label_b, label_a))

  empty_fit <- function(d1, m_len, msg) {
    list(n = nrow(d1), nevent = as.integer(sum(d1[[OUTCOME_VAR]] == 1, na.rm = TRUE)),
         beta = NA_real_, se = NA_real_, or = NA_real_, or_lower = NA_real_, or_upper = NA_real_,
         pval = NA_real_, fmi = NA_real_, warn = msg,
         betas_raw = rep(NA_real_, m_len), ses_raw = rep(NA_real_, m_len))
  }

  fit_one_het <- function(feat) {
    da <- attach_feat(b_a, feat)
    db <- attach_feat(b_b, feat)
    ev_a <- sum(da$m1[[1]][[OUTCOME_VAR]] == 1, na.rm = TRUE)
    ev_b <- sum(db$m1[[1]][[OUTCOME_VAR]] == 1, na.rm = TRUE)

    rows <- lapply(c("model_1", "model_2"), function(mod_name) {
      idx_list <- if (mod_name == "model_1") "m1" else "m2"
      min_ev   <- if (mod_name == "model_1") 5L else MIN_EVENTS_M2
      m_len    <- length(da[[idx_list]])
      ra <- if (ev_a >= min_ev) {
        clogit_fit_mi(FML_SINGLE[[mod_name]], da[[idx_list]], term = ".feat", method = "exact")
      } else {
        empty_fit(da$m1[[1]], m_len, sprintf("insufficient_complete_pairs (< %d)", min_ev))
      }
      rb <- if (ev_b >= min_ev) {
        clogit_fit_mi(FML_SINGLE[[mod_name]], db[[idx_list]], term = ".feat", method = "exact")
      } else {
        empty_fit(db$m1[[1]], m_len, sprintf("insufficient_complete_pairs (< %d)", min_ev))
      }
      int <- clogit_contrast_mi(ra, rb, n_params = unname(N_PARAMS_MODEL[mod_name]))

      data.frame(
        feature = feat, mode = MODE_LABEL, heterogeneity = het_label, model = mod_name,
        n_a = ra$n, nevent_a = ra$nevent, or_a = ra$or, or_lo_a = ra$or_lower, or_hi_a = ra$or_upper,
        beta_a = ra$beta, se_a = ra$se, pval_a = ra$pval, warn_a = ra$warn,
        n_b = rb$n, nevent_b = rb$nevent, or_b = rb$or, or_lo_b = rb$or_lower, or_hi_b = rb$or_upper,
        beta_b = rb$beta, se_b = rb$se, pval_b = rb$pval, warn_b = rb$warn,
        n_int = int$n_int, nevent_int = int$nevent_int,
        beta_int = int$beta_int, se_int = int$se_int,
        z_het = int$z_het, pval_het = int$pval_het, fmi_int = int$fmi_int,
        warn_int = int$warn_int,
        stringsAsFactors = FALSE
      )
    })
    dplyr::bind_rows(rows)
  }

  out_list <- if (N_CORES > 1L) {
    parallel::mclapply(feature_cols, fit_one_het, mc.cores = N_CORES)
  } else {
    lapply(seq_along(feature_cols), function(i) {
      if (i %% 200 == 0) cat(sprintf("    ... %d / %d features fit\n", i, length(feature_cols)))
      fit_one_het(feature_cols[i])
    })
  }

  res <- dplyr::bind_rows(out_list)
  res$qval_het <- NA_real_
  is_m2 <- res$model == "model_2"
  res$qval_het[is_m2] <- stats::p.adjust(res$pval_het[is_m2], method = "BH")
  res$dataset_version <- dataset_version
  res
}

# ==============================================================================
# Stage 3: run sex and subsite heterogeneity tests
# Load the dataset arm, run unconstrained contrast screens for sex and subsite,
# and write CSV outputs.
# ==============================================================================

# Step 3A: load base cohort and imputed covariates
cat(sprintf("\n==================== HETEROGENEITY (Models 1 & 2, exact + qval_het): %s ====================\n", DATASET_NAME))
base <- build_base()
feature_cols <- base$feature_cols
dv <- base$dataset_version
sb <- base$sample_base

# Step 3B: test sex heterogeneity (female vs. male)
cat("\n-- Sex heterogeneity --\n")
b_male   <- subset_bundle(base, sb |> dplyr::filter(sex == 1))
b_female <- subset_bundle(base, sb |> dplyr::filter(sex == 2))

res_sex <- heterogeneity_screen(
  b_male, b_female,
  feature_cols = feature_cols, label_a = "male", label_b = "female",
  het_label = "sex", dataset_version = dv
)
names(res_sex) <- sub("_a$", "_male",   names(res_sex))
names(res_sex) <- sub("_b$", "_female", names(res_sex))
out_path <- file.path(OUT_DIR, "heterogeneity-sex.csv")
utils::write.csv(res_sex, out_path, row.names = FALSE)
cat(sprintf("  Written: %s (%d rows) | Model 2: %d nominal (p<0.05), %d FDR (q<0.05).\n",
            out_path, nrow(res_sex),
            sum(res_sex$pval_het < 0.05 & res_sex$model == "model_2", na.rm = TRUE),
            sum(res_sex$qval_het < 0.05 & res_sex$model == "model_2", na.rm = TRUE)))

# Step 3C: test subsite heterogeneity (proximal vs. distal)
cat("\n-- Subsite heterogeneity --\n")
b_dist <- subset_by_case_filter(base, colon_case_eligible(sb[[SITE_VAR]], sb$Morpclrt, "distal"))
b_prox <- subset_by_case_filter(base, colon_case_eligible(sb[[SITE_VAR]], sb$Morpclrt, "proximal"))

res_site <- heterogeneity_screen(
  b_dist, b_prox,
  feature_cols = feature_cols, label_a = "distal", label_b = "proximal",
  het_label = "subsite", dataset_version = dv
)
names(res_site) <- sub("_a$", "_distal",   names(res_site))
names(res_site) <- sub("_b$", "_proximal", names(res_site))
out_path <- file.path(OUT_DIR, "heterogeneity-subsite.csv")
utils::write.csv(res_site, out_path, row.names = FALSE)
cat(sprintf("  Written: %s (%d rows) | Model 2: %d nominal (p<0.05), %d FDR (q<0.05).\n",
            out_path, nrow(res_site),
            sum(res_site$pval_het < 0.05 & res_site$model == "model_2", na.rm = TRUE),
            sum(res_site$qval_het < 0.05 & res_site$model == "model_2", na.rm = TRUE)))

cat(sprintf("\n# END: sex and subsite heterogeneity tests complete for DATASET=%s.\n", DATASET_NAME))
