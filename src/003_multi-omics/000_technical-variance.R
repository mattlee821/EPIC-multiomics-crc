# src/003_multi-omics/000_technical-variance.R
#
# Purpose:
#   Quantify the proportion of metabolomics and proteomics variance explained
#   by technical, matching, and clinical factors using PC-PR2 (Fages et al.,
#   2014), comparing pooled matrices against within-pair decomposed matrices.
#
# Run:
#   Interactive: Rscript src/003_multi-omics/000_technical-variance.R
#   SLURM:       sbatch src/003_multi-omics/000_technical-variance.sh
#
# Input:
#   analysis/001_data-processing/002_metabolomics/clustered-icc<50|75>/final.rds
#   analysis/001_data-processing/003_proteomics/final.rds
#   analysis/001_data-processing/001_multiomics-overlap/covariates-imputed.txt
#
# Output:
#   analysis/003_multi-omics/000_technical-variance/pc-pr2_pooled-vs-within-pair.csv
#   analysis/003_multi-omics/000_technical-variance/pc-pr2_summary.txt

rm(list = ls())
set.seed(821)

source("src/000_source.R")
source("src/000_functions.R")

# ==============================================================================
# Stage 1: setup and PC-PR2 helper
# Configure output paths, variance threshold constants, and the PC-PR2 variance
# decomposition function.
# ==============================================================================

# Step 1A: configure output directory and constants
OUT_DIR <- "analysis/003_multi-omics/000_technical-variance"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

VAR_THRESHOLD <- 0.80
OUTCOME_VAR   <- "cncr_caco_clrt"
STRATA_VAR    <- "match_caseset"

# Step 1B: define PC-PR2 variance decomposition function
compute_pc_pr2 <- function(M, meta_df, cov_cols, var_thresh = VAR_THRESHOLD) {
  M <- as.matrix(M)
  storage.mode(M) <- "numeric"
  # drop zero-variance columns and scale to unit SD to match sPLS/RGCCA geometry
  sds <- apply(M, 2L, stats::sd, na.rm = TRUE)
  M <- M[, is.finite(sds) & sds > 0, drop = FALSE]

  pr <- stats::prcomp(M, center = TRUE, scale. = TRUE)
  var_prop <- pr$sdev^2 / sum(pr$sdev^2)
  k_use <- which(cumsum(var_prop) >= var_thresh)[1L]
  if (is.na(k_use)) k_use <- length(var_prop)
  weights <- var_prop[seq_len(k_use)]
  # normalize weights to sum to 1 so PC-PR2 lies on [0, 1]
  w_norm  <- weights / sum(weights)
  scores  <- pr$x[, seq_len(k_use), drop = FALSE]
  # squared PCs capture heteroscedasticity across factor levels
  scores2 <- scores^2

  valid_covs <- cov_cols[vapply(cov_cols, function(cn) {
    if (!(cn %in% names(meta_df))) return(FALSE)
    v <- meta_df[[cn]]
    v <- v[!is.na(v)]
    length(unique(v)) >= 2L
  }, logical(1))]

  # drop Country when Center is present because Center is strictly nested in Country
  joint_covs <- if ("Center" %in% valid_covs) setdiff(valid_covs, "Country") else valid_covs

  # joint linear model and Type-II partial R^2 (drop1 SS_j / (SS_j + SSE))
  partial_r2_mat <- matrix(NA_real_, nrow = k_use, ncol = length(joint_covs),
                           dimnames = list(NULL, joint_covs))
  r2_joint_k     <- rep(NA_real_, k_use)
  r2_joint_adj_k <- rep(NA_real_, k_use)
  r2_joint_sq_k  <- rep(NA_real_, k_use)
  if (length(joint_covs) > 0L) {
    d_joint <- meta_df[, joint_covs, drop = FALSE]
    ok_rows <- stats::complete.cases(d_joint)
    if (sum(ok_rows) >= 20L) {
      fml_j <- stats::as.formula(paste("y ~", paste(joint_covs, collapse = " + ")))
      for (k in seq_len(k_use)) {
        dj <- d_joint[ok_rows, , drop = FALSE]
        dj$y <- scores[ok_rows, k]
        fit <- tryCatch(stats::lm(fml_j, data = dj), error = function(e) NULL)
        if (!is.null(fit)) {
          sm <- summary(fit)
          r2_joint_k[k]     <- if (is.finite(sm$r.squared))     sm$r.squared     else 0
          r2_joint_adj_k[k] <- if (is.finite(sm$adj.r.squared)) max(0, sm$adj.r.squared) else 0
          sse <- sum(stats::residuals(fit)^2)
          d1 <- tryCatch(stats::drop1(fit, test = "none"), error = function(e) NULL)
          if (!is.null(d1) && is.finite(sse)) {
            for (cn in joint_covs) {
              if (cn %in% rownames(d1)) {
                ss_j <- d1[cn, "Sum of Sq"]
                if (is.finite(ss_j) && (ss_j + sse) > 0) {
                  partial_r2_mat[k, cn] <- max(0, ss_j) / (max(0, ss_j) + sse)
                }
              }
            }
          }
        }
        dj$y <- scores2[ok_rows, k]
        fit2 <- tryCatch(stats::lm(fml_j, data = dj), error = function(e) NULL)
        if (!is.null(fit2)) {
          val2 <- summary(fit2)$r.squared
          r2_joint_sq_k[k] <- if (is.finite(val2)) val2 else 0
        }
      }
    }
  }

  rows <- lapply(valid_covs, function(cn) {
    r2_marg_k <- vapply(seq_len(k_use), function(k) {
      d <- data.frame(y = scores[, k], x = meta_df[[cn]])
      d <- d[stats::complete.cases(d), , drop = FALSE]
      if (nrow(d) < 5L || length(unique(d$x)) < 2L) return(0)
      fit <- tryCatch(stats::lm(y ~ x, data = d), error = function(e) NULL)
      if (is.null(fit)) return(0)
      val <- summary(fit)$r.squared
      if (is.finite(val)) val else 0
    }, numeric(1))

    r2_sq_k <- vapply(seq_len(k_use), function(k) {
      d <- data.frame(y = scores2[, k], x = meta_df[[cn]])
      d <- d[stats::complete.cases(d), , drop = FALSE]
      if (nrow(d) < 5L || length(unique(d$x)) < 2L) return(0)
      fit <- tryCatch(stats::lm(y ~ x, data = d), error = function(e) NULL)
      if (is.null(fit)) return(0)
      val <- summary(fit)$r.squared
      if (is.finite(val)) val else 0
    }, numeric(1))

    p_r2 <- if (cn %in% colnames(partial_r2_mat) && any(is.finite(partial_r2_mat[, cn]))) {
      pv <- partial_r2_mat[, cn]; pv[!is.finite(pv)] <- 0
      round(sum(w_norm * pv), 5)
    } else NA_real_

    data.frame(
      factor              = cn,
      n_pcs_80pct         = k_use,
      cum_var_pcs         = round(sum(weights), 4),
      pc_pr2_marginal     = round(sum(w_norm * r2_marg_k), 5),
      pc_pr2_partial      = p_r2,
      pc_pr2_joint_adj    = NA_real_,
      pc_pr2_sq_marginal  = round(sum(w_norm * r2_sq_k), 5),
      stringsAsFactors    = FALSE
    )
  })

  if (any(is.finite(r2_joint_k))) {
    rows[[length(rows) + 1L]] <- data.frame(
      factor             = "ALL_FACTORS_JOINT",
      n_pcs_80pct        = k_use,
      cum_var_pcs        = round(sum(weights), 4),
      pc_pr2_marginal    = round(sum(w_norm * r2_joint_k), 5),
      pc_pr2_partial     = round(sum(w_norm * r2_joint_k), 5),
      pc_pr2_joint_adj   = round(sum(w_norm * r2_joint_adj_k), 5),
      pc_pr2_sq_marginal = round(sum(w_norm * r2_joint_sq_k), 5),
      stringsAsFactors   = FALSE
    )
  }
  dplyr::bind_rows(rows)
}

# ==============================================================================
# Stage 2: run pooled vs. within-pair PC-PR2 audit
# Load matched metabolomics and proteomics blocks, compute within-pair
# decompositions, and evaluate PC-PR2 across pooled and within-pair matrices.
# ==============================================================================

# Step 2A: evaluate PC-PR2 across clustered metabolomics arms and proteomics
cat("== PC-PR2 Technical & Matching-Factor Variance Audit (Pooled vs Within-Pair) ==\n")

protein_final <- load_proteomics_block(for_aim2 = TRUE)
all_rows <- list()

for (icc_thr in c(0.75, 0.50)) {
  ds_name <- get_dataset_name("clustered", "main", icc_thr)
  metab_final <- load_metabolomics_block("clustered", icc_thr)

  common_ids_raw <- intersect(rownames(metab_final$df), rownames(protein_final$df))
  common_sample <- metab_final$sample |>
    dplyr::mutate(idepic_bio = as.character(idepic_bio)) |>
    dplyr::filter(idepic_bio %in% common_ids_raw) |>
    epic_complete_sets(strata = STRATA_VAR, outcome = OUTCOME_VAR)
  common_ids <- intersect(common_ids_raw, common_sample$idepic_bio)
  common_sample <- common_sample[match(common_ids, common_sample$idepic_bio), , drop = FALSE]

  # attach PlateID from proteomics metadata when absent in metabolomics metadata
  if (!("PlateID" %in% names(common_sample)) && "PlateID" %in% names(protein_final$sample)) {
    p_lk <- protein_final$sample[, c("idepic_bio", "PlateID"), drop = FALSE]
    p_lk$idepic_bio <- as.character(p_lk$idepic_bio)
    common_sample$PlateID <- p_lk$PlateID[match(common_sample$idepic_bio, p_lk$idepic_bio)]
  }

  meta_df <- epic_use_imputed_covariates(common_sample, id_col = "idepic_bio")
  for (fc in intersect(c("Center", "Country", "batch", "plate", "PlateID", "sex", "fasting_c_misscat", OUTCOME_VAR), names(meta_df))) {
    meta_df[[fc]] <- factor(meta_df[[fc]])
  }

  X_pool <- as.matrix(metab_final$df[common_ids, , drop = FALSE])
  Y_pool <- as.matrix(protein_final$df[common_ids, , drop = FALSE])
  strata <- meta_df[[STRATA_VAR]]
  X_wp   <- within_pair_decompose(X_pool, strata)
  Y_wp   <- within_pair_decompose(Y_pool, strata)

  cov_metab <- intersect(c("Center", "Country", "batch", "plate", "sex", "age_recr", "bmi_c", "fasting_c_misscat", OUTCOME_VAR), names(meta_df))
  cov_prot  <- intersect(c("Center", "Country", "PlateID", "sex", "age_recr", "bmi_c", "fasting_c_misscat", OUTCOME_VAR), names(meta_df))

  blocks_to_eval <- list(
    list(block = ds_name,      scale = "pooled",      M = X_pool, covs = cov_metab),
    list(block = ds_name,      scale = "within_pair", M = X_wp,   covs = cov_metab)
  )
  # evaluate proteomics once on the primary clustered-icc75 overlap cohort
  if (icc_thr == 0.75) {
    blocks_to_eval <- c(blocks_to_eval, list(
      list(block = "proteomics", scale = "pooled",      M = Y_pool, covs = cov_prot),
      list(block = "proteomics", scale = "within_pair", M = Y_wp,   covs = cov_prot)
    ))
  }

  for (item in blocks_to_eval) {
    res_i <- compute_pc_pr2(item$M, meta_df, item$covs)
    res_i$block       <- item$block
    res_i$matrix_type <- item$scale
    res_i$n_subjects  <- nrow(item$M)
    res_i$n_features  <- ncol(item$M)
    all_rows[[length(all_rows) + 1L]] <- res_i
    j_val <- res_i$pc_pr2_marginal[res_i$factor == "ALL_FACTORS_JOINT"]
    cat(sprintf("  %-16s | %-11s | PCs(80%%)=%3d | Joint PC-PR2=%.4f\n",
                item$block, item$scale, res_i$n_pcs_80pct[1],
                if (length(j_val) == 1L) j_val else NA_real_))
  }
}

# ==============================================================================
# Stage 3: write summary outputs
# Combine PC-PR2 results across blocks and write CSV and text summaries.
# ==============================================================================

# Step 3A: save CSV and text summary tables
out_df <- dplyr::bind_rows(all_rows)
out_df <- out_df[, c("block", "matrix_type", "n_subjects", "n_features", "n_pcs_80pct",
                     "cum_var_pcs", "factor", "pc_pr2_marginal", "pc_pr2_partial",
                     "pc_pr2_joint_adj", "pc_pr2_sq_marginal")]
out_csv <- file.path(OUT_DIR, "pc-pr2_pooled-vs-within-pair.csv")
utils::write.csv(out_df, out_csv, row.names = FALSE)

sink(file.path(OUT_DIR, "pc-pr2_summary.txt"))
cat("PC-PR2 Technical & Matching-Factor Variance Decomposition (Pooled vs Within-Pair)\n")
cat("=================================================================================\n\n")
print(out_df, row.names = FALSE)
sink()

cat(sprintf("\nWritten: %s\n", out_csv))
cat("\n# END: PC-PR2 technical variance diagnostic complete.\n")
