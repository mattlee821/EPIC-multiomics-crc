# src/003_multi-omics/002_CCA/005_tau-sensitivity.R
#
# Purpose:
#   Assess sensitivity of within-pair regularized RGCCA component loadings,
#   variance explained, and colon cancer associations across a grid of ridge
#   regularization parameters (tau) relative to the primary CV-tuned solution.
#
# Run:
#   Interactive: MODE=clustered ICC_THRESHOLD=0.75 Rscript src/003_multi-omics/002_CCA/005_tau-sensitivity.R
#   SLURM:       sbatch src/003_multi-omics/002_CCA/005_tau-sensitivity.sh
#
# Input:
#   analysis/001_data-processing/002_metabolomics/<dataset>/final.rds
#   analysis/001_data-processing/003_proteomics/final.rds
#   analysis/001_data-processing/001_multiomics-overlap/covariates-imputed-mids.rds
#   analysis/003_multi-omics/002_CCA/<dataset>/cca-component-selection_recommended-ncomp.csv
#   analysis/003_multi-omics/002_CCA/<dataset>/tables/cca-summary.csv
#   analysis/003_multi-omics/002_CCA/<dataset>/results/cca_loadings_metabolomics.csv
#   analysis/003_multi-omics/002_CCA/<dataset>/results/cca_loadings_protein.csv
#
# Output:
#   analysis/003_multi-omics/002_CCA/<dataset>/results/cca_tau-sensitivity.csv

rm(list = ls())
t0 <- Sys.time()
set.seed(821)

source("src/000_source.R")
source("src/000_functions.R")
source("src/003_multi-omics/002_CCA/cca-helpers.R")
source("src/003_multi-omics/component-clogit-models.R")

# ==============================================================================
# Stage 1: setup and data preparation
# Parse runtime parameters, align metabolomics and proteomics blocks on
# complete matched sets, and apply within-pair decomposition.
# ==============================================================================

# Step 1A: parse environment configuration and tau grid
MODE          <- tolower(Sys.getenv("MODE", unset = "clustered"))
ICC_THRESHOLD <- as.numeric(Sys.getenv("ICC_THRESHOLD", unset = "0.75"))
TAU_GRID      <- strsplit(Sys.getenv("TAU_GRID", unset = "0.05,0.1,0.25,0.5,0.75,optimal,1"), ",")[[1]]

DATASET_NAME <- get_dataset_name(MODE, "main", ICC_THRESHOLD)
OUT_DIR      <- file.path("analysis/003_multi-omics/002_CCA", DATASET_NAME)
RESULTS_DIR  <- file.path(OUT_DIR, "results")
cat(sprintf("== Regularized RGCCA tau sensitivity (within-pair): %s ==\n", DATASET_NAME))

# Step 1B: load blocks, align matched sets, and apply within-pair decomposition
metab_final   <- load_metabolomics_block(MODE, ICC_THRESHOLD)
protein_final <- load_proteomics_block(for_aim2 = TRUE)
common_ids_raw <- intersect(rownames(metab_final$df), rownames(protein_final$df))
common_sample <- metab_final$sample |>
  dplyr::mutate(idepic_bio = as.character(idepic_bio)) |>
  dplyr::filter(idepic_bio %in% common_ids_raw) |>
  epic_complete_sets(strata = STRATA_VAR, outcome = OUTCOME_VAR)
common_ids <- intersect(common_ids_raw, common_sample$idepic_bio)
common_sample <- common_sample[match(common_ids, common_sample$idepic_bio), , drop = FALSE]
rownames(common_sample) <- NULL

X_pool <- as.matrix(metab_final$df[common_ids, , drop = FALSE])
Y_pool <- as.matrix(protein_final$df[common_ids, , drop = FALSE])
strata <- common_sample[[STRATA_VAR]]

X_w <- within_pair_decompose(X_pool, strata)
Y_w <- within_pair_decompose(Y_pool, strata)
scale_cols_safe <- function(M) {
  sds <- apply(M, 2L, stats::sd, na.rm = TRUE)
  sds[!is.finite(sds) | sds == 0] <- 1
  out <- scale(M, center = TRUE, scale = sds)
  attributes(out)[c("scaled:center", "scaled:scale")] <- NULL
  out
}
X_ws <- scale_cols_safe(X_w)
Y_ws <- scale_cols_safe(Y_w)

# ==============================================================================
# Stage 2: load primary RGCCA reference and imputation bundle
# Read the primary CV-tuned RGCCA cumulative loadings, component count, and
# MICE-RF covariate imputations for sensitivity comparisons.
# ==============================================================================

# Step 2A: read primary component count and handle zero-component exit
summ_prod <- utils::read.csv(file.path(OUT_DIR, "tables", "cca-summary.csv"), stringsAsFactors = FALSE)
NCOMP     <- as.integer(summ_prod$n_components[1L])
TAU_PRIM  <- read_recommended_tau(DATASET_NAME)
if (is.na(NCOMP) || NCOMP < 1L) {
  cat("  NCOMP = 0 -- skipping tau sensitivity and writing empty table cleanly.\n")
  empty_tau <- data.frame(dataset = character(0), tau = character(0), tau_estimated = character(0),
                          method_note = character(0), ncomp = integer(0), median_congruence_vs_primary = numeric(0),
                          min_congruence_vs_primary = numeric(0), n_comp_congruence_ge_0.85 = integer(0),
                          n_comp_congruence_ge_0.95 = integer(0), cum_ave_outer = numeric(0), ave_comp1 = numeric(0),
                          omnibus_lrt_pval = numeric(0), omnibus_lrt_pval_d2 = numeric(0), min_pval = numeric(0),
                          min_qval_all_ncomp = numeric(0), n_fdr_sig = integer(0), top_component = character(0),
                          top_or = numeric(0), stringsAsFactors = FALSE)
  utils::write.csv(empty_tau, file.path(RESULTS_DIR, "cca_tau-sensitivity.csv"), row.names = FALSE)
  quit(save = "no", status = 0)
}
comp_names <- paste0("CC", seq_len(NCOMP))

# Step 2B: load primary reference loadings and imputed covariate datasets
lo_m <- utils::read.csv(file.path(RESULTS_DIR, "cca_loadings_metabolomics.csv"), stringsAsFactors = FALSE)
lo_p <- utils::read.csv(file.path(RESULTS_DIR, "cca_loadings_protein.csv"), stringsAsFactors = FALSE)
ref_m <- as.matrix(lo_m[match(colnames(X_ws), lo_m$feature), comp_names, drop = FALSE])
ref_p <- as.matrix(lo_p[match(colnames(Y_ws), lo_p$feature), comp_names, drop = FALSE])
stopifnot(!anyNA(ref_m), !anyNA(ref_p))
ref_load <- concat_unit_block_loadings(ref_m, ref_p)
colnames(ref_load) <- comp_names
cat(sprintf("  NCOMP=%d, %d subjects, %d + %d features; primary CV-tuned tau=[%.4f, %.4f]\n",
            NCOMP, length(common_ids), ncol(X_ws), ncol(Y_ws),
            TAU_PRIM["metabolomics"], TAU_PRIM["protein"]))

imp_list <- epic_load_imputed_covariate_list(common_sample, id_col = "idepic_bio")

# ==============================================================================
# Stage 3: evaluate RGCCA across the tau grid
# Refit regularized RGCCA across fixed, analytical shrinkage, and dense
# covariance settings, align components via Hungarian matching, and compare
# associations.
# ==============================================================================

# Step 3A: construct tau evaluation grid
tau_ss_pairdiff <- c(
  pmin(0.95, pmax(0.02, estimate_tau_pairdiff(X_w, strata))),
  pmin(0.95, pmax(0.02, estimate_tau_pairdiff(Y_w, strata)))
)
eval_grid <- c(list(list(label = "cv_tuned_primary", tau_val = unname(TAU_PRIM),
                         note = "Primary CV-tuned regularized RGCCA")),
               lapply(TAU_GRID, function(tc) {
                 tv <- if (tc == "optimal") tau_ss_pairdiff else as.numeric(tc)
                 nt <- if (tc == "1") "Dense covariance / Tucker inter-battery PLS (not CCA)"
                       else if (tc == "optimal") "Matched-pair Schafer-Strimmer analytical shrinkage"
                       else "Fixed symmetric ridge regularization"
                 list(label = tc, tau_val = tv, note = nt)
               }))

# Step 3B: fit models, compute loading congruence, and run association tests
rows <- list()
for (item in eval_grid) {
  cat(sprintf("\n-- tau = %s (%s) --\n", item$label, item$note))
  tt <- Sys.time()
  fit <- fit_rgcca_safe(X_ws, Y_ws, ncomp = NCOMP, tau = item$tau_val,
                        scheme = "factorial", scale = FALSE)
  if (is.null(fit)) { cat("   FIT FAILED\n"); next }

  # match cumulative weights (astar) 1-to-1 against primary reference via Hungarian algorithm
  wm <- if (!is.null(fit$astar$metabolomics)) fit$astar$metabolomics else fit$a$metabolomics
  wp <- if (!is.null(fit$astar$protein))      fit$astar$protein      else fit$a$protein
  L  <- concat_unit_block_loadings(wm[, seq_len(NCOMP), drop = FALSE],
                                   wp[, seq_len(NCOMP), drop = FALSE])
  hm <- match_components_hungarian(t(ref_load) %*% L)

  ave <- as.numeric(fit$AVE$AVE_outer)[seq_len(NCOMP)]
  est_tau_vec <- extract_rgcca_tau(fit)
  est_tau_str <- paste(round(est_tau_vec, 4), collapse = "/")

  j_raw <- joint_block_scores(fit$Y$metabolomics[, seq_len(NCOMP), drop = FALSE],
                              fit$Y$protein[,      seq_len(NCOMP), drop = FALSE])
  j_mat <- matrix(NA_real_, nrow = nrow(j_raw), ncol = NCOMP, dimnames = list(rownames(X_ws), comp_names))
  for (k in seq_len(NCOMP)) j_mat[, k] <- standardize_within_pair(j_raw[, k], strata)$score

  lrt_res <- fit_omnibus_lrt_mi(imp_list, j_mat, comp_names, block_label = "joint")
  pe <- dplyr::bind_rows(lapply(comp_names, function(cc) {
    r <- fit_component_models_mi(common_sample, imp_list, j_mat[, cc], cc)
    r[r$model == "model_2", , drop = FALSE]
  }))
  pe$qval_all_ncomp <- stats::p.adjust(pe$pval, method = "BH")

  rows[[length(rows) + 1L]] <- data.frame(
    dataset                     = DATASET_NAME,
    tau                         = item$label,
    tau_estimated               = est_tau_str,
    method_note                 = item$note,
    ncomp                       = NCOMP,
    median_congruence_vs_primary = stats::median(hm$abs_cong),
    min_congruence_vs_primary    = min(hm$abs_cong),
    n_comp_congruence_ge_0.85    = sum(hm$abs_cong >= 0.85),
    n_comp_congruence_ge_0.95    = sum(hm$abs_cong >= 0.95),
    cum_ave_outer                = sum(ave),
    ave_comp1                    = ave[1L],
    omnibus_lrt_pval             = lrt_res$pval_omnibus_d3[1L],
    omnibus_lrt_pval_d2          = lrt_res$pval_omnibus_d2[1L],
    min_pval                     = min(pe$pval, na.rm = TRUE),
    min_qval_all_ncomp           = min(pe$qval_all_ncomp, na.rm = TRUE),
    n_fdr_sig                    = sum(pe$qval_all_ncomp < 0.05, na.rm = TRUE),
    top_component                = pe$component[which.min(pe$pval)],
    top_or                       = pe$or[which.min(pe$pval)],
    stringsAsFactors             = FALSE
  )
  cat(sprintf("   congruence vs primary: median %.3f (min %.3f, %d/%d >= 0.85) | omnibus D3 p=%.4f (D2 p=%.4f) | min q=%.4f | FDR-sig %d (%.1f min)\n",
              stats::median(hm$abs_cong), min(hm$abs_cong), sum(hm$abs_cong >= 0.85), NCOMP,
              lrt_res$pval_omnibus_d3[1L], lrt_res$pval_omnibus_d2[1L], min(pe$qval_all_ncomp, na.rm = TRUE),
              sum(pe$qval_all_ncomp < 0.05, na.rm = TRUE),
              as.numeric(difftime(Sys.time(), tt, units = "mins"))))
}

# Step 3C: save tau sensitivity summary table
res <- dplyr::bind_rows(rows)
out <- file.path(RESULTS_DIR, "cca_tau-sensitivity.csv")
utils::write.csv(res, out, row.names = FALSE)
cat(sprintf("\nWritten: %s\n\n", out))
print(res[, c("tau", "tau_estimated", "median_congruence_vs_primary", "cum_ave_outer",
              "omnibus_lrt_pval", "min_pval", "min_qval_all_ncomp", "n_fdr_sig")],
      row.names = FALSE, digits = 4)
cat(sprintf("\nElapsed: %.1f min\n# END: tau sensitivity complete.\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
