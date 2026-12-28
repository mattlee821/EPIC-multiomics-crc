# src/003_multi-omics/002_CCA/004_cca-analysis.R
#
# Purpose:
#   Fit within-pair CV-tuned regularized RGCCA between metabolomics and
#   proteomics blocks, export standardized scores, cumulative loadings,
#   cross-loadings, and PC1 diagnostics, and run Rubin-pooled conditional
#   logistic regression associations across all selected components.
#
# Run:
#   Interactive: MODE=clustered ICC_THRESHOLD=0.75 Rscript src/003_multi-omics/002_CCA/004_cca-analysis.R
#   SLURM:       sbatch src/003_multi-omics/002_CCA/004_cca-analysis.sh
#
# Input:
#   analysis/001_data-processing/002_metabolomics/<dataset>/final.rds
#   analysis/001_data-processing/003_proteomics/final.rds
#   analysis/001_data-processing/001_multiomics-overlap/covariates-imputed-mids.rds
#   analysis/003_multi-omics/002_CCA/<dataset>/cca-component-selection_recommended-ncomp.csv
#
# Output:
#   analysis/003_multi-omics/002_CCA/<dataset>/models/cca.rds
#   analysis/003_multi-omics/002_CCA/<dataset>/results/cca_variance-explained.csv
#   analysis/003_multi-omics/002_CCA/<dataset>/results/cca_scores.csv
#   analysis/003_multi-omics/002_CCA/<dataset>/results/cca_scores_metabolomics.csv
#   analysis/003_multi-omics/002_CCA/<dataset>/results/cca_scores_protein.csv
#   analysis/003_multi-omics/002_CCA/<dataset>/results/cca_scores_pooled-projected.csv
#   analysis/003_multi-omics/002_CCA/<dataset>/results/cca_loadings_metabolomics.csv
#   analysis/003_multi-omics/002_CCA/<dataset>/results/cca_loadings_protein.csv
#   analysis/003_multi-omics/002_CCA/<dataset>/results/cca_cross-loadings_metabolomics.csv
#   analysis/003_multi-omics/002_CCA/<dataset>/results/cca_cross-loadings_protein.csv
#   analysis/003_multi-omics/002_CCA/<dataset>/results/cca_pc1-cosine.csv
#   analysis/003_multi-omics/002_CCA/<dataset>/results/cca_omnibus-lrt.csv
#   analysis/003_multi-omics/002_CCA/<dataset>/results/cca_point-estimates.csv
#   analysis/003_multi-omics/002_CCA/<dataset>/results/cca_point-estimates-full.csv
#   analysis/003_multi-omics/002_CCA/<dataset>/results/cca_block-estimates.csv
#   analysis/003_multi-omics/002_CCA/<dataset>/results/cca_point-estimates-quartiles.csv
#   analysis/003_multi-omics/002_CCA/<dataset>/tables/cca-summary.csv

rm(list = ls())
set.seed(821)

source("src/000_source.R")
source("src/000_functions.R")
source("src/003_multi-omics/002_CCA/cca-helpers.R")
source("src/003_multi-omics/component-clogit-models.R")

# ==============================================================================
# Stage 1: setup and output directories
# Parse runtime parameters and create model, results, and table output
# directories.
# ==============================================================================

# Step 1A: parse environment configuration and create output directories
MODE          <- tolower(Sys.getenv("MODE", unset = "clustered"))
ICC_THRESHOLD <- as.numeric(Sys.getenv("ICC_THRESHOLD", unset = "0.75"))
stopifnot(MODE %in% c("pos", "neg", "combined", "clustered"))

DATASET_NAME <- get_dataset_name(MODE, "main", ICC_THRESHOLD)
cat(sprintf("DATASET_NAME (metabolomics block) = '%s'\n", DATASET_NAME))

PROTEIN_DIR <- "analysis/001_data-processing/003_proteomics"
OUT_DIR     <- file.path("analysis/003_multi-omics/002_CCA", DATASET_NAME)
MODELS_DIR  <- file.path(OUT_DIR, "models")
RESULTS_DIR <- file.path(OUT_DIR, "results")
TABLES_DIR  <- file.path(OUT_DIR, "tables")
for (d in c(MODELS_DIR, RESULTS_DIR, TABLES_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# Stage 2: load data and within-pair decomposition
# Load metabolomics and proteomics blocks, restrict to complete matched sets,
# apply within-pair decomposition, and read selected RGCCA hyperparameters.
# ==============================================================================

# Step 2A: load blocks and align complete matched sets
cat("\n-- Step 1: load metabolomics + proteomics (Aim 2 MAR-imputed) & within-pair decompose --\n")
stopifnot(file.exists(file.path(PROTEIN_DIR, "final.rds")))
metab_final   <- load_metabolomics_block(MODE, ICC_THRESHOLD)
protein_final <- load_proteomics_block(for_aim2 = TRUE, prot_path = file.path(PROTEIN_DIR, "final.rds"))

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
stopifnot(identical(rownames(X_pool), common_sample$idepic_bio),
          identical(rownames(Y_pool), common_sample$idepic_bio))

# Step 2B: apply within-pair decomposition and unit-SD scaling
X_w <- within_pair_decompose(X_pool, strata)
Y_w <- within_pair_decompose(Y_pool, strata)
scale_cols_safe_info <- function(M) {
  sds <- apply(M, 2L, stats::sd, na.rm = TRUE)
  sds[!is.finite(sds) | sds == 0] <- 1
  out <- scale(M, center = TRUE, scale = sds)
  attributes(out)[c("scaled:center", "scaled:scale")] <- NULL
  list(mat = out, sds = sds)
}
sx_w <- scale_cols_safe_info(X_w)
sy_w <- scale_cols_safe_info(Y_w)
X_ws <- sx_w$mat
Y_ws <- sy_w$mat

cat(sprintf("  Common matched cohort: %d subjects (%d matched sets) | metab p=%d | protein p=%d\n",
            length(common_ids), dplyr::n_distinct(strata), ncol(X_ws), ncol(Y_ws)))

# Step 2C: load selected component count and tau
NCOMP <- read_recommended_ncomp("cca", DATASET_NAME,
  n_features_metab = ncol(X_ws), n_features_protein = ncol(Y_ws),
  n_subjects = length(common_ids), allow_zero = TRUE)
TAU_OPT <- read_recommended_tau(DATASET_NAME)

if (NCOMP == 0L) {
  cat("  NCOMP = 0 (no CCA components exceeded the permutation null) -- writing empty/null summaries and exiting cleanly.\n")
  empty_pe <- data.frame(component = character(0), model = character(0), n = integer(0), nevent = integer(0),
                         beta = numeric(0), se = numeric(0), or = numeric(0), or_lower = numeric(0), or_upper = numeric(0),
                         pval = numeric(0), fmi = numeric(0), warn = character(0), qval = numeric(0), qval_all_ncomp = numeric(0),
                         mode = character(0), arm = character(0), dataset_name = character(0), stringsAsFactors = FALSE)
  utils::write.csv(empty_pe, file.path(RESULTS_DIR, "cca_point-estimates.csv"), row.names = FALSE)
  utils::write.csv(empty_pe, file.path(RESULTS_DIR, "cca_point-estimates-full.csv"), row.names = FALSE)
  utils::write.csv(data.frame(score_block = character(0), n_components = integer(0), pval_omnibus_d3 = numeric(0),
                              pval_omnibus_d2 = numeric(0), method = character(0), dataset_name = character(0)),
                   file.path(RESULTS_DIR, "cca_omnibus-lrt.csv"), row.names = FALSE)
  utils::write.csv(data.frame(component = character(0), score_block = character(0), model = character(0),
                              or = numeric(0), pval = numeric(0), qval = numeric(0), dataset_name = character(0)),
                   file.path(RESULTS_DIR, "cca_block-estimates.csv"), row.names = FALSE)
  utils::write.csv(data.frame(component = character(0), term = character(0), or = numeric(0), pval = numeric(0)),
                   file.path(RESULTS_DIR, "cca_point-estimates-quartiles.csv"), row.names = FALSE)
  summary_df <- data.frame(
    dataset_name = DATASET_NAME, mode = toupper(MODE), icc_threshold = ICC_THRESHOLD,
    within_pair_decomposed = TRUE, tau_metabolomics = unname(TAU_OPT["metabolomics"]),
    tau_protein = unname(TAU_OPT["protein"]), rgcca_init = "svd", rgcca_scale_block = "FALSE",
    n_subjects = length(common_ids), n_matched_sets = dplyr::n_distinct(strata),
    n_features_metabolomics = ncol(X_ws), n_features_protein = ncol(Y_ws),
    n_components = 0L, cumvar_outer_at_ncomp = 0, cumvar_metabolomics_at_ncomp = 0, cumvar_protein_at_ncomp = 0,
    omnibus_lrt_pval = NA_real_, omnibus_lrt_pval_d2 = NA_real_, n_fdr_q05 = 0L,
    min_pval = NA_real_, min_qval = NA_real_, dataset_version = metab_final$dataset_version,
    stringsAsFactors = FALSE
  )
  utils::write.csv(summary_df, file.path(TABLES_DIR, "cca-summary.csv"), row.names = FALSE)
  cat(sprintf("\n# END: regularized RGCCA analysis complete (NCOMP = 0) for DATASET=%s.\n", DATASET_NAME))
  quit(save = "no", status = 0)
}
stopifnot(length(common_ids) > NCOMP * 2L)
comp_names <- paste0("CC", seq_len(NCOMP))

# ==============================================================================
# Stage 3: fit regularized RGCCA and export structure outputs
# Fit two-block regularized RGCCA, save the fitted model and variance explained,
# and export standardized scores, cumulative loadings, cross-loadings, and PC1
# diagnostics.
# ==============================================================================

# Step 3A: fit regularized RGCCA and write variance explained
cat(sprintf("\n-- Step 2: fit regularized RGCCA (NCOMP=%d, tau=[%.4f, %.4f], init='svd', scale_block=FALSE) --\n",
            NCOMP, TAU_OPT["metabolomics"], TAU_OPT["protein"]))
cca_fit <- fit_rgcca_safe(
  X = X_ws, Y = Y_ws,
  ncomp = NCOMP, tau = unname(TAU_OPT),
  scheme = "factorial", scale = FALSE
)
if (is.null(cca_fit)) stop("RGCCA production fit failed for ", DATASET_NAME)

cumvar_metab   <- cumsum(as.numeric(cca_fit$AVE$AVE_X$metabolomics)[seq_len(NCOMP)])
cumvar_protein <- cumsum(as.numeric(cca_fit$AVE$AVE_X$protein)[seq_len(NCOMP)])
cumvar_outer   <- cumsum(as.numeric(cca_fit$AVE$AVE_outer)[seq_len(NCOMP)])
cat(sprintf("  Cumulative AVE_outer across %d components: %s\n",
            NCOMP, paste(round(cumvar_outer, 3), collapse = ", ")))
saveRDS(cca_fit, file.path(MODELS_DIR, "cca.rds"))

ave_df <- data.frame(
  component        = comp_names,
  ave_outer        = as.numeric(cca_fit$AVE$AVE_outer)[seq_len(NCOMP)],
  ave_metabolomics = as.numeric(cca_fit$AVE$AVE_X$metabolomics)[seq_len(NCOMP)],
  ave_protein      = as.numeric(cca_fit$AVE$AVE_X$protein)[seq_len(NCOMP)],
  cum_ave_outer    = cumvar_outer,
  dataset_name     = DATASET_NAME,
  stringsAsFactors = FALSE
)
utils::write.csv(ave_df, file.path(RESULTS_DIR, "cca_variance-explained.csv"), row.names = FALSE)

# Step 3B: export within-pair standardized joint and block scores
cat("\n-- Step 3: export scores (within-pair SD scaled), cumulative loadings (astar), cross-loadings & PC1 cosine --\n")
Zx_raw <- cca_fit$Y$metabolomics[, seq_len(NCOMP), drop = FALSE]
Zy_raw <- cca_fit$Y$protein[,      seq_len(NCOMP), drop = FALSE]
joint_raw <- joint_block_scores(Zx_raw, Zy_raw)

std_matrix_wp <- function(M, st, cnames) {
  out <- matrix(NA_real_, nrow = nrow(M), ncol = ncol(M), dimnames = list(rownames(M), cnames))
  sds <- numeric(ncol(M)); names(sds) <- cnames
  for (k in seq_len(ncol(M))) {
    s <- standardize_within_pair(M[, k], st)
    out[, k] <- s$score
    sds[k]   <- s$sd_within
  }
  list(mat = out, sd_raw = sds)
}

sc_joint <- std_matrix_wp(joint_raw, strata, comp_names)
sc_metab <- std_matrix_wp(Zx_raw,    strata, comp_names)
sc_prot  <- std_matrix_wp(Zy_raw,    strata, comp_names)

write_score_csv <- function(mat, fname) {
  d <- data.frame(idepic_bio = rownames(mat), mat, check.names = FALSE, stringsAsFactors = FALSE)
  utils::write.csv(d, file.path(RESULTS_DIR, fname), row.names = FALSE)
}
write_score_csv(sc_joint$mat, "cca_scores.csv")
write_score_csv(sc_metab$mat, "cca_scores_metabolomics.csv")
write_score_csv(sc_prot$mat,  "cca_scores_protein.csv")

# Step 3C: export cumulative loadings, cross-loadings, and PC1 cosines
# export cumulative weights (astar) as canonical loadings
w_m <- if (!is.null(cca_fit$astar$metabolomics)) cca_fit$astar$metabolomics else cca_fit$a$metabolomics
w_p <- if (!is.null(cca_fit$astar$protein))      cca_fit$astar$protein      else cca_fit$a$protein
w_m <- w_m[, seq_len(NCOMP), drop = FALSE]; rownames(w_m) <- colnames(X_ws); colnames(w_m) <- comp_names
w_p <- w_p[, seq_len(NCOMP), drop = FALSE]; rownames(w_p) <- colnames(Y_ws); colnames(w_p) <- comp_names

write_feat_mat <- function(mat, fname) {
  d <- data.frame(feature = rownames(mat), mat, check.names = FALSE, stringsAsFactors = FALSE)
  utils::write.csv(d, file.path(RESULTS_DIR, fname), row.names = FALSE)
}
write_feat_mat(w_m, "cca_loadings_metabolomics.csv")
write_feat_mat(w_p, "cca_loadings_protein.csv")

cl <- compute_cross_loadings(X_ws, Y_ws, Zx_raw, Zy_raw, comp_names = comp_names)
write_feat_mat(cl$cross_metabolomics, "cca_cross-loadings_metabolomics.csv")
write_feat_mat(cl$cross_protein,      "cca_cross-loadings_protein.csv")

pc1_df <- data.frame(
  component            = comp_names,
  pc1_cos_metabolomics = as.numeric(pc1_cosine_similarity(X_ws, w_m)),
  pc1_cos_protein      = as.numeric(pc1_cosine_similarity(Y_ws, w_p)),
  in_sample_block_cor  = vapply(seq_len(NCOMP), function(k) stats::cor(Zx_raw[, k], Zy_raw[, k]), numeric(1)),
  dataset_name         = DATASET_NAME,
  stringsAsFactors     = FALSE
)
utils::write.csv(pc1_df, file.path(RESULTS_DIR, "cca_pc1-cosine.csv"), row.names = FALSE)

# ==============================================================================
# Stage 4: conditional logistic regression association analyses
# Run Rubin-pooled conditional logistic regression across MICE-RF imputations
# for the global omnibus LRT, joint and block-specific models, and quartiles.
# ==============================================================================

# Step 4A: load imputed covariate datasets and run global omnibus LRT
cat("\n-- Step 4: Unscreened Aim 2 association (Omnibus K-df LRT + Rubin-pooled Model 2 across all K) --\n")
imp_list <- epic_load_imputed_covariate_list(common_sample, id_col = "idepic_bio")
cat(sprintf("  Loaded m = %d MICE-RF imputed covariate datasets.\n", length(imp_list)))

lrt_df <- dplyr::bind_rows(
  fit_omnibus_lrt_mi(imp_list, sc_joint$mat, comp_names, block_label = "joint"),
  fit_omnibus_lrt_mi(imp_list, sc_metab$mat, comp_names, block_label = "metabolomics"),
  fit_omnibus_lrt_mi(imp_list, sc_prot$mat,  comp_names, block_label = "protein")
)
lrt_df$method       <- "CCA"
lrt_df$dataset_name <- DATASET_NAME
utils::write.csv(lrt_df, file.path(RESULTS_DIR, "cca_omnibus-lrt.csv"), row.names = FALSE)
cat("  Global K-df omnibus LRT (Model 2 + Comp_1..K vs Model 2, exact Meng-Rubin D3 + D2):\n")
print(lrt_df[, c("score_block", "n_components", "median_lrt_stat", "d3_f_stat", "pval_omnibus_d3", "pval_omnibus_d2")], row.names = FALSE)

# Step 4B: fit joint and block-specific component models
pe_full <- dplyr::bind_rows(lapply(comp_names, function(comp) {
  fit_component_full_mi(common_sample, imp_list, sc_joint$mat[, comp], comp)
}))
pe_full$mode         <- toupper(MODE)
pe_full$arm          <- "CCA"
pe_full$dataset_name <- DATASET_NAME
pe_full$score_sd_raw <- unname(sc_joint$sd_raw[pe_full$component])
pe_full$qval         <- NA_real_
for (m_nm in unique(pe_full$model)) {
  idx_m <- pe_full$model == m_nm
  pe_full$qval[idx_m] <- stats::p.adjust(pe_full$pval[idx_m], method = "BH")
}
utils::write.csv(pe_full, file.path(RESULTS_DIR, "cca_point-estimates-full.csv"), row.names = FALSE)

pe <- pe_full[pe_full$model == "model_2", , drop = FALSE]
pe$qval_all_ncomp <- pe$qval
pe <- pe[order(pe$pval), ]
rownames(pe) <- NULL
utils::write.csv(pe, file.path(RESULTS_DIR, "cca_point-estimates.csv"), row.names = FALSE)
cat("\n  Unscreened Model 2 (Adjusted + BMI, Rubin-pooled, ALL K joint components):\n")
print(pe[, c("component", "or", "or_lower", "or_upper", "pval", "qval", "fmi")], row.names = FALSE)

block_rows <- list()
for (blk in list(list(lbl = "metabolomics", sc = sc_metab), list(lbl = "protein", sc = sc_prot))) {
  b_df <- dplyr::bind_rows(lapply(comp_names, function(comp) {
    r <- fit_component_models_mi(common_sample, imp_list, blk$sc$mat[, comp], comp)
    r[r$model == "model_2", , drop = FALSE]
  }))
  b_df$score_block  <- blk$lbl
  b_df$score_sd_raw <- unname(blk$sc$sd_raw[b_df$component])
  b_df$qval         <- stats::p.adjust(b_df$pval, method = "BH")
  b_df$dataset_name <- DATASET_NAME
  block_rows[[length(block_rows) + 1L]] <- b_df
}
mut_df <- dplyr::bind_rows(lapply(comp_names, function(comp) {
  fit_component_mutually_adjusted_mi(imp_list, sc_metab$mat[, comp], sc_prot$mat[, comp], comp)
}))
mut_df$score_sd_raw <- ifelse(
  mut_df$score_block == "metabolomics_mutually_adjusted",
  unname(sc_metab$sd_raw[mut_df$component]),
  unname(sc_prot$sd_raw[mut_df$component])
)
mut_df$qval <- NA_real_
for (sb_lbl in unique(mut_df$score_block)) {
  ix <- mut_df$score_block == sb_lbl
  mut_df$qval[ix] <- stats::p.adjust(mut_df$pval[ix], method = "BH")
}
mut_df$dataset_name <- DATASET_NAME
block_pe <- dplyr::bind_rows(c(block_rows, list(mut_df)))
utils::write.csv(block_pe, file.path(RESULTS_DIR, "cca_block-estimates.csv"), row.names = FALSE)

# Step 4C: project participant-level scores and fit control-based quartile models
# project uncentered participant matrices onto within-pair weights for control quartile cutpoints
X_pool_s <- scale(X_pool, center = colMeans(X_pool, na.rm = TRUE), scale = sx_w$sds)
Y_pool_s <- scale(Y_pool, center = colMeans(Y_pool, na.rm = TRUE), scale = sy_w$sds)
Zx_pool  <- X_pool_s %*% w_m
Zy_pool  <- Y_pool_s %*% w_p
colnames(Zx_pool) <- colnames(Zy_pool) <- comp_names
rownames(Zx_pool) <- rownames(Zy_pool) <- rownames(X_pool)
joint_pool <- matrix(NA_real_, nrow = nrow(X_pool), ncol = NCOMP, dimnames = list(rownames(X_pool), comp_names))
for (k in seq_len(NCOMP)) {
  sx_k <- stats::sd(Zx_raw[, k], na.rm = TRUE); if (!is.finite(sx_k) || sx_k == 0) sx_k <- 1
  sy_k <- stats::sd(Zy_raw[, k], na.rm = TRUE); if (!is.finite(sy_k) || sy_k == 0) sy_k <- 1
  joint_pool[, k] <- 0.5 * (Zx_pool[, k] / sx_k + Zy_pool[, k] / sy_k)
}
write_score_csv(joint_pool, "cca_scores_pooled-projected.csv")

pe_q <- dplyr::bind_rows(lapply(comp_names, function(comp) {
  fit_component_quantiles_mi(common_sample, imp_list, joint_pool[, comp], comp, k = 4L)
}))
if (!is.null(pe_q) && nrow(pe_q) > 0L) {
  pe_q$mode <- toupper(MODE); pe_q$arm <- "CCA"; pe_q$dataset_name <- DATASET_NAME
}
utils::write.csv(pe_q, file.path(RESULTS_DIR, "cca_point-estimates-quartiles.csv"), row.names = FALSE)

# ==============================================================================
# Stage 5: write dataset summary table
# Aggregate cohort dimensions, variance explained, and primary association
# metrics into the per-dataset summary table.
# ==============================================================================

# Step 5A: compile and save summary table
lrt_joint <- lrt_df[lrt_df$score_block == "joint", , drop = FALSE]
summary_df <- data.frame(
  dataset_name                 = DATASET_NAME,
  mode                         = toupper(MODE),
  icc_threshold                = ICC_THRESHOLD,
  within_pair_decomposed       = TRUE,
  tau_metabolomics             = unname(TAU_OPT["metabolomics"]),
  tau_protein                  = unname(TAU_OPT["protein"]),
  rgcca_init                   = "svd",
  rgcca_scale_block            = "FALSE",
  n_subjects                   = length(common_ids),
  n_matched_sets               = dplyr::n_distinct(strata),
  n_features_metabolomics      = ncol(X_ws),
  n_features_protein           = ncol(Y_ws),
  n_components                 = NCOMP,
  cumvar_outer_at_ncomp        = cumvar_outer[NCOMP],
  cumvar_metabolomics_at_ncomp = cumvar_metab[NCOMP],
  cumvar_protein_at_ncomp      = cumvar_protein[NCOMP],
  omnibus_lrt_pval             = lrt_joint$pval_omnibus_d3[1L],
  omnibus_lrt_pval_d2          = lrt_joint$pval_omnibus_d2[1L],
  n_fdr_q05                    = sum(pe$qval < 0.05, na.rm = TRUE),
  min_pval                     = min(pe$pval, na.rm = TRUE),
  min_qval                     = min(pe$qval, na.rm = TRUE),
  dataset_version              = metab_final$dataset_version,
  stringsAsFactors             = FALSE
)
utils::write.csv(summary_df, file.path(TABLES_DIR, "cca-summary.csv"), row.names = FALSE)
cat(sprintf("\n  Written: %s\n", file.path(TABLES_DIR, "cca-summary.csv")))
cat(sprintf("\n# END: within-pair regularized RGCCA analysis complete for DATASET=%s (%d components).\n", DATASET_NAME, NCOMP))
