# src/001_data-processing/002_metabolomics/002_build-combined-arms.R
#
# Purpose:
#   Combine preprocessed POS and NEG metabolomics feature matrices on shared
#   matched sets with polarity prefixes ("pos__", "neg__") as an intermediate
#   input for feature clustering.
#
# Run:
#   Interactive: Rscript src/001_data-processing/002_metabolomics/002_build-combined-arms.R
#
# Input:
#   analysis/001_data-processing/002_metabolomics/<pos|neg>-icc<50|75>/final.rds
#
# Output:
#   analysis/001_data-processing/002_metabolomics/combined-icc<50|75>/final.rds

rm(list = ls())

source("src/000_source.R")
source("src/000_functions.R")

# ==============================================================================
# Stage 1: setup and combined-arm builder
# Configure paths and define the helper that aligns POS and NEG metabolomics
# arms on shared complete matched sets.
# ==============================================================================

# Step 1A: configure root directory
ROOT_DIR <- "analysis/001_data-processing/002_metabolomics"

# Step 1B: define combined-arm builder
build_combined <- function(icc_threshold) {
  pos_name <- get_dataset_name("pos", "main", icc_threshold)
  neg_name <- get_dataset_name("neg", "main", icc_threshold)
  pos_final <- readRDS(file.path(ROOT_DIR, pos_name, "final.rds"))
  neg_final <- readRDS(file.path(ROOT_DIR, neg_name, "final.rds"))

  common_ids <- intersect(rownames(pos_final$df), rownames(neg_final$df))
  stopifnot(length(common_ids) > 0)

  sample_df <- pos_final$sample[as.character(pos_final$sample$idepic_bio) %in% common_ids, , drop = FALSE]
  sample_df$idepic_bio <- as.character(sample_df$idepic_bio)
  sample_df <- apply_exclusion_rule7(
    sample_df,
    id_col = "idepic_bio", set_col = "match_caseset", outcome_col = "cncr_caco_clrt",
    label = get_dataset_name("combined", "main", icc_threshold)
  )
  keep_ids <- intersect(common_ids, sample_df$idepic_bio)
  stopifnot(length(keep_ids) > 0)

  pos_df <- pos_final$df[keep_ids, , drop = FALSE]
  neg_df <- neg_final$df[keep_ids, , drop = FALSE]
  # prefix modes so identical <mz>@<rt> labels across polarities stay unique
  colnames(pos_df) <- paste0("pos__", colnames(pos_df))
  colnames(neg_df) <- paste0("neg__", colnames(neg_df))
  # re-standardize columns to mean 0 / SD 1 on the intersected sample set
  restandardize_df <- function(d) {
    out <- as.data.frame(lapply(d, function(x) {
      s <- stats::sd(x, na.rm = TRUE)
      if (!is.finite(s) || s == 0) rep(0, length(x)) else as.numeric((x - mean(x, na.rm = TRUE)) / s)
    }), check.names = FALSE, stringsAsFactors = FALSE)
    rownames(out) <- rownames(d)
    out
  }
  combined_df <- restandardize_df(cbind(pos_df, neg_df))

  combined_log_std <- NULL
  if (!is.null(pos_final$df_log_std) && !is.null(neg_final$df_log_std)) {
    pos_ls <- pos_final$df_log_std[keep_ids, , drop = FALSE]
    neg_ls <- neg_final$df_log_std[keep_ids, , drop = FALSE]
    colnames(pos_ls) <- paste0("pos__", colnames(pos_ls))
    colnames(neg_ls) <- paste0("neg__", colnames(neg_ls))
    combined_log_std <- restandardize_df(cbind(pos_ls, neg_ls))
  }

  sample_df <- sample_df[match(keep_ids, sample_df$idepic_bio), , drop = FALSE]
  rownames(sample_df) <- NULL
  stopifnot(identical(sample_df$idepic_bio, rownames(combined_df)))

  list(
    df = combined_df, df_log_std = combined_log_std,
    sample = sample_df, dataset_version = pos_final$dataset_version,
    mode = "combined", overlap_status = "main", icc_threshold = icc_threshold,
    dataset_name = get_dataset_name("combined", "main", icc_threshold),
    n_features_raw = pos_final$n_features_raw + neg_final$n_features_raw,
    source_note = sprintf("cbind of %s + %s, common subjects only, pos__/neg__ prefixed", pos_name, neg_name)
  )
}

# ==============================================================================
# Stage 2: build and save combined arms
# Construct and write the combined metabolomics intermediate datasets for both
# ICC thresholds.
# ==============================================================================

# Step 2A: build and write combined arms for ICC 0.50 and 0.75
for (icc_threshold in c(0.50, 0.75)) {
  icc_label <- if (icc_threshold == 0.50) "icc50" else "icc75"
  cat(sprintf("\n==================== %s ====================\n", icc_label))

  combined_final <- build_combined(icc_threshold)
  combined_dir <- file.path(ROOT_DIR, combined_final$dataset_name)
  dir.create(combined_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(combined_final, file.path(combined_dir, "final.rds"))
  cat(sprintf("  Written: %s (%d subjects x %d features)\n",
              file.path(combined_dir, "final.rds"),
              nrow(combined_final$df), ncol(combined_final$df)))
}

cat("\n# END: combined metabolomics arms built for both ICC thresholds.\n")
cat("# NEXT: 003_cluster-features.R, then 004_build-clustered-arms.R\n")
