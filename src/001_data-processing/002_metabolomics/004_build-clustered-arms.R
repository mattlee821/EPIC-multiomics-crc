# src/001_data-processing/002_metabolomics/004_build-clustered-arms.R
#
# Purpose:
#   Reduce combined metabolomics feature matrices to one representative feature
#   per co-elution cluster to build the primary (ICC >= 0.75) and sensitivity
#   (ICC >= 0.50) clustered metabolomics analysis arms.
#
# Run:
#   Interactive: Rscript src/001_data-processing/002_metabolomics/004_build-clustered-arms.R
#
# Input:
#   analysis/001_data-processing/002_metabolomics/combined-icc<50|75>/final.rds
#   analysis/001_data-processing/002_metabolomics/feature-cluster-assignments_icc<50|75>.csv
#
# Output:
#   analysis/001_data-processing/002_metabolomics/clustered-icc<50|75>/final.rds

rm(list = ls())

source("src/000_source.R")
source("src/000_functions.R")

# ==============================================================================
# Stage 1: setup and clustered-arm builder
# Configure paths and define the helper that subsets combined metabolomics
# matrices to one representative feature per cluster.
# ==============================================================================

# Step 1A: configure root directory
ROOT_DIR <- "analysis/001_data-processing/002_metabolomics"

# Step 1B: define clustered-arm builder
build_clustered <- function(combined_final, icc_threshold) {
  icc_label <- if (icc_threshold == 0.50) "icc50" else "icc75"

  cluster_path <- file.path(ROOT_DIR, sprintf("feature-cluster-assignments_%s.csv", icc_label))
  if (!file.exists(cluster_path)) {
    stop(sprintf("%s not found -- run 003_cluster-features.R first", cluster_path))
  }
  clusters <- utils::read.csv(cluster_path, stringsAsFactors = FALSE)

  reps <- unique(clusters$representative_feature[as.logical(clusters$is_representative)])
  cat(sprintf("  %d representative features in cluster file\n", length(reps)))

  combined_cols <- colnames(combined_final$df)
  if (!setequal(clusters$feature_id, combined_cols)) {
    stop(sprintf(paste0(
      "Cluster file feature universe does not match combined arm (%d in cluster file vs %d in combined arm; ",
      "%d extra, %d missing).\n  Rerun 003_cluster-features.R to sync with combined-%s."),
      length(unique(clusters$feature_id)), length(combined_cols),
      length(setdiff(clusters$feature_id, combined_cols)),
      length(setdiff(combined_cols, clusters$feature_id)), icc_label))
  }
  missing_reps <- setdiff(reps, combined_cols)
  if (length(missing_reps) > 0) {
    stop(sprintf(paste0("%d representative feature(s) are not columns of the combined arm, e.g. %s.\n",
                        "  The cluster file and the combined arm are out of sync -- rerun ",
                        "002_build-combined-arms.R then 003_cluster-features.R."),
                 length(missing_reps), paste(utils::head(missing_reps, 3), collapse = ", ")))
  }

  # keep representatives in combined-arm column order rather than cluster order
  matched_cols <- combined_cols[combined_cols %in% reps]
  clustered_df <- combined_final$df[, matched_cols, drop = FALSE]
  clustered_log_std <- if (!is.null(combined_final$df_log_std)) {
    combined_final$df_log_std[, matched_cols, drop = FALSE]
  } else NULL

  n_pos <- sum(grepl("^pos__", matched_cols))
  cat(sprintf("  %d clusters -> %d features retained (%d POS, %d NEG), from %d combined features\n",
              length(reps), length(matched_cols), n_pos, length(matched_cols) - n_pos,
              length(combined_cols)))

  list(
    df = clustered_df, df_log_std = clustered_log_std,
    sample = combined_final$sample,
    dataset_version = combined_final$dataset_version,
    mode = "clustered", overlap_status = "main", icc_threshold = icc_threshold,
    dataset_name = get_dataset_name("clustered", "main", icc_threshold),
    n_clusters_source_file = length(reps), n_unmatched = 0L,
    source_note = sprintf("combined-%s reduced to 1 representative feature/cluster, from %s",
                          icc_label, basename(cluster_path))
  )
}

# ==============================================================================
# Stage 2: build and save clustered arms
# Construct and write the clustered metabolomics analysis arms for both ICC
# thresholds.
# ==============================================================================

# Step 2A: build and write clustered arms for ICC 0.50 and 0.75
for (icc_threshold in c(0.50, 0.75)) {
  icc_label <- if (icc_threshold == 0.50) "icc50" else "icc75"
  cat(sprintf("\n==================== %s ====================\n", icc_label))

  combined_path <- file.path(ROOT_DIR, get_dataset_name("combined", "main", icc_threshold), "final.rds")
  if (!file.exists(combined_path)) {
    stop(sprintf("%s not found -- run 002_build-combined-arms.R first", combined_path))
  }
  combined_final <- readRDS(combined_path)

  clustered_final <- build_clustered(combined_final, icc_threshold)
  clustered_dir <- file.path(ROOT_DIR, clustered_final$dataset_name)
  dir.create(clustered_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(clustered_final, file.path(clustered_dir, "final.rds"))
  cat(sprintf("  Written: %s (%d subjects x %d features)\n",
              file.path(clustered_dir, "final.rds"),
              nrow(clustered_final$df), ncol(clustered_final$df)))
}

cat("\n# END: clustered metabolomics arms built for both ICC thresholds.\n")
