# src/001_data-processing/004_unify-overlap/001_unify-datasets.R
#
# Purpose:
#   Subset post-QC metabolomics (clustered-icc75, clustered-icc50) and
#   proteomics datasets to their exact shared complete 1:1 matched-pair cohort
#   so single-feature and multi-omics analyses evaluate identical participants.
#
# Run:
#   Interactive: Rscript src/001_data-processing/004_unify-overlap/001_unify-datasets.R
#   SLURM:       sbatch src/001_data-processing/004_unify-overlap/001_unify-datasets.sh
#
# Input:
#   analysis/001_data-processing/002_metabolomics/clustered-icc75/final.rds
#   analysis/001_data-processing/002_metabolomics/clustered-icc50/final.rds
#   analysis/001_data-processing/003_proteomics/final.rds
#
# Output:
#   analysis/001_data-processing/002_metabolomics/clustered-icc75/final.rds
#   analysis/001_data-processing/002_metabolomics/clustered-icc50/final.rds
#   analysis/001_data-processing/003_proteomics/final.rds
#   analysis/001_data-processing/004_unify-overlap/unification-summary.csv
#   analysis/001_data-processing/004_unify-overlap/unified-subject-ids.txt

rm(list = ls())

source("src/000_source.R")
source("src/000_functions.R")

# ==============================================================================
# Stage 1: load processed datasets and record pre-unification counts
# Validate input paths, load processed metabolomics and proteomics datasets,
# and capture pre-unification participant and matched-set counts.
# ==============================================================================

# Step 1A: configure paths and load processed datasets
OUT_DIR <- "analysis/001_data-processing/004_unify-overlap"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

paths <- list(
  "clustered-icc75" = "analysis/001_data-processing/002_metabolomics/clustered-icc75/final.rds",
  "clustered-icc50" = "analysis/001_data-processing/002_metabolomics/clustered-icc50/final.rds",
  "proteomics"      = "analysis/001_data-processing/003_proteomics/final.rds"
)
for (nm in names(paths)) {
  if (!file.exists(paths[[nm]])) stop("Missing processed dataset: ", paths[[nm]])
}

objs <- lapply(paths, readRDS)

# Step 1B: record pre-unification counts
cat("=== Pre-unification counts ===\n")
pre_stats <- lapply(names(objs), function(nm) {
  o <- objs[[nm]]
  n_s <- if (!is.null(o$n_subjects_pre_unify)) o$n_subjects_pre_unify else nrow(o$df)
  n_p <- if (!is.null(o$n_sets_pre_unify)) o$n_sets_pre_unify else dplyr::n_distinct(o$sample$match_caseset)
  cat(sprintf("  %-18s: current=%d subj (%d sets) | pre-unify=%d subj (%d sets) | features=%d\n",
              nm, nrow(o$df), dplyr::n_distinct(o$sample$match_caseset), n_s, n_p, ncol(o$df)))
  data.frame(
    dataset = nm,
    n_subjects_pre_unify = as.integer(n_s),
    n_sets_pre_unify     = as.integer(n_p),
    n_features           = as.integer(ncol(o$df)),
    stringsAsFactors     = FALSE
  )
})

# ==============================================================================
# Stage 2: compute unified matched-pair cohort
# Intersect participants across all three datasets and enforce complete 1:1
# matched-set integrity.
# ==============================================================================

# Step 2A: intersect subjects and verify matched-set completeness
common_raw <- Reduce(intersect, lapply(objs, function(o) rownames(o$df)))
cat(sprintf("\n3-way raw subject intersection: %d participants\n", length(common_raw)))

ref_sample <- objs[["clustered-icc75"]]$sample |>
  dplyr::mutate(idepic_bio = as.character(idepic_bio)) |>
  dplyr::filter(idepic_bio %in% common_raw)
ref_sample <- apply_exclusion_rule7(
  ref_sample,
  id_col = "idepic_bio", set_col = "match_caseset", outcome_col = "cncr_caco_clrt",
  label = "post-qc-unification"
)
unified_ids <- sort(unique(as.character(ref_sample$idepic_bio)))
n_unified_sets <- dplyr::n_distinct(ref_sample$match_caseset)
cat(sprintf("Unified complete matched cohort: %d participants in %d matched 1:1 sets\n\n",
            length(unified_ids), n_unified_sets))
stopifnot(length(unified_ids) == 2L * n_unified_sets)

# ==============================================================================
# Stage 3: subset datasets and write unification summary
# Subset each dataset's matrices and sample metadata to the unified participant
# order, save updated RDS files, and write unification summaries.
# ==============================================================================

# Step 3A: define dataset subsetting helper
subset_final <- function(o, keep_ids, pre_n_subj, pre_n_sets) {
  idx_df <- match(keep_ids, rownames(o$df))
  stopifnot(!anyNA(idx_df))
  o$df <- o$df[idx_df, , drop = FALSE]

  for (mfield in c("df_log_std", "df_npx_std", "df_imputed")) {
    if (!is.null(o[[mfield]])) {
      idx_m <- match(keep_ids, rownames(o[[mfield]]))
      stopifnot(!anyNA(idx_m))
      o[[mfield]] <- o[[mfield]][idx_m, , drop = FALSE]
    }
  }

  s <- o$sample
  id_col <- if ("idepic_bio" %in% names(s)) "idepic_bio" else "Idepic_Bio"
  idx_s <- match(keep_ids, as.character(s[[id_col]]))
  stopifnot(!anyNA(idx_s))
  o$sample <- s[idx_s, , drop = FALSE]
  rownames(o$sample) <- NULL

  o$n_subjects_pre_unify <- as.integer(pre_n_subj)
  o$n_sets_pre_unify     <- as.integer(pre_n_sets)
  o$n_subjects_unified   <- as.integer(length(keep_ids))
  o$n_sets_unified       <- as.integer(dplyr::n_distinct(o$sample$match_caseset))
  o$unified_to_overlap   <- TRUE
  o
}

# Step 3B: update datasets and export unification summary
summary_rows <- list()
for (i in seq_along(paths)) {
  nm <- names(paths)[i]
  ps <- pre_stats[[i]]
  updated <- subset_final(objs[[nm]], unified_ids, ps$n_subjects_pre_unify, ps$n_sets_pre_unify)
  saveRDS(updated, paths[[nm]])
  cat(sprintf("  Saved unified %s: %d subjects (%d sets) x %d features\n",
              nm, nrow(updated$df), updated$n_sets_unified, ncol(updated$df)))
  summary_rows[[i]] <- data.frame(
    dataset              = nm,
    n_subjects_pre_unify = ps$n_subjects_pre_unify,
    n_sets_pre_unify     = ps$n_sets_pre_unify,
    n_subjects_unified   = updated$n_subjects_unified,
    n_sets_unified       = updated$n_sets_unified,
    n_sets_dropped_unify = ps$n_sets_pre_unify - updated$n_sets_unified,
    n_features           = ps$n_features,
    stringsAsFactors     = FALSE
  )
}

sum_df <- do.call(rbind, summary_rows)
write.csv(sum_df, file.path(OUT_DIR, "unification-summary.csv"), row.names = FALSE)
writeLines(unified_ids, file.path(OUT_DIR, "unified-subject-ids.txt"))
cat("\nWrote unification summary to:", file.path(OUT_DIR, "unification-summary.csv"), "\n")
print(sum_df, row.names = FALSE)
cat("\n# END: Post-QC multi-omics unification complete.\n")
