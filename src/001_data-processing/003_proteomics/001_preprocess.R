# src/001_data-processing/003_proteomics/001_preprocess.R
#
# Purpose:
#   Preprocess Olink Explore proteomics data: apply cell-wise QC/assay-warning
#   masking, audit per-plate below-LOD observations, deduplicate multi-panel
#   control assays, filter high-missingness features and PCA-LOF sample
#   outliers, and produce aligned non-imputed (Aim 1), MAR-imputed (Aim 2), and
#   native-NPX standardized matrices.
#
# Run:
#   Interactive: Rscript src/001_data-processing/003_proteomics/001_preprocess.R
#   SLURM:       sbatch src/001_data-processing/003_proteomics/001_preprocess.sh
#
# Input:
#   analysis/001_data-processing/003_proteomics/cohort.rds
#
# Output:
#   analysis/001_data-processing/003_proteomics/final.rds
#   analysis/001_data-processing/003_proteomics/intermediate/raw.rds
#   analysis/001_data-processing/003_proteomics/intermediate/post-qc.rds
#   analysis/001_data-processing/003_proteomics/intermediate/lod-summary.csv
#   analysis/001_data-processing/003_proteomics/intermediate/multipanel-dedup-audit.csv
#   analysis/001_data-processing/003_proteomics/intermediate/outlier-pca-lof-plots.rds
#   analysis/001_data-processing/003_proteomics/intermediate/final-invrank.rds
#   analysis/001_data-processing/003_proteomics/intermediate/final-aim2-imputed.rds
#   analysis/001_data-processing/003_proteomics/intermediate/final-npx-std.rds

rm(list = ls())
set.seed(821)

source("src/000_source.R")
source("src/000_functions.R")

# ==============================================================================
# Stage 1: setup and helper functions
# Configure preprocessing thresholds and paths, and define standardization and
# multi-panel deduplication helpers.
# ==============================================================================

# Step 1A: configure output directories and parameters
OUT_DIR          <- "analysis/001_data-processing/003_proteomics"
INTERMEDIATE_DIR <- file.path(OUT_DIR, "intermediate")
dir.create(INTERMEDIATE_DIR, recursive = TRUE, showWarnings = FALSE)

MISSING_PCT_FEATURE <- 0.80
MISSING_PCT_SAMPLE  <- 0.80
AIM2_MAX_MISSING    <- as.numeric(Sys.getenv("AIM2_MAX_MISSING", unset = "0.20"))
RF_NTREE            <- suppressWarnings(as.integer(Sys.getenv("RF_NTREE",   unset = "100")))
RF_MAXITER          <- suppressWarnings(as.integer(Sys.getenv("RF_MAXITER", unset = "10")))
if (is.na(RF_NTREE)   || RF_NTREE   < 5L) RF_NTREE   <- 100L
if (is.na(RF_MAXITER) || RF_MAXITER < 1L) RF_MAXITER <- 10L

N_THREADS <- suppressWarnings(as.integer(Sys.getenv("N_THREADS", unset = Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))))
if (is.na(N_THREADS) || N_THREADS < 1L) N_THREADS <- 1L

# Step 1B: define standardization and multi-panel deduplication helpers
invrank_standardize_preserve_na <- function(mat) {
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

centre_scale_preserve_na <- function(mat) {
  out <- as.data.frame(lapply(mat, function(x) {
    ok <- is.finite(x)
    res <- rep(NA_real_, length(x))
    if (sum(ok) >= 2L) {
      s <- stats::sd(x[ok])
      res[ok] <- if (is.na(s) || s == 0) rep(0, sum(ok)) else as.numeric((x[ok] - mean(x[ok])) / s)
    } else if (sum(ok) == 1L) {
      res[ok] <- 0
    }
    res
  }), check.names = FALSE, stringsAsFactors = FALSE)
  rownames(out) <- rownames(mat)
  out
}

# deduplicate multi-panel control proteins by averaging z-scored panel copies
deduplicate_multipanel_zavg <- function(df_num, prot_cols_all) {
  cols_sorted <- sort(prot_cols_all)
  assays      <- sub("^[^_]+_", "", cols_sorted)
  groups      <- split(cols_sorted, assays)

  out_list   <- list()
  audit_rows <- list()
  dropped    <- character(0)

  for (assay in names(groups)) {
    g_cols <- groups[[assay]]
    if (length(g_cols) == 1L) {
      out_list[[g_cols]] <- df_num[[g_cols]]
    } else {
      sub_mat <- as.matrix(df_num[, g_cols, drop = FALSE])
      cm <- suppressWarnings(stats::cor(sub_mat, use = "pairwise.complete.obs", method = "pearson"))
      upper_r <- cm[upper.tri(cm)]
      z_mat <- apply(sub_mat, 2, function(v) {
        ok <- is.finite(v)
        res <- rep(NA_real_, length(v))
        if (sum(ok) >= 2L) {
          s <- stats::sd(v[ok])
          res[ok] <- if (is.na(s) || s == 0) rep(0, sum(ok)) else (v[ok] - mean(v[ok])) / s
        }
        res
      })
      if (is.null(dim(z_mat))) z_mat <- matrix(z_mat, ncol = length(g_cols))
      avg_z <- apply(z_mat, 1, function(row_v) {
        if (all(!is.finite(row_v))) NA_real_ else mean(row_v, na.rm = TRUE)
      })
      new_col <- paste0("MultiPanel_", assay)
      out_list[[new_col]] <- as.numeric(avg_z)
      dropped <- c(dropped, g_cols)

      audit_rows[[length(audit_rows) + 1L]] <- data.frame(
        assay            = assay,
        output_column    = new_col,
        n_panels         = length(g_cols),
        source_columns   = paste(g_cols, collapse = "; "),
        min_pair_cor     = if (length(upper_r) > 0 && any(is.finite(upper_r))) min(upper_r, na.rm = TRUE) else NA_real_,
        median_pair_cor  = if (length(upper_r) > 0 && any(is.finite(upper_r))) stats::median(upper_r, na.rm = TRUE) else NA_real_,
        max_pair_cor     = if (length(upper_r) > 0 && any(is.finite(upper_r))) max(upper_r, na.rm = TRUE) else NA_real_,
        n_na_after_avg   = sum(is.na(avg_z)),
        stringsAsFactors = FALSE
      )
    }
  }

  out_df <- as.data.frame(out_list, check.names = FALSE, stringsAsFactors = FALSE)
  audit_df <- if (length(audit_rows) > 0L) do.call(rbind, audit_rows) else data.frame()
  list(df = out_df, audit = audit_df, source_multi_cols = dropped)
}

# ==============================================================================
# Stage 2: quality-control masking, LOD audit, and deduplication
# Load raw proteomics data, mask QC/assay warnings, audit below-LOD
# observations, and deduplicate multi-panel control assays.
# ==============================================================================

# Step 2A: load cohort data and save raw snapshot
cat("-- Step 0: load cohort (subject list + raw protein data + QC/LOD tables) --\n")
cohort           <- readRDS(file.path(OUT_DIR, "cohort.rds"))
prot_raw         <- cohort$prot_raw
qc_warn          <- cohort$qc_warn
assay_warn       <- cohort$assay_warn
lod_raw          <- cohort$lod_raw
prot_cols_all    <- cohort$prot_cols
sample_df        <- cohort$sample
overlap_subjects <- cohort$overlap_subjects

prot_raw$Idepic_Bio <- as.character(prot_raw$Idepic_Bio)
sample_df$idepic_bio <- as.character(sample_df$idepic_bio)
cat(sprintf("  Loaded: %d subjects x %d raw protein columns.\n", nrow(prot_raw), length(prot_cols_all)))

for (col in prot_cols_all) {
  prot_raw[[col]] <- suppressWarnings(as.numeric(prot_raw[[col]]))
}

# save pre-masking deduplicated raw snapshot for downstream diagnostics
raw_dedup <- deduplicate_multipanel_zavg(prot_raw[, prot_cols_all, drop = FALSE], prot_cols_all)
raw_feat_df <- data.frame(idepic_bio = prot_raw$Idepic_Bio, raw_dedup$df,
                          check.names = FALSE, stringsAsFactors = FALSE)
saveRDS(raw_feat_df, file.path(INTERMEDIATE_DIR, "raw.rds"))

# Step 2B: apply cell-wise QC and assay-warning masking
cat("\n-- Step 1: cell-wise QC + assay-warning masking on ALL raw columns (pre-deduplication) --\n")
n_masked_all <- 0L
prot_masked <- prot_raw
for (col in prot_cols_all) {
  pass_qc <- toupper(qc_warn[[col]]) == "PASS"
  pass_qc[is.na(pass_qc)] <- FALSE
  pass_assay <- toupper(assay_warn[[col]]) == "PASS"
  pass_assay[is.na(pass_assay)] <- FALSE
  keep <- pass_qc & pass_assay
  n_masked_all <- n_masked_all + sum(!keep, na.rm = TRUE)
  prot_masked[[col]][!keep] <- NA_real_
}
cat(sprintf("  Cells masked across all %d raw columns (QC/Assay != PASS): %d / %d (%.3f%%)\n",
            length(prot_cols_all), n_masked_all,
            nrow(prot_masked) * length(prot_cols_all),
            100 * n_masked_all / (nrow(prot_masked) * length(prot_cols_all))))

# Step 2C: audit per-plate below-LOD observations without masking raw NPX
cat("\n-- Step 1b: descriptive per-plate LOD audit (raw below-LOD NPX retained unmasked) --\n")
lod_summary_raw <- data.frame(
  feature       = prot_cols_all,
  assay         = sub("^[^_]+_", "", prot_cols_all),
  n_obs         = NA_integer_,
  n_below_lod   = NA_integer_,
  pct_below_lod = NA_real_,
  has_plate_lod = FALSE,
  stringsAsFactors = FALSE
)
if (!is.null(lod_raw) && "PlateID" %in% names(lod_raw) && "PlateID" %in% names(prot_masked)) {
  lod_plates <- as.character(lod_raw$PlateID)
  row_plate_idx <- match(as.character(prot_masked$PlateID), lod_plates)
  for (i in seq_along(prot_cols_all)) {
    col <- prot_cols_all[i]
    lod_col <- paste0("Lod_", col)
    vals <- prot_masked[[col]]
    obs <- is.finite(vals)
    lod_summary_raw$n_obs[i] <- sum(obs)
    if (lod_col %in% names(lod_raw)) {
      lod_vals <- suppressWarnings(as.numeric(lod_raw[[lod_col]][row_plate_idx]))
      cmp <- obs & is.finite(lod_vals)
      if (any(cmp)) {
        n_bl <- sum(vals[cmp] < lod_vals[cmp])
        lod_summary_raw$n_below_lod[i]   <- as.integer(n_bl)
        lod_summary_raw$pct_below_lod[i] <- round(100 * n_bl / sum(cmp), 2)
        lod_summary_raw$has_plate_lod[i] <- TRUE
      }
    }
  }
  n_cells_below_lod_observed <- sum(lod_summary_raw$n_below_lod, na.rm = TRUE)
  cat(sprintf("  LOD audit matched %d / %d raw columns; total QC-passing cells < plate LOD (retained unmasked): %d.\n",
              sum(lod_summary_raw$has_plate_lod), nrow(lod_summary_raw), n_cells_below_lod_observed))
  cat(sprintf("  Proteins with >50%% below LOD: %d | >80%% below LOD: %d | median %% < LOD: %.1f%%\n",
              sum(lod_summary_raw$pct_below_lod > 50, na.rm = TRUE),
              sum(lod_summary_raw$pct_below_lod > 80, na.rm = TRUE),
              stats::median(lod_summary_raw$pct_below_lod, na.rm = TRUE)))
} else {
  n_cells_below_lod_observed <- NA_integer_
  warning("PlateID or lod_raw unavailable; descriptive % < LOD audit could not be computed.")
}

# Step 2D: deduplicate multi-panel assays and write QC summaries
cat("\n-- Step 2: deduplicate multi-panel proteins (CXCL8, IL6, TNF) via z-scored QC-passing average --\n")
dedup_res <- deduplicate_multipanel_zavg(prot_masked[, prot_cols_all, drop = FALSE], prot_cols_all)
feat_df <- data.frame(idepic_bio = prot_masked$Idepic_Bio, dedup_res$df,
                      check.names = FALSE, stringsAsFactors = FALSE)
prot_cols <- colnames(dedup_res$df)
rownames(feat_df) <- feat_df$idepic_bio

if (nrow(dedup_res$audit) > 0L) {
  print(dedup_res$audit, row.names = FALSE)
  utils::write.csv(dedup_res$audit,
                   file.path(INTERMEDIATE_DIR, "multipanel-dedup-audit.csv"),
                   row.names = FALSE)
}

lod_dedup_rows <- lapply(prot_cols, function(col) {
  if (startsWith(col, "MultiPanel_")) {
    assay <- sub("^MultiPanel_", "", col)
    sub_l <- lod_summary_raw[lod_summary_raw$assay == assay, , drop = FALSE]
    data.frame(
      feature       = col,
      assay         = assay,
      n_panels      = nrow(sub_l),
      n_obs         = sum(!is.na(feat_df[[col]])),
      n_below_lod   = if (any(sub_l$has_plate_lod)) as.integer(round(mean(sub_l$n_below_lod, na.rm = TRUE))) else NA_integer_,
      pct_below_lod = if (any(sub_l$has_plate_lod)) round(mean(sub_l$pct_below_lod, na.rm = TRUE), 2) else NA_real_,
      stringsAsFactors = FALSE
    )
  } else {
    sub_l <- lod_summary_raw[lod_summary_raw$feature == col, , drop = FALSE]
    data.frame(
      feature       = col,
      assay         = sub_l$assay[1L],
      n_panels      = 1L,
      n_obs         = sub_l$n_obs[1L],
      n_below_lod   = sub_l$n_below_lod[1L],
      pct_below_lod = sub_l$pct_below_lod[1L],
      stringsAsFactors = FALSE
    )
  }
})
lod_summary_df <- do.call(rbind, lod_dedup_rows)
utils::write.csv(lod_summary_df, file.path(INTERMEDIATE_DIR, "lod-summary.csv"), row.names = FALSE)

n_masked_dedup <- sum(is.na(feat_df[, prot_cols, drop = FALSE]))
cat(sprintf("  Deduplicated proteins: %d -> %d unique assays | remaining NA cells: %d / %d (%.3f%%)\n",
            length(prot_cols_all), length(prot_cols),
            n_masked_dedup, nrow(feat_df) * length(prot_cols),
            100 * n_masked_dedup / (nrow(feat_df) * length(prot_cols))))

stopifnot(setequal(sample_df$idepic_bio, feat_df$idepic_bio))
saveRDS(feat_df, file.path(INTERMEDIATE_DIR, "post-qc.rds"))

# ==============================================================================
# Stage 3: missingness filtering and outlier removal
# Filter high-missingness features and samples, remove PCA-LOF sample outliers
# on native log2-NPX scale, and enforce matched-set integrity.
# ==============================================================================

# Step 3A: apply iterative missingness filter
cat("\n-- Step 3: iterative >80%% missingness filter + pre-InvRank PCA-LOF outlier removal --\n")
filt_df <- OmicsProcessing::filter_by_missingness(
  df           = feat_df,
  row_thresh   = MISSING_PCT_SAMPLE,
  col_thresh   = MISSING_PCT_FEATURE,
  target_cols  = prot_cols,
  is_qc        = rep(FALSE, nrow(feat_df)),
  filter_order = "iterative"
)
filt_cols <- intersect(prot_cols, colnames(filt_df))
cat(sprintf("  filter_by_missingness (80%%/80%% iterative): %d -> %d proteins | %d -> %d subjects.\n",
            length(prot_cols), length(filt_cols), nrow(feat_df), nrow(filt_df)))

samp_s3 <- apply_exclusion_rule7(
  sample_df[sample_df$idepic_bio %in% filt_df$idepic_bio, , drop = FALSE],
  id_col = "idepic_bio", set_col = "match_caseset", outcome_col = "cncr_caco_clrt",
  label = "proteomics post-missingness"
)
filt_df <- filt_df[match(samp_s3$idepic_bio, filt_df$idepic_bio), , drop = FALSE]
rownames(filt_df) <- filt_df$idepic_bio

# Step 3B: remove PCA-LOF sample outliers and enforce matched-set integrity
# use median temporary imputation because log2-NPX values can be negative
ro_formals <- formals(OmicsProcessing::remove_outliers)
supports_median <- FALSE
if ("impute_method" %in% names(ro_formals)) {
  imp_choices <- tryCatch(as.character(eval(ro_formals$impute_method)), error = function(e) character(0))
  supports_median <- "median" %in% imp_choices
}

na_mask_prot <- is.na(filt_df[, filt_cols, drop = FALSE])
df_for_ro    <- filt_df
if (!supports_median) {
  for (col in filt_cols) {
    v <- df_for_ro[[col]]
    if (anyNA(v)) {
      med_v <- stats::median(v, na.rm = TRUE)
      if (!is.finite(med_v)) med_v <- 0
      v[is.na(v)] <- med_v
      df_for_ro[[col]] <- v
    }
  }
}

ro_args <- list(
  df                     = df_for_ro,
  target_cols            = filt_cols,
  is_qc                  = rep(FALSE, nrow(df_for_ro)),
  method                 = "pca-lof-overall",
  impute_method          = if (supports_median) "median" else NULL,
  restore_missing_values = supports_median,
  return_ggplots         = TRUE,
  strata                 = NULL
)
if ("scale_pca" %in% names(ro_formals)) ro_args$scale_pca <- TRUE

ro_res <- do.call(OmicsProcessing::remove_outliers, ro_args)
clean_df    <- ro_res$df_filtered
outlier_ids <- ro_res$excluded_ids
cat(sprintf("  Pre-InvRank PCA-LOF sample outliers removed: %d (%s)\n",
            length(outlier_ids),
            if (length(outlier_ids) > 0L) paste(outlier_ids, collapse = ", ") else "none"))

if (!supports_median) {
  orig_idx <- match(rownames(clean_df), rownames(filt_df))
  for (j in seq_along(filt_cols)) {
    col <- filt_cols[j]
    clean_df[[col]][na_mask_prot[orig_idx, j]] <- NA_real_
  }
}
saveRDS(ro_res$plot_samples_outlier, file.path(INTERMEDIATE_DIR, "outlier-pca-lof-plots.rds"))

sample_out <- apply_exclusion_rule7(
  samp_s3[samp_s3$idepic_bio %in% rownames(clean_df), , drop = FALSE],
  id_col = "idepic_bio", set_col = "match_caseset", outcome_col = "cncr_caco_clrt",
  label = "proteomics post-outliers"
)
keep_ids   <- intersect(rownames(clean_df), sample_out$idepic_bio)
sample_out <- sample_out[match(keep_ids, sample_out$idepic_bio), , drop = FALSE]
rownames(sample_out) <- NULL

npx_clean <- clean_df[keep_ids, filt_cols, drop = FALSE]
stopifnot(identical(rownames(npx_clean), sample_out$idepic_bio))

# drop any protein that became sparse or zero-variance after sample exclusions
valid_cols <- vapply(filt_cols, function(col) {
  v <- npx_clean[[col]]
  sum(is.finite(v)) >= 5L && stats::sd(v, na.rm = TRUE) > 0
}, logical(1))
if (any(!valid_cols)) {
  cat(sprintf("  Dropping %d zero-variance/sparse proteins post-outlier removal.\n", sum(!valid_cols)))
  filt_cols <- filt_cols[valid_cols]
  npx_clean <- npx_clean[, filt_cols, drop = FALSE]
}

# ==============================================================================
# Stage 4: standardization, Aim 2 imputation, and export
# Build aligned non-imputed (Aim 1), MAR-imputed (Aim 2), and native-NPX
# standardized matrices, verify moments, and write outputs.
# ==============================================================================

# Step 4A: build Aim 1 inverse-normal and native-NPX standardized matrices
cat("\n-- Step 4: building Aim 1 (non-imputed) & Aim 2 (MAR RF-imputed) standardized matrices --\n")
n_na_final <- sum(is.na(npx_clean))
cat(sprintf("  Missing QC_Warning cells entering Step 4: %d / %d (%.4f%%)\n",
            n_na_final, nrow(npx_clean) * ncol(npx_clean),
            100 * n_na_final / (nrow(npx_clean) * ncol(npx_clean))))

df_out     <- invrank_standardize_preserve_na(npx_clean)
df_npx_std <- centre_scale_preserve_na(npx_clean)

# Step 4B: impute MAR missing values and build Aim 2 matrix
# restrict multivariable MAR imputation to proteins with <= AIM2_MAX_MISSING missingness
miss_rate_prot <- colMeans(is.na(npx_clean))
aim2_cols <- filt_cols[is.finite(miss_rate_prot) & miss_rate_prot <= AIM2_MAX_MISSING]
n_dropped_aim2_miss <- length(filt_cols) - length(aim2_cols)
if (n_dropped_aim2_miss > 0L) {
  cat(sprintf("  Aim 2 missingness cap (<= %.0f%% QC-warning NA): dropped %d / %d protein(s) (%s).\n",
              100 * AIM2_MAX_MISSING, n_dropped_aim2_miss, length(filt_cols),
              paste(setdiff(filt_cols, aim2_cols), collapse = ", ")))
} else {
  cat(sprintf("  Aim 2 missingness cap (<= %.0f%% QC-warning NA): all %d proteins pass (max missing = %.2f%%).\n",
              100 * AIM2_MAX_MISSING, length(aim2_cols), 100 * max(miss_rate_prot)))
}
npx_aim2_in <- npx_clean[, aim2_cols, drop = FALSE]
n_na_aim2   <- sum(is.na(npx_aim2_in))

if (n_na_aim2 > 0L) {
  rf_imp_method <- "MAR RF (OmicsProcessing::run_rf_imputation)"
  npx_imp <- tryCatch({
    rf_res <- OmicsProcessing::run_rf_imputation(
      df          = npx_aim2_in,
      target_cols = aim2_cols,
      control_RF  = list(
        ntree       = RF_NTREE,
        maxiter     = RF_MAXITER,
        n_cores     = N_THREADS,
        parallelize = if (N_THREADS > 1L) "variables" else "no",
        verbose     = FALSE
      )
    )
    as.data.frame(rf_res$imputed, check.names = FALSE, stringsAsFactors = FALSE)
  }, error = function(e) {
    warning("run_rf_imputation() failed (", conditionMessage(e),
            "); falling back to MAR KNN imputation (impute::impute.knn).")
    rf_imp_method <<- "MAR KNN fallback (impute::impute.knn)"
    kn <- impute::impute.knn(t(as.matrix(npx_aim2_in)), k = 10, rng.seed = 821)
    as.data.frame(t(kn$data), check.names = FALSE, stringsAsFactors = FALSE)
  })
  rownames(npx_imp) <- rownames(npx_aim2_in)
  colnames(npx_imp) <- aim2_cols
  stopifnot(!anyNA(npx_imp))
} else {
  rf_imp_method <- "none needed (0 missing cells)"
  npx_imp <- npx_aim2_in
}

df_imputed <- invrank_standardize_preserve_na(npx_imp)
stopifnot(!anyNA(df_imputed))
stopifnot(identical(rownames(df_out), sample_out$idepic_bio))
stopifnot(identical(rownames(df_imputed), sample_out$idepic_bio))
stopifnot(all(colnames(df_imputed) %in% colnames(df_out)))

# Step 4C: verify standardization and save outputs
stopifnot(max(abs(vapply(df_out,     mean,      numeric(1), na.rm = TRUE))) < 1e-10)
stopifnot(max(abs(vapply(df_out,     stats::sd, numeric(1), na.rm = TRUE) - 1)) < 1e-10)
stopifnot(max(abs(vapply(df_imputed, mean,      numeric(1)))) < 1e-10)
stopifnot(max(abs(vapply(df_imputed, stats::sd, numeric(1)) - 1)) < 1e-10)

cat(sprintf("  Aim 1 matrix (df, NO imputation):     %d subjects (%d matched sets) x %d proteins (%d NA cells)\n",
            nrow(df_out), dplyr::n_distinct(sample_out$match_caseset), ncol(df_out), sum(is.na(df_out))))
cat(sprintf("  Aim 2 matrix (df_imputed, %s): %d subjects x %d proteins (0 NA cells)\n",
            rf_imp_method, nrow(df_imputed), ncol(df_imputed)))

saveRDS(df_out,     file.path(INTERMEDIATE_DIR, "final-invrank.rds"))
saveRDS(df_imputed, file.path(INTERMEDIATE_DIR, "final-aim2-imputed.rds"))
saveRDS(df_npx_std, file.path(INTERMEDIATE_DIR, "final-npx-std.rds"))

res <- list(
  df                         = df_out,          # Aim 1 primary (InvRank, NO imputation, preserves MAR NAs)
  df_imputed                 = df_imputed,      # Aim 2 (MAR RF/KNN imputed -> InvRank, 0 NAs)
  df_npx_std                 = df_npx_std,      # Sensitivity (native NPX standardized, no InvRank)
  sample                     = sample_out,      # aligned identically to rownames(df)
  dataset_version            = Sys.getenv("DATASET_VERSION"),
  block                      = "protein",
  overlap_status             = "main",
  dataset_name               = "proteomics",
  mode                       = "PROTEOMICS",
  n_features_before_dedup    = length(prot_cols_all),
  n_features_raw             = length(prot_cols),
  deduplication_method       = "z-scored mean across QC-passing panels (CXCL8, IL6, TNF)",
  multipanel_audit           = dedup_res$audit,
  deduplicated_assays_source = dedup_res$source_multi_cols,
  n_subjects_raw             = length(overlap_subjects),
  n_outliers_removed         = length(outlier_ids),
  outlier_ids                = outlier_ids,
  missing_pct_feature        = MISSING_PCT_FEATURE,
  missing_pct_sample         = MISSING_PCT_SAMPLE,
  aim2_max_missing           = AIM2_MAX_MISSING,
  n_features_aim1            = ncol(df_out),
  n_features_aim2            = ncol(df_imputed),
  n_dropped_aim2_missing     = n_dropped_aim2_miss,
  imputation_method          = "Aim 1: none (complete-pair clogit); Aim 2: MAR RF/KNN (<=20% NA)",
  imputation_method_aim1     = "none",
  imputation_method_aim2     = rf_imp_method,
  lod_masked                 = FALSE,
  lod_cells_masked           = 0L,
  n_cells_below_lod_observed = n_cells_below_lod_observed,
  lod_summary                = lod_summary_df,
  qc_cells_masked            = n_masked_all
)

saveRDS(res, file.path(OUT_DIR, "final.rds"))
cat(sprintf("\n# END: protein preprocessing complete -> %s\n", file.path(OUT_DIR, "final.rds")))
