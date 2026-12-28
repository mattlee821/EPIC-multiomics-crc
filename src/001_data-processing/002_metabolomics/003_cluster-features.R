# src/001_data-processing/002_metabolomics/003_cluster-features.R
#
# Purpose:
#   Cluster co-eluting LC-MS metabolomics features within each polarity mode
#   on controls-only post-normalization log intensities, select the highest-ICC
#   representative per cluster, and evaluate threshold sensitivity.
#
# Run:
#   Interactive: Rscript src/001_data-processing/002_metabolomics/003_cluster-features.R
#
# Input:
#   analysis/001_data-processing/002_metabolomics/combined-icc<50|75>/final.rds
#   analysis/001_data-processing/002_metabolomics/<pos|neg>-icc<50|75>/intermediate/post-norm-log.rds
#   analysis/001_data-processing/002_metabolomics/<pos|neg>-icc<50|75>/intermediate/icc-values.rds
#
# Output:
#   analysis/001_data-processing/002_metabolomics/feature-cluster-assignments_icc<50|75>.csv
#   analysis/001_data-processing/002_metabolomics/feature-cluster-sensitivity_icc<50|75>.csv

rm(list = ls())

source("src/000_source.R")
source("src/000_functions.R")

# ==============================================================================
# Stage 1: setup and feature-parsing helper
# Configure clustering thresholds and paths, and define the m/z and
# retention-time parser.
# ==============================================================================

# Step 1A: configure paths and clustering thresholds
ROOT_DIR    <- "analysis/001_data-processing/002_metabolomics"
RT_HEIGHT   <- as.numeric(Sys.getenv("RT_HEIGHT",   unset = "0.07"))
CORR_THRESH <- as.numeric(Sys.getenv("CORR_THRESH", unset = "0.75"))
stopifnot(is.finite(RT_HEIGHT), RT_HEIGHT > 0)
stopifnot(is.finite(CORR_THRESH), CORR_THRESH > 0, CORR_THRESH <= 1)

# Step 1B: define m/z and retention-time parser
parse_mz_rt <- function(ids) {
  stripped <- sub(":[0-9]+$", "", ids)
  mz <- suppressWarnings(as.numeric(sub("@.*$", "", stripped)))
  rt <- suppressWarnings(as.numeric(sub("^.*@", "", stripped)))
  if (anyNA(mz) || anyNA(rt)) {
    stop(sprintf("could not parse m/z or RT from %d feature ID(s), e.g.: %s",
                 sum(is.na(mz) | is.na(rt)),
                 paste(utils::head(ids[is.na(mz) | is.na(rt)], 3), collapse = ", ")))
  }
  data.frame(mass = mz, retention_time = rt, stringsAsFactors = FALSE)
}

# ==============================================================================
# Stage 2: within-mode feature clustering
# Cluster co-eluting features per polarity mode on controls-only
# post-normalization log intensities using ICC scores, annotate intra-cluster
# mass differences, and combine modes into globally unique cluster IDs.
# ==============================================================================

# Step 2A: define single-mode clustering helper
cluster_one_mode <- function(mode_name, combined_final, icc_threshold, rt_height, corr_thresh) {
  combined_cols <- colnames(combined_final$df)
  prefixed <- grep(paste0("^", mode_name, "__"), combined_cols, value = TRUE)
  if (length(prefixed) == 0L) return(NULL)
  bare <- sub(paste0("^", mode_name, "__"), "", prefixed)

  mode_dir <- file.path(ROOT_DIR, get_dataset_name(mode_name, "main", icc_threshold))
  log_path <- file.path(mode_dir, "intermediate", "post-norm-log.rds")
  icc_path <- file.path(mode_dir, "intermediate", "icc-values.rds")
  if (!file.exists(log_path)) stop("Missing post-norm-log.rds: ", log_path)
  if (!file.exists(icc_path)) stop("Missing icc-values.rds: ", icc_path)

  post_log <- readRDS(log_path)
  icc_vals <- readRDS(icc_path)

  # derive clusters on controls only so case-control status does not influence grouping
  ctrl_ids <- as.character(combined_final$sample$idepic_bio[combined_final$sample$cncr_caco_clrt == 0])
  stopifnot(length(ctrl_ids) >= 10L)

  missing_feats <- setdiff(bare, colnames(post_log))
  if (length(missing_feats) > 0L) {
    stop(sprintf("%d %s feature(s) absent from post-norm-log.rds, e.g. %s",
                 length(missing_feats), mode_name, paste(utils::head(missing_feats, 3), collapse = ", ")))
  }
  missing_ctrl <- setdiff(ctrl_ids, as.character(post_log$idepic_bio))
  if (length(missing_ctrl) > 0L) {
    stop(sprintf("%d control subject(s) absent from %s post-norm-log.rds",
                 length(missing_ctrl), mode_name))
  }

  idx_ctrl <- match(ctrl_ids, as.character(post_log$idepic_bio))
  ctrl_df  <- post_log[idx_ctrl, bare, drop = FALSE]
  rownames(ctrl_df) <- ctrl_ids

  scores_mode <- icc_vals[bare]
  if (anyNA(scores_mode)) {
    stop(sprintf("%d %s feature(s) lack post-normalization ICC scores",
                 sum(is.na(scores_mode)), mode_name))
  }

  cl_res <- OmicsProcessing::cluster_features_by_retention_time(
    df          = ctrl_df,
    target_cols = bare,
    is_qc       = rep(FALSE, nrow(ctrl_df)),
    rt_height   = rt_height,
    method      = "scores",
    scores      = scores_mode,
    corr_thresh = corr_thresh
  )

  # reconstruct cluster membership across multi-feature clusters and singletons
  rep_map <- cl_res$representatives_map
  if (is.null(rep_map)) rep_map <- list()
  clustered_members <- unlist(rep_map, use.names = FALSE)
  singletons <- setdiff(bare, clustered_members)

  kept_reps <- intersect(colnames(cl_res$clustered_df), bare)
  stopifnot(setequal(c(names(rep_map), singletons), kept_reps))

  rows <- list()
  local_cid <- 0L
  for (rep_f in names(rep_map)) {
    local_cid <- local_cid + 1L
    members <- rep_map[[rep_f]]
    rows[[length(rows) + 1L]] <- data.frame(
      bare_id                = members,
      local_cluster_id       = local_cid,
      cluster_size           = length(members),
      bare_representative    = rep_f,
      is_representative      = (members == rep_f),
      stringsAsFactors       = FALSE
    )
  }
  for (s_f in singletons) {
    local_cid <- local_cid + 1L
    rows[[length(rows) + 1L]] <- data.frame(
      bare_id                = s_f,
      local_cluster_id       = local_cid,
      cluster_size           = 1L,
      bare_representative    = s_f,
      is_representative      = TRUE,
      stringsAsFactors       = FALSE
    )
  }
  assign_df <- do.call(rbind, rows)
  stopifnot(setequal(assign_df$bare_id, bare))

  mz_rt <- parse_mz_rt(assign_df$bare_id)
  assign_df$feature_id             <- paste0(mode_name, "__", assign_df$bare_id)
  assign_df$representative_feature <- paste0(mode_name, "__", assign_df$bare_representative)
  assign_df$mode                   <- mode_name
  assign_df$mass                   <- mz_rt$mass
  assign_df$retention_time         <- mz_rt$retention_time
  # annotate intra-cluster Delta m/z against common ESI isotope/adduct differences
  rep_mz_lk <- setNames(mz_rt$mass, assign_df$bare_id)
  dmz_rep <- abs(mz_rt$mass - unname(rep_mz_lk[assign_df$bare_representative]))
  adduct_rules <- c(
    "13C_isotope"        = 1.00335,
    "2x13C_or_H2_homol"  = 2.00671,
    "H2_double_bond"     = 2.01565,
    "NH4_minus_H"        = 17.02655,
    "H2O_loss"           = 18.01056,
    "Na_minus_H"         = 21.98194,
    "K_minus_H"          = 37.95588,
    "CH3CN_adduct"       = 41.02655,
    "HCOOH_adduct"       = 46.00548
  )
  assign_df$delta_mz_to_rep <- round(dmz_rep, 5)
  assign_df$delta_mz_annotation <- vapply(seq_along(dmz_rep), function(i) {
    if (assign_df$is_representative[i]) return("representative")
    diffs <- abs(dmz_rep[i] - adduct_rules)
    if (min(diffs) <= 0.015) names(adduct_rules)[which.min(diffs)] else "other_coeluting"
  }, character(1))
  assign_df$icc_score              <- as.numeric(scores_mode[assign_df$bare_id])
  assign_df$representative_icc_score <- as.numeric(scores_mode[assign_df$bare_representative])
  assign_df$mean_log_intensity     <- vapply(assign_df$bare_id, function(f) mean(ctrl_df[[f]], na.rm = TRUE), numeric(1))
  assign_df$median_log_intensity   <- vapply(assign_df$bare_id, function(f) stats::median(ctrl_df[[f]], na.rm = TRUE), numeric(1))

  list(
    assign_df = assign_df,
    ctrl_df   = ctrl_df,
    bare      = bare,
    scores    = scores_mode,
    n_ctrl    = nrow(ctrl_df)
  )
}

# Step 2B: define combined-mode cluster assignment builder
build_assignments <- function(icc_threshold) {
  icc_label <- if (icc_threshold == 0.50) "icc50" else "icc75"
  cat(sprintf("\n==================== %s ====================\n", icc_label))

  combined_final <- readRDS(file.path(ROOT_DIR, get_dataset_name("combined", "main", icc_threshold), "final.rds"))

  pos_res <- cluster_one_mode("pos", combined_final, icc_threshold, RT_HEIGHT, CORR_THRESH)
  neg_res <- cluster_one_mode("neg", combined_final, icc_threshold, RT_HEIGHT, CORR_THRESH)

  # offset cluster IDs across modes so IDs are globally unique
  parts <- Filter(Negate(is.null), list(pos_res, neg_res))
  offset <- 0L
  combined_rows <- lapply(parts, function(p) {
    df <- p$assign_df
    df$cluster_id <- df$local_cluster_id + offset
    offset <<- max(df$cluster_id)
    df
  })
  info <- do.call(rbind, combined_rows)
  info <- info[order(info$cluster_id, -info$icc_score), c(
    "feature_id", "mode", "mass", "retention_time",
    "icc_score", "mean_log_intensity", "median_log_intensity",
    "cluster_id", "cluster_size", "is_representative",
    "representative_feature", "representative_icc_score",
    "delta_mz_to_rep", "delta_mz_annotation"
  )]
  rownames(info) <- NULL

  stopifnot(setequal(info$feature_id, colnames(combined_final$df)))
  n_clusters <- length(unique(info$cluster_id))
  n_ctrl <- if (!is.null(pos_res)) pos_res$n_ctrl else neg_res$n_ctrl

  cat(sprintf("  Controls used for clustering: %d\n", n_ctrl))
  cat(sprintf("  %d features -> %d clusters (%d singletons; POS=%d, NEG=%d representatives)\n",
              nrow(info), n_clusters, sum(info$cluster_size == 1L),
              sum(info$is_representative & info$mode == "pos"),
              sum(info$is_representative & info$mode == "neg")))
  cat(sprintf("  Largest cluster: %d features | max within-cluster RT span: %.4f min\n",
              max(info$cluster_size),
              max(vapply(split(info$retention_time, info$cluster_id),
                         function(x) diff(range(x)), numeric(1)))))

  out_path <- file.path(ROOT_DIR, sprintf("feature-cluster-assignments_%s.csv", icc_label))
  utils::write.csv(info, out_path, row.names = FALSE)
  cat(sprintf("  Written: %s\n", out_path))

  list(info = info, pos_res = pos_res, neg_res = neg_res, icc_label = icc_label)
}

# ==============================================================================
# Stage 3: sensitivity grid and execution
# Evaluate cluster counts across a grid of retention-time and correlation
# thresholds and write outputs for both ICC thresholds.
# ==============================================================================

# Step 3A: define threshold sensitivity helper
write_sensitivity <- function(res) {
  grid <- expand.grid(
    corr_thresh = c(0.65, 0.75, 0.85, 0.90),
    rt_height   = c(0.03, 0.05, 0.07, 0.10),
    KEEP.OUT.ATTRS = FALSE
  )
  grid$n_clusters_pos   <- 0L
  grid$n_clusters_neg   <- 0L
  grid$n_clusters       <- NA_integer_
  grid$n_features       <- nrow(res$info)

  count_mode_clusters <- function(mode_res, rt_h, c_th) {
    if (is.null(mode_res)) return(0L)
    cl <- OmicsProcessing::cluster_features_by_retention_time(
      df          = mode_res$ctrl_df,
      target_cols = mode_res$bare,
      is_qc       = rep(FALSE, nrow(mode_res$ctrl_df)),
      rt_height   = rt_h,
      method      = "scores",
      scores      = mode_res$scores,
      corr_thresh = c_th
    )
    length(intersect(colnames(cl$clustered_df), mode_res$bare))
  }

  for (i in seq_len(nrow(grid))) {
    n_p <- count_mode_clusters(res$pos_res, grid$rt_height[i], grid$corr_thresh[i])
    n_n <- count_mode_clusters(res$neg_res, grid$rt_height[i], grid$corr_thresh[i])
    grid$n_clusters_pos[i] <- n_p
    grid$n_clusters_neg[i] <- n_n
    grid$n_clusters[i]     <- n_p + n_n
  }
  grid$is_chosen <- (abs(grid$corr_thresh - CORR_THRESH) < 1e-9) &
                    (abs(grid$rt_height   - RT_HEIGHT)   < 1e-9)

  out_path <- file.path(ROOT_DIR, sprintf("feature-cluster-sensitivity_%s.csv", res$icc_label))
  utils::write.csv(grid, out_path, row.names = FALSE)
  cat(sprintf("  Written: %s\n", out_path))
}

# Step 3B: run clustering and sensitivity analysis for ICC 0.50 and 0.75
cat(sprintf("OmicsProcessing::cluster_features_by_retention_time(): rt_height = %.3f min | corr_thresh = %.2f | method = 'scores' (post-norm log-ICC, controls-only)\n",
            RT_HEIGHT, CORR_THRESH))

for (icc_threshold in c(0.50, 0.75)) {
  res <- build_assignments(icc_threshold)
  write_sensitivity(res)
}

cat("\n# END: feature clusters built for both ICC thresholds via OmicsProcessing.\n")
