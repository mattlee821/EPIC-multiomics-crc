# src/003_multi-omics/001_sPLS/spls-helpers.R
#
# Purpose:
#   Provide shared sPLS deflation, matched-set cross-validation,
#   pair-preserving permutation, canonical correlation, and synthetic two-block
#   simulation helpers for Aim 2 sPLS analyses.
#
# Run:
#   Sourced by: src/003_multi-omics/001_sPLS/001_component-selection.R
#               src/003_multi-omics/001_sPLS/002_negative-controls.R
#               src/003_multi-omics/001_sPLS/003_association-power.R
#               src/003_multi-omics/001_sPLS/004_spls-analysis.R
#               src/003_multi-omics/004_component-reproducibility.R
#
# Input:
#   analysis/003_multi-omics/001_sPLS/<dataset>/spls-component-selection_summary.csv (read by recommended_ncomp_from_summary)
#
# Output:
#   None (defines sPLS helper functions in the calling environment)

# ==============================================================================
# Stage 1: component-count lookup and deflation projection
# Read selected component counts and perform sequential rank-1 deflation and
# out-of-sample projection for canonical sPLS.
# ==============================================================================

# Step 1A: read recommended component count from summary CSV
recommended_ncomp_from_summary <- function(dataset_name, out_dir = "analysis/003_multi-omics/001_sPLS", fallback = 5) {
  path <- file.path(out_dir, dataset_name, "spls-component-selection_summary.csv")
  if (!file.exists(path)) {
    warning(sprintf("No component-selection summary found for %s at %s -- falling back to NCOMP=%d.",
                    dataset_name, path, fallback))
    return(fallback)
  }
  summ <- utils::read.csv(path, stringsAsFactors = FALSE)
  summ <- summ[order(summ$component), ]
  first_gap <- which(is.na(summ$judged_real) | !as.logical(summ$judged_real))[1]
  if (is.na(first_gap)) nrow(summ) else first_gap - 1L
}

# Step 1B: deflate training and test blocks using training loadings
deflate_pair_blocks <- function(M_tr, M_te, t_tr, t_te) {
  denom <- sum(t_tr^2)
  if (!is.finite(denom) || denom <= 0) return(list(tr = M_tr, te = M_te))
  c_vec <- as.numeric(crossprod(M_tr, t_tr)) / denom
  list(
    tr = M_tr - outer(t_tr, c_vec),
    te = M_te - outer(t_te, c_vec)
  )
}

# Step 1C: project test samples through sequential sPLS deflation
project_spls_deflated <- function(M_tr_s, M_te_s, a_mat, variates_tr) {
  k_max <- ncol(a_mat)
  scores_te <- matrix(NA_real_, nrow = nrow(M_te_s), ncol = k_max)
  Mtr_k <- as.matrix(M_tr_s)
  Mte_k <- as.matrix(M_te_s)
  for (k in seq_len(k_max)) {
    ak <- a_mat[, k]
    tk_te <- as.numeric(Mte_k %*% ak)
    scores_te[, k] <- tk_te
    if (k < k_max) {
      tk_tr <- variates_tr[, k]
      def <- deflate_pair_blocks(Mtr_k, Mte_k, tk_tr, tk_te)
      Mtr_k <- def$tr
      Mte_k <- def$te
    }
  }
  scores_te
}

# ==============================================================================
# Stage 2: fold-safe cross-validation and pair permutation
# Construct matched-set-stratified within-pair CV folds, pair-preserving
# permutation indices, and single-step or multi-component CV evaluators.
# ==============================================================================

# Step 2A: construct stratified CV folds and training-based scaling
make_cv_folds <- function(n, n_folds, strata = NULL, seed = 821) {
  set.seed(seed)
  if (is.null(strata)) {
    return(sample(rep(seq_len(n_folds), length.out = n)))
  }
  st <- as.character(strata)
  uniq_st <- sample(unique(st))
  st_fold <- stats::setNames(rep(seq_len(n_folds), length.out = length(uniq_st)), uniq_st)
  unname(st_fold[st])
}

scale_by_train <- function(M_tr, M_te) {
  mu <- colMeans(M_tr, na.rm = TRUE)
  sdv <- apply(M_tr, 2L, stats::sd, na.rm = TRUE)
  sdv[!is.finite(sdv) | sdv == 0] <- 1
  list(
    tr = scale(M_tr, center = mu, scale = sdv),
    te = scale(M_te, center = mu, scale = sdv)
  )
}

# Step 2B: generate global pair-preserving permutation index
make_pair_permutation_index <- function(strata_vec, seed = 821L, sign_flip = TRUE) {
  set.seed(seed)
  st <- as.character(strata_vec)
  idx_list <- split(seq_along(st), st)
  sizes <- lengths(idx_list)
  perm_idx <- integer(length(st))
  for (sz in unique(sizes)) {
    set_names_sz <- names(idx_list)[sizes == sz]
    perm_names   <- if (length(set_names_sz) > 1L) sample(set_names_sz) else set_names_sz
    for (j in seq_along(set_names_sz)) {
      dst_idx <- idx_list[[set_names_sz[j]]]
      src_idx <- idx_list[[perm_names[j]]]
      if (isTRUE(sign_flip) && sz == 2L && stats::runif(1L) < 0.5) {
        src_idx <- rev(src_idx)
      }
      perm_idx[dst_idx] <- src_idx
    }
  }
  perm_idx
}

# Step 2C: initialize fold-safe within-pair CV folds
# within-pair decomposition per fold has zero cross-fold leakage because matched sets stay intact
init_within_pair_folds <- function(X, Y, strata, n_folds = 5L, seed = 821L) {
  n <- nrow(X)
  fold_id <- make_cv_folds(n, n_folds, strata = strata, seed = seed)
  folds <- vector("list", n_folds)
  for (f in seq_len(n_folds)) {
    tr_idx <- which(fold_id != f)
    te_idx <- which(fold_id == f)
    st_tr  <- strata[tr_idx]
    st_te  <- strata[te_idx]

    Xtr_w <- if (!is.null(strata)) within_pair_decompose(X[tr_idx, , drop = FALSE], st_tr) else X[tr_idx, , drop = FALSE]
    Xte_w <- if (!is.null(strata)) within_pair_decompose(X[te_idx, , drop = FALSE], st_te) else X[te_idx, , drop = FALSE]
    Ytr_w <- if (!is.null(strata)) within_pair_decompose(Y[tr_idx, , drop = FALSE], st_tr) else Y[tr_idx, , drop = FALSE]
    Yte_w <- if (!is.null(strata)) within_pair_decompose(Y[te_idx, , drop = FALSE], st_te) else Y[te_idx, , drop = FALSE]

    sx <- scale_by_train(Xtr_w, Xte_w)
    sy <- scale_by_train(Ytr_w, Yte_w)

    rn_tr <- paste0("tr_", seq_along(tr_idx))
    rn_te <- paste0("te_", seq_along(te_idx))
    rownames(sx$tr) <- rownames(sy$tr) <- rn_tr
    rownames(sx$te) <- rownames(sy$te) <- rn_te

    folds[[f]] <- list(
      Xtr = sx$tr, Xte = sx$te,
      Ytr = sy$tr, Yte = sy$te,
      st_tr = st_tr, st_te = st_te,
      tr_idx = tr_idx, te_idx = te_idx
    )
  }
  folds
}

# Step 2D: evaluate single-step and multi-component CV canonical correlations
fit_one_step_spls_fold <- function(Xtr, Ytr, Xte, Yte, keepX, keepY) {
  fit <- tryCatch(
    mixOmics::spls(X = Xtr, Y = Ytr, ncomp = 1L, mode = "canonical",
                   keepX = keepX, keepY = keepY, scale = FALSE),
    error = function(e) NULL
  )
  if (is.null(fit)) return(NULL)
  ax <- as.numeric(fit$loadings$X[, 1L])
  ay <- as.numeric(fit$loadings$Y[, 1L])
  tx_tr <- as.numeric(fit$variates$X[, 1L])
  ty_tr <- as.numeric(fit$variates$Y[, 1L])
  # canonicalize inter-block training sign (>= 0)
  r_tr <- suppressWarnings(stats::cor(tx_tr, ty_tr))
  if (is.finite(r_tr) && r_tr < 0) {
    ay <- -ay
    ty_tr <- -ty_tr
  }
  tx_te  <- as.numeric(Xte %*% ax)
  ty_te  <- as.numeric(Yte %*% ay)
  r_te   <- suppressWarnings(stats::cor(tx_te, ty_te))
  cov_te <- suppressWarnings(stats::cov(tx_te, ty_te))
  list(r_te = r_te, cov_te = cov_te, tx_tr = tx_tr, ty_tr = ty_tr, tx_te = tx_te, ty_te = ty_te)
}

cv_canonical_cor <- function(X, Y, ncomp, keepX, keepY, mode = "canonical",
                             n_folds = 5L, seed = 821L, strata = NULL) {
  folds <- init_within_pair_folds(X, Y, strata = strata, n_folds = n_folds, seed = seed)
  comp_cors <- matrix(NA_real_, nrow = n_folds, ncol = ncomp)
  for (f in seq_len(n_folds)) {
    fd <- folds[[f]]
    fit <- tryCatch(
      mixOmics::spls(X = fd$Xtr, Y = fd$Ytr, ncomp = ncomp, mode = mode,
                     keepX = keepX, keepY = keepY, scale = FALSE),
      error = function(e) NULL
    )
    if (is.null(fit)) next
    x_sc <- project_spls_deflated(fd$Xtr, fd$Xte, fit$loadings$X, fit$variates$X)
    y_sc <- project_spls_deflated(fd$Ytr, fd$Yte, fit$loadings$Y, fit$variates$Y)
    for (k in seq_len(ncomp)) {
      r_tr <- suppressWarnings(stats::cor(fit$variates$X[, k], fit$variates$Y[, k]))
      sgn  <- if (is.finite(r_tr) && r_tr < 0) -1 else 1
      comp_cors[f, k] <- suppressWarnings(stats::cor(x_sc[, k], sgn * y_sc[, k]))
    }
  }
  colMeans(comp_cors, na.rm = TRUE)
}

training_canonical_cor <- function(fit, ncomp) {
  vapply(seq_len(ncomp), function(k) suppressWarnings(stats::cor(fit$variates$X[, k], fit$variates$Y[, k])), numeric(1))
}

# ==============================================================================
# Stage 3: synthetic two-block simulator
# Generate synthetic paired two-block datasets with optional case-control labels
# for negative-control and power checks.
# ==============================================================================

# Step 3A: simulate paired two-block data
sim_two_block <- function(n, p_x, p_y, n_signal_x, n_signal_y, signal_strength, noise_sd = 1,
                          label_mode = c("none", "from_z", "independent"), label_effect = 0.8, seed = 821) {
  label_mode <- match.arg(label_mode)
  set.seed(seed)
  z <- stats::rnorm(n)
  X <- matrix(stats::rnorm(n * p_x, sd = noise_sd), n, p_x)
  Y <- matrix(stats::rnorm(n * p_y, sd = noise_sd), n, p_y)
  if (n_signal_x > 0) X[, seq_len(n_signal_x)] <- X[, seq_len(n_signal_x)] + outer(z, rep(signal_strength, n_signal_x))
  if (n_signal_y > 0) Y[, seq_len(n_signal_y)] <- Y[, seq_len(n_signal_y)] + outer(z, rep(signal_strength, n_signal_y))
  colnames(X) <- paste0("x", seq_len(p_x)); colnames(Y) <- paste0("y", seq_len(p_y))

  y_label <- NULL
  if (label_mode == "from_z") {
    lin_pred <- label_effect * z
    p_case <- stats::plogis(lin_pred - mean(lin_pred))
    y_label <- stats::rbinom(n, 1, p_case)
  } else if (label_mode == "independent") {
    y_label <- stats::rbinom(n, 1, 0.5)
  }
  list(X = X, Y = Y, z = z, y_label = y_label)
}
