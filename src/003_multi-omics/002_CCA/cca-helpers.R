# src/003_multi-omics/002_CCA/cca-helpers.R
#
# Purpose:
#   Shared helper functions for two-block regularized RGCCA fitting,
#   matched-set cross-validation, ridge parameter (tau) tuning, and
#   component-selection summaries.
#
# Run:
#   Sourced by:
#     src/003_multi-omics/002_CCA/001_component-selection.R
#     src/003_multi-omics/002_CCA/002_negative-controls.R
#     src/003_multi-omics/002_CCA/003_association-power.R
#     src/003_multi-omics/002_CCA/004_cca-analysis.R
#     src/003_multi-omics/002_CCA/005_tau-sensitivity.R
#     src/003_multi-omics/004_component-reproducibility.R
#
# Input:
#   src/003_multi-omics/001_sPLS/spls-helpers.R
#
# Output:
#   Defines RGCCA solver, CV evaluation, tau tuning, and summary helpers.

if (!exists("init_within_pair_folds")) {
  source("src/003_multi-omics/001_sPLS/spls-helpers.R")
}

# ==============================================================================
# Stage 1: exact two-block RGCCA solver and parameter extraction
# Fit two-block regularized RGCCA via a closed-form Woodbury dual SVD solver
# and extract realized block shrinkage parameters.
# ==============================================================================

# Step 1A: fit two-block regularized RGCCA via dual SVD
# Closed-form dual SVD solver with sequential rank-1 deflation, cumulative
# weights (astar), and AVE; avoids iterative non-convergence when n < p.
fit_rgcca_safe <- function(X, Y, ncomp = 1L, tau = c(0.25, 0.25),
                           scheme = "factorial", scale = FALSE,
                           n_iter_max = 100L, tol = 1e-6) {
  X0 <- as.matrix(X); Y0 <- as.matrix(Y)
  storage.mode(X0) <- "numeric"; storage.mode(Y0) <- "numeric"
  if (isTRUE(scale)) {
    sc_safe <- function(M) {
      mu <- colMeans(M, na.rm = TRUE)
      sdv <- apply(M, 2L, stats::sd, na.rm = TRUE)
      sdv[!is.finite(sdv) | sdv == 0] <- 1
      out <- scale(M, center = mu, scale = sdv)
      attributes(out)[c("scaled:center", "scaled:scale")] <- NULL
      out
    }
    X0 <- sc_safe(X0); Y0 <- sc_safe(Y0)
  }
  n <- nrow(X0); px <- ncol(X0); py <- ncol(Y0)
  ncomp <- as.integer(ncomp)
  if (n < 3L || px < 1L || py < 1L || ncomp < 1L) return(NULL)

  if (identical(tau, "optimal")) {
    tau_vec <- c(
      as.numeric(RGCCA:::tau.estimate(X0)),
      as.numeric(RGCCA:::tau.estimate(Y0))
    )
  } else {
    tau_vec <- as.numeric(tau)
    if (length(tau_vec) == 1L) tau_vec <- rep(tau_vec, 2L)
  }
  t1 <- max(min(tau_vec[1L], 1.0), 0.0)
  t2 <- max(min(tau_vec[2L], 1.0), 0.0)

  comp_lab <- paste0("comp", seq_len(ncomp))
  rn <- rownames(X0); cnx <- colnames(X0); cny <- colnames(Y0)
  Yx <- matrix(NA_real_, n, ncomp,  dimnames = list(rn,  comp_lab))
  Yy <- matrix(NA_real_, n, ncomp,  dimnames = list(rn,  comp_lab))
  Ax <- matrix(NA_real_, px, ncomp, dimnames = list(cnx, comp_lab))
  Ay <- matrix(NA_real_, py, ncomp, dimnames = list(cny, comp_lab))
  Px <- matrix(NA_real_, px, ncomp)
  Py <- matrix(NA_real_, py, ncomp)

  Xk <- X0; Yk <- Y0
  for (k in seq_len(ncomp)) {
    sx <- tryCatch(svd(Xk), error = function(e) NULL)
    sy <- tryCatch(svd(Yk), error = function(e) NULL)
    if (is.null(sx) || is.null(sy)) return(NULL)

    den_x <- sqrt(pmax(((1 - t1) / n) * (sx$d^2) + t1, 1e-12))
    den_y <- sqrt(pmax(((1 - t2) / n) * (sy$d^2) + t2, 1e-12))
    gx <- ifelse(sx$d > 1e-12, sx$d / den_x, 0)
    gy <- ifelse(sy$d > 1e-12, sy$d / den_y, 0)

    Kcore <- (gx * crossprod(sx$u, sy$u)) * rep(gy, each = length(gx))
    svk <- tryCatch(svd(Kcore, nu = 1L, nv = 1L), error = function(e) NULL)
    if (is.null(svk)) return(NULL)

    a1 <- as.numeric(sx$v %*% (svk$u[, 1L] / den_x))
    a2 <- as.numeric(sy$v %*% (svk$v[, 1L] / den_y))
    y1 <- as.numeric(Xk %*% a1)
    y2 <- as.numeric(Yk %*% a2)

    # canonicalize inter-block correlation sign (>= 0)
    rk <- suppressWarnings(stats::cor(y1, y2, use = "complete.obs"))
    if (is.finite(rk) && rk < 0) {
      a2 <- -a2
      y2 <- -y2
    }
    Yx[, k] <- y1; Yy[, k] <- y2
    Ax[, k] <- a1; Ay[, k] <- a2

    d1 <- sum(y1^2); d2 <- sum(y2^2)
    p1 <- if (is.finite(d1) && d1 > 0) as.numeric(crossprod(Xk, y1)) / d1 else rep(0, px)
    p2 <- if (is.finite(d2) && d2 > 0) as.numeric(crossprod(Yk, y2)) / d2 else rep(0, py)
    Px[, k] <- p1; Py[, k] <- p2
    if (k < ncomp) {
      Xk <- Xk - outer(y1, p1)
      Yk <- Yk - outer(y2, p2)
    }
  }

  # cumulative weights: astar = A (P^T A)^{-1}
  safe_astar <- function(A, P) {
    M <- crossprod(P, A)
    invM <- tryCatch(solve(M), error = function(e) MASS::ginv(M))
    out <- A %*% invM
    dimnames(out) <- dimnames(A)
    out
  }
  astar_x <- safe_astar(Ax, Px)
  astar_y <- safe_astar(Ay, Py)

  # variance explained (AVE_X and AVE_outer)
  ave_x <- vapply(seq_len(ncomp), function(k) {
    r <- suppressWarnings(stats::cor(X0, Yx[, k], use = "pairwise.complete.obs"))
    mean(r^2, na.rm = TRUE)
  }, numeric(1))
  ave_y <- vapply(seq_len(ncomp), function(k) {
    r <- suppressWarnings(stats::cor(Y0, Yy[, k], use = "pairwise.complete.obs"))
    mean(r^2, na.rm = TRUE)
  }, numeric(1))
  ave_outer <- (px * ave_x + py * ave_y) / (px + py)

  list(
    Y      = list(metabolomics = Yx, protein = Yy),
    a      = list(metabolomics = Ax, protein = Ay),
    astar  = list(metabolomics = astar_x, protein = astar_y),
    tau    = c(metabolomics = t1, protein = t2),
    AVE    = list(AVE_X = list(metabolomics = ave_x, protein = ave_y), AVE_outer = ave_outer),
    scheme = scheme,
    solver = "exact_2block_dual_svd"
  )
}

# Step 1B: extract numeric shrinkage parameters
extract_rgcca_tau <- function(fit) {
  tm <- if (!is.null(fit$tau)) fit$tau else fit$call$tau
  if (is.matrix(tm)) {
    vals <- apply(tm, 2L, stats::median, na.rm = TRUE)
  } else if (is.list(tm)) {
    vals <- vapply(tm, function(v) stats::median(as.numeric(v), na.rm = TRUE), numeric(1))
  } else {
    vals <- suppressWarnings(as.numeric(tm))
  }
  if (length(vals) == 1L) vals <- rep(vals, 2L)
  vals[1:2]
}

# ==============================================================================
# Stage 2: cross-validation and regularization tuning helpers
# Evaluate held-out canonical correlations across matched-set folds and select
# optimal ridge regularization parameters via cross-validation.
# ==============================================================================

# Step 2A: fit single-component fold step
fit_one_step_cca_fold <- function(Xtr, Ytr, Xte, Yte, tau,
                                  scheme = "factorial", n_iter_max = 100L, tol = 1e-6) {
  fit <- fit_rgcca_safe(Xtr, Ytr, ncomp = 1L, tau = tau, scheme = scheme,
                        scale = FALSE, n_iter_max = n_iter_max, tol = tol)
  if (is.null(fit)) return(NULL)
  wx <- as.numeric((if (!is.null(fit$astar$metabolomics)) fit$astar$metabolomics else fit$a$metabolomics)[, 1L])
  wy <- as.numeric((if (!is.null(fit$astar$protein))      fit$astar$protein      else fit$a$protein)[, 1L])
  tx_tr <- as.numeric(fit$Y$metabolomics[, 1L])
  ty_tr <- as.numeric(fit$Y$protein[, 1L])
  tx_te <- as.numeric(Xte %*% wx)
  ty_te <- as.numeric(Yte %*% wy)
  r_te  <- suppressWarnings(stats::cor(tx_te, ty_te))
  list(r_te = r_te, tx_tr = tx_tr, ty_tr = ty_tr, tx_te = tx_te, ty_te = ty_te)
}

# Step 2B: evaluate multi-component RGCCA via matched-set cross-validation
cv_canonical_cor_cca <- function(X, Y, ncomp, tau = c(0.25, 0.25),
                                 scheme = "factorial", n_folds = 5L, seed = 1821L,
                                 n_iter_max = 100L, tol = 1e-6, strata = NULL) {
  folds <- init_within_pair_folds(X, Y, strata = strata, n_folds = n_folds, seed = seed)
  comp_cors <- matrix(NA_real_, nrow = n_folds, ncol = ncomp)
  for (f in seq_len(n_folds)) {
    fd <- folds[[f]]
    # compute pair-difference Schafer-Strimmer tau* strictly within each training fold
    tau_f <- if (identical(tau, "ss_pairdiff")) {
      c(
        pmin(0.95, pmax(0.02, estimate_tau_pairdiff(fd$Xtr, fd$st_tr))),
        pmin(0.95, pmax(0.02, estimate_tau_pairdiff(fd$Ytr, fd$st_tr)))
      )
    } else {
      tau
    }
    fit <- fit_rgcca_safe(fd$Xtr, fd$Ytr, ncomp = ncomp, tau = tau_f, scheme = scheme,
                          scale = FALSE, n_iter_max = n_iter_max, tol = tol)
    if (is.null(fit)) next
    wx <- if (!is.null(fit$astar$metabolomics)) fit$astar$metabolomics else fit$a$metabolomics
    wy <- if (!is.null(fit$astar$protein))      fit$astar$protein      else fit$a$protein
    x_sc <- fd$Xte %*% wx
    y_sc <- fd$Yte %*% wy
    for (k in seq_len(ncomp)) {
      comp_cors[f, k] <- suppressWarnings(stats::cor(x_sc[, k], y_sc[, k]))
    }
  }
  colMeans(comp_cors, na.rm = TRUE)
}

# Step 2C: tune ridge regularization tau via matched-set cross-validation
tune_rgcca_tau_cv <- function(X, Y, strata, ncomp_tune = 5L, n_folds = 5L,
                              seed = 1821L, n_iter_max = 100L, tol = 1e-6, n_cores = 1L) {
  # cohort-level analytical shrinkage reported if ss_optimal wins; CV computes it per training fold
  Xw_full <- within_pair_decompose(X, strata)
  Yw_full <- within_pair_decompose(Y, strata)
  tau_ss_full <- c(
    pmin(0.95, pmax(0.02, estimate_tau_pairdiff(Xw_full, strata))),
    pmin(0.95, pmax(0.02, estimate_tau_pairdiff(Yw_full, strata)))
  )

  cand_list <- list(
    list(label = "sym_0.05",       tx = 0.05,          ty = 0.05,          cv_tau = c(0.05, 0.05)),
    list(label = "sym_0.10",       tx = 0.10,          ty = 0.10,          cv_tau = c(0.10, 0.10)),
    list(label = "sym_0.25",       tx = 0.25,          ty = 0.25,          cv_tau = c(0.25, 0.25)),
    list(label = "sym_0.50",       tx = 0.50,          ty = 0.50,          cv_tau = c(0.50, 0.50)),
    list(label = "sym_0.75",       tx = 0.75,          ty = 0.75,          cv_tau = c(0.75, 0.75)),
    list(label = "sym_0.90",       tx = 0.90,          ty = 0.90,          cv_tau = c(0.90, 0.90)),
    list(label = "ss_optimal",     tx = tau_ss_full[1], ty = tau_ss_full[2], cv_tau = "ss_pairdiff"),
    list(label = "asym_0.10_0.50", tx = 0.10,          ty = 0.50,          cv_tau = c(0.10, 0.50)),
    list(label = "asym_0.50_0.10", tx = 0.50,          ty = 0.10,          cv_tau = c(0.50, 0.10)),
    list(label = "asym_0.25_0.50", tx = 0.25,          ty = 0.50,          cv_tau = c(0.25, 0.50)),
    list(label = "asym_0.50_0.25", tx = 0.50,          ty = 0.25,          cv_tau = c(0.50, 0.25)),
    list(label = "asym_0.50_0.90", tx = 0.50,          ty = 0.90,          cv_tau = c(0.50, 0.90)),
    list(label = "asym_0.90_0.50", tx = 0.90,          ty = 0.50,          cv_tau = c(0.90, 0.50))
  )

  eval_one_cand <- function(cand) {
    cors <- cv_canonical_cor_cca(
      X, Y, ncomp = ncomp_tune, tau = cand$cv_tau,
      n_folds = n_folds, seed = seed, n_iter_max = n_iter_max, tol = tol, strata = strata
    )
    data.frame(
      candidate         = cand$label,
      tau_metabolomics  = round(cand$tx, 4),
      tau_protein       = round(cand$ty, 4),
      mean_cv_cor       = mean(cors, na.rm = TRUE),
      comp1_cv_cor      = cors[1L],
      stringsAsFactors  = FALSE
    )
  }
  rows <- if (n_cores > 1L && .Platform$OS.type == "unix") {
    parallel::mclapply(cand_list, eval_one_cand, mc.cores = min(as.integer(n_cores), length(cand_list)))
  } else {
    lapply(cand_list, eval_one_cand)
  }
  tab <- dplyr::bind_rows(rows)
  tab <- tab[order(-tab$mean_cv_cor, -tab$comp1_cv_cor), ]
  rownames(tab) <- NULL
  best_row <- tab[1L, , drop = FALSE]
  list(
    tau_best = c(metabolomics = best_row$tau_metabolomics, protein = best_row$tau_protein),
    best_label = best_row$candidate,
    table = tab
  )
}

# ==============================================================================
# Stage 3: training correlation and component-count helpers
# Compute in-sample canonical correlations and read selected component counts
# from component-selection summary files.
# ==============================================================================

# Step 3A: compute training canonical correlations
training_canonical_cor_cca <- function(fit, ncomp) {
  fit <- canonicalize_rgcca(fit)
  vapply(seq_len(ncomp), function(k) suppressWarnings(stats::cor(fit$Y$metabolomics[, k], fit$Y$protein[, k])), numeric(1))
}

# Step 3B: read recommended component count from summary table
recommended_ncomp_from_summary_cca <- function(dataset_name, out_dir = "analysis/003_multi-omics/002_CCA", fallback = 5) {
  path <- file.path(out_dir, dataset_name, "cca-component-selection_summary.csv")
  if (!file.exists(path)) {
    warning(sprintf("No CCA component-selection summary found for %s at %s -- falling back to NCOMP=%d.",
                    dataset_name, path, fallback))
    return(fallback)
  }
  summ <- utils::read.csv(path, stringsAsFactors = FALSE)
  summ <- summ[order(summ$component), ]
  first_gap <- which(is.na(summ$judged_real) | !as.logical(summ$judged_real))[1]
  if (is.na(first_gap)) nrow(summ) else first_gap - 1L
}
