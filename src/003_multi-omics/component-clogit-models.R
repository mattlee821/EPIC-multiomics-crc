# src/003_multi-omics/component-clogit-models.R
#
# Purpose:
#   Provide shared conditional logistic regression, ridge-penalised stability,
#   quartile trend, mutually adjusted two-block, and multiply imputed omnibus
#   likelihood-ratio test helpers for Aim 2 multi-omics component inference.
#
# Run:
#   Sourced by: src/003_multi-omics/001_sPLS/004_spls-analysis.R
#               src/003_multi-omics/002_CCA/004_cca-analysis.R
#               src/003_multi-omics/002_CCA/005_tau-sensitivity.R
#
# Input:
#   None (helper library; expects src/000_functions.R loaded by caller)
#
# Output:
#   None (defines model formulas and estimation helpers in the calling environment)

# ==============================================================================
# Stage 1: packages and model formulas
# Load survival and define outcome, strata, covariate, and formula constants.
# ==============================================================================

# Step 1A: load survival and define model constants
suppressPackageStartupMessages({
  library(survival)
})

OUTCOME_VAR  <- "cncr_caco_clrt"
STRATA_VAR   <- "match_caseset"
ADJUSTED_COV <- "age_recr + bmi_c + alc_re + smoke_stat + pa_index + l_school"
RIDGE_THETA  <- as.numeric(Sys.getenv("RIDGE_THETA", unset = "1"))

FML_COMP_M1 <- stats::as.formula(paste0(OUTCOME_VAR, " ~ .comp + strata(", STRATA_VAR, ")"))
FML_COMP_M2 <- stats::as.formula(paste0(OUTCOME_VAR, " ~ .comp + ", ADJUSTED_COV, " + strata(", STRATA_VAR, ")"))

# ==============================================================================
# Stage 2: single-component conditional logistic models
# Define Rubin-pooled crude, adjusted, ridge-penalised, quartile, and mutually
# adjusted conditional logistic regression helpers.
# ==============================================================================

# Step 2A: fit crude and adjusted component models
fit_component_models_mi <- function(sample_base, imp_list, score_vec, comp_name) {
  d1 <- sample_base
  d1$.comp <- as.numeric(score_vec)
  d2_list <- lapply(imp_list, function(d_k) {
    d_k$.comp <- as.numeric(score_vec)
    d_k
  })
  r1 <- clogit_fit_mi(FML_COMP_M1, list(d1), term = ".comp", method = "exact")
  r2 <- clogit_fit_mi(FML_COMP_M2, d2_list,  term = ".comp", method = "exact")

  data.frame(
    component = c(comp_name, comp_name),
    model     = c("model_1", "model_2"),
    n         = c(r1$n, r2$n),
    nevent    = c(r1$nevent, r2$nevent),
    beta      = c(r1$beta, r2$beta),
    se        = c(r1$se, r2$se),
    or        = c(r1$or, r2$or),
    or_lower  = c(r1$or_lower, r2$or_lower),
    or_upper  = c(r1$or_upper, r2$or_upper),
    pval      = c(r1$pval, r2$pval),
    fmi       = c(r1$fmi, r2$fmi),
    warn      = c(r1$warn, r2$warn),
    stringsAsFactors = FALSE
  )
}

# Step 2B: fit ridge-penalised conditional logistic model
fit_component_ridge_mi <- function(imp_list, score_vec, comp_name, theta = RIDGE_THETA) {
  fml <- stats::as.formula(paste0(
    OUTCOME_VAR, " ~ ridge(.comp, theta = ", theta, ") + ",
    ADJUSTED_COV, " + strata(", STRATA_VAR, ")"
  ))
  m <- length(imp_list)
  betas <- rep(NA_real_, m); ses <- rep(NA_real_, m)
  ns <- rep(NA_integer_, m); evs <- rep(NA_integer_, m)

  for (k in seq_len(m)) {
    d_k <- imp_list[[k]]
    d_k$.comp <- as.numeric(score_vec)
    fit <- tryCatch(survival::clogit(fml, data = d_k, method = "exact"), error = function(e) NULL)
    if (is.null(fit)) next
    cf <- stats::coef(fit)
    vc <- tryCatch(diag(stats::vcov(fit)), error = function(e) NULL)
    if (is.null(vc)) next
    idx <- grep("^ridge\\(\\.comp", names(cf))[1L]
    if (is.na(idx)) next
    b <- unname(cf[idx]); s <- unname(sqrt(vc[idx]))
    if (is.finite(b) && is.finite(s) && s > 0) {
      betas[k] <- b; ses[k] <- s
      ns[k] <- as.integer(fit$n); evs[k] <- as.integer(fit$nevent)
    }
  }
  p <- rubin_pool_scalar(betas, ses, n_vec = ns, nevent_vec = evs)
  data.frame(
    component   = comp_name,
    model       = "ridge_conditional",
    n           = p$n,
    nevent      = p$nevent,
    beta        = p$beta,
    se          = p$se,
    or          = p$or,
    or_lower    = p$or_lower,
    or_upper    = p$or_upper,
    pval        = p$pval,
    fmi         = p$fmi,
    warn        = "OK",
    ridge_theta = theta,
    stringsAsFactors = FALSE
  )
}

# Step 2C: fit combined crude, adjusted, and ridge models
fit_component_full_mi <- function(sample_base, imp_list, score_vec, comp_name) {
  m12 <- fit_component_models_mi(sample_base, imp_list, score_vec, comp_name)
  m12$ridge_theta <- NA_real_
  mr  <- fit_component_ridge_mi(imp_list, score_vec, comp_name)
  dplyr::bind_rows(m12, mr)
}

# Step 2D: fit control-based quartile and trend models
fit_component_quantiles_mi <- function(sample_base, imp_list, score_vec, comp_name, k = 4L) {
  v <- as.numeric(score_vec)
  # reject within-pair centered scores (pair means = 0), which make Q4 vs Q1 non-identifiable
  pair_means <- tapply(v, as.character(sample_base[[STRATA_VAR]]), mean, na.rm = TRUE)
  if (length(pair_means) > 0L && all(is.finite(pair_means)) && max(abs(pair_means)) < 1e-8) {
    stop(sprintf(
      "fit_component_quantiles_mi(%s) received antipodal within-pair scores (max |pair mean| = %.2e < 1e-8). Pass participant-level pooled projected scores instead.",
      comp_name, max(abs(pair_means))
    ))
  }
  ctrl <- v[sample_base[[OUTCOME_VAR]] == 0]
  brk <- unique(stats::quantile(ctrl, probs = seq(0, 1, length.out = k + 1L), na.rm = TRUE))
  brk[1L] <- -Inf; brk[length(brk)] <- Inf
  if (length(brk) < k + 1L) return(NULL)
  q_int <- cut(v, breaks = brk, labels = FALSE, include.lowest = TRUE)
  if (length(unique(q_int[!is.na(q_int)])) < 2L) return(NULL)

  q_fac <- factor(q_int)
  d_list <- lapply(imp_list, function(d_k) {
    d_k$.q      <- q_fac
    d_k$.qtrend <- as.numeric(q_int)
    d_k
  })

  fml_q <- stats::as.formula(paste0(OUTCOME_VAR, " ~ .q + ", ADJUSTED_COV, " + strata(", STRATA_VAR, ")"))
  fml_t <- stats::as.formula(paste0(OUTCOME_VAR, " ~ .qtrend + ", ADJUSTED_COV, " + strata(", STRATA_VAR, ")"))

  rows <- list()
  for (lvl in levels(q_fac)[-1L]) {
    term_nm <- paste0(".q", lvl)
    p_lvl <- clogit_fit_mi(fml_q, d_list, term = term_nm, method = "exact")
    rows[[length(rows) + 1L]] <- data.frame(
      component  = comp_name,
      term       = paste0("Q", lvl, "_vs_Q1"),
      n_in_group = as.integer(sum(q_fac == lvl, na.rm = TRUE)),
      or         = p_lvl$or,
      or_lower   = p_lvl$or_lower,
      or_upper   = p_lvl$or_upper,
      pval       = p_lvl$pval,
      fmi        = p_lvl$fmi,
      stringsAsFactors = FALSE
    )
  }
  p_tr <- clogit_fit_mi(fml_t, d_list, term = ".qtrend", method = "exact")
  rows[[length(rows) + 1L]] <- data.frame(
    component  = comp_name,
    term       = "p_trend",
    n_in_group = as.integer(p_tr$n),
    or         = p_tr$or,
    or_lower   = p_tr$or_lower,
    or_upper   = p_tr$or_upper,
    pval       = p_tr$pval,
    fmi        = p_tr$fmi,
    stringsAsFactors = FALSE
  )
  dplyr::bind_rows(rows)
}

# Step 2E: fit mutually adjusted two-block component model
fit_component_mutually_adjusted_mi <- function(imp_list, metab_vec, prot_vec, comp_name) {
  d_list <- lapply(imp_list, function(d_k) {
    d_k$.comp_metab <- as.numeric(metab_vec)
    d_k$.comp_prot  <- as.numeric(prot_vec)
    d_k
  })
  fml <- stats::as.formula(paste0(
    OUTCOME_VAR, " ~ .comp_metab + .comp_prot + ", ADJUSTED_COV, " + strata(", STRATA_VAR, ")"
  ))
  rm <- clogit_fit_mi(fml, d_list, term = ".comp_metab", method = "exact")
  rp <- clogit_fit_mi(fml, d_list, term = ".comp_prot",  method = "exact")
  data.frame(
    component   = c(comp_name, comp_name),
    model       = c("model_2_mutually_adjusted", "model_2_mutually_adjusted"),
    score_block = c("metabolomics_mutually_adjusted", "protein_mutually_adjusted"),
    n           = c(rm$n, rp$n),
    nevent      = c(rm$nevent, rp$nevent),
    beta        = c(rm$beta, rp$beta),
    se          = c(rm$se, rp$se),
    or          = c(rm$or, rp$or),
    or_lower    = c(rm$or_lower, rp$or_lower),
    or_upper    = c(rm$or_upper, rp$or_upper),
    pval        = c(rm$pval, rp$pval),
    fmi         = c(rm$fmi, rp$fmi),
    warn        = c(rm$warn, rp$warn),
    stringsAsFactors = FALSE
  )
}

# ==============================================================================
# Stage 3: multiply imputed omnibus likelihood-ratio tests
# Define D2 and D3 pooling functions and the global K-df omnibus likelihood-
# ratio test across imputed datasets.
# ==============================================================================

# Step 3A: pool LRT statistics using Li-Meng-Raghunathan-Rubin D2
pool_lrt_d2 <- function(lrt_stats, df_k) {
  d <- lrt_stats[is.finite(lrt_stats) & lrt_stats >= 0]
  m <- length(d)
  if (m == 0L || df_k < 1L) {
    return(list(d2_stat = NA_real_, df1 = df_k, df2 = NA_real_, pval = NA_real_,
                r2 = NA_real_, median_lrt = NA_real_, median_imp_pval = NA_real_, m_used = 0L))
  }
  med_lrt <- stats::median(d)
  med_p   <- stats::pchisq(med_lrt, df = df_k, lower.tail = FALSE)
  if (m == 1L) {
    return(list(d2_stat = d[1L] / df_k, df1 = df_k, df2 = Inf, pval = med_p,
                r2 = 0, median_lrt = med_lrt, median_imp_pval = med_p, m_used = 1L))
  }
  d_bar <- mean(d)
  s_sq  <- stats::var(sqrt(d))
  r2    <- (1 + 1 / m) * s_sq
  if (!is.finite(r2) || r2 <= 1e-12) {
    pval <- stats::pchisq(d_bar, df = df_k, lower.tail = FALSE)
    return(list(d2_stat = d_bar / df_k, df1 = df_k, df2 = Inf, pval = pval,
                r2 = 0, median_lrt = med_lrt, median_imp_pval = med_p, m_used = as.integer(m)))
  }
  # Li et al. (1991, eq. 1.15) finite-m correction factor
  d2  <- max(0, (d_bar / df_k - ((m - 1) / (m + 1)) * r2) / (1 + r2))
  df2 <- (df_k^(-3 / m)) * (m - 1) * (1 + 1 / r2)^2
  pval <- stats::pf(d2, df1 = df_k, df2 = df2, lower.tail = FALSE)
  list(
    d2_stat = d2, df1 = as.integer(df_k), df2 = df2, pval = pval,
    r2 = r2, median_lrt = med_lrt, median_imp_pval = med_p, m_used = as.integer(m)
  )
}

# Step 3B: pool partial LRT statistics using Meng-Rubin D3
pool_lrt_d3 <- function(d_L_vec, d_bar_eval_vec, df_k) {
  ok <- is.finite(d_L_vec) & is.finite(d_bar_eval_vec)
  d_L   <- pmax(0, d_L_vec[ok])
  d_ev  <- d_bar_eval_vec[ok]
  m     <- length(d_L)
  if (m == 0L || df_k < 1L) {
    return(list(d3_stat = NA_real_, df1 = as.integer(df_k), df2 = NA_real_,
                pval = NA_real_, r3 = NA_real_, m_used = 0L))
  }
  d_bar_L  <- mean(d_L)
  d_tilde  <- max(0, mean(d_ev))
  if (m == 1L) {
    return(list(d3_stat = d_tilde / df_k, df1 = as.integer(df_k), df2 = Inf,
                pval = stats::pchisq(d_tilde, df = df_k, lower.tail = FALSE),
                r3 = 0, m_used = 1L))
  }
  r3 <- ((m + 1) / (df_k * (m - 1))) * max(0, d_bar_L - d_tilde)
  if (!is.finite(r3) || r3 <= 1e-12) {
    return(list(d3_stat = d_tilde / df_k, df1 = as.integer(df_k), df2 = Inf,
                pval = stats::pchisq(d_tilde, df = df_k, lower.tail = FALSE),
                r3 = 0, m_used = as.integer(m)))
  }
  d3 <- d_tilde / (df_k * (1 + r3))
  t_val <- df_k * (m - 1)
  df2 <- if (t_val > 4) {
    4 + (t_val - 4) * (1 + (1 - 2 / t_val) / r3)^2
  } else {
    0.5 * t_val * (1 + 1 / df_k) * (1 + 1 / r3)^2
  }
  pval <- stats::pf(d3, df1 = df_k, df2 = df2, lower.tail = FALSE)
  list(
    d3_stat = d3, df1 = as.integer(df_k), df2 = df2,
    pval = pval, r3 = r3, m_used = as.integer(m)
  )
}

# Step 3C: fit global K-df omnibus LRT across imputations
fit_omnibus_lrt_mi <- function(imp_list, score_mat, comp_cols, block_label = "joint") {
  score_mat <- as.matrix(score_mat)
  K <- length(comp_cols)
  safe_cols <- paste0(".c", seq_len(K))
  fml_null <- stats::as.formula(paste0(OUTCOME_VAR, " ~ ", ADJUSTED_COV, " + strata(", STRATA_VAR, ")"))
  fml_full <- stats::as.formula(paste0(OUTCOME_VAR, " ~ ", paste(safe_cols, collapse = " + "),
                                       " + ", ADJUSTED_COV, " + strata(", STRATA_VAR, ")"))

  m <- length(imp_list)
  lrt_vec <- rep(NA_real_, m)
  n_vec   <- rep(NA_integer_, m)
  ev_vec  <- rep(NA_integer_, m)
  coef0_list <- vector("list", m)
  coef1_list <- vector("list", m)
  dat_list   <- vector("list", m)

  for (j in seq_len(m)) {
    d_j <- imp_list[[j]]
    for (c_i in seq_len(K)) d_j[[safe_cols[c_i]]] <- as.numeric(score_mat[, comp_cols[c_i]])
    dat_list[[j]] <- d_j
    fit0 <- tryCatch(survival::clogit(fml_null, data = d_j, method = "exact"), error = function(e) NULL)
    fit1 <- tryCatch(survival::clogit(fml_full, data = d_j, method = "exact"), error = function(e) NULL)
    if (!is.null(fit0) && !is.null(fit1)) {
      ll0 <- fit0$loglik[2L]
      ll1 <- fit1$loglik[2L]
      if (is.finite(ll0) && is.finite(ll1)) {
        lrt_vec[j] <- max(0, 2 * (ll1 - ll0))
        n_vec[j]   <- as.integer(fit1$n)
        ev_vec[j]  <- as.integer(fit1$nevent)
        c0 <- stats::coef(fit0); c1 <- stats::coef(fit1)
        if (all(is.finite(c0)) && all(is.finite(c1))) {
          coef0_list[[j]] <- c0
          coef1_list[[j]] <- c1
        }
      }
    }
  }

  # evaluate partial log-likelihood at pooled parameter vectors (iter.max = 0) for Meng-Rubin D3
  ok_c <- vapply(seq_len(m), function(j) !is.null(coef0_list[[j]]) && !is.null(coef1_list[[j]]), logical(1))
  d_bar_eval_vec <- rep(NA_real_, m)
  if (any(ok_c)) {
    bar0 <- Reduce(`+`, coef0_list[ok_c]) / sum(ok_c)
    bar1 <- Reduce(`+`, coef1_list[ok_c]) / sum(ok_c)
    ctrl0 <- survival::coxph.control(iter.max = 0)
    for (j in which(ok_c)) {
      e0 <- tryCatch(survival::clogit(fml_null, data = dat_list[[j]], method = "exact",
                                      init = bar0, control = ctrl0), error = function(e) NULL)
      e1 <- tryCatch(survival::clogit(fml_full, data = dat_list[[j]], method = "exact",
                                      init = bar1, control = ctrl0), error = function(e) NULL)
      if (!is.null(e0) && !is.null(e1) && is.finite(e0$loglik[1L]) && is.finite(e1$loglik[1L])) {
        d_bar_eval_vec[j] <- 2 * (e1$loglik[1L] - e0$loglik[1L])
      }
    }
  }

  pooled_d2 <- pool_lrt_d2(lrt_vec, df_k = K)
  pooled_d3 <- pool_lrt_d3(lrt_vec, d_bar_eval_vec, df_k = K)

  data.frame(
    score_block        = block_label,
    n_components       = as.integer(K),
    n                  = if (any(is.finite(n_vec))) as.integer(round(stats::median(n_vec, na.rm = TRUE))) else NA_integer_,
    nevent             = if (any(is.finite(ev_vec))) as.integer(round(stats::median(ev_vec, na.rm = TRUE))) else NA_integer_,
    m_imputations_used = pooled_d3$m_used,
    median_lrt_stat    = pooled_d2$median_lrt,
    d3_f_stat          = pooled_d3$d3_stat,
    df1                = pooled_d3$df1,
    df2_d3             = pooled_d3$df2,
    r3_riv             = pooled_d3$r3,
    pval_omnibus_d3    = pooled_d3$pval,
    d2_f_stat          = pooled_d2$d2_stat,
    df2                = pooled_d2$df2,
    r2_riv             = pooled_d2$r2,
    pval_omnibus_d2    = pooled_d2$pval,
    median_imp_pval    = pooled_d2$median_imp_pval,
    stringsAsFactors   = FALSE
  )
}
