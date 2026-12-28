# src/000_functions.R
#
# Purpose:
#   Provide shared helper functions for cohort exclusions, imputed covariate
#   loading, Rubin-pooled conditional logistic regression, dataset I/O,
#   component-count handover, and within-pair multi-omics integration.
#
# Sourced by:
#   Pipeline scripts across src/001_data-processing/, src/002_association/,
#   src/003_multi-omics/, and output/
#
# Input:
#   src/000_colon-definition.R
#
# Output:
#   Defines shared cohort, modelling, dataset, and multi-omics helper functions

source("src/000_colon-definition.R")

# ==============================================================================
# Stage 1: cohort exclusions and subsite definitions
# Enforce matched-set and tumour-morphology exclusions and expose colon subsite
# code constants and matched-set follow-up propagation.
# ==============================================================================

# Step 1A: define matched-set and tumour-morphology exclusion rules
# keep the case row when a subject appears as both case and control
apply_exclusion_rule5 <- function(df, id_col = "idepic_bio", outcome_col = "cncr_caco_clrt", label = "") {
  initial_n <- nrow(df)
  ids_case_and_control <- df |>
    dplyr::filter(.data[[outcome_col]] %in% c(0, 1)) |>
    dplyr::distinct(.data[[id_col]], .data[[outcome_col]]) |>
    dplyr::count(.data[[id_col]]) |>
    dplyr::filter(n > 1) |>
    dplyr::pull(.data[[id_col]])
  df_clean <- df |>
    dplyr::filter(!(.data[[id_col]] %in% ids_case_and_control & .data[[outcome_col]] == 0))
  cat(sprintf("    - [%s]: %d removed control rows (duplicate idepic_bio as case+control).\n", label, initial_n - nrow(df_clean)))
  df_clean
}

# resolve controls shared across multiple matched sets so each subject appears in at most one set
apply_exclusion_rule6 <- function(df, id_col = "idepic_bio", set_col = "match_caseset",
                                  outcome_col = "cncr_caco_clrt", label = "") {
  sampleid_multiple_casesets <- df |>
    dplyr::filter(!is.na(.data[[set_col]])) |>
    dplyr::distinct(.data[[id_col]], .data[[set_col]]) |>
    dplyr::count(.data[[id_col]]) |>
    dplyr::filter(n > 1)
  if (nrow(sampleid_multiple_casesets) == 0) {
    cat(sprintf("    - [%s]: 0 shared controls across multiple matched sets; %d unique subjects remain.\n",
                label, dplyr::n_distinct(df[[id_col]])))
    return(df)
  }

  caseset_sizes <- df |>
    dplyr::filter(!is.na(.data[[set_col]])) |>
    dplyr::distinct(.data[[id_col]], .data[[set_col]]) |>
    dplyr::count(.data[[set_col]], name = "n_sampleid")
  dup_info <- df |>
    dplyr::filter(.data[[id_col]] %in% sampleid_multiple_casesets[[id_col]]) |>
    dplyr::select(dplyr::all_of(c(id_col, set_col, outcome_col))) |>
    dplyr::distinct() |>
    dplyr::left_join(caseset_sizes, by = set_col) |>
    dplyr::filter(.data[[outcome_col]] == 0)
  casesets_to_remove <- dup_info |>
    dplyr::filter(n_sampleid == 1) |>
    dplyr::pull(.data[[set_col]])
  df <- df |> dplyr::filter(!(.data[[set_col]] %in% casesets_to_remove))

  # iteratively drop the lowest-numbered matched set until all shared controls are resolved
  repeat {
    sampleid_multiple_casesets_after <- df |>
      dplyr::filter(!is.na(.data[[set_col]])) |>
      dplyr::distinct(.data[[id_col]], .data[[set_col]]) |>
      dplyr::count(.data[[id_col]]) |>
      dplyr::filter(n > 1)
    if (nrow(sampleid_multiple_casesets_after) == 0L) break

    caseset_sizes_after <- df |>
      dplyr::filter(!is.na(.data[[set_col]])) |>
      dplyr::distinct(.data[[id_col]], .data[[set_col]]) |>
      dplyr::count(.data[[set_col]], name = "n_sampleid")
    dup_info_after <- df |>
      dplyr::filter(.data[[id_col]] %in% sampleid_multiple_casesets_after[[id_col]]) |>
      dplyr::select(dplyr::all_of(c(id_col, set_col, outcome_col))) |>
      dplyr::distinct() |>
      dplyr::left_join(caseset_sizes_after, by = set_col) |>
      dplyr::filter(.data[[outcome_col]] == 0)
    if (nrow(dup_info_after) == 0L) break

    # break ties deterministically by dropping the lowest-numbered matched set
    casesets_to_remove_second <- dup_info_after |>
      dplyr::group_by(.data[[id_col]]) |>
      dplyr::slice_min(.data[[set_col]], n = 1, with_ties = FALSE) |>
      dplyr::pull(.data[[set_col]]) |>
      unique()
    if (length(casesets_to_remove_second) == 0L) break
    df <- df |> dplyr::filter(!(.data[[set_col]] %in% casesets_to_remove_second))
  }
  rem_ctrl_dups <- df |>
    dplyr::filter(!is.na(.data[[set_col]]), .data[[outcome_col]] == 0) |>
    dplyr::distinct(.data[[id_col]], .data[[set_col]]) |>
    dplyr::count(.data[[id_col]]) |>
    dplyr::filter(n > 1)
  stopifnot(nrow(rem_ctrl_dups) == 0L)
  cat(sprintf("    - [%s]: %d remaining unique samples after shared-control resolution.\n",
              label, dplyr::n_distinct(df[[id_col]])))
  df
}

# retain only matched sets with >=2 unique members, >=1 control, and exactly 1 case
apply_exclusion_rule7 <- function(df, id_col = "idepic_bio", set_col = "match_caseset", outcome_col = "cncr_caco_clrt", label = "") {
  check <- df |>
    dplyr::filter(!is.na(.data[[set_col]])) |>
    dplyr::select(dplyr::all_of(c(id_col, set_col, outcome_col))) |>
    dplyr::distinct() |>
    dplyr::group_by(.data[[set_col]]) |>
    dplyr::summarise(
      n_sampleids = dplyr::n_distinct(.data[[id_col]]),
      n_controls = sum(.data[[outcome_col]] == 0, na.rm = TRUE),
      n_cases = sum(.data[[outcome_col]] == 1, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::mutate(passes = (n_sampleids >= 2) & (n_controls >= 1) & (n_cases == 1))
  passing_sets <- check |> dplyr::filter(passes) |> dplyr::pull(.data[[set_col]])
  df_clean <- df |> dplyr::filter(!is.na(.data[[set_col]]) & .data[[set_col]] %in% passing_sets)
  cat(sprintf(
    "    - [%s]: %d/%d matched sets pass integrity check; %d rows / %d subjects remain.\n",
    label, length(passing_sets), nrow(check), nrow(df_clean), dplyr::n_distinct(df_clean[[id_col]])
  ))
  df_clean
}

# exclude subjects flagged with ineligible or excluded tumour morphology in clrt_caco
apply_exclusion_morphology <- function(df, clrt_caco_df, id_col = "idepic_bio",
                                        clrt_id_col = "Idepic_Bio", typ_tumo_col = "Typ_Tumo", label = "") {
  initial_n <- nrow(df)
  excluded_ids <- as.character(clrt_caco_df[[clrt_id_col]][
    clrt_caco_df[[typ_tumo_col]] %in% c("Exc-Morphology excluded", "Exc-Morphology ineligible")
  ])
  df_clean <- df |> dplyr::filter(!(as.character(.data[[id_col]]) %in% excluded_ids))
  cat(sprintf("    - [%s]: %d removed for tumour-morphology exclusion (Typ_Tumo).\n", label, initial_n - nrow(df_clean)))
  df_clean
}

# Step 1B: expose colon subsite constants and matched-set follow-up helper
site_colon    <- COLON_SITE_ALL
site_proximal <- COLON_SITE_PROXIMAL
site_distal   <- COLON_SITE_DISTAL

# propagate each matched set's case follow-up time to all members of that set
add_set_followup_years <- function(df, strata = "match_caseset",
                                   outcome = "cncr_caco_clrt",
                                   fu_col = "followup_years") {
  if (!(fu_col %in% names(df)) || !(strata %in% names(df)) || !(outcome %in% names(df))) {
    df$set_followup_years <- NA_real_
    return(df)
  }
  st <- as.character(df[[strata]])
  is_case <- df[[outcome]] == 1 & !is.na(df[[outcome]])
  case_fu <- tapply(df[[fu_col]][is_case], st[is_case], function(v) {
    v <- v[is.finite(v)]
    if (length(v) == 0L) NA_real_ else v[1L]
  })
  df$set_followup_years <- as.numeric(case_fu[match(st, names(case_fu))])
  df
}

# ==============================================================================
# Stage 2: imputed covariate loading and conditional logistic regression
# Load MICE-RF imputed covariates and run Rubin-pooled conditional logistic
# regression models, stratum contrasts, and interaction tests.
# ==============================================================================

# Step 2A: load single and multiply imputed covariate datasets
# join a single completed covariate imputation (for descriptive inspection)
epic_use_imputed_covariates <- function(
  df,
  id_col = "idepic_bio",
  file = "analysis/001_data-processing/001_multiomics-overlap/covariates-imputed.txt"
) {
  if (!file.exists(file)) {
    stop("Imputed covariates not found: ", file,
         " (run src/001_data-processing/001_multiomics-overlap/002_impute-covariates.R)")
  }
  imp <- utils::read.table(file, sep = "\t", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
  if (!("idepic_bio" %in% names(imp))) {
    stop("Expected 'idepic_bio' column in imputed covariates file: ", file)
  }
  imp$idepic_bio <- as.character(imp$idepic_bio)
  if (anyDuplicated(imp$idepic_bio)) {
    stop("Duplicate idepic_bio rows in imputed covariates file: ", file)
  }
  vars <- setdiff(names(imp), "idepic_bio")
  if (!(id_col %in% names(df))) {
    stop("ID column '", id_col, "' not found in df")
  }
  ids <- as.character(df[[id_col]])
  missing_ids <- sum(!(ids %in% imp$idepic_bio))
  if (missing_ids > 0) {
    stop("Samples without imputed covariates: ", missing_ids)
  }
  df[[id_col]] <- ids
  idx <- match(ids, imp$idepic_bio)
  for (v in vars) df[[v]] <- imp[[v]][idx]
  df$smoke_stat <- factor(df$smoke_stat, levels = c("Never", "Former", "Smoker"))
  df$pa_index   <- factor(df$pa_index,   levels = c("Inactive", "Moderately inactive", "Moderately active", "Active"))
  df$l_school   <- factor(df$l_school,   levels = c("None/Primary", "Secondary", "Technical/professional", "Longer education"))
  if (anyNA(df[, vars, drop = FALSE])) {
    stop("Missing values remain after joining the imputed covariates")
  }
  df
}

# join all m completed MICE-RF covariate imputations into a list of data frames
epic_load_imputed_covariate_list <- function(
  df,
  id_col = "idepic_bio",
  file = "analysis/001_data-processing/001_multiomics-overlap/covariates-imputed-mids.rds"
) {
  if (!file.exists(file)) {
    stop("MICE-RF imputed covariate bundle not found: ", file,
         " (run src/001_data-processing/001_multiomics-overlap/002_impute-covariates.R)")
  }
  bundle <- readRDS(file)
  if (!is.list(bundle) || is.null(bundle$imputations) || length(bundle$imputations) < 1L) {
    stop("Invalid MICE-RF bundle structure in: ", file)
  }
  if (!(id_col %in% names(df))) {
    stop("ID column '", id_col, "' not found in df")
  }
  ids <- as.character(df[[id_col]])
  df[[id_col]] <- ids

  imp_list <- bundle$imputations
  out <- vector("list", length(imp_list))
  for (k in seq_along(imp_list)) {
    imp_k <- imp_list[[k]]
    imp_k$idepic_bio <- as.character(imp_k$idepic_bio)
    if (anyDuplicated(imp_k$idepic_bio)) {
      stop("Duplicate idepic_bio rows in imputation ", k, " of ", file)
    }
    missing_ids <- sum(!(ids %in% imp_k$idepic_bio))
    if (missing_ids > 0) {
      stop("Samples without imputed covariates in imputation ", k, ": ", missing_ids)
    }
    idx <- match(ids, imp_k$idepic_bio)
    d_k <- df
    vars <- setdiff(names(imp_k), "idepic_bio")
    for (v in vars) d_k[[v]] <- imp_k[[v]][idx]
    d_k$smoke_stat <- factor(as.character(d_k$smoke_stat), levels = c("Never", "Former", "Smoker"))
    d_k$pa_index   <- factor(as.character(d_k$pa_index),   levels = c("Inactive", "Moderately inactive", "Moderately active", "Active"))
    d_k$l_school   <- factor(as.character(d_k$l_school),   levels = c("None/Primary", "Secondary", "Technical/professional", "Longer education"))
    if (anyNA(d_k[, vars, drop = FALSE])) {
      stop("Missing values remain after joining imputation ", k)
    }
    out[[k]] <- d_k
  }
  out
}

# Step 2B: pool scalar estimates via Rubin's rules and filter complete matched sets
# pool scalar log-OR estimates and SEs across m imputations using Rubin's rules
rubin_pool_scalar <- function(betas, ses, n_vec = NULL, nevent_vec = NULL, df_com = Inf) {
  ok <- is.finite(betas) & is.finite(ses) & ses > 0
  m <- sum(ok)
  n_out <- if (!is.null(n_vec) && any(is.finite(n_vec[ok]))) as.integer(round(stats::median(n_vec[ok], na.rm = TRUE))) else NA_integer_
  ev_out <- if (!is.null(nevent_vec) && any(is.finite(nevent_vec[ok]))) as.integer(round(stats::median(nevent_vec[ok], na.rm = TRUE))) else NA_integer_

  if (m == 0L) {
    return(list(
      beta = NA_real_, se = NA_real_, stat = NA_real_, df = NA_real_,
      pval = NA_real_, or = NA_real_, or_lower = NA_real_, or_upper = NA_real_,
      fmi = NA_real_, r_riv = NA_real_, u_bar = NA_real_, b_var = NA_real_,
      t_var = NA_real_, m_used = 0L, n = n_out, nevent = ev_out
    ))
  }

  Q <- betas[ok]
  U <- ses[ok]^2
  qbar <- mean(Q)
  ubar <- mean(U)

  if (m == 1L) {
    se_tot <- sqrt(ubar)
    stat <- qbar / se_tot
    pval <- 2 * stats::pnorm(-abs(stat))
    crit <- stats::qnorm(0.975)
    return(list(
      beta = qbar, se = se_tot, stat = stat, df = Inf,
      pval = pval, or = exp(qbar),
      or_lower = exp(qbar - crit * se_tot), or_upper = exp(qbar + crit * se_tot),
      fmi = 0, r_riv = 0, u_bar = ubar, b_var = 0, t_var = ubar,
      m_used = 1L, n = n_out, nevent = ev_out
    ))
  }

  b <- stats::var(Q)
  t_var <- ubar + (1 + 1 / m) * b
  se_tot <- sqrt(t_var)
  r_riv <- (1 + 1 / m) * b / ubar
  lambda <- (1 + 1 / m) * b / t_var

  if (!is.finite(b) || b <= 0 || lambda <= 0) {
    df_val <- if (is.infinite(df_com)) Inf else ((df_com + 1) / (df_com + 3)) * df_com
    fmi <- if (is.infinite(df_val)) 0 else 2 / (df_val + 3)
  } else {
    df_old <- (m - 1) / (lambda^2)
    if (is.infinite(df_com)) {
      df_val <- df_old
    } else {
      tmp <- (1 - lambda) * (1 + df_com) * df_com
      df_val <- (m - 1) * tmp / ((df_com + 3) * (m - 1) + (lambda^2) * tmp)
    }
    fmi <- (r_riv + 2 / (df_val + 3)) / (r_riv + 1)
  }

  stat <- qbar / se_tot
  if (is.infinite(df_val)) {
    pval <- 2 * stats::pnorm(-abs(stat))
    crit <- stats::qnorm(0.975)
  } else {
    pval <- 2 * stats::pt(-abs(stat), df = df_val)
    crit <- stats::qt(0.975, df = df_val)
  }

  list(
    beta = qbar, se = se_tot, stat = stat, df = df_val,
    pval = pval, or = exp(qbar),
    or_lower = exp(qbar - crit * se_tot), or_upper = exp(qbar + crit * se_tot),
    fmi = fmi, r_riv = r_riv, u_bar = ubar, b_var = b, t_var = t_var,
    m_used = as.integer(m), n = n_out, nevent = ev_out
  )
}

# retain only complete matched sets (1 case and >=1 control) so N reflects analysed pairs
epic_complete_sets <- function(df, strata = "match_caseset", outcome = "cncr_caco_clrt") {
  keep_non_na <- !is.na(df[[strata]]) & !is.na(df[[outcome]])
  df <- df[keep_non_na, , drop = FALSE]
  if (nrow(df) == 0L) return(df)
  st <- as.character(df[[strata]])
  n_case <- tapply(df[[outcome]] == 1, st, sum)
  n_ctrl <- tapply(df[[outcome]] == 0, st, sum)
  ok <- names(n_case)[n_case == 1 & n_ctrl >= 1]
  df[st %in% ok, , drop = FALSE]
}

# Step 2C: fit pooled conditional logistic regression models, contrasts, and interactions
# fit survival::clogit across m imputed datasets and pool the target coefficient
clogit_fit_mi <- function(formula, data_list, term = ".feat", method = "exact", df_com = Inf) {
  if (is.data.frame(data_list)) data_list <- list(data_list)
  m <- length(data_list)
  betas <- rep(NA_real_, m)
  ses   <- rep(NA_real_, m)
  ns    <- rep(NA_integer_, m)
  evs   <- rep(NA_integer_, m)
  all_warns <- character(0)

  for (k in seq_len(m)) {
    warns_k <- character(0)
    fit <- withCallingHandlers(
      tryCatch(
        survival::clogit(formula, data = data_list[[k]], method = method),
        error = function(e) { warns_k <<- c(warns_k, paste0("Error: ", conditionMessage(e))); NULL }
      ),
      warning = function(w) {
        warns_k <<- c(warns_k, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    if (length(warns_k) > 0) all_warns <- c(all_warns, warns_k)
    if (is.null(fit)) next
    ct <- summary(fit)$coefficients
    if (!(term %in% rownames(ct))) next
    b <- unname(ct[term, "coef"])
    s <- unname(ct[term, "se(coef)"])
    if (is.finite(b) && is.finite(s) && s > 0) {
      betas[k] <- b
      ses[k]   <- s
      ns[k]    <- as.integer(fit$n)
      evs[k]   <- as.integer(fit$nevent)
    }
  }

  pooled <- rubin_pool_scalar(betas, ses, n_vec = ns, nevent_vec = evs, df_com = df_com)
  pooled$warn      <- if (length(all_warns) > 0) paste(unique(all_warns), collapse = "; ") else "OK"
  pooled$betas_raw <- betas
  pooled$ses_raw   <- ses
  pooled
}

# compute unconstrained Rubin-pooled stratum contrast across disjoint matched-set strata
clogit_contrast_mi <- function(fit_a, fit_b, n_params = 1L) {
  ba <- fit_a$betas_raw; sa <- fit_a$ses_raw
  bb <- fit_b$betas_raw; sb <- fit_b$ses_raw
  stopifnot(length(ba) == length(bb), length(sa) == length(sb))
  deltas <- bb - ba
  ses    <- sqrt(sa^2 + sb^2)
  n_tot  <- as.integer(if (is.na(fit_a$n) || is.na(fit_b$n)) NA_integer_ else fit_a$n + fit_b$n)
  ev_tot <- as.integer(if (is.na(fit_a$nevent) || is.na(fit_b$nevent)) NA_integer_ else fit_a$nevent + fit_b$nevent)
  df_com <- if (is.finite(ev_tot) && ev_tot > 2L * n_params) as.numeric(ev_tot - 2L * n_params) else Inf

  pooled <- rubin_pool_scalar(deltas, ses, n_vec = rep(n_tot, length(deltas)),
                              nevent_vec = rep(ev_tot, length(deltas)), df_com = df_com)
  warns <- unique(c(
    if (!identical(fit_a$warn, "OK")) paste0("A: ", fit_a$warn) else character(0),
    if (!identical(fit_b$warn, "OK")) paste0("B: ", fit_b$warn) else character(0)
  ))
  data.frame(
    beta_int   = pooled$beta,
    se_int     = pooled$se,
    z_het      = pooled$stat,
    pval_het   = pooled$pval,
    fmi_int    = pooled$fmi,
    n_int      = n_tot,
    nevent_int = ev_tot,
    warn_int   = if (length(warns) > 0L) paste(warns, collapse = "; ") else "OK",
    stringsAsFactors = FALSE
  )
}

# fit a conditional logistic regression model with a feature-by-modifier interaction term
clogit_interaction <- function(formula, data, term, method = "exact") {
  out <- data.frame(
    beta_int   = NA_real_,
    se_int     = NA_real_,
    z_het      = NA_real_,
    pval_het   = NA_real_,
    n_int      = nrow(data),
    nevent_int = NA_integer_,
    warn_int   = "OK",
    stringsAsFactors = FALSE
  )
  warns <- character(0)
  fit <- withCallingHandlers(
    tryCatch(
      survival::clogit(formula, data = data, method = method),
      error = function(e) { warns <<- c(warns, paste0("Error: ", conditionMessage(e))); NULL }
    ),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  if (length(warns) > 0) out$warn_int <- paste(unique(warns), collapse = "; ")
  if (is.null(fit)) return(out)
  ct <- summary(fit)$coefficients
  if (!(term %in% rownames(ct))) return(out)
  b <- unname(ct[term, "coef"])
  s <- unname(ct[term, "se(coef)"])
  if (!is.finite(b) || !is.finite(s) || s <= 0) return(out)
  out$beta_int   <- b
  out$se_int     <- s
  out$z_het      <- unname(ct[term, "z"])
  out$pval_het   <- unname(ct[term, "Pr(>|z|)"])
  out$n_int      <- as.integer(fit$n)
  out$nevent_int <- as.integer(fit$nevent)
  out
}

# pool clogit_interaction() estimates across m multiply imputed datasets
clogit_interaction_mi <- function(formula, data_list, term, method = "exact", df_com = Inf) {
  if (is.data.frame(data_list)) data_list <- list(data_list)
  m <- length(data_list)
  fits <- lapply(data_list, function(d_k) clogit_interaction(formula, data = d_k, term = term, method = method))
  betas <- vapply(fits, function(f) f$beta_int, numeric(1))
  ses   <- vapply(fits, function(f) f$se_int,   numeric(1))
  ns    <- vapply(fits, function(f) f$n_int,    integer(1))
  evs   <- vapply(fits, function(f) f$nevent_int, integer(1))
  warns <- unique(unlist(lapply(fits, function(f) if (!identical(f$warn_int, "OK")) f$warn_int else character(0))))

  pooled <- rubin_pool_scalar(betas, ses, n_vec = ns, nevent_vec = evs, df_com = df_com)
  data.frame(
    beta_int   = pooled$beta,
    se_int     = pooled$se,
    z_het      = pooled$stat,
    pval_het   = pooled$pval,
    fmi_int    = pooled$fmi,
    n_int      = if (is.na(pooled$n)) nrow(data_list[[1]]) else pooled$n,
    nevent_int = pooled$nevent,
    warn_int   = if (length(warns) > 0) paste(warns, collapse = "; ") else "OK",
    stringsAsFactors = FALSE
  )
}

# ==============================================================================
# Stage 3: dataset naming, block loading, and component-count handover
# Resolve canonical dataset directory names, load preprocessed omics blocks, and
# pass validated NCOMP and RGCCA tau recommendations between pipeline stages.
# ==============================================================================

# Step 3A: resolve dataset names, omics block loaders, and cohort log path
# map mode and ICC threshold to the canonical dataset directory name
get_dataset_name <- function(mode, overlap_status = NULL, icc_threshold = NULL) {
  mode <- tolower(mode)
  stopifnot(mode %in% c("pos", "neg", "combined", "clustered", "proteomics"))
  if (mode == "proteomics") return("proteomics")
  stopifnot(identical(overlap_status, "main"))
  base <- mode
  if (!is.null(icc_threshold)) {
    base <- paste0(base, "-icc", round(icc_threshold * 100))
  }
  base
}

# load a preprocessed metabolomics feature block and aligned sample metadata
load_metabolomics_block <- function(mode, icc_threshold, metab_root = "analysis/001_data-processing/002_metabolomics") {
  mode <- tolower(mode)
  stopifnot(mode %in% c("pos", "neg", "combined", "clustered"))
  dataset_name <- get_dataset_name(mode, "main", icc_threshold)
  final <- readRDS(file.path(metab_root, dataset_name, "final.rds"))
  list(df = final$df, sample = final$sample, dataset_version = final$dataset_version)
}

# load the preprocessed proteomics block (using MAR-imputed matrix for Aim 2 when available)
load_proteomics_block <- function(for_aim2 = TRUE,
                                  prot_path = "analysis/001_data-processing/003_proteomics/final.rds") {
  final <- readRDS(prot_path)
  mat <- if (isTRUE(for_aim2) && !is.null(final$df_imputed)) final$df_imputed else final$df
  list(df = mat, sample = final$sample, dataset_version = final$dataset_version)
}

# return the unified cohort-construction log path (unused arguments retained for call-site compatibility)
get_cohort_log_path <- function(mode = NULL, overlap_status = NULL) {
  file.path("log/001_data-processing/001_multiomics-overlap", "001_data-process.log")
}

# Step 3B: write and validate component-count and RGCCA tau recommendations
# return the CSV path storing the selected NCOMP and RGCCA tau for a method and dataset
ncomp_recommendation_path <- function(method, dataset_name) {
  subdir <- switch(method,
    spls = "001_sPLS",
    cca  = "002_CCA",
    stop(sprintf("unknown method '%s' -- expected 'spls' or 'cca'", method)))
  file.path("analysis/003_multi-omics", subdir, dataset_name,
            sprintf("%s-component-selection_recommended-ncomp.csv", method))
}

# write the recommended NCOMP (and CV-tuned RGCCA tau) with dataset dimension provenance
write_recommended_ncomp <- function(method, dataset_name, recommended_ncomp, n_real,
                                    ncomp_ceiling, n_null_reps, n_subjects,
                                    n_features_metab, n_features_protein,
                                    tau_metabolomics = NA_real_, tau_protein = NA_real_,
                                    tau_selection_method = NA_character_) {
  rec <- data.frame(
    method = method, dataset_name = dataset_name,
    recommended_ncomp = as.integer(recommended_ncomp),
    n_components_judged_real = as.integer(n_real),
    contiguous = identical(as.integer(n_real), as.integer(recommended_ncomp)),
    ncomp_ceiling = as.integer(ncomp_ceiling), n_null_reps = as.integer(n_null_reps),
    n_subjects = as.integer(n_subjects),
    n_features_metab = as.integer(n_features_metab),
    n_features_protein = as.integer(n_features_protein),
    tau_metabolomics = as.numeric(tau_metabolomics),
    tau_protein = as.numeric(tau_protein),
    tau_selection_method = as.character(tau_selection_method),
    generated_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    stringsAsFactors = FALSE)
  path <- ncomp_recommendation_path(method, dataset_name)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(rec, path, row.names = FALSE)
  cat(sprintf("  Written: %s (recommended_ncomp = %d%s)\n",
              path, rec$recommended_ncomp,
              if (!is.na(rec$tau_metabolomics)) sprintf(", tau = [%.3f, %.3f]", rec$tau_metabolomics, rec$tau_protein) else ""))
  invisible(rec)
}

# read the CV-tuned RGCCA regularisation vector c(metabolomics, protein), allowing TAU_OVERRIDE
read_recommended_tau <- function(dataset_name) {
  override <- Sys.getenv("TAU_OVERRIDE", unset = "")
  if (nzchar(override)) {
    parts <- trimws(strsplit(override, ",")[[1]])
    vals <- if (length(parts) == 1L) rep(as.numeric(parts[1]), 2L) else as.numeric(parts[1:2])
    stopifnot(all(is.finite(vals)), all(vals > 0), all(vals <= 1))
    cat(sprintf("TAU = [%.3f, %.3f] (OVERRIDE via TAU_OVERRIDE env var)\n", vals[1], vals[2]))
    return(c(metabolomics = vals[1], protein = vals[2]))
  }
  path <- ncomp_recommendation_path("cca", dataset_name)
  if (!file.exists(path)) {
    stop("No CCA component-selection recommendation found for tau lookup: ", path)
  }
  rec <- utils::read.csv(path, stringsAsFactors = FALSE)
  if (!all(c("tau_metabolomics", "tau_protein") %in% names(rec)) ||
      is.na(rec$tau_metabolomics[1]) || is.na(rec$tau_protein[1])) {
    stop("STALE CCA recommendation file lacks CV-tuned tau_metabolomics/tau_protein: ", path,
         "\n  Rerun src/003_multi-omics/002_CCA/001_component-selection.R first.")
  }
  vals <- c(metabolomics = as.numeric(rec$tau_metabolomics[1]),
            protein      = as.numeric(rec$tau_protein[1]))
  stopifnot(all(is.finite(vals)), all(vals > 0), all(vals <= 1))
  cat(sprintf("CV-tuned RGCCA tau = [metab=%.3f, prot=%.3f] (read from %s)\n",
              vals["metabolomics"], vals["protein"], path))
  vals
}

# read NCOMP recommendation and error if missing or inconsistent with loaded data dimensions
read_recommended_ncomp <- function(method, dataset_name,
                                   n_features_metab = NULL, n_features_protein = NULL,
                                   n_subjects = NULL, allow_zero = FALSE) {
  override <- Sys.getenv("NCOMP", unset = "")
  if (nzchar(override)) {
    n <- as.integer(override)
    stopifnot(!is.na(n), if (isTRUE(allow_zero)) n >= 0L else n >= 1L)
    cat(sprintf("NCOMP = %d (OVERRIDE via NCOMP env var -- recommendation file ignored)\n", n))
    return(n)
  }

  path <- ncomp_recommendation_path(method, dataset_name)
  if (!file.exists(path)) {
    stop(sprintf(paste0(
      "no NCOMP recommendation for %s / %s.\n",
      "  Expected: %s\n",
      "  Run 001_component-selection.sh for this dataset first (step 3.1 in ",
      "src/000_run.sh), or set NCOMP=<n> to override for a one-off run."),
      method, dataset_name, path))
  }
  rec <- utils::read.csv(path, stringsAsFactors = FALSE)
  stopifnot(nrow(rec) == 1)

  mismatches <- character(0)
  chk <- function(observed, recorded, label) {
    if (!is.null(observed) && !is.null(recorded) && !is.na(recorded) && as.integer(observed) != as.integer(recorded)) {
      mismatches <<- c(mismatches, sprintf("%s: now %d, recommendation derived on %d",
                                           label, as.integer(observed), as.integer(recorded)))
    }
  }
  chk(n_subjects,         rec$n_subjects,         "subjects")
  chk(n_features_metab,   rec$n_features_metab,   "metabolomics features")
  chk(n_features_protein, rec$n_features_protein, "protein features")
  if (length(mismatches) > 0) {
    stop(sprintf(paste0(
      "STALE NCOMP recommendation for %s / %s.\n    %s\n",
      "  The data changed since 001_component-selection.sh was run, so its ",
      "recommended NCOMP (%d, generated %s) no longer describes this dataset.\n",
      "  Rerun 001_component-selection.sh for this dataset, then rerun this script."),
      method, dataset_name, paste(mismatches, collapse = "\n    "),
      rec$recommended_ncomp, rec$generated_at))
  }

  n_rec <- as.integer(rec$recommended_ncomp)
  if (is.na(n_rec) || (n_rec < 1L && !isTRUE(allow_zero)) || n_rec < 0L) {
    stop(sprintf(paste0(
      "Component selection for %s / %s recommended NCOMP = %s (< 1).\n",
      "  Inspect %s before running downstream fits (or override via NCOMP=<n>)."),
      method, dataset_name, as.character(rec$recommended_ncomp), path))
  }
  if (n_rec == 0L) {
    cat(sprintf("NCOMP = 0 (read from %s, generated %s) -- no components beat the permutation null.\n",
                path, rec$generated_at))
    return(0L)
  }

  cat(sprintf("NCOMP = %d (read from %s, generated %s)\n",
              n_rec, path, rec$generated_at))
  if (!isTRUE(as.logical(rec$contiguous))) {
    cat(sprintf(paste0("  NOTE: component-selection found %d components judged real but only the ",
                       "first %d contiguously -- see the summary CSV alongside.\n"),
                rec$n_components_judged_real, n_rec))
  }
  n_rec
}

# ==============================================================================
# Stage 4: multi-omics linear algebra and safe I/O helpers
# Provide sign canonicalisation, joint scoring, within-pair decomposition,
# shrinkage estimation, permutation nulls, loading diagnostics, Hungarian
# matching, and defensive CSV reading.
# ==============================================================================

# Step 4A: canonicalise RGCCA signs, compute joint scores, and normalise concatenated loadings
# enforce non-negative inter-block correlation per component under factorial RGCCA sign symmetry
canonicalize_rgcca <- function(fit) {
  if (is.null(fit) || is.null(fit$Y) || length(fit$Y) < 2L) return(fit)
  k_max <- ncol(fit$Y[[1]])
  for (k in seq_len(k_max)) {
    r <- suppressWarnings(stats::cor(fit$Y[[1]][, k], fit$Y[[2]][, k], use = "complete.obs"))
    if (!is.na(r) && r < 0) {
      fit$Y[[2]][, k] <- -fit$Y[[2]][, k]
      if (!is.null(fit$a) && length(fit$a) >= 2L) fit$a[[2]][, k] <- -fit$a[[2]][, k]
      if (!is.null(fit$astar) && length(fit$astar) >= 2L) fit$astar[[2]][, k] <- -fit$astar[[2]][, k]
    }
  }
  fit
}

# average sign-aligned, standardised block variates into equal-weighted joint scores
joint_block_scores <- function(Y1, Y2) {
  Y1 <- as.matrix(Y1); Y2 <- as.matrix(Y2)
  stopifnot(nrow(Y1) == nrow(Y2), ncol(Y1) == ncol(Y2))
  K <- ncol(Y1)
  out <- matrix(NA_real_, nrow = nrow(Y1), ncol = K, dimnames = list(rownames(Y1), colnames(Y1)))
  std_vec <- function(v) {
    s <- stats::sd(v, na.rm = TRUE)
    if (is.na(s) || s == 0) rep(0, length(v)) else (v - mean(v, na.rm = TRUE)) / s
  }
  for (k in seq_len(K)) {
    v1 <- Y1[, k]; v2 <- Y2[, k]
    r <- suppressWarnings(stats::cor(v1, v2, use = "complete.obs"))
    if (!is.na(r) && r < 0) v2 <- -v2
    out[, k] <- (std_vec(v1) + std_vec(v2)) / 2
  }
  out
}

# unit-normalise each block's loadings before concatenation so each block contributes 50% norm
concat_unit_block_loadings <- function(A1, A2) {
  A1 <- as.matrix(A1); A2 <- as.matrix(A2)
  stopifnot(ncol(A1) == ncol(A2))
  norm_block <- function(M) {
    apply(M, 2, function(v) {
      nrm <- sqrt(sum(v^2))
      if (is.na(nrm) || nrm == 0) rep(0, length(v)) else v / nrm
    })
  }
  A1u <- norm_block(A1); if (is.null(dim(A1u))) A1u <- matrix(A1u, ncol = 1)
  A2u <- norm_block(A2); if (is.null(dim(A2u))) A2u <- matrix(A2u, ncol = 1)
  L <- rbind(A1u, A2u)
  apply(L, 2, function(v) {
    nrm <- sqrt(sum(v^2))
    if (is.na(nrm) || nrm == 0) rep(0, length(v)) else v / nrm
  })
}

# Step 4B: perform within-pair decomposition, pair-difference shrinkage estimation, and standardisation
# subtract matched-set means per feature (fold-safe because matched sets are never split across folds)
within_pair_decompose <- function(mat, strata_vec) {
  M <- as.matrix(mat)
  storage.mode(M) <- "numeric"
  stopifnot(nrow(M) == length(strata_vec))
  st <- as.character(strata_vec)
  stopifnot(!anyNA(st))
  out <- M
  idx_list <- split(seq_len(nrow(M)), st)
  for (idx in idx_list) {
    if (length(idx) == 1L) {
      out[idx, ] <- 0
    } else if (length(idx) == 2L) {
      mu <- 0.5 * (M[idx[1L], ] + M[idx[2L], ])
      out[idx[1L], ] <- M[idx[1L], ] - mu
      out[idx[2L], ] <- M[idx[2L], ] - mu
    } else {
      mu <- colMeans(M[idx, , drop = FALSE], na.rm = TRUE)
      out[idx, ] <- sweep(M[idx, , drop = FALSE], 2L, mu, "-")
    }
  }
  dimnames(out) <- dimnames(M)
  out
}

# estimate order-invariant Schafer-Strimmer shrinkage tau* from pair differences (effective N = M pairs)
estimate_tau_pairdiff <- function(X_w, strata_vec) {
  X <- as.matrix(X_w)
  storage.mode(X) <- "numeric"
  p <- ncol(X)
  if (p <= 1L) return(1.0)
  st <- as.character(strata_vec)
  idx_list <- split(seq_len(nrow(X)), st)
  pair_idx <- idx_list[lengths(idx_list) == 2L]
  M <- length(pair_idx)
  if (M < 3L) {
    return(as.numeric(RGCCA:::tau.estimate(X)))
  }
  i1 <- vapply(pair_idx, `[`, integer(1), 1L)
  i2 <- vapply(pair_idx, `[`, integer(1), 2L)
  D <- X[i1, , drop = FALSE] - X[i2, , drop = FALSE]
  col_s <- sqrt(colSums(D^2) / (M - 1L))
  valid_cols <- is.finite(col_s) & col_s > 0
  if (sum(valid_cols) <= 1L) return(1.0)
  Z <- sweep(D[, valid_cols, drop = FALSE], 2L, col_s[valid_cols], "/")
  cross_Z <- crossprod(Z)
  R <- cross_Z / (M - 1L)
  V <- (M / ((M - 1L)^3)) * (crossprod(Z^2) - (1 / M) * (cross_Z^2))
  diag(V) <- 0
  diag(R) <- 0
  denom <- sum(R^2)
  if (!is.finite(denom) || denom <= 0) return(1.0)
  tau <- sum(V) / denom
  as.numeric(max(min(tau, 1.0), 0.0))
}

# centre within matched sets and scale a component score vector to unit within-pair SD
standardize_within_pair <- function(vec, strata_vec) {
  v <- as.numeric(vec)
  st <- as.character(strata_vec)
  stopifnot(length(v) == length(st))
  w <- v
  for (idx in split(seq_along(v), st)) {
    w[idx] <- v[idx] - mean(v[idx], na.rm = TRUE)
  }
  sd_w <- stats::sd(w, na.rm = TRUE)
  if (!is.finite(sd_w) || sd_w == 0) {
    list(score = rep(0, length(w)), sd_within = 0)
  } else {
    list(score = as.numeric(w / sd_w), sd_within = sd_w)
  }
}

# Step 4C: generate pair-preserving permutations and compute loading and matching diagnostics
# permute whole matched sets of Y_w with random within-pair sign flips to break cross-block links
permute_pairs_within_design <- function(Y_w, strata_vec, seed = 821L, sign_flip = TRUE) {
  set.seed(seed)
  Y <- as.matrix(Y_w)
  st <- as.character(strata_vec)
  idx_list <- split(seq_len(nrow(Y)), st)
  sizes <- lengths(idx_list)
  out <- matrix(NA_real_, nrow = nrow(Y), ncol = ncol(Y), dimnames = dimnames(Y))

  # permute strictly among sets of equal size (all sets are size 2 in 1:1 EPIC)
  for (sz in unique(sizes)) {
    set_names_sz <- names(idx_list)[sizes == sz]
    perm_names   <- if (length(set_names_sz) > 1L) sample(set_names_sz) else set_names_sz
    for (j in seq_along(set_names_sz)) {
      dst_idx <- idx_list[[set_names_sz[j]]]
      src_idx <- idx_list[[perm_names[j]]]
      if (isTRUE(sign_flip) && sz == 2L && stats::runif(1L) < 0.5) {
        src_idx <- rev(src_idx)
      }
      out[dst_idx, ] <- Y[src_idx, , drop = FALSE]
    }
  }
  out
}

# compute cross-block loadings cor(X_w, Z_y), cor(Y_w, Z_x) and intra-block structure loadings
compute_cross_loadings <- function(X_w, Y_w, Z_x, Z_y, comp_names = NULL) {
  X_w <- as.matrix(X_w); Y_w <- as.matrix(Y_w)
  Z_x <- as.matrix(Z_x); Z_y <- as.matrix(Z_y)
  K <- ncol(Z_x)
  if (is.null(comp_names)) comp_names <- paste0("C", seq_len(K))
  cl_metab <- suppressWarnings(stats::cor(X_w, Z_y, use = "pairwise.complete.obs"))
  cl_prot  <- suppressWarnings(stats::cor(Y_w, Z_x, use = "pairwise.complete.obs"))
  sl_metab <- suppressWarnings(stats::cor(X_w, Z_x, use = "pairwise.complete.obs"))
  sl_prot  <- suppressWarnings(stats::cor(Y_w, Z_y, use = "pairwise.complete.obs"))
  colnames(cl_metab) <- colnames(cl_prot) <- colnames(sl_metab) <- colnames(sl_prot) <- comp_names
  list(
    cross_metabolomics = cl_metab,
    cross_protein      = cl_prot,
    struct_metabolomics = sl_metab,
    struct_protein      = sl_prot
  )
}

# find optimal 1-to-1 Hungarian component matching maximising sum of |congruence|
match_components_hungarian <- function(cong_mat) {
  M <- as.matrix(cong_mat)
  A <- abs(M)
  A[!is.finite(A)] <- 0
  nr <- nrow(A); nc <- ncol(A)
  stopifnot(nr <= nc)

  if (requireNamespace("clue", quietly = TRUE)) {
    matched_idx <- as.integer(clue::solve_LSAP(A, maximum = TRUE))
  } else {
    # greedy fallback when clue is unavailable
    matched_idx <- rep(NA_integer_, nr)
    avail <- seq_len(nc)
    rem   <- seq_len(nr)
    while (length(rem) > 0L) {
      subA <- A[rem, avail, drop = FALSE]
      pos  <- which(subA == max(subA), arr.ind = TRUE)[1, ]
      r_id <- rem[pos[1L]]; c_id <- avail[pos[2L]]
      matched_idx[r_id] <- c_id
      rem   <- setdiff(rem, r_id)
      avail <- setdiff(avail, c_id)
    }
  }
  matched_cong <- M[cbind(seq_len(nr), matched_idx)]
  second_best <- vapply(seq_len(nr), function(i) {
    others <- A[i, -matched_idx[i]]
    if (length(others) == 0L) NA_real_ else max(others)
  }, numeric(1))
  list(
    matched_idx  = matched_idx,
    matched_cong = matched_cong,
    abs_cong     = abs(matched_cong),
    second_best  = second_best,
    gap          = abs(matched_cong) - second_best
  )
}

# compute absolute cosine similarity between component loadings and block PC1
pc1_cosine_similarity <- function(block_mat, loadings_mat) {
  B <- as.matrix(block_mat)
  L <- as.matrix(loadings_mat)
  pr <- stats::prcomp(B, center = TRUE, scale. = FALSE, rank. = 1L)
  v1 <- as.numeric(pr$rotation[, 1L])
  v1 <- v1 / sqrt(sum(v1^2))
  apply(L, 2L, function(w) {
    nrm <- sqrt(sum(w^2))
    if (!is.finite(nrm) || nrm == 0) NA_real_ else abs(sum(w * v1) / nrm)
  })
}

# Step 4D: read CSV files defensively
# return NULL if a CSV file is missing or empty
safe_read_csv <- function(path) {
  if (!file.exists(path)) return(NULL)
  if (isTRUE(file.info(path)$size == 0)) return(NULL)
  lines <- readLines(path, warn = FALSE)
  if (length(lines) == 0 || all(!nzchar(trimws(lines))) || identical(trimws(lines), '""')) return(NULL)
  tryCatch(utils::read.csv(path, stringsAsFactors = FALSE), error = function(e) NULL)
}
