# src/003_multi-omics/004_component-reproducibility.R
#
# Purpose:
#   Evaluate component-level reproducibility for within-pair sPLS and
#   regularized RGCCA decompositions via without-replacement matched-pair
#   subsampling, pair-permutation null calibration, disjoint split-half
#   congruence, and out-of-bag association stability.
#
# Run:
#   Interactive: METHOD=cca MODE=clustered ICC_THRESHOLD=0.75 N_SUB=200 N_NULL=100 N_CORES=20 Rscript src/003_multi-omics/004_component-reproducibility.R
#   SLURM:       sbatch src/003_multi-omics/004_component-reproducibility.sh
#
# Input:
#   analysis/001_data-processing/002_metabolomics/<dataset>/final.rds
#   analysis/001_data-processing/003_proteomics/final.rds
#   analysis/001_data-processing/001_multiomics-overlap/covariates-imputed.txt
#   analysis/003_multi-omics/<001_sPLS|002_CCA>/<dataset>/tables/<method>-summary.csv
#   analysis/003_multi-omics/<001_sPLS|002_CCA>/<dataset>/results/<method>_loadings_<metabolomics|protein>.csv
#   analysis/003_multi-omics/<001_sPLS|002_CCA>/<dataset>/results/<method>_cross-loadings_<metabolomics|protein>.csv
#   analysis/003_multi-omics/<001_sPLS|002_CCA>/<dataset>/results/<method>_point-estimates.csv
#   analysis/003_multi-omics/002_CCA/<dataset>/cca-component-selection_recommended-ncomp.csv (when METHOD=cca)
#
# Output:
#   analysis/003_multi-omics/<001_sPLS|002_CCA>/<dataset>/results/component-reproducibility_reps.csv
#   analysis/003_multi-omics/<001_sPLS|002_CCA>/<dataset>/results/component-reproducibility_by-frac.csv
#   analysis/003_multi-omics/<001_sPLS|002_CCA>/<dataset>/results/component-reproducibility_summary.csv
#   analysis/003_multi-omics/<001_sPLS|002_CCA>/<dataset>/results/component-reproducibility_split-half.csv

rm(list = ls())
t0 <- Sys.time()
source("src/000_source.R")
source("src/000_functions.R")

# ==============================================================================
# Stage 1: setup and runtime configuration
# Load method-specific helpers and configure subsampling, null, and path
# parameters.
# ==============================================================================

# Step 1A: source helpers and parse environment parameters
METHOD <- tolower(Sys.getenv("METHOD", unset = "cca"))
stopifnot(METHOD %in% c("spls", "cca"))
if (METHOD == "spls") {
  suppressPackageStartupMessages(library(mixOmics))
  source("src/003_multi-omics/001_sPLS/spls-helpers.R")
} else {
  source("src/003_multi-omics/002_CCA/cca-helpers.R")
}

MODE               <- tolower(Sys.getenv("MODE", unset = "clustered"))
ICC_THRESHOLD      <- as.numeric(Sys.getenv("ICC_THRESHOLD", unset = "0.75"))
SUBSAMPLE_FRACS    <- as.numeric(strsplit(Sys.getenv("SUBSAMPLE_FRACS", unset = "0.50,0.70,0.85"), ",")[[1]])
PRIMARY_FRAC       <- as.numeric(Sys.getenv("PRIMARY_FRAC", unset = "0.85"))
N_SUB              <- as.integer(Sys.getenv("N_SUB", unset = Sys.getenv("N_BOOT", unset = "300")))
N_NULL             <- as.integer(Sys.getenv("N_NULL", unset = "100"))
N_CORES            <- suppressWarnings(as.integer(Sys.getenv("N_CORES", unset = Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))))
if (is.na(N_CORES) || N_CORES < 1L) N_CORES <- 1L
SEED               <- as.integer(Sys.getenv("SEED", unset = "821"))
KEEP_PER_COMPONENT <- as.integer(Sys.getenv("KEEP_PER_COMPONENT", unset = "20"))

stopifnot(all(SUBSAMPLE_FRACS > 0 & SUBSAMPLE_FRACS < 1))
if (!(PRIMARY_FRAC %in% SUBSAMPLE_FRACS)) SUBSAMPLE_FRACS <- sort(unique(c(SUBSAMPLE_FRACS, PRIMARY_FRAC)))

DATASET_NAME <- get_dataset_name(MODE, "main", ICC_THRESHOLD)
STAGE_DIR    <- if (METHOD == "spls") "analysis/003_multi-omics/001_sPLS" else "analysis/003_multi-omics/002_CCA"
OUT_DIR      <- file.path(STAGE_DIR, DATASET_NAME)
RESULTS_DIR  <- file.path(OUT_DIR, "results")
COMP_PREFIX  <- if (METHOD == "spls") "SPLS" else "CC"
OUTCOME_VAR  <- "cncr_caco_clrt"
STRATA_VAR   <- "match_caseset"
ADJUSTED_COV <- "age_recr + bmi_c + alc_re + smoke_stat + pa_index + l_school"

cat(sprintf("== Component Reproducibility (Without-Replacement Subsampling + Hungarian): %s / %s ==\n",
            METHOD, DATASET_NAME))
cat(sprintf("  FRACS=%s (primary=%.2f) | N_SUB=%d | N_NULL=%d | N_CORES=%d | thresholds=0.85/0.95 | jitter=NONE\n",
            paste(SUBSAMPLE_FRACS, collapse = ","), PRIMARY_FRAC, N_SUB, N_NULL, N_CORES))

# ==============================================================================
# Stage 2: load data and reference decomposition
# Align matched multi-omics blocks, compute within-pair matrices, and load
# production weights, cross-loadings, and covariates.
# ==============================================================================

# Step 2A: load blocks, align complete matched sets, and apply within-pair decomposition
metab_final   <- load_metabolomics_block(MODE, ICC_THRESHOLD)
protein_final <- load_proteomics_block(for_aim2 = TRUE)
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

X_w <- within_pair_decompose(X_pool, strata)
Y_w <- within_pair_decompose(Y_pool, strata)
scale_cols_safe <- function(M) {
  sds <- apply(M, 2L, stats::sd, na.rm = TRUE)
  sds[!is.finite(sds) | sds == 0] <- 1
  out <- scale(M, center = TRUE, scale = sds)
  attributes(out)[c("scaled:center", "scaled:scale")] <- NULL
  out
}
X_ws <- scale_cols_safe(X_w)
Y_ws <- scale_cols_safe(Y_w)

# Step 2B: load component count, reference loadings, and imputed covariates
NCOMP <- as.integer(utils::read.csv(file.path(OUT_DIR, "tables", sprintf("%s-summary.csv", METHOD)),
                                    stringsAsFactors = FALSE)$n_components[1L])
TAU_OPT <- if (METHOD == "cca") read_recommended_tau(DATASET_NAME) else NULL
if (is.na(NCOMP) || NCOMP < 1L) {
  cat("  NCOMP = 0 -- skipping component reproducibility and writing empty summary tables cleanly.\n")
  empty_sum <- data.frame(
    dataset = character(0), method = character(0), subsample_frac = numeric(0),
    component = character(0), component_num = integer(0), recovery_rate = numeric(0),
    median_congruence = numeric(0), split_half_median_cong = numeric(0), stringsAsFactors = FALSE
  )
  utils::write.csv(empty_sum, file.path(RESULTS_DIR, "component-reproducibility_by-frac.csv"), row.names = FALSE)
  utils::write.csv(empty_sum, file.path(RESULTS_DIR, "component-reproducibility_summary.csv"), row.names = FALSE)
  utils::write.csv(empty_sum, file.path(RESULTS_DIR, "component-reproducibility_split-half.csv"), row.names = FALSE)
  quit(save = "no", status = 0)
}
comp_names <- paste0(COMP_PREFIX, seq_len(NCOMP))

metab_load_orig   <- utils::read.csv(file.path(RESULTS_DIR, sprintf("%s_loadings_metabolomics.csv", METHOD)), stringsAsFactors = FALSE)
protein_load_orig <- utils::read.csv(file.path(RESULTS_DIR, sprintf("%s_loadings_protein.csv", METHOD)), stringsAsFactors = FALSE)
orig_m <- as.matrix(metab_load_orig[match(colnames(X_ws), metab_load_orig$feature), comp_names, drop = FALSE])
orig_p <- as.matrix(protein_load_orig[match(colnames(Y_ws), protein_load_orig$feature), comp_names, drop = FALSE])
stopifnot(!anyNA(orig_m), !anyNA(orig_p))
orig_load_mat <- concat_unit_block_loadings(orig_m, orig_p)
colnames(orig_load_mat) <- comp_names

cl_m_path <- file.path(RESULTS_DIR, sprintf("%s_cross-loadings_metabolomics.csv", METHOD))
cl_p_path <- file.path(RESULTS_DIR, sprintf("%s_cross-loadings_protein.csv", METHOD))
has_orig_cl <- file.exists(cl_m_path) && file.exists(cl_p_path)
if (has_orig_cl) {
  cl_m <- utils::read.csv(cl_m_path, stringsAsFactors = FALSE)
  cl_p <- utils::read.csv(cl_p_path, stringsAsFactors = FALSE)
  orig_cl_mat <- concat_unit_block_loadings(
    as.matrix(cl_m[match(colnames(X_ws), cl_m$feature), comp_names, drop = FALSE]),
    as.matrix(cl_p[match(colnames(Y_ws), cl_p$feature), comp_names, drop = FALSE])
  )
  colnames(orig_cl_mat) <- comp_names
} else {
  orig_cl_mat <- NULL
}

pc1_cos_m <- as.numeric(pc1_cosine_similarity(X_ws, orig_m))
pc1_cos_p <- as.numeric(pc1_cosine_similarity(Y_ws, orig_p))

cov_df <- epic_use_imputed_covariates(common_sample, id_col = "idepic_bio") |>
  dplyr::select(idepic_bio, dplyr::all_of(STRATA_VAR), dplyr::all_of(OUTCOME_VAR),
                age_recr, bmi_c, alc_re, smoke_stat, pa_index, l_school)
rownames(cov_df) <- cov_df$idepic_bio
cov_df <- cov_df[common_ids, , drop = FALSE]

# ==============================================================================
# Stage 3: define subsampling, projection, and split-half helpers
# Define training-only projection, out-of-bag association fitting, matched-pair
# subsampling, and disjoint split-half congruence functions.
# ==============================================================================

# Step 3A: define block combination and out-of-bag projection helpers
# combine block variates using training-fold means, SDs, and signs to prevent OOB leakage
combine_blocks_by_train <- function(Zx_tr, Zy_tr, Zx_oo, Zy_oo) {
  K <- ncol(Zx_tr)
  sc_tr <- matrix(NA_real_, nrow = nrow(Zx_tr), ncol = K)
  sc_oo <- matrix(NA_real_, nrow = nrow(Zx_oo), ncol = K)
  for (k in seq_len(K)) {
    vx_tr <- as.numeric(Zx_tr[, k]); vy_tr <- as.numeric(Zy_tr[, k])
    vx_oo <- as.numeric(Zx_oo[, k]); vy_oo <- as.numeric(Zy_oo[, k])
    r_tr  <- suppressWarnings(stats::cor(vx_tr, vy_tr, use = "complete.obs"))
    sgn_y <- if (is.finite(r_tr) && r_tr < 0) -1 else 1
    vy_tr <- sgn_y * vy_tr
    vy_oo <- sgn_y * vy_oo
    mux <- mean(vx_tr, na.rm = TRUE); sdx <- stats::sd(vx_tr, na.rm = TRUE)
    muy <- mean(vy_tr, na.rm = TRUE); sdy <- stats::sd(vy_tr, na.rm = TRUE)
    if (!is.finite(sdx) || sdx == 0) sdx <- 1
    if (!is.finite(sdy) || sdy == 0) sdy <- 1
    sc_tr[, k] <- 0.5 * ((vx_tr - mux) / sdx + (vy_tr - muy) / sdy)
    sc_oo[, k] <- 0.5 * ((vx_oo - mux) / sdx + (vy_oo - muy) / sdy)
  }
  list(tr = sc_tr, oo = sc_oo)
}

fit_and_project <- function(Xtr, Ytr, Xoob, Yoob) {
  sx <- scale_by_train(Xtr, Xoob)
  sy <- scale_by_train(Ytr, Yoob)
  if (METHOD == "spls") {
    fit <- mixOmics::spls(
      X = sx$tr, Y = sy$tr, ncomp = NCOMP, mode = "canonical",
      keepX = rep(KEEP_PER_COMPONENT, NCOMP), keepY = rep(KEEP_PER_COMPONENT, NCOMP),
      scale = FALSE
    )
    for (k in seq_len(NCOMP)) {
      rk <- suppressWarnings(stats::cor(fit$variates$X[, k], fit$variates$Y[, k]))
      if (is.finite(rk) && rk < 0) {
        fit$variates$Y[, k] <- -fit$variates$Y[, k]
        fit$loadings$Y[, k] <- -fit$loadings$Y[, k]
      }
    }
    Zx_tr <- fit$variates$X[, seq_len(NCOMP), drop = FALSE]
    Zy_tr <- fit$variates$Y[, seq_len(NCOMP), drop = FALSE]
    Zx_oo <- project_spls_deflated(sx$tr, sx$te, fit$loadings$X[, seq_len(NCOMP), drop = FALSE], Zx_tr)
    Zy_oo <- project_spls_deflated(sy$tr, sy$te, fit$loadings$Y[, seq_len(NCOMP), drop = FALSE], Zy_tr)
    cb    <- combine_blocks_by_train(Zx_tr, Zy_tr, Zx_oo, Zy_oo)
    cl_b  <- compute_cross_loadings(sx$tr, sy$tr, Zx_tr, Zy_tr, comp_names = comp_names)
    list(
      load       = concat_unit_block_loadings(fit$loadings$X[, seq_len(NCOMP), drop = FALSE],
                                              fit$loadings$Y[, seq_len(NCOMP), drop = FALSE]),
      cross_load = concat_unit_block_loadings(cl_b$cross_metabolomics, cl_b$cross_protein),
      scores_tr  = cb$tr,
      scores_oob = cb$oo
    )
  } else {
    fit <- fit_rgcca_safe(sx$tr, sy$tr, ncomp = NCOMP, tau = unname(TAU_OPT),
                          scheme = "factorial", scale = FALSE)
    if (is.null(fit)) return(NULL)
    wm <- if (!is.null(fit$astar$metabolomics)) fit$astar$metabolomics else fit$a$metabolomics
    wp <- if (!is.null(fit$astar$protein))      fit$astar$protein      else fit$a$protein
    wm <- wm[, seq_len(NCOMP), drop = FALSE]
    wp <- wp[, seq_len(NCOMP), drop = FALSE]
    Zx_tr <- fit$Y$metabolomics[, seq_len(NCOMP), drop = FALSE]
    Zy_tr <- fit$Y$protein[,      seq_len(NCOMP), drop = FALSE]
    Zx_oo <- sx$te %*% wm
    Zy_oo <- sy$te %*% wp
    cb    <- combine_blocks_by_train(Zx_tr, Zy_tr, Zx_oo, Zy_oo)
    cl_b  <- compute_cross_loadings(sx$tr, sy$tr, Zx_tr, Zy_tr, comp_names = comp_names)
    list(
      load       = concat_unit_block_loadings(wm, wp),
      cross_load = concat_unit_block_loadings(cl_b$cross_metabolomics, cl_b$cross_protein),
      scores_tr  = cb$tr,
      scores_oob = cb$oo
    )
  }
}

# Step 3B: define matched-set index and out-of-bag clogit helpers
set_ids    <- as.character(unique(strata))
n_sets     <- length(set_ids)
strata_chr <- as.character(strata)
set_members <- split(seq_along(strata_chr), strata_chr)

FML_COV_X    <- stats::as.formula(paste0("~ ", ADJUSTED_COV))
FML_COV_ONLY <- stats::as.formula(paste0(OUTCOME_VAR, " ~ ", ADJUSTED_COV, " + strata(", STRATA_VAR, ")"))
FML_REP_M2   <- stats::as.formula(paste0(OUTCOME_VAR, " ~ .comp + ", ADJUSTED_COV, " + strata(", STRATA_VAR, ")"))
FML_OOB_OFF  <- stats::as.formula(paste0(OUTCOME_VAR, " ~ .comp + offset(.eta_oob) + strata(", STRATA_VAR, ")"))

# compute training-fold covariate linear predictor via model.matrix() to avoid
# predict.coxph() errors on unseen OOB strata levels
predict_oob_cov_offset <- function(cov_tr, cov_oob) {
  fit_c <- tryCatch(survival::clogit(FML_COV_ONLY, data = cov_tr, method = "exact"), error = function(e) NULL)
  if (is.null(fit_c)) return(NULL)
  beta_c <- stats::coef(fit_c)
  if (is.null(beta_c) || !length(beta_c) || any(!is.finite(beta_c))) return(NULL)
  X_oob <- tryCatch(stats::model.matrix(FML_COV_X, data = cov_oob)[, names(beta_c), drop = FALSE], error = function(e) NULL)
  if (is.null(X_oob)) return(NULL)
  eta <- as.numeric(X_oob %*% beta_c)
  if (any(!is.finite(eta))) return(NULL)
  eta
}

fit_or_quick <- function(cov_sub, raw_score_vec, sgn, scale_sd = NULL, oob_offset = NULL) {
  d <- cov_sub
  v_wp <- standardize_within_pair(sgn * raw_score_vec, d[[STRATA_VAR]])
  if (!is.null(scale_sd) && is.finite(scale_sd) && scale_sd > 0) {
    # center within each OOB pair and divide by training SD to prevent cross-pair leakage
    v_cent <- as.numeric(sgn * raw_score_vec)
    for (idx in split(seq_along(v_cent), as.character(d[[STRATA_VAR]]))) {
      v_cent[idx] <- v_cent[idx] - mean(v_cent[idx], na.rm = TRUE)
    }
    d$.comp <- v_cent / scale_sd
  } else {
    d$.comp <- v_wp$score
  }
  fml_use <- FML_REP_M2
  if (!is.null(oob_offset)) {
    d$.eta_oob <- oob_offset
    fml_use <- FML_OOB_OFF
  }
  fit <- tryCatch(survival::clogit(fml_use, data = d, method = "exact"), error = function(e) NULL)
  if (is.null(fit)) return(list(or = NA_real_, pval = NA_real_, sd_within = v_wp$sd_within))
  ct <- summary(fit)$coefficients
  ci <- summary(fit)$conf.int
  if (!(".comp" %in% rownames(ct))) return(list(or = NA_real_, pval = NA_real_, sd_within = v_wp$sd_within))
  or_v <- unname(ci[".comp", "exp(coef)"])
  pv_v <- unname(ct[".comp", "Pr(>|z|)"])
  # guard quasi-complete separation explosions (|beta| > 9.2)
  if (!is.finite(or_v) || or_v > 1e4 || or_v < 1e-4) return(list(or = NA_real_, pval = NA_real_, sd_within = v_wp$sd_within))
  list(or = or_v, pval = pv_v, sd_within = v_wp$sd_within)
}

# Step 3C: define single-replicate subsample and split-half runners
run_one_subsample <- function(b, frac, null_mode = FALSE) {
  frac_code <- as.integer(round(frac * 100))
  set.seed(SEED + frac_code * 10000L + b + if (null_mode) 500000L else 0L)
  n_draw   <- max(NCOMP + 5L, as.integer(round(frac * n_sets)))
  n_draw   <- min(n_draw, n_sets - 2L)
  in_sets  <- sample(set_ids, n_draw, replace = FALSE)
  oob_sets <- setdiff(set_ids, in_sets)

  in_idx  <- unlist(set_members[in_sets],  use.names = FALSE)
  oob_idx <- unlist(set_members[oob_sets], use.names = FALSE)

  Xtr <- X_w[in_idx,  , drop = FALSE]; Ytr <- Y_w[in_idx,  , drop = FALSE]
  Xoo <- X_w[oob_idx, , drop = FALSE]; Yoo <- Y_w[oob_idx, , drop = FALSE]
  st_tr <- strata_chr[in_idx]
  st_oo <- strata_chr[oob_idx]

  if (null_mode) {
    Ytr <- permute_pairs_within_design(Ytr, st_tr, seed = SEED + 900000L + b, sign_flip = TRUE)
    Yoo <- permute_pairs_within_design(Yoo, st_oo, seed = SEED + 950000L + b, sign_flip = TRUE)
  }
  rownames(Xtr) <- rownames(Ytr) <- paste0("tr_", seq_along(in_idx))
  rownames(Xoo) <- rownames(Yoo) <- paste0("oo_", seq_along(oob_idx))

  fit_b <- tryCatch(fit_and_project(Xtr, Ytr, Xoo, Yoo), error = function(e) NULL)
  if (is.null(fit_b)) return(NULL)

  hm <- match_components_hungarian(t(orig_load_mat) %*% fit_b$load)
  cl_cong <- if (!is.null(orig_cl_mat)) {
    cc_mat <- t(orig_cl_mat) %*% fit_b$cross_load
    cc_mat[cbind(seq_len(NCOMP), hm$matched_idx)]
  } else rep(NA_real_, NCOMP)

  cov_tr  <- cov_df[in_idx,  , drop = FALSE]
  cov_oob <- cov_df[oob_idx, , drop = FALSE]
  use_oob_offset <- !null_mode && length(oob_sets) >= 15L && length(oob_sets) < 60L
  eta_oob <- if (use_oob_offset) predict_oob_cov_offset(cov_tr, cov_oob) else NULL

  rows <- lapply(seq_len(NCOMP), function(k) {
    mi  <- hm$matched_idx[k]
    sgn <- if (hm$matched_cong[k] < 0) -1 else 1
    or_in  <- if (null_mode) list(or = NA_real_, pval = NA_real_, sd_within = NA_real_) else fit_or_quick(cov_tr, fit_b$scores_tr[, mi], sgn)
    or_oob <- if (null_mode || length(oob_sets) < 15L) {
      list(or = NA_real_, pval = NA_real_)
    } else if (use_oob_offset) {
      if (is.null(eta_oob)) list(or = NA_real_, pval = NA_real_) else fit_or_quick(cov_oob, fit_b$scores_oob[, mi], sgn, scale_sd = or_in$sd_within, oob_offset = eta_oob)
    } else {
      fit_or_quick(cov_oob, fit_b$scores_oob[, mi], sgn, scale_sd = or_in$sd_within)
    }
    data.frame(
      subsample_frac         = frac,
      rep                    = b,
      null_mode              = null_mode,
      oob_mode               = if (use_oob_offset) "train_offset_model2" else "full_model2",
      component              = comp_names[k],
      component_num          = k,
      matched_sub_idx        = mi,
      congruence             = hm$matched_cong[k],
      abs_congruence         = hm$abs_cong[k],
      cross_loading_cong     = abs(cl_cong[k]),
      second_best_congruence = hm$second_best[k],
      congruence_gap         = hm$gap[k],
      or_in_subsample        = or_in$or,
      pval_in_subsample      = or_in$pval,
      or_oob                 = or_oob$or,
      pval_oob               = or_oob$pval,
      stringsAsFactors       = FALSE
    )
  })
  dplyr::bind_rows(rows)
}

run_one_split_half <- function(b) {
  set.seed(SEED + 770000L + b)
  n_h1 <- floor(n_sets / 2L)
  h1_sets <- sample(set_ids, n_h1, replace = FALSE)
  h2_sets <- setdiff(set_ids, h1_sets)
  idx1 <- unlist(set_members[h1_sets], use.names = FALSE)
  idx2 <- unlist(set_members[h2_sets], use.names = FALSE)

  X1 <- X_w[idx1, , drop = FALSE]; Y1 <- Y_w[idx1, , drop = FALSE]
  X2 <- X_w[idx2, , drop = FALSE]; Y2 <- Y_w[idx2, , drop = FALSE]
  rownames(X1) <- rownames(Y1) <- paste0("h1_", seq_along(idx1))
  rownames(X2) <- rownames(Y2) <- paste0("h2_", seq_along(idx2))

  fit1 <- tryCatch(fit_and_project(X1, Y1, X2, Y2), error = function(e) NULL)
  fit2 <- tryCatch(fit_and_project(X2, Y2, X1, Y1), error = function(e) NULL)
  if (is.null(fit1) || is.null(fit2)) return(NULL)

  # map each half onto production components, then evaluate direct half1 vs half2 congruence
  hm1 <- match_components_hungarian(t(orig_load_mat) %*% fit1$load)
  hm2 <- match_components_hungarian(t(orig_load_mat) %*% fit2$load)
  hh_mat <- abs(t(fit1$load) %*% fit2$load)
  sh_cong <- vapply(seq_len(NCOMP), function(k) hh_mat[hm1$matched_idx[k], hm2$matched_idx[k]], numeric(1))
  hm_hh <- match_components_hungarian(t(fit1$load) %*% fit2$load)
  data.frame(
    rep                 = b,
    component           = comp_names,
    component_num       = seq_len(NCOMP),
    split_half_cong     = sh_cong,
    direct_hh_median    = stats::median(hm_hh$abs_cong),
    stringsAsFactors    = FALSE
  )
}

# ==============================================================================
# Stage 4: execute resampling and summarize reproducibility
# Run subsampling, null calibration, and split-half replicates in parallel,
# then summarize and save reproducibility tables.
# ==============================================================================

# Step 4A: run subsampling and pair-permutation null replicates
if (N_CORES > 1L) {
  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
             VECLIB_MAXIMUM_THREADS = "1", NUMEXPR_NUM_THREADS = "1")
}
run_parallel <- function(idx_vec, fn) {
  safe_fn <- function(el) tryCatch(fn(el), error = function(e) NULL)
  res <- if (N_CORES > 1L) parallel::mclapply(idx_vec, safe_fn, mc.cores = N_CORES) else lapply(idx_vec, safe_fn)
  dplyr::bind_rows(Filter(is.data.frame, res))
}

all_sub_rows  <- list()
all_null_rows <- list()
for (fr in SUBSAMPLE_FRACS) {
  cat(sprintf("\n-- Without-replacement subsampling: frac = %.2f (%d reps) --\n", fr, N_SUB))
  all_sub_rows[[length(all_sub_rows) + 1L]] <- run_parallel(seq_len(N_SUB), function(b) run_one_subsample(b, fr, null_mode = FALSE))
  if (N_NULL > 0L) {
    cat(sprintf("-- Fraction-matched pair-permutation null: frac = %.2f (%d reps) --\n", fr, N_NULL))
    all_null_rows[[length(all_null_rows) + 1L]] <- run_parallel(seq_len(N_NULL), function(b) run_one_subsample(b, fr, null_mode = TRUE))
  }
}
sub_df  <- dplyr::bind_rows(all_sub_rows)
null_df <- dplyr::bind_rows(all_null_rows)

# Step 4B: run disjoint split-half replicates and save replicate outputs
N_SPLIT_HALF <- min(N_SUB, as.integer(Sys.getenv("N_SPLIT_HALF", unset = "200")))
cat(sprintf("\n-- Disjoint 50%%/50%% split-half congruence (%d reps, zero pair overlap) --\n", N_SPLIT_HALF))
sh_reps <- run_parallel(seq_len(N_SPLIT_HALF), run_one_split_half)
sh_summary <- if (nrow(sh_reps) > 0L) {
  do.call(rbind, lapply(seq_len(NCOMP), function(k) {
    s <- sh_reps[sh_reps$component == comp_names[k], , drop = FALSE]
    data.frame(
      dataset                  = DATASET_NAME,
      method                   = METHOD,
      component                = comp_names[k],
      component_num            = k,
      n_split_half_reps        = nrow(s),
      split_half_median_cong   = stats::median(s$split_half_cong, na.rm = TRUE),
      split_half_q25_cong      = unname(stats::quantile(s$split_half_cong, 0.25, na.rm = TRUE)),
      split_half_q75_cong      = unname(stats::quantile(s$split_half_cong, 0.75, na.rm = TRUE)),
      split_half_recovery_85   = mean(s$split_half_cong >= 0.85, na.rm = TRUE),
      stringsAsFactors         = FALSE
    )
  }))
} else data.frame()
utils::write.csv(sh_summary, file.path(RESULTS_DIR, "component-reproducibility_split-half.csv"), row.names = FALSE)

all_reps <- dplyr::bind_rows(sub_df, null_df)
all_reps$dataset <- DATASET_NAME; all_reps$method <- METHOD
utils::write.csv(all_reps, file.path(RESULTS_DIR, "component-reproducibility_reps.csv"), row.names = FALSE)

# Step 4C: summarize metrics by subsample fraction and save summary tables
prod_pe <- safe_read_csv(file.path(RESULTS_DIR, sprintf("%s_point-estimates.csv", METHOD)))
prod_lookup <- function(k_nm, col) {
  if (is.null(prod_pe) || !nrow(prod_pe) || !(col %in% names(prod_pe))) return(NA_real_)
  v <- prod_pe[[col]][prod_pe$component == k_nm]
  if (!length(v)) NA_real_ else v[1L]
}

summarize_frac <- function(fr) {
  do.call(rbind, lapply(seq_len(NCOMP), function(k) {
    b  <- sub_df[abs(sub_df$subsample_frac - fr) < 1e-9 & sub_df$component == comp_names[k], , drop = FALSE]
    nl <- if (nrow(null_df) > 0L) null_df[abs(null_df$subsample_frac - fr) < 1e-9 & null_df$component == comp_names[k], , drop = FALSE] else NULL
    ok_in  <- b[is.finite(b$or_in_subsample), , drop = FALSE]
    ok_oob <- b[is.finite(b$or_oob),          , drop = FALSE]
    nl_med <- if (!is.null(nl) && nrow(nl) > 0L) stats::median(nl$abs_congruence, na.rm = TRUE) else NA_real_
    nl_p95 <- if (!is.null(nl) && nrow(nl) > 0L) unname(stats::quantile(nl$abs_congruence, 0.95, na.rm = TRUE)) else NA_real_
    med_b  <- if (nrow(b) > 0L) stats::median(b$abs_congruence, na.rm = TRUE) else NA_real_
    rec85  <- if (nrow(b) > 0L) mean(b$abs_congruence >= 0.85, na.rm = TRUE) else NA_real_
    rec95  <- if (nrow(b) > 0L) mean(b$abs_congruence >= 0.95, na.rm = TRUE) else NA_real_
    sh_row <- if (nrow(sh_summary) > 0L) sh_summary[sh_summary$component == comp_names[k], , drop = FALSE] else NULL
    data.frame(
      dataset                       = DATASET_NAME,
      method                        = METHOD,
      subsample_frac                = fr,
      oob_mode                      = if (nrow(b) > 0L) b$oob_mode[1L] else NA_character_,
      component                     = comp_names[k],
      component_num                 = k,
      prod_or                       = prod_lookup(comp_names[k], "or"),
      prod_pval                     = prod_lookup(comp_names[k], "pval"),
      prod_qval                     = prod_lookup(comp_names[k], "qval"),
      n_reps                        = nrow(b),
      recovery_rate                 = rec85,
      recovery_rate_85              = rec85,
      recovery_rate_95              = rec95,
      median_congruence             = med_b,
      median_cross_loading_cong     = if (nrow(b) > 0L) stats::median(b$cross_loading_cong, na.rm = TRUE) else NA_real_,
      split_half_median_cong        = if (!is.null(sh_row) && nrow(sh_row) == 1L) sh_row$split_half_median_cong else NA_real_,
      split_half_recovery_85        = if (!is.null(sh_row) && nrow(sh_row) == 1L) sh_row$split_half_recovery_85 else NA_real_,
      median_second_best_congruence = if (nrow(b) > 0L) stats::median(b$second_best_congruence, na.rm = TRUE) else NA_real_,
      median_congruence_gap         = if (nrow(b) > 0L) stats::median(b$congruence_gap, na.rm = TRUE) else NA_real_,
      collision_rate                = 0.0,
      pc1_cos_metabolomics          = pc1_cos_m[k],
      pc1_cos_protein               = pc1_cos_p[k],
      null_median_congruence        = nl_med,
      null_p95_congruence           = nl_p95,
      exceeds_null_p95              = if (is.finite(nl_p95) && is.finite(med_b)) med_b > nl_p95 else NA,
      or_median                     = if (nrow(ok_in) > 0L)  stats::median(ok_in$or_in_subsample) else NA_real_,
      or_lower                      = if (nrow(ok_in) > 0L)  unname(stats::quantile(ok_in$or_in_subsample, 0.025)) else NA_real_,
      or_upper                      = if (nrow(ok_in) > 0L)  unname(stats::quantile(ok_in$or_in_subsample, 0.975)) else NA_real_,
      oob_converged_rate            = if (nrow(b) > 0L) mean(is.finite(b$or_oob)) else NA_real_,
      oob_or_median                 = if (nrow(ok_oob) > 0L) stats::median(ok_oob$or_oob) else NA_real_,
      oob_or_lower                  = if (nrow(ok_oob) > 0L) unname(stats::quantile(ok_oob$or_oob, 0.025)) else NA_real_,
      oob_or_upper                  = if (nrow(ok_oob) > 0L) unname(stats::quantile(ok_oob$or_oob, 0.975)) else NA_real_,
      ci_excludes_null              = if (nrow(ok_in) > 0L) (stats::quantile(ok_in$or_in_subsample, 0.025) > 1 | stats::quantile(ok_in$or_in_subsample, 0.975) < 1) else NA,
      pct_reps_p05                  = if (nrow(ok_in) > 0L) mean(ok_in$pval_in_subsample < 0.05) else NA_real_,
      stringsAsFactors              = FALSE
    )
  }))
}

by_frac <- dplyr::bind_rows(lapply(SUBSAMPLE_FRACS, summarize_frac))
utils::write.csv(by_frac, file.path(RESULTS_DIR, "component-reproducibility_by-frac.csv"), row.names = FALSE)

summ_primary <- by_frac[abs(by_frac$subsample_frac - PRIMARY_FRAC) < 1e-9, , drop = FALSE]
utils::write.csv(summ_primary, file.path(RESULTS_DIR, "component-reproducibility_summary.csv"), row.names = FALSE)

cat(sprintf("\n== Reproducibility Summary at primary subsample_frac = %.2f (%s / %s) ==\n",
            PRIMARY_FRAC, METHOD, DATASET_NAME))
print(summ_primary[, c("component", "median_congruence", "recovery_rate_85", "recovery_rate_95",
                       "median_cross_loading_cong", "exceeds_null_p95", "oob_or_median")],
      row.names = FALSE)
cat(sprintf("\nElapsed: %.1f min\n# END: component reproducibility complete.\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
