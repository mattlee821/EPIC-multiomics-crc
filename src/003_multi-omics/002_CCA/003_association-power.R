# src/003_multi-omics/002_CCA/003_association-power.R
#
# Purpose:
#   Compare association-testing power between the global K-df omnibus
#   likelihood ratio test and unscreened per-component BH-FDR testing for
#   within-pair regularized RGCCA on synthetic and real data.
#
# Run:
#   Interactive: MODE=clustered ICC_THRESHOLD=0.75 Rscript src/003_multi-omics/002_CCA/003_association-power.R
#   SLURM:       sbatch src/003_multi-omics/002_CCA/003_association-power.sh
#
# Input:
#   analysis/001_data-processing/002_metabolomics/<dataset>/final.rds
#   analysis/001_data-processing/003_proteomics/final.rds
#   analysis/001_data-processing/001_multiomics-overlap/covariates-imputed.txt
#   analysis/003_multi-omics/002_CCA/<dataset>/cca-component-selection_recommended-ncomp.csv
#
# Output:
#   analysis/003_multi-omics/002_CCA/<dataset>/cca-association-power_synthetic.csv
#   analysis/003_multi-omics/002_CCA/<dataset>/cca-association-power_real-data.csv

rm(list = ls())
set.seed(821)

source("src/000_source.R")
suppressPackageStartupMessages(library(parallel))
source("src/000_functions.R")
source("src/003_multi-omics/002_CCA/cca-helpers.R")

# ==============================================================================
# Stage 1: setup and data loading
# Configure runtime parameters, align metabolomics and proteomics blocks on
# complete matched sets, and load selected RGCCA hyperparameters.
# ==============================================================================

# Step 1A: parse environment configuration and thread settings
MODE          <- tolower(Sys.getenv("MODE", unset = "clustered"))
ICC_THRESHOLD <- as.numeric(Sys.getenv("ICC_THRESHOLD", unset = "0.75"))
stopifnot(MODE %in% c("pos", "neg", "combined", "clustered"))
DATASET_NAME  <- get_dataset_name(MODE, "main", ICC_THRESHOLD)
OUT_DIR       <- file.path("analysis/003_multi-omics/002_CCA", DATASET_NAME)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

COV_TERMS  <- "age_recr + bmi_c + alc_re + smoke_stat + pa_index + l_school"
N_SIM_REPS <- as.integer(Sys.getenv("N_SIM_REPS", unset = "100"))
N_CORES    <- suppressWarnings(as.integer(Sys.getenv("N_CORES", unset = Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))))
if (is.na(N_CORES) || N_CORES < 1L) N_CORES <- 1L
if (N_CORES > 1L) Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")

# Step 1B: load blocks, apply within-pair decomposition, and read RGCCA settings
metab_final   <- load_metabolomics_block(MODE, ICC_THRESHOLD)
protein_final <- load_proteomics_block(for_aim2 = TRUE)
common_ids_raw <- intersect(rownames(metab_final$df), rownames(protein_final$df))
common_sample <- metab_final$sample |>
  dplyr::mutate(idepic_bio = as.character(idepic_bio)) |>
  dplyr::filter(idepic_bio %in% common_ids_raw) |>
  epic_complete_sets(strata = "match_caseset", outcome = "cncr_caco_clrt")
common_ids <- intersect(common_ids_raw, common_sample$idepic_bio)
common_sample <- common_sample[match(common_ids, common_sample$idepic_bio), , drop = FALSE]

X_w <- scale(within_pair_decompose(metab_final$df[common_ids, , drop = FALSE], common_sample$match_caseset))
Y_w <- scale(within_pair_decompose(protein_final$df[common_ids, , drop = FALSE], common_sample$match_caseset))
X_w[is.na(X_w)] <- 0; Y_w[is.na(Y_w)] <- 0

NCOMP   <- read_recommended_ncomp("cca", DATASET_NAME,
  n_features_metab = ncol(X_w), n_features_protein = ncol(Y_w), n_subjects = nrow(X_w))
TAU_OPT <- read_recommended_tau(DATASET_NAME)

# ==============================================================================
# Stage 2: association-testing comparison helper
# Define the evaluation routine comparing global omnibus LRT against unscreened
# per-component BH-FDR testing.
# ==============================================================================

# Step 2A: define two-method association testing helper
run_two_methods <- function(comp_scores, y, strata = NULL, cov_df = NULL) {
  df <- as.data.frame(comp_scores)
  if (!is.null(cov_df)) df <- cbind(df, cov_df)
  df$y <- y
  comp_cols <- colnames(comp_scores)
  rhs <- paste(paste0("`", comp_cols, "`"), collapse = " + ")

  if (is.null(strata)) {
    f0 <- tryCatch(stats::glm(y ~ 1, data = df, family = stats::binomial()), error = function(e) NULL)
    f1 <- tryCatch(stats::glm(stats::as.formula(paste0("y ~ ", rhs)), data = df, family = stats::binomial()), error = function(e) NULL)
    lrt_p <- if (!is.null(f0) && !is.null(f1)) {
      a <- tryCatch(stats::anova(f0, f1, test = "Chisq"), error = function(e) NULL)
      if (!is.null(a)) a[["Pr(>Chi)"]][2] else NA_real_
    } else NA_real_
    pvals <- vapply(comp_cols, function(cc) {
      ft <- tryCatch(stats::glm(stats::as.formula(paste0("y ~ `", cc, "`")), data = df, family = stats::binomial()), error = function(e) NULL)
      if (is.null(ft)) return(NA_real_)
      ct <- summary(ft)$coefficients
      rn <- if (paste0("`", cc, "`") %in% rownames(ct)) paste0("`", cc, "`") else cc
      if (rn %in% rownames(ct)) ct[rn, "Pr(>|z|)"] else NA_real_
    }, numeric(1))
  } else {
    df$strata <- strata
    cov_rhs <- if (!is.null(cov_df)) paste0(" + ", COV_TERMS) else ""
    f0 <- tryCatch(survival::clogit(stats::as.formula(paste0("y ~ ", COV_TERMS, " + strata(strata)")), data = df, method = "exact"), error = function(e) NULL)
    f1 <- tryCatch(survival::clogit(stats::as.formula(paste0("y ~ ", rhs, cov_rhs, " + strata(strata)")), data = df, method = "exact"), error = function(e) NULL)
    lrt_p <- if (!is.null(f0) && !is.null(f1)) {
      stats::pchisq(max(0, 2 * (f1$loglik[2] - f0$loglik[2])), df = length(comp_cols), lower.tail = FALSE)
    } else NA_real_
    pvals <- vapply(comp_cols, function(cc) {
      ft <- tryCatch(survival::clogit(stats::as.formula(paste0("y ~ `", cc, "`", cov_rhs, " + strata(strata)")), data = df, method = "exact"), error = function(e) NULL)
      if (is.null(ft)) return(NA_real_)
      ct <- summary(ft)$coefficients
      rn <- if (paste0("`", cc, "`") %in% rownames(ct)) paste0("`", cc, "`") else cc
      if (rn %in% rownames(ct)) ct[rn, "Pr(>|z|)"] else NA_real_
    }, numeric(1))
  }
  ok <- pvals[is.finite(pvals)]
  qvals <- if (length(ok) > 0L) stats::p.adjust(ok, method = "BH") else numeric(0)
  data.frame(
    method   = c("B_omnibus_LRT", "C_unscreened_all_K"),
    any_sig  = c(is.finite(lrt_p) && lrt_p < 0.05, any(qvals < 0.05)),
    min_pval = c(lrt_p, if (length(ok) > 0L) min(ok) else NA_real_),
    n_sig    = c(NA_integer_, sum(qvals < 0.05)),
    stringsAsFactors = FALSE
  )
}

# ==============================================================================
# Stage 3: synthetic power simulation and real-data evaluation
# Benchmark detection power across simulated two-block datasets and evaluate
# both testing strategies on the observed cohort.
# ==============================================================================

# Step 3A: run synthetic power simulation replicates
sim_rows <- parallel::mclapply(seq_len(N_SIM_REPS), function(i) {
  tryCatch({
    sim <- sim_two_block(n = nrow(X_w), p_x = ncol(X_w), p_y = ncol(Y_w),
                         n_signal_x = 20, n_signal_y = 20, signal_strength = 1.0,
                         label_mode = "from_z", label_effect = 0.6, seed = 9000L + i)
    fit <- fit_rgcca_safe(sim$X, sim$Y, ncomp = NCOMP, tau = unname(TAU_OPT), scheme = "factorial", scale = TRUE)
    if (is.null(fit)) return(NULL)
    sc <- as.data.frame(joint_block_scores(fit$Y$metabolomics[, seq_len(NCOMP), drop = FALSE],
                                           fit$Y$protein[,      seq_len(NCOMP), drop = FALSE]))
    colnames(sc) <- paste0("C", seq_len(NCOMP))
    res <- run_two_methods(sc, sim$y_label)
    res$rep <- i
    res
  }, error = function(e) NULL)
}, mc.cores = min(N_CORES, N_SIM_REPS))
sim_df <- dplyr::bind_rows(sim_rows)
utils::write.csv(sim_df, file.path(OUT_DIR, "cca-association-power_synthetic.csv"), row.names = FALSE)

# Step 3B: fit observed RGCCA model and evaluate both association tests
cca_fit <- fit_rgcca_safe(X_w, Y_w, ncomp = NCOMP, tau = unname(TAU_OPT), scheme = "factorial", scale = FALSE)
sc_raw <- joint_block_scores(cca_fit$Y$metabolomics[, seq_len(NCOMP), drop = FALSE],
                             cca_fit$Y$protein[,      seq_len(NCOMP), drop = FALSE])
comp_cols <- paste0("CC", seq_len(NCOMP))
sc_mat <- matrix(NA_real_, nrow = nrow(sc_raw), ncol = NCOMP, dimnames = list(common_ids, comp_cols))
for (k in seq_len(NCOMP)) sc_mat[, k] <- standardize_within_pair(sc_raw[, k], common_sample$match_caseset)$score
cov_df <- epic_use_imputed_covariates(common_sample, id_col = "idepic_bio") |>
  dplyr::select(age_recr, bmi_c, alc_re, smoke_stat, pa_index, l_school)

real_res <- run_two_methods(as.data.frame(sc_mat), common_sample$cncr_caco_clrt, common_sample$match_caseset, cov_df)
print(real_res, row.names = FALSE)
utils::write.csv(real_res, file.path(OUT_DIR, "cca-association-power_real-data.csv"), row.names = FALSE)
cat("\n# END: Regularized RGCCA association-test power comparison complete.\n")
