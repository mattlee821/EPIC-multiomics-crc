# src/001_data-processing/004_check/002_missingness-lod.R
#
# Purpose:
#   Compute pre-imputation missingness, per-plate missingness spread,
#   detection-limit diagnostics (per-plate LOD for proteomics and
#   intensity-missingness correlation for metabolomics), and exact binomial
#   case-control differential missingness tests across matched pairs.
#
# Run:
#   Interactive: Rscript src/001_data-processing/004_check/002_missingness-lod.R
#
# Input:
#   analysis/001_data-processing/003_proteomics/cohort.rds
#   analysis/001_data-processing/003_proteomics/final.rds
#   analysis/001_data-processing/002_metabolomics/<pos|neg>-icc75/cohort.rds
#   analysis/001_data-processing/002_metabolomics/clustered-icc75/final.rds
#
# Output:
#   analysis/001_data-processing/004_check/missingness/missingness_feature-summary.csv
#   analysis/001_data-processing/004_check/missingness/missingness_by-plate.csv
#   analysis/001_data-processing/004_check/missingness/missingness_case-control.csv
#   analysis/001_data-processing/004_check/missingness/missingness_summary.txt
#   analysis/001_data-processing/004_check/missingness/missingness_diagnostics.png

rm(list = ls())
set.seed(821)
source("src/000_source.R")
source("src/000_functions.R")
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })

# ==============================================================================
# Stage 1: setup
# Configure the diagnostic output directory and plotting palette.
# ==============================================================================

# Step 1A: configure output directory and colours
OUT_DIR <- "analysis/001_data-processing/004_check/missingness"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
ORANGE <- "#E07B39"; PURPLE <- "#6A4C93"

# ==============================================================================
# Stage 2: proteomics missingness and LOD audit
# Replicate QC/assay-warning masking and multi-panel deduplication on raw
# proteomics data, align per-plate LODs, and summarize missingness rates.
# ==============================================================================

# Step 2A: load proteomics cohort and apply QC/assay-warning masking
cat("== Proteomics ==\n")
pc <- readRDS("analysis/001_data-processing/003_proteomics/cohort.rds")
# replicate pre-deduplication QC/assay-warning masking from proteomics preprocessing
feat_p <- pc$prot_raw
samp_p <- pc$sample
all_prot_cols <- intersect(pc$prot_cols, names(feat_p))
for (cl in all_prot_cols) {
  pq <- toupper(pc$qc_warn[[cl]]) == "PASS"; pq[is.na(pq)] <- FALSE
  pa <- toupper(pc$assay_warn[[cl]]) == "PASS"; pa[is.na(pa)] <- FALSE
  feat_p[[cl]] <- suppressWarnings(as.numeric(feat_p[[cl]]))
  feat_p[[cl]][!(pq & pa)] <- NA_real_
}

# Step 2B: align per-plate LODs and deduplicate multi-panel assays
lod_long <- pc$lod_raw |>
  tidyr::pivot_longer(cols = dplyr::starts_with("Lod_"), names_to = "raw_feature", values_to = "LOD") |>
  dplyr::mutate(raw_feature = sub("^Lod_", "", raw_feature), PlateID = as.character(PlateID)) |>
  dplyr::select(PlateID, raw_feature, LOD)

# collapse multi-panel control proteins (CXCL8, IL6, TNF) via z-scored panel average
assay_names <- sub("^[^_]+_", "", all_prot_cols)
dup_assays  <- unique(assay_names[duplicated(assay_names)])
feature_map <- data.frame(
  raw_feature = all_prot_cols,
  feature     = ifelse(assay_names %in% dup_assays, paste0("MultiPanel_", assay_names), all_prot_cols),
  stringsAsFactors = FALSE
)

prot_long_raw <- feat_p |>
  dplyr::select(idepic_bio = Idepic_Bio, PlateID,
                dplyr::all_of(all_prot_cols)) |>
  dplyr::mutate(idepic_bio = as.character(idepic_bio),
                PlateID = as.character(PlateID),
                dplyr::across(dplyr::all_of(all_prot_cols), as.numeric)) |>
  tidyr::pivot_longer(cols = -c(idepic_bio, PlateID), names_to = "raw_feature", values_to = "value") |>
  dplyr::left_join(feature_map, by = "raw_feature") |>
  dplyr::left_join(lod_long, by = c("raw_feature", "PlateID")) |>
  dplyr::mutate(below_lod = ifelse(!is.na(value) & !is.na(LOD), value < LOD, NA))

prot_long_raw <- prot_long_raw |>
  dplyr::group_by(raw_feature) |>
  dplyr::mutate(
    val_for_agg = if (dplyr::first(feature) != dplyr::first(raw_feature)) {
      s <- stats::sd(value, na.rm = TRUE)
      if (is.finite(s) && s > 0) (value - mean(value, na.rm = TRUE)) / s else value
    } else value
  ) |>
  dplyr::ungroup()

prot_long <- prot_long_raw |>
  dplyr::group_by(idepic_bio, PlateID, feature) |>
  dplyr::summarise(
    value     = if (all(is.na(val_for_agg))) NA_real_ else mean(val_for_agg, na.rm = TRUE),
    LOD       = if (all(is.na(LOD))) NA_real_ else mean(LOD, na.rm = TRUE),
    below_lod = if (all(is.na(below_lod))) NA_real_ else mean(as.numeric(below_lod), na.rm = TRUE),
    .groups   = "drop"
  ) |>
  dplyr::left_join(samp_p |> dplyr::mutate(idepic_bio = as.character(idepic_bio)) |>
                     dplyr::select(idepic_bio, cncr_caco_clrt, match_caseset), by = "idepic_bio")

# Step 2C: restrict to analyzed proteomics universe and summarize features
prot_final_path <- "analysis/001_data-processing/003_proteomics/final.rds"
if (file.exists(prot_final_path)) {
  pf <- readRDS(prot_final_path)
  prot_long <- prot_long |>
    dplyr::filter(idepic_bio %in% rownames(pf$df), feature %in% colnames(pf$df))
  cat(sprintf("  Restricted proteomics missingness audit to final.rds universe (%d subjects x %d proteins).\n",
              nrow(pf$df), ncol(pf$df)))
}

n_qc_masked <- sum(is.na(prot_long$value))
n_unique_prot <- length(unique(prot_long$feature))
cat(sprintf("  QC/assay-warning masking + MultiPanel_* deduplication replicated (%d unique proteins): %d cells NA (%.3f%%); raw below-LOD NPX retained.\n",
            n_unique_prot, n_qc_masked, 100 * n_qc_masked / nrow(prot_long)))
n_lod_matched <- sum(!is.na(prot_long$LOD))
cat(sprintf("  %d observations, LOD matched for %.1f%%\n", nrow(prot_long), 100 * n_lod_matched / nrow(prot_long)))

prot_feat <- prot_long |>
  dplyr::group_by(feature) |>
  dplyr::summarise(
    block = "proteomics",
    pct_missing = 100 * mean(is.na(value)),
    median_observed = median(value, na.rm = TRUE),
    pct_below_plate_lod = 100 * mean(below_lod, na.rm = TRUE),
    .groups = "drop")

# ==============================================================================
# Stage 3: metabolomics missingness audit
# Extract raw pre-imputation metabolomics intensities for retained clustered
# representatives and summarize per-feature missingness.
# ==============================================================================

# Step 3A: load pre-imputation metabolomics features for retained representatives
cat("== Metabolomics (clustered ICC>=0.75 analyzed representatives) ==\n")
clust75_path <- "analysis/001_data-processing/002_metabolomics/clustered-icc75/final.rds"
clust75_obj  <- if (file.exists(clust75_path)) readRDS(clust75_path) else NULL
metab_long <- dplyr::bind_rows(lapply(c("pos", "neg"), function(md) {
  ch <- readRDS(sprintf("analysis/001_data-processing/002_metabolomics/%s-icc75/cohort.rds", md))
  if (!is.null(clust75_obj)) {
    pref <- paste0("^", md, "__")
    keep <- sub(pref, "", grep(pref, colnames(clust75_obj$df), value = TRUE))
    keep_subj <- rownames(clust75_obj$df)
  } else {
    keep <- readRDS(sprintf("analysis/001_data-processing/002_metabolomics/%s-icc75/intermediate/icc-pass-feats.rds", md))
    keep_subj <- as.character(ch$features$idepic_bio)
  }
  ch$features |>
    dplyr::mutate(idepic_bio = as.character(idepic_bio)) |>
    dplyr::filter(idepic_bio %in% keep_subj) |>
    dplyr::select(idepic_bio, dplyr::all_of(intersect(keep, names(ch$features)))) |>
    dplyr::mutate(dplyr::across(-idepic_bio, as.numeric)) |>
    tidyr::pivot_longer(-idepic_bio, names_to = "feature", values_to = "value") |>
    dplyr::mutate(feature = paste0(md, "__", feature)) |>
    dplyr::left_join(ch$sample |> dplyr::select(idepic_bio, plate, batch, cncr_caco_clrt, match_caseset) |>
                       dplyr::rename(PlateID = plate) |>
                       # coerce PlateID to character so metabolomics and proteomics can row-bind
                       dplyr::mutate(idepic_bio = as.character(idepic_bio),
                                     PlateID = as.character(PlateID)), by = "idepic_bio")
}))

# Step 3B: summarize metabolomics missingness and write feature table
metab_feat <- metab_long |>
  dplyr::group_by(feature) |>
  dplyr::summarise(block = "metabolomics",
    pct_missing = 100 * mean(is.na(value)),
    median_observed = median(value, na.rm = TRUE),
    pct_below_plate_lod = NA_real_, .groups = "drop")

feat_all <- dplyr::bind_rows(prot_feat, metab_feat)
write.csv(feat_all, file.path(OUT_DIR, "missingness_feature-summary.csv"), row.names = FALSE)

# ==============================================================================
# Stage 4: plate and case-control differential missingness
# Compute per-plate missingness and test case-control differential missingness
# via exact binomial tests on discordant matched pairs.
# ==============================================================================

# Step 4A: compute per-plate missingness
by_plate <- dplyr::bind_rows(
  prot_long |> dplyr::group_by(block = "proteomics", PlateID, feature) |>
    dplyr::summarise(pct_missing = 100 * mean(is.na(value)), .groups = "drop"),
  metab_long |> dplyr::group_by(block = "metabolomics", PlateID, feature) |>
    dplyr::summarise(pct_missing = 100 * mean(is.na(value)), .groups = "drop"))
write.csv(by_plate, file.path(OUT_DIR, "missingness_by-plate.csv"), row.names = FALSE)

# Step 4B: test case-control differential missingness across discordant pairs
# exact McNemar binomial test on matched sets where exactly one member is missing
cc_test <- function(dat, block_label) {
  dat |>
    dplyr::filter(!is.na(cncr_caco_clrt), !is.na(match_caseset)) |>
    dplyr::group_by(feature, match_caseset) |>
    dplyr::summarise(
      miss_case = any(is.na(value[cncr_caco_clrt == 1])),
      miss_ctrl = any(is.na(value[cncr_caco_clrt == 0])), .groups = "drop") |>
    dplyr::group_by(feature) |>
    dplyr::summarise(
      block = block_label,
      n_discordant_case = sum(miss_case & !miss_ctrl),
      n_discordant_ctrl = sum(!miss_case & miss_ctrl), .groups = "drop") |>
    dplyr::mutate(
      n_discordant = n_discordant_case + n_discordant_ctrl,
      # guard against zero discordant pairs (ifelse evaluates both branches)
      pval = mapply(function(a, n) if (n > 0) stats::binom.test(a, n, 0.5)$p.value else NA_real_,
                    n_discordant_case, n_discordant))
}
cc <- dplyr::bind_rows(cc_test(prot_long, "proteomics"), cc_test(metab_long, "metabolomics"))
cc$qval <- NA_real_
for (b in unique(cc$block)) {
  i <- cc$block == b & !is.na(cc$pval)
  cc$qval[i] <- p.adjust(cc$pval[i], method = "BH")
}
write.csv(cc, file.path(OUT_DIR, "missingness_case-control.csv"), row.names = FALSE)

# ==============================================================================
# Stage 5: diagnostic summary and figure
# Write the text diagnostic report and generate the 4-panel missingness and
# detection-limit figure.
# ==============================================================================

# Step 5A: write diagnostic text summary
summary_file <- file.path(OUT_DIR, "missingness_summary.txt")
tryCatch({
  sink(summary_file)
  cat("MISSINGNESS / LOD DIAGNOSTIC\n============================\n\n")
  for (b in c("proteomics", "metabolomics")) {
    f <- feat_all[feat_all$block == b, ]
    cat(sprintf("%s: %d features\n", toupper(b), nrow(f)))
    cat(sprintf("  missingness per feature: median %.2f%%, IQR %.2f-%.2f%%, %% of features with none: %.1f%%\n",
      median(f$pct_missing), quantile(f$pct_missing, .25), quantile(f$pct_missing, .75),
      100 * mean(f$pct_missing == 0)))
    if (b == "proteomics") {
      cat(sprintf("  values retained below their own PLATE's LOD (no LOD masking): median %.2f%% (IQR %.2f-%.2f%%) per feature\n",
        median(f$pct_below_plate_lod, na.rm = TRUE),
        quantile(f$pct_below_plate_lod, .25, na.rm = TRUE),
        quantile(f$pct_below_plate_lod, .75, na.rm = TRUE)))
      cat("    (QC/assay-warning failures are set NA;\n")
      cat("     raw NPX values below plate LOD are retained rather than masked.)\n")
    }
    fm <- f[f$pct_missing > 0, ]
    if (b == "proteomics") {
      cat("  MISSINGNESS MECHANISM (proteomics): cell-wise QC_Warning / Assay_Warning\n")
      cat("    failures only (~0.08%% of cells overall; raw below-LOD NPX values are\n")
      cat("    retained without LOD censoring).\n")
    } else if (nrow(fm) > 2) {
      ct <- suppressWarnings(cor(fm$pct_missing, fm$median_observed, method = "spearman", use = "complete.obs"))
      cat(sprintf("  LEFT-CENSORING PROXY: Spearman cor(%% missing, median observed value) = %.3f\n", ct))
      cat("    Missingness here is NATIVE to the data (a feature was not detected or\n")
      cat("    integrated in that sample), not imposed by a threshold, so this proxy is\n")
      cat("    interpretable. A negative value is the direction left-censoring predicts:\n")
      cat("    rarely-detected features are low-abundance when they are seen. A value near\n")
      cat("    zero would indicate missingness unrelated to abundance. Note a moderate\n")
      cat("    negative value is consistent with left-censoring without establishing it as\n")
      cat("    the sole mechanism.\n")
    }
    c_b <- cc[cc$block == b, ]
    n_testable <- sum(!is.na(c_b$pval))
    pct_nom <- if (n_testable > 0) 100 * mean(c_b$pval < 0.05, na.rm = TRUE) else NA_real_
    cat(sprintf("  CASE-CONTROL DIFFERENTIAL MISSINGNESS: %d features testable; %d with p<0.05 (%.1f%%, expected 5%%); %d with q<0.05\n",
      n_testable, sum(c_b$pval < 0.05, na.rm = TRUE),
      pct_nom, sum(c_b$qval < 0.05, na.rm = TRUE)))
    cat("\n")
  }
  bp <- by_plate |> dplyr::group_by(block, feature) |>
    dplyr::summarise(spread = max(pct_missing) - min(pct_missing), .groups = "drop")
  cat("BETWEEN-PLATE SPREAD in per-feature missingness (max - min across plates):\n")
  for (b in unique(bp$block)) {
    x <- bp$spread[bp$block == b]
    cat(sprintf("  %-13s median %.1f pp, 90th pct %.1f pp\n", b, median(x), quantile(x, .9)))
  }
}, finally = {
  if (sink.number() > 0) sink()
})

# Step 5B: generate and save 4-panel diagnostic figure
p1 <- ggplot(feat_all[feat_all$pct_missing > 0 & feat_all$block == "metabolomics" & feat_all$median_observed > 0, ], aes(median_observed, pct_missing, colour = block)) +
  geom_point(alpha = .35, size = .8) +
  scale_x_log10() +
  scale_colour_manual(values = c(metabolomics = ORANGE, proteomics = PURPLE), guide = "none") +
  labs(title = "Left-censoring check: missingness vs observed abundance (metabolomics only)",
       subtitle = "Proteomics is excluded: only QC/assay-warning failures are NA (raw below-LOD NPX values retained)",
       x = "Median observed intensity (log10 scale)", y = "% missing") + theme_bw(base_size = 10)
p2 <- ggplot(feat_all, aes(pct_missing, fill = block)) +
  geom_histogram(bins = 50, alpha = .8) + facet_wrap(~block, scales = "free") +
  scale_fill_manual(values = c(metabolomics = ORANGE, proteomics = PURPLE), guide = "none") +
  labs(title = "Per-feature missingness", x = "% missing", y = "features") + theme_bw(base_size = 10)
p3 <- ggplot(bp, aes(spread, fill = block)) +
  geom_histogram(bins = 50, alpha = .8) + facet_wrap(~block, scales = "free") +
  scale_fill_manual(values = c(metabolomics = ORANGE, proteomics = PURPLE), guide = "none") +
  labs(title = "Between-plate spread in missingness",
       subtitle = "Large values indicate plate-driven missingness", x = "max - min % missing across plates", y = "features") +
  theme_bw(base_size = 10)
p4 <- ggplot(cc[!is.na(cc$pval), ], aes(pval, fill = block)) +
  geom_histogram(bins = 40, alpha = .8) + facet_wrap(~block, scales = "free_y") +
  geom_hline(yintercept = 0, colour = NA) +
  scale_fill_manual(values = c(metabolomics = ORANGE, proteomics = PURPLE), guide = "none") +
  labs(title = "Differential missingness by case-control status",
       subtitle = "Uniform p-values indicate no systematic case-control difference in missingness",
       x = "p (exact binomial on discordant matched pairs)", y = "features") + theme_bw(base_size = 10)
ggsave(file.path(OUT_DIR, "missingness_diagnostics.png"),
  (p1 / p2 / p3 / p4) + plot_annotation(title = "Missingness and detection-limit diagnostics",
    theme = theme(plot.title = element_text(face = "bold", size = 13))),
  width = 11, height = 15, dpi = 200, bg = "white")

cat(readLines(file.path(OUT_DIR, "missingness_summary.txt")), sep = "\n")
cat(sprintf("\nWritten to: %s\n# END\n", OUT_DIR))
