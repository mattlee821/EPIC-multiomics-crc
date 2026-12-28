# src/001_data-processing/001_multiomics-overlap/001_data-process.R
#
# Purpose:
#   Construct the matched incident colon adenocarcinoma multi-omics overlap
#   cohort and platform-specific cohort inputs (POS/NEG metabolomics and Olink
#   Explore proteomics) after clinical, matched-set, and plate/batch exclusions.
#
# Run:
#   Interactive: Rscript src/001_data-processing/001_multiomics-overlap/001_data-process.R
#   SLURM:       sbatch src/001_data-processing/001_multiomics-overlap/001_data-process.sh
#
# Input:
#   .env variables:
#     DATA_DIR
#     CLRT_CACO_FILE
#     METAB_POS_FILE
#     METAB_NEG_FILE
#     DATASET_VERSION
#     PROTEOMICS_FILE
#     PROTEOMICS_QC_WARN_FILE
#     PROTEOMICS_ASSAY_WARN_FILE
#     PROTEOMICS_LOD_FILE
#
# Output:
#   analysis/001_data-processing/001_multiomics-overlap/overlap-cohort.rds
#   analysis/001_data-processing/001_multiomics-overlap/exclusion-log.csv
#   analysis/001_data-processing/002_metabolomics/<pos|neg>-icc<50|75>/cohort.rds
#   analysis/001_data-processing/003_proteomics/cohort.rds

rm(list = ls())
set.seed(821)

source("src/000_source.R")
source("src/000_functions.R")

# ==============================================================================
# Stage 1: setup and logging helpers
# Configure input/output paths and define helpers to record sample and
# matched-set counts across exclusions.
# ==============================================================================

# Step 1A: configure paths and output directories
resolve_data_file <- function(env_var, data_dir) {
  val <- Sys.getenv(env_var, unset = "")
  if (!nzchar(val)) stop(sprintf("Environment variable %s must be set in .env", env_var))
  path <- if (grepl("^(/|[A-Za-z]:[/\\\\])", val)) val else file.path(data_dir, val)
  if (!file.exists(path)) stop(sprintf("Input file for %s not found: %s", env_var, path))
  path
}

DATA_DIR        <- Sys.getenv("DATA_DIR")
stopifnot(nzchar(DATA_DIR))
POS_FILE        <- resolve_data_file("METAB_POS_FILE", DATA_DIR)
NEG_FILE        <- resolve_data_file("METAB_NEG_FILE", DATA_DIR)
CLRT_FILE       <- resolve_data_file("CLRT_CACO_FILE", DATA_DIR)
DATASET_VERSION <- Sys.getenv("DATASET_VERSION")
PROTEOMICS_FILE <- resolve_data_file("PROTEOMICS_FILE", DATA_DIR)
QC_WARN_FILE    <- resolve_data_file("PROTEOMICS_QC_WARN_FILE", DATA_DIR)
ASSAY_WARN_FILE <- resolve_data_file("PROTEOMICS_ASSAY_WARN_FILE", DATA_DIR)
LOD_FILE        <- resolve_data_file("PROTEOMICS_LOD_FILE", DATA_DIR)

OVERLAP_OUT_DIR <- "analysis/001_data-processing/001_multiomics-overlap"
METAB_OUT_ROOT  <- "analysis/001_data-processing/002_metabolomics"
PROT_OUT_DIR    <- "analysis/001_data-processing/003_proteomics"
dir.create(OVERLAP_OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PROT_OUT_DIR, recursive = TRUE, showWarnings = FALSE)

cat("Dataset version (feature-file date):", DATASET_VERSION, "\n\n")

# Step 1B: define exclusion logging helpers
.excl_env <- new.env(parent = emptyenv())
.excl_env$rows <- list()

log_step <- function(block, step_label, n_rows = NA_integer_, n_subjects = NA_integer_,
                     n_sets = NA_integer_, n_excluded_sets = NA_integer_,
                     n_excluded_subjects = NA_integer_, note = NA_character_) {
  .excl_env$rows[[length(.excl_env$rows) + 1]] <- data.frame(
    block = block, step = step_label, n_rows = n_rows, n_subjects = n_subjects,
    n_sets = n_sets, n_excluded_sets = n_excluded_sets,
    n_excluded_subjects = n_excluded_subjects, note = note, stringsAsFactors = FALSE
  )
  invisible(NULL)
}

write_exclusion_log <- function(path) {
  if (!length(.excl_env$rows)) return(invisible(NULL))
  out <- dplyr::bind_rows(.excl_env$rows)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.csv(out, path, row.names = FALSE)
  cat(sprintf("\n  Exclusion log written: %s (%d steps)\n", path, nrow(out)))
  invisible(out)
}

n_report <- function(df, step_label, block = "overlap") {
  n_subj <- dplyr::n_distinct(df$idepic_bio)
  n_sets <- dplyr::n_distinct(df$match_caseset)
  cat(sprintf("  [%s] rows=%d | unique subjects=%d | matched sets=%d\n", step_label, nrow(df), n_subj, n_sets))
  log_step(block, step_label, n_rows = nrow(df), n_subjects = n_subj, n_sets = n_sets)
}

# ==============================================================================
# Stage 2: construct the multi-omics overlap cohort
# Load clinical case-control data, apply subject-level and clinical exclusions,
# restrict cases to incident colon adenocarcinoma, and intersect with
# participants present in both metabolomics and proteomics.
# ==============================================================================

# Step 2A: load and format clinical case-control data
cat(sprintf("# Loading clinical case-control file: %s\n", basename(CLRT_FILE)))
clrt_caco <- haven::read_sas(CLRT_FILE) |>
  haven::zap_labels() |>
  haven::zap_formats() |>
  as.data.frame()
cat(sprintf("  clrt_caco: %d rows, %d variables.\n", nrow(clrt_caco), ncol(clrt_caco)))

clrt_caco <- clrt_caco |>
  dplyr::rename(
    idepic_bio = Idepic_Bio,
    match_caseset = Match_Caseset,
    match_ctrlnum = Match_Ctrlnum,
    cncr_caco_clrt = Cncr_Caco_Clrt,
    siteclrt = Siteclrt,
    age_recr = Age_Recr,
    sex = Sex,
    bmi_c = Bmi_C,
    alc_re = Alc_Re
  ) |>
  dplyr::mutate(
    idepic_bio = as.character(idepic_bio),
    fasting_c_misscat = dplyr::case_when(
      as.numeric(Fasting_C) == 0 ~ "No",
      as.numeric(Fasting_C) == 1 ~ "In between",
      as.numeric(Fasting_C) == 2 ~ "Yes",
      TRUE ~ "Missing"
    ),
    smoke_stat = dplyr::case_when(
      Smoke_Stat == 1 ~ "Never",
      Smoke_Stat == 2 ~ "Former",
      Smoke_Stat == 3 ~ "Smoker",
      TRUE ~ "Unknown"
    ) |> factor(levels = c("Never", "Former", "Smoker", "Unknown")),
    pa_index = dplyr::case_when(
      Pa_Index == 1 ~ "Inactive",
      Pa_Index == 2 ~ "Moderately inactive",
      Pa_Index == 3 ~ "Moderately active",
      Pa_Index == 4 ~ "Active",
      TRUE ~ "Missing"
    ) |> factor(levels = c("Inactive", "Moderately inactive", "Moderately active", "Active", "Missing")),
    l_school = dplyr::case_when(
      L_School %in% c(0, 1) ~ "None/Primary",
      L_School == 2 ~ "Technical/professional",
      L_School == 3 ~ "Secondary",
      L_School == 4 ~ "Longer education",
      TRUE ~ "Not specified/Missing"
    ) |> factor(levels = c("None/Primary", "Secondary", "Technical/professional", "Longer education", "Not specified/Missing")),
    d_bld_coll = as.Date(D_Bld_Coll, format = "%Y-%m-%d"),
    d_dgclrt   = as.Date(D_Dgclrt, format = "%Y-%m-%d"),
    followup_years = as.numeric(d_dgclrt - d_bld_coll) / 365.25
  )

# Step 2B: restrict to participants present in metabolomics (POS union NEG)
cat("\n-- Step 2B: subject presence in metabolomics (POS union NEG) --\n")
read_sample_ids <- function(path, mode_label) {
  feat <- data.table::fread(path, data.table = FALSE, select = c("idepic_bio", "sample_type"))
  ids <- unique(feat$idepic_bio[feat$sample_type == "SAMPLE"])
  cat(sprintf("  %s SAMPLE distinct idepic_bio: %d\n", mode_label, length(ids)))
  ids
}
pos_ids <- read_sample_ids(POS_FILE, "POS")
neg_ids <- read_sample_ids(NEG_FILE, "NEG")
if (!setequal(pos_ids, neg_ids)) {
  cat(sprintf(
    "  WARNING: POS/NEG subject presence differs (POS-only=%d, NEG-only=%d) -- using UNION.\n",
    length(setdiff(pos_ids, neg_ids)), length(setdiff(neg_ids, pos_ids))
  ))
} else {
  cat("  POS and NEG subject presence identical -- using this common set.\n")
}
metab_ids <- union(pos_ids, neg_ids)

df <- clrt_caco |>
  dplyr::filter(idepic_bio %in% metab_ids) |>
  dplyr::filter(!is.na(age_recr) & !is.na(sex))
n_report(df, "Step 2B: joined to metabolomics (POS union NEG), non-missing age/sex")

# Step 2C: resolve duplicate IDs and tumour-morphology exclusions
cat("\n-- Step 2C: duplicate idepic_bio (case+control) and tumour-morphology exclusions --\n")
df <- apply_exclusion_rule5(df, id_col = "idepic_bio", outcome_col = "cncr_caco_clrt", label = "overlap")
n_report(df, "Step 2C: duplicate-ID resolved")

df <- apply_exclusion_morphology(
  df, clrt_caco, id_col = "idepic_bio",
  clrt_id_col = "idepic_bio", typ_tumo_col = "Typ_Tumo", label = "overlap"
)
n_report(df, "Step 2C: morphology-excluded")

# Step 2D: resolve shared controls and verify matched-set integrity
cat("\n-- Step 2D: shared-control resolution (Rule 6) & matched-set integrity (Rule 7) --\n")
df <- apply_exclusion_rule6(df, id_col = "idepic_bio", set_col = "match_caseset", outcome_col = "cncr_caco_clrt", label = "overlap")
df <- apply_exclusion_rule7(df, id_col = "idepic_bio", set_col = "match_caseset", outcome_col = "cncr_caco_clrt", label = "overlap")
n_report(df, "Step 2D: matched-set-valid (pre colon-restriction)")

# Step 2E: restrict cases to colon adenocarcinoma
cat("\n-- Step 2E: colon adenocarcinoma restriction (C18.0, C18.2-C18.9; WHO ICD-O-3 adeno) --\n")
# exclude appendix (C18.1), non-colon sites, and non-adenocarcinoma histologies
is_colon_case     <- df$cncr_caco_clrt == 1 & colon_case_eligible(df$siteclrt, df$Morpclrt, "colon")
is_appendix_case  <- df$cncr_caco_clrt == 1 & colon_site4(df$siteclrt) == "C181"
is_nonadeno_colon <- df$cncr_caco_clrt == 1 & (colon_site4(df$siteclrt) %in% COLON_SITE_ALL) &
                     !(colon_morph4(df$Morpclrt) %in% COLON_MORPH_ADENO)
is_other_site     <- df$cncr_caco_clrt == 1 & !(colon_site4(df$siteclrt) %in% c(COLON_SITE_ALL, "C181"))
cat(sprintf(
  "  Cases present: %d eligible colon adenocarcinomas | excluded: %d appendix (C18.1), %d non-adenocarcinoma colon, %d non-colon site.\n",
  sum(is_colon_case, na.rm = TRUE),
  sum(is_appendix_case, na.rm = TRUE),
  sum(is_nonadeno_colon, na.rm = TRUE),
  sum(is_other_site, na.rm = TRUE)
))
df <- df |> dplyr::filter(cncr_caco_clrt == 0 | is_colon_case)
df <- apply_exclusion_rule7(df, id_col = "idepic_bio", set_col = "match_caseset", outcome_col = "cncr_caco_clrt", label = "overlap colon-adeno")
n_report(df, "Step 2E: colon-adenocarcinoma, matched-set-valid")

# Step 2F: intersect with proteomics participants and verify incident follow-up
cat("\n-- Step 2F: intersect with raw Explore protein subject list, re-check integrity --\n")
ex_raw <- haven::read_sas(PROTEOMICS_FILE) |> haven::zap_labels() |> haven::zap_formats() |> as.data.frame()
proteomics_ids_all <- unique(as.character(ex_raw$Idepic_Bio))
cat(sprintf("  Explore proteomics: %d distinct subjects (join key idepic_bio == Idepic_Bio).\n", length(proteomics_ids_all)))
n_before <- dplyr::n_distinct(df$idepic_bio)
df <- df |> dplyr::filter(idepic_bio %in% proteomics_ids_all)
cat(sprintf("  Subjects also present in Explore proteomics data: %d / %d\n", dplyr::n_distinct(df$idepic_bio), n_before))
df <- apply_exclusion_rule6(df, id_col = "idepic_bio", set_col = "match_caseset", outcome_col = "cncr_caco_clrt", label = "overlap proteomics-intersected")
df <- apply_exclusion_rule7(df, id_col = "idepic_bio", set_col = "match_caseset", outcome_col = "cncr_caco_clrt", label = "overlap proteomics-intersected")
df <- df |> dplyr::distinct(idepic_bio, .keep_all = TRUE)
df <- apply_exclusion_rule7(df, id_col = "idepic_bio", set_col = "match_caseset", outcome_col = "cncr_caco_clrt", label = "overlap post-distinct")
stopifnot(!anyDuplicated(df$idepic_bio))

# verify strictly incident cases and audit within-set fasting concordance
case_fu <- df$followup_years[df$cncr_caco_clrt == 1]
if (any(!is.finite(case_fu) | case_fu <= 0)) {
  stop(sprintf(
    "Found %d retained case(s) with non-positive or missing followup_years (min = %.3f)",
    sum(!is.finite(case_fu) | case_fu <= 0), min(case_fu, na.rm = TRUE)
  ))
}
cat(sprintf(
  "  Incident follow-up check PASSED: all %d cases have followup_years > 0 (min=%.2fy, median=%.2fy, max=%.2fy).\n",
  length(case_fu), min(case_fu), stats::median(case_fu), max(case_fu)
))
fast_discord <- tapply(df$fasting_c_misscat, df$match_caseset, function(v) length(unique(v)) > 1L)
n_fast_discord <- sum(fast_discord, na.rm = TRUE)
cat(sprintf(
  "  Within-set fasting_c_misscat discordance audit: %d / %d matched sets discordant.\n",
  n_fast_discord, length(fast_discord)
))
n_report(df, "Step 2F / FINAL: proteomics-intersected, matched-set-valid")

# Step 2G: save overlap cohort
overlap_subjects <- unique(df$idepic_bio)
overlap_sample <- df

overlap_res <- list(
  sample = overlap_sample,
  overlap_subjects = overlap_subjects,
  n_subjects = length(overlap_subjects),
  n_matched_sets = dplyr::n_distinct(overlap_sample$match_caseset),
  n_cases = sum(overlap_sample$cncr_caco_clrt == 1),
  dataset_version = DATASET_VERSION,
  block = "multiomics-overlap"
)
saveRDS(overlap_res, file.path(OVERLAP_OUT_DIR, "overlap-cohort.rds"))
cat(sprintf("\nWritten: %s\n", file.path(OVERLAP_OUT_DIR, "overlap-cohort.rds")))
cat(sprintf(
  "Stage 2 FINAL: %d subjects, %d matched sets, %d cases.\n\n",
  overlap_res$n_subjects, overlap_res$n_matched_sets, overlap_res$n_cases
))

# ==============================================================================
# Stage 3: construct metabolomics cohorts (POS and NEG)
# For each ionisation mode, exclude matched sets spanning multiple plates or
# batches, restrict pooled sQCs to retained batches, and save cohort inputs.
# ==============================================================================

# Step 3A: define per-mode metabolomics cohort builder
process_metab_mode <- function(feature_path, mode_label) {
  cat(sprintf("\n==================== METABOLOMICS MODE: %s ====================\n", mode_label))

  feat_raw <- data.table::fread(feature_path, data.table = FALSE)
  meta_cols <- c(
    "raw_data_file", "worklist", "run_id", "lab_sample", "ft_col_orig",
    "ft_col_renamed", "sample_type", "batch_plate_position", "run_order",
    "batch", "plate", "plate_row", "plate_column", "idepic_bio", "sample"
  )
  feature_cols <- setdiff(colnames(feat_raw), meta_cols)
  cat(sprintf(
    "  Feature file: %d rows (%d SAMPLE / %d sQC), %d features.\n",
    nrow(feat_raw),
    sum(feat_raw$sample_type == "SAMPLE"),
    sum(feat_raw$sample_type == "sQC"),
    length(feature_cols)
  ))

  sqc <- feat_raw |> dplyr::filter(sample_type == "sQC")
  sample_rows <- feat_raw |> dplyr::filter(sample_type == "SAMPLE")

  # restrict to overlap subjects present in this mode
  cdf <- overlap_sample |> dplyr::filter(idepic_bio %in% sample_rows$idepic_bio & idepic_bio %in% overlap_subjects)
  n_report(cdf, "Step 3A: overlap cohort joined to this mode's metabolomics", block = mode_label)

  # exclude whole matched sets spanning >1 plate
  plate_lookup <- sample_rows |> dplyr::select(idepic_bio, plate) |> dplyr::distinct()
  cdf_plate <- cdf |> dplyr::left_join(plate_lookup, by = "idepic_bio")
  sets_multi_plate <- cdf_plate |>
    dplyr::distinct(match_caseset, plate) |>
    dplyr::count(match_caseset) |>
    dplyr::filter(n > 1) |>
    dplyr::pull(match_caseset)
  cat(sprintf("  Matched sets spanning >1 plate (excluded whole set): %d\n", length(sets_multi_plate)))
  log_step(
    mode_label, "Step 3A: plate exclusion", n_excluded_sets = length(sets_multi_plate),
    n_excluded_subjects = sum(cdf_plate$match_caseset %in% sets_multi_plate),
    note = "matched sets whose members did not all share a plate, excluded in full"
  )
  cdf <- cdf_plate |> dplyr::filter(!match_caseset %in% sets_multi_plate)
  n_report(cdf, "Step 3A: plate-consistent", block = mode_label)

  # exclude whole matched sets spanning >1 batch
  batch_lookup <- sample_rows |> dplyr::select(idepic_bio, batch) |> dplyr::distinct()
  cdf_batch <- cdf |> dplyr::left_join(batch_lookup, by = "idepic_bio")
  sets_multi_batch <- cdf_batch |>
    dplyr::distinct(match_caseset, batch) |>
    dplyr::count(match_caseset) |>
    dplyr::filter(n > 1) |>
    dplyr::pull(match_caseset)
  cat(sprintf("  Matched sets spanning >1 batch (excluded whole set): %d\n", length(sets_multi_batch)))
  log_step(
    mode_label, "Step 3A: batch exclusion", n_excluded_sets = length(sets_multi_batch),
    n_excluded_subjects = sum(cdf_batch$match_caseset %in% sets_multi_batch),
    note = "matched sets whose members did not all share a batch, excluded in full"
  )
  cdf <- cdf_batch |> dplyr::filter(!match_caseset %in% sets_multi_batch)
  n_report(cdf, "Step 3A: batch-consistent", block = mode_label)

  # verify matched-set integrity
  cdf <- apply_exclusion_rule7(cdf, id_col = "idepic_bio", set_col = "match_caseset", outcome_col = "cncr_caco_clrt", label = mode_label)
  n_report(cdf, "Step 3A / FINAL: matched-set-valid", block = mode_label)

  final_ids <- unique(cdf$idepic_bio)
  feat_final <- sample_rows |> dplyr::filter(idepic_bio %in% final_ids)
  # keep first row per participant for rare duplicate injections
  feat_final <- feat_final |> dplyr::distinct(idepic_bio, .keep_all = TRUE)
  cdf <- cdf |> dplyr::distinct(idepic_bio, .keep_all = TRUE)

  # restrict sQCs to analytical batches present in retained study samples
  overlap_batches <- unique(feat_final$batch)
  n_sqc_all       <- nrow(sqc)
  n_batches_all   <- dplyr::n_distinct(sqc$batch)
  sqc_overlap     <- sqc |> dplyr::filter(batch %in% overlap_batches)
  cat(sprintf(
    "  sQC overlap-batch restriction: %d -> %d sQC injections (%d -> %d batches matching overlap study samples).\n",
    n_sqc_all, nrow(sqc_overlap), n_batches_all, dplyr::n_distinct(sqc_overlap$batch)
  ))

  keep_meta_feat <- c("idepic_bio", "batch", intersect(c("run_order", "plate", "batch_plate_position"), colnames(feat_final)))
  keep_meta_sqc  <- c("idepic_bio", "batch", intersect(c("run_order", "plate", "batch_plate_position"), colnames(sqc_overlap)))

  cat(sprintf(
    "\n  Final feature matrix: %d subjects x %d features (retained metadata: %s).\n",
    nrow(feat_final), length(feature_cols), paste(keep_meta_feat, collapse = ", ")
  ))

  list(
    sample = cdf,
    features = feat_final[, c(keep_meta_feat, feature_cols), drop = FALSE],
    sqc = sqc_overlap[, c(keep_meta_sqc, feature_cols), drop = FALSE],
    feature_cols = feature_cols,
    mode = toupper(mode_label)
  )
}

# Step 3B: process POS and NEG modes and save cohort files
for (mode in c("pos", "neg")) {
  feature_path <- if (mode == "pos") POS_FILE else NEG_FILE
  res <- process_metab_mode(feature_path, toupper(mode))
  # write identical cohort file for primary (0.75) and sensitivity (0.50) ICC arms
  for (icc_threshold in c(0.50, 0.75)) {
    dataset_name <- get_dataset_name(mode, "main", icc_threshold)
    out_dir <- file.path(METAB_OUT_ROOT, dataset_name)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    saveRDS(res, file.path(out_dir, "cohort.rds"))
    cat(sprintf("Written: %s\n", file.path(out_dir, "cohort.rds")))
  }
  cat(sprintf("\n# END: metabolomics cohort construction complete for MODE=%s.\n", toupper(mode)))
  cat(sprintf(
    "Final: %d subjects, %d matched sets, %d cases.\n",
    nrow(res$sample), dplyr::n_distinct(res$sample$match_caseset), sum(res$sample$cncr_caco_clrt == 1)
  ))
}

# ==============================================================================
# Stage 4: construct proteomics cohort and write exclusion log
# Load raw Olink Explore protein, QC/assay warning, and LOD files, restrict to
# overlap participants, exclude matched sets spanning multiple plates, and save
# the proteomics cohort and exclusion log.
# ==============================================================================

cat("\n==================== PROTEOMICS ====================\n")

# Step 4A: load raw proteomics, QC/assay warnings, and LOD data
cat("\n-- Step 4A: load raw Explore protein data + QC/assay-warning + LOD --\n")
prot_raw <- ex_raw
prot_raw$Idepic_Bio <- as.character(prot_raw$Idepic_Bio)
cat(sprintf("  Raw: %d subjects x %d columns.\n", nrow(prot_raw), ncol(prot_raw)))

prot_cols <- setdiff(colnames(prot_raw)[grepl("_", colnames(prot_raw))], c("Idepic_Bio", "_NAME_"))
cat(sprintf("  Candidate protein columns: %d\n", length(prot_cols)))

qc_warn <- haven::read_sas(QC_WARN_FILE) |>
  haven::zap_labels() |> haven::zap_formats() |> as.data.frame()
qc_warn$Idepic_Bio <- as.character(qc_warn$Idepic_Bio)

assay_warn <- haven::read_sas(ASSAY_WARN_FILE) |>
  haven::zap_labels() |> haven::zap_formats() |> as.data.frame()
assay_warn$Idepic_Bio <- as.character(assay_warn$Idepic_Bio)

stopifnot(identical(colnames(prot_raw), colnames(qc_warn)))
stopifnot(identical(colnames(prot_raw), colnames(assay_warn)))
stopifnot(identical(as.character(prot_raw$Idepic_Bio), as.character(qc_warn$Idepic_Bio)))
stopifnot(identical(as.character(prot_raw$Idepic_Bio), as.character(assay_warn$Idepic_Bio)))

lod_raw <- haven::read_sas(LOD_FILE) |>
  haven::zap_labels() |> haven::zap_formats() |> as.data.frame()
lod_cols <- setdiff(colnames(lod_raw), c("PlateID", "_NAME_"))
stopifnot(length(intersect(sub("^Lod_", "", lod_cols), prot_cols)) > 0)

# Step 4B: restrict proteomics data and sample metadata to overlap participants
cat("\n-- Step 4B: restrict to overlap subjects --\n")
n_before <- nrow(prot_raw)
prot_raw   <- prot_raw[prot_raw$Idepic_Bio %in% overlap_subjects, , drop = FALSE]
qc_warn    <- qc_warn[qc_warn$Idepic_Bio %in% overlap_subjects, , drop = FALSE]
assay_warn <- assay_warn[assay_warn$Idepic_Bio %in% overlap_subjects, , drop = FALSE]
# reset row names so downstream tibble::column_to_rownames() does not error
rownames(prot_raw) <- NULL
rownames(qc_warn) <- NULL
rownames(assay_warn) <- NULL
cat(sprintf(
  "  Restricted: %d -> %d subjects (%d overlap subjects targeted; %d found).\n",
  n_before, nrow(prot_raw), length(overlap_subjects), sum(overlap_subjects %in% prot_raw$Idepic_Bio)
))
stopifnot(nrow(prot_raw) == length(overlap_subjects))
stopifnot(setequal(prot_raw$Idepic_Bio, overlap_subjects))
stopifnot(identical(as.character(prot_raw$Idepic_Bio), as.character(qc_warn$Idepic_Bio)))
stopifnot(identical(as.character(prot_raw$Idepic_Bio), as.character(assay_warn$Idepic_Bio)))

sample_df <- overlap_sample
sample_df <- sample_df[sample_df$idepic_bio %in% overlap_subjects, , drop = FALSE]
stopifnot(setequal(sample_df$idepic_bio, prot_raw$Idepic_Bio))
n_report(sample_df, "Step 4B: sample metadata restricted to overlap subjects", block = "proteomics")

# Step 4C: exclude matched sets spanning multiple plates and verify integrity
cat("\n-- Step 4C: plate exclusion (matched sets spanning >1 PlateID) and integrity --\n")
# proteomics has PlateID only (no separate batch column); PlateID is kept on sample_df for QC
plate_lookup_prot <- prot_raw |> dplyr::select(idepic_bio = Idepic_Bio, PlateID) |> dplyr::distinct()
sample_plate <- sample_df |> dplyr::left_join(plate_lookup_prot, by = "idepic_bio")
sets_multi_plate_prot <- sample_plate |>
  dplyr::distinct(match_caseset, PlateID) |>
  dplyr::count(match_caseset) |>
  dplyr::filter(n > 1) |>
  dplyr::pull(match_caseset)
cat(sprintf("  Matched sets spanning >1 PlateID (excluded whole set): %d\n", length(sets_multi_plate_prot)))
log_step(
  "proteomics", "Step 4C: plate exclusion",
  n_excluded_sets = length(sets_multi_plate_prot),
  n_excluded_subjects = sum(sample_plate$match_caseset %in% sets_multi_plate_prot),
  note = "matched sets whose members did not all share a PlateID, excluded in full"
)
sample_df <- sample_plate |> dplyr::filter(!match_caseset %in% sets_multi_plate_prot)
n_report(sample_df, "Step 4C: plate-consistent", block = "proteomics")

sample_df <- apply_exclusion_rule7(sample_df, id_col = "idepic_bio", set_col = "match_caseset", outcome_col = "cncr_caco_clrt", label = "proteomics")
n_report(sample_df, "Step 4C / FINAL: matched-set-valid", block = "proteomics")

final_prot_subjects <- unique(sample_df$idepic_bio)
prot_raw   <- prot_raw[prot_raw$Idepic_Bio %in% final_prot_subjects, , drop = FALSE]
qc_warn    <- qc_warn[qc_warn$Idepic_Bio %in% final_prot_subjects, , drop = FALSE]
assay_warn <- assay_warn[assay_warn$Idepic_Bio %in% final_prot_subjects, , drop = FALSE]
rownames(prot_raw) <- NULL
rownames(qc_warn) <- NULL
rownames(assay_warn) <- NULL
sample_df <- sample_df |> dplyr::distinct(idepic_bio, .keep_all = TRUE)
stopifnot(setequal(sample_df$idepic_bio, prot_raw$Idepic_Bio))

# Step 4D: save proteomics cohort and exclusion log
res_prot <- list(
  sample = sample_df,
  prot_raw = prot_raw,
  qc_warn = qc_warn,
  assay_warn = assay_warn,
  lod_raw = lod_raw,
  prot_cols = prot_cols,
  overlap_subjects = final_prot_subjects,
  dataset_version = DATASET_VERSION,
  block = "protein",
  dataset_name = "proteomics"
)

saveRDS(res_prot, file.path(PROT_OUT_DIR, "cohort.rds"))
cat(sprintf("\n# END: proteomics cohort construction complete -> %s\n", file.path(PROT_OUT_DIR, "cohort.rds")))
cat(sprintf(
  "Final: %d subjects, %d matched sets, %d cases, %d candidate protein features.\n",
  nrow(res_prot$sample), dplyr::n_distinct(res_prot$sample$match_caseset), sum(res_prot$sample$cncr_caco_clrt == 1), length(prot_cols)
))

# proteomics final counts
n_report(res_prot$sample, "Step 4D / FINAL: proteomics cohort", block = "proteomics")

write_exclusion_log(file.path(OVERLAP_OUT_DIR, "exclusion-log.csv"))

cat("\n# END: all three cohort-construction branches (pos, neg, proteomics) complete.\n")
