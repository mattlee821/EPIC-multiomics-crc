# src/002_association/006_dag.R
#
# Purpose:
#   Define Aim 1 causal DAGs (primary confounder structure, simplified view,
#   and alternative BMI-mediation structure), verify minimal sufficient
#   adjustment sets for Model 2, and render DAG figures.
#
# Run:
#   Interactive: Rscript src/002_association/006_dag.R
#
# Input:
#   None (DAG definitions encoded in script)
#
# Output:
#   docs/docs/figures/dag_model2_full.png
#   docs/docs/figures/dag_model2_simplified.png
#   docs/docs/figures/dag_model2_bmi-mediation.png
#   docs/docs/figures/dag_model2_adjustment-sets.txt

rm(list = ls())

# ==============================================================================
# Stage 1: setup and DAG definitions
# Load packages, configure output directory, and define the primary,
# observed-only, and BMI-mediation causal DAGs.
# ==============================================================================

# Step 1A: load libraries and configure output directory
suppressPackageStartupMessages({
  library(dagitty); library(ggdag); library(ggplot2)
})
OUT_DIR <- "docs/docs/figures"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Step 1B: define primary, observed-only, and BMI-mediation DAGs
# S = matched case-control selection collider (Mansournia et al., 2013); Precl = unmeasured preclinical disease
dag <- dagitty('dag {
  Biomarker [exposure]
  CRC [outcome]
  S [adjusted]
  Precl [latent]
  Tech [latent]

  Edu -> BMI
  Edu -> Alc
  Edu -> Smk
  Edu -> PA
  Edu -> Biomarker
  Edu -> CRC

  BMI -> Biomarker
  BMI -> CRC
  Alc -> Biomarker
  Alc -> CRC
  Smk -> Biomarker
  Smk -> CRC
  PA  -> BMI
  PA  -> Biomarker
  PA  -> CRC

  Age -> Edu
  Age -> BMI
  Age -> Alc
  Age -> Smk
  Age -> PA
  Age -> Biomarker
  Age -> CRC
  Age -> S

  Sex -> BMI
  Sex -> Alc
  Sex -> Smk
  Sex -> PA
  Sex -> Biomarker
  Sex -> CRC
  Sex -> S

  Ctr -> Edu
  Ctr -> BMI
  Ctr -> Alc
  Ctr -> Smk
  Ctr -> PA
  Ctr -> Biomarker
  Ctr -> CRC
  Ctr -> S

  CRC -> S

  Smk -> BMI
  Alc -> BMI

  Precl -> Biomarker
  Precl -> CRC

  Tech -> Biomarker

  Biomarker -> CRC
}')

# observed-only DAG without unmeasured Precl/Tech
dag_obs <- dagitty('dag {
  Biomarker [exposure]
  CRC [outcome]
  S [adjusted]

  Edu -> BMI; Edu -> Alc; Edu -> Smk; Edu -> PA; Edu -> Biomarker; Edu -> CRC
  BMI -> Biomarker; BMI -> CRC
  Alc -> Biomarker; Alc -> CRC
  Smk -> Biomarker; Smk -> CRC
  PA  -> BMI; PA -> Biomarker; PA -> CRC
  Age -> Edu; Age -> BMI; Age -> Alc; Age -> Smk; Age -> PA; Age -> Biomarker; Age -> CRC; Age -> S
  Sex -> BMI; Sex -> Alc; Sex -> Smk; Sex -> PA; Sex -> Biomarker; Sex -> CRC; Sex -> S
  Ctr -> Edu; Ctr -> BMI; Ctr -> Alc; Ctr -> Smk; Ctr -> PA; Ctr -> Biomarker; Ctr -> CRC; Ctr -> S
  CRC -> S
  Smk -> BMI; Alc -> BMI
  Biomarker -> CRC
}')

# alternative DAG where BMI mediates the biomarker -> CRC pathway
dag_bmi_med <- dagitty('dag {
  Biomarker [exposure]
  CRC [outcome]
  S [adjusted]
  Precl [latent]
  Tech [latent]

  Edu -> BMI; Edu -> Alc; Edu -> Smk; Edu -> PA; Edu -> Biomarker; Edu -> CRC
  Biomarker -> BMI
  BMI -> CRC
  Alc -> Biomarker; Alc -> BMI; Alc -> CRC
  Smk -> Biomarker; Smk -> BMI; Smk -> CRC
  PA  -> Biomarker; PA  -> BMI; PA  -> CRC
  Age -> Edu; Age -> BMI; Age -> Alc; Age -> Smk; Age -> PA; Age -> Biomarker; Age -> CRC; Age -> S
  Sex -> BMI; Sex -> Alc; Sex -> Smk; Sex -> PA; Sex -> Biomarker; Sex -> CRC; Sex -> S
  Ctr -> Edu; Ctr -> BMI; Ctr -> Alc; Ctr -> Smk; Ctr -> PA; Ctr -> Biomarker; Ctr -> CRC; Ctr -> S
  CRC -> S
  Precl -> Biomarker; Precl -> CRC
  Tech -> Biomarker
  Biomarker -> CRC
}')

# ==============================================================================
# Stage 2: evaluate minimal sufficient adjustment sets
# Check adjustment-set sufficiency for Model 2, evaluate testable implications,
# and write the summary text report.
# ==============================================================================

# Step 2A: compute adjustment sets and write report
tryCatch({
  sink(file.path(OUT_DIR, "dag_model2_adjustment-sets.txt"))
  cat("DAG for the Aim 1 biomarker -> colon adenocarcinoma effect (2-model structure)\n")
  cat("==============================================================================\n\n")
  cat("Aim 1 Model Structure:\n")
  cat("  Model 1 (Crude):    feature + strata(match_caseset)\n")
  cat("  Model 2 (Adjusted, primary): feature + age_recr + bmi_c + alc_re +\n")
  cat("                      smoke_stat + pa_index + l_school + strata(match_caseset)\n")
  cat("  Note: fasting_c_misscat is exactly matched within all overlap sets and\n")
  cat("  drops out of the conditional likelihood; age_recr is retained because age\n")
  cat("  is caliper-matched.\n\n")

  cat("A. WITH UNMEASURED PRECLINICAL DISEASE (Precl) AND MATCHED SELECTION (S = 1)\n")
  as_full <- adjustmentSets(dag, type = "minimal")
  if (length(as_full) == 0) {
    cat("  NO sufficient adjustment set exists while Precl is unmeasured.\n")
    cat("  Precl is an unmeasured common cause of Biomarker and CRC, so reverse\n")
    cat("  causation is addressed by design (follow-up lag exclusions >2y and >5y,\n")
    cat("  plus continuous follow-up-time interaction) rather than covariate adjustment.\n")
  } else print(as_full)

  cat("\nB. SETTING PRECLINICAL DISEASE ASIDE (measured confounding + S = 1 selection)\n")
  cat("Conditioning on S = 1 (nested 1:1 case-control sampling) opens collider paths\n")
  cat("between matching factors (Age, Sex, Ctr) and CRC; stratifying on match_caseset\n")
  cat("in conditional logistic regression closes all selection paths cleanly.\n\n")
  print(adjustmentSets(dag_obs, exposure = "Biomarker", outcome = "CRC", type = "minimal"))

  cat("\nC. SUFFICIENCY OF PRIMARY MODEL 2 (ADJUSTED, WITH BMI)\n")
  model2 <- c("Age", "Sex", "Ctr", "BMI", "Alc", "Smk", "PA", "Edu", "S")
  cat("Model 2 conditions on (directly or via strata(match_caseset)): ",
      paste(setdiff(model2, "S"), collapse = ", "), " [given S = 1]\n")
  cat("Sufficient with Precl in DAG?    ",
      isAdjustmentSet(dag, model2, exposure = "Biomarker", outcome = "CRC"), "\n")
  cat("Sufficient setting Precl aside?  ",
      isAdjustmentSet(dag_obs, model2, exposure = "Biomarker", outcome = "CRC"), "\n")

  cat("\nD. BMI MEDIATION CAVEAT & TABLE 2 FALLACY\n")
  cat("1. Primary DAG assumes BMI -> Biomarker -> CRC (BMI is a confounder, so\n")
  cat("   adjusting for BMI in Model 2 is required to block back-door confounding).\n")
  cat("2. For biomarkers that instead act upstream of adiposity (Biomarker -> BMI -> CRC,\n")
  cat("   depicted in dag_model2_bmi-mediation.png), conditioning on BMI in Model 2\n")
  cat("   blocks the indirect pathway (Schisterman et al., 2009) and estimates the\n")
  cat("   controlled direct effect independent of BMI. Comparing Model 1 (Crude) vs.\n")
  cat("   Model 2 (Adjusted) helps flag adiposity-sensitive markers; note per Gail et al.\n")
  cat("   (1984) that pure logistic non-collapsibility pushes adjusted |beta| AWAY from 0,\n")
  cat("   so attenuation toward 0 in Model 2 reflects confounding or mediation.\n")
  cat("3. Table 2 fallacy (Westreich & Greenland, 2013): Model 2 is specified to\n")
  cat("   identify the Biomarker -> CRC association; covariate coefficients (BMI,\n")
  cat("   smoking, alcohol, PA, education) should not be interpreted as total causal\n")
  cat("   effects.\n")

  cat("\nE. TESTABLE IMPLICATIONS\n")
  ici <- impliedConditionalIndependencies(dag)
  if (length(ici) == 0) cat("  none (saturated over observed nodes)\n") else print(ici)
}, finally = {
  if (sink.number() > 0) sink()
})

# ==============================================================================
# Stage 3: render DAG figures
# Define a shared plotting helper, render the full, BMI-mediation, and
# simplified DAG PNG figures, and print the adjustment-set summary.
# ==============================================================================

# Step 3A: define DAG plotting helper
mk_plot <- function(d, coords, title, sub) {
  coordinates(d) <- coords
  td <- tidy_dagitty(d)
  td$data$role <- dplyr::case_when(
    td$data$name == "Biomarker" ~ "Exposure",
    td$data$name == "CRC" ~ "Outcome",
    td$data$name == "S" ~ "Selection (S = 1)",
    td$data$name %in% c("Precl", "Tech") ~ "Unmeasured",
    td$data$name %in% c("Sex", "Ctr") ~ "Matched (design)",
    TRUE ~ "Adjusted (Model 2)")
  ggplot(td, aes(x = x, y = y, xend = xend, yend = yend)) +
    geom_dag_edges(edge_colour = "grey60") +
    geom_dag_point(aes(colour = role), size = 16, alpha = 0.93) +
    geom_dag_text(colour = "grey10", size = 3) +
    scale_colour_manual(values = c(
      "Exposure" = "#E07B39",
      "Outcome" = "#6A4C93",
      "Adjusted (Model 2)" = "#9DC3E6",
      "Matched (design)" = "#A8D5A8",
      "Selection (S = 1)" = "#F4D35E",
      "Unmeasured" = "grey78"), name = NULL) +
    labs(title = title, subtitle = sub,
      caption = "Assumed causal structure (not correlation-derived). Age = age at recruitment (age_recr).") +
    theme_dag(base_size = 11) +
    theme(legend.position = "bottom",
      plot.title = element_text(face = "bold", size = 12),
      plot.subtitle = element_text(size = 8.5, colour = "grey30", lineheight = 1.25),
      plot.caption = element_text(size = 7.5, colour = "grey45", hjust = 0),
      plot.margin = margin(10, 20, 10, 20))
}

# Step 3B: render full and BMI-mediation DAGs
coords_full <- list(
  x = c(Biomarker = 0.5, CRC = 7.5, S = 7.5, Edu = 1.6, BMI = 3.0, Alc = 4.0,
        Smk = 5.0, PA = 6.2, Age = 3.2, Sex = 5.4, Ctr = 1.0,
        Precl = 4.0, Tech = 0.4),
  y = c(Biomarker = 0, CRC = 0, S = -2.0, Edu = 2.6, BMI = 3.9, Alc = 4.4,
        Smk = 4.4, PA = 3.9, Age = 6.0, Sex = 6.0, Ctr = 4.6,
        Precl = 1.3, Tech = -1.8))

sub_full <- paste0(
  "Model 2 (primary) adjusts for blue confounders and conditions on matched sets (green),\n",
  "closing collider paths induced by matched case-control selection S = 1 (yellow; Mansournia et al., 2013).\n",
  "Unmeasured preclinical disease is addressed by >2y/>5y lag exclusions and continuous follow-up-time interaction.")

ggsave(file.path(OUT_DIR, "dag_model2_full.png"),
  mk_plot(dag, coords_full, "Assumed causal structure: biomarker and colon adenocarcinoma risk (full)", sub_full),
  width = 11.5, height = 8.5, dpi = 220, bg = "white")

sub_med <- paste0(
  "Alternative causal structure for biomarkers acting upstream of adiposity (Biomarker -> BMI -> CRC).\n",
  "Under this DAG, adjusting for BMI in primary Model 2 estimates the BMI-independent direct effect (Schisterman et al., 2009).")

ggsave(file.path(OUT_DIR, "dag_model2_bmi-mediation.png"),
  mk_plot(dag_bmi_med, coords_full, "Alternative causal structure: BMI as downstream mediator (Biomarker -> BMI -> CRC)", sub_med),
  width = 11.5, height = 8.5, dpi = 220, bg = "white")

# Step 3C: define and render simplified DAG
dag_simple <- dagitty('dag {
  Biomarker [exposure]
  CRC [outcome]
  S [adjusted]
  Precl [latent]
  Tech [latent]
  Edu -> Lifestyle; Edu -> Biomarker; Edu -> CRC
  Lifestyle -> Biomarker; Lifestyle -> CRC
  Age -> Lifestyle; Age -> Biomarker; Age -> CRC; Age -> S
  Sex -> Lifestyle; Sex -> Biomarker; Sex -> CRC; Sex -> S
  Ctr -> Edu; Ctr -> Biomarker; Ctr -> CRC; Ctr -> S
  CRC -> S
  Precl -> Biomarker; Precl -> CRC
  Tech -> Biomarker
  Biomarker -> CRC
}')
coords_simple <- list(
  x = c(Biomarker = 0.5, CRC = 6.5, S = 6.5, Edu = 2.0, Lifestyle = 3.5, Age = 2.2,
        Sex = 4.8, Ctr = 1.0, Precl = 3.5, Tech = 0.3),
  y = c(Biomarker = 0, CRC = 0, S = -1.8, Edu = 2.4, Lifestyle = 3.6, Age = 5.2,
        Sex = 5.2, Ctr = 4.0, Precl = 1.2, Tech = -1.6))
sub_simple <- paste0(
  "Simplified for readability: Lifestyle collapses BMI, alcohol, smoking and physical activity (adjusted individually in Model 2).\n",
  "Yellow node S = 1 represents matched case-control selection handled via strata(match_caseset).")
ggsave(file.path(OUT_DIR, "dag_model2_simplified.png"),
  mk_plot(dag_simple, coords_simple, "Assumed causal structure: biomarker and colon adenocarcinoma risk", sub_simple),
  width = 10.5, height = 8, dpi = 220, bg = "white")

# Step 3D: print adjustment-set report and output summary
cat(readLines(file.path(OUT_DIR, "dag_model2_adjustment-sets.txt")), sep = "\n")
cat(sprintf("\n\nWritten: %s, %s, %s, %s\n",
  file.path(OUT_DIR, "dag_model2_full.png"),
  file.path(OUT_DIR, "dag_model2_simplified.png"),
  file.path(OUT_DIR, "dag_model2_bmi-mediation.png"),
  file.path(OUT_DIR, "dag_model2_adjustment-sets.txt")))
cat("\n# END: DAG complete.\n")
