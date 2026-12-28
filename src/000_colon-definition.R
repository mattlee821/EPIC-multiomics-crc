# src/000_colon-definition.R
#
# Purpose:
#   Define ICD-10 colon site codes (C18.0, C18.2-C18.9, excluding appendix
#   C18.1), WHO ICD-O-3 adenocarcinoma morphology codes, and case eligibility
#   helpers.
#
# Sourced by:
#   src/000_functions.R
#
# Input:
#   None (defines shared constants and helper functions)
#
# Output:
#   Defines COLON_SITE_PROXIMAL, COLON_SITE_DISTAL, COLON_SITE_ALL,
#   COLON_MORPH_ADENO, colon_site4(), colon_morph4(), and colon_case_eligible()

# ==============================================================================
# Stage 1: ICD-10 site and ICD-O-3 morphology definitions
# Define eligible colon subsite codes (excluding appendix C18.1) and colorectal
# adenocarcinoma histology codes.
# ==============================================================================

# Step 1A: define colon subsite codes
# C18.8 and C18.9 count as colon overall but belong to neither proximal nor distal subsite
COLON_SITE_PROXIMAL <- c("C180", "C182", "C183", "C184", "C185")
COLON_SITE_DISTAL   <- c("C186", "C187")
COLON_SITE_ALL      <- c(COLON_SITE_PROXIMAL, COLON_SITE_DISTAL, "C188", "C189")

# Step 1B: define adenocarcinoma morphology codes
COLON_MORPH_ADENO   <- c("8140", "8141", "8143", "8144", "8145",   # adenocarcinoma NOS, scirrhous, intramucosal, intestinal, diffuse
                         "8201",                                   # cribriform comedo-type
                         "8210", "8211", "8213", "8220", "8221",   # in adenomatous polyp, tubular, serrated, in polyposis
                         "8255", "8260", "8261", "8262", "8263",   # mixed, papillary, in villous adenoma, villous, tubulovillous
                         "8265",                                   # micropapillary
                         "8480", "8481", "8490",                   # mucinous, mucin-producing, signet ring cell
                         "8510")                                   # medullary

# ==============================================================================
# Stage 2: case code normalisation and eligibility helpers
# Normalise ICD-10 site and ICD-O-3 morphology strings and evaluate subtype
# eligibility for incident colon adenocarcinoma cases.
# ==============================================================================

# Step 2A: define site and morphology normalisation helpers
colon_site4  <- function(x) toupper(substr(gsub(".", "", trimws(as.character(x)), fixed = TRUE), 1, 4))
colon_morph4 <- function(x) substr(gsub("[^0-9]", "", as.character(x)), 1, 4)   # "8140/3" and "8140" -> "8140"

# Step 2B: define colon adenocarcinoma case eligibility check
# returns TRUE for eligible colon, proximal, or distal cases; NA site or morphology is FALSE
colon_case_eligible <- function(site, morph, subtype = "colon") {
  sites <- switch(subtype, colon = COLON_SITE_ALL, proximal = COLON_SITE_PROXIMAL,
                  distal = COLON_SITE_DISTAL, stop("unknown subtype: ", subtype))
  s <- colon_site4(site); m <- colon_morph4(morph)
  !is.na(s) & s %in% sites & !is.na(m) & m %in% COLON_MORPH_ADENO
}
