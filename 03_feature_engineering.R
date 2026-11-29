#' ==============================================================================
#' Script: 03_feature_engineering.R
#' Description: Cleans and standardizes baseline covariates, formats categories,
#'              handles SAQ missingness via missingness pattern indicators,
#'              constructs comorbidity index, and exports the analytic dataset.
#' Authors: Marina Alacoque, Shreya Dhungana
#' Course: GMS 7858 - Causal AI for Health Research
#' ==============================================================================

library(tidyverse)
library(haven)

# Establishes relative paths and project environment across any working directory
find_and_source_setup <- function() {
  if (exists("PROJECT_ROOT") && exists("DATA_DIR")) return(TRUE)
  
  candidates <- c(
    "00_setup_environment.R",
    "Project Causal AI/00_setup_environment.R",
    file.path("..", "00_setup_environment.R"),
    file.path("..", "Project Causal AI", "00_setup_environment.R"),
    file.path("..", "..", "00_setup_environment.R"),
    file.path("..", "..", "Project Causal AI", "00_setup_environment.R")
  )
  
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    doc_path <- tryCatch(rstudioapi::getActiveDocumentContext()$path, error = function(e) "")
    if (nzchar(doc_path)) {
      candidates <- c(
        file.path(dirname(doc_path), "00_setup_environment.R"),
        file.path(dirname(doc_path), "..", "00_setup_environment.R"),
        candidates
      )
    }
  }
  
  # Dynamic upward search from current directory
  curr <- getwd()
  for (i in 1:6) {
    candidates <- c(candidates,
                    file.path(curr, "00_setup_environment.R"),
                    file.path(curr, "Project Causal AI", "00_setup_environment.R"))
    p <- dirname(curr)
    if (p == curr) break
    curr <- p
  }
  
  for (cand in unique(candidates)) {
    if (file.exists(cand)) {
      source(cand)
      return(TRUE)
    }
  }
  stop("Could not locate '00_setup_environment.R'. Please open the project using 'Project Causal AI.Rproj' or set your working directory to the project folder.")
}
find_and_source_setup()
base_dir    <- if (exists("DATA_DIR")) DATA_DIR else "Data"
input_file  <- file.path(base_dir, "cohort_raw.rds")
output_file <- file.path(base_dir, "analytic_cohort.rds")

message("Ingesting raw cohort dataset...")
cohort_raw <- readRDS(input_file)

# Zaps haven labels to enable standard vector comparisons across tidyverse
cohort_raw <- zap_labels(cohort_raw)

message(sprintf("Loaded cohort: N = %d individuals across %d unique households.", 
                nrow(cohort_raw), length(unique(cohort_raw$HOUSEHOLD_ID))))

#' Cleans and recodes sociodemographic, clinical, and behavioral covariates
analytic_cohort <- cohort_raw %>%
  mutate(
    # Recodes Age as numeric variable and clinical categories
    AGE = as.numeric(AGE1X),
    AGE_CAT = factor(case_when(
      AGE < 50             ~ "18-49",
      AGE >= 50 & AGE < 65 ~ "50-64",
      AGE >= 65 & AGE < 75 ~ "65-74",
      TRUE                 ~ "75+"
    ), levels = c("18-49", "50-64", "65-74", "75+")),
    
    # Recodes Sex (1 = Male, 2 = Female)
    SEX_FACTOR = factor(if_else(as.numeric(SEX) == 1, "Male", "Female"), levels = c("Male", "Female")),
    
    # Recodes Race/Ethnicity (RACETHX: 1 = Hispanic, 2 = NH White, 3 = NH Black, 4 = NH Asian, 5 = NH Other)
    RACE_FACTOR = factor(case_when(
      RACETHX == 2 ~ "NH White",
      RACETHX == 3 ~ "NH Black",
      RACETHX == 1 ~ "Hispanic",
      RACETHX == 4 ~ "NH Asian",
      TRUE         ~ "Other/Multiple"
    ), levels = c("NH White", "NH Black", "Hispanic", "NH Asian", "Other/Multiple")),
    
    # Recodes Education / Highest Degree (HIDEG):
    # Separates code 7 (Other Degree / Associate) and assigns sparse -7/-8 (0.7%) to modal category (High School/GED)
    EDU_FACTOR = factor(case_when(
      HIDEG == 1               ~ "Less than High School",
      HIDEG %in% c(2, 3)       ~ "High School/GED",
      HIDEG == 7               ~ "Other Degree / Associate",
      HIDEG %in% c(4, 5, 6)    ~ "Bachelor or Higher",
      TRUE                     ~ "High School/GED"
    ), levels = c("High School/GED", "Less than High School", "Other Degree / Associate", "Bachelor or Higher")),
    
    # Recodes Poverty Category (POVCATY1: 1 = Poor, 2 = Near poor, 3 = Low, 4 = Middle, 5 = High)
    POVERTY_FACTOR = factor(case_when(
      POVCATY1 == 1 ~ "Poor",
      POVCATY1 == 2 ~ "Near Poor",
      POVCATY1 == 3 ~ "Low Income",
      POVCATY1 == 4 ~ "Middle Income",
      POVCATY1 == 5 ~ "High Income",
      TRUE          ~ "Middle Income"
    ), levels = c("Middle Income", "Poor", "Near Poor", "Low Income", "High Income")),
    
    # Recodes Health Insurance (INSCOVY1: 1 = Any private, 2 = Public only, 3 = Uninsured)
    INSURANCE_FACTOR = factor(case_when(
      INSCOVY1 == 1 ~ "Private",
      INSCOVY1 == 2 ~ "Public Only",
      INSCOVY1 == 3 ~ "Uninsured",
      TRUE          ~ "Public Only"
    ), levels = c("Private", "Public Only", "Uninsured")),
    
    # Recodes Census Region (REGIONY1: 1 = Northeast, 2 = Midwest, 3 = South, 4 = West)
    REGION_FACTOR = factor(case_when(
      REGIONY1 == 1 ~ "Northeast",
      REGIONY1 == 2 ~ "Midwest",
      REGIONY1 == 3 ~ "South",
      REGIONY1 == 4 ~ "West",
      TRUE          ~ "South"
    ), levels = c("South", "Northeast", "Midwest", "West")),
    
    # Recodes Usual Source of Care (HAVEUS2: 1 = Yes, 2 = No)
    USUAL_CARE = if_else(as.numeric(HAVEUS2) == 1, 1L, 0L),
    
    # Recodes Smoking Status from SAQ (ADSMOK: 1 = Yes, 2 = No, <0 = SAQ Missing/Non-Respondent)
    SMOKER_FACTOR = factor(case_when(
      as.numeric(ADSMOK) == 2 ~ "Non-Smoker",
      as.numeric(ADSMOK) == 1 ~ "Current Smoker",
      TRUE                    ~ "Missing / SAQ Non-Respondent"
    ), levels = c("Non-Smoker", "Current Smoker", "Missing / SAQ Non-Respondent")),
    
    # Recodes Body Mass Index from SAQ (ADBMI: <0 = SAQ Missing/Non-Respondent)
    BMI_NUM = as.numeric(ADBMI),
    BMI_FACTOR = factor(case_when(
      BMI_NUM <= 0 | BMI_NUM > 80 | is.na(BMI_NUM) ~ "Missing / SAQ Non-Respondent",
      BMI_NUM < 25.0                               ~ "Normal (<25)",
      BMI_NUM < 30.0                               ~ "Overweight (25-29.9)",
      TRUE                                         ~ "Obese (>=30)"
    ), levels = c("Overweight (25-29.9)", "Normal (<25)", "Obese (>=30)", "Missing / SAQ Non-Respondent")),
    
    # Recodes Perceived Physical Health (RTHLTH1: 1 = Excellent, 2 = Very Good, 3 = Good, 4 = Fair, 5 = Poor)
    FAIR_POOR_HEALTH = if_else(as.numeric(RTHLTH1) %in% c(4, 5), 1L, 0L),
    
    # Recodes Perceived Mental Health (MNHLTH1: 1 = Excellent ... 4/5 = Fair/Poor)
    FAIR_POOR_MENTAL = if_else(as.numeric(MNHLTH1) %in% c(4, 5), 1L, 0L),
    
    # Recodes Baseline Diagnosed Comorbidities (1 = Yes, 2 = No)
    DX_CAD         = if_else(as.numeric(CHDDXY1) == 1 | as.numeric(ANGIDXY1) == 1, 1L, 0L),
    DX_MI          = if_else(as.numeric(MIDXY1) == 1, 1L, 0L),
    DX_STROKE      = if_else(as.numeric(STRKDXY1) == 1, 1L, 0L),
    DX_DIABETES    = if_else(as.numeric(DIABDXY1_M18) == 1, 1L, 0L),
    DX_OTHER_HEART = if_else(as.numeric(OHRTDXY1) == 1, 1L, 0L),
    DX_COPD        = if_else(as.numeric(EMPHDXY1) == 1, 1L, 0L),
    DX_CANCER      = if_else(as.numeric(CANCERY1) == 1, 1L, 0L),
    DX_ASTHMA      = if_else(as.numeric(ASTHDXY1) == 1, 1L, 0L),
    DX_ARTHRITIS   = if_else(as.numeric(ARTHDXY1) == 1, 1L, 0L),
    
    # Recodes Baseline Acute Health Utilization
    BASELINE_HOSPITALIZATION = if_else(as.numeric(IPDISY1) > 0, 1L, 0L),
    BASELINE_ED_VISIT        = if_else(as.numeric(ERTOTY1) > 0, 1L, 0L),
    
    # Constructs Adapted Charlson Comorbidity Index (CCI) Score (non-redundant weighted burden)
    CCI_SCORE = (1 * DX_MI) + (1 * DX_CAD) + (1 * DX_STROKE) + (1 * DX_OTHER_HEART) + 
                (1 * DX_DIABETES) + (1 * DX_COPD) + (2 * DX_CANCER)
  )

message("\nSummary of Education Factor (EDU_FACTOR):")
print(table(analytic_cohort$EDU_FACTOR))

message("\nSummary of Smoking Status (SMOKER_FACTOR):")
print(table(analytic_cohort$SMOKER_FACTOR))

message("\nSummary of BMI Category (BMI_FACTOR):")
print(table(analytic_cohort$BMI_FACTOR))

# Exports finalized clean analytic cohort
saveRDS(analytic_cohort, file = output_file)
message(sprintf("\nSuccessfully exported refined analytic cohort to %s.", output_file))
