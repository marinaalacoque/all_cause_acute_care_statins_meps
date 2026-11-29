#' ==============================================================================
#' Script: 02_cohort_builder.R
#' Description: Builds the analytic cohort from MEPS Panels 26-28.
#'              Harmonizes survey variables, merges baseline PMED files,
#'              identifies statin exposure and comedications, applies target trial
#'              eligibility criteria, and constructs the 1-year acute outcome.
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
base_dir <- if (exists("DATA_DIR")) DATA_DIR else "Data"

# Helper for robust file locating across varying archive folder structures
get_path <- function(folder, pattern, fallback) {
  if (exists("find_meps_file")) {
    find_meps_file(folder, pattern)
  } else {
    file.path(base_dir, fallback)
  }
}

message("Step 1: Ingesting longitudinal panel files...")

# Ingests Panel 26 Longitudinal File (2021-2022)
df_panel26 <- read_dta(get_path("long_files", "h244\\.dta$", "long_files/h244dta/h244.dta")) %>%
  mutate(
    PANEL_SRC = 26,
    ADSMOK = if ("ADSMOK2" %in% colnames(.)) ADSMOK2 else ADSMOK4,
    ADBMI  = if ("ADBMI4" %in% colnames(.)) ADBMI4 else ADBMI2
  )

# Ingests Panel 27 Longitudinal File (2022-2023)
df_panel27 <- read_dta(get_path("long_files", "h252\\.dta$", "long_files/h252dta/h252.dta")) %>%
  mutate(
    PANEL_SRC = 27,
    ADSMOK = if ("ADSMOK2" %in% colnames(.)) ADSMOK2 else ADSMOK4,
    ADBMI  = if ("ADBMI4" %in% colnames(.)) ADBMI4 else ADBMI2
  )

# Ingests Panel 28 Longitudinal File (2023-2024)
df_panel28 <- read_dta(get_path("long_files", "h257\\.dta$", "long_files/h257dta/h257.dta")) %>%
  mutate(
    PANEL_SRC = 28,
    ADSMOK = if ("ADSMOK2" %in% colnames(.)) ADSMOK2 else ADSMOK4,
    ADBMI  = if ("ADBMI4" %in% colnames(.)) ADBMI4 else ADBMI2
  )

message(sprintf("Loaded Panels: Panel 26 (N=%d), Panel 27 (N=%d), Panel 28 (N=%d).",
                nrow(df_panel26), nrow(df_panel27), nrow(df_panel28)))

#' Defines core variable selection to standardize across panels
core_vars <- c(
  "DUPERSID", "PANEL", "DUID", "PID", "LONGWT", "VARSTR", "VARPSU",
  "AGE1X", "SEX", "RACETHX", "HIDEG", "POVCATY1", "INSCOVY1",
  "RTHLTH1", "MNHLTH1", "REGIONY1", "HAVEUS2", "ADSMOK", "ADBMI",
  "HIBPDXY1", "CHOLDXY1", "CHDDXY1", "ANGIDXY1", "MIDXY1", 
  "OHRTDXY1", "STRKDXY1", "DIABDXY1_M18",
  "EMPHDXY1", "CANCERY1", "ASTHDXY1", "ARTHDXY1",
  "IPDISY1", "ERTOTY1", "IPDISY2", "ERTOTY2"
)

# Standardizes and stacks longitudinal datasets
select_panel_vars <- function(df) {
  df %>%
    select(all_of(core_vars)) %>%
    mutate(across(c(DUPERSID, DUID), as.character))
}

stacked_longitudinal <- bind_rows(
  select_panel_vars(df_panel26),
  select_panel_vars(df_panel27),
  select_panel_vars(df_panel28)
) %>%
  mutate(
    # Constructs unique household cluster ID for group-level cross-fitting
    HOUSEHOLD_ID = paste0(PANEL, "_", DUID),
    # Scales longitudinal survey weights across 3 pooled panels
    ANALWT = LONGWT / 3
  )

message(sprintf("Total pooled sample before eligibility filtering: N = %d individuals.", nrow(stacked_longitudinal)))

#' Step 2: Ingests and processes baseline Prescribed Medicines (PMED) files
message("Step 2: Processing Prescribed Medicines (PMED) files for exposure and comedications...")

pmed_files <- list(
  list(panel = 26, path = get_path("presc_files", "h229a\\.dta$", "presc_files/h229adta (1)/h229a.dta")),
  list(panel = 27, path = get_path("presc_files", "h239a\\.dta$", "presc_files/h239adta (1)/h239a.dta")),
  list(panel = 28, path = get_path("presc_files", "h248a\\.dta$", "presc_files/h248adta/h248a.dta"))
)

process_pmed <- function(item) {
  read_dta(item$path) %>%
    filter(PANEL == item$panel) %>%
    mutate(DUPERSID = as.character(DUPERSID)) %>%
    select(DUPERSID, RXRECIDX, RXNAME, RXDRGNAM, TC1, TC1S1, TC1S2)
}

stacked_pmed <- bind_rows(lapply(pmed_files, process_pmed))

# Identifies statin therapy exposure (Multum class 173 and specific generic statin entities)
statin_rx <- stacked_pmed %>%
  filter(
    (TC1S1 == 173 | TC1S2 == 173 |
     grepl("\\b(atorvastatin|rosuvastatin|simvastatin|pravastatin|lovastatin|fluvastatin|pitavastatin)\\b", 
           RXDRGNAM, ignore.case = TRUE)) &
    !grepl("nystatin", RXDRGNAM, ignore.case = TRUE)
  ) %>%
  distinct(DUPERSID) %>%
  mutate(STATIN_EXPOSURE = 1)

# Identifies baseline concomitant cardiovascular and metabolic therapies
concomitant_rx <- stacked_pmed %>%
  group_by(DUPERSID) %>%
  summarise(
    # Anti-hypertensives: ACE inhibitors (42) or ARBs (43)
    MED_ACE_ARB = as.integer(any(TC1S1 %in% c(42, 43) | TC1S2 %in% c(42, 43))),
    # Beta-blockers (47)
    MED_BETA_BLOCKER = as.integer(any(TC1S1 == 47 | TC1S2 == 47)),
    # Calcium Channel Blockers (48)
    MED_CCB = as.integer(any(TC1S1 == 48 | TC1S2 == 48)),
    # Diuretics (49)
    MED_DIURETIC = as.integer(any(TC1S1 == 49 | TC1S2 == 49)),
    # Antidiabetic agents (Class 99)
    MED_ANTIDIABETIC = as.integer(any(TC1 == 99 | TC1S1 %in% 99:105)),
    # Antiplatelets / Anticoagulants (82, 83 or aspirin/clopidogrel)
    MED_ANTIPLATELET = as.integer(any(TC1S1 %in% c(82, 83) | 
                                      grepl("aspirin|clopidogrel|prasugrel|ticagrelor", RXDRGNAM, ignore.case = TRUE))),
    .groups = "drop"
  )

#' Step 3: Merges longitudinal anchor cohort with medication profiles
message("Step 3: Merging longitudinal cohort with medication records...")

merged_cohort <- stacked_longitudinal %>%
  left_join(statin_rx, by = "DUPERSID") %>%
  left_join(concomitant_rx, by = "DUPERSID") %>%
  mutate(
    # Assigns unexposed status (0) to individuals without statin fills
    A = if_else(is.na(STATIN_EXPOSURE), 0L, 1L),
    # Fills missing values for concomitant medications
    across(starts_with("MED_"), ~ replace_na(.x, 0L))
  )

#' Step 4: Applies eligibility criteria (Target Population)
message("Step 4: Applying clinical eligibility criteria...")

# Attrition step 1: Adults aged >= 18 at baseline
n_total <- nrow(merged_cohort)
step1_adults <- merged_cohort %>% filter(AGE1X >= 18)
n_adults <- nrow(step1_adults)

# Attrition step 2: Complete 2-year longitudinal follow-up (positive longitudinal weight and valid Year 2 records)
step2_followup <- step1_adults %>% 
  filter(LONGWT > 0 & IPDISY2 >= 0 & ERTOTY2 >= 0)
n_followup <- nrow(step2_followup)

# Attrition step 3: Baseline diagnosed hypertension (HIBPDXY1 == 1)
step3_htn <- step2_followup %>% filter(HIBPDXY1 == 1)
n_htn <- nrow(step3_htn)

# Attrition step 4: Baseline diagnosed hypercholesterolemia (CHOLDXY1 == 1)
analytic_cohort <- step3_htn %>% filter(CHOLDXY1 == 1)
n_final <- nrow(analytic_cohort)

message("\n=======================================================")
message("COHORT ATTRITION SUMMARY:")
message(sprintf("1. Total Pooled MEPS Participants (Panels 26-28):     N = %d", n_total))
message(sprintf("2. Adults Aged >= 18 at Baseline:                       N = %d (Excluded: %d)", n_adults, n_total - n_adults))
message(sprintf("3. Valid 2-Year Follow-up (LONGWT > 0 & Non-negative):  N = %d (Excluded: %d)", n_followup, n_adults - n_followup))
message(sprintf("4. Baseline Diagnosed Hypertension:                      N = %d (Excluded: %d)", n_htn, n_followup - n_htn))
message(sprintf("5. Final Analytic Cohort (HTN + Hypercholesterolemia):   N = %d (Excluded: %d)", n_final, n_htn - n_final))
message("=======================================================\n")

#' Step 5: Constructs primary acute utilization outcome in Year 2
analytic_cohort <- analytic_cohort %>%
  mutate(
    # Primary Binary Outcome: Inpatient discharge or ED visit in Follow-up Year 2
    Y = if_else(IPDISY2 > 0 | ERTOTY2 > 0, 1L, 0L),
    # Component outcomes for sensitivity analyses
    Y_INPATIENT = if_else(IPDISY2 > 0, 1L, 0L),
    Y_EMERGENCY = if_else(ERTOTY2 > 0, 1L, 0L)
  )

# Summarizes exposure and outcome distribution
statin_summary <- analytic_cohort %>%
  group_by(A) %>%
  summarise(
    N_unweighted = n(),
    Weighted_Pop = sum(ANALWT),
    Outcome_Events = sum(Y),
    Outcome_Rate = mean(Y),
    .groups = "drop"
  )

message("TREATMENT AND OUTCOME DISTRIBUTION:")
print(as.data.frame(statin_summary))

# Saves raw analytic cohort to disk
output_file <- file.path(base_dir, "cohort_raw.rds")
saveRDS(analytic_cohort, file = output_file)
message(sprintf("\nSuccessfully exported analytic cohort to %s.", output_file))
