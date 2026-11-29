#' ==============================================================================
#' Script: 04_causal_diagnostics.R
#' Description: Propensity score estimation, positivity and overlap evaluation,
#'              and covariate balance assessment (SMD table and Love plot).
#' Authors: Marina Alacoque, Shreya Dhungana
#' Course: GMS 7858 - Causal AI for Health Research
#' ==============================================================================

library(tidyverse)
library(cobalt)
library(glmnet)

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
results_dir <- if (exists("RESULTS_DIR")) RESULTS_DIR else "Results"

message("Ingesting analytic cohort for causal diagnostics...")
cohort <- readRDS(file.path(base_dir, "analytic_cohort.rds"))

#' Defines confounding covariate adjustment set
covariate_names <- c(
  "AGE", "AGE_CAT", "SEX_FACTOR", "RACE_FACTOR", "EDU_FACTOR", "POVERTY_FACTOR", 
  "INSURANCE_FACTOR", "REGION_FACTOR", "USUAL_CARE", "SMOKER_FACTOR", "BMI_FACTOR",
  "FAIR_POOR_HEALTH", "FAIR_POOR_MENTAL", "DX_CAD", "DX_MI", "DX_STROKE", 
  "DX_DIABETES", "DX_OTHER_HEART", "DX_COPD", "DX_CANCER", "DX_ASTHMA", "DX_ARTHRITIS",
  "BASELINE_HOSPITALIZATION", "BASELINE_ED_VISIT", 
  "MED_ACE_ARB", "MED_BETA_BLOCKER", "MED_CCB", 
  "MED_DIURETIC", "MED_ANTIDIABETIC", "MED_ANTIPLATELET"
)

# Constructs design matrix for regularized propensity model
model_formula <- as.formula(paste("~", paste(covariate_names, collapse = " + "), "- 1"))
x_matrix <- model.matrix(model_formula, data = cohort)
a_vector <- cohort$A
w_vector <- cohort$ANALWT

message("Step 1: Fitting regularized propensity score model via cross-validated glmnet...")
set.seed(42)
cv_prop <- cv.glmnet(
  x = x_matrix, 
  y = a_vector, 
  weights = w_vector, 
  family = "binomial", 
  alpha = 0.5, # Elastic net regularization for optimal balancing and positivity protection
  nfolds = 10
)

# Computes estimated propensity scores using optimal balance lambda
prop_scores <- as.numeric(predict(cv_prop, newx = x_matrix, s = "lambda.min", type = "response"))

cohort <- cohort %>%
  mutate(
    E_HAT = prop_scores,
    # Trims propensity scores to enforce strict positivity on common support [0.01, 0.99]
    E_HAT_TRIMMED = pmin(pmax(E_HAT, 0.01), 0.99),
    # Computes stabilized inverse probability weights (AIPW/IPW baseline)
    P_TREAT = mean(A),
    IPW_STABILIZED = if_else(A == 1, P_TREAT / E_HAT_TRIMMED, (1 - P_TREAT) / (1 - E_HAT_TRIMMED)),
    COMBINED_WEIGHT = IPW_STABILIZED * (ANALWT / mean(ANALWT))
  )

message("\n=======================================================")
message("PROPENSITY SCORE DISTRIBUTION AND OVERLAP DIAGNOSTICS:")
message(sprintf("Overall Propensity Score: Mean = %.3f, Median = %.3f, Range = [%.3f, %.3f]",
                mean(cohort$E_HAT), median(cohort$E_HAT), min(cohort$E_HAT), max(cohort$E_HAT)))
message(sprintf("Control Group (A=0):     Mean = %.3f, Median = %.3f, Range = [%.3f, %.3f]",
                mean(cohort$E_HAT[cohort$A == 0]), median(cohort$E_HAT[cohort$A == 0]),
                min(cohort$E_HAT[cohort$A == 0]), max(cohort$E_HAT[cohort$A == 0])))
message(sprintf("Treated Group (A=1):     Mean = %.3f, Median = %.3f, Range = [%.3f, %.3f]",
                mean(cohort$E_HAT[cohort$A == 1]), median(cohort$E_HAT[cohort$A == 1]),
                min(cohort$E_HAT[cohort$A == 1]), max(cohort$E_HAT[cohort$A == 1])))
message("=======================================================\n")

#' Step 2: Generates Figure 2 (Propensity Score Mirrored Density Overlap Plot)
message("Step 2: Generating propensity score overlap density plot (Figure 2)...")

ctrl_median  <- median(cohort$E_HAT[cohort$A == 0])
ctrl_min     <- min(cohort$E_HAT[cohort$A == 0])
ctrl_max     <- max(cohort$E_HAT[cohort$A == 0])

treat_median <- median(cohort$E_HAT[cohort$A == 1])
treat_min    <- min(cohort$E_HAT[cohort$A == 1])
treat_max    <- max(cohort$E_HAT[cohort$A == 1])

p_overlap <- ggplot(cohort, aes(x = E_HAT, fill = factor(A, labels = c("Control: No Statin Therapy (A = 0)", "Treated: Prescribed Statin Therapy (A = 1)")))) +
  geom_density(alpha = 0.50, adjust = 1.2, color = "black", linewidth = 0.4) +
  geom_vline(xintercept = c(0.01, 0.99), linetype = "dashed", color = "firebrick3", linewidth = 0.8) +
  scale_fill_manual(
    values = c("#2b6cb0", "#c53030"), 
    name = "Treatment Assignment"
  ) +
  scale_x_continuous(
    limits = c(0, 1), 
    breaks = seq(0, 1, 0.1),
    labels = scales::percent_format(accuracy = 1)
  ) +
  annotate(
    "text", x = 0.02, y = 2.9, label = "Positivity Bound (1%)", 
    vjust = 0, hjust = 0, size = 3.2, color = "firebrick3", fontface = "italic"
  ) +
  annotate(
    "text", x = 0.98, y = 2.9, label = "Positivity Bound (99%)", 
    vjust = 0, hjust = 1, size = 3.2, color = "firebrick3", fontface = "italic"
  ) +
  annotate(
    "label", x = 0.22, y = 2.4, 
    label = sprintf("Control Group (A = 0)\nMedian e(X) = %.1f%%\nEmpirical Support: [%.1f%%, %.1f%%]", 
                    ctrl_median * 100, ctrl_min * 100, ctrl_max * 100),
    fill = "#ebf8ff", color = "#1a365d", size = 3.3, fontface = "bold", label.size = 0.3
  ) +
  annotate(
    "label", x = 0.78, y = 2.4, 
    label = sprintf("Treated Group (A = 1)\nMedian e(X) = %.1f%%\nEmpirical Support: [%.1f%%, %.1f%%]", 
                    treat_median * 100, treat_min * 100, treat_max * 100),
    fill = "#fff5f5", color = "#742a2a", size = 3.3, fontface = "bold", label.size = 0.3
  ) +
  labs(
    title = "Figure 2: Propensity Score Overlap Distribution Across Treatment Groups",
    subtitle = "Evaluating Empirical Common Support and Positivity Assumption for Causal Identification (MEPS 2021–2024)",
    x = "Estimated Propensity Score: e(X) = P(Statin Therapy = 1 | Baseline Covariates)",
    y = "Kernel Density Distribution"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 11),
    legend.text = element_text(size = 10.5),
    plot.title = element_text(face = "bold", size = 13.5, color = "#1a365d"),
    plot.subtitle = element_text(size = 10.5, color = "#4a5568", margin = margin(b = 10)),
    axis.title.x = element_text(face = "bold", size = 11, margin = margin(t = 8)),
    axis.title.y = element_text(face = "bold", size = 11, margin = margin(r = 8)),
    panel.grid.minor = element_blank()
  )

overlap_plot_file <- file.path(results_dir, "figure2_propensity_overlap.png")
ggsave(overlap_plot_file, plot = p_overlap, width = 8.5, height = 5.2, dpi = 300)
message(sprintf("Saved Figure 2 to %s.", overlap_plot_file))

#' Step 3: Computes Standardized Mean Differences (SMD) and Generates Love Plot (Figure 1)
message("Step 3: Evaluating covariate balance with cobalt...")

# Constructs balance table comparing unadjusted vs IPW-weighted cohorts
balance_obj <- bal.tab(
  x         = x_matrix,
  treat     = a_vector,
  weights   = cohort$COMBINED_WEIGHT,
  s.d.denom = "pooled",
  estimand  = "ATE",
  un        = TRUE
)

balance_df <- as.data.frame(balance_obj$Balance)
balance_table_file <- file.path(results_dir, "table_balance_smd.csv")
write.csv(balance_df, balance_table_file, row.names = TRUE)
message(sprintf("Exported balance table to %s.", balance_table_file))

# Defines comprehensive, publication-quality labels for all 47 covariate indicators
clean_var_labels <- c(
  "AGE"                                       = "Age (years, continuous)",
  "AGE_CAT18-49"                              = "Age: 18–49 years",
  "AGE_CAT50-64"                              = "Age: 50–64 years",
  "AGE_CAT65-74"                              = "Age: 65–74 years",
  "AGE_CAT75+"                                = "Age: 75+ years",
  "SEX_FACTORFemale"                          = "Sex: Female",
  "RACE_FACTORNH Black"                       = "Race/Ethnicity: Non-Hispanic Black",
  "RACE_FACTORHispanic"                       = "Race/Ethnicity: Hispanic",
  "RACE_FACTORNH Asian"                       = "Race/Ethnicity: Non-Hispanic Asian",
  "RACE_FACTOROther/Multiple"                 = "Race/Ethnicity: Other / Multiracial",
  "EDU_FACTORLess than High School"           = "Education: Less than High School",
  "EDU_FACTOROther Degree / Associate"        = "Education: Associate / Technical Degree",
  "EDU_FACTORBachelor or Higher"              = "Education: Bachelor's Degree or Higher",
  "POVERTY_FACTORPoor"                        = "Family Income: Poor (<100% FPL)",
  "POVERTY_FACTORNear Poor"                   = "Family Income: Near Poor (100–124% FPL)",
  "POVERTY_FACTORLow Income"                  = "Family Income: Low Income (125–199% FPL)",
  "POVERTY_FACTORHigh Income"                 = "Family Income: High Income (≥400% FPL)",
  "INSURANCE_FACTORPublic Only"               = "Health Insurance: Public Only (Medicaid/Medicare)",
  "INSURANCE_FACTORUninsured"                 = "Health Insurance: Uninsured",
  "REGION_FACTORNortheast"                    = "US Census Region: Northeast",
  "REGION_FACTORMidwest"                      = "US Census Region: Midwest",
  "REGION_FACTORWest"                         = "US Census Region: West",
  "USUAL_CARE"                                = "Healthcare Access: Has Usual Source of Care",
  "SMOKER_FACTORCurrent Smoker"               = "Smoking Status: Current Smoker",
  "SMOKER_FACTORMissing / SAQ Non-Respondent" = "Smoking Status: SAQ Non-Respondent",
  "BMI_FACTORNormal (<25)"                    = "BMI Category: Normal Weight (<25 kg/m²)",
  "BMI_FACTORObese (>=30)"                    = "BMI Category: Obese (≥30 kg/m²)",
  "BMI_FACTORMissing / SAQ Non-Respondent"    = "BMI Category: SAQ Non-Respondent",
  "FAIR_POOR_HEALTH"                          = "Perceived General Health: Fair or Poor",
  "FAIR_POOR_MENTAL"                          = "Perceived Mental Health: Fair or Poor",
  "DX_CAD"                                    = "Comorbidity: Coronary Artery Disease (CAD)",
  "DX_MI"                                     = "Comorbidity: Prior Myocardial Infarction",
  "DX_STROKE"                                 = "Comorbidity: Prior Stroke / TIA",
  "DX_DIABETES"                               = "Comorbidity: Diabetes Mellitus",
  "DX_OTHER_HEART"                            = "Comorbidity: Other Heart Disease / Angina",
  "DX_COPD"                                   = "Comorbidity: COPD / Emphysema",
  "DX_CANCER"                                 = "Comorbidity: History of Cancer",
  "DX_ASTHMA"                                 = "Comorbidity: Diagnosed Asthma",
  "DX_ARTHRITIS"                              = "Comorbidity: Diagnosed Arthritis",
  "BASELINE_HOSPITALIZATION"                  = "Baseline Utilization: Prior Hospitalization (Year 1)",
  "BASELINE_ED_VISIT"                         = "Baseline Utilization: Prior ED Visit (Year 1)",
  "MED_ACE_ARB"                               = "Baseline Medication: ACE Inhibitor or ARB",
  "MED_BETA_BLOCKER"                          = "Baseline Medication: Beta-Blocker",
  "MED_CCB"                                   = "Baseline Medication: Calcium Channel Blocker",
  "MED_DIURETIC"                              = "Baseline Medication: Diuretic",
  "MED_ANTIDIABETIC"                          = "Baseline Medication: Antidiabetic Drug",
  "MED_ANTIPLATELET"                          = "Baseline Medication: Antiplatelet / Aspirin"
)

# Generates Love Plot with enhanced labels and publication sizing
message("Generating Figure 1: Love Plot with clean descriptive covariate labels...")
png(filename = file.path(results_dir, "figure1_love_plot.png"), width = 10.5, height = 12.5, units = "in", res = 300)
print(
  love.plot(
    x            = balance_obj,
    threshold    = 0.05,
    abs          = TRUE,
    var.order    = "unadjusted",
    var.names    = clean_var_labels,
    colors       = c("#d73027", "#1a9850"),
    shapes       = c(19, 15),
    line         = TRUE,
    stars        = "raw",
    title        = "Figure 1: Covariate Balance Before and After Propensity Score Weighting",
    sample.names = c("Unadjusted (Crude Cohort)", "IPW Weighted (Balanced Cohort)")
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 13.5, color = "#1a365d"),
    plot.subtitle = element_text(size = 10.5, color = "#4a5568"),
    axis.text.y = element_text(size = 9, color = "#2d3748"),
    axis.text.x = element_text(size = 10, color = "#2d3748"),
    axis.title.x = element_text(face = "bold", size = 11, color = "#1a365d"),
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 11),
    legend.text = element_text(size = 10)
  )
)
dev.off()
message("Saved Figure 1 (Love Plot) with clean labels to Results/figure1_love_plot.png.")

# Saves cohort with appended propensity scores
saveRDS(cohort, file = file.path(base_dir, "analytic_cohort_with_ps.rds"))
message("Completed causal diagnostics pipeline successfully.")
