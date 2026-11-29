#' ==============================================================================
#' Script: 06_report_generator.R
#' Description: Generates summary tables: Table 1 (Baseline Characteristics),
#'              Table 2 (Comparative Causal Estimators), and Table 3 (E-values
#'              Sensitivity Analysis for Unmeasured Confounding).
#' Authors: Marina Alacoque, Shreya Dhungana
#' Course: GMS 7858 - Causal AI for Health Research
#' ==============================================================================

library(tidyverse)
library(survey)
library(EValue)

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

message("Step 1: Ingesting analytic cohort and estimation results...")
cohort_file <- if (file.exists(file.path(base_dir, "analytic_cohort_with_ps.rds"))) {
  file.path(base_dir, "analytic_cohort_with_ps.rds")
} else {
  file.path(base_dir, "analytic_cohort.rds")
}
cohort <- readRDS(cohort_file)

estimates_obj <- if (file.exists(file.path(results_dir, "causal_estimates.rds"))) {
  readRDS(file.path(results_dir, "causal_estimates.rds"))
} else {
  NULL
}

balance_df <- if (file.exists(file.path(results_dir, "table_balance_smd.csv"))) {
  read.csv(file.path(results_dir, "table_balance_smd.csv"), row.names = 1)
} else {
  NULL
}

# Sets up complex survey design for weighted descriptive statistics
cohort$STRATA_ID <- interaction(cohort$PANEL, cohort$VARSTR, drop = TRUE)
options(survey.lonely.psu = "adjust")

svy_design <- svydesign(
  ids     = ~VARPSU,
  strata  = ~STRATA_ID,
  weights = ~ANALWT,
  nest    = TRUE,
  data    = cohort
)

#' Step 2: Generates Table 1 (Baseline Characteristics Stratified by Statin Exposure)
message("Step 2: Constructing Table 1 (Baseline Characteristics)...")

# Helper function to compute survey-weighted means, binary percentages, and factor proportions
calc_var_stats <- function(var_name, type = c("continuous", "binary", "categorical")) {
  type <- match.arg(type)
  mean_ctrl  <- svymean(as.formula(paste0("~", var_name)), subset(svy_design, A == 0))
  mean_treat <- svymean(as.formula(paste0("~", var_name)), subset(svy_design, A == 1))
  
  if (type == "continuous") {
    tibble(
      Characteristic = var_name,
      Control_Value  = sprintf("%.2f (%.2f)", as.numeric(coef(mean_ctrl)), as.numeric(SE(mean_ctrl))),
      Treated_Value  = sprintf("%.2f (%.2f)", as.numeric(coef(mean_treat)), as.numeric(SE(mean_treat)))
    )
  } else if (type == "binary") {
    tibble(
      Characteristic = var_name,
      Control_Value  = sprintf("%.1f%%", as.numeric(coef(mean_ctrl)) * 100),
      Treated_Value  = sprintf("%.1f%%", as.numeric(coef(mean_treat)) * 100)
    )
  } else {
    tibble(
      Characteristic = names(coef(mean_ctrl)),
      Control_Value  = sprintf("%.1f%%", as.numeric(coef(mean_ctrl)) * 100),
      Treated_Value  = sprintf("%.1f%%", as.numeric(coef(mean_treat)) * 100)
    )
  }
}

table1_rows <- bind_rows(
  # Demographics
  calc_var_stats("AGE", type = "continuous"),
  calc_var_stats("AGE_CAT", type = "categorical"),
  calc_var_stats("SEX_FACTOR", type = "categorical"),
  calc_var_stats("RACE_FACTOR", type = "categorical"),
  calc_var_stats("EDU_FACTOR", type = "categorical"),
  calc_var_stats("POVERTY_FACTOR", type = "categorical"),
  calc_var_stats("INSURANCE_FACTOR", type = "categorical"),
  calc_var_stats("REGION_FACTOR", type = "categorical"),
  calc_var_stats("USUAL_CARE", type = "binary"),
  calc_var_stats("SMOKER_FACTOR", type = "categorical"),
  calc_var_stats("BMI_FACTOR", type = "categorical"),
  # Clinical Comorbidities & Health Status
  calc_var_stats("FAIR_POOR_HEALTH", type = "binary"),
  calc_var_stats("FAIR_POOR_MENTAL", type = "binary"),
  calc_var_stats("DX_CAD", type = "binary"),
  calc_var_stats("DX_MI", type = "binary"),
  calc_var_stats("DX_STROKE", type = "binary"),
  calc_var_stats("DX_DIABETES", type = "binary"),
  calc_var_stats("DX_OTHER_HEART", type = "binary"),
  calc_var_stats("DX_COPD", type = "binary"),
  calc_var_stats("DX_CANCER", type = "binary"),
  calc_var_stats("DX_ASTHMA", type = "binary"),
  calc_var_stats("DX_ARTHRITIS", type = "binary"),
  calc_var_stats("CCI_SCORE", type = "continuous"),
  # Baseline Healthcare Utilization
  calc_var_stats("BASELINE_HOSPITALIZATION", type = "binary"),
  calc_var_stats("BASELINE_ED_VISIT", type = "binary"),
  # Concomitant Medications
  calc_var_stats("MED_ACE_ARB", type = "binary"),
  calc_var_stats("MED_BETA_BLOCKER", type = "binary"),
  calc_var_stats("MED_CCB", type = "binary"),
  calc_var_stats("MED_DIURETIC", type = "binary"),
  calc_var_stats("MED_ANTIDIABETIC", type = "binary"),
  calc_var_stats("MED_ANTIPLATELET", type = "binary")
)

write.csv(table1_rows, file.path(results_dir, "table1_baseline_characteristics.csv"), row.names = FALSE)
message("Saved Table 1 to Results/table1_baseline_characteristics.csv.")

# Also compiles Table 1 Comprehensive (with unweighted counts and weighted SMDs) for Technical Report
if ("COMBINED_WEIGHT" %in% names(cohort)) {
  message("Constructing Table 1 Comprehensive (Counts, Percentages, and SMDs)...")
  get_cat_stats <- function(var_col, var_name, cat_label, level_val) {
    ind <- cohort[[var_col]] == level_val
    n_ctrl <- sum(cohort$A == 0 & ind, na.rm = TRUE)
    pct_ctrl_unw <- n_ctrl / sum(cohort$A == 0) * 100
    n_trt <- sum(cohort$A == 1 & ind, na.rm = TRUE)
    pct_trt_unw <- n_trt / sum(cohort$A == 1) * 100
    cohort$ind_temp <- as.numeric(ind)
    svy_temp <- svydesign(id = ~VARPSU, strata = ~STRATA_ID, weights = ~ANALWT, nest = TRUE, data = cohort)
    m_ctrl <- svymean(~ind_temp, subset(svy_temp, A == 0))
    m_trt  <- svymean(~ind_temp, subset(svy_temp, A == 1))
    pct_ctrl_wt <- as.numeric(coef(m_ctrl)) * 100
    pct_trt_wt  <- as.numeric(coef(m_trt)) * 100
    p1_unw <- pct_trt_unw / 100; p0_unw <- pct_ctrl_unw / 100
    pooled_sd <- sqrt((p1_unw*(1-p1_unw) + p0_unw*(1-p0_unw))/2)
    smd_unw <- if (pooled_sd > 0) (p1_unw - p0_unw) / pooled_sd else 0
    w <- cohort$COMBINED_WEIGHT
    w_trt <- w[cohort$A == 1]; ind_trt <- ind[cohort$A == 1]
    w_ctrl <- w[cohort$A == 0]; ind_ctrl <- ind[cohort$A == 0]
    p1_wt <- sum(w_trt * ind_trt) / sum(w_trt)
    p0_wt <- sum(w_ctrl * ind_ctrl) / sum(w_ctrl)
    smd_wt <- if (pooled_sd > 0) (p1_wt - p0_wt) / pooled_sd else 0
    tibble(
      Domain = var_name, Category = cat_label,
      Control_Unw = sprintf("%d (%.1f%%)", n_ctrl, pct_ctrl_unw),
      Treated_Unw = sprintf("%d (%.1f%%)", n_trt, pct_trt_unw),
      Control_Wt  = sprintf("%.1f%%", pct_ctrl_wt),
      Treated_Wt  = sprintf("%.1f%%", pct_trt_wt),
      SMD_Unweighted = smd_unw, SMD_Weighted = smd_wt
    )
  }
  get_cont_stats <- function(var_col, var_name) {
    val_ctrl <- cohort[[var_col]][cohort$A == 0]
    val_trt  <- cohort[[var_col]][cohort$A == 1]
    mean_ctrl <- mean(val_ctrl, na.rm = TRUE); sd_ctrl <- sd(val_ctrl, na.rm = TRUE)
    mean_trt  <- mean(val_trt, na.rm = TRUE);  sd_trt  <- sd(val_trt, na.rm = TRUE)
    fmla <- as.formula(paste0("~", var_col))
    m_ctrl <- svymean(fmla, subset(svy_design, A == 0))
    m_trt  <- svymean(fmla, subset(svy_design, A == 1))
    pooled_sd <- sqrt((sd_ctrl^2 + sd_trt^2) / 2)
    smd_unw <- (mean_trt - mean_ctrl) / pooled_sd
    w <- cohort$COMBINED_WEIGHT
    w_mean_trt <- sum(w[cohort$A == 1] * val_trt) / sum(w[cohort$A == 1])
    w_mean_ctrl <- sum(w[cohort$A == 0] * val_ctrl) / sum(w[cohort$A == 0])
    smd_wt <- (w_mean_trt - w_mean_ctrl) / pooled_sd
    tibble(
      Domain = var_name, Category = "Mean (SD)",
      Control_Unw = sprintf("%.1f (%.1f)", mean_ctrl, sd_ctrl),
      Treated_Unw = sprintf("%.1f (%.1f)", mean_trt, sd_trt),
      Control_Wt  = sprintf("%.2f (%.2f)*", as.numeric(coef(m_ctrl)), as.numeric(SE(m_ctrl))),
      Treated_Wt  = sprintf("%.2f (%.2f)*", as.numeric(coef(m_trt)), as.numeric(SE(m_trt))),
      SMD_Unweighted = smd_unw, SMD_Weighted = smd_wt
    )
  }
  full_table1 <- bind_rows(
    get_cont_stats("AGE", "Age (years)"),
    get_cat_stats("AGE_CAT", "Age Category", "18-49 years", "18-49"),
    get_cat_stats("AGE_CAT", "Age Category", "50-64 years", "50-64"),
    get_cat_stats("AGE_CAT", "Age Category", "65-74 years", "65-74"),
    get_cat_stats("AGE_CAT", "Age Category", "75+ years", "75+"),
    get_cat_stats("SEX_FACTOR", "Sex", "Female", "Female"),
    get_cat_stats("SEX_FACTOR", "Sex", "Male", "Male"),
    get_cat_stats("RACE_FACTOR", "Race/Ethnicity", "Non-Hispanic White", "NH White"),
    get_cat_stats("RACE_FACTOR", "Race/Ethnicity", "Non-Hispanic Black", "NH Black"),
    get_cat_stats("RACE_FACTOR", "Race/Ethnicity", "Hispanic", "Hispanic"),
    get_cat_stats("RACE_FACTOR", "Race/Ethnicity", "Non-Hispanic Asian", "NH Asian"),
    get_cat_stats("RACE_FACTOR", "Race/Ethnicity", "Other / Multiracial", "Other/Multiple"),
    get_cat_stats("EDU_FACTOR", "Education", "Less than High School", "Less than High School"),
    get_cat_stats("EDU_FACTOR", "Education", "High School / GED", "High School/GED"),
    get_cat_stats("EDU_FACTOR", "Education", "Associate / Technical Degree", "Other Degree / Associate"),
    get_cat_stats("EDU_FACTOR", "Education", "Bachelor's Degree or Higher", "Bachelor or Higher"),
    get_cat_stats("POVERTY_FACTOR", "Family Income (% FPL)", "Poor (<100% FPL)", "Poor"),
    get_cat_stats("POVERTY_FACTOR", "Family Income (% FPL)", "Near Poor (100-124% FPL)", "Near Poor"),
    get_cat_stats("POVERTY_FACTOR", "Family Income (% FPL)", "Low Income (125-199% FPL)", "Low Income"),
    get_cat_stats("POVERTY_FACTOR", "Family Income (% FPL)", "Middle Income (200-399% FPL)", "Middle Income"),
    get_cat_stats("POVERTY_FACTOR", "Family Income (% FPL)", "High Income (>=400% FPL)", "High Income"),
    get_cat_stats("INSURANCE_FACTOR", "Health Insurance", "Private", "Private"),
    get_cat_stats("INSURANCE_FACTOR", "Health Insurance", "Public Only (Medicare/Medicaid)", "Public Only"),
    get_cat_stats("INSURANCE_FACTOR", "Health Insurance", "Uninsured", "Uninsured"),
    get_cat_stats("REGION_FACTOR", "Census Region", "Northeast", "Northeast"),
    get_cat_stats("REGION_FACTOR", "Census Region", "Midwest", "Midwest"),
    get_cat_stats("REGION_FACTOR", "Census Region", "South", "South"),
    get_cat_stats("REGION_FACTOR", "Census Region", "West", "West"),
    get_cat_stats("USUAL_CARE", "Healthcare Access", "Has Usual Source of Care", 1),
    get_cat_stats("SMOKER_FACTOR", "Smoking Status", "Non-Smoker", "Non-Smoker"),
    get_cat_stats("SMOKER_FACTOR", "Smoking Status", "Current Smoker", "Current Smoker"),
    get_cat_stats("SMOKER_FACTOR", "Smoking Status", "SAQ Non-Respondent", "Missing / SAQ Non-Respondent"),
    get_cat_stats("BMI_FACTOR", "BMI Category", "Normal Weight (<25 kg/m2)", "Normal (<25)"),
    get_cat_stats("BMI_FACTOR", "BMI Category", "Overweight (25-29.9 kg/m2)", "Overweight (25-29.9)"),
    get_cat_stats("BMI_FACTOR", "BMI Category", "Obese (>=30 kg/m2)", "Obese (>=30)"),
    get_cat_stats("BMI_FACTOR", "BMI Category", "SAQ Non-Respondent", "Missing / SAQ Non-Respondent"),
    get_cat_stats("FAIR_POOR_HEALTH", "Perceived Health", "Fair or Poor General Health", 1),
    get_cat_stats("FAIR_POOR_MENTAL", "Perceived Health", "Fair or Poor Mental Health", 1),
    get_cat_stats("DX_CAD", "Comorbidities", "Coronary Artery Disease (CAD)", 1),
    get_cat_stats("DX_MI", "Comorbidities", "Prior Myocardial Infarction", 1),
    get_cat_stats("DX_STROKE", "Comorbidities", "Prior Stroke / TIA", 1),
    get_cat_stats("DX_DIABETES", "Comorbidities", "Diabetes Mellitus", 1),
    get_cat_stats("DX_OTHER_HEART", "Comorbidities", "Other Heart Disease / Angina", 1),
    get_cat_stats("DX_COPD", "Comorbidities", "COPD / Emphysema", 1),
    get_cat_stats("DX_CANCER", "Comorbidities", "History of Cancer", 1),
    get_cat_stats("DX_ASTHMA", "Comorbidities", "Diagnosed Asthma", 1),
    get_cat_stats("DX_ARTHRITIS", "Comorbidities", "Diagnosed Arthritis", 1),
    get_cont_stats("CCI_SCORE", "Charlson Comorbidity Index"),
    get_cat_stats("BASELINE_HOSPITALIZATION", "Baseline Utilization (Year 1)", "Inpatient Hospitalization (>=1 stay)", 1),
    get_cat_stats("BASELINE_ED_VISIT", "Baseline Utilization (Year 1)", "Emergency Department Visit (>=1 visit)", 1),
    get_cat_stats("MED_ACE_ARB", "Concomitant Medications (Year 1)", "ACE Inhibitor or ARB", 1),
    get_cat_stats("MED_BETA_BLOCKER", "Concomitant Medications (Year 1)", "Beta-Blocker", 1),
    get_cat_stats("MED_CCB", "Concomitant Medications (Year 1)", "Calcium Channel Blocker (CCB)", 1),
    get_cat_stats("MED_DIURETIC", "Concomitant Medications (Year 1)", "Diuretic", 1),
    get_cat_stats("MED_ANTIDIABETIC", "Concomitant Medications (Year 1)", "Antidiabetic Medication", 1),
    get_cat_stats("MED_ANTIPLATELET", "Concomitant Medications (Year 1)", "Antiplatelet / Aspirin", 1)
  )
  write.csv(full_table1, file.path(results_dir, "table1_comprehensive_baseline.csv"), row.names = FALSE)
  message("Saved Table 1 Comprehensive to Results/table1_comprehensive_baseline.csv.")
}

#' Step 3: Generates Table 2 (Comparative Estimators Table)
message("Step 3: Compiling Table 2 (Comparative Causal Estimators)...")
table2_df <- estimates_obj$comparison_table

formatted_table2 <- table2_df %>%
  mutate(
    Estimate_Display = sprintf("%.4f", Estimate),
    CI_95_Display    = sprintf("[%.4f, %.4f]", SE_or_CI_Low, CI_High),
    p_value_Display  = if_else(p_value < 0.001, "< 0.001", sprintf("%.3f", p_value))
  ) %>%
  select(Method, Estimand, Estimate_Display, CI_95_Display, p_value_Display)

write.csv(formatted_table2, file.path(results_dir, "table2_causal_comparison_formatted.csv"), row.names = FALSE)
message("Saved formatted Table 2 to Results/table2_causal_comparison_formatted.csv.")

#' Step 4: Computes E-value Sensitivity Analysis (Table 3)
message("Step 4: Computing E-value for unmeasured confounding sensitivity...")

# Computes E-value for causal risk ratio
aipw_res <- estimates_obj$aipw_results
rr_point <- aipw_res$rr

# Converts ATE confidence interval bounds to Risk Ratio scale
rr_lower <- (aipw_res$e_y0 + aipw_res$ci[1]) / aipw_res$e_y0
rr_upper <- (aipw_res$e_y0 + aipw_res$ci[2]) / aipw_res$e_y0

evalue_res <- evalues.RR(est = rr_point, lo = rr_lower, hi = rr_upper)
evalue_protective <- evalues.RR(est = rr_point, lo = rr_lower, hi = rr_upper, true = 0.80)

val_point <- as.numeric(evalue_res["E-values", "point"])
val_lower <- as.numeric(evalue_res["E-values", "lower"])
val_prot  <- as.numeric(evalue_protective["E-values", "point"])

table3_evalue <- tibble(
  Metric = c("Causal Point Estimate (Risk Ratio)",
             "E-value for Observed Point Estimate",
             "E-value for 95% Confidence Interval Bound",
             "Hypothetical Benchmark Protective RR",
             "E-value Required to Shift Observed RR to 0.80"),
  Value = c(
    sprintf("%.4f", rr_point),
    sprintf("%.2f", val_point),
    sprintf("%.2f", val_lower),
    "0.80",
    sprintf("%.2f", val_prot)
  ),
  Interpretation = c(
    "Doubly robust causal risk ratio comparing statin therapy vs control.",
    "Minimum relative risk an unmeasured confounder must have with both treatment and outcome to fully explain away the point estimate.",
    "Minimum confounder strength to move the confidence interval to include the null.",
    "Clinical trial benchmark of expected 15-20% relative risk reduction.",
    "Minimum confounder association needed to explain a discrepancy with a true 20% protective effect."
  )
)

write.csv(table3_evalue, file.path(results_dir, "table3_sensitivity_evalue.csv"), row.names = FALSE)
message("Saved Table 3 to Results/table3_sensitivity_evalue.csv.")

message("\n=======================================================")
message("SUMMARY OF GENERATED TABLES & ARTIFACTS:")
message("1. Table 1 (Baseline Characteristics): Results/table1_baseline_characteristics.csv")
message("2. Table 2 (Estimator Comparisons):     Results/table2_causal_comparison_formatted.csv")
message("3. Table 3 (E-value Sensitivity):       Results/table3_sensitivity_evalue.csv")
message("4. Figure 1 (Love Plot):                Results/figure1_love_plot.png")
message("5. Figure 2 (Overlap Density Plot):     Results/figure2_propensity_overlap.png")
message("=======================================================\n")
