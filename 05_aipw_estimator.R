#' ==============================================================================
#' Script: 05_aipw_estimator.R
#' Description: Causal effect estimation pipeline:
#'              Part 1: Primary survey-weighted augmented inverse probability 
#'                      weighting (AIPW) with household-isolated cross-fitting,
#'                      complex survey variance, and benchmark comparators.
#'              Part 2: Sensitivity analysis via SuperLearner ensemble 
#'                      machine learning (SL.mean, SL.glm, SL.glmnet).
#' Authors: Marina Alacoque, Shreya Dhungana
#' Course: GMS 7858 - Causal AI for Health Research
#' ==============================================================================

library(tidyverse)
library(survey)
library(glmnet)
library(AIPW)
library(SuperLearner)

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

message("Step 1: Ingesting clean analytic cohort for causal effect estimation...")
cohort <- readRDS(file.path(base_dir, "analytic_cohort_with_ps.rds"))
message(sprintf("Loaded cohort: N = %d; treated (A=1) = %d; control (A=0) = %d; events (Y=1) = %d.",
                nrow(cohort), sum(cohort$A == 1), sum(cohort$A == 0), sum(cohort$Y == 1)))

#' Defines baseline confounding adjustment set
covariate_names <- c(
  "AGE", "AGE_CAT", "SEX_FACTOR", "RACE_FACTOR", "EDU_FACTOR", "POVERTY_FACTOR", 
  "INSURANCE_FACTOR", "REGION_FACTOR", "USUAL_CARE", "SMOKER_FACTOR", "BMI_FACTOR",
  "FAIR_POOR_HEALTH", "FAIR_POOR_MENTAL", "DX_CAD", "DX_MI", "DX_STROKE", 
  "DX_DIABETES", "DX_OTHER_HEART", "DX_COPD", "DX_CANCER", "DX_ASTHMA", "DX_ARTHRITIS",
  "BASELINE_HOSPITALIZATION", "BASELINE_ED_VISIT", 
  "MED_ACE_ARB", "MED_BETA_BLOCKER", "MED_CCB", 
  "MED_DIURETIC", "MED_ANTIDIABETIC", "MED_ANTIPLATELET"
)

# Constructs design matrix for nuisance modeling
model_formula <- as.formula(paste("~", paste(covariate_names, collapse = " + "), "- 1"))
x_matrix <- model.matrix(model_formula, data = cohort)
a_vector <- cohort$A
y_vector <- cohort$Y
w_vector <- cohort$ANALWT

# Establishes AHRQ complex survey design variables
cohort$STRATA_ID <- interaction(cohort$PANEL, cohort$VARSTR, drop = TRUE)
options(survey.lonely.psu = "adjust")

svy_design <- svydesign(
  ids     = ~VARPSU,
  strata  = ~STRATA_ID,
  weights = ~ANALWT,
  nest    = TRUE,
  data    = cohort
)

#' ==============================================================================
#' PART 1: PRIMARY ANALYSIS - SURVEY-WEIGHTED DOUBLY ROBUST AIPW ESTIMATOR
#' ==============================================================================
message("\n--- PART 1: PRIMARY DESIGN-AWARE CROSS-FITTED AIPW ---")
message("Step 1.1: Enforcing household-level cluster isolation in cross-fitting (preventing DUID leakage)...")

set.seed(42)
n_splits <- 5
unique_households <- unique(cohort$HOUSEHOLD_ID)

household_df <- tibble(
  HOUSEHOLD_ID = sample(unique_households),
  .fold = rep(1:n_splits, length.out = length(unique_households))
)

cohort <- cohort %>%
  select(-any_of(".fold")) %>%
  left_join(household_df, by = "HOUSEHOLD_ID")

# Prepares vectors for out-of-fold nuisance predictions
n_obs   <- nrow(cohort)
e_hat   <- numeric(n_obs)
mu0_hat <- numeric(n_obs)
mu1_hat <- numeric(n_obs)

message("Step 1.2: Fitting regularized nuisance functions out-of-fold...")
for (k in 1:n_splits) {
  train_idx <- which(cohort$.fold != k)
  val_idx   <- which(cohort$.fold == k)
  
  x_tr <- x_matrix[train_idx, ]
  x_va <- x_matrix[val_idx, ]
  a_tr <- a_vector[train_idx]
  y_tr <- y_vector[train_idx]
  w_tr <- w_vector[train_idx]
  
  # A. Propensity score model e(X) fit on training fold with Elastic Net regularization
  cv_prop_k <- cv.glmnet(
    x = x_tr, 
    y = a_tr, 
    weights = w_tr, 
    family = "binomial", 
    alpha = 0.5, 
    nfolds = 5
  )
  e_hat[val_idx] <- as.numeric(predict(cv_prop_k, newx = x_va, s = "lambda.min", type = "response"))
  
  # B. Outcome model for control group (A = 0)
  ctrl_idx <- which(a_tr == 0)
  cv_out0_k <- cv.glmnet(
    x = x_tr[ctrl_idx, ], 
    y = y_tr[ctrl_idx], 
    weights = w_tr[ctrl_idx], 
    family = "binomial", 
    alpha = 0.5, 
    nfolds = 5
  )
  mu0_hat[val_idx] <- as.numeric(predict(cv_out0_k, newx = x_va, s = "lambda.min", type = "response"))
  
  # C. Outcome model for treated group (A = 1)
  treat_idx <- which(a_tr == 1)
  cv_out1_k <- cv.glmnet(
    x = x_tr[treat_idx, ], 
    y = y_tr[treat_idx], 
    weights = w_tr[treat_idx], 
    family = "binomial", 
    alpha = 0.5, 
    nfolds = 5
  )
  mu1_hat[val_idx] <- as.numeric(predict(cv_out1_k, newx = x_va, s = "lambda.min", type = "response"))
}

# Enforces positivity via common support trimming [0.01, 0.99]
e_hat <- pmin(pmax(e_hat, 0.01), 0.99)

# Computes uncentered doubly robust influence functions (pseudo-outcomes)
gamma_1 <- mu1_hat + (a_vector * (y_vector - mu1_hat)) / e_hat
gamma_0 <- mu0_hat + ((1 - a_vector) * (y_vector - mu0_hat)) / (1 - e_hat)
tau_i   <- gamma_1 - gamma_0

cohort <- cohort %>%
  mutate(
    E_HAT_CV   = e_hat,
    MU0_HAT_CV = mu0_hat,
    MU1_HAT_CV = mu1_hat,
    GAMMA_1    = gamma_1,
    GAMMA_0    = gamma_0,
    TAU_I      = tau_i
  )

# Updates survey design with newly computed pseudo-outcomes
svy_design <- svydesign(
  ids     = ~VARPSU,
  strata  = ~STRATA_ID,
  weights = ~ANALWT,
  nest    = TRUE,
  data    = cohort
)

# Estimates survey-weighted doubly robust causal metrics
ate_svy <- svymean(~TAU_I, design = svy_design)
e_y1    <- svymean(~GAMMA_1, design = svy_design)
e_y0    <- svymean(~GAMMA_0, design = svy_design)

ate_point <- as.numeric(coef(ate_svy))
ate_se    <- as.numeric(SE(ate_svy))
ci_lower  <- ate_point - 1.96 * ate_se
ci_upper  <- ate_point + 1.96 * ate_se
p_val     <- 2 * (1 - pnorm(abs(ate_point / ate_se)))

risk_treat   <- as.numeric(coef(e_y1))
risk_control <- as.numeric(coef(e_y0))
risk_ratio   <- risk_treat / risk_control
risk_diff    <- ate_point
nnt          <- if_else(risk_diff < 0, 1 / abs(risk_diff), NA_real_)

message("\n=======================================================")
message("PRIMARY CAUSAL INFERENCE RESULTS (AIPW / DOUBLY ROBUST):")
message(sprintf("Counterfactual Risk under Statin Treatment  E[Y(1)]: %.4f (%.2f%%)", risk_treat, risk_treat * 100))
message(sprintf("Counterfactual Risk under Control (No Statin) E[Y(0)]: %.4f (%.2f%%)", risk_control, risk_control * 100))
message(sprintf("Average Treatment Effect (ATE / Risk Difference):    %.4f (%.2f%%)", ate_point, ate_point * 100))
message(sprintf("Design-Based Standard Error (SE):                   %.4f", ate_se))
message(sprintf("95%% Confidence Interval:                             [%.4f, %.4f]", ci_lower, ci_upper))
message(sprintf("p-value:                                             %.4e", p_val))
message(sprintf("Causal Risk Ratio (RR):                              %.4f", risk_ratio))
message("=======================================================\n")

#' Step 1.3: Fits benchmark comparator models for Table 2
message("Step 1.3: Fitting benchmark comparator models for Table 2...")

# 1. Unadjusted Survey-Weighted Risk Difference
unadj_glm <- svyglm(Y ~ A, design = svy_design, family = gaussian())
unadj_ate <- as.numeric(coef(unadj_glm)[["A"]])
unadj_se  <- as.numeric(SE(unadj_glm)[["A"]])

# 2. Multivariable Logistic Regression
multi_formula <- as.formula(paste("Y ~ A +", paste(covariate_names, collapse = " + ")))
multi_glm <- svyglm(multi_formula, design = svy_design, family = quasibinomial())
multi_or  <- as.numeric(exp(coef(multi_glm)[["A"]]))
multi_ci_mat <- exp(confint(multi_glm, parm = "A"))
multi_ci_low <- as.numeric(multi_ci_mat[1, 1])
multi_ci_upp <- as.numeric(multi_ci_mat[1, 2])

# 3. Survey-Weighted IPW Estimator (with stabilized weights)
cohort <- cohort %>%
  mutate(
    P_TREAT = mean(A),
    IPW_STABILIZED = if_else(A == 1, P_TREAT / E_HAT_CV, (1 - P_TREAT) / (1 - E_HAT_CV)),
    TOTAL_IPW_WEIGHT = IPW_STABILIZED * ANALWT
  )

ipw_design <- svydesign(
  ids     = ~VARPSU,
  strata  = ~STRATA_ID,
  weights = ~TOTAL_IPW_WEIGHT,
  nest    = TRUE,
  data    = cohort
)
ipw_glm <- svyglm(Y ~ A, design = ipw_design, family = gaussian())
ipw_ate <- as.numeric(coef(ipw_glm)[["A"]])
ipw_se  <- as.numeric(SE(ipw_glm)[["A"]])

# Compiles Table 2
comparison_table <- tibble(
  Method = c("1. Unadjusted (Crude)", 
             "2. Multivariable Logistic Adjustment", 
             "3. Inverse Probability Weighting (IPW)", 
             "4. Augmented IPW (AIPW / Doubly Robust) [Primary]"),
  Estimand = c("Risk Difference", "Odds Ratio", "Risk Difference", "Risk Difference (ATE)"),
  Estimate = c(unadj_ate, multi_or, ipw_ate, ate_point),
  SE_or_CI_Low = c(unadj_ate - 1.96 * unadj_se, multi_ci_low, ipw_ate - 1.96 * ipw_se, ci_lower),
  CI_High      = c(unadj_ate + 1.96 * unadj_se, multi_ci_upp, ipw_ate + 1.96 * ipw_se, ci_upper),
  p_value      = c(2 * (1 - pnorm(abs(unadj_ate / unadj_se))),
                   summary(multi_glm)$coefficients["A", "Pr(>|t|)"],
                   2 * (1 - pnorm(abs(ipw_ate / ipw_se))),
                   p_val)
)

print(as.data.frame(comparison_table))

#' ==============================================================================
#' PART 2: SENSITIVITY & CAUSAL AI TRIANGULATION (SUPERLEARNER ENSEMBLE)
#' ==============================================================================
message("\n--- PART 2: SENSITIVITY ANALYSIS VIA SUPERLEARNER (AIPW PACKAGE) ---")
message("Fitting ensemble machine learning nuisance models (SL.mean, SL.glm, SL.glmnet)...")

set.seed(42)
sl_lib <- c("SL.mean", "SL.glm", "SL.glmnet")

aipw_fit <- AIPW$new(
  Y = y_vector, 
  A = a_vector,
  W = as.data.frame(x_matrix),
  Q.SL.library = sl_lib,
  g.SL.library = sl_lib,
  k_split = 10,
  verbose = FALSE
)
aipw_fit$fit()$summary(g.bound = c(0.01, 0.99))

sl_ate <- aipw_fit$result["Risk Difference", "Estimate"]
sl_se  <- aipw_fit$result["Risk Difference", "SE"]
sl_lcl <- aipw_fit$result["Risk Difference", "95% LCL"]
sl_ucl <- aipw_fit$result["Risk Difference", "95% UCL"]
sl_p   <- 2 * (1 - pnorm(abs(sl_ate / sl_se)))

# Unweighted cluster-robust manual AIPW for direct contrast (SATE vs PATE)
ate_unw  <- mean(cohort$TAU_I)
hh_means <- cohort %>% 
  group_by(HOUSEHOLD_ID) %>% 
  summarise(s = sum(TAU_I - ate_unw), .groups = "drop")
se_unw   <- sqrt(sum(hh_means$s^2)) / nrow(cohort)

message("\n=======================================================")
message("SENSITIVITY ESTIMATES (SUPERLEARNER & UNWEIGHTED CONTRASTS):")
message(sprintf("AIPW pkg (SuperLearner Ensemble, Unweighted): ATE = %.4f (95%% CI: %.4f, %.4f), p = %.3f",
                sl_ate, sl_lcl, sl_ucl, sl_p))
message(sprintf("Manual AIPW (Unweighted, Cluster-Robust SE): ATE = %.4f (95%% CI: %.4f, %.4f)",
                ate_unw, ate_unw - 1.96 * se_unw, ate_unw + 1.96 * se_unw))
message("=======================================================\n")

# Sensitivity results table
p_unw <- 2 * (1 - pnorm(abs(ate_unw / se_unw)))

sensitivity_table <- tibble(
  Specification = c(
    "Primary: Survey-Weighted AIPW (Elastic Net + Taylor Survey)",
    "Sensitivity 1: AIPW pkg + SuperLearner Ensemble (Unweighted)",
    "Sensitivity 2: Manual AIPW (Unweighted + Cluster-Robust SE)"
  ),
  Target_Estimand = c("Population ATE (PATE)", "Sample ATE (SATE)", "Sample ATE (SATE)"),
  ATE = c(ate_point, sl_ate, ate_unw),
  SE = c(ate_se, sl_se, se_unw),
  CI_95_Lower = c(ci_lower, sl_lcl, ate_unw - 1.96 * se_unw),
  CI_95_Upper = c(ci_upper, sl_ucl, ate_unw + 1.96 * se_unw),
  p_value = c(p_val, sl_p, p_unw)
)

#' ==============================================================================
#' EXPORTS UNIFIED CAUSAL INFERENCE ARTIFACTS
#' ==============================================================================
message("Exporting finalized estimation objects to disk...")

saveRDS(list(
  aipw_results = list(
    ate = ate_point, se = ate_se, ci = c(ci_lower, ci_upper), p = p_val,
    e_y1 = risk_treat, e_y0 = risk_control, rr = risk_ratio, nnt = nnt
  ),
  comparison_table = comparison_table,
  sensitivity_table = sensitivity_table,
  superlearner_results = list(ate = sl_ate, se = sl_se, lcl = sl_lcl, ucl = sl_ucl, p = sl_p),
  cohort_with_nuisance = cohort
), file = file.path(results_dir, "causal_estimates.rds"))

write.csv(comparison_table, file.path(results_dir, "table2_estimator_comparison.csv"), row.names = FALSE)
write.csv(sensitivity_table, file.path(results_dir, "table_aipw_ate.csv"), row.names = FALSE)

message("Completed master AIPW estimation pipeline successfully.")
