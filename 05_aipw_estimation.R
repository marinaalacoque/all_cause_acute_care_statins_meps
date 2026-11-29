#' ==============================================================================
#' Script: 05_aipw_estimation.R
#' Description: AIPW estimation of statin therapy on acute utilization:
#'              Part A: AIPW package with SuperLearner (cross-fitted, unweighted).
#'              Part B: Cross-fitted AIPW with household-grouped folds and
#'                      survey-design-based variance.
#' Authors: Shreya Dhungana, Marina Alacoque
#' Course: GMS 7858 - Causal AI for Health Research
#' ==============================================================================

# install.packages(c("AIPW", "SuperLearner", "glmnet", "survey", "tidyverse"))
library(tidyverse)
library(glmnet)
library(survey)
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

#' Step 1: Loads the analytic cohort (output of 04_causal_diagnostics.R)
cohort <- readRDS(file.path(base_dir, "analytic_cohort_with_ps.rds"))
message(sprintf("Loaded cohort: N = %d; treated = %d; events = %d.",
                nrow(cohort), sum(cohort$A), sum(cohort$Y)))

covariate_names <- c(
  "AGE", "SEX_FACTOR", "RACE_FACTOR", "EDU_FACTOR", "POVERTY_FACTOR",
  "INSURANCE_FACTOR", "REGION_FACTOR", "USUAL_CARE", "SMOKER_FACTOR", "BMI_FACTOR",
  "FAIR_POOR_HEALTH", "FAIR_POOR_MENTAL", "DX_CAD", "DX_MI", "DX_STROKE",
  "DX_DIABETES", "DX_OTHER_HEART", "CCI_SCORE", "BASELINE_HOSPITALIZATION",
  "BASELINE_ED_VISIT", "MED_ACE_ARB", "MED_BETA_BLOCKER", "MED_CCB",
  "MED_DIURETIC", "MED_ANTIDIABETIC", "MED_ANTIPLATELET"
)

X <- model.matrix(as.formula(paste("~", paste(covariate_names, collapse = " + "), "- 1")),
                  data = cohort)
A <- cohort$A
Y <- cohort$Y

#' Step 2: Checks propensity score overlap between A = 1 and A = 0
message("Step 2: Checking propensity score overlap...")
ps_summary <- cohort %>%
  group_by(A) %>%
  summarise(Min = min(E_HAT), P01 = quantile(E_HAT, 0.01), Median = median(E_HAT),
            P99 = quantile(E_HAT, 0.99), Max = max(E_HAT), .groups = "drop")
print(as.data.frame(ps_summary))
message(sprintf("Share of subjects with PS < 0.05 or > 0.95: %.2f%%",
                100 * mean(cohort$E_HAT < 0.05 | cohort$E_HAT > 0.95)))
# Overlap density plot was already saved as Figure 2 in script 04.

#' ==============================================================================
#' PART A: AIPW package (SuperLearner, 10-fold cross-fitting)
#' ==============================================================================
message("Part A: Fitting AIPW with SuperLearner...")
set.seed(42)
sl_lib <- c("SL.mean", "SL.glm", "SL.glmnet")

aipw_fit <- AIPW$new(
  Y = Y, A = A,
  W = as.data.frame(X),
  Q.SL.library = sl_lib,   # outcome model Q(A, X) = E[Y | A, X]
  g.SL.library = sl_lib,   # propensity model g(X)  = P(A = 1 | X)
  k_split = 10,
  verbose = FALSE
)
aipw_fit$fit()$summary(g.bound = c(0.01, 0.99))  # truncates PS at [0.01, 0.99]

print(aipw_fit$result)    # Risk Difference = ATE on the probability scale
aipw_fit$plot.p_score()   # overlap plot of estimated PS by arm
aipw_fit$plot.ip_weights()

#' ==============================================================================
#' PART B: Manual cross-fitted AIPW (household folds + survey design variance)
#' ==============================================================================
message("Part B: Manual cross-fitted AIPW with household-grouped folds...")
set.seed(42)
K <- 10
hh_ids   <- unique(cohort$HOUSEHOLD_ID)
hh_fold  <- sample(rep(1:K, length.out = length(hh_ids)))
fold_id  <- hh_fold[match(cohort$HOUSEHOLD_ID, hh_ids)]

e_hat   <- numeric(nrow(cohort))
mu1_hat <- numeric(nrow(cohort))
mu0_hat <- numeric(nrow(cohort))

for (k in 1:K) {
  tr <- fold_id != k
  te <- fold_id == k
  
  # Propensity model: ridge logistic regression (same as script 04)
  cv_e <- cv.glmnet(X[tr, ], A[tr], family = "binomial", alpha = 0,
                    weights = cohort$ANALWT[tr], nfolds = 5)
  e_hat[te] <- as.numeric(predict(cv_e, X[te, ], s = "lambda.1se", type = "response"))
  
  # Outcome models: lasso logistic regression fit separately within each arm
  idx1 <- tr & A == 1
  idx0 <- tr & A == 0
  cv_m1 <- cv.glmnet(X[idx1, ], Y[idx1], family = "binomial", alpha = 1,
                     weights = cohort$ANALWT[idx1], nfolds = 5)
  cv_m0 <- cv.glmnet(X[idx0, ], Y[idx0], family = "binomial", alpha = 1,
                     weights = cohort$ANALWT[idx0], nfolds = 5)
  mu1_hat[te] <- as.numeric(predict(cv_m1, X[te, ], s = "lambda.min", type = "response"))
  mu0_hat[te] <- as.numeric(predict(cv_m0, X[te, ], s = "lambda.min", type = "response"))
}

# Trims propensity scores to enforce positivity
e_trim <- pmin(pmax(e_hat, 0.01), 0.99)

# Efficient influence function (AIPW pseudo-outcome)
cohort$PSI <- (mu1_hat - mu0_hat) +
  A * (Y - mu1_hat) / e_trim -
  (1 - A) * (Y - mu0_hat) / (1 - e_trim)

# Survey design: strata nested within panel, PSUs nested within strata
cohort$STRATA_ID <- interaction(cohort$PANEL, cohort$VARSTR, drop = TRUE)
des <- svydesign(ids = ~VARPSU, strata = ~STRATA_ID, weights = ~ANALWT,
                 data = cohort, nest = TRUE)
options(survey.lonely.psu = "adjust")

ate_svy <- svymean(~PSI, des)
ate_est <- as.numeric(coef(ate_svy))
ate_ci  <- confint(ate_svy)

# Unweighted version with household-clustered robust SE (for comparison)
ate_unw    <- mean(cohort$PSI)
hh_means   <- cohort %>% group_by(HOUSEHOLD_ID) %>% summarise(s = sum(PSI - ate_unw), .groups = "drop")
se_unw     <- sqrt(sum(hh_means$s^2)) / nrow(cohort)

message("\n=======================================================")
message("AIPW ATE ESTIMATES (Risk Difference, statin vs no statin):")
message(sprintf("Survey-weighted (design-based): ATE = %.4f (95%% CI: %.4f, %.4f)",
                ate_est, ate_ci[1], ate_ci[2]))
message(sprintf("Unweighted (cluster-robust):    ATE = %.4f (95%% CI: %.4f, %.4f)",
                ate_unw, ate_unw - 1.96 * se_unw, ate_unw + 1.96 * se_unw))
message("=======================================================\n")

#' Step 3: Exports results and weight diagnostics
res_tbl <- tibble(
  Method   = c("AIPW pkg (SuperLearner)", "Manual AIPW, survey-weighted", "Manual AIPW, unweighted cluster-robust"),
  ATE      = c(aipw_fit$result["Risk Difference", "Estimate"], ate_est, ate_unw),
  LCL      = c(aipw_fit$result["Risk Difference", "95% LCL"], ate_ci[1], ate_unw - 1.96 * se_unw),
  UCL      = c(aipw_fit$result["Risk Difference", "95% UCL"], ate_ci[2], ate_unw + 1.96 * se_unw)
)
write.csv(res_tbl, file.path(results_dir, "table_aipw_ate.csv"), row.names = FALSE)
print(res_tbl)

message(sprintf("Max stabilized-free IPW (1/e or 1/(1-e)): %.1f",
                max(ifelse(A == 1, 1 / e_trim, 1 / (1 - e_trim)))))
message("Completed AIPW estimation.")