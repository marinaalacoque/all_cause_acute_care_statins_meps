# Causal AI for Health Research (GMS 7858)
## Estimating the Causal Effect of Statin Therapy on 1-Year Inpatient Hospitalization and ED Visit Risk Among Adults With Hypertension and Hypercholesterolemia: An Augmented Inverse Probability Weighting Approach Using MEPS, 2021–2024

**Authors:** Marina Alacoque & Shreya Dhungana  
**Institution:** Department of Health Outcomes and Biomedical Informatics, University of Florida  
**Course:** GMS 7858 - Causal AI for Health Research (Fall 2026)  

---

## 1. Project Overview

This study investigates whether baseline statin therapy reduces the 1-year risk of all-cause acute healthcare utilization (inpatient hospitalization or emergency department visit) among non-institutionalized US adults with co-occurring hypertension and hypercholesterolemia. 

We emulated a target trial using pooled longitudinal panels from the Medical Expenditure Panel Survey (MEPS, Panels 26–28; 2021–2024). Causal effects are estimated using **Augmented Inverse Probability Weighting (AIPW)** with nuisance functions estimated via **Elastic Net** ($\alpha = 0.5$) and 5-fold cross-fitting clustered at the household level to prevent data leakage. Survey weights and complex survey design variables (PSUs and strata) are incorporated to yield population-representative average treatment effects (PATE).

---

## 2. Repository Structure & Execution Sequence

All scripts use portable relative paths and execute across Windows, macOS, and Linux without modification.

| Order | Script | Description | Primary Output(s) |
| :---: | :--- | :--- | :--- |
| **00** | `00_setup_environment.R` | Detects project root, configures relative directories, installs CRAN dependencies, and sets survey options (`survey.lonely.psu = "adjust"`). | Environment configuration |
| **01** | `01_download_meps.R` | Downloads and unzips public use data files directly from the AHRQ MEPS repository. | `Data/long_files/`, `Data/presc_files/`, etc. |
| **02** | `02_cohort_builder.R` | Ingests longitudinal panels, links baseline prescribed medicines, applies target trial eligibility criteria ($N = 4,542$), and constructs the 1-year acute outcome ($Y$). | `Data/cohort_raw.rds` |
| **03** | `03_feature_engineering.R` | Cleans 47 baseline covariates, handles SAQ missingness via missingness indicators, and derives Charlson Comorbidity Index scores. | `Data/analytic_cohort.rds` |
| **04** | `04_causal_diagnostics.R` | Fits regularized propensity score models, assesses common support/positivity, and evaluates covariate balance before and after weighting. | `Results/figure1_love_plot.png`<br>`Results/figure2_propensity_overlap.png`<br>`Results/table_balance_smd.csv`<br>`Data/analytic_cohort_with_ps.rds` |
| **05** | `05_aipw_estimator.R` | **Master Causal Estimation Pipeline:** Executes household-isolated 5-fold cross-fitted AIPW with complex survey variance, fits comparator models (Crude, Logistic, IPW), and runs SuperLearner sensitivity analysis. | `Results/causal_estimates.rds`<br>`Results/table2_estimator_comparison.csv`<br>`Results/table_aipw_ate.csv` |
| **06** | `06_report_generator.R` | Formats publication-ready tables: Table 1 (Baseline Characteristics), Table 2 (Comparative Estimators), and Table 3 (E-values). | `Results/table1_baseline_characteristics.csv`<br>`Results/table2_causal_comparison_formatted.csv`<br>`Results/table3_sensitivity_evalue.csv` |
| **—** | `generate_forest_plot.py` | Generates high-resolution forest plot illustrating comparative estimator performance. | `Results/figure3_estimator_forest_plot.png` |

---

## 3. Associated Datasets & Data References

The analysis utilizes 15 publicly available datasets from the **Medical Expenditure Panel Survey (MEPS)**, administered by the Agency for Healthcare Research and Quality (AHRQ). All files can be automatically fetched using `01_download_meps.R` or downloaded directly from the official AHRQ portal:

* **Official MEPS Data Portal:** [https://meps.ahrq.gov/mepsweb/data_stats/download_data_files.jsp](https://meps.ahrq.gov/mepsweb/data_stats/download_data_files.jsp)

### A. Longitudinal Cohort Files
These files track participants across 5 interview rounds over 2 calendar years, providing longitudinal survey weights (`LONGWT`), primary sampling units (`VARPSU`), strata (`VARSTR`), and round-specific health utilization.
* **Panel 26 (2021–2022):** Public Use File **HC-244** (`h244dta.zip`)  
  *URL:* `https://meps.ahrq.gov/mepsweb/data_files/pufs/h244/h244dta.zip`
* **Panel 27 (2022–2023):** Public Use File **HC-252** (`h252dta.zip`)  
  *URL:* `https://meps.ahrq.gov/mepsweb/data_files/pufs/h252/h252dta.zip`
* **Panel 28 (2023–2024):** Public Use File **HC-257** (`h257dta.zip`)  
  *URL:* `https://meps.ahrq.gov/mepsweb/data_files/pufs/h257/h257dta.zip`

### B. Baseline Prescribed Medicines Files (Year 1 Exposure & Comedications)
These files record all prescription fills during the baseline year. Statin therapy is identified via Multum therapeutic class 173 and generic chemical names (atorvastatin, rosuvastatin, simvastatin, pravastatin, lovastatin, fluvastatin, pitavastatin). Baseline cardiovascular comedications (ACE inhibitors, ARBs, beta-blockers, CCBs, diuretics, antiplatelets, antidiabetics) are also extracted.
* **2021 Prescribed Medicines:** Public Use File **HC-229A** (`h229adta.zip`)  
  *URL:* `https://meps.ahrq.gov/mepsweb/data_files/pufs/h229a/h229adta.zip`
* **2022 Prescribed Medicines:** Public Use File **HC-239A** (`h239adta.zip`)  
  *URL:* `https://meps.ahrq.gov/mepsweb/data_files/pufs/h239a/h239adta.zip`
* **2023 Prescribed Medicines:** Public Use File **HC-248A** (`h248adta.zip`)  
  *URL:* `https://meps.ahrq.gov/mepsweb/data_files/pufs/h248a/h248adta.zip`

### C. Baseline Medical Conditions Files (Year 1 Comorbidities)
These files capture clinically diagnosed chronic conditions, linked via person identifiers (`DUPERSID`).
* **2021 Medical Conditions:** Public Use File **HC-231** (`h231dta.zip`)  
  *URL:* `https://meps.ahrq.gov/mepsweb/data_files/pufs/h231/h231dta.zip`
* **2022 Medical Conditions:** Public Use File **HC-241** (`h241dta.zip`)  
  *URL:* `https://meps.ahrq.gov/mepsweb/data_files/pufs/h241/h241dta.zip`
* **2023 Medical Conditions:** Public Use File **HC-249** (`h249dta.zip`)  
  *URL:* `https://meps.ahrq.gov/mepsweb/data_files/pufs/h249/h249dta.zip`

### D. Follow-up Acute Healthcare Utilization Files (Year 2 Outcomes)
Used to construct the primary binary composite outcome: $\ge 1$ inpatient stay (`IPDISY2 > 0`) or $\ge 1$ emergency department visit (`ERTOTY2 > 0`) in Year 2.
* **Inpatient Stays:**
  * 2022: Public Use File **HC-239D** (`h239ddta.zip`)
  * 2023: Public Use File **HC-248D** (`h248ddta.zip`)
  * 2024: Public Use File **HC-254D** (`h254ddta.zip`)
* **Emergency Department Visits:**
  * 2022: Public Use File **HC-239E** (`h239edta.zip`)
  * 2023: Public Use File **HC-248E** (`h248edta.zip`)
  * 2024: Public Use File **HC-254E** (`h254edta.zip`)

### E. Processed Analytic Datasets (Stored in `Data/`)
For immediate computational reproduction without re-downloading raw files:
* `Data/cohort_raw.rds`: Filtered cohort meeting eligibility criteria ($N = 4,542$).
* `Data/analytic_cohort.rds`: Processed cohort with standardized covariates and comorbidity indicators.
* `Data/analytic_cohort_with_ps.rds`: Cohort with appended propensity scores and stabilized survey weights.

---

## 4. Software Dependencies & Requirements

* **R (version $\ge$ 4.2.0)**
  * Core libraries: `tidyverse`, `haven`, `survey`, `glmnet`, `cobalt`, `EValue`, `AIPW`, `SuperLearner`
* **Python (version $\ge$ 3.8)** *(optional, for forest plot rendering)*
  * Libraries: `matplotlib`, `numpy`, `pandas`, `python-docx`

All R dependencies are automatically checked and installed upon sourcing `00_setup_environment.R`.

---

## 5. How to Run the Pipeline

### In RStudio:
1. Open the project by double-clicking `Project Causal AI.Rproj`.
2. Run scripts sequentially from `00_setup_environment.R` to `06_report_generator.R`.

### From Terminal:
```bash
Rscript 00_setup_environment.R
Rscript 02_cohort_builder.R
Rscript 03_feature_engineering.R
Rscript 04_causal_diagnostics.R
Rscript 05_aipw_estimator.R
Rscript 06_report_generator.R
```
