#' ==============================================================================
#' Script: 00_setup_environment.R
#' Description: Project setup and environment configuration.
#'              Detects project root, sets relative paths for Data and Results,
#'              creates necessary directories, verifies required packages, and
#'              defines file locator helper functions.
#' Authors: Marina Alacoque, Shreya Dhungana
#' Course: GMS 7858 - Causal AI for Health Research
#' ==============================================================================

message("Setting up project environment and relative paths...")

# 1. Locate project root directory
find_project_root <- function() {
  # Helper to test if a candidate directory is valid
  is_valid_root <- function(d) {
    if (is.null(d) || !is.character(d) || length(d) == 0 || !nzchar(d[1])) return(FALSE)
    norm_d <- tryCatch(normalizePath(d[1], winslash = "/", mustWork = FALSE), error = function(e) "")
    if (!nzchar(norm_d) || !dir.exists(norm_d)) return(FALSE)
    return(file.exists(file.path(norm_d, "00_setup_environment.R")) || 
           file.exists(file.path(norm_d, "01_download_meps.R")) ||
           file.exists(file.path(norm_d, "Project Causal AI.Rproj")))
  }

  # 1. Inspects command-line arguments when invoked via Rscript
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    script_path <- sub("^--file=", "", file_arg[1])
    cand <- dirname(normalizePath(script_path, winslash = "/", mustWork = FALSE))
    if (is_valid_root(cand)) return(cand)
    if (is_valid_root(file.path(cand, "Project Causal AI"))) {
      return(normalizePath(file.path(cand, "Project Causal AI"), winslash = "/"))
    }
  }

  # 2. Inspects execution frames if sourced from an arbitrary directory
  for (i in rev(seq_len(sys.nframe()))) {
    fr <- sys.frame(i)
    if (!is.null(fr$ofile)) {
      cand <- dirname(normalizePath(fr$ofile, winslash = "/", mustWork = FALSE))
      if (is_valid_root(cand)) return(cand)
      if (is_valid_root(file.path(cand, "Project Causal AI"))) {
        return(normalizePath(file.path(cand, "Project Causal AI"), winslash = "/"))
      }
    }
  }

  # 3. Checks if running inside an active RStudio document or project context
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    doc_path <- tryCatch(rstudioapi::getActiveDocumentContext()$path, error = function(e) "")
    if (nzchar(doc_path)) {
      cand <- dirname(normalizePath(doc_path, winslash = "/", mustWork = FALSE))
      if (is_valid_root(cand)) return(cand)
      if (is_valid_root(file.path(cand, "Project Causal AI"))) {
        return(normalizePath(file.path(cand, "Project Causal AI"), winslash = "/"))
      }
    }
    proj_path <- tryCatch(rstudioapi::getActiveProject(), error = function(e) NULL)
    if (!is.null(proj_path) && nzchar(proj_path)) {
      if (is_valid_root(proj_path)) return(normalizePath(proj_path, winslash = "/"))
      if (is_valid_root(file.path(proj_path, "Project Causal AI"))) {
        return(normalizePath(file.path(proj_path, "Project Causal AI"), winslash = "/"))
      }
    }
  }
  
  # 4. Checks current working directory and direct child 'Project Causal AI'
  curr_wd <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
  if (is_valid_root(curr_wd)) return(curr_wd)
  if (is_valid_root(file.path(curr_wd, "Project Causal AI"))) {
    return(normalizePath(file.path(curr_wd, "Project Causal AI"), winslash = "/"))
  }
  
  # 5. Checks parent directory (in case working directory is inside Data/ or Results/)
  parent_wd <- dirname(curr_wd)
  if (is_valid_root(parent_wd)) return(parent_wd)
  if (is_valid_root(file.path(parent_wd, "Project Causal AI"))) {
    return(normalizePath(file.path(parent_wd, "Project Causal AI"), winslash = "/"))
  }
  
  # 6. Checks grandparent directory
  grandparent_wd <- dirname(parent_wd)
  if (is_valid_root(file.path(grandparent_wd, "Project Causal AI"))) {
    return(normalizePath(file.path(grandparent_wd, "Project Causal AI"), winslash = "/"))
  }

  # 7. Checks if the 'here' package can resolve the root
  if (requireNamespace("here", quietly = TRUE)) {
    here_cand <- tryCatch(normalizePath(here::here(), winslash = "/", mustWork = FALSE), error = function(e) "")
    if (is_valid_root(here_cand)) return(here_cand)
    if (is_valid_root(file.path(here_cand, "Project Causal AI"))) {
      return(normalizePath(file.path(here_cand, "Project Causal AI"), winslash = "/"))
    }
  }
  
  # 8. Upward recursive search from working directory (fully portable across all users and OS)
  cand_dir <- curr_wd
  for (depth in 1:6) {
    if (is_valid_root(cand_dir)) return(cand_dir)
    if (is_valid_root(file.path(cand_dir, "Project Causal AI"))) {
      return(normalizePath(file.path(cand_dir, "Project Causal AI"), winslash = "/"))
    }
    parent_dir <- dirname(cand_dir)
    if (parent_dir == cand_dir) break
    cand_dir <- parent_dir
  }

  # Default fallback: returns current working directory
  return(curr_wd)
}

# Sets and locks project root in the working environment
PROJECT_ROOT <- find_project_root()
setwd(PROJECT_ROOT)

# Defines standard portable relative directories
DATA_DIR    <- file.path(PROJECT_ROOT, "Data")
RESULTS_DIR <- file.path(PROJECT_ROOT, "Results")

# Assigns global aliases for backward compatibility across all scripts and environments
base_dir    <<- DATA_DIR
results_dir <<- RESULTS_DIR
PROJECT_ROOT <<- PROJECT_ROOT
DATA_DIR     <<- DATA_DIR
RESULTS_DIR  <<- RESULTS_DIR
.GlobalEnv$base_dir    <- DATA_DIR
.GlobalEnv$results_dir <- RESULTS_DIR
.GlobalEnv$DATA_DIR    <- DATA_DIR
.GlobalEnv$RESULTS_DIR <- RESULTS_DIR
.GlobalEnv$PROJECT_ROOT <- PROJECT_ROOT

# 2. Create required project subdirectories
required_subdirs <- c(
  DATA_DIR,
  file.path(DATA_DIR, "long_files"),
  file.path(DATA_DIR, "presc_files"),
  file.path(DATA_DIR, "med_files"),
  file.path(DATA_DIR, "inpatient_files"),
  file.path(DATA_DIR, "emerg_files"),
  RESULTS_DIR
)
invisible(lapply(required_subdirs, dir.create, recursive = TRUE, showWarnings = FALSE))

# 3. Verify and install required CRAN packages
required_packages <- c(
  "tidyverse", "haven", "survey", "glmnet", 
  "cobalt", "EValue", "AIPW", "SuperLearner"
)

missing_packages <- required_packages[!sapply(required_packages, requireNamespace, quietly = TRUE)]

if (length(missing_packages) > 0) {
  message(sprintf("Installing %d missing R package(s): %s...", 
                  length(missing_packages), paste(missing_packages, collapse = ", ")))
  install.packages(missing_packages, repos = "https://cloud.r-project.org", quiet = TRUE)
}

# Load core packages
suppressPackageStartupMessages({
  library(tidyverse)
  library(haven)
  library(survey)
})

# Survey options for single-PSU strata
options(survey.lonely.psu = "adjust")

# 4. Helper to find MEPS files across subfolders
find_meps_file <<- function(subfolder, file_pattern) {
  target_dir <- file.path(DATA_DIR, subfolder)
  if (!dir.exists(target_dir)) {
    target_dir <- DATA_DIR
  }
  matches <- list.files(target_dir, pattern = file_pattern, recursive = TRUE, full.names = TRUE)
  if (length(matches) > 0) {
    return(normalizePath(matches[1], winslash = "/"))
  }
  fallback <- file.path(target_dir, file_pattern)
  return(normalizePath(fallback, winslash = "/"))
}

message("================================================================================")
message("  PROJECT ENVIRONMENT LOADED SUCCESSFULLY")
message(sprintf("  Project Root : %s", PROJECT_ROOT))
message(sprintf("  Data Path    : %s", DATA_DIR))
message(sprintf("  Results Path : %s", RESULTS_DIR))
message("  Packages verified and survey options configured.")
message("================================================================================\n")
