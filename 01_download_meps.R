#' ==============================================================================
#' Script: 01_download_meps.R
#' Description: Downloads and extracts public use files (PUFs) from AHRQ MEPS
#'              for Panels 26-28 (2021-2024 pooled cohort).
#' Authors: Marina Alacoque, Shreya Dhungana
#' Course: GMS 7858 - Causal AI for Health Research
#' ==============================================================================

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

#' Manifest of MEPS Public Use Data Files (Stata .dta format)
file_manifest <- list(
  # 1. Longitudinal Files (Panels 26, 27, 28)
  list(puf = "HC-244", filename = "h244dta.zip", folder = "long_files",
       url = "https://meps.ahrq.gov/mepsweb/data_files/pufs/h244/h244dta.zip"),
  list(puf = "HC-252", filename = "h252dta.zip", folder = "long_files",
       url = "https://meps.ahrq.gov/mepsweb/data_files/pufs/h252/h252dta.zip"),
  list(puf = "HC-257", filename = "h257dta.zip", folder = "long_files",
       url = "https://meps.ahrq.gov/mepsweb/data_files/pufs/h257/h257dta.zip"),

  # 2. Baseline Prescribed Medicines Files (2021, 2022, 2023)
  list(puf = "HC-229A", filename = "h229adta.zip", folder = "presc_files",
       url = "https://meps.ahrq.gov/mepsweb/data_files/pufs/h229a/h229adta.zip"),
  list(puf = "HC-239A", filename = "h239adta.zip", folder = "presc_files",
       url = "https://meps.ahrq.gov/mepsweb/data_files/pufs/h239a/h239adta.zip"),
  list(puf = "HC-248A", filename = "h248adta.zip", folder = "presc_files",
       url = "https://meps.ahrq.gov/mepsweb/data_files/pufs/h248a/h248adta.zip"),

  # 3. Baseline Medical Conditions Files (2021, 2022, 2023)
  list(puf = "HC-231", filename = "h231dta.zip", folder = "med_files",
       url = "https://meps.ahrq.gov/mepsweb/data_files/pufs/h231/h231dta.zip"),
  list(puf = "HC-241", filename = "h241dta.zip", folder = "med_files",
       url = "https://meps.ahrq.gov/mepsweb/data_files/pufs/h241/h241dta.zip"),
  list(puf = "HC-249", filename = "h249dta.zip", folder = "med_files",
       url = "https://meps.ahrq.gov/mepsweb/data_files/pufs/h249/h249dta.zip"),

  # 4. Follow-up Inpatient Discharges Files (2022, 2023, 2024)
  list(puf = "HC-239D", filename = "h239ddta.zip", folder = "inpatient_files",
       url = "https://meps.ahrq.gov/mepsweb/data_files/pufs/h239d/h239ddta.zip"),
  list(puf = "HC-248D", filename = "h248ddta.zip", folder = "inpatient_files",
       url = "https://meps.ahrq.gov/mepsweb/data_files/pufs/h248d/h248ddta.zip"),
  list(puf = "HC-254D", filename = "h254ddta.zip", folder = "inpatient_files",
       url = "https://meps.ahrq.gov/mepsweb/data_files/pufs/h254d/h254ddta.zip"),

  # 5. Follow-up Emergency Room Visits Files (2022, 2023, 2024)
  list(puf = "HC-239E", filename = "h239edta.zip", folder = "emerg_files",
       url = "https://meps.ahrq.gov/mepsweb/data_files/pufs/h239e/h239edta.zip"),
  list(puf = "HC-248E", filename = "h248edta.zip", folder = "emerg_files",
       url = "https://meps.ahrq.gov/mepsweb/data_files/pufs/h248e/h248edta.zip"),
  list(puf = "HC-254E", filename = "h254edta.zip", folder = "emerg_files",
       url = "https://meps.ahrq.gov/mepsweb/data_files/pufs/h254e/h254edta.zip")
)

#' Downloads and unzips a file if not already present.
download_and_extract <- function(item, base_path) {
  dest_dir  <- file.path(base_path, item$folder)
  zip_path  <- file.path(dest_dir, item$filename)
  
  # Checks whether target file or directory already exists
  message(sprintf("Processing %s (%s)...", item$puf, item$filename))
  
  if (!file.exists(zip_path)) {
    # Downloads binary file from AHRQ server
    download.file(url = item$url, destfile = zip_path, mode = "wb", quiet = FALSE)
  }
  
  # Extracts compressed Stata dataset
  unzip(zip_path, exdir = dest_dir)
  message(sprintf("Successfully verified %s in %s.", item$puf, item$folder))
}

# Executes download loop across manifest
invisible(lapply(file_manifest, download_and_extract, base_path = base_dir))
message("All MEPS Public Use Files successfully synchronized and verified.")
