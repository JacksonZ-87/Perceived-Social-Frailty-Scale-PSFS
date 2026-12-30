# ============================================================
# PSF survey workflow
# Run from the repository root with source("code/run_all.R").
# ============================================================

# ----------------------------
# 1. Check the input file and required packages
# ----------------------------
input_file <- "data/PSF_study_data.rds"
if (!file.exists(input_file)) {
  stop(
    "Required input file not found: ", input_file,
    ". Set the working directory to the repository root containing code/ and data/."
  )
}

required_packages <- c(
  "dplyr", "tidyr", "purrr", "tibble", "psych",
  "GPArotation", "nFactors", "lavaan", "ordinal"
)
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop(
    "Install the required packages before running the analyses: ",
    paste(missing_packages, collapse = ", ")
  )
}

# lavaan validates the detected CPU count even when analyses use one core.
# Use a one-core fallback only when the operating-system query is unavailable.
if (is.na(suppressWarnings(parallel::detectCores()))) {
  parallel_namespace <- asNamespace("parallel")
  unlockBinding("detectCores", parallel_namespace)
  assign("detectCores", function(...) 1L, envir = parallel_namespace)
  lockBinding("detectCores", parallel_namespace)
}

# ----------------------------
# 2. Reproduce quality checks, comparator scores, and split assignment
# ----------------------------
for (file in c("00a_Data_check.R", "00b_Comparator_scoring.R", "00c_Split_samples.R")) {
  source(file.path("code", file), local = new.env(parent = globalenv()))
}
inputs <- readRDS("results/preparation/PSF_rebuilt_inputs.rds")

# ----------------------------
# 3. Run the four analyses using the reconstructed inputs
# ----------------------------
scripts <- c("01_EFA.R", "02_CFA.R", "03_Validity.R", "04_Online.R")
for (file in scripts) {
  analysis_environment <- new.env(parent = globalenv())
  analysis_environment$psf_inputs <- inputs$cfa
  analysis_environment$validity_inputs <- inputs$validity
  analysis_environment$online_exploratory_inputs <- inputs$online
  analysis_environment$rebuilt_efa_inputs <- inputs$efa
  source(file.path("code", file), local = analysis_environment)
}

# ----------------------------
# 4. Record the software environment
# ----------------------------
writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")
cat("\nAll analyses completed. Results are available in the results folder.\n")
