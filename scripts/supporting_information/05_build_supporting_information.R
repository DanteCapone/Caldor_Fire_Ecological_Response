# Rebuild and assemble the complete supporting-information figure and table
# set. Processed inputs must already exist; run 01_data_preparation.R when the
# source data have changed.

run_script <- function(path) {
  message("Running supporting-information script: ", path)
  sys.source(path, envir = new.env(parent = globalenv()))
}

component_scripts <- c(
  "scripts/supporting_information/02_physical_environment_and_smoke.R",
  "scripts/supporting_information/03_nutrients_and_runoff.R",
  "scripts/supporting_information/04_phytoplankton_and_community.R"
)
if (identical(Sys.getenv("CALDOR_SKIP_SUPPORTING_COMPONENTS", unset = "0"), "1")) {
  message("Using existing component outputs; supporting analyses were not rerun.")
} else {
  invisible(lapply(component_scripts, run_script))
}

run_script("R/internal/supporting/assembly/supplemental_figures.R")
run_script("R/internal/supporting/assembly/manuscript_statistics.R")
run_script("R/internal/supporting/assembly/build_final.R")

message("Complete supporting-information set assembled.")
