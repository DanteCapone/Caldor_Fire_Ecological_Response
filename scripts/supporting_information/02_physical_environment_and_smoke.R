# Supporting information: optical, meteorological, CTD, lake-stability, and
# smoke-exposure analyses. Run from the repository root.

run_module <- function(path) {
  message("Running physical/smoke module: ", path)
  sys.source(path, envir = new.env(parent = globalenv()))
}

run_module("R/internal/supporting/physical/ctd_profiles_stability.R")

python_candidates <- unique(c(
  Sys.getenv("CTD_PYTHON", unset = NA_character_),
  file.path(Sys.getenv("USERPROFILE"), "miniconda3", "envs", "geomap", "python.exe"),
  Sys.which("python")
))
python_candidates <- python_candidates[
  !is.na(python_candidates) & nzchar(python_candidates) & file.exists(python_candidates)
]
python_ok <- vapply(python_candidates, function(candidate) {
  identical(
    suppressWarnings(system2(
      candidate, c("-c", shQuote("import pandas, numpy")),
      stdout = FALSE, stderr = FALSE
    )),
    0L
  )
}, logical(1))
if (!any(python_ok)) stop("No Python environment with pandas and numpy was found.")

lake_tools_script <- file.path("python", "lake_tools", "calculate_lake_tools_stability.py")
status <- system2(
  python_candidates[which(python_ok)[1]],
  c(shQuote(lake_tools_script), "--project-root", shQuote(normalizePath(".", winslash = "/")))
)
if (!identical(status, 0L)) stop("Lake-Tools calculation failed with status ", status)

modules <- c(
  "R/internal/supporting/physical/lake_tools_stability_plots.R",
  "R/internal/supporting/physical/lake_number_diagnostic.R",
  "R/internal/supporting/physical/radiative_variables.R",
  "R/internal/supporting/physical/physical_drivers_anomaly.R",
  "R/internal/supporting/physical/smoke_days_figure.R",
  "R/internal/supporting/physical/radiative_manuscript_statistics.R"
)
invisible(lapply(modules, run_module))

message("Physical-environment and smoke supporting analyses completed.")
