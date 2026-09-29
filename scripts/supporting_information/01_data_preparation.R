# Prepare processed inputs used by the main and supporting analyses.
#
# Run from the repository root. Network/API refreshes are opt-in because they
# require internet access and, for EPA AQS, user credentials:
#   Sys.setenv(CALDOR_REFRESH_NETWORK_DATA = "1")
#   Sys.setenv(AQS_EMAIL = "...", AQS_KEY = "...")

run_module <- function(path) {
  message("Running data-preparation module: ", path)
  sys.source(path, envir = new.env(parent = globalenv()))
}

local_modules <- c(
  "R/internal/data_preparation/phytoplankton_timeseries.R",
  "R/internal/data_preparation/compile_pm25.R",
  "R/internal/data_preparation/hms_smoke_days.R",
  "R/internal/data_preparation/hms_smoke_pm25_criteria.R"
)
invisible(lapply(local_modules, run_module))

if (identical(Sys.getenv("CALDOR_REFRESH_NETWORK_DATA", unset = "0"), "1")) {
  network_modules <- c(
    "R/internal/data_preparation/usgs_streamflow_nutrients.R",
    "R/internal/data_preparation/usgs_lake_inflow_outflow.R",
    "R/internal/data_preparation/usgs_tributary_streamflow.R",
    "R/internal/data_preparation/usgs_truckee_streamflow.R",
    "R/internal/data_preparation/download_epa_pm.R"
  )
  invisible(lapply(network_modules, run_module))
} else {
  message("Network data were not refreshed; set CALDOR_REFRESH_NETWORK_DATA=1 to enable.")
}

message("Data preparation completed.")
