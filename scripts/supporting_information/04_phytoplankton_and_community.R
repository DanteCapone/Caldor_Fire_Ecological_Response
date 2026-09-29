# Supporting information: phytoplankton anomalies and depth profiles,
# winter-transition analysis, community recovery, and SIMPER contributions.
# Run from the repository root.

run_module <- function(path) {
  message("Running phytoplankton/community module: ", path)
  sys.source(path, envir = new.env(parent = globalenv()))
}

modules <- c(
  "R/internal/supporting/phytoplankton/gamm_anomaly.R",
  "R/internal/supporting/phytoplankton/recovery_mixing_statistics.R",
  "R/internal/supporting/phytoplankton/winter_transition_gam.R",
  "R/internal/supporting/phytoplankton/taxa_depth_profiles.R",
  "R/internal/supporting/community/pathway_resistance_resilience.R",
  "R/internal/supporting/community/historical_context_final.R",
  "R/internal/supporting/community/simper_supplement.R"
)
invisible(lapply(modules, run_module))

message("Phytoplankton and community supporting analyses completed.")
