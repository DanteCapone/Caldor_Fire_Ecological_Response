# Supporting information: mixed-layer nutrient budgets, nutrient profiles,
# ash-deposition scaling, and post-fire runoff. Run from the repository root.

run_module <- function(path) {
  message("Running nutrient/runoff module: ", path)
  sys.source(path, envir = new.env(parent = globalenv()))
}

modules <- c(
  "R/internal/main_figures/figure_3_mixed_layer_budget.R",
  "R/internal/supporting/nutrients_runoff/nutrient_profiles.R",
  "R/internal/supporting/nutrients_runoff/nutrients_2020_comparison.R",
  "R/internal/supporting/nutrients_runoff/runoff_event.R",
  "R/internal/supporting/nutrients_runoff/ash_deposition_table.R"
)
invisible(lapply(modules, run_module))

message("Nutrient and runoff supporting analyses completed.")
