# Refresh the manuscript accumulation figures using the established visit tables.
# Run from the project root after the seasonal opportunity inputs are prepared.
suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
})

folder <- "analysis/seasonal_opportunity"
tables <- file.path(folder, "tables")
figures <- file.path(folder, "figures")
read_input <- function(path) read_csv(path, show_col_types = FALSE, progress = FALSE)
save_table <- function(x, name) write_csv(x, file.path(tables, paste0(name, ".csv")))
profiles <- read_input(file.path(tables, "profiles.csv"))
intervals <- read_input(file.path(tables, "biological_intervals.csv"))
ltp_casts <- read_input("data/processed/ctd/ltp_mixed_layer_depth_density_casts_2005_2025.csv")
smoke <- read_input(Sys.getenv(
  "CALDOR_SEASONAL_SMOKE_FILE",
  "data/processed/leptolyngbya_smoke_amplification/smoke_days_pm25_clean.csv"
))
zones <- tibble(zone = c("Upper", "Lower", "Integrated"), bottom = c(40, 90, 90))
source(file.path(folder, "accumulation_plot_helpers.R"), local = TRUE)
source(file.path(folder, "integrated_accumulation_figure.R"), local = new.env())
