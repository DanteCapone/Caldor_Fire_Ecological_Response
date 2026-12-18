suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
})

source("R/shared/community_departure.R")
fire_start <- as.Date("2021-08-14")
fire_end <- as.Date("2021-10-21")
recent_start <- as.Date("2019-01-01")
long_start <- as.Date("2011-01-01")
last_date <- as.Date("2025-12-31")
pre_fire_exclusions <- c(2011L, 2012L, 2020L, 2021L)
sampled_zones <- c("5-40 m", "60-90 m")
community_path <- file.path("data", "lake_environmental_data", "phytoplankton",
                            "caldor_fire_phytoplankton_LTP_2005_2025_selected_depths.csv")
inventory_path <- file.path("analysis", "seasonal_opportunity", "tables", "profiles.csv")
mld_path <- file.path("data", "processed", "ctd", "ctd_mixed_source_stability_mld_2005_2025.csv")
out_dir <- file.path("figures", "supplemental_final")
stem <- file.path(out_dir, "Figure_S7_community_and_leptolyngbya")

# Rebuild the old Figure 5a endpoint for the sampled depth limits, keeping the
# original baseline and peak/recovery rules and three-depth display gate.
community_input <- read_csv(community_path, show_col_types = FALSE) |>
  transmute(
    date = as.Date(date), depth = as.numeric(depth_num), taxon = as.character(taxon),
    abundance = replace_na(as.numeric(abundance), 0),
    zone = case_when(between(depth, 5, 40) ~ sampled_zones[1],
                     between(depth, 60, 90) ~ sampled_zones[2])
  ) |>
  filter(!is.na(date), !is.na(zone), !is.na(taxon))

recovery_date <- function(series) {
  event <- filter(series, between(date, fire_start, last_date))
  peak <- event |>
    filter(date <= fire_end %m+% months(6)) |>
    slice_max(abs(anomaly_sd), n = 1, with_ties = FALSE)
  if (nrow(peak) == 0 || between(peak$value, peak$reference_lo, peak$reference_hi)) {
    return(as.Date(NA))
  }
  first_departure <- min(event$date[!event$within_envelope])
  post <- filter(event, date > max(first_departure, peak$date))
  in_range <- post$within_envelope
  post$date[which(in_range & lead(in_range, default = FALSE))[1]]
}

coverage <- community_input |>
  summarise(sampled_depth_count = n_distinct(depth), .by = c(date, zone))
community <- map_dfr(sampled_zones, function(zone_id) {
  series <- community_seasonal_anomaly(
    community_input, zone_id, fire_start - 1L, pre_fire_exclusions
  )
  mutate(series, zone = zone_id, recovery = recovery_date(series))
}) |>
  left_join(coverage, by = c("date", "zone"), relationship = "one-to-one") |>
  filter(between(date, recent_start, last_date), sampled_depth_count >= 3L)
stopifnot(setequal(community$zone, sampled_zones), !anyDuplicated(community[c("date", "zone")]))
markers <- distinct(filter(community, !is.na(recovery)), zone, recovery)
stopifnot(all(markers$recovery %in% community$date))

dir.create("figures/supplemental/figure_5", recursive=TRUE, showWarnings=FALSE)
community |> select(date, zone, value, expected, reference_lo, reference_hi,
                    n_hist, sampled_depth_count, recovery, reference_method) |>
  mutate(source = community_path, excluded_baseline_years = "2011;2012;2020;2021") |>
  write_csv(file.path("figures", "supplemental", "figure_5", "figure_s7_community_departure.csv"))
