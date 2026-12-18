# Align the recovery estimates, physical observations and phytoplankton inventories by date.
suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(ragg)
})
source("scripts/shared/aesthetics.R")
BASE_FAMILY <- "Times New Roman"
FIRE_START <- as.Date("2021-08-14")
FIRE_END <- as.Date("2021-10-21")
MONTH_DAYS <- 30.4375
DISPLAY_START <- as.Date("2021-04-01")
DISPLAY_END <- as.Date("2022-06-30")
OUT_DIR <- "figures/figure_5_nmds_braycurtis"
S12_DIR <- Sys.getenv("CALDOR_FIG5_PHYSICAL_INPUT_DIR",
                     "figures/supplemental/leptolyngbya_gam_winter_destabilization")
input_files <- c(
  recovery = file.path(OUT_DIR, "figure_5_recovery_synthesis.csv"),
  heat_flux = "data/processed/tahoe_weekly_nshf_2021_reference.csv",
  physical = file.path(S12_DIR, "ltp_sahoo_si_mixed_layer_depth_plot_data.csv"),
  inventory = file.path(S12_DIR, "leptolyngbya_stratum_gam_observations.csv"),
  sampled_inventory = "analysis/seasonal_opportunity/tables/profiles.csv",
  concentration = file.path("data", "lake_environmental_data", "phytoplankton",
                            "caldor_fire_phytoplankton_LTP_2005_2025_selected_depths.csv")
)
stopifnot(all(file.exists(input_files)))
recovery_export <- read_csv(input_files[["recovery"]], show_col_types = FALSE)
physical <- read_csv(input_files[["physical"]], show_col_types = FALSE)
observations <- read_csv(input_files[["inventory"]], show_col_types = FALSE)

# Compare complete observed weeks with the matching historical weekly range
# used in the heat-flux figure. Keep every calendar week so a gap breaks a run.
heat_flux <- read_csv(input_files[["heat_flux"]], show_col_types = FALSE) %>%
  arrange(week_start) %>%
  mutate(
    comparable = valid_days == 7L & reference_n >= 2L &
      is.finite(value) & is.finite(clim_mean) & is.finite(clim_lo) & is.finite(clim_hi),
    anomaly_w_m2 = value - clim_mean,
    in_range = comparable & between(value, clim_lo, clim_hi) %in% TRUE
  )
stopifnot(nrow(heat_flux) > 1L, all(as.integer(diff(heat_flux$week_start)) == 7L))
heat_flux_peak <- heat_flux %>%
  filter(comparable, week_start >= FIRE_START, date <= FIRE_END %m+% months(6)) %>%
  slice_max(abs(anomaly_w_m2), n = 1, with_ties = FALSE)
stopifnot(nrow(heat_flux_peak) == 1L)

post_peak_flux <- heat_flux %>% filter(date > heat_flux_peak$date)
first_week_in_range <- post_peak_flux$date[which(post_peak_flux$in_range)[1]]
first_two_weeks_in_range <- post_peak_flux$date[which(
  post_peak_flux$in_range & lead(post_peak_flux$in_range, default = FALSE)
)[1]]
first_three_weeks_in_range <- post_peak_flux$date[which(
  post_peak_flux$in_range & lead(post_peak_flux$in_range, default = FALSE) &
    lead(post_peak_flux$in_range, 2L, default = FALSE)
)[1]]
elapsed_months <- function(date) round(2 * as.numeric(date - FIRE_START) / MONTH_DAYS) / 2
heat_flux_recovery <- tibble(
  pathway = "Radiative",
  variable = "Net surface heat flux",
  classification = if_else(heat_flux_peak$in_range, "unaffected", "affected"),
  peak_date = heat_flux_peak$date,
  peak_anomaly_w_m2 = heat_flux_peak$anomaly_w_m2,
  peak_observed_w_m2 = heat_flux_peak$value,
  peak_reference_mean_w_m2 = heat_flux_peak$clim_mean,
  peak_reference_min_w_m2 = heat_flux_peak$clim_lo,
  peak_reference_max_w_m2 = heat_flux_peak$clim_hi,
  recovery_date = first_two_weeks_in_range,
  confirmation_date = recovery_date + 7L,
  recovery_date_1week = first_week_in_range,
  recovery_date_3weeks = first_three_weeks_in_range,
  recovery_rule = "First of two consecutive complete weeks within the matching historical weekly range after the largest absolute weekly anomaly",
  selected_recovery_months = elapsed_months(recovery_date),
  sensitivity_1obs = elapsed_months(recovery_date_1week),
  sensitivity_2obs = selected_recovery_months,
  sensitivity_3obs = elapsed_months(recovery_date_3weeks),
  last_comparable_week = max(heat_flux$date[heat_flux$comparable]),
  return_direction = if_else(peak_anomaly_w_m2 < 0,
                             "Negative anomaly returning upward",
                             "Positive anomaly returning downward"),
  reference = "Observed range across complete matched weeks in 2010, 2012, 2013, 2015, 2016 and 2018 as available",
  correction = "Descriptive comparison. No hypothesis test or multiplicity correction.",
  input = input_files[["heat_flux"]]
) %>%
  mutate(
    across(c(recovery_date, confirmation_date, recovery_date_1week, recovery_date_3weeks,
             selected_recovery_months, starts_with("sensitivity_")),
           ~ replace(.x, classification == "unaffected", NA)),
    sensitivity_min = pmin(sensitivity_1obs, sensitivity_2obs, sensitivity_3obs, na.rm = TRUE),
    sensitivity_max = pmax(sensitivity_1obs, sensitivity_2obs, sensitivity_3obs, na.rm = TRUE)
  )
write_csv(heat_flux_recovery, file.path(OUT_DIR, "figure_5_final_v2_heat_flux_recovery.csv"))
recovery_export <- recovery_export %>%
  filter(!str_starts(variable, "Surface temperature")) %>%
  bind_rows(heat_flux_recovery)

# Source nominal lower-stratum name maps to its actual sampled support.
# The source explicitly states that no extrapolation to 105 m was performed.
zone_labels <- c("5-40 m" = "5-40 m", "60-105 m" = "60-90 m")
zone_colours <- c("5-40 m" = "#6BAED6", "60-90 m" = "#08519C")
observations <- observations %>% mutate(
  depth_zone = factor(unname(zone_labels[stratum_label]), levels = names(zone_colours))
)
stopifnot(
  nrow(observations) == 30L, n_distinct(observations$date) == 15L,
  !anyNA(observations$depth_zone),
  all(is.finite(observations$inventory_filaments_m2)),
  all(observations$inventory_filaments_m2 >= 0),
  !anyDuplicated(observations[c("date", "depth_zone")])
)

# Restrict the first-loss search to visits after fire ignition, so earlier
# spring fluctuations do not define the autumn/winter event's timing.
# The plotted date is the interval END: exact onset within it is unknown.
inventory_intervals <- observations %>%
  arrange(depth_zone, date) %>% group_by(depth_zone) %>%
  mutate(start_date = lag(date), start_inventory_filaments_m2 = lag(inventory_filaments_m2),
         elapsed_days = as.numeric(date - start_date),
         change_filaments_m2 = inventory_filaments_m2 - start_inventory_filaments_m2,
         rate_filaments_m2_day = change_filaments_m2 / elapsed_days,
         loss_percent = -100 * change_filaments_m2 / na_if(start_inventory_filaments_m2, 0),
         eligible_post_ignition = date >= FIRE_START & !is.na(start_date),
         net_loss = change_filaments_m2 < 0) %>% ungroup()
first_loss <- inventory_intervals %>%
  filter(eligible_post_ignition, net_loss) %>% group_by(depth_zone) %>%
  slice_min(date, n = 1, with_ties = FALSE) %>% ungroup() %>%
  mutate(method = "First negative adjacent-visit inventory difference ending on/after 2021-08-14; endpoint marks detection, not exact onset",
         correction = "Descriptive observed differences; no statistical test or multiplicity correction")
stopifnot(nrow(first_loss) == length(zone_labels), all(first_loss$elapsed_days > 0),
          all(first_loss$change_filaments_m2 < 0))
write_csv(inventory_intervals, file.path(OUT_DIR, "figure_5_final_v2_inventory_intervals.csv"))
write_csv(first_loss, file.path(OUT_DIR, "figure_5_final_v2_first_net_loss.csv"))

# Discrete-sample concentration uses the reported counting unit and sampled
# depth. The concomitant biovolume share uses all taxa from that same sample.
peak_concentration <- read_csv(input_files[["concentration"]], show_col_types = FALSE) %>%
  filter(station_id == "LTP", between(date, DISPLAY_START, DISPLAY_END)) %>%
  mutate(is_leptolyngbya = str_starts(taxon, "Leptolyngbya")) %>%
  group_by(sample_id, date, depth_num) %>%
  summarise(
    filaments_l = sum(abundance[which(is_leptolyngbya & counting_unit == "filament")],
                      na.rm = TRUE),
    biovolume_percent = 100 * sum(biovolume[which(is_leptolyngbya)], na.rm = TRUE) /
      sum(biovolume, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  slice_max(filaments_l, n = 1)
stopifnot(nrow(peak_concentration) >= 1, all(peak_concentration$filaments_l > 0))
