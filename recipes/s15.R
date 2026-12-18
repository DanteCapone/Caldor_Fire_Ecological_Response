# Figure S15. Pair ending-visit biovolume with the preceding conditions.
suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
})

table_dir <- "analysis/seasonal_opportunity/tables"
out <- "figures/supplemental_final/numbered"
read_data <- function(path, ...) read_csv(path, ..., show_col_types = FALSE, progress = FALSE)

# The saved inventory is finite only when the six routine depths support
# integration. A sampled profile with zero biovolume remains a nondetection.
profiles <- read_data(file.path(table_dir, "profiles.csv")) |>
  filter(zone == "Integrated", is.finite(biovolume_mm3_m2)) |>
  transmute(end = date, biovolume_mm3_m2, status = if_else(biovolume_mm3_m2 > 0, "Detected", "Not detected"))

intervals <- read_data(file.path(table_dir, "biological_intervals.csv")) |>
  filter(zone == "Integrated", standard_gap) |>
  select(start, end, days) |>
  inner_join(profiles, by = "end", relationship = "one-to-one")
physical <- read_data(file.path(table_dir, "interval_environment.csv")) |>
  filter(zone == "Integrated", standard_gap, driver %in% c("mld_m", "temperature_c")) |>
  select(start, end, driver, mean, n) |>
  pivot_wider(names_from = driver, values_from = c(mean, n))
deposition <- read_data(file.path(table_dir, "continuous_accumulation_intervals.csv")) |>
  filter(zone == "Integrated") |>
  select(start, end, atmospheric_load_coverage, atmospheric_din_srp_mol_n_mol_p) |>
  left_join(
    read_data(file.path(table_dir, "atmospheric_srp_din_by_interval.csv")) |>
      filter(coverage >= 0.5) |>
      select(start, end, din_mg_n_m2, srp_mg_p_m2),
    by = c("start", "end"), relationship = "one-to-one"
  )

drivers <- read_data("data/processed/physical_drivers_compiled.csv")
inflow <- drivers |>
  filter(variable == "upper_truckee_discharge_cms") |>
  transmute(date, upper_truckee_discharge_cms = value)
pm_path <- "data/processed/leptolyngbya_smoke_amplification/smoke_days_pm25_clean.csv"
pm <- read_data(pm_path) |> select(date, pm25_ug_m3)
stopifnot(!anyDuplicated(inflow$date), !anyDuplicated(pm$date))
stability <- drivers |>
  filter(variable == "sahoo_upper_water_si_kg_m2", is.finite(value)) |>
  summarise(value = mean(value), .by = date) |>
  arrange(date)
stability_dates <- seq(min(stability$date), max(stability$date), by = "day")
# Use the same bounded linear interpolation as the seasonal physical series.
left <- findInterval(stability_dates, stability$date)
right <- findInterval(stability_dates - 1, stability$date) + 1L
stability_daily <- tibble(
  date = stability_dates,
  stability = if_else(as.integer(stability$date[right] - stability$date[left]) <= 45,
                      approx(stability$date, stability$value, xout = stability_dates)$y, NA_real_)
)
daily <- full_join(inflow, pm, by = "date", relationship = "one-to-one") |>
  full_join(stability_daily, by = "date", relationship = "one-to-one")
exposure <- intervals |>
  select(start, end, days) |>
  left_join(daily, by = join_by(start < date, end >= date), relationship = "one-to-many") |>
  summarise(inflow_days = sum(is.finite(upper_truckee_discharge_cms)), pm25_days = sum(is.finite(pm25_ug_m3)),
            stability_days = sum(is.finite(stability)),
            sahoo_upper_water_si_kg_m2 = if (2 * stability_days >= first(days)) mean(stability, na.rm = TRUE) else NA_real_,
            upper_truckee_inflow_cms = if (2 * inflow_days >= first(days)) mean(upper_truckee_discharge_cms, na.rm = TRUE) else NA_real_,
            pm25_ug_m3 = if (2 * pm25_days >= first(days)) mean(pm25_ug_m3, na.rm = TRUE) else NA_real_,
            .by = c(start, end))
visits <- intervals |>
  left_join(physical, by = c("start", "end"), relationship = "one-to-one") |>
  left_join(deposition, by = c("start", "end"), relationship = "one-to-one") |>
  left_join(exposure, by = c("start", "end"), relationship = "one-to-one") |>
  arrange(status == "Detected", end)
stopifnot(!anyDuplicated(visits$end))

labels <- list(
  mean_mld_m = "Mixed-layer depth (m)",
  sahoo_upper_water_si_kg_m2 = expression(bold("Upper water column stability (kg " * m^{-2} * ")")),
  mean_temperature_c = expression(bold(atop("Depth-integrated mean", "water temperature (" * degree * "C)"))),
  atmospheric_din_srp_mol_n_mol_p = "Deposition DIN:SRP",
  din_mg_n_m2 = expression(bold("DIN deposition (mg N " * m^{-2} * ")")),
  srp_mg_p_m2 = expression(bold("SRP deposition (mg P " * m^{-2} * ")")),
  upper_truckee_inflow_cms = expression(bold("Upper Truckee inflow (m"^3 * " " * s^{-1} * ")")),
  pm25_ug_m3 = expression(bold("PM"[2.5] * " (" * mu * "g " * m^{-3} * ")"))
)
scale_compressed <- list(
  atmospheric_din_srp_mol_n_mol_p = scales::transform_pseudo_log(sigma = 5),
  din_mg_n_m2 = scales::transform_pseudo_log(sigma = 5),
  srp_mg_p_m2 = scales::transform_pseudo_log(sigma = 0.1),
  upper_truckee_inflow_cms = scales::transform_pseudo_log(sigma = 1),
  pm25_ug_m3 = scales::transform_pseudo_log(sigma = 1)
)
scale_breaks <- list(
  atmospheric_din_srp_mol_n_mol_p = c(0, 10, 25, 50, 100, 250, 500, 1000),
  din_mg_n_m2 = c(0, 5, 10, 25, 50, 100, 250),
  srp_mg_p_m2 = c(0, 0.1, 0.25, 0.5, 1, 2, 5, 10),
  upper_truckee_inflow_cms = c(0, 1, 2, 5, 10, 20, 30, 50),
  pm25_ug_m3 = c(0, 2, 5, 10, 20, 40, 60)
)
plot_data <- visits |>
  select(end, status, biovolume_mm3_m2, all_of(names(labels))) |>
  pivot_longer(all_of(names(labels)), names_to = "variable", values_to = "value") |>
  filter(is.finite(value))
ranges <- plot_data |>
  summarise(
    n_detected = sum(status == "Detected"), n_not_detected = sum(status == "Not detected"),
    detection_min = min(value[status == "Detected"]), detection_max = max(value[status == "Detected"]),
    .by = variable
  ) |>
  arrange(match(variable, names(labels)))
stopifnot(identical(ranges$variable, names(labels)), all(ranges$n_detected > 0L),
          all(ranges$n_not_detected > 0L))
max_biovolume <- max(plot_data$biovolume_mm3_m2)
panels <- imap(labels, function(x_label, variable_id) {
  data <- filter(plot_data, variable == variable_id)
  band <- filter(ranges, variable == variable_id)
  ggplot(data, aes(value, biovolume_mm3_m2, colour = status, shape = status)) +
    geom_rect(data = band, aes(xmin = detection_min, xmax = detection_max, ymin = -Inf, ymax = Inf),
              fill = "#DDEEE5", inherit.aes = FALSE) +
    geom_point(size = 1.7, alpha = 0.8, stroke = 0.55) +
    scale_colour_manual(NULL, values = c("Detected" = "#007552", "Not detected" = "#66717E"),
                        breaks = c("Detected", "Not detected")) +
    scale_shape_manual(NULL, values = c("Detected" = 16, "Not detected" = 1),
                       breaks = c("Detected", "Not detected")) +
    scale_x_continuous(transform = scale_compressed[[variable_id]] %||% "identity",
                       breaks = scale_breaks[[variable_id]] %||% waiver()) +
    scale_y_continuous(
      transform = scales::transform_pseudo_log(sigma = .05, base = 10),
      limits = c(0, max_biovolume),
      breaks = c(0, .1, 1, 10, 100, 1000, 10000),
      labels = scales::label_parse()(c("0", "0.1", "1", "10", "100", "10^3", "10^4")),
      expand = expansion(mult = c(.06, .08))
    ) +
    labs(x = x_label, y = expression(bold("Biovolume (mm"^3 * " " * m^{-2} * ")")),
         tag = letters[match(variable_id, names(labels))]) +
    theme_bw(base_size = 9, base_family = "Times New Roman") +
    theme(panel.grid.minor = element_blank(), axis.title = element_text(face = "bold"),
          axis.text = element_text(face = "bold", colour = "black"),
          plot.tag = element_text(face = "bold", hjust = 0, vjust = 1,
                                  margin = margin(1, 0, 0, 1.5, unit = "mm")),
          plot.tag.location = "panel", plot.tag.position = c(0, 1))
})
fig <- wrap_plots(panels, ncol = 2, guides = "collect") &
  theme(legend.position = "bottom", legend.text = element_text(size = 9))
ggsave(file.path(out, "fig_s15.png"), fig, width = 17.8, height = 21, units = "cm",
       dpi = 600, device = ragg::agg_png, bg = "white")
write_csv(arrange(visits, end), file.path(out, "fig_s15_data.csv"))
write_csv(ranges, file.path(out, "fig_s15_detection_ranges.csv"))

panel_counts <- sprintf("%s, %d/%d", letters[seq_len(nrow(ranges))], ranges$n_detected, ranges$n_not_detected)
writeLines(paste(
  "Figure S15. Leptolyngbya biovolume and environmental conditions at the Lake Tahoe Index Station, 2005-2025.",
  "Each point pairs the ending visit's biovolume integrated from 5 to 90 m with conditions during the preceding sampling interval.",
  "Only profiles with biovolume available at all six routine depths enter the plot.",
  "Filled circles mark positive biovolume, and open circles show sampled zeros.",
  "Each green band spans the minimum and maximum environmental values among the positive observations in that panel.",
  "Paired visits were 7-45 days apart and fell in the same or consecutive calendar months.",
  "Physical variables show supported interval means. Water temperature was averaged over 5-90 m.",
  "Upper water column stability is the Sahoo et al. (2016) index for the 1-100 m profile at the Lake Tahoe Index Station.",
  "Daily stability was interpolated only between observations up to 45 days apart.",
  "Atmospheric DIN and SRP are quality-screened midlake loads prorated to the interval. DIN:SRP is their molar ratio.",
  "Inflow is mean daily Upper Truckee River discharge at South Lake Tahoe (USGS 10336610).",
  "PM2.5 is the mean of observed daily composite concentrations across smoke and non-smoke days.",
  "Each environmental variable required at least half of the interval to be supported.",
  "Panels use all available pairs. Counts of detections/nondetections are",
  paste0("(", paste(panel_counts, collapse = " | "), ")."),
  "Biovolume, deposition, inflow and PM2.5 axes use pseudo-logarithmic scales that retain zero."
), file.path(out, "fig_s15_caption.txt"), useBytes = TRUE)
