# Figure S13 from the Sahoo stability export and the conductivity CTD casts used by Figure 6.
suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(patchwork)
})
ctd_dir <- "data/processed/ctd"
out <- "figures/supplemental_final/numbered"
metric_path <- file.path(ctd_dir, "ctd_mixed_source_stability_mld_2005_2025.csv")
daily_path <- file.path(ctd_dir, "ltp_mixed_layer_depth_density_casts_2005_2025.csv")
si_daily <- read_csv(metric_path, show_col_types = FALSE) |>
  filter(station == "LTP", is.finite(upper_water_si_kg_m2)) |>
  transmute(date, value = upper_water_si_kg_m2, profile_source = stability_profile_source) |>
  arrange(date)
si <- filter(si_daily, between(year(date), 2019, 2025))
write_csv(si |> mutate(source_file = metric_path), file.path(out, "fig_s13_stability_data.csv"), na = "")
casts <- read_csv(daily_path, show_col_types = FALSE) |>
  mutate(displayed_depth_m = coalesce(mixed_layer_depth_m, mixed_layer_depth_lower_bound_m)) |>
  filter(is.finite(displayed_depth_m)) |>
  arrange(date, CTD_ID)
daily <- casts |>
  summarise(nominal_100_m_only = all(mld_censored_below_profile &
                                       between(maximum_profile_depth_m, 99, 105) &
                                       mixed_layer_depth_lower_bound_m >= 99),
            mixed_layer_depth_m = if (any(is.finite(mixed_layer_depth_m))) {
              mean(mixed_layer_depth_m, na.rm = TRUE)
            } else NA_real_,
            mixed_layer_depth_lower_bound_m = if (is.na(mixed_layer_depth_m) &&
                any(is.finite(mixed_layer_depth_lower_bound_m))) {
              min(mixed_layer_depth_lower_bound_m, na.rm = TRUE)
            } else NA_real_,
            n_casts = n(), maximum_profile_depth_m = max(maximum_profile_depth_m),
            cast_ids = paste(CTD_ID, collapse = ";"), .by = date) |>
  mutate(assumed_fully_mixed = nominal_100_m_only & is.na(mixed_layer_depth_m),
         displayed_depth_m = if_else(assumed_fully_mixed, 150,
                                     coalesce(mixed_layer_depth_m, mixed_layer_depth_lower_bound_m)),
         observation_type = case_when(assumed_fully_mixed ~ "Assumed 150 m",
                                      is.finite(mixed_layer_depth_m) ~ "Resolved depth",
                                      TRUE ~ "Measured lower bound")) |>
  select(-nominal_100_m_only)
mld_observed <- daily |> filter(between(year(date), 2019, 2025))

monthly_reference <- function(observations, clamp_lower = FALSE) {
  climatology <- observations |>
    mutate(year = year(date), month = month(date)) |>
    filter(!year %in% c(2021, 2022), is.finite(value)) |>
    summarise(value = mean(value), .by = c(year, month)) |>
    summarise(lower = mean(value) - sd(value), upper = mean(value) + sd(value),
              value = mean(value), n = n(), .by = month) |>
    filter(n >= 3)
  if (clamp_lower) climatology <- mutate(climatology, lower = pmax(0, lower))
  tibble(date = seq(as.Date("2019-01-15"), as.Date("2025-12-15"), by = "month")) |>
    mutate(month = month(date)) |> left_join(climatology, by = "month")
}
si_reference <- monthly_reference(si_daily)
mld_reference <- monthly_reference(transmute(daily, date, value = mixed_layer_depth_m),
                                   clamp_lower = TRUE)

style <- theme_bw(base_size = 9, base_family = "Times New Roman") +
  theme(panel.grid.minor = element_blank(), axis.text = element_text(colour = "black", face = "bold"),
        axis.title = element_text(face = "bold"),
        plot.tag = element_text(face = "bold"), plot.margin = margin(2, 3, 2, 2, unit = "mm"))
time_panel <- function(reference, colour, y_label, tag, y_scale, last_year) {
  ggplot() +
    annotate("rect", xmin = as.Date("2021-08-14"), xmax = as.Date("2021-10-21"),
             ymin = -Inf, ymax = Inf, fill = "firebrick", alpha = 0.08) +
    geom_ribbon(data = reference, aes(date, ymin = lower, ymax = upper), fill = colour, alpha = 0.12, na.rm = TRUE) +
    geom_line(data = reference, aes(date, value), colour = colour, linetype = "dashed",
              linewidth = 0.45, alpha = 0.7, na.rm = TRUE) +
    geom_vline(xintercept = as.Date("2021-08-14"), colour = "firebrick", linetype = "dashed", linewidth = 0.32) +
    geom_vline(xintercept = as.Date(c("2021-07-01", "2022-01-31")),
               colour = "grey25", linetype = "dashed", linewidth = 0.32) +
    scale_x_date(limits = as.Date(c("2019-01-01", sprintf("%d-12-31", last_year))),
                 breaks = as.Date(sprintf("%d-01-01", 2019:last_year)), date_labels = "%Y") +
    y_scale + labs(x = NULL, y = y_label, tag = tag) + style +
    theme(plot.tag.location = "panel", plot.tag.position = c(0, 1),
          plot.tag = element_text(face = "bold", hjust = 0, vjust = 1,
                                  margin = margin(1.2, 0, 0, 1.2, unit = "mm")))
}
p_si <- time_panel(si_reference, "#0072B2",
                   expression(bold(atop("Upper water column stability", (kg~m^{-2})))),
                   "a", scale_y_continuous(), 2025) +
  geom_line(data = si, aes(date, value), colour = "#0072B2", linewidth = 0.65)
p_mld <- time_panel(mld_reference, "#D55E00", "Mixed-layer depth (m)", "b", scale_y_reverse(), 2025) +
  geom_line(data = mld_observed, aes(date, displayed_depth_m), colour = "#D55E00", linewidth = 0.65) +
  geom_point(data = mld_observed, aes(date, displayed_depth_m, shape = observation_type),
             colour = "#A94100", fill = "white", size = 1.45, stroke = 0.55) +
  scale_shape_manual(values = c("Resolved depth" = 16, "Measured lower bound" = 25,
                                "Assumed 150 m" = 22), guide = "none")

profiles <- read_csv(file.path(ctd_dir, "ctd_ltp_temperature_profiles_jul2021_jan2022_plot_data.csv"),
                     show_col_types = FALSE)
mld_profiles <- daily |>
  filter(between(date, as.Date("2021-07-01"), as.Date("2022-01-31"))) |>
  mutate(month = month(date)) |>
  summarise(depth = if (any(is.finite(mixed_layer_depth_m))) mean(mixed_layer_depth_m, na.rm = TRUE)
            else min(displayed_depth_m), .by = month) |>
  mutate(below_profile_window = depth > 150, display_depth_m = pmin(depth, 149.2))
month_levels <- c(7:12, 1)
month_labels <- paste(month.abb[month_levels], c(rep(2021, 6), 2022), sep = "\n")
profile_month <- function(x) factor(x, levels = month_levels, labels = month_labels)
profiles <- mutate(profiles, panel = profile_month(month)) |> arrange(panel, depth_m)
mld_profiles <- mutate(mld_profiles, panel = profile_month(month))
hist <- filter(profiles, series == "Same-month historical climatology")
obs <- filter(profiles, series == "July 2021-January 2022 monthly mean")
temp_limits <- range(c(hist$lower_temperature_c, hist$upper_temperature_c, obs$value_temperature_c),
                     finite = TRUE)
p_temp <- ggplot() +
  geom_hline(yintercept = c(40, 60), linetype = "dashed", colour = "grey65", linewidth = 0.25) +
  geom_ribbon(data = hist, aes(y = depth_m, xmin = lower_temperature_c, xmax = upper_temperature_c),
              orientation = "y", fill = "#F4A6A1", alpha = 0.35) +
  geom_path(data = hist, aes(value_temperature_c, depth_m), colour = "#D73027", linetype = "dashed",
            linewidth = 0.32, alpha = 0.7) +
  geom_path(data = obs, aes(value_temperature_c, depth_m), colour = "#D73027", linewidth = 0.48) +
  geom_hline(data = filter(mld_profiles, !below_profile_window), aes(yintercept = display_depth_m),
             linetype = "dotdash", linewidth = 0.36) +
  geom_point(data = filter(mld_profiles, below_profile_window),
             aes(x = ceiling(temp_limits[2]) - 0.4, y = display_depth_m), shape = 25, size = 1.5, fill = "white") +
  facet_wrap(~panel, nrow = 1) +
  scale_x_continuous(limits = c(floor(temp_limits[1]), ceiling(temp_limits[2])),
                     breaks = c(5, 10, 20), expand = expansion(mult = 0.025)) +
  scale_y_reverse(limits = c(150, 0), breaks = seq(0, 150, 30), expand = expansion(mult = 0.01)) +
  labs(x = "Temperature", y = "Depth (m)", tag = "c") + style +
  theme(strip.text = element_text(face = "bold", size = 8),
        axis.text.x = element_text(size = 7), panel.spacing.x = grid::unit(1, "mm"))
ggsave(file.path(out, "fig_s13.png"), wrap_plots(p_si, p_mld, p_temp, ncol = 1, heights = c(1, 1.12, 1.05)),
       width = 12.7, height = 15.2, units = "cm", dpi = 1200, device = ragg::agg_png, bg = "white")
writeLines(paste(
  "Figure S13. Physical conditions at the Lake Tahoe Index Station. (a) Upper-water Sahoo stability index (1-100 m)",
  "and (b) density-threshold mixed-layer depth (MLD) during 2019-2025. Panel (b) and the MLD overlays in (c)",
  "use all usable conductivity CTD casts underlying Figure 6. MLD is the first crossing below 5 m of a density",
  "increase of 0.1 kg per cubic meter above the 1-5 m reference. Solid lines connect visits. Filled circles show",
  "resolved depths. Downward triangles show measured lower bounds. Open squares show visits with only nominal",
  "100 m casts (deepest bins 99-105 m) mixed to the bottom, drawn at an assumed 150 m for this figure.",
  "Dashed blue and orange curves and ribbons show other-year calendar-month means and one standard deviation, excluding 2021",
  "and 2022. The MLD reference uses resolved depths. Red shading marks the",
  "Caldor Fire. Black dashed lines bracket the profile months in (c). Solid red profiles show monthly mean",
  "temperatures in degrees Celsius. Dashed red curves and ribbons show same-month means and one standard deviation",
  "excluding each focal year. Dot-dash lines show monthly density-difference MLD. A downward triangle marks a depth beyond",
  "the 150 m profile window. When only lower bounds or assumed depths are available, the overlay uses the",
  "shallowest displayed depth that month. Gray dashed lines mark 40 and 60 m."
), file.path(out, "fig_s13_caption.txt"))
