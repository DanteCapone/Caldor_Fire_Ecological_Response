# Figure S12. Compare deposited nitrogen with measured water-column and phytoplankton inventories.
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(readr)
})

output_dir <- file.path("analysis", "leptolyngbya_nitrogen_budget_2021", "outputs")
read_output <- function(filename) {
  read_csv(file.path(output_dir, filename), show_col_types = FALSE)
}

integrate_column <- function(depth_m, concentration_ug_n_l, bottom_m) {
  stopifnot(
    !anyDuplicated(depth_m), all(is.finite(depth_m)),
    all(is.finite(concentration_ug_n_l)), min(depth_m) == 0,
    is.finite(bottom_m), bottom_m > 0, bottom_m <= max(depth_m)
  )
  knots_m <- sort(c(depth_m[depth_m < bottom_m], bottom_m))
  concentration <- approx(depth_m, concentration_ug_n_l, xout = knots_m)$y
  # 1 ug N/L integrated over 1 m equals 1 mg N/m2.
  sum(diff(knots_m) * (head(concentration, -1) + tail(concentration, -1)) / 2)
}

budget <- read_output("mixed_layer_n_budget_time_series.csv")
fixed_bottom_m <- 90
background_date <- unique(budget$background_profile_date)
biological_reference_date <- unique(budget$biological_reference_date)
stopifnot(length(background_date) == 1L, length(biological_reference_date) == 1L)

# Use the accepted LTP profiles with the existing 5 m value carried to 0 m.
fixed_stock <- read_output("leptolyngbya_n_profiles_2021.csv") |>
  semi_join(filter(budget, profile_complete), by = "date") |>
  group_by(date) |>
  summarise(
    leptolyngbya_n_stock_mg_m2 = integrate_column(
      depth_m, n_concentration_ug_n_l, fixed_bottom_m
    ),
    .groups = "drop"
  )
reference_stock <- filter(fixed_stock, date == biological_reference_date)$leptolyngbya_n_stock_mg_m2
stopifnot(length(reference_stock) == 1L)

lake_profiles <- read_output("lake_water_n_profiles_2021.csv")
fixed_background <- lake_profiles |>
  filter(date == background_date) |>
  group_by(analyte) |>
  summarise(
    background_n_mg_m2 = integrate_column(depth_m, n_concentration_ug_n_l, fixed_bottom_m),
    .groups = "drop"
  )
stopifnot(setequal(fixed_background$analyte, budget$analyte))

# Apply the same mid-lake areal flux to a 1 m2 surface footprint for both
# scenarios. Assume all excess input is retained in the selected layer.
common_inputs <- budget |>
  select(date, analyte, mld_used_m, mixed_layer_depth_m, background_profile_date,
         biological_reference_date, lake_n_station, biological_station,
         cumulative_excess_atmospheric_n_mg_m2, atmospheric_missing_coverage_days,
         atmospheric_input_method)

fixed_column <- common_inputs |>
  left_join(fixed_stock, by = "date", relationship = "many-to-one") |>
  left_join(fixed_background, by = "analyte", relationship = "many-to-one") |>
  mutate(
    column = "Fixed 0-90 m",
    integration_bottom_m = fixed_bottom_m,
    depth_coverage = "Fixed depth, including 0-5 m biological surface fill",
    biological_reference_n_mg_m2 = reference_stock,
    integration_method = paste(
      "Trapezoidal integration from 0 to 90 m, with the 5 m biological",
      "value held through 0-5 m and linear interpolation of background N at 90 m"
    )
  )

mixed_column <- budget |>
  select(all_of(names(common_inputs)), integration_bottom_m, integration_method,
         depth_coverage = mixed_layer_coverage,
         leptolyngbya_n_stock_mg_m2 = n_inventory_mg_m2,
         biological_reference_n_mg_m2 = prefire_reference_n_inventory_mg_m2,
         background_n_mg_m2 = background_mixed_layer_n_mg_m2) |>
  mutate(column = "Date-specific mixed layer")

result <- bind_rows(mixed_column, fixed_column) |>
  mutate(
    leptolyngbya_n_increase_mg_m2 = pmax(leptolyngbya_n_stock_mg_m2 - biological_reference_n_mg_m2, 0),
    deposition_to_stock_increase = if_else(
      leptolyngbya_n_increase_mg_m2 > 0,
      cumulative_excess_atmospheric_n_mg_m2 / leptolyngbya_n_increase_mg_m2, NA_real_
    ),
    background_plus_excess_deposition_n_mg_m2 =
      background_n_mg_m2 + cumulative_excess_atmospheric_n_mg_m2,
    accounting_residual_n_mg_m2 = background_plus_excess_deposition_n_mg_m2 - leptolyngbya_n_increase_mg_m2,
    deposition_station = "MLTP",
    deposition_retention_fraction = 1,
    # mg N/m2 divided by mixed-layer thickness in metres equals ug N/L.
    deposition_mixed_layer_ug_n_l = if_else(
      is.finite(mixed_layer_depth_m) & mixed_layer_depth_m > 0,
      cumulative_excess_atmospheric_n_mg_m2 / mixed_layer_depth_m, NA_real_
    ),
    accounting_scope = "One water column per unit surface area using the mid-lake collector record",
    statistical_correction = "None; descriptive accounting scenario"
  ) |>
  relocate(column, date, analyte, integration_bottom_m, depth_coverage) |>
  arrange(date, column, analyte)

# Recover the existing mixed-layer result and equate the two columns when
# the same mixed-layer budget was truncated to 90 m.
mixed_residual <- filter(result, column == "Date-specific mixed layer") |>
  left_join(select(budget, date, analyte, expected = accounting_residual_n_mg_m2),
            by = c("date", "analyte"), relationship = "one-to-one")
stopifnot(isTRUE(all.equal(mixed_residual$accounting_residual_n_mg_m2, mixed_residual$expected)))
matching_depths <- filter(result, integration_bottom_m == fixed_bottom_m) |>
  group_by(date, analyte) |>
  filter(n() == 2L) |>
  summarise(residual_span = diff(range(accounting_residual_n_mg_m2)), .groups = "drop")
stopifnot(all(matching_depths$residual_span < 1e-8))

write_csv(result, file.path(output_dir, "single_column_n_budget_2021.csv"), na = "")

# Plot the areal mass balance and the underlying observations.
figure_dir <- file.path(dirname(output_dir), "figures")
fire_start <- as.Date("2021-08-14")
fire_end <- as.Date("2021-10-21")
stock_label <- "Leptolyngbya N increase (0-90 m)"
din_label <- "Excess DIN"
tn_label <- "Excess operational TN"
labels <- c(din_label, tn_label, stock_label)
colours <- setNames(c("#0072B2", "#D55E00", "#009E73"), labels)

budget_theme <- theme_bw(base_size = 10, base_family = "Times New Roman") + theme(axis.title = element_text(face = "bold"), axis.text = element_text(face = "bold")) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    legend.position = "bottom",
    axis.text = element_text(face = "bold", colour = "black", size = 9),
    plot.tag = element_text(face = "bold")
  )

fixed <- filter(result, column == "Fixed 0-90 m")
stock <- distinct(fixed, date, leptolyngbya_n_increase_mg_m2) |>
  transmute(date, component = stock_label, areal_n_mg_m2 = leptolyngbya_n_increase_mg_m2)
deposition <- fixed |>
  transmute(
    date,
    component = if_else(analyte == "DIN", din_label, tn_label),
    areal_n_mg_m2 = cumulative_excess_atmospheric_n_mg_m2
  )
mass_series <- bind_rows(stock, deposition)
peak <- slice_max(stock, areal_n_mg_m2, n = 1, with_ties = FALSE)
fire_end_deposition <- read_output("atmospheric_n_cumulative_at_biological_dates.csv") |>
  filter(cutoff_type == "fire_end", cutoff_date == fire_end) |>
  transmute(
    date = cutoff_date, component = if_else(analyte == "DIN", din_label, tn_label),
    areal_n_mg_m2 = excess_gapfilled_mg_m2
  )
stopifnot(nrow(fire_end_deposition) == 2L, !anyDuplicated(fire_end_deposition$component))

window_labels <- c(
  paste("Deposition through", format(fire_end, "%d %b")),
  paste("Deposition through", format(peak$date, "%d %b"))
)
comparison <- bind_rows(
  bind_rows(fire_end_deposition, mutate(peak, date = fire_end)),
  filter(mass_series, date == peak$date)
) |>
  mutate(
    window = factor(date, levels = c(fire_end, peak$date), labels = window_labels),
    component = factor(component, levels = labels)
  )
mass_plot <- ggplot(comparison, aes(component, areal_n_mg_m2, fill = component)) +
  geom_col(width = 0.64, colour = "grey25", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.1f", areal_n_mg_m2)),
            family = "Times New Roman", size = 3.5, vjust = -0.45) +
  facet_wrap(~window, nrow = 1) +
  scale_fill_manual(values = colours, guide = "none") +
  scale_x_discrete(labels = expression(
    atop("Excess", "DIN"),
    atop("Excess", "operational TN"),
    atop("Peak "*italic(Leptolyngbya), "increase (0-90 m)")
  )) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15)),
                     breaks = scales::breaks_pretty(n = 4)) +
  labs(x = NULL, y = expression("N stock increase or deposition"~(mg~N~m^{-2}))) +
  budget_theme

fire_band <- annotate("rect", xmin = fire_start, xmax = fire_end + 1,
                      ymin = -Inf, ymax = Inf, fill = "#E69F00", alpha = 0.1)
plot_start <- as.Date("2021-07-01")
plot_end <- as.Date("2021-12-31")
date_axis <- scale_x_date(
  limits = c(plot_start, plot_end), breaks = seq(plot_start, plot_end, by = "month"),
  date_labels = "%b"
)

lake_inventory <- lake_profiles |>
  group_by(date, sample_id, analyte) |>
  summarise(
    lake_n_inventory_mg_m2 = integrate_column(depth_m, n_concentration_ug_n_l, fixed_bottom_m),
    .groups = "drop"
  ) |>
  mutate(
    station = "MLTP", top_m = 0, bottom_m = fixed_bottom_m,
    method = "Trapezoidal integration with linear interpolation at 90 m",
    source = file.path(output_dir, "lake_water_n_profiles_2021.csv")
  )
write_csv(lake_inventory, file.path(output_dir, "single_column_lake_n_inventory_2021.csv"))

wildfire_labels <- c("Deposition DIN", "Deposition TN")
lake_labels <- c("Lake DIN", "Lake TN")
time_stock_label <- "Leptolyngbya"
time_labels <- c(wildfire_labels, lake_labels, time_stock_label)
time_legend <- as.expression(c(as.list(c(wildfire_labels, lake_labels)), list(quote(italic(Leptolyngbya)))))
time_colours <- setNames(c(rep("#D55E00", 2), rep("#0072B2", 2), "#009E73"), time_labels)
time_linetypes <- setNames(c("solid", "dashed", "solid", "dashed", "solid"), time_labels)
lake_series <- transmute(
  lake_inventory, date, areal_n_mg_m2 = lake_n_inventory_mg_m2,
  component = if_else(analyte == "DIN", lake_labels[1], lake_labels[2])
)
inventory_series <- bind_rows(
  mutate(stock, component = time_stock_label),
  transmute(deposition, date, areal_n_mg_m2,
            component = if_else(component == din_label, wildfire_labels[1], wildfire_labels[2])),
  lake_series
)

plot_inventory_series <- function(series) {
  ggplot(series, aes(date, areal_n_mg_m2, colour = component, linetype = component)) +
    fire_band +
    geom_line(linewidth = 0.72) +
    geom_point(size = 1.65, na.rm = TRUE) +
    scale_colour_manual(NULL, values = time_colours, breaks = time_labels, labels = time_legend) +
    scale_linetype_manual(NULL, values = time_linetypes, breaks = time_labels, labels = time_legend) +
    scale_y_continuous(
      transform = scales::transform_pseudo_log(sigma = 25),
      breaks = c(0, 50, 100, 300, 1000, 3000, 6000),
      labels = scales::label_comma()
    ) +
    date_axis +
    labs(x = NULL) +
    budget_theme +
    guides(colour = guide_legend(nrow = 1))
}

mass_over_time <- plot_inventory_series(inventory_series) +
  labs(y = expression(bold(atop("N inventory", (mg~N~m^{-2})))))

# Connect QA-accepted observations across missing intervals as a visual guide.
interval_observations <- read_output("atmospheric_n_deposition_intervals.csv") |>
  mutate(date = as.Date(interval_midpoint, tz = "America/Los_Angeles")) |>
  filter(between(date, plot_start, plot_end), qa_code == "OK") |>
  transmute(date, DIN = din_load_mg_m2, TN = tn_load_mg_m2) |>
  tidyr::pivot_longer(c(DIN, TN), names_to = "analyte", values_to = "areal_n_mg_m2") |>
  filter(is.finite(areal_n_mg_m2))

raw_series <- bind_rows(
  transmute(interval_observations, date, areal_n_mg_m2,
            component = if_else(analyte == "DIN", wildfire_labels[1], wildfire_labels[2])),
  lake_series,
  distinct(fixed, date, leptolyngbya_n_stock_mg_m2) |>
    transmute(date, areal_n_mg_m2 = leptolyngbya_n_stock_mg_m2,
              component = time_stock_label)
)

raw_over_time <- plot_inventory_series(raw_series) +
  labs(y = expression(bold(atop("N inventory/load", (mg~N~m^{-2})))))

time_plot <- (
  patchwork::wrap_plots(mass_over_time, raw_over_time, ncol = 1, guides = "collect") +
    patchwork::plot_annotation(tag_levels = "a")
) & theme(legend.position = "bottom")

ggsave(file.path(figure_dir, "nitrogen_mass_balance_single_column_2021.png"),
       mass_plot, width = 7.09, height = 4.5, units = "in", dpi = 600,
       device = ragg::agg_png, bg = "white")
ggsave(file.path(figure_dir, "mixed_layer_deposition_single_column_2021.png"),
       time_plot, width = 7.09, height = 6.2, units = "in", dpi = 600,
       device = ragg::agg_png, bg = "white")

supplement_path <- file.path("figures", "supplemental_final", "Figure_Sx_nitrogen_time_series.png")
stopifnot(file.copy(
  file.path(figure_dir, "mixed_layer_deposition_single_column_2021.png"),
  supplement_path, overwrite = TRUE
))
