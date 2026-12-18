# Run from the project root. Generate depth-stratified and integrated figures.
library(tidyverse)
library(patchwork)

out <- "analysis/leptolyngbya_simple"
seed_date <- as.Date("2021-07-14")
end_date <- as.Date("2022-06-30")
fire_start <- as.Date("2021-08-14")
fire_end <- as.Date("2021-10-21")
depth_labels <- c(Upper = "5-40 m", Lower = "60-90 m", Integrated = "5-90 m")
strata <- c("Upper", "Lower")
inventory <- read_csv("analysis/seasonal_opportunity/tables/profiles.csv", show_col_types = FALSE) |>
  filter(zone %in% names(depth_labels), extent == "sampled_depths", between(year(date), 2021L, 2025L),
         counting_unit %in% c("filament", "zero_no_reported_unit"),
         is.finite(abundance_units_m2)) |>
  transmute(zone, date, inventory_m2 = if_else(zone == "Integrated", biovolume_mm3_m2, abundance_units_m2)) |>
  filter(is.finite(inventory_m2)) |>
  arrange(date)
stopifnot(!anyDuplicated(inventory[c("zone", "date")]))

# Attribute each interval to its final visit. Divide by actual elapsed days.
rate_intervals <- inventory |>
  group_by(zone) |>
  transmute(start = lag(date), end = date, end_year = year(end),
            days = as.integer(end - start),
            rate_m2_day = (inventory_m2 - lag(inventory_m2)) / days) |>
  ungroup() |> filter(between(days, 7, 90))
positive_rates <- rate_intervals |> filter(rate_m2_day > 0) |>
  mutate(year = factor(end_year, levels = 2021:2025),
         period = if_else(between(end, as.Date("2021-08-01"), as.Date("2021-12-31")),
                          "Aug-Dec 2021", "Other intervals"))
reference_rates <- positive_rates |>
  filter(between(end_year, 2022L, 2025L))
reference_rate_summary <- reference_rates |>
  summarise(
    n_positive_intervals = n(),
    mean_rate_m2_day = mean(rate_m2_day),
    sd_rate_m2_day = sd(rate_m2_day),
    min_rate_m2_day = min(rate_m2_day),
    max_rate_m2_day = max(rate_m2_day),
    .by = zone
  )
seeds <- inventory |> filter(date == seed_date) |> select(zone, seed = inventory_m2)
stopifnot(setequal(seeds$zone, names(depth_labels)), all(seeds$seed > 0),
          setequal(seeds$zone, reference_rate_summary$zone))

projection <- expand_grid(zone = seeds$zone, date = seq(seed_date, end_date, by = "day")) |>
  left_join(seeds, by = "zone", relationship = "many-to-one") |>
  left_join(reference_rate_summary, by = "zone", relationship = "many-to-one") |>
  mutate(
    elapsed_days = as.integer(date - seed_date),
    projected_inventory_m2 = seed + mean_rate_m2_day * elapsed_days,
    lower_inventory_m2 = seed + min_rate_m2_day * elapsed_days,
    upper_inventory_m2 = seed + max_rate_m2_day * elapsed_days
  )
observed <- inventory |>
  filter(between(date, seed_date, end_date)) |>
  mutate(during_fire = between(date, fire_start, fire_end))

# Project the integrated mean rate plus or minus one sample SD from the same seed.
integrated_sd_projection <- projection |>
  filter(zone == "Integrated") |>
  transmute(
    date,
    lower = pmax(0, projected_inventory_m2 - sd_rate_m2_day * elapsed_days),
    upper = projected_inventory_m2 + sd_rate_m2_day * elapsed_days
  ) |>
  pivot_longer(c(lower, upper), names_to = "bound", values_to = "inventory_m2")

year_colours <- c("2021" = "#B84D00", "2022" = "#528637", "2023" = "#7B594B",
                  "2024" = "#478894", "2025" = "#B45B99")
figure_theme <- theme_bw(base_size = 11) + theme(axis.title = element_text(face = "bold"), axis.text = element_text(face = "bold")) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank())

series <- bind_rows(
  observed |> transmute(zone, date, inventory_m2, series = "Observed"),
  projection |> transmute(zone, date, inventory_m2 = projected_inventory_m2, series = "Mean 2022-2025 rate")
)
series_order <- c("Observed", "Mean 2022-2025 rate")

rows <- list()
for (depth_zone in names(depth_labels)) {
  depth_label <- depth_labels[[depth_zone]]
  integrated <- depth_zone == "Integrated"
  # Share axis limits between strata and scale the separate full-depth figure to its own data.
  scale_zones <- if (depth_zone %in% strata) strata else depth_zone
  rate_divisor <- if (integrated) 1 else 1e6
  inventory_divisor <- if (integrated) 1 else 1e9
  rate_limits <- range(positive_rates$rate_m2_day[positive_rates$zone %in% scale_zones] / rate_divisor)
  abundance_limits <- c(0, 1.05 * max(
    observed$inventory_m2[observed$zone %in% scale_zones],
    projection$upper_inventory_m2[projection$zone %in% scale_zones],
    if (integrated) integrated_sd_projection$inventory_m2
  ) / inventory_divisor)
  zone_rates <- filter(positive_rates, zone == depth_zone)
  rate_axis_label <- if (integrated) {
    expression(bold("Accumulation rate"~(mm^3~m^{-2}~d^{-1})))
  } else {
    bquote(.(depth_label)~"accumulation rate (10"^6~"filaments"~m^{-2}~d^{-1}*")")
  }
  # A single gain is displayed as a point because a violin needs multiple observations.
  violin_data <- zone_rates |> group_by(year) |> filter(n() >= 2L) |> ungroup()
  rates <- ggplot(zone_rates, aes(year, rate_m2_day / !!rate_divisor))
  if (integrated) {
    reference_summary <- filter(reference_rate_summary, zone == depth_zone)
    reference_sd_limits <- with(
      reference_summary,
      (mean_rate_m2_day + c(-1, 1) * sd_rate_m2_day) / rate_divisor
    )
    # Only positive bounds can be displayed on the logarithmic rate axis.
    reference_sd_limits <- reference_sd_limits[is.finite(reference_sd_limits) & reference_sd_limits > 0]
    rate_limits <- range(rate_limits, reference_sd_limits)
    rates <- rates +
      annotate("rect", xmin = -Inf, xmax = Inf,
               ymin = reference_summary$min_rate_m2_day / rate_divisor,
               ymax = reference_summary$max_rate_m2_day / rate_divisor,
               fill = "grey95")
  }
  rates <- rates +
    geom_violin(data = violin_data, aes(fill = year), width = .82, scale = "width",
                trim = TRUE, alpha = .36, colour = NA) +
    geom_point(aes(colour = year, shape = period),
               position = position_jitter(width = .095, height = 0, seed = 2021),
               size = 2, alpha = .9) +
    scale_fill_manual(values = year_colours, guide = "none") +
    scale_colour_manual(values = year_colours, guide = "none") +
    scale_shape_manual(NULL, values = c("Aug-Dec 2021" = 17, "Other intervals" = 1),
                       breaks = c("Other intervals", "Aug-Dec 2021"),
                       guide = if (integrated) "none" else "legend") +
    scale_x_discrete(limits = as.character(2021:2025)) +
    scale_y_log10(limits = rate_limits, breaks = if (integrated) 10^(-5:4) else 10^(-3:3),
                  labels = if (integrated) scales::label_log() else scales::label_number()) +
    labs(x = "Year", y = rate_axis_label) +
    figure_theme +
    theme(axis.title.y = element_text(face = "bold", margin = margin(l = 6, r = 3)))
  if (integrated) {
    reference_extremes <- zone_rates |>
      filter(end_year >= 2022L,
             rate_m2_day %in% c(reference_summary$min_rate_m2_day,
                                         reference_summary$max_rate_m2_day))
    rates <- rates +
      geom_hline(yintercept = reference_sd_limits,
                 linetype = "dotted", linewidth = .5, colour = "grey40") +
      geom_hline(yintercept = reference_summary$mean_rate_m2_day / rate_divisor,
                 linetype = "dashed", linewidth = .5, colour = "black")
    # Use the same jitter for every point so the filled markers cover their open counterparts.
    rates <- rates +
      geom_point(data = mutate(zone_rates, is_extreme = end %in% reference_extremes$end),
                 aes(colour = year, alpha = is_extreme),
                 shape = 16, size = 2, show.legend = FALSE,
                 position = position_jitter(width = .095, height = 0, seed = 2021)) +
      scale_alpha_manual(values = c("FALSE" = 0, "TRUE" = 1), guide = "none")
  }

  zone_series <- filter(series, zone == depth_zone)
  mean_colour <- if (integrated) "black" else "#994100"
  band_colour <- if (integrated) "grey55" else "#994100"
  trajectory_labels <- if (integrated) c("Observed biovolume", "Projected biovolume") else series_order
  sd_lines <- if (integrated) {
    geom_line(data = filter(integrated_sd_projection, inventory_m2 > 0),
              aes(date, inventory_m2, group = bound),
              inherit.aes = FALSE, colour = "grey40", linetype = "dotted", linewidth = .5)
  }
  inventory_scale <- if (integrated) {
    scale_y_log10(breaks = 10^(0:5), labels = scales::label_log())
  } else {
    scale_y_continuous(limits = abundance_limits, expand = expansion(mult = c(.025, 0)),
                       labels = scales::label_number())
  }
  inventory_axis_label <- if (integrated) {
    expression(bold(bolditalic(Leptolyngbya)~biovolume~(mm^3~m^{-2})))
  } else {
    expression(italic(Leptolyngbya)~"(10"^9~"filaments"~m^{-2}*")")
  }
  zone_observed <- filter(observed, zone == depth_zone)
  if (integrated) {
    # Log axes leave analytical zeros blank and break the observed line there.
    zone_series <- mutate(zone_series, inventory_m2 = if_else(inventory_m2 > 0, inventory_m2, NA_real_))
    zone_observed <- filter(zone_observed, inventory_m2 > 0)
  }
  trajectory <- ggplot(zone_series, aes(date, inventory_m2 / !!inventory_divisor, colour = series, linetype = series)) +
    annotate("rect", xmin = fire_start, xmax = fire_end,
             ymin = if (integrated) 0 else -Inf, ymax = Inf,
             fill = "#D55E00", alpha = .11) +
    geom_ribbon(data = filter(projection, zone == depth_zone),
                aes(date, ymin = lower_inventory_m2 / !!inventory_divisor, ymax = upper_inventory_m2 / !!inventory_divisor,
                    fill = "2022-2025 min-max rates"),
                inherit.aes = FALSE, alpha = .23) +
    sd_lines +
    geom_line(linewidth = .8, na.rm = TRUE) +
    geom_point(data = zone_observed,
               aes(date, inventory_m2 / !!inventory_divisor, shape = during_fire),
               inherit.aes = FALSE, colour = "#08519C", fill = "white", size = 1.8) +
    scale_shape_manual(values = c("FALSE" = 21, "TRUE" = 16), guide = "none") +
    scale_fill_manual(NULL, values = c("2022-2025 min-max rates" = band_colour),
                      guide = if (integrated) "none" else "legend") +
    scale_colour_manual(NULL, values = c("Observed" = "#08519C", "Mean 2022-2025 rate" = mean_colour),
                        breaks = series_order, labels = trajectory_labels) +
    scale_linetype_manual(NULL, values = c("Observed" = "solid", "Mean 2022-2025 rate" = "dashed"),
                          breaks = series_order, labels = trajectory_labels) +
    scale_x_date(breaks = c(seq(as.Date("2021-07-01"), end_date, by = "2 months"), end_date),
                 date_labels = "%b\n%Y", limits = c(as.Date("2021-07-01"), end_date)) +
    inventory_scale +
    labs(x = NULL, y = inventory_axis_label) +
    figure_theme
  rows[[depth_zone]] <- list(rates, trajectory)
}

figure <- wrap_plots(c(rows$Upper, rows$Lower), ncol = 2, guides = "collect",
                     widths = c(1, 1.2)) + plot_annotation(tag_levels = "a")
ggsave(file.path(out, "leptolyngbya_maximum_rate_projection.png"),
       figure & theme(legend.position = "bottom"),
       width = 10, height = 8, dpi = 450, bg = "white")

integrated_trajectory <- rows$Integrated[[2]] +
  guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2)) +
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
        legend.key.height = grid::unit(11, "pt"))
integrated_figure <- wrap_plots(rows$Integrated[[1]], integrated_trajectory, ncol = 2, guides = "keep",
                               widths = c(1, .88)) + plot_annotation(tag_levels = "a")
ggsave("figures/supplemental_final/Figure_Sx_projected_leptolyngbya_accumulation.png",
       integrated_figure,
       width = 8.5, height = 4.5, dpi = 450, bg = "white")

supplement <- "figures/supplemental_final/Figure_Sx_projected_leptolyngbya_accumulation"
reference <- filter(reference_rate_summary, zone == "Integrated")
writeLines(paste(
  "Figure Sx. Observed and projected Leptolyngbya biovolume integrated over the sampled 5-90 m profile at Lake Tahoe.",
  "(a) Positive net accumulation rates (cubic millimeters per square meter per day) are the inventory changes",
  "between successive compatible visits 7-90 days apart divided by elapsed days. Points are grouped by the year of",
  "the final visit. Triangles mark intervals ending in August-December 2021. The dashed line marks the mean of",
  sprintf("the %d positive rates ending in 2022-2025.", reference$n_positive_intervals),
  "Filled circles and the gray band mark the minimum and maximum. The dotted line marks the mean plus one sample",
  "standard deviation. The lower rate bound is nonpositive and lies outside the logarithmic axis.",
  "(b) The black dashed line adds the mean reference rate each day to the observed 14 July 2021 biovolume inventory",
  "through 30 June 2022. The gray band shows projections at the minimum and maximum reference rates.",
  "Dotted lines project the mean rate plus or minus one standard deviation wherever the inventory is positive.",
  "Orange shading marks the Caldor Fire (14 August-21 October 2021). The reference includes early 2022 observations.",
  "Both y axes use base-10 logarithmic scales. The projection is calculated in linear biovolume units."
), paste0(supplement, "_caption.txt"))

numbered_dir <- "figures/supplemental_final/numbered"
dir.create(numbered_dir, recursive = TRUE, showWarnings = FALSE)
rate_intervals |> filter(zone == "Integrated") |>
  transmute(start, end, end_year, days, rate_mm3_m2_day = rate_m2_day,
            reference = end_year >= 2022L & rate_m2_day > 0) |>
  write_csv(file.path(numbered_dir, "fig_s8_rates.csv"))
projection_at_visits <- select(filter(observed, zone == "Integrated"), date, observed_mm3_m2 = inventory_m2)
projection |> filter(zone == "Integrated") |>
  transmute(date, projected_mm3_m2 = projected_inventory_m2, minimum_mm3_m2 = lower_inventory_m2,
            maximum_mm3_m2 = upper_inventory_m2,
            lower_sd_mm3_m2 = pmax(0, projected_inventory_m2 - sd_rate_m2_day * elapsed_days),
            upper_sd_mm3_m2 = projected_inventory_m2 + sd_rate_m2_day * elapsed_days) |>
  left_join(projection_at_visits, by = "date", relationship = "one-to-one") |>
  write_csv(file.path(numbered_dir, "fig_s8_projection.csv"), na = "")
