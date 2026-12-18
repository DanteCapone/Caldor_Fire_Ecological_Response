# Figure 5 final v2 -- render from verified, saved numerical outputs.
# Run from the project root with Rscript scripts/main_figures/figure_5_final_v2.R.
# Reuses the ecosystem recovery estimates and S12 stability and mixed-layer depths.
# Dashed dates mark first observed post-ignition net loss.
# Net loss is a signed difference between adjacent sampled inventories.
suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(ragg)
})
source("R/shared/aesthetics.R")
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

figure_theme <- theme_bw(base_size = 8.5, base_family = BASE_FAMILY) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "#ECECEC", linewidth = 0.22),
    axis.text = element_text(size = 8.5, colour = "grey20"),
    axis.title = element_text(size = 8.5, face = "bold"),
    strip.text = element_text(size = 8.5, face = "bold"),
    strip.background = element_rect(fill = "grey94", colour = "grey75"),
    plot.title = element_text(size = 9, face = "bold"),
    plot.tag = element_text(size = 10, face = "bold", hjust = 1, vjust = 1),
    plot.tag.position = c(0.99, 0.99),
    legend.title = element_text(size = 8.5, face = "bold"),
    legend.text = element_text(size = 8.5),
    legend.key.height = unit(2.4, "mm"),
    legend.key.width = unit(4.0, "mm"),
    plot.margin = margin(1.2, 1.8, 1.2, 1.8, "mm")
  )

display_group_levels <- c(
    "Radiative", "Nutrient", "Runoff", "Biological"
)
short_variable <- function(x) {
  phyto_label <- str_detect(x, "^(Community composition|Leptolyngbya abundance|Phytoplankton)")
  if_else(phyto_label, str_replace(x, "60-105 m", "60-90 m"), x) %>%
    str_replace("Community composition \\(Bray-Curtis; ", "Community departure (") %>%
    str_replace("Leptolyngbya abundance \\(", "Leptolyngbya (") %>%
    str_replace("Phytoplankton abundance \\(", "Phyto. abundance (") %>%
    str_replace("Phytoplankton biovolume \\(", "Phyto. biovolume (") %>%
    str_replace("Chlorophyll-a sum \\(", "Chl-a sum (") %>%
    str_replace("Atmospheric deposition DIN:SRP molar ratio", "DIN:SRP molar ratio") %>%
    str_replace("Atmospheric deposition ", "") %>%
    str_replace("Runoff discharge \\(Upper Truckee \\+ Blackwood\\)", "Runoff discharge") %>%
    str_replace("In-lake 0-10 m TRP", "TRP (in-lake 0-10 m)") %>%
    str_replace("Secchi depth \\(m\\)", "Secchi depth") %>%
    str_replace("PAR 1% depth \\(m\\)", "PAR 1% depth") %>%
    str_replace("PM2.5 \\(µg m⁻³\\)", "PM2.5")
}
italicize_leptolyngbya_axis <- function(labels) {
  lapply(labels, function(label) {
    if (str_starts(label, "Leptolyngbya")) {
      suffix <- str_remove(label, "^Leptolyngbya")
      bquote(bolditalic(Leptolyngbya) * bold(.(suffix)))
    } else {
      bquote(bold(.(label)))
    }
  })
}

recovery_plot_data <- recovery_export %>%
  filter(classification == "affected", is.finite(selected_recovery_months)) %>%
  mutate(
    display_group = case_when(
      pathway == "Radiative" ~ "Radiative",
      pathway == "Nutrient" ~ "Nutrient",
      pathway == "Runoff" ~ "Runoff",
      pathway == "Biological" ~ "Biological"
    ),
    display_group = factor(display_group, levels = display_group_levels),
    row_label = short_variable(variable),
    sensitivity_n = rowSums(is.finite(as.matrix(
      pick(sensitivity_1obs, sensitivity_2obs, sensitivity_3obs)
    ))),
    show_sensitivity_interval = sensitivity_n >= 2L,
    return_direction = factor(
      return_direction,
      levels = c(
        "Negative anomaly returning upward",
        "Positive anomaly returning downward",
        "No directional anomaly"
      )
    )
  ) %>%
  arrange(display_group, selected_recovery_months, row_label) %>%
  mutate(row_label = factor(row_label, levels = rev(unique(row_label))))

fire_end_months <- as.numeric(FIRE_END - FIRE_START) / MONTH_DAYS
recovery_colours <- c(
  "Radiative" = "#F59842",
  "Nutrient" = "#CC79A7",
  "Runoff" = "#0072B2",
  "Biological" = "#009E73"
)
p_recovery <- ggplot(
  recovery_plot_data,
  aes(selected_recovery_months, row_label, colour = display_group)
) +
  geom_vline(xintercept = fire_end_months, colour = "firebrick",
             linetype = "dashed", linewidth = 0.42) +
  geom_segment(
    data = filter(recovery_plot_data, show_sensitivity_interval),
    aes(x = sensitivity_min, xend = sensitivity_max,
        y = row_label, yend = row_label),
    linewidth = 0.42, alpha = 0.75
  ) +
  geom_point(aes(shape = return_direction), size = 2.25, fill = "white", stroke = 0.75) +
  ggh4x::facet_grid2(
    display_group ~ ., scales = "free_y", space = "free_y", switch = "y",
    strip = ggh4x::strip_themed(
      text_y = ggh4x::elem_list_text(
        colour = unname(recovery_colours[display_group_levels]),
        face = "bold", size = 9.3, angle = 0, hjust = 1
      )
    )
  ) +
  scale_colour_manual(values = recovery_colours, guide = "none") +
  scale_shape_manual(
    values = c(
      "Negative anomaly returning upward" = 24,
      "Positive anomaly returning downward" = 25,
      "No directional anomaly" = 21
    ),
    labels = c(
      "Negative anomaly returning upward" = "Negative \u2191",
      "Positive anomaly returning downward" = "Positive \u2193",
      "No directional anomaly" = "No directional anomaly"
    ),
    name = NULL,
    guide = guide_legend(
      ncol = 1, byrow = TRUE,
      override.aes = list(size = 1.65, stroke = 0.60)
    )
  ) +
  scale_x_continuous(
    limits = c(0, max(recovery_plot_data$sensitivity_max, na.rm = TRUE) + 1),
    breaks = seq(0, 24, by = 3), expand = expansion(mult = c(0.01, 0.02))
  ) +
  scale_y_discrete(labels = italicize_leptolyngbya_axis) +
  labs(
    tag = "c", title = "Ecosystem Recovery",
    x = "Months since Caldor Fire ignition",
    y = NULL
  ) +
  figure_theme +
  theme(
    strip.placement = "outside",
    strip.text.y.left = element_text(angle = 0, hjust = 1),
    strip.background = element_blank(),
    panel.spacing.y = unit(0.3, "mm"),
    panel.grid.major.y = element_blank(),
    legend.position = "inside", legend.position.inside = c(0.985, 0.985),
    legend.justification = c(1, 1),
    legend.direction = "vertical",
    legend.background = element_rect(fill = alpha("white", 0.86), colour = NA),
    legend.text = element_text(size = 6.8),
    legend.key.width = unit(3.0, "mm"),
    legend.spacing.x = unit(0.6, "mm"),
    legend.margin = margin(0.5, 0.8, 0.5, 0.8, "mm"),
    plot.title = element_text(hjust = 0.5),
    plot.margin = margin(1, 2, 1, 9, "mm")
  )

# Use the original visit dates and preserve the separate source and censoring
# flags. The March 3 exclusion applies only to the mixed-layer lower bound.
physical_display <- physical %>%
  filter(between(date, DISPLAY_START, DISPLAY_END)) %>%
  arrange(date) %>%
  mutate(
    show_stability_in_figure = is.finite(upper_water_si_kg_m2),
    show_mld_in_figure = is.finite(plotted_mixed_layer_depth_m) &
      !is.na(mld_censored_below_profile) &
      !(date == as.Date("2022-03-03") & mld_censored_below_profile &
          mixed_layer_depth_lower_bound_m %in% 132)
  )

STABILITY_AXIS_MAX_KG_M2 <- 1400
MLD_AXIS_MAX_M <- 160
mld_to_stability_axis <- function(depth_m) {
  STABILITY_AXIS_MAX_KG_M2 * (1 - depth_m / MLD_AXIS_MAX_M)
}
stability_display <- filter(physical_display, show_stability_in_figure)
mld_display <- physical_display %>%
  filter(show_mld_in_figure) %>%
  mutate(
    mld_plot_y = mld_to_stability_axis(plotted_mixed_layer_depth_m),
    mld_symbol = case_when(
      !mld_censored_below_profile ~ "resolved_mld",
      mld_source_class == "LISST temperature-only" ~ "lisst_mld_bound",
      mld_source_class == "Conductivity CTD" ~ "ctd_mld_bound"
    )
  )
stopifnot(
  nrow(stability_display) > 1L, nrow(mld_display) > 1L,
  !anyDuplicated(physical_display$date), !anyNA(mld_display$mld_symbol),
  all(between(stability_display$upper_water_si_kg_m2, 0, STABILITY_AXIS_MAX_KG_M2)),
  all(between(mld_display$plotted_mixed_layer_depth_m, 0, MLD_AXIS_MAX_M))
)
write_csv(physical_display, file.path(OUT_DIR, "figure_5_final_v2_physical_visits.csv"))
write_csv(filter(physical_display, between(date, as.Date("2022-01-01"), as.Date("2022-04-30"))),
          file.path(OUT_DIR, "figure_5_final_v2_winter_mld_audit.csv"))

loss_lines <- geom_vline(
  data = first_loss,
  aes(xintercept = date, colour = if_else(depth_zone == "5-40 m", "#555555", "#000000")),
  linetype = "dashed", linewidth = 0.65, show.legend = FALSE
)

time_scale <- scale_x_date(
  limits = c(DISPLAY_START, DISPLAY_END),
  breaks = seq(DISPLAY_START, DISPLAY_END, by = "2 months"), date_labels = "%b\n%Y",
  oob = scales::oob_keep, expand = expansion(add = 7)
)

plot_physical <- ggplot() +
  annotate(
    "rect", xmin = FIRE_START, xmax = FIRE_END, ymin = -Inf, ymax = Inf,
    fill = "firebrick", alpha = 0.07
  ) +
  geom_line(
    data = stability_display,
    aes(date, upper_water_si_kg_m2),
    colour = "#6A3D9A", linewidth = LO_LW_THICK
  ) +
  geom_point(
    data = stability_display,
    aes(date, upper_water_si_kg_m2, shape = stability_source_class),
    fill = "white", colour = "#6A3D9A",
    size = 1.8, stroke = 0.4
  ) +
  geom_line(
    data = mld_display,
    aes(date, mld_plot_y),
    colour = "#D55E00", linewidth = LO_LW_THICK
  ) +
  geom_point(
    data = mld_display,
    aes(date, mld_plot_y, shape = mld_symbol),
    fill = "white", colour = "#D55E00", size = 2.3, stroke = 0.6
  ) +
  scale_shape_manual(
    values = c("Conductivity CTD" = 21, "LISST temperature-only" = 22,
               resolved_mld = 24, ctd_mld_bound = 25, lisst_mld_bound = 23),
    guide = "none"
  ) +
  geom_hline(
    yintercept = mld_to_stability_axis(90),
    colour = "#994100", linetype = "dashed", linewidth = 0.70
  ) +
  loss_lines +
  scale_colour_identity() +
  scale_y_continuous(
    limits = c(0, STABILITY_AXIS_MAX_KG_M2),
    breaks = c(0, 400, 800, 1200),
    name = expression(atop("Upper water column", "stability index (kg " * m^{-2} * ")")),
    sec.axis = sec_axis(
      ~ MLD_AXIS_MAX_M * (1 - . / STABILITY_AXIS_MAX_KG_M2),
      name = "Mixed-layer depth (m)", breaks = c(0, 40, 80, 120, 160)
    )
  ) +
  time_scale +
  labs(x = NULL, tag = "b") +
  lo_theme(base_size = 8.5) +
  theme(
    axis.text.x = element_blank(), axis.ticks.x = element_blank(),
    axis.title.y.left = element_text(colour = "#6A3D9A"),
    axis.text.y.left = element_text(colour = "#6A3D9A"),
    axis.ticks.y.left = element_line(colour = "#6A3D9A"),
    axis.title.y.right = element_text(colour = "#D55E00"),
    axis.text.y.right = element_text(colour = "#D55E00"),
    axis.ticks.y.right = element_line(colour = "#D55E00"),
    plot.tag.position = c(0.90, 0.97),
    plot.tag = element_text(hjust = 1, vjust = 1, face = "bold", family = LO_FONT)
  )

# Relabel the retained panels for the new two-column composition.
p_recovery <- p_recovery +
  labs(tag = "a", title = "Ecosystem recovery") +
  theme(plot.margin = margin(2, 4, 2, 1, "mm"))
plot_physical <- plot_physical +
  theme(plot.margin = margin(2, 2, 1, 2, "mm"),
        plot.tag.location = "panel", plot.tag.position = c(0.98, 0.97))

# Date stays continuous. Each visit has two side-by-side bars, with a fixed
# 16-day group width; widths do not represent sampling or integration duration.
# Draw positive bars from the displayed log-scale floor. A separate zero
# symbol has a display position only and does not substitute for a count.
inventory_floor <- 1e5
inventory_bars <- observations %>%
  mutate(bar_date = date + if_else(depth_zone == "5-40 m", -4, 4))
plot_inventory <- ggplot(inventory_bars) +
  annotate("rect", xmin = FIRE_START, xmax = FIRE_END,
           ymin = inventory_floor, ymax = Inf, fill = "firebrick", alpha = 0.07) +
  geom_rect(data = filter(inventory_bars, inventory_filaments_m2 > 0),
           aes(xmin = bar_date - 3.75, xmax = bar_date + 3.75,
               ymin = inventory_floor, ymax = inventory_filaments_m2, fill = depth_zone),
           colour = "white", linewidth = 0.15) +
  geom_text(data = filter(inventory_bars, inventory_filaments_m2 == 0),
            aes(x = bar_date), y = inventory_floor, label = "0", vjust = -0.25,
            size = 8.5, fontface = "bold") +
  loss_lines +
  scale_colour_identity() +
  scale_fill_manual(values = zone_colours, name = "Depth zone") +
  scale_y_log10(
    breaks = 10^(5:10),
    labels = scales::label_scientific(digits = 1),
    minor_breaks = NULL,
    expand = expansion(mult = c(0, 0.05))
  ) +
  time_scale +
  labs(tag = "c", x = NULL,
       y = expression(atop(bolditalic(Leptolyngbya) ~ bold("abundance"),
                           bold("(filaments" ~ m^{-2} * ")")))) +
  lo_theme(base_size = 8.5) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        legend.position = "bottom", legend.title = element_text(face = "bold"),
        legend.margin = margin(0, 0, 0, 0),
        plot.tag.location = "panel", plot.tag.position = c(0.98, 0.97),
        plot.tag = element_text(hjust = 1, vjust = 1, face = "bold"),
        plot.margin = margin(1, 2, 2, 2, "mm"))

# Use the same sampled depth support for the July endpoint and climatology.
profile_zones <- c(Upper = "5-40 m", Lower = "60-90 m")
sampled_inventory <- read_csv(input_files[["sampled_inventory"]], show_col_types = FALSE) %>%
  filter(extent == "sampled_depths", zone %in% names(profile_zones),
         counting_unit %in% c("filament", "zero_no_reported_unit"),
         is.finite(abundance_units_m2)) %>%
  transmute(depth_zone = unname(profile_zones[zone]), date,
            inventory_filaments_m2 = abundance_units_m2)
july_inventory <- sampled_inventory %>%
  filter(date == as.Date("2022-07-01")) %>%
  rename(july_date = date, july_inventory_filaments_m2 = inventory_filaments_m2)
june_july_rates <- inventory_intervals %>%
  filter(date == as.Date("2022-06-01")) %>%
  transmute(depth_zone, june_date = date,
            june_inventory_filaments_m2 = inventory_filaments_m2,
            june_rate_filaments_m2_day = rate_filaments_m2_day) %>%
  left_join(july_inventory, by = "depth_zone", relationship = "one-to-one") %>%
  mutate(
    elapsed_days = as.numeric(july_date - june_date),
    rate_filaments_m2_day =
      (july_inventory_filaments_m2 - june_inventory_filaments_m2) / elapsed_days
  )
stopifnot(nrow(june_july_rates) == length(zone_colours),
          all(is.finite(june_july_rates$rate_filaments_m2_day)),
          all(june_july_rates$june_date < DISPLAY_END & DISPLAY_END < june_july_rates$july_date))

# Join rates at their ending visits and trim the last line segment at the
# display boundary, without moving the July observation onto a June date.
rate_end <- june_july_rates %>%
  transmute(
    date = DISPLAY_END, depth_zone,
    rate_billions = (june_rate_filaments_m2_day +
      (rate_filaments_m2_day - june_rate_filaments_m2_day) *
        as.numeric(DISPLAY_END - june_date) / elapsed_days) / 1e9
  )
rate_display <- inventory_intervals %>%
  filter(is.finite(rate_filaments_m2_day), elapsed_days > 0) %>%
  transmute(date, depth_zone, rate_billions = rate_filaments_m2_day / 1e9) %>%
  bind_rows(rate_end)

# Follow the supplemental rate analysis's 7-90 day interval rule and
# ending-date convention. Include net losses and observed zero rates.
monthly_climatology <- sampled_inventory %>%
  filter(between(lubridate::year(date), 2021L, 2025L)) %>%
  arrange(date) %>%
  group_by(depth_zone) %>%
  mutate(
    elapsed_days = as.numeric(date - lag(date)),
    rate_filaments_m2_day = (inventory_filaments_m2 - lag(inventory_filaments_m2)) / elapsed_days,
    year = lubridate::year(date), month = lubridate::month(date)
  ) %>%
  ungroup() %>%
  filter(between(year, 2022L, 2025L), between(elapsed_days, 7, 90)) %>%
  summarise(year_month_mean = mean(rate_filaments_m2_day), n_intervals = n(),
            .by = c(depth_zone, year, month)) %>%
  summarise(mean_rate_filaments_m2_day = mean(year_month_mean),
            n_reference_years = n(), n_intervals = sum(n_intervals),
            .by = c(depth_zone, month)) %>%
  complete(depth_zone, month = 1:12,
           fill = list(n_reference_years = 0L, n_intervals = 0L)) %>%
  arrange(depth_zone, month)
write_csv(monthly_climatology, file.path(OUT_DIR, "figure_5_final_v2_rate_climatology.csv"))

climatology_display <- tibble(date = seq(DISPLAY_START, DISPLAY_END, by = "month") + 14L) %>%
  mutate(month = lubridate::month(date)) %>%
  left_join(monthly_climatology, by = "month", relationship = "many-to-many") %>%
  mutate(rate_billions = mean_rate_filaments_m2_day / 1e9)

plot_rates <- ggplot(rate_display) +
  annotate("rect", xmin = FIRE_START, xmax = FIRE_END,
           ymin = -Inf, ymax = Inf, fill = "firebrick", alpha = 0.07) +
  geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.30) +
  geom_line(
    data = climatology_display,
    aes(x = date, y = rate_billions, linetype = depth_zone),
    colour = "grey42", linewidth = 0.55
  ) +
  geom_line(
    aes(x = date, y = rate_billions, colour = depth_zone),
    linewidth = 0.8, lineend = "round", linejoin = "round"
  ) +
  loss_lines +
  scale_colour_manual(
    values = c(zone_colours, "#555555" = "#555555", "#000000" = "#000000"),
    guide = "none"
  ) +
  scale_linetype_manual(
    values = c("5-40 m" = "solid", "60-90 m" = "22"), guide = "none"
  ) +
  scale_y_continuous(breaks = c(-1, -0.5, 0, 0.5),
                     expand = expansion(mult = c(0.06, 0.13))) +
  time_scale +
  labs(tag = "d", x = NULL,
       y = expression(atop(bold("Net accumulation rate"),
                           bold("(" * 10^9 ~ "filaments" ~ m^{-2} ~ d^{-1} * ")")))) +
  lo_theme(base_size = 8.5) +
  theme(plot.tag.location = "panel", plot.tag.position = c(0.98, 0.97),
        plot.tag = element_text(hjust = 1, vjust = 1, face = "bold"),
        plot.margin = margin(1, 2, 2, 2, "mm"))

label_theme <- theme(
  axis.text = ggplot2::element_text(size = 9.2, face = "bold"),
  axis.title = element_text(size = 9.3, face = "bold"),
  plot.title = element_text(size = 10, face = "bold"),
  plot.tag = element_text(size = 11, face = "bold"),
  legend.title = element_text(size = 9.2, face = "bold"),
  legend.text = element_text(size = 9.2, face = "bold")
)
p_recovery <- p_recovery + label_theme +
  theme(legend.text = ggplot2::element_text(size = 7.6, face = "bold"))
plot_physical <- plot_physical + label_theme
plot_inventory <- plot_inventory + label_theme
plot_rates <- plot_rates + label_theme

# Identical horizontal scales align the physical and biological dates.
right_column <- (plot_physical / plot_inventory / plot_rates) +
  plot_layout(heights = c(0.9, 1, 1.08))
figure_5_final_v2 <- (p_recovery | right_column) +
  plot_layout(widths = c(1.05, 1))

png_path <- file.path(OUT_DIR, "figure_5_final_v2.png")
ggsave(png_path, figure_5_final_v2, width = 24, height = 14.6, units = "cm",
       dpi = 600, device = ragg::agg_png, bg = "white")
dir.create("figures_v2", showWarnings = FALSE)
stopifnot(file.copy(png_path, "figures_v2/figure_5_final_v2.png", overwrite = TRUE))

caption <- c(
  "Figure 5. Ecosystem recovery and winter changes in Leptolyngbya abundance at Lake Tahoe following the 2021 Caldor Fire.",
  "(a) Time from ignition to the first observed return to the historical reference range for affected variables. Upward and downward triangles mark returns from negative and positive anomalies, respectively. Horizontal segments span recovery estimates under criteria requiring one, two, or three consecutive observations within the reference range. For net surface heat flux, observations are complete Monday-Sunday weeks compared with the range of matching historical weekly means. The primary return is the first of two consecutive in-range weeks after the largest absolute weekly anomaly. Week dates represent Thursday midpoints. The red dashed line marks the end of the active fire period.",
  "(b) Sahoo upper water column stability index for 1-100 m (purple, left axis) and density-threshold mixed-layer depth (MLD, orange, right axis) on observed visit dates at the Lake Tahoe Index Station (LTP). Stability circles show conductivity CTD estimates and squares show LISST temperature-only estimates. Upward triangles show resolved MLD. Downward triangles and diamonds show MLD lower bounds from conductivity CTD and LISST profiles, respectively. Lines connect observations as visual guides. The dark orange dashed line marks the 90 m biological sampling boundary. The 3 March 2022 stability estimate is shown, and its 132 m MLD lower bound is omitted.",
  "(c) Depth-integrated Leptolyngbya abundance at 15 LTP visits from April 2021 to June 2022, shown for the sampled 5-40 m and 60-90 m zones on a log10 scale. The observed zero is marked with a 0 at the plot baseline.",
  "(d) Mean daily net change in Leptolyngbya inventory between consecutive visits for the 5-40 m (light blue) and 60-90 m (dark blue) zones. Lines connect interval rates at the dates of the ending visits. The final segment connects to the rate for 1 June-1 July 2022 and is shown through 30 June. Gray reference lines connect calendar-month means at midmonth for 5-40 m (solid) and 60-90 m (dashed). For the reference, signed rates from intervals of 7-90 days ending in 2022-2025 were averaged within each year and ending calendar month, then averaged across available years. Rates above and below zero indicate net accumulation and net loss, respectively.",
  sprintf(
    "In panels b-d, the dark gray and black dashed lines mark the first observed net loss after ignition in the 5-40 m (%s) and 60-90 m (%s) zones, respectively. Each date is the endpoint of the first sampling interval with a negative inventory change. Red shading marks the active fire period (14 August-21 October 2021).",
    format(first_loss$date[first_loss$depth_zone == "5-40 m"], "%d %B %Y"),
    format(first_loss$date[first_loss$depth_zone == "60-90 m"], "%d %B %Y")
  )
)
writeLines(caption, file.path(OUT_DIR, "figure_5_final_v2_caption.txt"))

# Manuscript-ready descriptive results are derived from the same plotted data.
results <- c(
  "Net surface heat flux at the Coast Guard station (panel a)",
  sprintf("The largest absolute weekly anomaly among observed weeks starting after ignition was %+.1f W m^-2 for the week centered on %s. The two-week return date was %s, with confirmation on %s (%.1f months from ignition to return, rounded to the nearest half month).",
          heat_flux_recovery$peak_anomaly_w_m2, heat_flux_recovery$peak_date,
          heat_flux_recovery$recovery_date, heat_flux_recovery$confirmation_date,
          heat_flux_recovery$selected_recovery_months),
  "",
  "Maximum sampled Leptolyngbya concentration at LTP (April 2021-June 2022)",
  sprintf(
    "The peak discrete sample was %s filaments L^-1 at %g m on %s (sample %s). Leptolyngbya accounted for %.1f%% of total phytoplankton biovolume in that sample.",
    format(peak_concentration$filaments_l, big.mark = ",", scientific = FALSE, trim = TRUE),
    peak_concentration$depth_num, format(peak_concentration$date, "%d %B %Y"),
    peak_concentration$sample_id, peak_concentration$biovolume_percent
  ),
  "The peak is the maximum observed sum of genus-level filament counts per liter within a single sample. No depth averaging or interpolation was applied. The result is descriptive.",
  "",
  "Observed Leptolyngbya loss timing (Figure 5 final v2)",
  vapply(seq_len(nrow(first_loss)), function(i) sprintf(
    "In the %s zone, the first post-ignition net inventory loss was detected on %s. Inventory decreased from %.2f to %.2f billion filaments m^-2 between %s and %s (%.1f%% over %d days; signed net change %.3f billion filaments m^-2 day^-1).",
    first_loss$depth_zone[i], format(first_loss$date[i], "%d %B %Y"),
    first_loss$start_inventory_filaments_m2[i] / 1e9,
    first_loss$inventory_filaments_m2[i] / 1e9,
    format(first_loss$start_date[i], "%d %B %Y"), format(first_loss$date[i], "%d %B %Y"),
    first_loss$loss_percent[i], first_loss$elapsed_days[i],
    first_loss$rate_filaments_m2_day[i] / 1e9), character(1)),
  "First net loss means the earliest negative adjacent-visit difference with an endpoint on or after 14 August 2021, independently by zone. The onset is known only to lie within the sampling interval. These are descriptive observed changes; no GAM, hypothesis test or statistical correction is used.",
  sprintf(
    "Final panel-d interval: %s, %s to %s (%d days), signed net rate %+.0f filaments m^-2 day^-1.",
    june_july_rates$depth_zone, june_july_rates$june_date, june_july_rates$july_date,
    as.integer(june_july_rates$elapsed_days), june_july_rates$rate_filaments_m2_day
  ),
  "The lower-zone inventory subsequently increased again in February 2022. The first-loss date therefore does not establish the beginning of a sustained decline.",
  "The upper-zone loss interval overlaps the observed 90 m MLD crossing between 10 and 17 December 2021. Temporal coincidence does not distinguish vertical redistribution, export, mortality or other processes.",
  sprintf("Panel b shows %d observed stability estimates (%.1f to %.1f kg m^-2) and %d MLD observations, including %d lower bounds.",
          nrow(stability_display), min(stability_display$upper_water_si_kg_m2),
          max(stability_display$upper_water_si_kg_m2),
          nrow(mld_display), sum(mld_display$mld_censored_below_profile)),
  "The winter MLD audit records the omitted 3 March 2022 LISST MLD lower bound of 132 m. The same-date stability estimate is plotted."
)
writeLines(results, file.path(OUT_DIR, "figure_5_final_v2_results.txt"))

# Record the sources for the plotted data and the concentration check.
provenance <- tibble(input = names(input_files), path = unname(input_files),
                     md5 = unname(tools::md5sum(input_files)))
write_csv(provenance, file.path(OUT_DIR, "figure_5_final_v2_provenance.csv"))
message("Saved ", png_path)
