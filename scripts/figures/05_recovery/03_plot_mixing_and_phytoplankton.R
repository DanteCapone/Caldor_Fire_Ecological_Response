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
