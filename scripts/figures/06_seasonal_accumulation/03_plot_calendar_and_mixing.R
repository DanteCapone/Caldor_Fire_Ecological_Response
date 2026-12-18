publication_style <- style + theme(
  text = element_text(family = "Times New Roman", size = 13),
  axis.text = element_text(size = 13),
  axis.title = element_text(size = 14, face = "bold"),
  legend.text = element_text(size = 12.5),
  legend.key.width = grid::unit(3, "mm"),
  legend.key.height = grid::unit(3, "mm"),
  legend.key.spacing.x = grid::unit(2, "mm"),
  legend.key.spacing.y = grid::unit(.7, "mm"),
  legend.box.spacing = grid::unit(1.5, "mm"),
  legend.margin = margin(0),
  legend.location = "panel",
  plot.title.position = "panel",
  plot.title = element_text(face = "bold", size = 15)
)

state_colors <- c("Decline" = "#454E59", "No change" = "#A4ADB8",
                  "Calendar background" = "white", "Smoke day" = "#CC6100",
                  "MLD > 90 m" = "#F5D3D1")
legend_hatch <- grid::pattern(
  grid::grobTree(
    grid::rectGrob(gp = grid::gpar(fill = year_palette[["2021"]], col = NA)),
    grid::segmentsGrob(0, 0, 1, 1, gp = grid::gpar(col = "white", lwd = .65))
  ),
  width = grid::unit(1.45, "mm"), height = grid::unit(1.45, "mm"), extend = "repeat"
)
plot_timeline <- function(rate_data, calendar_years = display_years, color_by_year = TRUE) {
  rate_data <- filter(rate_data, year %in% calendar_years)
  calendar_smoke <- smoke |>
    filter(smoke_day == 1L, year(date) %in% calendar_years) |>
    mutate(year = year(date), width = 1 / days_in_month(date),
           month = month(date) - .5 + (day(date) - .5) * width)
  calendar_deep <- cast_depths |>
    filter(year(cast_date) %in% calendar_years, depth_m > sampling_boundary_m) |>
    distinct(year = year(cast_date), month = month(cast_date)) |>
    mutate(deep_mixing = TRUE)
  calendar_grid <- crossing(year = calendar_years, month = 1:12) |>
    left_join(calendar_deep, by = c("year", "month"), relationship = "one-to-one") |>
    mutate(background = if_else(coalesce(deep_mixing, FALSE), "MLD > 90 m", "Calendar background"))
  calendar_fills <- c(as.list(year_palette), as.list(state_colors), list(isolated_key = legend_hatch))
  legend <- c("2021" = "Sustained accumulation", "isolated_key" = "Isolated increase",
              "Decline" = "Decline", "Smoke day" = "Smoke day", "MLD > 90 m" = "MLD > 90 m")
  if (any(rate_data$state == "No change")) legend <- c(legend, "No change" = "No change")
  calendar_rates <- rate_data |>
    group_by(zone, end_month) |>
    mutate(single_state = n_distinct(state) == 1L) |>
    ungroup() |>
    filter(!state %in% c("Absent", "Missing observation")) |>
    mutate(
      month = month(end),
      # Only split the month when the visits give different classifications.
      xmin = month - .5 + if_else(single_state, 0,
                                  (day(pmax(start + 1, end_month)) - 1) / days_in_month(end)),
      xmax = month - .5 + if_else(single_state, 1, day(end) / days_in_month(end)),
      fill_key = if_else(biovolume_change_mm3_m2_day > 0,
                         if (color_by_year) as.character(year) else "2021", state)
    )
  # Clip the hatch lines to the shaded portion of each isolated increase.
  rate_track_height <- .40
  rate_track_offset <- .17
  hatch_run <- .14
  calendar_hatches <- calendar_rates |>
    filter(state == "Isolated increase") |>
    mutate(origin = map2(xmin, xmax, \(left, right) seq(left - hatch_run, right, by = .10)),
           bottom = match(year, calendar_years) + rate_track_offset - rate_track_height / 2) |>
    unnest_longer(origin) |>
    mutate(
      x = pmax(xmin, origin), xend = pmin(xmax, origin + hatch_run),
      y = bottom + rate_track_height * (x - origin) / hatch_run,
      yend = bottom + rate_track_height * (xend - origin) / hatch_run
    ) |>
    filter(xend > x)
  ggplot(calendar_grid, aes(month, match(year, calendar_years))) +
    geom_tile(aes(fill = background), width = 1, height = 1,
              colour = "#E5E9ED", linewidth = .25) +
    geom_tile(data = calendar_rates, aes(x = (xmin + xmax) / 2, width = xmax - xmin, fill = fill_key),
              position = position_nudge(y = rate_track_offset), height = rate_track_height,
              show.legend = TRUE) +
    geom_segment(data = calendar_hatches, aes(x, y, xend = xend, yend = yend), inherit.aes = FALSE,
                 colour = "white", linewidth = .15) +
    geom_tile(data = calendar_smoke, aes(width = width, fill = "Smoke day"),
              position = position_nudge(y = -.19), height = .16) +
    scale_fill_manual(
      NULL, values = calendar_fills, limits = names(calendar_fills), breaks = names(legend),
      labels = unname(legend), drop = FALSE,
      guide = guide_legend(nrow = 2, byrow = TRUE,
                           override.aes = list(colour = "#B6BFC8", linewidth = .25))
    ) +
    scale_x_continuous(breaks = 1:12, labels = month_labels, expand = expansion(add = .5)) +
    scale_y_continuous(breaks = seq_along(calendar_years), labels = calendar_years,
                       expand = expansion(add = 0)) +
    labs(x = "Month", y = "Year") +
    publication_style + theme(panel.grid = element_blank())
}

timeline_plot <- plot_timeline(integrated) + labs(title = "a")
manuscript_calendar <- filter(calendar_biology, zone == "Integrated") |>
  plot_timeline(calendar_years = manuscript_years, color_by_year = FALSE) +
  labs(title = "a") +
  theme(plot.title.position = "plot",
        plot.title = element_text(margin = margin(b = 3, l = 17)))
ggsave("figures_v2/figure_6_calendar.png", manuscript_calendar,
       width = 18, height = 7.9, units = "cm", dpi = 600,
       device = grDevices::png, type = "cairo", bg = "white")
zone_timelines <- calendar_biology |>
  filter(zone %in% c("Upper", "Lower")) |>
  mutate(zone = factor(zone, c("Upper", "Lower"))) |>
  plot_timeline() +
  facet_wrap(vars(zone), ncol = 1, axes = "all_x",
             labeller = as_labeller(c(Upper = "a  Upper (5\u201340 m)", Lower = "b  Lower (60\u201390 m)"))) +
  theme(strip.text = element_text(size = 15, face = "bold", hjust = 0))
write_figure(
  zone_timelines, "Figure_Sx_sustained_accumulation_timelines_by_depth", 18, 16.5,
  c("Figure Sx. Historical Leptolyngbya biovolume accumulation in the upper (5-40 m) and lower (60-90 m) zones at the Lake Tahoe Index Station.",
    "As in Figure 6a, solid bands show sustained accumulation, hatched bands show isolated increases, and dark gray shows declines. A blank accumulation track indicates no detection at either visit or a missing rate. Episodes are classified separately by depth using strictly positive biovolume rates ending in at least two distinct months, allowing one intervening month without a rate. A measured zero or decline breaks the episode. Mixed-status months are shaded in proportion to the portion of each interval in that month.",
    "Both panels show the same qualifying smoke dates and pale red monthly shading for an observed mixed layer depth or censored lower bound greater than 90 m."),
  dpi = 600, output_dir = "figures/supplemental_final"
)

point_labels <- c("Sustained accumulation", "Isolated increase", "Other interval")
scatter_points <- eligible_intervals |>
  mutate(
    point_type = factor(if_else(state %in% point_labels, state, "Other interval"), point_labels),
    point_color = case_when(
      sustained ~ unname(year_palette[as.character(year)]),
      state == "Isolated increase" ~ unname(isolated_colors[paste0(year, "_isolated")]),
      TRUE ~ other_color
    )
  ) |>
  arrange(desc(point_type))
scatter_plot <- ggplot(scatter_points, aes(deepest_observed_mld_m, biovolume_change_mm3_m2_day)) +
  geom_hline(yintercept = 0, colour = "#7E8791", linewidth = .25, linetype = "dotted") +
  geom_vline(xintercept = sampling_boundary_m, colour = "#7E8791", linewidth = .4, linetype = "dashed") +
  geom_point(aes(shape = point_type, colour = point_color,
                 stroke = if_else(state == "Isolated increase", 1.05, .45)), size = 3) +
  scale_colour_identity() +
  scale_continuous_identity(aesthetics = "stroke") +
  scale_shape_manual(NULL, values = setNames(c(17, 2, 16), point_labels),
                     guide = guide_legend(ncol = 1,
                                          override.aes = list(colour = other_color, stroke = .9))) +
  scale_y_continuous(transform = scales::transform_pseudo_log(sigma = .08),
                     breaks = c(-100, -10, -1, 0, 1, 10, 100)) +
  scale_x_continuous(breaks = c(0, 30, 60, sampling_boundary_m, 120, 150)) +
  labs(x = "Mixed layer depth (m)",
       y = expression("Net accumulation (mm"^3 * " m"^{-2} * " d"^{-1} * ")"),
       title = "b") +
  publication_style

bin_labels <- setNames(paste0(mld_summary$mld_bin_m, "\nn = ", mld_summary$eligible_intervals),
                      mld_summary$mld_bin_m)
bins_plot <- ggplot(mld_by_year, aes(mld_bin_m, contribution_to_frequency)) +
  geom_col(aes(fill = factor(year)), position = position_stack(reverse = TRUE), width = .65) +
  geom_text(data = filter(mld_summary, eligible_intervals > 0L, sustained_intervals == 0L),
            aes(y = 0, label = "0%"), vjust = -.5, family = "Times New Roman", size = 13, size.unit = "pt") +
  scale_fill_manual(NULL, values = year_palette, guide = guide_legend(nrow = 2, byrow = TRUE)) +
  scale_x_discrete(drop = FALSE, labels = bin_labels) +
  scale_y_continuous(breaks = scales::breaks_width(.10), labels = scales::label_percent(),
                     expand = expansion(mult = c(0, .06))) +
  expand_limits(y = .5) +
  labs(x = "Mixed layer depth (m)", y = "Frequency of sustained\naccumulation",
       title = "c") +
  publication_style + theme(panel.grid.major.x = element_blank())

integrated_figure <- patchwork::wrap_plots(timeline_plot, scatter_plot, bins_plot,
                                          design = "AA\nBC", heights = c(1, 1.1))
integrated_caption <- c(
    "Integrated 5-90 m Leptolyngbya biovolume and mixed-layer depth at the Lake Tahoe Index Station (LTP). Biovolume was integrated by trapezoids across the six routine sampling depths. Net accumulation is the difference between consecutive visits divided by the elapsed days.",
    "(a) Sustained accumulation requires strictly positive biovolume rates ending in at least two distinct months. A single intervening month without a rate can be bridged. A measured zero or decline interrupts an episode. Solid bands indicate sustained accumulation and hatched bands indicate isolated increases in the same year colors. Dark gray shows declines. A blank accumulation track indicates no detection at either visit or a missing rate. When visit classifications differ within a month, each shaded segment spans the portion of its interval within that month. Orange marks exact NOAA HMS smoke dates with observed composite PM2.5 of at least 9.1 micrograms per cubic metre. Pale red backgrounds mark months with a resolved MLD or a censored lower bound greater than 90 m. The calendar shows 2011-2012 and 2019-2025.",
    "(b) Filled triangles show sustained accumulation, hollow triangles show isolated increases, and gray circles show other measured intervals. Positive rates use the ending-year colors from (a). Each point gives the deepest mixed-layer depth estimated from LTP casts after the starting visit and through the ending visit. When any usable cast is right-censored, the deepest value is a lower bound. The vertical line marks the 90 m biological sampling boundary. The signed pseudo-log axis retains zeros and declines.",
    "(c) Bar height gives the frequency of sustained accumulation in each MLD bin. Each colored segment is the number of eligible sustained intervals ending in that year divided by the total number of eligible intervals in the bin across all years. Sample sizes give these pooled denominators. Eligibility requires positive integrated Leptolyngbya biovolume at the starting visit, a measured biovolume rate, and an assignable MLD bin. Depths of exactly 20 m and 90 m are included in the shallower of their adjacent bins. Censored intervals contribute only when mixing deeper than 90 m was established."
)
figure_name <- "continuous_accumulation_and_mixed_layer_depth"
write_figure(integrated_figure, figure_name, 18, 16.5, integrated_caption, dpi = 600)
write_figure(integrated_figure, "figure_6_accumulation", 18, 16.5,
             c(paste("Figure 6.", integrated_caption[1]), integrated_caption[-1]),
             dpi = 600, output_dir = "figures_v2")

s14 <- patchwork::wrap_plots(
  scatter_plot + labs(
    title = "a",
    y = expression(bold("Net accumulation (mm"^3 * " m"^{-2} * " d"^{-1} * ")"))
  ),
  bins_plot + labs(title = "b"),
  nrow = 1
) +
  patchwork::plot_annotation(theme = theme(plot.margin = margin(7, 0, 0, 0)))
s14 <- s14 & theme(axis.title.y = element_text(face = "bold"))
ggsave("figures/supplemental_final/numbered/fig_s14.png", s14,
       width = 18, height = 9.28, units = "cm", dpi = 600,
       device = grDevices::png, type = "cairo", bg = "white")
