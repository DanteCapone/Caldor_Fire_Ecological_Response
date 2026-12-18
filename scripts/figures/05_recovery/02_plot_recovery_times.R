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
