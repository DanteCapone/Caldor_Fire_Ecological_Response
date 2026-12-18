# Shared plot settings and episode definition for seasonal accumulation.
style <- theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(), strip.background = element_blank(),
        strip.text = element_text(face = "bold"), legend.position = "bottom",
        plot.title = element_text(face = "bold", size = 10), panel.spacing = grid::unit(3, "mm"))
write_figure <- function(plot, name, width, height, caption, dpi = 450, output_dir = figures) {
  ggsave(file.path(output_dir, paste0(name, ".png")), plot, width = width, height = height,
         units = "cm", dpi = dpi, device = grDevices::png, type = "cairo", bg = "white")
  writeLines(caption, file.path(output_dir, paste0(name, "_caption.txt")))
}

find_positive_runs <- function(x, rate = rate_units_m2_day) {
  x |>
    filter(is.finite({{ rate }})) |>
    group_by(zone) |>
    arrange(end, .by_group = TRUE) |>
    mutate(
      month_index = 12L * year(end) + month(end),
      positive = {{ rate }} > 0,
      run = cumsum(!positive | !lag(positive, default = FALSE) | unit != lag(unit, default = first(unit)) |
                     month_index - lag(month_index, default = first(month_index)) > 2L)
    ) |>
    filter(positive) |>
    group_by(zone, run) |>
    filter(n_distinct(end_month) >= 2L) |>
    mutate(bridged_month = if_else(
      month_index - lag(month_index) == 2L, end_month %m-% months(1), as.Date(NA)
    )) |>
    ungroup()
}

year_palette <- c(
  "2011" = "#0072B2", "2019" = "#536683", "2020" = "#7F7148", "2021" = "#8C3FA0",
  "2022" = "#A34F79", "2023" = "#007A55", "2024" = "#C38006", "2025" = "#59A9D1"
)
