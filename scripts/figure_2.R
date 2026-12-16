suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(scales)
  library(patchwork)
  library(ragg)
})
source("R/shared/aesthetics.R")

KD_FILE <- file.path("data", "lake_environmental_data", "uv",
                     "LTP_Kd_Thermocline_depth_results.csv")
SECCHI_FILE <- file.path("data", "lake_environmental_data", "secchi",
                         "Secchi_LTP.csv")
BASE_FAMILY <- "Times New Roman"
R2_MIN <- 0.90
CALDOR_START <- as.Date("2021-08-14")
CALDOR_END <- as.Date("2021-10-21")
TAHOE_LAT <- 39.0868
COL_PAR <- "#2E7D32"
COL_UV320 <- "#E65100"
COL_SECCHI <- "#1565C0"
COL_TEMP <- "#7B3294"
COL_SW <- "#D89C00"
COL_DEFICIT <- "#B2182B"
COL_CLIM <- "grey52"

monthly_climatology <- function(data, value_col, start_year = 2015L) {
  data |>
    filter(year >= start_year, year <= 2025L, year != 2021L,
           is.finite(.data[[value_col]])) |>
    group_by(month) |>
    summarise(
      n = n(),
      clim_mean = mean(.data[[value_col]], na.rm = TRUE),
      clim_sd = sd(.data[[value_col]], na.rm = TRUE),
      .groups = "drop"
    ) |>
    mutate(
      clim_se = clim_sd / sqrt(pmax(n, 1)),
      clim_ci = qt(0.975, df = pmax(n - 1, 1)) * clim_se,
      clim_lo = clim_mean - clim_ci,
      clim_hi = clim_mean + clim_ci,
      plot_date = as.Date(sprintf("2021-%02d-15", month))
    ) |>
    filter(is.finite(clim_mean))
}

# ---- Optical observations ---------------------------------------------------
kd_raw <- read_csv(KD_FILE, show_col_types = FALSE) |>
  mutate(date = as.Date(Date), year = year(date), month = month(date)) |>
  filter(!is.na(date))

kd <- kd_raw |>
  mutate(
    par_1pct = if_else(coalesce(R_PAR, 0) >= R2_MIN & coalesce(Kd_PAR, 0) > 0,
                       4.605 / Kd_PAR, NA_real_),
    uv320_1pct = if_else(coalesce(R_320, 0) >= R2_MIN & coalesce(Kd_320, 0) > 0,
                         4.605 / Kd_320, NA_real_)
  )

secchi <- read_csv(SECCHI_FILE, show_col_types = FALSE) |>
  mutate(date = as.Date(Date_Time_Local), year = year(date), month = month(date)) |>
  filter(!is.na(date), is.finite(Secchi))

clim_par <- monthly_climatology(kd, "par_1pct") |>
  mutate(clim_lo = pmax(clim_lo, 0))
clim_uv320 <- monthly_climatology(kd, "uv320_1pct") |>
  mutate(clim_lo = pmax(clim_lo, 0))
clim_secchi <- monthly_climatology(secchi, "Secchi") |>
  mutate(clim_lo = pmax(clim_lo, 0))

dat21_par <- kd_raw |>
  filter(year == 2021L, is.finite(Kd_PAR), Kd_PAR > 0) |>
  mutate(value = 4.605 / Kd_PAR, qc_pass = coalesce(R_PAR, 0) >= R2_MIN)
dat21_uv320 <- kd_raw |>
  filter(year == 2021L, is.finite(Kd_320), Kd_320 > 0) |>
  mutate(value = 4.605 / Kd_320, qc_pass = coalesce(R_320, 0) >= R2_MIN)
dat21_secchi <- secchi |>
  filter(year == 2021L) |>
  transmute(date, value = Secchi, qc_pass = TRUE)

# ---- Shared plotting --------------------------------------------------------
base_theme <- theme_bw(base_size = 7.2, base_family = BASE_FAMILY) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "#ECECEC", linewidth = 0.22),
    axis.text = element_text(size = 5.7, colour = "grey20"),
    axis.title = element_text(size = 6.5, face = "bold"),
    axis.title.y = element_text(size = 6.5, face = "bold"),
    axis.title.x = element_blank(),
    plot.tag = element_text(size = 9, face = "bold"),
    plot.tag.position = c(0.015, 0.985),
    plot.margin = margin(1.2, 1.8, 1.2, 1.8, "mm")
  )

fire_layers <- list(
  annotate("rect", xmin = CALDOR_START, xmax = CALDOR_END,
           ymin = -Inf, ymax = Inf, fill = "firebrick", alpha = 0.07),
  geom_vline(xintercept = CALDOR_START, linetype = "dashed",
             colour = "firebrick", linewidth = 0.35)
)

year_axis <- scale_x_date(
  limits = c(as.Date("2021-01-01"), as.Date("2021-12-31")),
  date_breaks = "2 months", date_labels = "%b",
  expand = expansion(mult = 0.01)
)

make_monthly_panel <- function(clim, obs, y_lab, colour, tag,
                               reverse_y = FALSE, fire_label = FALSE) {
  p <- ggplot() +
    fire_layers +
    geom_ribbon(data = clim,
                aes(plot_date, ymin = clim_lo, ymax = clim_hi),
                fill = COL_CLIM, alpha = 0.24, na.rm = TRUE) +
    geom_line(data = clim, aes(plot_date, clim_mean),
              colour = COL_CLIM, linewidth = 0.65, na.rm = TRUE) +
    geom_point(data = clim, aes(plot_date, clim_mean),
               colour = COL_CLIM, size = 1.15, na.rm = TRUE) +
    geom_line(data = obs |> filter(qc_pass), aes(date, value),
              colour = colour, linewidth = 0.55, alpha = 0.75, na.rm = TRUE) +
    geom_point(data = obs |> filter(qc_pass), aes(date, value),
               colour = colour, size = 1.45, alpha = 0.9, na.rm = TRUE) +
    geom_point(data = obs |> filter(!qc_pass), aes(date, value),
               colour = colour, shape = 1, stroke = 0.45, size = 1.45,
               alpha = 0.75, na.rm = TRUE) +
    year_axis + labs(y = y_lab, tag = tag) + base_theme
  if (reverse_y) p <- p + scale_y_reverse()
  if (fire_label) {
    p <- p + annotate("text", x = as.Date("2021-09-17"), y = Inf,
                      label = "Caldor Fire", colour = "firebrick",
                      vjust = 1.4, size = 2.0, family = BASE_FAMILY)
  }
  p
}

p_a <- make_monthly_panel(clim_par, dat21_par, "PAR 1% depth (m)",
                          COL_PAR, "a", TRUE, TRUE)
p_b <- make_monthly_panel(clim_uv320, dat21_uv320, "UV-320 1% depth (m)",
                          COL_UV320, "b", TRUE)
p_c <- make_monthly_panel(clim_secchi, dat21_secchi, "Secchi depth (m)",
                          COL_SECCHI, "c", TRUE)
FORCING_OUT <- "figures"
dir.create(FORCING_OUT, recursive = TRUE, showWarnings = FALSE)

RAD_BACK <- alpha("#F7CACA", 0.32)
NUT_BACK <- alpha("#CDECCF", 0.34)
RUN_BACK <- alpha("#CCE5F5", 0.38)
COL_RADIATIVE <- "#E65100"
COL_NUTRIENT <- "#009E73"
DEP_COLS <- c(DIN = COL_NUTRIENT, TN = "#CC79A7", SRP = COL_NUTRIENT, TP = "#CC79A7")

pathway_theme <- function(fill) {
  theme(
    plot.background = element_rect(fill = fill, colour = NA),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.title = element_text(size = 7.2, face = "bold", hjust = 0.5,
                              margin = margin(b = 1.5)),
    plot.subtitle = element_blank()
  )
}

dep_force <- read_csv(
  file.path("data", "lake_environmental_data", "deposition",
            "WY2025_TERC_Midlake_AD_Data_FINAL_edit3.csv"),
  show_col_types = FALSE
) %>%
  filter(QA_Code == "OK") %>%
  mutate(
    start = as.POSIXct(Start_Datetime), end = as.POSIXct(End_Datetime),
    date = as.Date(start + (end - start) / 2),
    year = year(date), month = month(date),
    # Source daily loads are g ha^-1 d^-1 (see the N-budget unit audit).
    # 1 g ha^-1 d^-1 = 0.1 mg m^-2 d^-1; ratios are unchanged.
    DIN = 0.1 * DIN_Daily_Load, TN = 0.1 * TN_Daily_Load,
    SRP = 0.1 * SRP_Daily_Load, TP = 0.1 * TP_Daily_Load
  )

dep_long <- dep_force %>%
  select(date, year, month, DIN, TN, SRP, TP) %>%
  pivot_longer(c(DIN, TN, SRP, TP), names_to = "nutrient", values_to = "value") %>%
  filter(is.finite(value))

dep_clim <- dep_long %>%
  filter(year != 2021) %>%
  group_by(nutrient, month) %>%
  summarise(n = n(), clim_mean = mean(value), clim_sd = sd(value), .groups = "drop") %>%
  mutate(
    clim_ci = qt(.975, pmax(n - 1, 1)) * clim_sd / sqrt(n),
    clim_lo = pmax(clim_mean - clim_ci, 0),
    clim_hi = clim_mean + clim_ci,
    plot_date = as.Date(sprintf("2021-%02d-15", month))
  )
dep_2021 <- dep_long %>% filter(year == 2021)

make_dep_panel <- function(vars, labels, y_lab, title = NULL) {
  clim <- dep_clim %>% filter(nutrient %in% vars)
  obs <- dep_2021 %>% filter(nutrient %in% vars)
  ggplot() +
    fire_layers +
    geom_ribbon(
      data = clim,
      aes(plot_date, ymin = clim_lo, ymax = clim_hi, fill = nutrient,
          group = nutrient), alpha = .13, colour = NA
    ) +
    geom_line(data = clim, aes(plot_date, clim_mean, colour = nutrient),
              linewidth = .48, alpha = .55) +
    geom_line(data = obs, aes(date, value, colour = nutrient),
              linewidth = .62, alpha = .82) +
    geom_point(data = obs, aes(date, value, colour = nutrient),
               size = 1.25, alpha = .90) +
    scale_colour_manual(values = DEP_COLS[vars], labels = labels, name = NULL) +
    scale_fill_manual(values = DEP_COLS[vars], labels = labels, name = NULL) +
    year_axis +
    labs(y = y_lab, title = title) +
    guides(fill = "none", colour = guide_legend(ncol = 1, byrow = TRUE)) +
    base_theme +
    theme(
      legend.position = "inside", legend.position.inside = c(.09, .84),
      legend.justification = c(0, 0.5),
      legend.background = element_rect(fill = alpha("white", .82), colour = "grey80"),
      legend.text = element_text(size = 5.3),
      legend.key.width = unit(3.6, "mm"),
      legend.key.height = unit(2.2, "mm")
    ) +
    pathway_theme(NUT_BACK)
}

ratio_force <- dep_force %>%
  filter(is.finite(DIN), is.finite(SRP), SRP > 0) %>%
  transmute(date, year, month,
            value = (DIN / 14.0067) / (SRP / 30.973762))
ratio_clim <- ratio_force %>%
  filter(year != 2021) %>%
  group_by(month) %>%
  summarise(n = n(), clim_mean = mean(value), clim_sd = sd(value), .groups = "drop") %>%
  mutate(
    clim_ci = qt(.975, pmax(n - 1, 1)) * clim_sd / sqrt(n),
    clim_lo = pmax(clim_mean - clim_ci, 0),
    clim_hi = clim_mean + clim_ci,
    plot_date = as.Date(sprintf("2021-%02d-15", month))
  )

p_ratio <- ggplot() +
  fire_layers +
  geom_ribbon(data = ratio_clim, aes(plot_date, ymin = clim_lo, ymax = clim_hi),
              fill = COL_CLIM, alpha = .24) +
  geom_line(data = ratio_clim, aes(plot_date, clim_mean),
            colour = COL_CLIM, linewidth = .55) +
  geom_line(data = ratio_force %>% filter(year == 2021), aes(date, value),
            colour = COL_NUTRIENT, linewidth = .62) +
  geom_point(data = ratio_force %>% filter(year == 2021), aes(date, value),
             colour = COL_NUTRIENT, size = 1.3) +
  year_axis +
  labs(y = "Atmospheric N:P") +
  base_theme + pathway_theme(NUT_BACK)

flow_raw <- read_csv(
  file.path("data", "processed", "usgs_tahoe_tributary_streamflow_daily_2015_2025.csv"),
  show_col_types = FALSE
) %>%
  mutate(date = as.Date(date), year = year(date), month = month(date))

# Match each daily record to its own tributary's monthly reference.
flow_clim <- flow_raw %>%
  group_by(stream = site, year, month) %>%
  summarise(value = mean(flow_cms, na.rm = TRUE), .groups = "drop") %>%
  group_by(stream) %>%
  group_modify(~ monthly_climatology(.x, "value", 2015L)) %>% ungroup()
flow_2021 <- flow_raw %>%
  filter(year == 2021) %>%
  transmute(date, stream = site, value = flow_cms)

FLOW_COLS <- c("Upper Truckee River" = "#1F78B4", "Blackwood Creek" = "#E66101")

p_runoff <- ggplot() +
  fire_layers +
  geom_line(data = flow_clim, aes(plot_date, clim_mean, colour = stream),
            linewidth = 0.5, linetype = "dashed", alpha = .7, show.legend = FALSE) +
  geom_line(data = flow_2021, aes(date, value, colour = stream),
            linewidth = 0.48, alpha = 0.9) +
  scale_colour_manual(values = FLOW_COLS, name = NULL) +
  year_axis +
  labs(y = "Discharge (m³ s⁻¹)", title = "Runoff pathway", tag = "h") +
  guides(colour = guide_legend(ncol = 1, byrow = TRUE)) +
  base_theme +
  theme(
    legend.position = "inside", legend.position.inside = c(0.03, 0.84),
    legend.justification = c(0, 0.5),
    legend.background = element_rect(fill = alpha("white", 0.82), colour = "grey80"),
    legend.text = element_text(size = 5.3),
    legend.key.width = unit(4.2, "mm"),
    legend.key.height = unit(2.2, "mm")
  ) +
  pathway_theme(RUN_BACK)

# The source figure uses hollow circles to flag non-QC observations. Figure 2
# excludes flagged values from trajectories; dotted bridges indicate the gap.
solidify_open_circle_layer <- function(plot) {
  for (i in seq_along(plot$layers)) {
    layer <- plot$layers[[i]]
    if (inherits(layer$geom, "GeomPoint") && identical(layer$aes_params$shape, 1)) {
      layer$aes_params$shape <- 16
      plot$layers[[i]] <- layer
    }
  }
  plot
}

# Skip flagged optical values. A dotted bridge joins the nearest accepted
# observations on either side, preserving the original QC classification.
connect_flagged_points <- function(plot) {
  flagged_idx <- which(vapply(plot$layers, function(layer)
    inherits(layer$geom, "GeomPoint") && identical(layer$aes_params$shape, 1),
    logical(1)))
  line_idx <- tail(which(vapply(plot$layers, function(layer)
    inherits(layer$geom, "GeomLine"), logical(1))), 1)
  if (!length(flagged_idx) || !length(line_idx)) return(plot)
  observed <- plot$layers[[line_idx]]$data %>%
    filter(qc_pass, is.finite(value)) %>% arrange(date)
  flagged <- plot$layers[[flagged_idx[[1]]]]$data
  if (!nrow(flagged)) return(plot)
  connections <- observed %>%
    mutate(next_date = lead(date), next_value = lead(value)) %>%
    filter(!is.na(next_date))
  connections$connection_type <- vapply(seq_len(nrow(connections)), function(i) {
    if (any(flagged$date > connections$date[i] &
            flagged$date < connections$next_date[i], na.rm = TRUE)) "dotted" else "solid"
  }, character(1))
  plot$layers[[line_idx]] <- geom_segment(
    data = connections,
    aes(x = date, y = value, xend = next_date, yend = next_value,
        linetype = connection_type),
    colour = COL_RADIATIVE, linewidth = 0.55, alpha = 0.75, na.rm = TRUE
  )
  plot + scale_linetype_identity()
}

# Match reference and observation colours; dashes identify the climatology.
style_pathway_lines <- function(plot, colour = NULL) {
  for (i in seq_along(plot$layers)) {
    layer <- plot$layers[[i]]
    if (inherits(layer$geom, "GeomLine") || inherits(layer$geom, "GeomSegment")) {
      if (!is.null(colour)) layer$aes_params$colour <- colour
      if ("clim_mean" %in% all.vars(layer$mapping$y))
        layer$aes_params$linetype <- "dashed"
    }
    if (inherits(layer$geom, "GeomText") && !is.null(layer$aes_params$size))
      layer$aes_params$size <- layer$aes_params$size + 1 / ggplot2::.pt
    plot$layers[[i]] <- layer
  }
  plot
}

p_rad_par <- connect_flagged_points(p_a) + labs(tag = "a", title = "Radiative pathway") + pathway_theme(RAD_BACK)
p_rad_uv <- connect_flagged_points(p_b) + labs(tag = "c") + pathway_theme(RAD_BACK)
p_rad_secchi <- solidify_open_circle_layer(connect_flagged_points(p_c)) + labs(tag = "e") + pathway_theme(RAD_BACK)

source("R/heat.R")
p_heat <- ggplot(filter(heat, year == 2021), aes(date)) +
  fire_layers + geom_ribbon(aes(ymin = low, ymax = high), fill = COL_CLIM, alpha = .25) +
  geom_line(aes(y = avg), colour = COL_RADIATIVE, linetype = 2, linewidth = .4) +
  geom_line(aes(y = QM), na.rm = TRUE, colour = COL_RADIATIVE, linewidth = .38) +
  labs(tag = "g", y = expression(Net~surface~heat~flux~(W~m^{-2}))) +
  year_axis + base_theme + pathway_theme(RAD_BACK)
p_n <- make_dep_panel(
  c("DIN", "TN"), c(DIN = "DIN", TN = "TN"),
  "N deposition\n(mg N m\u207b\u00b2 d\u207b\u00b9)",
  "Nutrient pathway"
) + labs(tag = "b")
p_p <- make_dep_panel(
  c("SRP", "TP"), c(SRP = "SRP", TP = "TP"),
  "P deposition\n(mg P m\u207b\u00b2 d\u207b\u00b9)"
) + labs(tag = "d")
p_ratio <- p_ratio + labs(tag = "f")

# Only the bottom row displays month labels; every panel retains a unit-bearing
# y-axis as in the original Figure 2.
blank_upper_x <- theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
p_rad_par <- p_rad_par + blank_upper_x
p_rad_uv <- p_rad_uv + blank_upper_x
p_rad_secchi <- p_rad_secchi + blank_upper_x
p_n <- p_n + blank_upper_x
p_p <- p_p + blank_upper_x
p_ratio <- p_ratio + blank_upper_x

# Keep all Figure 2 panel labels consistently legible at manuscript scale.
figure2_label_theme <- theme(
  axis.title = element_text(size = 9.5, face = "bold"),
  axis.title.y = element_text(size = 8.5, face = "bold"),
  axis.text = element_text(size = 9.5, face = "bold"),
  axis.text.y = element_text(size = 8.5, face = "bold"),
  legend.title = element_text(size = 9.5, face = "bold"),
  legend.text = element_text(size = 9.5, face = "bold"),
  plot.title = element_text(size = 10, face = "bold"),
  plot.tag = element_text(size = 10, face = "bold", hjust = 1, vjust = 1),
  plot.tag.position = c(.985, .985)
)
p_rad_par <- p_rad_par + figure2_label_theme
p_rad_uv <- p_rad_uv + figure2_label_theme
p_rad_secchi <- p_rad_secchi + figure2_label_theme
p_heat <- p_heat + figure2_label_theme
p_n <- p_n + figure2_label_theme
p_p <- p_p + figure2_label_theme
p_ratio <- p_ratio + figure2_label_theme
p_runoff <- p_runoff + figure2_label_theme

# The pathway figure uses lines only; point layers are removed after the
# source plots have supplied their lines and reference envelopes.
remove_point_layers <- function(plot, preserve_open = FALSE) {
  keep <- vapply(plot$layers, function(layer) {
    if (!inherits(layer$geom, "GeomPoint")) return(TRUE)
    preserve_open && identical(layer$aes_params$shape, 1)
  }, logical(1))
  plot$layers <- plot$layers[keep]
  plot
}
p_rad_par <- remove_point_layers(p_rad_par)
p_rad_uv <- remove_point_layers(p_rad_uv)
p_rad_secchi <- remove_point_layers(p_rad_secchi)
p_heat <- remove_point_layers(p_heat)
p_n <- remove_point_layers(p_n)
p_p <- remove_point_layers(p_p)
p_ratio <- remove_point_layers(p_ratio)
p_runoff <- remove_point_layers(p_runoff)

p_rad_par <- style_pathway_lines(p_rad_par, COL_RADIATIVE)
p_rad_uv <- style_pathway_lines(p_rad_uv, COL_RADIATIVE)
p_rad_secchi <- style_pathway_lines(p_rad_secchi, COL_RADIATIVE)

p_n <- style_pathway_lines(p_n)
p_p <- style_pathway_lines(p_p)
p_ratio <- style_pathway_lines(p_ratio, COL_NUTRIENT)
p_runoff <- style_pathway_lines(p_runoff)

caldor_forcing_2col <-
  (p_rad_par | p_n) /
  (p_rad_uv | p_p) /
  (p_rad_secchi | p_ratio) /
  (p_heat | p_runoff) +
  plot_layout(widths = c(1, 1), heights = c(1, 1, 1, 1))

ggsave(file.path(FORCING_OUT, "figure_2.pdf"), caldor_forcing_2col,
       width = 12.7, height = 15.24, units = "cm", device = cairo_pdf, bg = "white")

# Compare observation-level tests with one observation per calendar month.
optical <- function(obs, ref, label) {
  d <- obs %>% mutate(month = month(date)) %>% filter(qc_pass, month %in% 8:12) %>%
    left_join(ref, by = "month") %>% mutate(z = (value - clim_mean) / clim_sd)
  m <- d %>% group_by(month) %>% summarise(z = mean(z))
  tibble(variable = label, n = nrow(d), median_sd = median(d$z),
         p = wilcox.test(d$z, exact = FALSE)$p.value, n_months = nrow(m),
         p_month = wilcox.test(m$z, exact = TRUE)$p.value)
}
bind_rows(optical(dat21_par, clim_par, "PAR"), optical(dat21_uv320, clim_uv320, "UV320"),
          optical(dat21_secchi, clim_secchi, "Secchi")) %>% write_csv("figures/optics.csv")
