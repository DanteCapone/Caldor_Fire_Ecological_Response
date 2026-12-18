# Figure 2. Caldor forcing from radiative, deposition and runoff observations.

suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(patchwork)
  library(scales)
  library(ragg)
})
source("scripts/figures/02_light_deposition_runoff/optical_panels.R")
source("scripts/shared/lake_heat_flux.R")

FORCING_OUT <- Sys.getenv("CALDOR_FIG2_OUT_DIR", Sys.getenv("CALDOR_FIG1_OUT_DIR", "figures_v2"))
dir.create(FORCING_OUT, recursive = TRUE, showWarnings = FALSE)

COL_RADIATIVE <- "#F59842"
RAD_BACK <- alpha(COL_RADIATIVE, 0.18)
NUT_BACK <- alpha("#CDECCF", 0.34)
RUN_BACK <- alpha("#CCE5F5", 0.38)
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
      legend.position = c(.09, .84),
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
