# Optical data, reference curves and shared formatting for the pathway panels.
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
COL_PAR <- "#2E7D32"
COL_UV320 <- "#E65100"
COL_SECCHI <- "#1565C0"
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
