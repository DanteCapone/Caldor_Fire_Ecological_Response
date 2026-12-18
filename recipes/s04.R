# Nutrient time series shared by the legacy panels and manuscript Figure S4.
suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(scales)
  library(patchwork)
  library(ragg)
})
source("R/shared/aesthetics.R", local = TRUE)

# ---- Paths -------------------------------------------------------------------
lake_input_dir <- Sys.getenv("CALDOR_NUTRIENT_INPUT_DIR",
                            unset = file.path("data", "lake_environmental_data"))
NUTRI_MLTP <- file.path(lake_input_dir, "nutrients",
                        "Tahoe_MLTP_Nutrient.csv")
DEPO_FILE  <- file.path(lake_input_dir, "deposition",
                        "WY2025_TERC_Midlake_AD_Data_FINAL_edit3.csv")

BASE_FAMILY  <- "Times New Roman"
CALDOR_START <- as.Date("2021-08-14")
CALDOR_END   <- as.Date("2021-10-21")
FIRE_YEAR    <- 2021
MAX_DEPTH_M  <- 10

COL_DEP_2021 <- "#E65100"
COL_LAK_2021 <- "#1565C0"


lake_2021 <- read_csv(NUTRI_MLTP, show_col_types = FALSE) %>%
  mutate(Date = as.Date(Date), Year = year(Date), Month = month(Date)) %>%
  filter(Depth <= MAX_DEPTH_M, Year == FIRE_YEAR)

dep_2021 <- read_csv(DEPO_FILE, show_col_types = FALSE) %>%
  filter(!is.na(Start_Datetime), !is.na(End_Datetime)) %>%
  mutate(Start_Date = as.Date(Start_Datetime),
         End_Date   = as.Date(End_Datetime),
         Mid_Date   = Start_Date + as.integer(End_Date - Start_Date) %/% 2L,
         Year = year(Mid_Date), Month = month(Mid_Date)) %>%
  filter(Year == FIRE_YEAR)

# Full historical record (all calendar months, all years != 2021) for climatology
lake_climsrc <- read_csv(NUTRI_MLTP, show_col_types = FALSE) %>%
  mutate(Date = as.Date(Date), Year = year(Date), Month = month(Date)) %>%
  filter(Depth <= MAX_DEPTH_M, Year != FIRE_YEAR)

dep_climsrc <- read_csv(DEPO_FILE, show_col_types = FALSE) %>%
  filter(!is.na(Start_Datetime), !is.na(End_Datetime)) %>%
  mutate(Start_Date = as.Date(Start_Datetime),
         End_Date   = as.Date(End_Datetime),
         Mid_Date   = Start_Date + as.integer(End_Date - Start_Date) %/% 2L,
         Year = year(Mid_Date), Month = month(Mid_Date)) %>%
  filter(Year != FIRE_YEAR)

nut_map <- list(
  NO3 = list(lake_col = "NO3", dep_col = "NO3_Daily_Load", disp = "NO\u2083\u207B"),
  NH4 = list(lake_col = "NH4", dep_col = "NH4_Daily_Load", disp = "NH\u2084\u207A"),
  SRP = list(lake_col = "TRP", dep_col = "SRP_Daily_Load",
             disp_dep = "SRP", disp_lake = "TRP"),
  TP  = list(lake_col = "THP", dep_col = "TP_Daily_Load",
             disp_dep = "TP", disp_lake = "THP"),
  TKN = list(lake_col = "TKN", dep_col = "TKN_Daily_Load", disp = "TKN")
)

LAKE_UNIT_S2 <- "\u00b5g L\u207B\u00B9"
DEP_UNIT_S2  <- "mg m\u207B\u00B2 d\u207B\u00B9"

# Monthly climatology (mean +/- 95% CI) from a raw source column
monthly_clim <- function(src_df, col, multiplier = 1) {
  v <- suppressWarnings(as.numeric(src_df[[col]])) * multiplier
  tibble(Month = src_df$Month, value = v) %>%
    filter(!is.na(value)) %>%
    group_by(Month) %>%
    summarise(n = n(), clim_mean = mean(value), clim_sd = sd(value),
              .groups = "drop") %>%
    mutate(clim_ci   = qt(0.975, df = pmax(n - 1, 1)) * clim_sd / sqrt(pmax(n, 1)),
           clim_lo   = pmax(clim_mean - clim_ci, 0),
           clim_hi   = clim_mean + clim_ci,
           plot_date = as.Date(paste0(FIRE_YEAR, "-", sprintf("%02d", Month), "-15")))
}

make_nut_panel_s2 <- function(nut_id, source,
                              show_left_title = TRUE, show_right_title = TRUE,
                              show_title = TRUE, show_x = TRUE,
                              compact_axis_titles = FALSE) {
  nm <- nut_map[[nut_id]]

  if (source == "In-lake") {
    col_obs <- COL_LAK_2021; unit <- LAKE_UNIT_S2
    obs <- tibble(Date = lake_2021$Date,
                  value = suppressWarnings(as.numeric(lake_2021[[nm$lake_col]]))) %>%
      filter(!is.na(value)) %>% group_by(Date) %>%
      summarise(val = mean(value), .groups = "drop")
    clim <- monthly_clim(lake_climsrc, nm$lake_col)
  } else {
    col_obs <- COL_DEP_2021; unit <- DEP_UNIT_S2
    # Workbook daily loads are g/ha/day. Convert observed and historical loads to mg/m2/day.
    g_ha_to_mg_m2 <- 0.1
    obs <- tibble(Date = dep_2021$Mid_Date,
                  val = suppressWarnings(as.numeric(dep_2021[[nm$dep_col]])) * g_ha_to_mg_m2) %>%
      filter(!is.na(val))
    clim <- monthly_clim(dep_climsrc, nm$dep_col, g_ha_to_mg_m2)
  }

  # Scale climatology (right axis) onto the observed (left axis) coordinate space
  o_rng <- range(obs$val, na.rm = TRUE)
  c_rng <- range(c(clim$clim_lo, clim$clim_hi), na.rm = TRUE)
  if (!all(is.finite(o_rng))) o_rng <- c(0, 1)
  if (!all(is.finite(c_rng))) c_rng <- c(0, 1)
  if (diff(o_rng) < .Machine$double.eps) o_rng <- o_rng + c(-0.5, 0.5)
  if (diff(c_rng) < .Machine$double.eps) c_rng <- c_rng + c(-0.5, 0.5)
  if (source == "In-lake") {
    common_rng <- range(c(o_rng, c_rng), na.rm = TRUE)
    o_rng <- common_rng
    c_rng <- common_rng
  } else {
    c_mid <- mean(c_rng)
    c_half <- diff(c_rng) * 0.65
    c_rng <- c_mid + c(-c_half, c_half)
  }
  slope  <- diff(o_rng) / diff(c_rng)
  intcpt <- o_rng[1] - c_rng[1] * slope

  x_lim <- c(as.Date("2021-01-01"), as.Date("2021-12-31"))

  p <- ggplot() +
    annotate("rect", xmin = CALDOR_START, xmax = CALDOR_END,
             ymin = -Inf, ymax = Inf, fill = "firebrick", alpha = 0.07) +
    geom_vline(xintercept = CALDOR_START, linetype = "dashed",
               colour = "firebrick", linewidth = 0.4 * LO_FIG_SCALE) +
    # Climatology (right axis): CI ribbon + mean line
    geom_ribbon(data = clim,
                aes(x = plot_date, ymin = clim_lo * slope + intcpt,
                    ymax = clim_hi * slope + intcpt),
                fill = "grey70", alpha = 0.40, na.rm = TRUE) +
    geom_line(data = clim, aes(x = plot_date, y = clim_mean * slope + intcpt),
              colour = "grey55", linetype = "dashed", linewidth = 0.6 * LO_FIG_SCALE,
              na.rm = TRUE) +
    # 2021 observed (left axis): line only
    geom_line(data = obs, aes(x = Date, y = val),
              colour = col_obs, linewidth = 0.80 * LO_FIG_SCALE, na.rm = TRUE) +
    scale_x_date(limits = x_lim, date_breaks = "2 months",
                 date_labels = "%b", expand = expansion(mult = 0.02)) +
    scale_y_continuous(
      name     = if (show_left_title) {
        if (compact_axis_titles) "2021" else paste0("2021 (", unit, ")")
      } else NULL,
      labels   = label_number(accuracy = NULL),
      expand   = expansion(mult = c(0.05, 0.15)),
      sec.axis = sec_axis(~ (. - intcpt) / slope,
                          name   = if (show_right_title) {
                            if (compact_axis_titles) "Historical" else
                              paste0("Climatology (", unit, ")")
                          } else NULL,
                          labels = label_number(accuracy = NULL))
    ) +
    labs(x = NULL, title = if (show_title) {
      if (source == "In-lake") {
        if (!is.null(nm$disp_lake)) nm$disp_lake else nm$disp
      } else {
        if (!is.null(nm$disp_dep)) nm$disp_dep else nm$disp
      }
    } else NULL) +
    theme_bw(base_size = 9 * LO_FIG_SCALE, base_family = BASE_FAMILY) + theme(axis.title = element_text(face = "bold"), axis.text = element_text(face = "bold")) +
    theme(panel.grid.minor   = element_blank(),
          plot.title         = element_text(size = 9 * LO_FIG_SCALE, face = "bold",
                                             family = BASE_FAMILY),
          axis.title.y       = element_text(face = "bold", colour = col_obs,  size = 7.5 * LO_FIG_SCALE),
          axis.title.y.right = element_text(face = "bold", colour = "grey45", size = 7.5 * LO_FIG_SCALE),
          axis.text.y        = element_text(face = "bold", colour = col_obs,  size = 7 * LO_FIG_SCALE),
          axis.text.y.right  = element_text(face = "bold", colour = "grey45", size = 7 * LO_FIG_SCALE),
          axis.ticks.y       = element_line(colour = col_obs),
          axis.ticks.y.right = element_line(colour = "grey45"))
  if (!show_x)
    p <- p + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  p
}

nut_ids <- names(nut_map)
n_nut   <- length(nut_ids)

dep_final_panels <- imap(nut_ids, function(id, j) {
  p <- make_nut_panel_s2(
    id, "Deposition", show_left_title = TRUE, show_right_title = TRUE,
    show_title = TRUE, show_x = (j == n_nut), compact_axis_titles = TRUE
  )
  if (j == 1) p <- p + labs(title = paste0(
    "Atmospheric deposition (", DEP_UNIT_S2, ")\n", nut_map[[id]]$disp
  ))
  p
})

lake_final_panels <- imap(nut_ids, function(id, j) {
  p <- make_nut_panel_s2(
    id, "In-lake", show_left_title = TRUE, show_right_title = TRUE,
    show_title = TRUE, show_x = (j == n_nut), compact_axis_titles = TRUE
  )
  if (j == 1) p <- p + labs(title = paste0(
    "In-lake 0-10 m (", LAKE_UNIT_S2, ")\n", nut_map[[id]]$disp
  ))
  p
})

s2_horizontal_panels <- unlist(
  map2(dep_final_panels, lake_final_panels, ~list(.x, .y)),
  recursive = FALSE
)

fig_s2_horizontal <- wrap_plots(s2_horizontal_panels, ncol = 2, byrow = TRUE) +
  plot_annotation(tag_levels = LO_TAG_LEVEL) &
  theme(
    plot.tag = element_text(size = LO_FS_TAG, face = "bold", family = BASE_FAMILY,
                            hjust = 1, vjust = 1),
    plot.tag.position = c(.98, .92)
  )


ggsave("figures/supplemental_final/numbered/fig_s4.png", fig_s2_horizontal, width=LO_WIDTH_MAX, height=LO_HEIGHT_MAX, units="cm", dpi=LO_DPI_LINE, device=ragg::agg_png, bg="white")
