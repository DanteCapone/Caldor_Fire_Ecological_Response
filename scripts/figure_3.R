suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(patchwork)
  library(scales)
  library(ragg)
})
source("R/shared/aesthetics.R")

NUTRI_MLTP <- file.path("data", "lake_environmental_data", "nutrients", "Tahoe_MLTP_Nutrient.csv")
DEPO_FILE <- file.path("data", "lake_environmental_data", "deposition", "WY2025_TERC_Midlake_AD_Data_FINAL_edit3.csv")
OUT_DIR <- file.path("figures", "figure_3_nutrients")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

BASE_FAMILY <- "Times New Roman"
FIRE_YEAR <- 2021
FIRE_START <- as.Date("2021-08-14")
FIRE_END <- as.Date("2021-10-21")
SEASON_MONTHS <- 8:10
MAX_DEPTH_M <- 10
N_ATOMIC_MASS <- 14.0067
P_ATOMIC_MASS <- 30.973762
COL_DEP_HIST <- "#BDBDBD"
COL_DEP_2021 <- "#D55E00"
COL_LAK_2021 <- "#0072B2"
NUT_LEVELS_DEP <- c("NO3", "NH4", "TKN", "SRP", "TP")
NUT_LEVELS_LAKE <- c("NO3", "NH4", "TKN", "TRP", "THP")
NUT_LEVELS <- c("NO3", "NH4", "TKN", "SRP", "TP", "TRP", "THP")
NUT_DISPLAY <- c(
  NO3 = "NO3", NH4 = "NH4", TKN = "TKN", SRP = "SRP", TP = "TP",
  TRP = "TRP", THP = "THP"
)

# ---- Established Figure 3 data processing -----------------------------------
lake_long <- read_csv(NUTRI_MLTP, show_col_types = FALSE) %>%
  mutate(Date = as.Date(Date), Year = year(Date), Month = month(Date)) %>%
  filter(Depth <= MAX_DEPTH_M, Month %in% SEASON_MONTHS) %>%
  select(Date, Year, Month, NO3, NH4, TRP, THP, TKN) %>%
  pivot_longer(c(NO3, NH4, TRP, THP, TKN), names_to = "nut_raw", values_to = "value") %>%
  mutate(nutrient = recode(nut_raw, TRP = "TRP", THP = "THP"),
         nutrient = factor(nutrient, levels = NUT_LEVELS_LAKE), source = "In-lake",
         period = if_else(Year == FIRE_YEAR, "2021", "Historical")) %>%
  filter(!is.na(value))

dep_raw <- read_csv(DEPO_FILE, show_col_types = FALSE) %>%
  filter(!is.na(Start_Datetime), !is.na(End_Datetime)) %>%
  mutate(Start_Date = as.Date(Start_Datetime), End_Date = as.Date(End_Datetime),
         Mid_Date = Start_Date + as.integer(End_Date - Start_Date) %/% 2L,
         Year = year(Mid_Date), Month = month(Mid_Date))

dep_long <- dep_raw %>%
  filter(Month %in% SEASON_MONTHS) %>%
  select(Date = Mid_Date, Year, Month, NO3 = NO3_Daily_Load, NH4 = NH4_Daily_Load,
         TKN = TKN_Daily_Load, SRP = SRP_Daily_Load, TP = TP_Daily_Load) %>%
  pivot_longer(c(NO3, NH4, TKN, SRP, TP), names_to = "nutrient", values_to = "value") %>%
  mutate(nutrient = factor(nutrient, levels = NUT_LEVELS_DEP), source = "Deposition",
         period = if_else(Year == FIRE_YEAR, "2021", "Historical")) %>%
  filter(!is.na(value))

box_data <- bind_rows(lake_long, dep_long)

safe_log2 <- function(x) log2(pmax(x, .Machine$double.eps))
METRIC_LEVELS <- c(NUT_LEVELS, "DIN:SRP", "DIN:TRP")
METRIC_DISPLAY <- c(NUT_DISPLAY, "DIN:SRP" = "DIN:SRP", "DIN:TRP" = "DIN:TRP")

lake_ratio_fold <- read_csv(NUTRI_MLTP, show_col_types = FALSE) %>%
  mutate(Date = as.Date(Date), Year = year(Date), Month = month(Date)) %>%
  filter(Depth <= MAX_DEPTH_M, Month %in% SEASON_MONTHS) %>%
  transmute(
    Date, Year, Month,
    value = ((as.numeric(NO3) + as.numeric(NH4)) / N_ATOMIC_MASS) / (as.numeric(TRP) / P_ATOMIC_MASS),
    metric = "DIN:TRP", source = "In-lake",
    period = if_else(Year == FIRE_YEAR, "2021", "Historical")
  ) %>%
  filter(is.finite(value), value > 0)

dep_ratio_fold <- dep_raw %>%
  filter(Month %in% SEASON_MONTHS) %>%
  transmute(
    Date = Mid_Date, Year, Month,
    value = ((as.numeric(NO3_Daily_Load) + as.numeric(NH4_Daily_Load)) / N_ATOMIC_MASS) /
      (as.numeric(SRP_Daily_Load) / P_ATOMIC_MASS),
    metric = "DIN:SRP", source = "Deposition",
    period = if_else(Year == FIRE_YEAR, "2021", "Historical")
  ) %>%
  filter(is.finite(value), value > 0)

fold_plot_input <- bind_rows(
  box_data %>%
    transmute(Date, Year, Month, value, metric = as.character(nutrient), source, period),
  lake_ratio_fold,
  dep_ratio_fold
) %>%
  filter(is.finite(value), value > 0) %>%
  mutate(metric = factor(metric, levels = METRIC_LEVELS))

fold_month_reference <- fold_plot_input %>%
  filter(period == "Historical") %>%
  group_by(source, metric, Month) %>%
  summarise(historical_month_median = median(value, na.rm = TRUE), .groups = "drop")

fold_plot_data <- fold_plot_input %>%
  left_join(fold_month_reference, by = c("source", "metric", "Month")) %>%
  mutate(log_fold_difference = safe_log2(value / historical_month_median)) %>%
  filter(is.finite(log_fold_difference))

fold_tests <- fold_plot_data %>%
  group_by(source, metric) %>%
  summarise(
    n_hist = sum(period == "Historical"),
    n_2021 = sum(period == "2021"),
    wilcox_w_2021 = {
      historical <- log_fold_difference[period == "Historical"]
      focal <- log_fold_difference[period == "2021"]
      if (length(historical) >= 2L && length(focal) >= 2L) {
        as.numeric(wilcox.test(focal, historical, exact = FALSE)$statistic)
      } else NA_real_
    },
    p_val = {
      historical <- log_fold_difference[period == "Historical"]
      focal <- log_fold_difference[period == "2021"]
      if (length(historical) >= 2L && length(focal) >= 2L) {
        wilcox.test(historical, focal, exact = FALSE)$p.value
      } else NA_real_
    },
    median_2021_log_fold = median(log_fold_difference[period == "2021"], na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    mann_whitney_u_2021 = wilcox_w_2021,
    p_adj_bh = p.adjust(p_val, method = "BH"),
    sig_label = case_when(
      is.na(p_adj_bh) ~ "",
      p_adj_bh < .001 ~ "***",
      p_adj_bh < .01 ~ "**",
      p_adj_bh < .05 ~ "*",
      TRUE ~ ""
    ),
    effect_symbol = case_when(
      p_adj_bh < .05 & median_2021_log_fold > 0 ~ "(+)",
      p_adj_bh < .05 & median_2021_log_fold < 0 ~ "(-)",
      TRUE ~ ""
    ),
    effect_colour = case_when(
      effect_symbol == "(+)" ~ "firebrick3",
      effect_symbol == "(-)" ~ "#0072B2",
      TRUE ~ "transparent"
    )
  )

fold_reference <- fold_plot_data %>%
  filter(period == "Historical") %>%
  group_by(source, metric) %>%
  summarise(
    historical_median = median(log_fold_difference, na.rm = TRUE),
    historical_lo = quantile(log_fold_difference, .025, na.rm = TRUE),
    historical_hi = quantile(log_fold_difference, .975, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(fold_tests, by = c("source", "metric"))

shared_fold_x <- range(c(
  fold_plot_data$log_fold_difference,
  fold_reference$historical_lo,
  fold_reference$historical_hi
), na.rm = TRUE)

make_logfold_distribution_panel <- function(source_name, focal_colour, title,
                                            metric_levels) {
  panel_data <- fold_plot_data %>% filter(source == source_name)
  hist_data <- panel_data %>% filter(period == "Historical")
  focal_data <- panel_data %>% filter(period == "2021")
  panel_ref <- fold_reference %>% filter(source == source_name)
  label_x <- shared_fold_x[2] + 0.25

  ggplot() +
    geom_vline(xintercept = 0, colour = "grey35", linewidth = .42 * LO_FIG_SCALE) +
    geom_violin(
      data = hist_data,
      aes(x = log_fold_difference, y = metric),
      orientation = "y", fill = COL_DEP_HIST, colour = "grey55", alpha = .70,
      linewidth = .32 * LO_FIG_SCALE, trim = FALSE
    ) +
    geom_segment(
      data = panel_ref,
      aes(x = historical_lo, xend = historical_hi, y = metric, yend = metric),
      colour = "grey20", linewidth = 1.0 * LO_FIG_SCALE
    ) +
    geom_point(
      data = panel_ref,
      aes(x = historical_median, y = metric),
      shape = 21, fill = "white", colour = "grey15", size = 2.2 * LO_FIG_SCALE
    ) +
    geom_point(
      data = focal_data,
      aes(x = log_fold_difference, y = metric),
      position = position_jitter(height = .10, width = 0),
      shape = 21, fill = focal_colour, colour = focal_colour,
      size = 2.35 * LO_FIG_SCALE, alpha = .95
    ) +
    geom_text(
      data = panel_ref,
      aes(x = label_x, y = metric, label = effect_symbol, colour = effect_colour),
      hjust = 0, vjust = .35, size = 2.4 * LO_FIG_SCALE,
      fontface = "bold", family = BASE_FAMILY, show.legend = FALSE
    ) +
    scale_y_discrete(limits = rev(metric_levels), labels = unname(METRIC_DISPLAY[rev(metric_levels)])) +
    scale_x_continuous(
      breaks = pretty(shared_fold_x, n = 5),
      expand = expansion(mult = c(.03, .18))
    ) +
    coord_cartesian(xlim = c(shared_fold_x[1] - .18, label_x + .20), clip = "off") +
    scale_colour_identity() +
    labs(title = title, x = "Log2-fold difference (2021 vs. historical)", y = NULL) +
    theme_classic(base_size = 7.2, base_family = BASE_FAMILY) +
    theme(
      axis.title = element_text(size = 7.2 * LO_FIG_SCALE),
      axis.text = element_text(size = 6.4 * LO_FIG_SCALE),
      axis.line.y = element_blank(), axis.ticks.y = element_blank(),
      plot.title = element_text(size = 8 * LO_FIG_SCALE, face = "bold"),
      plot.margin = margin(1.5, 5.5, 1.5, 1.5, "mm")
    )
}

p_dep <- make_logfold_distribution_panel(
  "Deposition", COL_DEP_2021,
  "Atmospheric nutrient deposition", c(NUT_LEVELS_DEP, "DIN:SRP")
)
p_lake <- make_logfold_distribution_panel(
  "In-lake", COL_LAK_2021,
  "Surface-water nutrients (0-10 m)", c(NUT_LEVELS_LAKE, "DIN:TRP")
)



composition_colours <- c(
  Ca = "#4E79A7", K = "#F28E2B", Fe = "#E15759", Mg = "#76B7B2",
  TP = "#59A14F", Na = "#EDC948", Mn = "#B07AA1", Zn = "#FF9DA7",
  Cu = "#9C755F", Co = "#BAB0AC", Pb = "#86BCB6", Cr = "#FFBE7D",
  Ni = "#8CD17D", Cd = "#B699C0", As = "#F1CE63"
)
composition_order <- list(
  "Major nutrients" = c("Ca", "K", "Fe", "Mg", "TP", "Na", "Mn"),
  "Minor nutrients" = c("Zn", "Cu", "Co"),
  "Trace metals" = c("Pb", "Cr", "Ni", "Cd", "As")
)
composition_backgrounds <- c(
  "Major nutrients" = "#EDF3F8", "Minor nutrients" = "#FDF1F2",
  "Trace metals" = "#EDF7EE"
)

# Each site contributes equally within distance group after closing to the 15 measured elements.
ASH_CHLA_FILE <- "data/experiments/ashexpt_chla.csv"
ASH_PPR_FILE <- "data/experiments/ashexpt_PPR.csv"
composition_data <- read_csv("data/processed/ash_element_deposition_sites_2021_08_26_09_10.csv",
                             show_col_types = FALSE) %>%
  mutate(group = if_else(site_id <= 3, "Close_mean_percent", "Far_mean_percent")) %>%
  select(site_id, group, TP_rate_ug_m2_d:Pb_rate_ug_m2_d) %>%
  pivot_longer(ends_with("_rate_ug_m2_d"), names_to = "Element") %>%
  group_by(site_id) %>%
  mutate(Element = str_remove(Element, "_rate_ug_m2_d$"), pct = 100 * value / sum(value),
         Category = case_when(Element %in% composition_order[[1]] ~ names(composition_order)[1],
                              Element %in% composition_order[[2]] ~ names(composition_order)[2],
                              TRUE ~ names(composition_order)[3])) %>%
  group_by(Category, Element, group) %>%
  summarise(pct = mean(pct), .groups = "drop") %>%
  pivot_wider(names_from = group, values_from = pct) %>%
  pivot_longer(c(Close_mean_percent, Far_mean_percent),
               names_to = "distance_group", values_to = "percent") %>%
  mutate(
    distance_group = recode(
      distance_group,
      Close_mean_percent = "South\nAsh",
      Far_mean_percent = "North\nAsh"
    ),
    distance_group = factor(
      distance_group, levels = c("North\nAsh", "South\nAsh")
    ),
    Category = factor(Category, levels = names(composition_order)),
    Element = factor(Element, levels = unlist(composition_order, use.names = FALSE))
  )

make_composition_subplot <- function(category, y_breaks, y_max, y_label = NULL) {
  category_data <- composition_data %>%
    filter(Category == category) %>%
    mutate(Element = factor(Element, levels = composition_order[[category]]))

  ggplot(category_data, aes(x = distance_group, y = percent, fill = Element)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf,
             fill = composition_backgrounds[[category]], colour = NA) +
    geom_col(width = .64, position = position_stack(reverse = TRUE),
             colour = "white", linewidth = .22 * LO_FIG_SCALE) +
    scale_fill_manual(values = composition_colours[composition_order[[category]]], name = NULL) +
    scale_y_continuous(limits = c(0, y_max), breaks = y_breaks) +
    labs(title = category, x = NULL, y = y_label) +
    theme_classic(base_size = 7.2, base_family = BASE_FAMILY) +
    theme(
      axis.title = element_text(size = 7.2 * LO_FIG_SCALE),
      axis.text = element_text(size = 6.4 * LO_FIG_SCALE),
      axis.line = element_line(linewidth = LO_LW_THIN),
      axis.ticks = element_line(linewidth = LO_LW_THIN),
      plot.title = element_text(size = 7.4 * LO_FIG_SCALE, face = "bold", hjust = .5),
      legend.position = "bottom",
      legend.text = element_text(size = 5.1 * LO_FIG_SCALE),
      legend.key.height = unit(1.8, "mm"),
      legend.key.width = unit(2.2, "mm"),
      legend.spacing.x = unit(.25, "mm"),
      legend.margin = margin(t = -3, b = -2, unit = "pt"),
      plot.margin = margin(1.5, 0, 0, 0, "mm")
    )
}

p_composition_major <- make_composition_subplot(
  "Major nutrients", seq(0, 100, 25), 100,
  "Mean contribution\nto total deposition (%)"
)
p_composition_minor <- make_composition_subplot(
  "Minor nutrients", seq(0, .56, .14), .56
)
p_composition_trace <- make_composition_subplot(
  "Trace metals", seq(0, .12, .03), .12
)
p_composition <- wrap_plots(
  p_composition_major + labs(tag = "c"), p_composition_minor, p_composition_trace,
  ncol = 3, widths = c(1.25, .85, .95), guides = "collect"
) +
  plot_annotation(theme = theme(
    legend.position = "bottom",
    legend.box.just = "center",
    legend.direction = "horizontal"
  ))
make_ppr_normalized_panel <- function() {
  treatment_labels <- c(
    "a.control" = "Control",
    "b.NP" = "Inorganic\nnutrient",
    "h.BA1" = "North Ash",
    "i.BA2" = "South Ash"
  )
  chla <- read_csv(ASH_CHLA_FILE, show_col_types = FALSE) %>%
    filter(lake == "Tahoe", smoke_trt == "no smoke", treatment == "a.control")
  control_chla_mean <- mean(chla$ChlorophyllA, na.rm = TRUE)
  if (!is.finite(control_chla_mean) || control_chla_mean <= 0) {
    stop("Cannot normalize PPR: Tahoe no-smoke control chlorophyll-a mean is invalid.")
  }
  ppr_data <- read_csv(ASH_PPR_FILE, show_col_types = FALSE) %>%
    filter(lake == "Tahoe", smoke_trt == "no smoke", treatment %in% names(treatment_labels)) %>%
    transmute(
      sample, treatment = factor(treatment, levels = names(treatment_labels)),
      net_ppr = as.numeric(NET_PPR),
      normalized_ppr = net_ppr / control_chla_mean
    ) %>%
    filter(is.finite(normalized_ppr))
  ppr_summary <- ppr_data %>%
    group_by(treatment) %>%
    summarise(
      n = n(), mean_normalized_ppr = mean(normalized_ppr),
      sd_normalized_ppr = sd(normalized_ppr), .groups = "drop"
    )
  fit <- aov(normalized_ppr ~ treatment, data = ppr_data)
  tukey <- TukeyHSD(fit)$treatment %>% as.data.frame() %>% rownames_to_column("comparison")
  letters <- multcompView::multcompLetters4(fit, TukeyHSD(fit))$treatment
  ppr_letters <- tibble(
    treatment = factor(names(letters$Letters), levels = levels(ppr_data$treatment)),
    significance_group = unname(letters$Letters)
  )
  ppr_summary <- ppr_summary %>%
    left_join(ppr_letters, by = "treatment") %>%
    mutate(label_y = mean_normalized_ppr + sd_normalized_ppr + 0.30)

  write_csv(ppr_data, file.path(OUT_DIR, "figure_3_v2_ppr_normalized_data.csv"))
  write_csv(ppr_summary, file.path(OUT_DIR, "figure_3_v2_ppr_normalized_summary.csv"))
  write_csv(tukey, file.path(OUT_DIR, "figure_3_v2_ppr_normalized_tukey.csv"))

  ggplot(ppr_data, aes(x = treatment, y = normalized_ppr)) +
    geom_point(position = position_jitter(width = 0.07, height = 0, seed = 42),
               shape = 21, fill = "#56B4E9", colour = "grey20", size = 2.4,
               stroke = 0.35) +
    geom_errorbar(data = ppr_summary,
                  aes(x = treatment, ymin = mean_normalized_ppr - sd_normalized_ppr,
                      ymax = mean_normalized_ppr + sd_normalized_ppr),
                  inherit.aes = FALSE, width = 0.12, linewidth = 0.42) +
    geom_point(data = ppr_summary, aes(x = treatment, y = mean_normalized_ppr),
               inherit.aes = FALSE, shape = 23, fill = "black", colour = "black", size = 3) +
    geom_text(data = ppr_summary, aes(x = treatment, y = label_y, label = significance_group),
              inherit.aes = FALSE, fontface = "bold", size = 3.6) +
    scale_x_discrete(labels = treatment_labels) +
    scale_y_continuous(expand = expansion(mult = c(0.04, 0.12))) +
    labs(
      x = NULL,
      y = expression(atop("Net PPR / Chl "*italic(a),
                           "(mg C mg Chl "*italic(a)^-1*" h"^-1*")"))
    ) +
    theme_classic(base_size = LO_FONT_MIN_PT, base_family = BASE_FAMILY) +
    theme(
      axis.title = element_text(size = LO_FONT_MIN_PT),
      axis.text.x = element_text(size = 6.6 * LO_FIG_SCALE, lineheight = .85,
                                 angle = 35, hjust = 1, vjust = 1),
      axis.text.y = element_text(size = LO_FONT_MIN_PT),
      plot.margin = margin(2, 2, 2, 2, "mm")
    )
}
p_ppr <- make_ppr_normalized_panel() + labs(tag = "d")

top_row <- wrap_plots(p_dep + labs(tag = "a"), p_lake + labs(tag = "b"), ncol = 2)
bottom_row <- wrap_plots(p_composition, p_ppr, ncol = 2, widths = c(2, 1.2))
figure_3_v2 <- wrap_plots(top_row, plot_spacer(), bottom_row, ncol = 1,
                           heights = c(1, .055, .92))
figure_3_v2 <- figure_3_v2 &
  theme(
    plot.tag = element_text(face = "bold", size = 9 * LO_FIG_SCALE,
                            family = BASE_FAMILY),
    plot.tag.position = c(.015, .985),
    axis.text.x = element_text(lineheight = .85),
    plot.subtitle = element_blank()
  )

write_csv(composition_data, file.path(OUT_DIR, "figure_3_v2_composition_data.csv"))
write_csv(fold_plot_data, file.path(OUT_DIR, "figure_3_v2_logfold_data.csv"))
write_csv(fold_reference, file.path(OUT_DIR, "figure_3_v2_logfold_reference.csv"))
write_csv(fold_tests, file.path(OUT_DIR, "figure_3_v2_mann_whitney_results.csv"))
caption_text <- paste0(
  "Nutrient pathways. (a) Atmospheric deposition and (b) surface-water (0-10 m) nutrient responses during the August-October 2021 Caldor Fire period. Labels use source-column names: deposition panels show SRP and TP, whereas surface-water panels show TRP and THP; molar ratios are DIN:SRP and DIN:TRP, respectively. Historical distributions (violins) and 2021 observations (points) are expressed as log2-fold differences from the same-calendar-month historical median. Black bars and open circles denote the historical 95% interval and median, respectively. Red (+) and blue (-) indicate a significantly higher or lower 2021 response, respectively, based on two-sided Mann-Whitney U tests (Wilcoxon rank-sum tests) with Benjamini-Hochberg correction across the 12 nutrient-source comparisons (pBH < 0.05); unlabeled rows were not significant. Panel (c) compares the mean elemental composition of deposition collected in the north and south ash-collection areas. Major nutrients, minor nutrients, and trace metals use independent y-axis scales. Panel (d) shows Tahoe no-smoke NET PPR normalized by the mean control chlorophyll a concentration; points are individual observations, diamonds are means, error bars are SD, and letters are Tukey HSD groups."
)
writeLines(caption_text, file.path(OUT_DIR, "figure_3_v2_caption.txt"))
ggsave(file.path(OUT_DIR, "figure_3_v2.pdf"), figure_3_v2,
       width = 17.8, height = 15.2, units = "cm",
       device = grDevices::cairo_pdf, bg = "white")
write_csv(lake_ratio_fold %>% filter(Year == 2021), file.path(OUT_DIR, "water_molar_ratios.csv"))
