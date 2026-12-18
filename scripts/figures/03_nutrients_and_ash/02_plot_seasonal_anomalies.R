# Express each observation relative to the historical median for its calendar month.
METRIC_LEVELS <- c(NUT_LEVELS, "DIN:SRP", "DIN:TRP")
METRIC_DISPLAY <- c(NUT_DISPLAY, "DIN:SRP" = "DIN:SRP", "DIN:TRP" = "DIN:TRP")

lake_ratio_fold <- read_csv(NUTRI_MLTP, show_col_types = FALSE) %>%
  mutate(Date = as.Date(Date), Year = year(Date), Month = month(Date)) %>%
  filter(Depth <= MAX_DEPTH_M, Month %in% SEASON_MONTHS) %>%
  transmute(
    Date, Year, Month,
    value = (as.numeric(NO3) + as.numeric(NH4)) / (as.numeric(TRP) / P_ATOMIC_MASS),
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
    mann_whitney_u_2021 = wilcox_w_2021 - n_2021 * (n_2021 + 1) / 2,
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
      position = position_jitter(height = .10, width = 0, seed = 2021),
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
    labs(title = title, x = "Log2-fold change (2021 vs. historical)", y = NULL) +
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
