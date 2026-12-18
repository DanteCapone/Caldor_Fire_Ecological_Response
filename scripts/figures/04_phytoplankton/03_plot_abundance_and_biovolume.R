# Plot biovolume for Figure 4 and abundance for Figure S6.
make_metric_panel <- function(depth_fn, zone_title, metric = c("biovolume", "abundance"),
                              show_y_title = TRUE) {
  metric <- match.arg(metric)
  value_col <- if (metric == "biovolume") "biovolume" else "abundance"
  y_lab <- if (metric == "biovolume") {
    expression("Biovolume ("*mu*"m"^3*" L"^-1*")")
  } else {
    expression("Abundance (cells L"^-1*")")
  }

  bv <- clean_ltp %>%
    filter(depth_fn(depth_m),
           month_date >= FIG4_TS_START, month_date <= FIG4_TS_END) %>%
    mutate(taxon_grp = recode_taxa(taxon)) %>%
    group_by(month_date, taxon_grp) %>%
    summarise(total_value = sum(.data[[value_col]], na.rm = TRUE), .groups = "drop")

  bv_tot <- bv %>% group_by(month_date) %>%
    summarise(tot = sum(total_value), .groups = "drop")
  y_upper <- max(bv_tot$tot, na.rm = TRUE) * 1.03
  if (!is.finite(y_upper) || y_upper <= 0) y_upper <- 1

  ggplot(bv, aes(x = month_date, y = total_value, fill = taxon_grp)) +
    annotate("rect", xmin = CALDOR_START, xmax = CALDOR_END,
             ymin = -Inf, ymax = Inf, fill = "firebrick", alpha = 0.08) +
    geom_col(position = "stack", width = 27, colour = NA) +
    geom_vline(xintercept = CALDOR_START,
               linetype = "dashed", colour = "firebrick", linewidth = LO_LW_MID) +
    scale_fill_manual(values = taxon_cols, labels = lo_abbreviate_taxon, name = "Taxon",
                      guide = guide_legend(ncol = 3, reverse = TRUE,
                                           byrow = TRUE,
                                           override.aes = list(linewidth = 0))) +
    scale_x_date(breaks = seq(FIG4_TS_START, as.Date("2025-01-01"), by = "1 year"),
                 date_labels = "%Y",
                 limits = c(FIG4_TS_START - 15, FIG4_TS_END + 15),
                 expand = expansion(mult = c(0.01, 0.01))) +
    scale_y_continuous(
      labels = label_scientific(),
      limits = c(0, y_upper),
      expand = expansion(mult = c(0, 0))
    ) +
    labs(title = zone_title, x = NULL,
         y = if (show_y_title) y_lab else NULL) +
    bar_theme +
    theme(plot.title = element_text(size = 7, face = "bold", hjust = 0, margin = margin(b = 0.2 * LO_FIG_SCALE, unit = "mm"), family = BASE_FAMILY),
      legend.text = element_text(face = "italic", size = 6,
                                 family = BASE_FAMILY),
      legend.title = element_text(face = "bold", size = 6,
                                  family = BASE_FAMILY)
    )
}

p2 <- make_metric_panel(
  function(d) d >= 5 & d <= 40,
  "5\u201340 m",
  metric = "biovolume"
)

p3 <- make_metric_panel(
  function(d) d >= 60 & d <= 90,
  "60\u201390 m",
  metric = "biovolume",
  show_y_title = TRUE
)

p2_abund <- make_metric_panel(
  function(d) d <= 40,
  "0-40m",
  metric = "abundance"
)

p3_abund <- make_metric_panel(
  function(d) d >= 60 & d <= 105,
  "60-105m",
  metric = "abundance",
  show_y_title = TRUE
)
