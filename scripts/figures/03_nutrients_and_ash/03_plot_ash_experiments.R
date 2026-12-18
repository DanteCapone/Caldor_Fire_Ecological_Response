# Compare ash composition and plot primary production in the Tahoe ash experiment.
COMPOSITION_FILE <- Sys.getenv(
  "CALDOR_FIG3_COMPOSITION_FILE",
  unset = file.path(
    "data", "Figure 3", "Figure 3", "Close_Far_Composition_Analysis",
    "group_mean_nutrient_percentages.csv"
  )
)
ASH_CHLA_FILE <- Sys.getenv(
  "CALDOR_FIG3_ASH_CHLA_FILE",
  unset = file.path("data", "Figure 3", "Figure 3", "ashexpt_chla.csv")
)
ASH_PPR_FILE <- Sys.getenv(
  "CALDOR_FIG3_ASH_PPR_FILE",
  unset = file.path("data", "Figure 3", "Figure 3", "ashexpt_PPR.csv")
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

composition_data <- read_csv(COMPOSITION_FILE, show_col_types = FALSE) %>%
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
