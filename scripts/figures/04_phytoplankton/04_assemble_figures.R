# Combine the chlorophyll profiles with each pair of phytoplankton panels.
make_fig4_composite <- function(lower_top, lower_bottom, label_theme = theme(),
                                panel_tag_size = 8.5) {
  panel_tag_theme <- theme(
    plot.tag = element_text(face = "bold", size = panel_tag_size, family = BASE_FAMILY)
  )

  first_profile <- p1_aug
  labelled_profile <- p1_oct
  if (identical(label_theme$axis.title$face, "bold")) {
    labelled_profile <- labelled_profile + labs(y = expression(bold("Chlorophyll-a ("*mu*"g L"^-1*")")))
  }
  profile_label_theme <- label_theme
  if (!is.null(label_theme$axis.text)) {
    first_profile <- first_profile + theme(axis.text.y = label_theme$axis.text)
    profile_label_theme <- label_theme + theme(axis.text.x = label_theme$axis.text)
  }
  profile_row <- wrap_plots(
    first_profile + labs(tag = NULL), p1_sep + labs(tag = NULL),
    labelled_profile + labs(tag = NULL), p1_nov + labs(tag = NULL),
    p1_dec + labs(tag = NULL), p1_jan + labs(tag = NULL),
    nrow = 1, widths = c(1.12, rep(1, 5))
  ) & profile_label_theme
  profile_panels <- wrap_elements(full = profile_row) +
    labs(tag = "a") +
    theme(plot.tag.position = c(0.985, 0.985)) & panel_tag_theme

  bottom_panels <- ((lower_top + labs(tag = "b") +
                       theme(plot.tag.position = c(0.985, 0.985))) /
                    (lower_bottom + labs(tag = "c") +
                       theme(plot.tag.position = c(0.985, 0.985)))) +
    plot_layout(guides = "collect", axes = "collect_y",
                axis_titles = "collect") &
    theme(legend.position = "bottom",
          plot.margin = margin(0.5 * LO_FIG_SCALE, 1 * LO_FIG_SCALE,
                               0.5 * LO_FIG_SCALE, 1 * LO_FIG_SCALE, "mm")) &
    panel_tag_theme & label_theme

  composite <- profile_panels / bottom_panels +
    plot_layout(heights = c(4, 7))

  composite &
    theme(plot.margin = margin(1.0, 0.8, 0.8, 0.8, "mm"))
}

fig4_v2 <- make_fig4_composite(
  p2, p3,
  label_theme = theme(
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 9.5),
    plot.title = element_text(size = 10)
  ),
  panel_tag_size = 11
)
ggsave(file.path(V2_DIR, "fig04_phytoplankton_response.png"), plot = fig4_v2,
       width = FIG4_WIDTH_CM, height = FIG4_HEIGHT_CM, dpi = LO_DPI, units = "cm",
       device = ragg::agg_png)

cat("Canonical Figure 04 saved to:", file.path(V2_DIR, "fig04_phytoplankton_response.png"), "\n")

fig4_abundance <- make_fig4_composite(
  p2_abund + labs(y = expression(bold("Abundance (cells L"^-1*")"))),
  p3_abund + labs(y = expression(bold("Abundance (cells L"^-1*")"))),
  label_theme = theme(axis.title = element_text(face = "bold"), axis.text = element_text(face = "bold"))
)
fig4_abundance_path <- file.path(OUT_DIR, "figure_4_abundance_final.png")
ggsave(fig4_abundance_path, plot = fig4_abundance,
       width = FIG4_WIDTH_CM, height = FIG4_HEIGHT_CM, dpi = LO_DPI, units = "cm",
       device = ragg::agg_png)
cat("Saved:", fig4_abundance_path, "\n")
