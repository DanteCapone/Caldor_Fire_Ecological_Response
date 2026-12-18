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
figure1_label_theme <- theme(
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
p_rad_par <- p_rad_par + figure1_label_theme
p_rad_uv <- p_rad_uv + figure1_label_theme
p_rad_secchi <- p_rad_secchi + figure1_label_theme
p_rad_heat <- p_rad_heat + figure1_label_theme
p_n <- p_n + figure1_label_theme
p_p <- p_p + figure1_label_theme
p_ratio <- p_ratio + figure1_label_theme
p_runoff <- p_runoff + figure1_label_theme +
  theme(legend.text = element_text(size = 8, face = "bold"))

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

caldor_forcing_2col <- wrap_plots(
  p_rad_par, p_n, p_rad_uv, p_p, p_rad_secchi, p_ratio, p_rad_heat, p_runoff,
  ncol = 2, byrow = TRUE, widths = c(1, 1), heights = rep(1, 4)
) & theme(plot.background = element_rect(fill = "white", colour = NA))

# Draw one outline around the full plot area (including axes) of each pathway.
caldor_forcing_2col <- patchworkGrob(caldor_forcing_2col)
add_pathway_outline <- function(figure, panels, colour) {
  boxes <- figure$layout[match(paste0("background-", panels), figure$layout$name), ]
  inset <- grid::unit(1, "npc") - grid::unit(1, "mm")
  gtable::gtable_add_grob(
    figure,
    grid::rectGrob(width = inset, height = inset,
                   gp = grid::gpar(fill = NA, col = colour, lwd = 1.1)),
    t = min(boxes$t), l = min(boxes$l), b = max(boxes$b), r = max(boxes$r),
    name = paste0("pathway-outline-", panels[1])
  )
}
caldor_forcing_2col <- caldor_forcing_2col |>
  add_pathway_outline(c(1, 3, 5, 7), COL_RADIATIVE) |>
  add_pathway_outline(c(2, 4, 6), COL_NUTRIENT) |>
  add_pathway_outline(8, "#4B83A7")

ggsave(file.path(FORCING_OUT, "fig02_caldor_forcing.png"), caldor_forcing_2col,
       width = 12.7, height = 15.24, units = "cm", dpi = 1200,
       device = ragg::agg_png, bg = "white")
