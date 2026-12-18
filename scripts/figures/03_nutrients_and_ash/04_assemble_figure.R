# Assemble the four panels and save the data used for the nutrient comparisons.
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

write_csv(bind_rows(mutate(dep_fold, panel = "Atmospheric deposition"),
                    mutate(lake_fold, panel = "In-lake concentration")),
          file.path(OUT_DIR, "figure_3_v2_enrichment_summary.csv"))
write_csv(composition_data, file.path(OUT_DIR, "figure_3_v2_composition_data.csv"))
write_csv(fold_plot_data, file.path(OUT_DIR, "figure_3_v2_logfold_data.csv"))
write_csv(fold_reference, file.path(OUT_DIR, "figure_3_v2_logfold_reference.csv"))
write_csv(fold_tests, file.path(OUT_DIR, "figure_3_v2_mann_whitney_results.csv"))
caption_text <- paste0(
  "Nutrient pathways. (a) Atmospheric deposition and (b) surface-water (0-10 m) nutrient responses during the August-October 2021 Caldor Fire period. Labels use source-column names: deposition panels show SRP and TP, whereas surface-water panels show TRP and THP; molar ratios are DIN:SRP and DIN:TRP, respectively. Historical distributions (violins) and 2021 observations (points) are expressed as log2-fold differences from the same-calendar-month historical median. Black bars and open circles denote the historical 95% interval and median, respectively. Red (+) and blue (-) indicate a significantly higher or lower 2021 response, respectively, based on two-sided Mann-Whitney U tests (Wilcoxon rank-sum tests) with Benjamini-Hochberg correction across the 12 nutrient-source comparisons (pBH < 0.05); unlabeled rows were not significant. Panel (c) compares the mean elemental composition of deposition collected in the north and south ash-collection areas. Major nutrients, minor nutrients, and trace metals use independent y-axis scales. Panel (d) shows Tahoe no-smoke NET PPR normalized by the mean control chlorophyll a concentration; points are individual observations, diamonds are means, error bars are SD, and letters are Tukey HSD groups."
)
writeLines(caption_text, file.path(OUT_DIR, "figure_3_v2_caption.txt"))
ggsave(file.path(OUT_DIR, "figure_3_v2.png"), figure_3_v2,
       width = 17.8, height = 15.2, units = "cm", dpi = LO_DPI,
       device = ragg::agg_png, bg = "white")
