# Figure S11. Compare upper and lower water-column phytoplankton responses.
suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
})
source("scripts/shared/figure_4_taxon_colours.R")

source_path <- file.path("data", "lake_environmental_data", "phytoplankton",
                         "caldor_fire_phytoplankton_LTP_2005_2025_selected_depths.csv")
out_dir <- file.path("figures", "supplemental_final")
stem <- file.path(out_dir, "Figure_Sx_wildfire_responders")
display_dates <- as.Date(c("2019-01-01", "2025-12-31"))
fire_start <- as.Date("2021-08-14")
fire_end <- as.Date("2021-10-21")
response_end <- fire_end %m+% months(6)
zones <- c("0-40 m", "60-105 m")
zone_labels <- setNames(c("Upper water column (5\u201340 m)", "Lower water column (60\u201390 m)"), zones)

counts <- read_csv(source_path, show_col_types = FALSE) |>
  transmute(
    date, zone = depth_bin, depth_m = as.numeric(depth_num),
    genus = word(taxon, 1), source_taxon = taxon_original,
    biovolume_mm3_m3 = as.numeric(biovolume)
  ) |>
  filter(between(date, display_dates[1], display_dates[2]), zone %in% zones, depth_m >= 5)

visits <- counts |>
  summarise(sampled_depth_count = n_distinct(depth_m[is.finite(depth_m)]), .by = c(zone, date)) |>
  filter(sampled_depth_count >= 3L)

# Use the same biovolume sums for screening and for plotting.
accepted_biovolume <- semi_join(counts, visits, by = c("zone", "date"))
genus_labels <- accepted_biovolume |>
  filter(!is.na(genus), is.finite(biovolume_mm3_m3), biovolume_mm3_m3 > 0) |>
  summarise(n_source_taxa = n_distinct(source_taxon, na.rm = TRUE), .by = genus) |>
  mutate(
    suffix = if_else(n_source_taxa > 1L, "spp.", "sp."),
    genus_label = paste(genus, suffix),
    strip_label = paste0('italic(', genus, ')~"', suffix, '"')
  )
genus_biovolume <- accepted_biovolume |>
  filter(!is.na(genus)) |>
  summarise(biovolume_sum_mm3_m3 = sum(biovolume_mm3_m3),
            genus_recorded = TRUE, .by = c(zone, date, genus))

prefire_biovolume <- genus_biovolume |>
  filter(date < fire_start, is.finite(biovolume_sum_mm3_m3), biovolume_sum_mm3_m3 > 0) |>
  summarise(
    prefire_max_biovolume_mm3_m3 = max(biovolume_sum_mm3_m3),
    prefire_max_date = min(date[biovolume_sum_mm3_m3 == prefire_max_biovolume_mm3_m3]),
    .by = c(zone, genus)
  )
qualifying <- genus_biovolume |>
  filter(is.finite(biovolume_sum_mm3_m3), biovolume_sum_mm3_m3 > 0) |>
  group_by(zone, genus) |>
  slice_max(biovolume_sum_mm3_m3, n = 1, with_ties = TRUE) |>
  filter(all(date > fire_end & date <= response_end)) |>
  summarise(
    peak_date = min(date), peak_biovolume_mm3_m3 = first(biovolume_sum_mm3_m3),
    tied_peak_dates_n = n(), .groups = "drop"
  ) |>
  inner_join(prefire_biovolume, by = c("zone", "genus"), relationship = "one-to-one") |>
  mutate(peak_to_prefire_max = peak_biovolume_mm3_m3 / prefire_max_biovolume_mm3_m3) |>
  filter(peak_to_prefire_max >= 2)

# Select six per zone, then align the genera selected in both.
top_by_zone <- qualifying |>
  arrange(zone, desc(peak_biovolume_mm3_m3), genus) |>
  group_by(zone) |>
  slice_head(n = 6L) |>
  mutate(zone_peak_rank = row_number()) |>
  ungroup()

shared_order <- top_by_zone |>
  summarise(selected_zones_n = n_distinct(zone),
            largest_peak = max(peak_biovolume_mm3_m3), .by = genus) |>
  filter(selected_zones_n == length(zones)) |>
  arrange(desc(largest_peak), genus) |>
  transmute(genus, shared_row = row_number())

figure_4_genus_colours <- setNames(
  FIGURE_4_NAMED_TAXON_COLOURS, word(names(FIGURE_4_NAMED_TAXON_COLOURS), 1)
)
genus_colours <- c(
  figure_4_genus_colours,
  Dinobryon = "#3465A4", Elakatothrix = "#8D5900", Epipyxis = "#B00050",
  Epithemia = "#4D6500", Gymnodinium = "#117A80", Mastogloia = "#6E284D",
  Peridinium = "#364E73", Spondylosium = "#465D43"
)
responders <- top_by_zone |>
  left_join(shared_order, by = "genus", relationship = "many-to-one") |>
  arrange(zone, is.na(shared_row), shared_row, zone_peak_rank) |>
  mutate(plot_row = row_number(), .by = zone) |>
  left_join(genus_labels, by = "genus", relationship = "many-to-one") |>
  mutate(
    figure_4_colour_verified = genus %in% names(figure_4_genus_colours),
    colour = unname(genus_colours[genus]),
    subplot = letters[2L * (plot_row - 1L) + match(zone, zones)]
  ) |>
  arrange(plot_row, zone)
stopifnot(nrow(responders) > 0L, setequal(responders$zone, zones),
          !anyDuplicated(responders[c("genus", "zone")]), !anyNA(responders$colour))

trajectories <- responders |>
  select(zone, genus, strip_label, plot_row) |>
  inner_join(visits, by = "zone", relationship = "many-to-many") |>
  left_join(genus_biovolume, by = c("zone", "date", "genus"),
            relationship = "one-to-one") |>
  mutate(biovolume_sum_mm3_m3 = if_else(is.na(genus_recorded), 0, biovolume_sum_mm3_m3)) |>
  arrange(plot_row, zone, date)

total_biovolume <- accepted_biovolume |>
  summarise(biovolume_sum_mm3_m3 = sum(biovolume_mm3_m3), .by = c(zone, date)) |>
  left_join(visits, by = c("zone", "date"), relationship = "one-to-one") |>
  arrange(zone, date)

# Plot math keeps exponents readable and shows the zero tick as zero.
scientific_axis_labels <- function(breaks) {
  as.expression(lapply(breaks, function(value) {
    if (!is.finite(value)) return(NA_real_)
    if (value == 0) return(0)
    scientific <- as.numeric(strsplit(formatC(value, format = "e", digits = 1), "e",
                                       fixed = TRUE)[[1]])
    bquote(.(scientific[1]) %*% 10^.(scientific[2]))
  }))
}

fire_band <- annotate("rect", xmin = fire_start, xmax = fire_end,
                      ymin = -Inf, ymax = Inf, fill = "firebrick", alpha = 0.19)
series_theme <- theme_bw(base_size = 8.5, base_family = "Times New Roman") +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.22),
    strip.background = element_rect(fill = "grey96", colour = "grey50"),
    strip.text = element_text(size = 8.5, face = "plain", margin = margin(1.5, 0, 1.5, 0)),
    axis.text = element_text(face = "bold", colour = "black", size = 8),
    axis.title = element_text(face = "bold", size = 9),
    plot.margin = margin(1, 4, 1, 4),
    plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
    plot.tag = element_text(size = 9, face = "bold", hjust = 0, vjust = 1),
    plot.tag.location = "panel",
    plot.tag.position = c(0.01, 0.97)
  )

n_rows <- max(responders$plot_row)
year_axis <- scale_x_date(
  limits = display_dates, breaks = seq(display_dates[1], display_dates[2], by = "year"),
  date_labels = "%Y"
)

make_column <- function(zone_id) {
  selected <- filter(responders, zone == zone_id)
  y_label_row <- selected$plot_row[which.min(abs(selected$plot_row - (n_rows + 1) / 2))]
  heading <- ggplot() + labs(title = zone_labels[[zone_id]]) + theme_void() +
    theme(plot.title = element_text(size = 10, family = "Times New Roman",
                                    face = "bold", hjust = 0.5))
  plots <- map(selected$plot_row, function(row_id) {
    metadata <- filter(selected, plot_row == row_id)
    series <- filter(trajectories, zone == zone_id, plot_row == row_id)
    plot <- ggplot(series, aes(date, biovolume_sum_mm3_m3)) +
      fire_band +
      geom_hline(data = filter(metadata, is.finite(prefire_max_biovolume_mm3_m3)),
                 aes(yintercept = prefire_max_biovolume_mm3_m3), colour = "grey30",
                 linetype = "dashed", linewidth = 0.4) +
      geom_line(colour = metadata$colour, linewidth = 0.52, na.rm = TRUE) +
      geom_point(data = filter(series, date == metadata$peak_date), fill = metadata$colour,
                 colour = "grey20", shape = 23, size = 2.3, stroke = 0.35) +
      facet_wrap(~strip_label, labeller = label_parsed) +
      year_axis +
      scale_y_continuous(breaks = scales::breaks_pretty(n = 2),
                         labels = scientific_axis_labels,
                         expand = expansion(mult = c(0.07, 0.12))) +
      labs(tag = metadata$subplot, x = NULL,
           y = if (zone_id == zones[1] && row_id == y_label_row)
             expression(bold(atop("Biovolume", (mm^3~m^{-3}))))) +
      series_theme
    plot + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  })

  total_plot <- filter(total_biovolume, zone == zone_id) |>
    mutate(strip_label = "Total phytoplankton biovolume") |>
    ggplot(aes(date, biovolume_sum_mm3_m3)) +
    fire_band +
    geom_line(colour = "#333333", linewidth = 0.52, na.rm = TRUE) +
    facet_wrap(~strip_label) +
    year_axis +
    scale_y_continuous(
      limits = c(0, max(total_biovolume$biovolume_sum_mm3_m3, na.rm = TRUE)),
      breaks = scales::breaks_pretty(n = 3), labels = scientific_axis_labels,
      expand = expansion(mult = c(0.04, 0.08))
    ) +
    labs(tag = letters[2L * n_rows + match(zone_id, zones)], x = NULL, y = NULL) +
    series_theme +
    theme(strip.text = element_text(face = "plain"))

  c(list(heading), plots, rep(list(patchwork::plot_spacer()), n_rows - length(plots)),
    list(total_plot))
}

figure <- patchwork::wrap_plots(c(make_column(zones[1]), make_column(zones[2])),
                               ncol = 2, byrow = FALSE,
                               heights = c(0.23, rep(1, n_rows), 1.5))
ggsave(paste0(stem, ".png"), figure, width = 17.8, height = 1.95 * n_rows + 4.3,
       units = "cm", dpi = 600, device = ragg::agg_png, bg = "white")

responders |>
  mutate(
    source = source_path, record_start = display_dates[1], record_end = display_dates[2],
    response_start = fire_end + 1, response_end = response_end,
    minimum_sampled_depths = 3L,
    units = "mm3/m3 summed across sampled depths",
    statistical_correction = "None; descriptive peak timing screen"
  ) |>
  write_csv(paste0(stem, "_data.csv"), na = "")

total_biovolume |>
  mutate(source = source_path, units = "mm3/m3 summed across taxa and sampled depths") |>
  write_csv(paste0(stem, "_total_biovolume.csv"), na = "")

writeLines(enc2utf8(paste(
  "Figure Sx. Phytoplankton biovolume at the Lake Tahoe Index Station, 2019\u20132025.",
  "Panels a\u2013l show the six genera with the highest qualifying peaks in the upper",
  "(5\u201340 m, left) and lower (60\u201390 m, right) water column.",
  "To qualify, a genus had to reach its 2019\u20132025 maximum between 22 October 2021 and",
  "21 April 2022 and at least double its positive pre-fire maximum. All dates tied for",
  "the record maximum had to fall within that window.",
  "Biovolume (mm\u00b3 m\u207b\u00b3) was summed across sampled depths at visits with at least three",
  "depths per zone. Diamonds mark the earliest qualifying peak, and dashed lines mark the",
  "pre-fire maximum from January 2019 through 13 August 2021.",
  "Shading denotes the Caldor Fire period (14 August\u201321 October 2021).",
  "Panels m and n show total phytoplankton biovolume summed across taxa and sampled",
  "depths in the upper and lower zones, respectively, on a shared scale."
)), paste0(stem, "_caption.txt"), useBytes = TRUE)
print(select(responders, subplot, zone, genus_label, peak_date, peak_to_prefire_max,
             peak_biovolume_mm3_m3, prefire_max_biovolume_mm3_m3), n = Inf)
