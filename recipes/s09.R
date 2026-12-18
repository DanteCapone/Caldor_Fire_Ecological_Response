# Revised manuscript figures S7 and S9. Run from the project root.
suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
})

final_dir <- file.path("figures", "supplemental_final", "numbered")
source_path <- file.path("data", "lake_environmental_data", "phytoplankton",
                         "caldor_fire_phytoplankton_LTP_2005_2025_selected_depths.csv")
dir.create(final_dir, recursive = TRUE, showWarnings = FALSE)
figure_theme <- theme_bw(base_size = 9, base_family = "Times New Roman") +
  theme(panel.grid.minor = element_blank(), axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black", face = "bold"),
        strip.text = element_text(face = "bold"), legend.position = "bottom")

# Use the same monthly means (over reported taxon records at each depth)
# as the source profiles. This retains the September 2021 surface sample.
# Pool all seasons within the two requested pre-fire reference years.
# Only the biovolume overlay uses the earlier comparison visits.
fire_start <- as.Date("2021-08-14")
fire_end <- as.Date("2021-10-21")
early_start <- as.Date("2011-01-01")
early_end <- as.Date("2012-12-31")
recent_start <- as.Date("2019-01-01")
display_end <- as.Date("2025-12-31")
reference_years <- c(2019L, 2020L)
zone_names <- c("0-40 m", "60-105 m")
counts <- read_csv(source_path, show_col_types = FALSE) |>
  filter(station_id == "LTP", !is.na(taxon), taxon != "",
         between(date, early_start, early_end) | between(date, recent_start, display_end)) |>
  mutate(zone = case_when(between(depth_num, 5, 40) ~ zone_names[1],
                          between(depth_num, 60, 105) ~ zone_names[2])) |>
  filter(!is.na(zone))

community <- map_dfr(zone_names, function(zone_id) {
  wide <- counts |>
    filter(zone == zone_id, date >= recent_start) |>
    summarise(count = sum(abundance, na.rm = TRUE), .by = c(date, taxon)) |>
    pivot_wider(names_from = taxon, values_from = count, values_fill = 0) |>
    arrange(date)
  mat <- as.matrix(select(wide, -date))
  keep <- rowSums(mat) > 0
  dates <- wide$date[keep]
  hell <- vegan::decostand(mat[keep, , drop = FALSE], method = "hellinger")
  reference <- year(dates) %in% reference_years
  n_ref <- sum(reference)
  stopifnot(n_ref >= 2L)
  centroid <- colMeans(hell[reference, , drop = FALSE])
  distance <- apply(hell, 1, function(x) as.numeric(vegan::vegdist(rbind(x, centroid), "bray")))
  center <- mean(distance[reference])
  half_width <- qt(0.975, n_ref - 1) * sd(distance[reference]) * sqrt(1 + 1 / n_ref)
  tibble(zone = zone_id, date = dates, bray_curtis = distance, reference_mean = center,
         reference_lo = max(0, center - half_width), reference_hi = center + half_width,
         n_reference_visits = n_ref, reference_first_date = min(dates[reference]),
         reference_last_date = max(dates[reference]))
})

# A sampled visit without a Leptolyngbya record contributes zero. An unknown
# concentration in a reported record makes the visit sum unknown.
lepto <- counts |>
  summarise(n_sampled_depths = n_distinct(depth_num),
            n_taxon_records = sum(taxon == "Leptolyngbya spp."),
            biovolume_sum_mm3_m3 = sum(biovolume[taxon == "Leptolyngbya spp."]),
            .by = c(zone, date))
marker_path <- file.path("figures", "supplemental", "resistance_and_resilience",
                         "pathway_resistance_resilience_markers.csv")
markers <- read_csv(marker_path, show_col_types = FALSE) |>
  filter(Variable %in% paste0("Community composition (Bray-Curtis; ", zone_names, ")")) |>
  transmute(zone = str_match(Variable, "; (.*)\\)")[, 2], recovery_date)
s9_data <- lepto |>
  left_join(community, by = c("zone", "date"), relationship = "one-to-one") |>
  left_join(markers, by = "zone", relationship = "many-to-one") |>
  mutate(period = if_else(date <= early_end, "2011-2012", "2019-2025"),
         in_reference = year(date) %in% reference_years & !is.na(bray_curtis),
         recovery_date = if_else(date >= recent_start, recovery_date, as.Date(NA))) |>
  arrange(zone, date)
stopifnot(sum(!is.na(s9_data$bray_curtis)) == nrow(community),
          all(is.na(s9_data$bray_curtis[s9_data$date <= early_end])),
          setequal(markers$zone, zone_names), !anyNA(markers$recovery_date))

# Retain elapsed days within each window and reserve a small blank interval
# for the six omitted years. Neither series is drawn through that interval.
gap_width_days <- 330
early_width <- as.numeric(early_end + 1L - early_start)
timeline_day <- function(dates) {
  ifelse(dates <= early_end, as.numeric(dates - early_start),
         early_width + gap_width_days + as.numeric(dates - recent_start))
}
tick_years <- c(2011:2012, 2019:2025)
year_ticks <- timeline_day(make_date(tick_years, 1, 1))
gap_tick <- early_width + gap_width_days / 2

# Share a logarithmic right axis across the two stratum-specific Bray-Curtis axes.
bio_values <- s9_data$biovolume_sum_mm3_m3
bio_range <- range(bio_values[is.finite(bio_values) & bio_values > 0])
bio_log_limits <- c(floor(log10(bio_range[1])), ceiling(log10(bio_range[2])))
bio_ticks <- 10^seq(bio_log_limits[1], bio_log_limits[2], by = 1)
stratum_labels <- setNames(c("(a)  Upper water column (5\u201340 m)",
                             "(b)  Lower water column (60\u201390 m)"), zone_names)

s9_panels <- map(zone_names, function(zone_id) {
  visits <- filter(s9_data, zone == zone_id)
  recent <- filter(visits, !is.na(bray_curtis))
  bc_span <- range(recent$bray_curtis, recent$reference_lo, recent$reference_hi)
  bc_limits <- c(floor(bc_span[1] * 20), ceiling(bc_span[2] * 20)) / 20
  bio_factor <- diff(bc_limits) / diff(bio_log_limits)
  bio <- visits |>
    mutate(positive = is.finite(biovolume_sum_mm3_m3) & biovolume_sum_mm3_m3 > 0,
           segment = cumsum(!positive), .by = period) |>
    filter(positive) |>
    mutate(height = bc_limits[1] + (log10(biovolume_sum_mm3_m3) - bio_log_limits[1]) * bio_factor) |>
    mutate(isolated = n() == 1L, .by = c(period, segment))
  ggplot(visits, aes(x = timeline_day(date))) +
    geom_ribbon(data = recent, aes(ymin = reference_lo, ymax = reference_hi), fill = "grey88") +
    geom_line(data = recent, aes(y = reference_mean), colour = "grey55", linewidth = 0.3) +
    annotate("rect", xmin = timeline_day(fire_start), xmax = timeline_day(fire_end),
             ymin = -Inf, ymax = Inf, fill = "#D55E00", alpha = 0.13) +
    geom_vline(xintercept = timeline_day(fire_start), colour = "#AA4721", linetype = "dashed", linewidth = 0.35) +
    geom_vline(xintercept = timeline_day(unique(recent$recovery_date)), linetype = "dashed", linewidth = 0.35) +
    geom_ribbon(data = filter(bio, !isolated),
                aes(ymin = bc_limits[1], ymax = height, group = interaction(period, segment)),
                fill = "#C9E8BA", alpha = 0.55) +
    geom_line(data = filter(bio, !isolated), aes(y = height, group = interaction(period, segment)),
              colour = "#007758", linewidth = 0.58, alpha = 0.8) +
    geom_segment(data = filter(bio, isolated),
                 aes(x = timeline_day(date) - 5, xend = timeline_day(date) + 5, y = height, yend = height),
                 colour = "#007758", linewidth = 0.58, alpha = 0.8) +
    geom_line(data = recent, aes(y = bray_curtis), colour = "#285980", linewidth = 0.58) +
    facet_wrap(~zone, labeller = as_labeller(stratum_labels)) +
    scale_x_continuous(limits = timeline_day(c(early_start, display_end)),
                       breaks = append(year_ticks, gap_tick, after = 2),
                       labels = append(as.character(tick_years), "\u2026", after = 2),
                       expand = expansion(mult = c(0.015, 0.005))) +
    scale_y_continuous(limits = bc_limits, breaks = scales::breaks_pretty(n = 5),
      expand = expansion(mult = c(0.025, 0.025)),
      sec.axis = sec_axis(~ 10^((. - bc_limits[1]) / bio_factor + bio_log_limits[1]),
                          breaks = bio_ticks, labels = scales::label_log(),
                          name = expression(bold(bolditalic(Leptolyngbya)~biovolume~sum~(mm^3~m^{-3}))))) +
    labs(x = NULL, y = "Bray-Curtis dissimilarity to pre-fire centroid") +
    figure_theme + theme(axis.title.y.left = element_text(colour = "#285980"),
                         axis.text.y.left = element_text(colour = "#285980"),
                         axis.text.y.right = element_text(colour = "#007758"),
                         axis.title.y.right = element_text(colour = "#007758"))
})
s9 <- patchwork::wrap_plots(s9_panels, ncol = 1, axes = "collect_x", axis_titles = "collect")
ggsave(file.path(final_dir, "fig_s9.png"), s9, width = 12.7, height = 13.5, units = "cm",
       dpi = 1200, device = ragg::agg_png, bg = "white")
write_csv(s9_data |> mutate(source_file = source_path, recovery_source = marker_path,
                            reference_years = "2019;2020",
                            abundance_transform = "Hellinger"),
          file.path(final_dir, "fig_s9_data.csv"), na = "")
writeLines(paste(
  "Figure S9. Phytoplankton community departure and Leptolyngbya biovolume at the Lake Tahoe Index Station.",
  "In the upper (a, 5-40 m) and lower (b, 60-90 m) water column, green lines connect observed visit sums of Leptolyngbya biovolume",
  "across sampled depths (right axis, cubic millimeters per cubic meter). Light green fill extends from the curve",
  "to the bottom of the log scale. Zero and missing values interrupt the curve, and short green marks show",
  "isolated positive visits. The time axis shows 2011-2012 and",
  "2019-2025, with an ellipsis marking the omitted years.",
  "In 2019-2025, the blue line shows abundance-based Bray-Curtis dissimilarity (left axis). Taxon abundances were",
  "summed across sampled depths and Hellinger-transformed for each visit. The centroid is the mean transformed",
  "composition of the 2019 and 2020 visits in each stratum. The gray line and band give the mean reference distance",
  "and its 95% t prediction interval. Both right axes use the same base-10 logarithmic scale for biovolume.",
  "Orange shading marks the Caldor Fire (14 August to 21 October 2021).",
  "Black dashed lines mark the community return estimated separately in the seasonal pathway analysis."
), file.path(final_dir, "fig_s9_caption.txt"))
