# Identical horizontal scales align the physical and biological dates.
right_column <- (plot_physical / plot_inventory / plot_rates) +
  plot_layout(heights = c(0.9, 1, 1.08))
figure_5_final_v2 <- (p_recovery | right_column) +
  plot_layout(widths = c(1.05, 1))

png_path <- file.path(OUT_DIR, "figure_5_final_v2.png")
ggsave(png_path, figure_5_final_v2, width = 24, height = 14.6, units = "cm",
       dpi = 600, device = ragg::agg_png, bg = "white")
dir.create("figures_v2", showWarnings = FALSE)
stopifnot(file.copy(png_path, "figures_v2/figure_5_final_v2.png", overwrite = TRUE))

caption <- c(
  "Figure 5. Ecosystem recovery and winter changes in Leptolyngbya abundance at Lake Tahoe following the 2021 Caldor Fire.",
  "(a) Time from ignition to the first observed return to the historical reference range for affected variables. Upward and downward triangles mark returns from negative and positive anomalies, respectively. Horizontal segments span recovery estimates under criteria requiring one, two, or three consecutive observations within the reference range. For net surface heat flux, observations are complete Monday-Sunday weeks compared with the range of matching historical weekly means. The primary return is the first of two consecutive in-range weeks after the largest absolute weekly anomaly. Week dates represent Thursday midpoints. The red dashed line marks the end of the active fire period.",
  "(b) Sahoo upper water column stability index for 1-100 m (purple, left axis) and density-threshold mixed-layer depth (MLD, orange, right axis) on observed visit dates at the Lake Tahoe Index Station (LTP). Stability circles show conductivity CTD estimates and squares show LISST temperature-only estimates. Upward triangles show resolved MLD. Downward triangles and diamonds show MLD lower bounds from conductivity CTD and LISST profiles, respectively. Lines connect observations as visual guides. The dark orange dashed line marks the 90 m biological sampling boundary. The 3 March 2022 stability estimate is shown, and its 132 m MLD lower bound is omitted.",
  "(c) Depth-integrated Leptolyngbya abundance at 15 LTP visits from April 2021 to June 2022, shown for the sampled 5-40 m and 60-90 m zones on a log10 scale. The observed zero is marked with a 0 at the plot baseline.",
  "(d) Mean daily net change in Leptolyngbya inventory between consecutive visits for the 5-40 m (light blue) and 60-90 m (dark blue) zones. Lines connect interval rates at the dates of the ending visits. The final segment connects to the rate for 1 June-1 July 2022 and is shown through 30 June. Gray reference lines connect calendar-month means at midmonth for 5-40 m (solid) and 60-90 m (dashed). For the reference, signed rates from intervals of 7-90 days ending in 2022-2025 were averaged within each year and ending calendar month, then averaged across available years. Rates above and below zero indicate net accumulation and net loss, respectively.",
  sprintf(
    "In panels b-d, the dark gray and black dashed lines mark the first observed net loss after ignition in the 5-40 m (%s) and 60-90 m (%s) zones, respectively. Each date is the endpoint of the first sampling interval with a negative inventory change. Red shading marks the active fire period (14 August-21 October 2021).",
    format(first_loss$date[first_loss$depth_zone == "5-40 m"], "%d %B %Y"),
    format(first_loss$date[first_loss$depth_zone == "60-90 m"], "%d %B %Y")
  )
)
writeLines(caption, file.path(OUT_DIR, "figure_5_final_v2_caption.txt"))

# Manuscript-ready descriptive results are derived from the same plotted data.
results <- c(
  "Net surface heat flux at the Coast Guard station (panel a)",
  sprintf("The largest absolute weekly anomaly among observed weeks starting after ignition was %+.1f W m^-2 for the week centered on %s. The two-week return date was %s, with confirmation on %s (%.1f months from ignition to return, rounded to the nearest half month).",
          heat_flux_recovery$peak_anomaly_w_m2, heat_flux_recovery$peak_date,
          heat_flux_recovery$recovery_date, heat_flux_recovery$confirmation_date,
          heat_flux_recovery$selected_recovery_months),
  "",
  "Maximum sampled Leptolyngbya concentration at LTP (April 2021-June 2022)",
  sprintf(
    "The peak discrete sample was %s filaments L^-1 at %g m on %s (sample %s). Leptolyngbya accounted for %.1f%% of total phytoplankton biovolume in that sample.",
    format(peak_concentration$filaments_l, big.mark = ",", scientific = FALSE, trim = TRUE),
    peak_concentration$depth_num, format(peak_concentration$date, "%d %B %Y"),
    peak_concentration$sample_id, peak_concentration$biovolume_percent
  ),
  "The peak is the maximum observed sum of genus-level filament counts per liter within a single sample. No depth averaging or interpolation was applied. The result is descriptive.",
  "",
  "Observed Leptolyngbya loss timing (Figure 5 final v2)",
  vapply(seq_len(nrow(first_loss)), function(i) sprintf(
    "In the %s zone, the first post-ignition net inventory loss was detected on %s. Inventory decreased from %.2f to %.2f billion filaments m^-2 between %s and %s (%.1f%% over %d days; signed net change %.3f billion filaments m^-2 day^-1).",
    first_loss$depth_zone[i], format(first_loss$date[i], "%d %B %Y"),
    first_loss$start_inventory_filaments_m2[i] / 1e9,
    first_loss$inventory_filaments_m2[i] / 1e9,
    format(first_loss$start_date[i], "%d %B %Y"), format(first_loss$date[i], "%d %B %Y"),
    first_loss$loss_percent[i], first_loss$elapsed_days[i],
    first_loss$rate_filaments_m2_day[i] / 1e9), character(1)),
  "First net loss means the earliest negative adjacent-visit difference with an endpoint on or after 14 August 2021, independently by zone. The onset is known only to lie within the sampling interval. These are descriptive observed changes; no GAM, hypothesis test or statistical correction is used.",
  sprintf(
    "Final panel-d interval: %s, %s to %s (%d days), signed net rate %+.0f filaments m^-2 day^-1.",
    june_july_rates$depth_zone, june_july_rates$june_date, june_july_rates$july_date,
    as.integer(june_july_rates$elapsed_days), june_july_rates$rate_filaments_m2_day
  ),
  "The lower-zone inventory subsequently increased again in February 2022. The first-loss date therefore does not establish the beginning of a sustained decline.",
  "The upper-zone loss interval overlaps the observed 90 m MLD crossing between 10 and 17 December 2021. Temporal coincidence does not distinguish vertical redistribution, export, mortality or other processes.",
  sprintf("Panel b shows %d observed stability estimates (%.1f to %.1f kg m^-2) and %d MLD observations, including %d lower bounds.",
          nrow(stability_display), min(stability_display$upper_water_si_kg_m2),
          max(stability_display$upper_water_si_kg_m2),
          nrow(mld_display), sum(mld_display$mld_censored_below_profile)),
  "The winter MLD audit records the omitted 3 March 2022 LISST MLD lower bound of 132 m. The same-date stability estimate is plotted."
)
writeLines(results, file.path(OUT_DIR, "figure_5_final_v2_results.txt"))

# Record the sources for the plotted data and the concentration check.
provenance <- tibble(input = names(input_files), path = unname(input_files),
                     md5 = unname(tools::md5sum(input_files)))
write_csv(provenance, file.path(OUT_DIR, "figure_5_final_v2_provenance.csv"))
message("Saved ", png_path)
