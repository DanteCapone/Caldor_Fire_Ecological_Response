# Apply the depth comparison's episode rule to signed biovolume rates.
display_years <- c(2011L, 2012L, 2019:2025)
manuscript_years <- c(2011:2013, 2019:2025)
year_palette <- c(year_palette, "2012" = "#B34E31")
light_rgb <- (grDevices::col2rgb(year_palette) + 255) / 2
isolated_colors <- setNames(
  grDevices::rgb(light_rgb[1, ], light_rgb[2, ], light_rgb[3, ], maxColorValue = 255),
  paste0(names(year_palette), "_isolated")
)
month_labels <- if_else(seq_len(12) %% 2L == 1L, month.abb, "")
other_color <- "#717983"
biovolume_profiles <- select(profiles, zone, date, biovolume_mm3_m2)
biovolume_rates <- intervals |>
  transmute(zone, start, end, days, year, end_month = floor_date(end, "month"),
            unit = "biovolume", biovolume_change_mm3_m2_day) |>
  left_join(rename(biovolume_profiles, start = date, start_biovolume_mm3_m2 = biovolume_mm3_m2),
            by = c("zone", "start"), relationship = "one-to-one") |>
  left_join(rename(biovolume_profiles, end = date, end_biovolume_mm3_m2 = biovolume_mm3_m2),
            by = c("zone", "end"), relationship = "one-to-one")
biovolume_runs <- find_positive_runs(biovolume_rates, biovolume_change_mm3_m2_day)
calendar_biology <- biovolume_rates |>
  left_join(transmute(biovolume_runs, zone, end, sustained_episode_id = run),
            by = c("zone", "end"), relationship = "one-to-one") |>
  filter(year %in% manuscript_years) |>
  mutate(
    sustained = if_else(is.finite(biovolume_change_mm3_m2_day), !is.na(sustained_episode_id), NA),
    state = case_when(
      is.na(sustained) ~ "Missing observation",
      sustained ~ "Sustained accumulation",
      biovolume_change_mm3_m2_day > 0 ~ "Isolated increase",
      biovolume_change_mm3_m2_day < 0 ~ "Decline",
      start_biovolume_mm3_m2 == 0 & end_biovolume_mm3_m2 == 0 ~ "Absent",
      TRUE ~ "No change"
    )
  )
integrated <- filter(calendar_biology, zone == "Integrated", year %in% display_years)

# Allocate elapsed episode days to the calendar years they fall in. Any
# bridged gap lies within the episode span defined by its sampling endpoints.
year_bounds <- tibble(year = display_years,
                      year_start = make_date(year, 1, 1),
                      year_end = make_date(year, 12, 31))
episode_durations <- biovolume_runs |>
  group_by(zone, run) |>
  summarise(first_day = min(start) + 1, last_day = max(end), .groups = "drop") |>
  inner_join(year_bounds, by = join_by(first_day <= year_end, last_day >= year_start),
             relationship = "many-to-many") |>
  group_by(zone, year) |>
  summarise(episodes = n(),
            sustained_days = sum(as.integer(pmin(last_day, year_end) - pmax(first_day, year_start)) + 1L),
            .groups = "drop") |>
  complete(zone = zones$zone, year = display_years, fill = list(episodes = 0L, sustained_days = 0L)) |>
  mutate(rounded_months = as.integer(round(sustained_days / (365.25 / 12)))) |>
  arrange(year, match(zone, zones$zone))
save_table(episode_durations, "sustained_accumulation_duration_by_year")

# One exposure per interval. Any censored cast makes the deepest depth a
# lower bound. It identifies a bin only when mixing is established below 90 m.
sampling_boundary_m <- zones$bottom[zones$zone == "Integrated"]
mld_bins <- c("0\u201320", "20\u201390", ">90")
cast_depths <- ltp_casts |>
  transmute(cast_date = date, censored = mld_censored_below_profile,
            depth_m = if_else(censored, mixed_layer_depth_lower_bound_m, mixed_layer_depth_m)) |>
  filter(is.finite(depth_m), depth_m >= 0)
interval_mld <- integrated |>
  select(start, end) |>
  inner_join(cast_depths, by = join_by(start < cast_date, end >= cast_date),
             relationship = "one-to-many") |>
  group_by(end) |>
  summarise(usable_mld_casts = n(), deepest_observed_mld_m = max(depth_m),
            mld_is_lower_bound = any(censored), .groups = "drop")
integrated <- integrated |>
  left_join(interval_mld, by = "end", relationship = "one-to-one") |>
  mutate(
    usable_mld_casts = coalesce(usable_mld_casts, 0L),
    mld_bin_m = cut(deepest_observed_mld_m, c(0, 20, sampling_boundary_m, Inf),
                    labels = mld_bins, include.lowest = TRUE),
    mld_bin_m = if_else(mld_is_lower_bound & deepest_observed_mld_m <= sampling_boundary_m,
                        NA, mld_bin_m),
    eligible = !is.na(sustained) & !is.na(mld_bin_m),
    eligible_panel_c = eligible & coalesce(start_biovolume_mm3_m2 > 0, FALSE)
  ) |>
  select(-unit)
save_table(integrated, "integrated_accumulation_mld_intervals")

eligible_intervals <- filter(integrated, eligible)
frequency_intervals <- filter(integrated, eligible_panel_c)
mld_summary <- frequency_intervals |>
  group_by(mld_bin_m, .drop = FALSE) |>
  summarise(eligible_intervals = n(), sustained_intervals = sum(sustained),
            proportion_sustained = if_else(eligible_intervals > 0,
                                           sustained_intervals / eligible_intervals, NA_real_),
            .groups = "drop")
save_table(mld_summary, "integrated_accumulation_mld_bins")

# Year segments contribute to the pooled frequency in each bin.
mld_by_year <- frequency_intervals |>
  filter(sustained) |>
  count(mld_bin_m, year, name = "sustained_intervals") |>
  left_join(select(mld_summary, mld_bin_m, pooled_eligible_intervals = eligible_intervals),
            by = "mld_bin_m", relationship = "many-to-one") |>
  mutate(contribution_to_frequency = sustained_intervals / pooled_eligible_intervals)
save_table(mld_by_year, "integrated_accumulation_mld_bins_by_year")
