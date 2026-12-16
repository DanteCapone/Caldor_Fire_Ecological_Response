# Build the fixed-depth Leptolyngbya transition record and exposure audit.
# Biological inventories never follow MLD. Smoke is assigned only when both
# NOAA HMS coverage and non-interpolated PM2.5 observations are available.

source("scripts/leptolyngbya_smoke_amplification/_common.R")

PROFILE_FILE <- lsa_require(file.path(
  "data", "processed", "phytoplankton_lepto_samples.csv"
))
CURATED_FILE <- lsa_require(file.path(
  "data", "lake_environmental_data", "phytoplankton",
  "caldor_fire_phytoplankton_LTP_2005_2025_selected_depths.csv"
))
HMS_FILE <- lsa_require(file.path(
  "data", "processed", "tahoe_hms_smoke_daily.csv"
))
PM_FILE <- lsa_require(file.path(
  "data", "processed", "tahoe_pm25_compiled.csv"
))
PHYSICAL_FILE <- lsa_require(file.path(
  "data", "processed", "ctd",
  "ctd_sahoo_upper100_stability_teos10_2005_2025.csv"
))
MLD_FILE <- lsa_require(file.path(
  "data", "processed", "ctd",
  "ltp_mixed_layer_depth_density_casts_2005_2025.csv"
))

CORE_DEPTHS_M <- c(5, 20, 40, 60, 75, 90)
UPPER_DEPTHS_M <- c(5, 20, 40)
DEEP_DEPTHS_M <- c(60, 75, 90)

observations <- read_csv(PROFILE_FILE, show_col_types = FALSE) %>%
  transmute(
    date = as.Date(date), station_id = as.character(station_id),
    depth_m = as.numeric(depth_num),
    reported_abundance_units_l = as.numeric(abundance),
    biovolume_mm3_m3 = as.numeric(biovolume),
    analytical_zero = as.logical(analytical_zero),
    low_effort_sample = as.logical(low_effort_sample),
    taxon_evaluated = as.logical(taxon_evaluated)
  ) %>%
  filter(
    station_id == "LTP", date >= LSA_START, date <= LSA_END,
    depth_m %in% CORE_DEPTHS_M
  )

curated_positive <- read_csv(CURATED_FILE, show_col_types = FALSE) %>%
  transmute(
    station_id = as.character(station_id), date = as.Date(date),
    depth_m = as.numeric(depth_num), taxon = as.character(taxon),
    reported_abundance_units_l = as.numeric(abundance),
    biovolume_mm3_m3 = as.numeric(biovolume),
    counting_unit = str_to_lower(str_squish(as.character(counting_unit)))
  ) %>%
  filter(
    station_id == "LTP",
    str_detect(taxon, regex("^Leptolyngbya", ignore_case = TRUE)),
    is.finite(reported_abundance_units_l),
    reported_abundance_units_l > 0
  )

unit_audit <- curated_positive %>%
  group_by(year = year(date), counting_unit) %>%
  summarise(
    positive_rows_n = n(), positive_profiles_n = n_distinct(date),
    first_date = min(date), last_date = max(date),
    sampled_depths_m = paste(sort(unique(depth_m)), collapse = ";"),
    .groups = "drop"
  )
lsa_write_csv(unit_audit, "counting_unit_audit.csv")

profile_unit_status <- curated_positive %>%
  group_by(date) %>%
  summarise(
    positive_counting_units = paste(sort(unique(counting_unit)), collapse = ";"),
    positive_counting_units_n = n_distinct(counting_unit),
    .groups = "drop"
  )

profiles_all <- observations %>%
  group_by(date) %>%
  group_modify(~ {
    sample <- .x %>% arrange(depth_m)
    present_depths <- sort(unique(sample$depth_m))
    missing_depths <- setdiff(CORE_DEPTHS_M, present_depths)
    complete <- all(CORE_DEPTHS_M %in% present_depths) &&
      all(is.finite(sample$biovolume_mm3_m3)) &&
      !any(sample$low_effort_sample)
    partial_recoverable <- !complete &&
      all(c(min(CORE_DEPTHS_M), max(CORE_DEPTHS_M)) %in% present_depths) &&
      length(present_depths) >= length(CORE_DEPTHS_M) - 1L &&
      all(is.finite(sample$biovolume_mm3_m3)) &&
      !any(sample$low_effort_sample)
    observed_depth_integral <- if (complete || partial_recoverable) {
      lsa_trapezoid(sample$depth_m, sample$biovolume_mm3_m3)
    } else NA_real_
    tibble(
      station_id = "LTP",
      sampled_depths_m = paste(present_depths, collapse = ";"),
      sampled_depths_n = length(present_depths),
      missing_core_depths_m = if (length(missing_depths)) {
        paste(missing_depths, collapse = ";")
      } else NA_character_,
      complete_primary_profile = complete,
      partial_profile_recoverable = partial_recoverable,
      any_low_effort_sample = any(sample$low_effort_sample),
      all_depths_taxon_evaluated = all(sample$taxon_evaluated),
      all_depths_analytical_zero = all(sample$analytical_zero),
      detected_any_depth = any(sample$biovolume_mm3_m3 > 0),
      primary_biovolume_mm3_m2 = if (complete) {
        observed_depth_integral
      } else NA_real_,
      maximal_biovolume_mm3_m2 = observed_depth_integral,
      upper_5_40_biovolume_mm3_m2 = if (all(UPPER_DEPTHS_M %in% present_depths)) {
        upper <- sample %>% filter(depth_m %in% UPPER_DEPTHS_M)
        lsa_trapezoid(upper$depth_m, upper$biovolume_mm3_m3)
      } else NA_real_,
      deep_60_90_biovolume_mm3_m2 = if (all(DEEP_DEPTHS_M %in% present_depths)) {
        deep <- sample %>% filter(depth_m %in% DEEP_DEPTHS_M)
        lsa_trapezoid(deep$depth_m, deep$biovolume_mm3_m3)
      } else NA_real_
    )
  }) %>%
  ungroup() %>%
  left_join(profile_unit_status, by = "date") %>%
  mutate(
    year = year(date), calendar_month = month(date),
    maximal_profile_usable = complete_primary_profile |
      partial_profile_recoverable,
    maximal_profile_source = case_when(
      complete_primary_profile ~ "complete_six_depth_observed_profile",
      partial_profile_recoverable ~ paste0(
        "five_depth_observed_profile_internal_gap_",
        missing_core_depths_m, "m"
      ),
      TRUE ~ "unusable_observed_profile"
    ),
    profile_counting_unit = case_when(
      !complete_primary_profile ~ "incomplete_profile",
      primary_biovolume_mm3_m2 == 0 ~ "zero_no_reported_unit",
      positive_counting_units_n == 1L ~ positive_counting_units,
      positive_counting_units_n > 1L ~ "mixed_incompatible_units",
      TRUE ~ "positive_unit_unknown"
    ),
    historical_period = case_when(
      date < LSA_FIRE_START ~ "pre_Caldor",
      date <= LSA_FIRE_END ~ "Caldor_fire_window",
      TRUE ~ "post_Caldor"
    )
  )
lsa_write_csv(profiles_all, "leptolyngbya_fixed_depth_profiles_2005_2025.csv")

daily_smoke <- full_join(
  read_csv(HMS_FILE, show_col_types = FALSE) %>%
    transmute(
      date = as.Date(date), hms_file_available = as.logical(file_avail),
      hms_smoke_over_lake = as.logical(smoke_day)
    ),
  read_csv(PM_FILE, show_col_types = FALSE) %>%
    transmute(
      date = as.Date(date), pm25_ug_m3 = as.numeric(PM25),
      pm25_source = as.character(Source),
      pm25_interpolated = as.logical(interpolated)
    ),
  by = "date"
) %>%
  arrange(date) %>%
  mutate(
    pm25_observed_noninterpolated = !is.na(pm25_ug_m3) &
      pm25_interpolated %in% FALSE,
    joint_observed = hms_file_available %in% TRUE &
      pm25_observed_noninterpolated,
    wildfire_smoke_day = joint_observed & hms_smoke_over_lake %in% TRUE &
      pm25_ug_m3 >= 9.1,
    wildfire_smoke_burden_ug_m3 = if_else(
      wildfire_smoke_day, pm25_ug_m3, 0, missing = NA_real_
    ),
    wildfire_medium_day = wildfire_smoke_day & pm25_ug_m3 >= 35.5,
    # If HMS definitively reports no smoke over the lake, wildfire-qualified
    # exposure is zero even when PM2.5 is absent. PM2.5 is required only on
    # HMS-smoke days. This recovers information logically; it does not impute PM.
    wildfire_classifiable = hms_file_available %in% TRUE &
      (hms_smoke_over_lake %in% FALSE | pm25_observed_noninterpolated),
    wildfire_smoke_day_classifiable = coalesce(
      wildfire_classifiable & hms_smoke_over_lake %in% TRUE &
        pm25_ug_m3 >= 9.1,
      FALSE
    ),
    wildfire_smoke_burden_classifiable_ug_m3 = case_when(
      !wildfire_classifiable ~ NA_real_,
      wildfire_smoke_day_classifiable ~ pm25_ug_m3,
      TRUE ~ 0
    )
  ) %>%
  filter(date >= LSA_START - days(LSA_MAX_INTERVAL_DAYS), date <= LSA_END)
lsa_write_csv(daily_smoke, "daily_smoke_observation_support.csv")

summarise_smoke_window <- function(start_date, end_date, prefix) {
  number_days <- as.integer(end_date - start_date) + 1L
  window <- daily_smoke %>% filter(date >= start_date, date <= end_date)
  observed_days <- sum(window$joint_observed, na.rm = TRUE)
  smoke_days <- sum(window$wildfire_smoke_day & window$joint_observed, na.rm = TRUE)
  cumulative_burden <- sum(
    window$wildfire_smoke_burden_ug_m3[window$joint_observed], na.rm = TRUE
  )
  first_smoke <- window %>%
    filter(joint_observed, wildfire_smoke_day) %>%
    summarise(value = if (n()) min(date) else as.Date(NA)) %>%
    pull(value)
  classifiable_days <- sum(window$wildfire_classifiable, na.rm = TRUE)
  classifiable_smoke_days <- sum(
    window$wildfire_smoke_day_classifiable, na.rm = TRUE
  )
  classifiable_cumulative_burden <- sum(
    window$wildfire_smoke_burden_classifiable_ug_m3[
      window$wildfire_classifiable
    ],
    na.rm = TRUE
  )
  classifiable_first_smoke <- window %>%
    filter(wildfire_classifiable, wildfire_smoke_day_classifiable) %>%
    summarise(value = if (n()) min(date) else as.Date(NA)) %>%
    pull(value)
  tibble(
    !!paste0(prefix, "_window_start") := start_date,
    !!paste0(prefix, "_window_end") := end_date,
    !!paste0(prefix, "_calendar_days") := number_days,
    !!paste0(prefix, "_joint_observed_days") := observed_days,
    !!paste0(prefix, "_coverage_fraction") := observed_days / number_days,
    !!paste0(prefix, "_smoke_days") := smoke_days,
    !!paste0(prefix, "_smoke_day_rate_per_30d") := if_else(
      observed_days > 0, smoke_days / observed_days * 30, NA_real_
    ),
    !!paste0(prefix, "_cumulative_burden_ug_m3_days") := if_else(
      observed_days > 0, cumulative_burden, NA_real_
    ),
    !!paste0(prefix, "_mean_burden_per_observed_day") := if_else(
      observed_days > 0, cumulative_burden / observed_days, NA_real_
    ),
    !!paste0(prefix, "_first_smoke_date") := first_smoke,
    !!paste0(prefix, "_classifiable_days") := classifiable_days,
    !!paste0(prefix, "_classifiable_coverage_fraction") :=
      classifiable_days / number_days,
    !!paste0(prefix, "_classifiable_smoke_days") :=
      classifiable_smoke_days,
    !!paste0(prefix, "_classifiable_smoke_day_rate_per_30d") := if_else(
      classifiable_days > 0,
      classifiable_smoke_days / classifiable_days * 30,
      NA_real_
    ),
    !!paste0(prefix, "_classifiable_cumulative_burden_ug_m3_days") :=
      if_else(
        classifiable_days > 0, classifiable_cumulative_burden, NA_real_
      ),
    !!paste0(prefix, "_classifiable_mean_burden_per_day") := if_else(
      classifiable_days > 0,
      classifiable_cumulative_burden / classifiable_days,
      NA_real_
    ),
    !!paste0(prefix, "_classifiable_first_smoke_date") :=
      classifiable_first_smoke
  )
}

profile_sequence <- profiles_all %>%
  arrange(date)

# Sequence all observed visits before applying completeness. This prevents an
# unusable visit from being silently bypassed and joined across.
transitions <- profile_sequence %>%
  transmute(
    origin_date = date,
    origin_profile_complete = complete_primary_profile,
    response_value_t = primary_biovolume_mm3_m2,
    upper_value_t = upper_5_40_biovolume_mm3_m2,
    deep_value_t = deep_60_90_biovolume_mm3_m2,
    origin_profile_counting_unit = profile_counting_unit,
    response_date = lead(date),
    response_profile_complete = lead(complete_primary_profile),
    response_value_t1 = lead(primary_biovolume_mm3_m2),
    upper_value_t1 = lead(upper_5_40_biovolume_mm3_m2),
    deep_value_t1 = lead(deep_60_90_biovolume_mm3_m2),
    response_profile_counting_unit = lead(profile_counting_unit)
  ) %>%
  filter(
    !is.na(response_date), origin_profile_complete,
    response_profile_complete
  ) %>%
  mutate(
    interval_days = as.integer(response_date - origin_date),
    origin_month_index = year(origin_date) * 12L + month(origin_date),
    response_month_index = year(response_date) * 12L + month(response_date),
    calendar_month_step = response_month_index - origin_month_index,
    transition_is_consecutive_sampling_period =
      interval_days >= LSA_MIN_INTERVAL_DAYS &
      interval_days <= LSA_MAX_INTERVAL_DAYS &
      calendar_month_step %in% 0:1
  ) %>%
  filter(transition_is_consecutive_sampling_period) %>%
  mutate(
    response_year = year(response_date),
    response_detected = response_value_t1 > 0,
    positive_to_zero = response_value_t > 0 & response_value_t1 == 0,
    current_window_start = origin_date + days(1),
    current_window_end = response_date,
    lag1_window_start = origin_date - days(interval_days - 1L),
    lag1_window_end = origin_date
  )

current_exposure <- map2_dfr(
  transitions$current_window_start, transitions$current_window_end,
  ~ summarise_smoke_window(.x, .y, "smoke_current")
)
lagged_exposure <- map2_dfr(
  transitions$lag1_window_start, transitions$lag1_window_end,
  ~ summarise_smoke_window(.x, .y, "smoke_lag1")
)
transitions <- bind_cols(transitions, current_exposure, lagged_exposure) %>%
  mutate(
    smoke_current_adequate_coverage =
      smoke_current_coverage_fraction >= LSA_SMOKE_COVERAGE_MIN,
    smoke_lag1_adequate_coverage =
      smoke_lag1_coverage_fraction >= LSA_SMOKE_COVERAGE_MIN,
    smoke_current_classifiable_adequate_coverage =
      smoke_current_classifiable_coverage_fraction >=
        LSA_SMOKE_COVERAGE_MIN,
    smoke_lag1_classifiable_adequate_coverage =
      smoke_lag1_classifiable_coverage_fraction >=
        LSA_SMOKE_COVERAGE_MIN,
    smoke_current_mean_burden = if_else(
      smoke_current_adequate_coverage,
      smoke_current_mean_burden_per_observed_day, NA_real_
    ),
    smoke_lag1_mean_burden = if_else(
      smoke_lag1_adequate_coverage,
      smoke_lag1_mean_burden_per_observed_day, NA_real_
    ),
    measured_low_exposure_reference = smoke_current_adequate_coverage &
      smoke_current_smoke_days == 0,
    antecedent_smoke_free = smoke_lag1_adequate_coverage &
      smoke_lag1_smoke_days == 0
  )

physical <- read_csv(PHYSICAL_FILE, show_col_types = FALSE) %>%
  transmute(
    physical_date = as.Date(date), station = as.character(station),
    complete_upper_profile = as.logical(complete_upper_profile),
    antecedent_si_kg_m2 = as.numeric(upper_water_si_kg_m2),
    antecedent_temperature_1_10m_c = as.numeric(mean_temperature_1_10m_c)
  ) %>%
  filter(
    station == "LTP", complete_upper_profile,
    is.finite(antecedent_si_kg_m2),
    is.finite(antecedent_temperature_1_10m_c)
  ) %>%
  arrange(physical_date)

match_antecedent_physics <- function(origin_date) {
  eligible <- physical %>%
    filter(
      physical_date <= origin_date,
      physical_date >= origin_date - days(LSA_ANTECEDENT_LOOKBACK_DAYS)
    ) %>%
    slice_max(physical_date, n = 1, with_ties = FALSE)
  if (!nrow(eligible)) {
    return(tibble(
      antecedent_physical_date = as.Date(NA),
      antecedent_physical_age_days = NA_integer_,
      antecedent_si_kg_m2 = NA_real_,
      antecedent_temperature_1_10m_c = NA_real_
    ))
  }
  eligible %>%
    transmute(
      antecedent_physical_date = physical_date,
      antecedent_physical_age_days = as.integer(origin_date - physical_date),
      antecedent_si_kg_m2,
      antecedent_temperature_1_10m_c
    )
}

antecedent <- map_dfr(transitions$origin_date, match_antecedent_physics)

# Response-interval MLD deepening is a separate retrospective sensitivity.
# Both endpoints are observed resolved casts on or before the biological visit;
# no MLD is interpolated and this covariate is never called antecedent.
mld_casts <- read_csv(MLD_FILE, show_col_types = FALSE) %>%
  transmute(
    mld_date = as.Date(date),
    mixed_layer_depth_m = as.numeric(mixed_layer_depth_m),
    mld_censored_below_profile = as.logical(mld_censored_below_profile),
    insufficient_depth = as.logical(insufficient_depth)
  ) %>%
  filter(
    is.finite(mixed_layer_depth_m),
    !(mld_censored_below_profile %in% TRUE),
    !(insufficient_depth %in% TRUE)
  ) %>%
  arrange(mld_date)

match_mld_endpoint <- function(sample_date, prefix) {
  eligible <- mld_casts %>%
    filter(
      mld_date <= sample_date,
      mld_date >= sample_date - days(14)
    ) %>%
    slice_max(mld_date, n = 1, with_ties = FALSE)
  if (!nrow(eligible)) {
    return(tibble(
      !!paste0(prefix, "_mld_date") := as.Date(NA),
      !!paste0(prefix, "_mld_age_days") := NA_integer_,
      !!paste0(prefix, "_mld_m") := NA_real_
    ))
  }
  tibble(
    !!paste0(prefix, "_mld_date") := eligible$mld_date,
    !!paste0(prefix, "_mld_age_days") := as.integer(
      sample_date - eligible$mld_date
    ),
    !!paste0(prefix, "_mld_m") := eligible$mixed_layer_depth_m
  )
}

origin_mld <- map_dfr(
  transitions$origin_date, ~ match_mld_endpoint(.x, "origin")
)
response_mld <- map_dfr(
  transitions$response_date, ~ match_mld_endpoint(.x, "response")
)

transitions <- bind_cols(transitions, antecedent, origin_mld, response_mld) %>%
  bind_cols(lsa_season_features(.$response_date)) %>%
  mutate(
    antecedent_physics_available = !is.na(antecedent_physical_date),
    physical_precedes_current_smoke = is.na(smoke_current_first_smoke_date) |
      antecedent_physical_date < smoke_current_first_smoke_date,
    response_interval_mld_available =
      !is.na(origin_mld_m) & !is.na(response_mld_m),
    response_interval_mld_deepening_m = if_else(
      response_interval_mld_available,
      response_mld_m - origin_mld_m, NA_real_
    ),
    response_mld_after_first_smoke =
      !is.na(smoke_current_first_smoke_date) &
      !is.na(response_mld_date) &
      response_mld_date > smoke_current_first_smoke_date,
    pre_Caldor_transition = response_date < LSA_FIRE_START,
    recent_2021_2025 = origin_date >= as.Date("2021-01-01") &
      response_date <= as.Date("2025-12-31"),
    Caldor_trajectory_transition = origin_date >= as.Date("2021-07-01") &
      response_date <= LSA_EVENT_END
  )
lsa_write_csv(transitions, "leptolyngbya_transition_analysis.csv")

mld_timing_audit <- transitions %>%
  filter(response_interval_mld_available) %>%
  transmute(
    origin_date, response_date, origin_mld_date, response_mld_date,
    origin_mld_age_days, response_mld_age_days,
    origin_mld_m, response_mld_m, response_interval_mld_deepening_m,
    smoke_current_first_smoke_date, response_mld_after_first_smoke,
    interpretation = case_when(
      response_mld_after_first_smoke ~ paste(
        "response-end MLD follows the first qualified smoke day; retrospective",
        "post-exposure/contemporaneous sensitivity"
      ),
      !is.na(smoke_current_first_smoke_date) ~ paste(
        "response-end MLD does not follow the first qualified smoke day;",
        "retrospective contemporaneous sensitivity"
      ),
      TRUE ~ "no qualified smoke day in this measured interval"
    )
  )
lsa_write_csv(mld_timing_audit, "response_interval_MLD_timing_audit.csv")

profile_audit <- profiles_all %>%
  summarise(
    first_date = min(date), last_date = max(date),
    profiles_observed_n = n(), complete_primary_profiles_n = sum(complete_primary_profile),
    incomplete_profiles_n = sum(!complete_primary_profile),
    complete_zero_profiles_n = sum(
      complete_primary_profile & primary_biovolume_mm3_m2 == 0, na.rm = TRUE
    ),
    complete_positive_profiles_n = sum(
      complete_primary_profile & primary_biovolume_mm3_m2 > 0, na.rm = TRUE
    ),
    complete_mixed_unit_profiles_n = sum(
      complete_primary_profile & profile_counting_unit == "mixed_incompatible_units"
    ),
    primary_inventory_unit = "mm3 m-2 integrated over fixed 5-90 m depths",
    integration_method = "linear trapezoid at 5,20,40,60,75,90 m"
  )
lsa_write_csv(profile_audit, "profile_completeness_audit.csv")

transition_audit <- bind_rows(
  tibble(
    support = "all_consecutive_transitions",
    n = nrow(transitions),
    positive_response_n = sum(transitions$response_detected),
    positive_to_zero_n = sum(transitions$positive_to_zero),
    exposed_n = sum(transitions$smoke_current_smoke_days > 0, na.rm = TRUE)
  ),
  transitions %>%
    filter(smoke_current_adequate_coverage) %>%
    summarise(
      support = "current_smoke_coverage_at_least_90_percent",
      n = n(), positive_response_n = sum(response_detected),
      positive_to_zero_n = sum(positive_to_zero),
      exposed_n = sum(smoke_current_smoke_days > 0)
    ),
  transitions %>%
    filter(smoke_current_adequate_coverage, antecedent_physics_available) %>%
    summarise(
      support = "joint_smoke_and_antecedent_physics",
      n = n(), positive_response_n = sum(response_detected),
      positive_to_zero_n = sum(positive_to_zero),
      exposed_n = sum(smoke_current_smoke_days > 0)
    ),
  transitions %>%
    filter(
      smoke_current_adequate_coverage, antecedent_physics_available,
      response_interval_mld_available
    ) %>%
    summarise(
      support = "joint_smoke_preceding_state_and_response_interval_MLD",
      n = n(), positive_response_n = sum(response_detected),
      positive_to_zero_n = sum(positive_to_zero),
      exposed_n = sum(smoke_current_smoke_days > 0)
    ),
  transitions %>%
    filter(
      smoke_current_adequate_coverage, antecedent_physics_available,
      recent_2021_2025
    ) %>%
    summarise(
      support = "joint_support_2021_2025",
      n = n(), positive_response_n = sum(response_detected),
      positive_to_zero_n = sum(positive_to_zero),
      exposed_n = sum(smoke_current_smoke_days > 0)
    )
)
lsa_write_csv(transition_audit, "transition_support_audit.csv")

smoke_support_by_year <- transitions %>%
  filter(smoke_current_adequate_coverage) %>%
  group_by(response_year) %>%
  summarise(
    transitions_n = n(), exposed_transitions_n = sum(smoke_current_smoke_days > 0),
    exposed_positive_responses_n = sum(
      smoke_current_smoke_days > 0 & response_detected
    ),
    mean_coverage_fraction = mean(smoke_current_coverage_fraction),
    .groups = "drop"
  )
lsa_write_csv(smoke_support_by_year, "smoke_support_by_year.csv")

capture.output(sessionInfo(), file = file.path(LSA_PROCESSED_DIR, "session_info_prepare.txt"))
message("Prepared ", nrow(transitions), " consecutive fixed-depth transitions.")
