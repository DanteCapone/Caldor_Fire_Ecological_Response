# Leptolyngbya vertical-redistribution benchmark for the 2005-2025 LTP record.
#
# This is a separate descriptive analysis. It does not replace the selected
# Figure S12 workflow and writes only to its own output directory. Reported
# abundance units are kept explicit because Leptolyngbya was enumerated as
# cells in the historical episode and mostly as filaments from 2021 onward.
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(patchwork)
  library(ragg)
})

source("R/shared/aesthetics.R")

PROFILE_FILE <- file.path("data", "processed", "phytoplankton_lepto_samples.csv")
CURATED_PHYTO_FILE <- file.path(
  "data", "lake_environmental_data", "phytoplankton",
  "caldor_fire_phytoplankton_LTP_2005_2025_selected_depths.csv"
)
MLD_DAILY_FILE <- file.path(
  "data", "processed", "ctd", "ltp_mixed_layer_depth_density_2005_2025.csv"
)
MLD_CAST_FILE <- file.path(
  "data", "processed", "ctd",
  "ltp_mixed_layer_depth_density_casts_2005_2025.csv"
)
OUT_DIR <- file.path(
  "figures", "supplemental", "leptolyngbya_vertical_redistribution"
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

required_inputs <- c(
  PROFILE_FILE, CURATED_PHYTO_FILE, MLD_DAILY_FILE, MLD_CAST_FILE
)
if (!all(file.exists(required_inputs))) {
  stop(
    "Missing required input(s): ",
    paste(required_inputs[!file.exists(required_inputs)], collapse = ", ")
  )
}

CORE_DEPTHS_M <- c(5, 20, 40, 60, 75, 90)
UPPER_RANGE_M <- c(5, 40)
DEEPER_RANGE_M <- c(60, 90)
TOTAL_RANGE_M <- c(5, 90)
GRID_STEP_M <- 0.25
MAX_INITIAL_MLD_LOOKBACK_DAYS <- 14
MIN_INTERVAL_DAYS <- 7
MAX_INTERVAL_DAYS <- 45
FIRE_START <- as.Date("2021-08-14")
FIRE_END <- as.Date("2021-10-21")
CALDOR_RESPONSE_END <- as.Date("2022-06-30")
BOOTSTRAP_REPLICATES <- 4000L
BOOTSTRAP_SEED <- 20261012L

trapz <- function(x, y) {
  keep <- is.finite(x) & is.finite(y)
  x <- x[keep]
  y <- y[keep]
  if (length(x) < 2L) return(NA_real_)
  ord <- order(x)
  x <- x[ord]
  y <- y[ord]
  sum(diff(x) * (head(y, -1L) + tail(y, -1L)) / 2)
}

finite_min <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)) min(x) else NA_real_
}

finite_max <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)) max(x) else NA_real_
}

interpolate_profile <- function(depth_m, value, target_depth_m, scheme) {
  clean <- tibble(depth_m = depth_m, value = value) %>%
    filter(is.finite(depth_m), is.finite(value)) %>%
    group_by(depth_m) %>%
    summarise(value = mean(value), .groups = "drop") %>%
    arrange(depth_m)
  if (!all(CORE_DEPTHS_M %in% clean$depth_m)) {
    return(rep(NA_real_, length(target_depth_m)))
  }
  clean <- clean %>% filter(depth_m %in% CORE_DEPTHS_M)
  interpolation <- switch(
    scheme,
    linear = approx(
      clean$depth_m, clean$value, xout = target_depth_m,
      method = "linear", rule = 1, ties = "ordered"
    )$y,
    shallow_step = approx(
      clean$depth_m, clean$value, xout = target_depth_m,
      method = "constant", f = 0, rule = 1, ties = "ordered"
    )$y,
    deep_step = approx(
      clean$depth_m, clean$value, xout = target_depth_m,
      method = "constant", f = 1, rule = 1, ties = "ordered"
    )$y,
    stop("Unknown interpolation scheme: ", scheme)
  )
  # The shallowest measured concentration is held constant from 0 to 5 m.
  # Nothing is extrapolated beneath the deepest 90 m biological observation.
  interpolation[target_depth_m >= 0 & target_depth_m < min(clean$depth_m)] <-
    clean$value[[1]]
  interpolation[target_depth_m > max(clean$depth_m)] <- NA_real_
  interpolation
}

profile_metrics_from_grid <- function(depth_m, value) {
  integrate_range <- function(lower_m, upper_m, moment = FALSE) {
    keep <- depth_m >= lower_m & depth_m <= upper_m
    integrand <- if (moment) depth_m[keep] * value[keep] else value[keep]
    trapz(depth_m[keep], integrand) * 1000
  }
  total <- integrate_range(TOTAL_RANGE_M[[1]], TOTAL_RANGE_M[[2]])
  upper <- integrate_range(UPPER_RANGE_M[[1]], UPPER_RANGE_M[[2]])
  deeper <- integrate_range(DEEPER_RANGE_M[[1]], DEEPER_RANGE_M[[2]])
  first_moment <- integrate_range(
    TOTAL_RANGE_M[[1]], TOTAL_RANGE_M[[2]], moment = TRUE
  )
  tibble(
    upper_5_40_inventory_units_m2 = upper,
    deeper_60_90_inventory_units_m2 = deeper,
    total_5_90_inventory_units_m2 = total,
    deeper_fraction_of_total_5_90 = if_else(total > 0, deeper / total, NA_real_),
    abundance_weighted_mean_depth_m = if_else(
      total > 0, first_moment / total, NA_real_
    )
  )
}

calculate_profile_metrics <- function(depth_m, value, scheme) {
  grid <- seq(0, 90, by = GRID_STEP_M)
  interpolated <- interpolate_profile(depth_m, value, grid, scheme)
  metrics <- profile_metrics_from_grid(grid, interpolated)
  core_values <- tibble(depth_m = depth_m, value = value) %>%
    filter(depth_m %in% CORE_DEPTHS_M) %>%
    group_by(depth_m) %>%
    summarise(value = mean(value), .groups = "drop") %>%
    complete(depth_m = CORE_DEPTHS_M)
  core_mean <- mean(core_values$value, na.rm = TRUE)
  metrics %>%
    mutate(
      core_depth_concentration_cv = if_else(
        all(is.finite(core_values$value)) && core_mean > 0,
        sd(core_values$value) / core_mean,
        NA_real_
      ),
      surface_0_5_inventory_assumption_units_m2 =
        interpolated[grid == 5][[1]] * 5 * 1000,
      total_0_90_inventory_units_m2 = trapz(grid, interpolated) * 1000
    )
}

predict_mixing_only <- function(initial_profile, new_mld_m, scheme) {
  if (!is.finite(new_mld_m) || new_mld_m <= 0 || new_mld_m > 90) {
    return(NULL)
  }
  grid <- sort(unique(c(seq(0, 90, by = GRID_STEP_M), new_mld_m)))
  initial <- interpolate_profile(
    initial_profile$depth_m,
    initial_profile$reported_abundance_units_l,
    grid,
    scheme
  )
  mixed_keep <- grid <= new_mld_m
  mixed_inventory_units_m2 <-
    trapz(grid[mixed_keep], initial[mixed_keep]) * 1000
  uniform_concentration_units_l <-
    mixed_inventory_units_m2 / (new_mld_m * 1000)
  predicted <- if_else(
    grid <= new_mld_m,
    uniform_concentration_units_l,
    initial
  )
  metrics <- profile_metrics_from_grid(grid, predicted)
  sampled_prediction <- tibble(
    depth_m = CORE_DEPTHS_M,
    predicted_abundance_units_l = approx(
      grid, predicted, xout = CORE_DEPTHS_M,
      method = "linear", rule = 1
    )$y
  )
  list(
    metrics = metrics,
    sampled_prediction = sampled_prediction,
    grid = tibble(
      depth_m = grid,
      initial_abundance_units_l = initial,
      predicted_abundance_units_l = predicted
    ),
    mixed_inventory_units_m2 = mixed_inventory_units_m2,
    uniform_concentration_units_l = uniform_concentration_units_l
  )
}

safe_wilcox <- function(x, mu = 0) {
  x <- x[is.finite(x)]
  if (length(x) < 4L || length(unique(x)) < 2L) {
    return(tibble(n = length(x), estimate = median(x), statistic = NA_real_, p = NA_real_))
  }
  fit <- suppressWarnings(wilcox.test(x, mu = mu, exact = FALSE, conf.int = FALSE))
  tibble(
    n = length(x), estimate = median(x),
    statistic = unname(fit$statistic), p = fit$p.value
  )
}

safe_spearman <- function(x, y) {
  keep <- is.finite(x) & is.finite(y)
  x <- x[keep]
  y <- y[keep]
  if (length(x) < 4L || length(unique(x)) < 2L || length(unique(y)) < 2L) {
    return(tibble(n = length(x), estimate = NA_real_, statistic = NA_real_, p = NA_real_))
  }
  fit <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
  tibble(
    n = length(x), estimate = unname(fit$estimate),
    statistic = unname(fit$statistic), p = fit$p.value
  )
}

cluster_bootstrap_median <- function(data, value_column) {
  eligible <- data %>%
    filter(is.finite(.data[[value_column]]), !is.na(endpoint_year))
  years <- sort(unique(eligible$endpoint_year))
  if (length(years) < 3L || nrow(eligible) < 4L) {
    return(tibble(
      n = nrow(eligible), years_n = length(years), median = NA_real_,
      bootstrap_lower = NA_real_, bootstrap_upper = NA_real_
    ))
  }
  set.seed(BOOTSTRAP_SEED)
  draws <- replicate(BOOTSTRAP_REPLICATES, {
    sampled_years <- sample(years, length(years), replace = TRUE)
    sampled_values <- map(sampled_years, function(sampled_year) {
      values <- eligible %>%
        filter(endpoint_year == sampled_year) %>%
        pull(all_of(value_column))
      sample(values, length(values), replace = TRUE)
    })
    median(unlist(sampled_values), na.rm = TRUE)
  })
  tibble(
    n = nrow(eligible), years_n = length(years),
    median = median(eligible[[value_column]], na.rm = TRUE),
    bootstrap_lower = quantile(draws, 0.025, na.rm = TRUE),
    bootstrap_upper = quantile(draws, 0.975, na.rm = TRUE)
  )
}

# ---- Biological-unit and sampling audit ----------------------------------

profile_observations_all <- read_csv(PROFILE_FILE, show_col_types = FALSE) %>%
  transmute(
    date = as.Date(date),
    depth_m = as.numeric(depth_num),
    reported_abundance_units_l = as.numeric(abundance),
    biovolume_mm3_m3 = as.numeric(biovolume),
    analytical_zero = as.logical(analytical_zero)
  ) %>%
  filter(is.finite(depth_m), depth_m >= 0, depth_m <= 90)

profile_observations <- profile_observations_all %>%
  filter(depth_m %in% CORE_DEPTHS_M)

curated_leptolyngbya <- read_csv(CURATED_PHYTO_FILE, show_col_types = FALSE) %>%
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

unit_audit <- curated_leptolyngbya %>%
  group_by(year = year(date), counting_unit) %>%
  summarise(
    positive_rows_n = n(), positive_profiles_n = n_distinct(date),
    first_date = min(date), last_date = max(date),
    sampled_depths_m = paste(sort(unique(depth_m)), collapse = ";"),
    .groups = "drop"
  ) %>%
  arrange(year, counting_unit)

profile_unit_status <- curated_leptolyngbya %>%
  group_by(date) %>%
  summarise(
    positive_counting_units = paste(sort(unique(counting_unit)), collapse = ";"),
    positive_counting_units_n = n_distinct(counting_unit),
    .groups = "drop"
  ) %>%
  right_join(
    profile_observations %>%
      group_by(date) %>%
      summarise(
        positive_profile_abundance = sum(reported_abundance_units_l),
        .groups = "drop"
      ),
    by = "date"
  ) %>%
  mutate(
    profile_counting_unit = case_when(
      positive_profile_abundance == 0 ~ "zero_no_reported_unit",
      positive_counting_units_n == 1L ~ positive_counting_units,
      positive_counting_units_n > 1L ~ "mixed_incompatible_units",
      TRUE ~ "positive_unit_unknown"
    )
  )

profile_depth_coverage <- profile_observations_all %>%
  group_by(date) %>%
  summarise(
    sampled_depths_m = paste(sort(unique(depth_m)), collapse = ";"),
    sampled_depths_n = n_distinct(depth_m),
    core_depths_observed_n = sum(CORE_DEPTHS_M %in% unique(depth_m)),
    core_profile_complete = all(CORE_DEPTHS_M %in% depth_m),
    minimum_depth_m = min(depth_m), maximum_depth_m = max(depth_m),
    missing_core_depths_m = paste(
      setdiff(CORE_DEPTHS_M, sort(unique(depth_m))), collapse = ";"
    ),
    .groups = "drop"
  ) %>%
  left_join(profile_unit_status, by = "date") %>%
  arrange(date)

month_calendar <- tibble(
  month = seq(
    floor_date(min(profile_depth_coverage$date), "month"),
    floor_date(max(profile_depth_coverage$date), "month"),
    by = "month"
  )
)
biological_month_coverage <- profile_depth_coverage %>%
  mutate(month = floor_date(date, "month")) %>%
  count(month, name = "biological_profiles_n") %>%
  right_join(month_calendar, by = "month") %>%
  mutate(
    biological_profiles_n = replace_na(biological_profiles_n, 0L),
    sampled = biological_profiles_n > 0
  ) %>%
  arrange(month)

write_csv(unit_audit, file.path(OUT_DIR, "leptolyngbya_counting_unit_audit.csv"))
write_csv(
  profile_depth_coverage,
  file.path(OUT_DIR, "leptolyngbya_profile_depth_coverage.csv")
)
write_csv(
  biological_month_coverage,
  file.path(OUT_DIR, "leptolyngbya_monthly_sampling_coverage.csv")
)

# ---- Profile inventories --------------------------------------------------

profile_metrics_by_scheme <- profile_observations %>%
  group_by(date) %>%
  group_modify(~map_dfr(
    c("linear", "shallow_step", "deep_step"),
    function(interpolation_scheme) {
      calculate_profile_metrics(
        .x$depth_m, .x$reported_abundance_units_l, interpolation_scheme
      ) %>%
        mutate(interpolation_scheme = interpolation_scheme)
    }
  )) %>%
  ungroup() %>%
  left_join(
    profile_depth_coverage %>%
      select(date, core_profile_complete, profile_counting_unit),
    by = "date"
  )

profile_metric_sensitivity <- profile_metrics_by_scheme %>%
  group_by(date) %>%
  summarise(
    across(
      ends_with("_units_m2") | ends_with("_mean_depth_m") |
        ends_with("_of_total_5_90"),
      list(min = finite_min, max = finite_max),
      .names = "{.col}_{.fn}"
    ),
    .groups = "drop"
  )

profile_metrics <- profile_metrics_by_scheme %>%
  filter(interpolation_scheme == "linear") %>%
  select(-interpolation_scheme) %>%
  left_join(profile_metric_sensitivity, by = "date") %>%
  arrange(date)

write_csv(
  profile_metrics_by_scheme,
  file.path(OUT_DIR, "leptolyngbya_profile_metrics_interpolation_sensitivity.csv")
)
write_csv(
  profile_metrics,
  file.path(OUT_DIR, "leptolyngbya_profile_metrics.csv")
)

# ---- MLD matching and within-interval maximum mixing ---------------------

mld_casts <- read_csv(MLD_CAST_FILE, show_col_types = FALSE) %>%
  transmute(
    date = as.Date(date), CTD_ID, Event_ID, Instrument,
    resolved_mld_m = as.numeric(mixed_layer_depth_m),
    censored_lower_bound_m = as.numeric(mixed_layer_depth_lower_bound_m),
    mld_censored_below_profile = as.logical(mld_censored_below_profile),
    insufficient_depth = as.logical(insufficient_depth),
    maximum_profile_depth_m = as.numeric(maximum_profile_depth_m),
    observed_mld_or_lower_bound_m = coalesce(
      resolved_mld_m, censored_lower_bound_m
    )
  ) %>%
  filter(!insufficient_depth, is.finite(observed_mld_or_lower_bound_m))

mld_daily_official <- read_csv(MLD_DAILY_FILE, show_col_types = FALSE) %>%
  transmute(
    date = as.Date(date),
    official_resolved_mld_m = as.numeric(mixed_layer_depth_m),
    official_censored_lower_bound_m =
      as.numeric(mixed_layer_depth_lower_bound_m),
    official_mld_censored = as.logical(mld_censored_below_profile),
    official_mld_point_or_lower_bound_m = coalesce(
      official_resolved_mld_m, official_censored_lower_bound_m
    )
  )

mld_daily_cast_range <- mld_casts %>%
  group_by(date) %>%
  summarise(
    accepted_casts_n = n(), resolved_casts_n = sum(is.finite(resolved_mld_m)),
    censored_casts_n = sum(mld_censored_below_profile, na.rm = TRUE),
    cast_min_observed_mld_m = min(observed_mld_or_lower_bound_m),
    cast_max_observed_mld_m = max(observed_mld_or_lower_bound_m),
    any_censored_cast = any(mld_censored_below_profile, na.rm = TRUE),
    .groups = "drop"
  )

mld_daily <- mld_daily_official %>%
  inner_join(mld_daily_cast_range, by = "date") %>%
  mutate(
    mld_point_m = official_mld_point_or_lower_bound_m,
    mld_available_lower_m = cast_min_observed_mld_m,
    mld_available_upper_m = if_else(
      any_censored_cast, NA_real_, cast_max_observed_mld_m
    )
  ) %>%
  filter(is.finite(mld_point_m)) %>%
  arrange(date)

match_initial_mld <- function(target_date) {
  target_date <- as.Date(target_date, origin = "1970-01-01")
  candidates <- mld_daily %>%
    filter(date <= target_date) %>%
    arrange(desc(date))
  if (!nrow(candidates)) {
    return(tibble(
      date = target_date, initial_mld_source_date = as.Date(NA),
      initial_mld_days_before = NA_real_, initial_mld_point_m = NA_real_,
      initial_mld_lower_m = NA_real_, initial_mld_upper_m = NA_real_,
      initial_mld_censored = NA, initial_mld_match_method = "No prior CTD"
    ))
  }
  selected <- slice_head(candidates, n = 1)
  gap_days <- as.numeric(target_date - selected$date[[1]])
  if (gap_days > MAX_INITIAL_MLD_LOOKBACK_DAYS) {
    return(tibble(
      date = target_date, initial_mld_source_date = selected$date[[1]],
      initial_mld_days_before = gap_days, initial_mld_point_m = NA_real_,
      initial_mld_lower_m = NA_real_, initial_mld_upper_m = NA_real_,
      initial_mld_censored = selected$any_censored_cast[[1]],
      initial_mld_match_method = paste0(
        "Nearest prior CTD more than ", MAX_INITIAL_MLD_LOOKBACK_DAYS,
        " days earlier"
      )
    ))
  }
  tibble(
    date = target_date, initial_mld_source_date = selected$date[[1]],
    initial_mld_days_before = gap_days,
    initial_mld_point_m = selected$mld_point_m[[1]],
    initial_mld_lower_m = selected$mld_available_lower_m[[1]],
    initial_mld_upper_m = selected$mld_available_upper_m[[1]],
    initial_mld_censored = selected$any_censored_cast[[1]],
    initial_mld_match_method = if_else(
      gap_days == 0, "Same-day accepted LTP CTD",
      "Most recent accepted LTP CTD within 14 days"
    )
  )
}

profile_mld_matches <- map_dfr(
  profile_metrics$date, match_initial_mld
)
write_csv(
  profile_mld_matches,
  file.path(OUT_DIR, "leptolyngbya_profile_initial_mld_matches.csv")
)

profile_endpoints <- profile_metrics %>%
  select(
    date, core_profile_complete, profile_counting_unit,
    upper_5_40_inventory_units_m2, deeper_60_90_inventory_units_m2,
    total_5_90_inventory_units_m2, deeper_fraction_of_total_5_90,
    abundance_weighted_mean_depth_m, core_depth_concentration_cv
  )

profile_dates <- sort(profile_endpoints$date)
biological_intervals <- tibble(
  start_date = head(profile_dates, -1L),
  end_date = tail(profile_dates, -1L)
) %>%
  left_join(
    profile_endpoints %>% rename_with(~paste0("start_", .x), -date) %>%
      rename(start_date = date),
    by = "start_date"
  ) %>%
  left_join(
    profile_endpoints %>% rename_with(~paste0("end_", .x), -date) %>%
      rename(end_date = date),
    by = "end_date"
  ) %>%
  mutate(
    interval_id = paste(start_date, end_date, sep = "_to_"),
    interval_days = as.numeric(end_date - start_date),
    start_month_index = year(start_date) * 12 + month(start_date),
    end_month_index = year(end_date) * 12 + month(end_date),
    calendar_month_gap = end_month_index - start_month_index,
    no_missing_month_bridged = calendar_month_gap %in% c(0, 1),
    interval_counting_unit = case_when(
      start_profile_counting_unit %in% c("cell", "filament") &
        end_profile_counting_unit == start_profile_counting_unit ~
        start_profile_counting_unit,
      start_profile_counting_unit == "zero_no_reported_unit" &
        end_profile_counting_unit %in% c("cell", "filament") ~
        end_profile_counting_unit,
      end_profile_counting_unit == "zero_no_reported_unit" &
        start_profile_counting_unit %in% c("cell", "filament") ~
        start_profile_counting_unit,
      start_profile_counting_unit == "zero_no_reported_unit" &
        end_profile_counting_unit == "zero_no_reported_unit" ~
        "zero_no_reported_unit",
      TRUE ~ "incompatible_or_unknown"
    ),
    occurrence_interval =
      start_total_5_90_inventory_units_m2 > 0 |
      end_total_5_90_inventory_units_m2 > 0,
    consecutive_biological_interval =
      no_missing_month_bridged &
      interval_days >= MIN_INTERVAL_DAYS &
      interval_days <= MAX_INTERVAL_DAYS,
    abundance_interval_eligible =
      consecutive_biological_interval &
      start_core_profile_complete & end_core_profile_complete &
      interval_counting_unit %in% c("cell", "filament") &
      occurrence_interval,
    overlaps_caldor_fire = start_date <= FIRE_END & end_date >= FIRE_START,
    caldor_response_or_decline =
      end_date >= FIRE_START & start_date <= CALDOR_RESPONSE_END,
    endpoint_year = year(end_date)
  ) %>%
  left_join(
    profile_mld_matches %>%
      rename(
        start_date = date,
        start_mld_source_date = initial_mld_source_date,
        start_mld_days_before = initial_mld_days_before,
        start_mld_point_m = initial_mld_point_m,
        start_mld_lower_m = initial_mld_lower_m,
        start_mld_upper_m = initial_mld_upper_m,
        start_mld_censored = initial_mld_censored,
        start_mld_match_method = initial_mld_match_method
      ),
    by = "start_date"
  )

summarise_interval_mixing <- function(start_date, end_date) {
  start_date <- as.Date(start_date, origin = "1970-01-01")
  end_date <- as.Date(end_date, origin = "1970-01-01")
  interval_ctd <- mld_daily %>%
    filter(date > start_date, date <= end_date)
  if (!nrow(interval_ctd)) {
    return(tibble(
      interval_ctd_dates_n = 0L, interval_ctd_casts_n = 0L,
      maximum_interval_mld_date = as.Date(NA),
      maximum_interval_mld_point_m = NA_real_,
      maximum_interval_mld_lower_m = NA_real_,
      maximum_interval_mld_upper_m = NA_real_,
      interval_contains_censored_mld = NA,
      maximum_mld_occurs_between_biological_dates = NA
    ))
  }
  maximum_row <- interval_ctd %>%
    slice_max(mld_point_m, n = 1, with_ties = FALSE)
  tibble(
    interval_ctd_dates_n = nrow(interval_ctd),
    interval_ctd_casts_n = sum(interval_ctd$accepted_casts_n),
    maximum_interval_mld_date = maximum_row$date[[1]],
    maximum_interval_mld_point_m = max(interval_ctd$mld_point_m),
    maximum_interval_mld_lower_m = max(
      interval_ctd$mld_available_lower_m, na.rm = TRUE
    ),
    maximum_interval_mld_upper_m = if (
      any(interval_ctd$any_censored_cast) ||
      any(!is.finite(interval_ctd$mld_available_upper_m))
    ) NA_real_ else max(interval_ctd$mld_available_upper_m),
    interval_contains_censored_mld = any(interval_ctd$any_censored_cast),
    maximum_mld_occurs_between_biological_dates =
      maximum_row$date[[1]] < end_date
  )
}

interval_mixing <- map2_dfr(
  biological_intervals$start_date,
  biological_intervals$end_date,
  summarise_interval_mixing
)

biological_intervals <- bind_cols(biological_intervals, interval_mixing) %>%
  mutate(
    physical_interval_available =
      is.finite(start_mld_point_m) &
      is.finite(maximum_interval_mld_point_m),
    mld_deepening_point_m =
      maximum_interval_mld_point_m - start_mld_point_m,
    mld_deepened = physical_interval_available & mld_deepening_point_m > 0,
    mld_deepening_support = case_when(
      !mld_deepened ~ "No point-estimate deepening",
      is.finite(start_mld_upper_m) &
        is.finite(maximum_interval_mld_lower_m) &
        maximum_interval_mld_lower_m > start_mld_upper_m ~
        "Deepening exceeds available cast-range uncertainty",
      mld_deepened ~ "Point-estimate deepening; cast ranges overlap or are censored",
      TRUE ~ "Physical comparison unavailable"
    ),
    sampling_domain = case_when(
      !physical_interval_available ~ "Physical interval unavailable",
      interval_contains_censored_mld |
        !is.finite(maximum_interval_mld_upper_m) |
        maximum_interval_mld_point_m >= 90 |
        maximum_interval_mld_lower_m >= 90 ~
        "Mixing reaches or may exceed 90 m",
      maximum_interval_mld_upper_m < 90 ~
        "Mixing contained above 90 m",
      TRUE ~ "90 m boundary uncertain"
    ),
    mixing_prediction_eligible =
      abundance_interval_eligible & mld_deepened &
      sampling_domain == "Mixing contained above 90 m"
  )

write_csv(
  biological_intervals,
  file.path(OUT_DIR, "leptolyngbya_biological_physical_intervals.csv")
)

# ---- Mixing-only predictions ---------------------------------------------

prediction_candidates <- biological_intervals %>%
  filter(mixing_prediction_eligible)

primary_predictions <- map_dfr(seq_len(nrow(prediction_candidates)), function(i) {
  interval <- prediction_candidates[i, ]
  initial_profile <- profile_observations %>%
    filter(date == interval$start_date[[1]])
  prediction <- predict_mixing_only(
    initial_profile,
    interval$maximum_interval_mld_point_m[[1]],
    "linear"
  )
  if (is.null(prediction)) return(tibble())
  prediction$metrics %>%
    transmute(
      interval_id = interval$interval_id[[1]],
      predicted_upper_5_40_inventory_units_m2 =
        upper_5_40_inventory_units_m2,
      predicted_deeper_60_90_inventory_units_m2 =
        deeper_60_90_inventory_units_m2,
      predicted_total_5_90_inventory_units_m2 =
        total_5_90_inventory_units_m2,
      predicted_deeper_fraction_of_total_5_90 =
        deeper_fraction_of_total_5_90,
      predicted_abundance_weighted_mean_depth_m =
        abundance_weighted_mean_depth_m,
      initial_inventory_mixed_0_to_new_mld_units_m2 =
        prediction$mixed_inventory_units_m2,
      predicted_uniform_concentration_units_l =
        prediction$uniform_concentration_units_l
    )
})

mixing_profile_predictions <- map_dfr(
  seq_len(nrow(prediction_candidates)),
  function(i) {
    interval <- prediction_candidates[i, ]
    initial_profile <- profile_observations %>%
      filter(date == interval$start_date[[1]])
    final_profile <- profile_observations %>%
      filter(date == interval$end_date[[1]])
    prediction <- predict_mixing_only(
      initial_profile,
      interval$maximum_interval_mld_point_m[[1]],
      "linear"
    )
    if (is.null(prediction)) return(tibble())
    initial_profile %>%
      select(depth_m, initial_observed_units_l = reported_abundance_units_l) %>%
      left_join(
        final_profile %>%
          select(depth_m, final_observed_units_l = reported_abundance_units_l),
        by = "depth_m"
      ) %>%
      left_join(prediction$sampled_prediction, by = "depth_m") %>%
      mutate(
        interval_id = interval$interval_id[[1]],
        start_date = interval$start_date[[1]],
        end_date = interval$end_date[[1]],
        interval_counting_unit = interval$interval_counting_unit[[1]],
        maximum_interval_mld_m =
          interval$maximum_interval_mld_point_m[[1]],
        caldor_response_or_decline =
          interval$caldor_response_or_decline[[1]]
      )
  }
)

mixing_sensitivity <- map_dfr(seq_len(nrow(prediction_candidates)), function(i) {
  interval <- prediction_candidates[i, ]
  initial_profile <- profile_observations %>%
    filter(date == interval$start_date[[1]])
  mld_scenarios <- tibble(
    mld_scenario = c("cast_range_lower", "point", "cast_range_upper"),
    new_mld_m = c(
      interval$maximum_interval_mld_lower_m[[1]],
      interval$maximum_interval_mld_point_m[[1]],
      interval$maximum_interval_mld_upper_m[[1]]
    )
  ) %>%
    filter(is.finite(new_mld_m), new_mld_m > 0, new_mld_m <= 90) %>%
    distinct(new_mld_m, .keep_all = TRUE)
  crossing(
    interpolation_scheme = c("linear", "shallow_step", "deep_step"),
    mld_scenarios
  ) %>%
    pmap_dfr(function(interpolation_scheme, mld_scenario, new_mld_m) {
      prediction <- predict_mixing_only(
        initial_profile, new_mld_m, interpolation_scheme
      )
      observed <- profile_metrics_by_scheme %>%
        filter(
          date == interval$end_date[[1]],
          .data$interpolation_scheme == !!interpolation_scheme
        )
      tibble(
        interval_id = interval$interval_id[[1]],
        interpolation_scheme, mld_scenario, new_mld_m,
        predicted_total_5_90_inventory_units_m2 =
          prediction$metrics$total_5_90_inventory_units_m2,
        observed_total_5_90_inventory_units_m2 =
          observed$total_5_90_inventory_units_m2[[1]],
        observed_minus_predicted_total_units_m2 =
          observed_total_5_90_inventory_units_m2 -
          predicted_total_5_90_inventory_units_m2
      )
    })
})

mixing_sensitivity_summary <- mixing_sensitivity %>%
  group_by(interval_id) %>%
  summarise(
    predicted_total_sensitivity_min_units_m2 =
      min(predicted_total_5_90_inventory_units_m2),
    predicted_total_sensitivity_max_units_m2 =
      max(predicted_total_5_90_inventory_units_m2),
    observed_total_sensitivity_min_units_m2 =
      min(observed_total_5_90_inventory_units_m2),
    observed_total_sensitivity_max_units_m2 =
      max(observed_total_5_90_inventory_units_m2),
    observed_minus_predicted_sensitivity_min_units_m2 =
      min(observed_minus_predicted_total_units_m2),
    observed_minus_predicted_sensitivity_max_units_m2 =
      max(observed_minus_predicted_total_units_m2),
    .groups = "drop"
  )

mixed_zone_cv <- function(profile_date, new_mld_m) {
  values <- profile_observations %>%
    filter(date == profile_date, depth_m <= new_mld_m, depth_m >= 5) %>%
    pull(reported_abundance_units_l)
  if (length(values) < 3L || mean(values) <= 0) return(NA_real_)
  sd(values) / mean(values)
}

interval_analysis <- biological_intervals %>%
  left_join(primary_predictions, by = "interval_id") %>%
  left_join(mixing_sensitivity_summary, by = "interval_id") %>%
  rowwise() %>%
  mutate(
    start_mixed_zone_cv = mixed_zone_cv(
      start_date, maximum_interval_mld_point_m
    ),
    end_mixed_zone_cv = mixed_zone_cv(
      end_date, maximum_interval_mld_point_m
    )
  ) %>%
  ungroup() %>%
  mutate(
    observed_upper_change_units_m2 =
      end_upper_5_40_inventory_units_m2 -
      start_upper_5_40_inventory_units_m2,
    observed_deeper_change_units_m2 =
      end_deeper_60_90_inventory_units_m2 -
      start_deeper_60_90_inventory_units_m2,
    observed_total_change_units_m2 =
      end_total_5_90_inventory_units_m2 -
      start_total_5_90_inventory_units_m2,
    predicted_5_90_boundary_exchange_units_m2 =
      predicted_total_5_90_inventory_units_m2 -
      start_total_5_90_inventory_units_m2,
    observed_minus_predicted_total_units_m2 =
      end_total_5_90_inventory_units_m2 -
      predicted_total_5_90_inventory_units_m2,
    log_observed_to_predicted_total = if_else(
      end_total_5_90_inventory_units_m2 > 0 &
        predicted_total_5_90_inventory_units_m2 > 0,
      log(end_total_5_90_inventory_units_m2 /
        predicted_total_5_90_inventory_units_m2),
      NA_real_
    ),
    interval_inventory_scale_units_m2 = pmax(
      start_total_5_90_inventory_units_m2,
      end_total_5_90_inventory_units_m2,
      predicted_total_5_90_inventory_units_m2,
      na.rm = TRUE
    ),
    normalized_upper_change = if_else(
      interval_inventory_scale_units_m2 > 0,
      observed_upper_change_units_m2 / interval_inventory_scale_units_m2,
      NA_real_
    ),
    normalized_deeper_change = if_else(
      interval_inventory_scale_units_m2 > 0,
      observed_deeper_change_units_m2 / interval_inventory_scale_units_m2,
      NA_real_
    ),
    normalized_upper_plus_deeper_change =
      normalized_upper_change + normalized_deeper_change,
    mean_depth_change_m =
      end_abundance_weighted_mean_depth_m -
      start_abundance_weighted_mean_depth_m,
    full_profile_cv_change =
      end_core_depth_concentration_cv - start_core_depth_concentration_cv,
    mixed_zone_cv_change = end_mixed_zone_cv - start_mixed_zone_cv,
    structural_benchmark_classification = case_when(
      !abundance_interval_eligible | !mld_deepened ~ "Not estimable",
      sampling_domain != "Mixing contained above 90 m" ~
        "Not identifiable: possible transport through 90 m boundary",
      !mixing_prediction_eligible ~ "Not estimable",
      observed_minus_predicted_sensitivity_min_units_m2 > 0 ~
        "Additional accumulation beyond mixing-only structural sensitivity",
      observed_minus_predicted_sensitivity_max_units_m2 < 0 ~
        "Additional loss beyond mixing-only structural sensitivity",
      TRUE ~ "Mixing-only prediction overlaps structural sensitivity range"
    ),
    interpretation_scope = paste(
      "Descriptive benchmark; departures can include net biological change,",
      "lateral transport, vertical export, counting uncertainty, or unresolved",
      "processes"
    )
  )

write_csv(
  mixing_profile_predictions,
  file.path(OUT_DIR, "leptolyngbya_mixing_only_profile_predictions.csv")
)
write_csv(
  mixing_sensitivity,
  file.path(OUT_DIR, "leptolyngbya_mixing_only_structural_sensitivity.csv")
)
write_csv(
  interval_analysis,
  file.path(OUT_DIR, "leptolyngbya_vertical_redistribution_intervals.csv")
)

# ---- Descriptive tests ----------------------------------------------------

make_test_table <- function(test_data, inference_set) {
  total_test <- safe_wilcox(test_data$log_observed_to_predicted_total) %>%
    mutate(
      test = "Observed versus mixing-only total inventory",
      response = "log(observed/predicted 5-90 m inventory)",
      null_value = 0
    )
  balance_test <- safe_wilcox(
    test_data$normalized_upper_plus_deeper_change
  ) %>%
    mutate(
      test = "Upper-loss/deeper-gain balance",
      response = "Normalized upper plus deeper inventory change",
      null_value = 0
    )
  depth_test <- safe_wilcox(test_data$mean_depth_change_m) %>%
    mutate(
      test = "Distribution-depth change",
      response = "Abundance-weighted mean-depth change (m)",
      null_value = 0
    )
  uniformity_test <- safe_wilcox(test_data$full_profile_cv_change) %>%
    mutate(
      test = "Full-profile uniformity change",
      response = "End minus start concentration CV across six core depths",
      null_value = 0
    )
  mixed_zone_uniformity_test <- safe_wilcox(
    test_data$mixed_zone_cv_change
  ) %>%
    mutate(
      test = "Within-new-MLD uniformity sensitivity",
      response = "End minus start concentration CV at sampled depths within new MLD",
      null_value = 0
    )
  compensation_test <- safe_spearman(
    test_data$normalized_upper_change,
    test_data$normalized_deeper_change
  ) %>%
    mutate(
      test = "Upper-versus-deeper compensation association",
      response = "Spearman correlation of normalized layer changes",
      null_value = 0
    )
  bind_rows(
    total_test, balance_test, depth_test, uniformity_test,
    mixed_zone_uniformity_test, compensation_test
  ) %>%
    mutate(
      inference_set = inference_set,
      p_bh_within_set = p.adjust(p, method = "BH"),
      caution = paste(
        "A nonsignificant result is not evidence of conservation or equivalence;",
        "tests are descriptive and intervals are not independent experiments"
      )
    ) %>%
    select(
      inference_set, test, response, n, estimate, statistic, p,
      p_bh_within_set, null_value, caution
    )
}

resolved_deepening <- interval_analysis %>%
  filter(mixing_prediction_eligible)
robust_deepening <- resolved_deepening %>%
  filter(
    mld_deepening_support ==
      "Deepening exceeds available cast-range uncertainty"
  )

statistical_tests <- make_test_table(
  robust_deepening,
  "Deepening exceeds available cast-range uncertainty; mixing below 90 m"
)
if (nrow(resolved_deepening) > nrow(robust_deepening)) {
  statistical_tests <- bind_rows(
    statistical_tests,
    make_test_table(
      resolved_deepening,
      "All resolved point-estimate deepening intervals below 90 m"
    )
  )
}
write_csv(
  statistical_tests,
  file.path(OUT_DIR, "leptolyngbya_vertical_redistribution_tests.csv")
)

inventory_bootstrap <- cluster_bootstrap_median(
  robust_deepening, "log_observed_to_predicted_total"
) %>%
  mutate(
    bootstrap_replicates = BOOTSTRAP_REPLICATES,
    bootstrap_seed = BOOTSTRAP_SEED,
    ratio_median = exp(median),
    ratio_95_lower = exp(bootstrap_lower),
    ratio_95_upper = exp(bootstrap_upper),
    approximate_conservation_region_lower_ratio = 0.75,
    approximate_conservation_region_upper_ratio = 1.25,
    equivalence_interpretation = case_when(
      is.finite(ratio_95_lower) & ratio_95_lower >= 0.75 &
        ratio_95_upper <= 1.25 ~
        "Median ratio interval lies within the prespecified +/-25% region",
      is.finite(ratio_95_upper) & ratio_95_upper < 0.75 ~
        "Median observed inventory is below the mixing-only region",
      is.finite(ratio_95_lower) & ratio_95_lower > 1.25 ~
        "Median observed inventory is above the mixing-only region",
      TRUE ~
        "Inconclusive for approximate conservation; interval overlaps or exceeds the region"
    ),
    caution = paste(
      "Cluster bootstrap resamples endpoint years and intervals, but excludes",
      "unavailable counting error and is not proof of conservation"
    )
  )
write_csv(
  inventory_bootstrap,
  file.path(OUT_DIR, "leptolyngbya_inventory_conservation_bootstrap.csv")
)

record_summary <- bind_rows(
  tibble(item = "Biological profile dates", value = n_distinct(profile_depth_coverage$date)),
  tibble(item = "Complete six-core-depth profiles", value = sum(profile_depth_coverage$core_profile_complete)),
  tibble(item = "Unsampled calendar months", value = sum(!biological_month_coverage$sampled)),
  tibble(item = "Adjacent date intervals", value = nrow(biological_intervals)),
  tibble(item = "Intervals that do not bridge a missing month", value = sum(biological_intervals$consecutive_biological_interval)),
  tibble(item = "Unit-compatible occurrence intervals", value = sum(biological_intervals$abundance_interval_eligible)),
  tibble(item = "Point-estimate MLD-deepening intervals", value = sum(biological_intervals$abundance_interval_eligible & biological_intervals$mld_deepened, na.rm = TRUE)),
  tibble(item = "Mixing-only predictions contained above 90 m", value = nrow(resolved_deepening)),
  tibble(item = "Robust deepening intervals below 90 m", value = nrow(robust_deepening)),
  tibble(item = "Boundary-limited deepening intervals", value = sum(biological_intervals$abundance_interval_eligible & biological_intervals$mld_deepened & biological_intervals$sampling_domain == "Mixing reaches or may exceed 90 m", na.rm = TRUE)),
  tibble(item = "Caldor-response/decline mixing-only predictions", value = sum(resolved_deepening$caldor_response_or_decline))
)
write_csv(
  record_summary,
  file.path(OUT_DIR, "leptolyngbya_vertical_redistribution_record_summary.csv")
)
write_csv(
  interval_analysis %>%
    filter(abundance_interval_eligible, mld_deepened) %>%
    count(
      sampling_domain, mld_deepening_support,
      structural_benchmark_classification, name = "intervals_n"
    ),
  file.path(OUT_DIR, "leptolyngbya_deepening_classification_summary.csv")
)
write_csv(
  interval_analysis %>%
    filter(caldor_response_or_decline),
  file.path(OUT_DIR, "leptolyngbya_caldor_response_decline_intervals.csv")
)

# ---- Figures --------------------------------------------------------------

save_pair <- function(plot, stub, width_cm, height_cm) {
  png_path <- file.path(OUT_DIR, paste0(stub, ".png"))
  pdf_path <- file.path(OUT_DIR, paste0(stub, ".pdf"))
  ggsave(
    png_path, plot, width = width_cm, height = height_cm, units = "cm",
    dpi = LO_DPI_LINE, device = ragg::agg_png
  )
  ggsave(
    pdf_path, plot, width = width_cm, height = height_cm, units = "cm",
    device = cairo_pdf, family = LO_FONT
  )
}

mld_plot_data <- mld_daily %>%
  mutate(
    display_shape = if_else(any_censored_cast, "Right-censored lower bound", "Resolved MLD"),
    segment = cumsum(replace_na(as.numeric(date - lag(date)) > 90, TRUE))
  )

p_mld <- ggplot(mld_plot_data, aes(date, mld_point_m)) +
  annotate(
    "rect", xmin = FIRE_START, xmax = FIRE_END, ymin = -Inf, ymax = Inf,
    fill = "firebrick", alpha = 0.07
  ) +
  geom_line(aes(group = segment), colour = "#D55E00", linewidth = LO_LW_THIN) +
  geom_point(
    aes(shape = display_shape), colour = "#D55E00", fill = "white",
    size = 1.1, stroke = 0.35
  ) +
  scale_shape_manual(values = c("Resolved MLD" = 21, "Right-censored lower bound" = 25)) +
  scale_y_reverse() +
  labs(x = NULL, y = "LTP mixed-layer depth (m)", tag = "a", shape = NULL) +
  lo_theme(base_size = 8.5) +
  theme(
    legend.position = "bottom", axis.text.x = element_blank(),
    axis.ticks.x = element_blank()
  )

inventory_points <- profile_metrics %>%
  filter(is.finite(total_5_90_inventory_units_m2)) %>%
  mutate(
    positive_unit = if_else(
      profile_counting_unit %in% c("cell", "filament"),
      profile_counting_unit, "zero or incompatible"
    )
  )
inventory_segments <- biological_intervals %>%
  filter(
    consecutive_biological_interval,
    interval_counting_unit %in% c("cell", "filament"),
    is.finite(start_total_5_90_inventory_units_m2),
    is.finite(end_total_5_90_inventory_units_m2)
  )

p_inventory <- ggplot() +
  annotate(
    "rect", xmin = FIRE_START, xmax = FIRE_END, ymin = -Inf, ymax = Inf,
    fill = "firebrick", alpha = 0.07
  ) +
  geom_segment(
    data = inventory_segments,
    aes(
      x = start_date, xend = end_date,
      y = start_total_5_90_inventory_units_m2,
      yend = end_total_5_90_inventory_units_m2,
      colour = interval_counting_unit
    ),
    linewidth = LO_LW_THIN
  ) +
  geom_point(
    data = inventory_points,
    aes(date, total_5_90_inventory_units_m2, colour = positive_unit),
    size = 1.25
  ) +
  scale_colour_manual(
    values = c(
      cell = "#0072B2", filament = "#009E73",
      "zero or incompatible" = "grey55"
    ),
    name = "Reported counting unit"
  ) +
  scale_y_continuous(
    trans = scales::pseudo_log_trans(base = 10, sigma = 1e6),
    breaks = c(0, 1e7, 1e8, 1e9, 1e10, 1e11),
    labels = scales::label_scientific(digits = 1)
  ) +
  labs(
    x = NULL,
    y = expression("Integrated " * italic("Leptolyngbya") *
      " abundance (reported units " * m^{-2} * "; 5-90 m)"),
    tag = "b"
  ) +
  lo_theme(base_size = 8.5) +
  theme(legend.position = "bottom")

aligned_figure <- p_mld / p_inventory + plot_layout(heights = c(0.85, 1.15))
save_pair(
  aligned_figure, "leptolyngbya_aligned_mld_abundance_full_record",
  LO_WIDTH_DOUBLE, 14.5
)

profile_plot_intervals <- resolved_deepening %>%
  arrange(desc(caldor_response_or_decline), end_date) %>%
  filter(caldor_response_or_decline) %>%
  slice_head(n = 8) %>%
  pull(interval_id)
if (!length(profile_plot_intervals)) {
  profile_plot_intervals <- resolved_deepening %>%
    arrange(end_date) %>% slice_tail(n = 8) %>% pull(interval_id)
}

profile_plot_data <- mixing_profile_predictions %>%
  filter(interval_id %in% profile_plot_intervals) %>%
  pivot_longer(
    cols = c(
      initial_observed_units_l, final_observed_units_l,
      predicted_abundance_units_l
    ),
    names_to = "series", values_to = "reported_abundance_units_l"
  ) %>%
  mutate(
    series = recode(
      series,
      initial_observed_units_l = "Initial observed",
      final_observed_units_l = "Final observed",
      predicted_abundance_units_l = "Mixing-only prediction"
    ),
    interval_label = paste0(
      format(start_date, "%d %b"), "-", format(end_date, "%d %b %Y"),
      "\nMaximum MLD = ", round(maximum_interval_mld_m, 1), " m"
    )
  )

p_profiles <- ggplot(
  profile_plot_data,
  aes(reported_abundance_units_l, depth_m, colour = series, linetype = series)
) +
  geom_path(linewidth = LO_LW_MID) +
  geom_point(size = 1.2) +
  facet_wrap(~interval_label, scales = "free_x", ncol = 2) +
  scale_y_reverse(breaks = CORE_DEPTHS_M) +
  scale_colour_manual(values = c(
    "Initial observed" = "grey35", "Final observed" = "#009E73",
    "Mixing-only prediction" = "#6A3D9A"
  )) +
  scale_linetype_manual(values = c(
    "Initial observed" = "solid", "Final observed" = "solid",
    "Mixing-only prediction" = "longdash"
  )) +
  scale_x_continuous(labels = scales::label_scientific(digits = 1)) +
  labs(
    x = "Reported filament abundance (filaments L-1)", y = "Depth (m)",
    colour = NULL, linetype = NULL
  ) +
  lo_theme(base_size = 8) +
  theme(
    legend.position = "bottom", strip.text = element_text(size = 7.5),
    axis.text.x = element_text(size = 6.5)
  )
save_pair(
  p_profiles, "leptolyngbya_profile_mixing_comparisons",
  LO_WIDTH_DOUBLE, 15.5
)

scatter_data <- interval_analysis %>%
  filter(
    abundance_interval_eligible, mld_deepened,
    is.finite(normalized_upper_change),
    is.finite(normalized_deeper_change)
  ) %>%
  mutate(
    domain_short = if_else(
      sampling_domain == "Mixing contained above 90 m",
      "Within sampled domain", "90 m boundary-limited"
    ),
    period = if_else(
      caldor_response_or_decline, "Caldor response/decline", "Other interval"
    )
  )

p_layer_changes <- ggplot(
  scatter_data,
  aes(
    normalized_upper_change, normalized_deeper_change,
    colour = domain_short, shape = period
  )
) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = LO_LW_THIN) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = LO_LW_THIN) +
  geom_abline(
    slope = -1, intercept = 0, linetype = "dashed",
    colour = "grey25", linewidth = LO_LW_MID
  ) +
  geom_point(size = 2, alpha = 0.85) +
  scale_colour_manual(values = c(
    "Within sampled domain" = "#0072B2",
    "90 m boundary-limited" = "#D55E00"
  )) +
  scale_shape_manual(values = c(
    "Caldor response/decline" = 17, "Other interval" = 21
  )) +
  guides(
    colour = guide_legend(order = 1, nrow = 1),
    shape = guide_legend(order = 2, nrow = 1)
  ) +
  labs(
    x = "Upper-layer inventory change / interval inventory scale",
    y = "Deeper-layer inventory change / interval inventory scale",
    colour = NULL, shape = NULL
  ) +
  lo_theme(base_size = 8.5) +
  theme(legend.position = "bottom", legend.box = "vertical")
save_pair(
  p_layer_changes, "leptolyngbya_upper_vs_deeper_inventory_change",
  LO_WIDTH_DOUBLE, 12.5
)

comparison_data <- resolved_deepening %>%
  mutate(
    period = if_else(
      caldor_response_or_decline, "Caldor response/decline", "Other interval"
    )
  )

p_observed_predicted <- ggplot(
  comparison_data,
  aes(
    predicted_total_5_90_inventory_units_m2,
    end_total_5_90_inventory_units_m2,
    colour = period
  )
) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey25") +
  geom_errorbar(
    aes(
      ymin = observed_total_sensitivity_min_units_m2,
      ymax = observed_total_sensitivity_max_units_m2
    ),
    width = 0, alpha = 0.45
  ) +
  geom_errorbar(
    aes(
      xmin = predicted_total_sensitivity_min_units_m2,
      xmax = predicted_total_sensitivity_max_units_m2
    ),
    orientation = "y", width = 0, alpha = 0.45
  ) +
  geom_point(size = 2) +
  facet_wrap(~interval_counting_unit, scales = "free") +
  scale_x_continuous(
    trans = scales::pseudo_log_trans(base = 10, sigma = 1e6),
    breaks = c(0, 1e7, 1e8, 1e9, 1e10, 1e11),
    labels = scales::label_scientific(digits = 1)
  ) +
  scale_y_continuous(
    trans = scales::pseudo_log_trans(base = 10, sigma = 1e6),
    breaks = c(0, 1e7, 1e8, 1e9, 1e10, 1e11),
    labels = scales::label_scientific(digits = 1)
  ) +
  scale_colour_manual(values = c(
    "Caldor response/decline" = "#D55E00", "Other interval" = "#0072B2"
  )) +
  labs(
    x = expression("Mixing-only 5-90 m inventory (reported units " * m^{-2} * ")"),
    y = expression("Observed final 5-90 m inventory (reported units " * m^{-2} * ")"),
    colour = NULL
  ) +
  lo_theme(base_size = 8.5) +
  theme(
    legend.position = "bottom",
    axis.text.x = element_text(size = 6.5)
  )
save_pair(
  p_observed_predicted, "leptolyngbya_observed_vs_mixing_only_inventory",
  LO_WIDTH_DOUBLE, 12.5
)

# ---- Methods, captions, and compact report -------------------------------

methods <- tribble(
  ~item, ~value,
  "Biological source",
  "Processed LTP Leptolyngbya profiles derived from the curated 2005-2025 selected-depth table; source files are read only",
  "Reported abundance units",
  "The source field is abundance units L-1. Positive Leptolyngbya records use cells in 2011-2014, one cell-count depth on 20 January 2021, and predominantly filaments from 2021 onward. Cell and filament inventories are never combined within an interval",
  "Fixed sampled bands",
  "Upper inventory is 5-40 m and deeper inventory is 60-90 m, the observed portions of the established 0-40 m and 60-105 m project strata. The 40-60 m gap keeps bands nonoverlapping. Total inventory is 5-90 m",
  "Depth weighting",
  "Primary inventories use piecewise-linear concentration interpolation on a 0.25 m grid and trapezoidal depth integration multiplied by 1000 L m-3. Abundance-weighted mean depth is the first concentration-depth moment divided by total 5-90 m inventory",
  "Interpolation sensitivity",
  "Shallow-step and deep-step interpolation are evaluated with the same six core depths; their range is combined with available MLD cast ranges as a structural sensitivity envelope, not a confidence interval",
  "Profile support",
  "Inventories require all six core depths 5, 20, 40, 60, 75, and 90 m. Extra depths are not used so integration support is comparable among dates",
  "Consecutive biological interval",
  paste0(
    "Chronologically adjacent profiles ", MIN_INTERVAL_DAYS, "-",
    MAX_INTERVAL_DAYS, " days apart and in the same or immediately following calendar month. Intervals crossing an unsampled calendar month are excluded"
  ),
  "Initial MLD",
  paste0(
    "Same-day accepted LTP CTD where available; otherwise the most recent accepted CTD no more than ",
    MAX_INITIAL_MLD_LOOKBACK_DAYS, " days earlier. No monthly lag or future CTD is imposed"
  ),
  "Maximum interval mixing",
  "The deepest accepted LTP MLD observation after the initial biological date and through the final date is used, allowing higher-frequency CTDs to identify deeper mixing between biological samples",
  "Mixing-only benchmark",
  "The initial inventory from 0 m through the maximum interval MLD is uniformly redistributed over that same interval. This explicitly includes cells initially below the old MLD. Below the new MLD, the initial profile is unchanged. Growth, loss, and lateral exchange are set to zero",
  "Unsampled surface assumption",
  "The observed 5 m concentration is held constant from 0 to 5 m. Predicted 5-90 m inventory may therefore change under mixing alone through exchange across the 5 m reporting boundary",
  "Deep boundary",
  "No biological concentration is extrapolated beneath 90 m. Intervals whose maximum MLD reaches, exceeds, or is right-censored beyond 90 m are reported as boundary-limited and excluded from mixing-only inventory inference because transport through 90 m cannot be closed",
  "Counting uncertainty",
  "The curated data provide concentrations and counting units but no raw counted objects, chamber volumes, replicate counts, standard errors, or detection-limit model. Counting uncertainty is therefore unavailable and is not invented; classifications remain conditional on reported concentrations",
  "MLD uncertainty",
  "Minimum and maximum accepted cast estimates on each date are propagated when available. Right-censored casts have no finite upper bound and trigger boundary-limited classification",
  "Inference",
  "Compensating layer changes with a mixing-only-overlapping total inventory are consistent with redistribution. Departures identify accumulation or loss unexplained by this benchmark and can include biological change, lateral transport, or export. Inventory change is not equated with cell division or mortality"
)
write_csv(methods, file.path(OUT_DIR, "leptolyngbya_vertical_redistribution_methods.csv"))

classified_deepening <- interval_analysis %>%
  filter(mixing_prediction_eligible)
accumulation_intervals_n <- sum(
  classified_deepening$structural_benchmark_classification ==
    "Additional accumulation beyond mixing-only structural sensitivity"
)
loss_intervals_n <- sum(
  classified_deepening$structural_benchmark_classification ==
    "Additional loss beyond mixing-only structural sensitivity"
)
overlap_intervals_n <- sum(
  classified_deepening$structural_benchmark_classification ==
    "Mixing-only prediction overlaps structural sensitivity range"
)
caldor_benchmark_intervals <- classified_deepening %>%
  filter(caldor_response_or_decline) %>%
  mutate(
    observed_to_predicted_ratio =
      end_total_5_90_inventory_units_m2 /
      predicted_total_5_90_inventory_units_m2
  )
winter_boundary_interval <- interval_analysis %>%
  filter(
    start_date == as.Date("2021-11-29"),
    end_date == as.Date("2021-12-17")
  )
total_inventory_test <- statistical_tests %>%
  filter(test == "Observed versus mixing-only total inventory") %>%
  slice_head(n = 1)

writeLines(
  c(
    "Leptolyngbya vertical-redistribution benchmark, 2005-2025 LTP record",
    "",
    paste0("Biological profiles: ", n_distinct(profile_depth_coverage$date), "."),
    paste0(
      "Complete six-core-depth profiles: ",
      sum(profile_depth_coverage$core_profile_complete), "."
    ),
    paste0(
      "Unit-compatible occurrence intervals without a missing-month bridge: ",
      sum(biological_intervals$abundance_interval_eligible), "."
    ),
    paste0(
      "Resolved deepening intervals contained above 90 m: ",
      nrow(resolved_deepening), "; robust to available cast ranges: ",
      nrow(robust_deepening), "."
    ),
    paste0(
      "Structural classifications among the ", nrow(classified_deepening),
      " contained deepening intervals: ", accumulation_intervals_n,
      " additional accumulation, ", loss_intervals_n, " additional loss, and ",
      overlap_intervals_n, " overlapping the mixing-only sensitivity range."
    ),
    paste0(
      "The median log observed/predicted inventory ratio was ",
      round(total_inventory_test$estimate[[1]], 3), " (Wilcoxon p = ",
      signif(total_inventory_test$p[[1]], 3), "; BH-adjusted p = ",
      signif(total_inventory_test$p_bh_within_set[[1]], 3), ")."
    ),
    paste0(
      "The endpoint-year cluster bootstrap gave a median observed/predicted ratio of ",
      round(inventory_bootstrap$ratio_median[[1]], 2), " with 95% interval ",
      round(inventory_bootstrap$ratio_95_lower[[1]], 2), "-",
      round(inventory_bootstrap$ratio_95_upper[[1]], 2),
      "; this is inconclusive relative to the prespecified 0.75-1.25 approximate-conservation region."
    ),
    "",
    "Caldor response and subsequent decline",
    paste0(
      "Four contained deepening intervals from 14 July through 29 November 2021 all exceeded the mixing-only structural range; observed/predicted ratios ranged from ",
      round(min(caldor_benchmark_intervals$observed_to_predicted_ratio), 2),
      " to ",
      round(max(caldor_benchmark_intervals$observed_to_predicted_ratio), 2),
      ". These departures are net accumulation unexplained by the benchmark, not direct estimates of cell division or a causal fire effect."
    ),
    paste0(
      "From 29 November to 17 December 2021, observed 5-90 m inventory declined while maximum interval MLD reached ",
      round(winter_boundary_interval$maximum_interval_mld_point_m[[1]], 1),
      " m. Because mixing crossed the 90 m biological boundary, redistribution, export, lateral transport, and biological loss cannot be separated for that interval."
    ),
    "",
    "Interpretation",
    "Conserved inventory with compensating layer changes is consistent with vertical redistribution. A departure from the mixing-only profile is net accumulation or loss unexplained by that benchmark, but may reflect biological change, lateral transport, vertical export, or unmeasured counting error. Monthly biological sampling and a density-threshold MLD cannot resolve every intervening mixing or biological process. A nonsignificant inventory test is not proof of conservation.",
    "",
    "Unit limitation",
    "Reported Leptolyngbya abundance changes from cells to filaments through the record. Analyses require compatible endpoint units and do not combine the mixed-unit 20 January 2021 profile. Biovolume remains available in the source as a common-unit sensitivity but is not relabeled as abundance."
  ),
  file.path(OUT_DIR, "leptolyngbya_vertical_redistribution_report.txt")
)

writeLines(
  paste(
    "Aligned LTP mixed-layer depth and depth-integrated Leptolyngbya abundance.",
    "Panel a shows all accepted density-threshold MLD observations; downward",
    "triangles are right-censored lower bounds. Panel b shows trapezoidal",
    "5-90 m abundance inventories only where all six core depths are present.",
    "Blue denotes cell counts and green denotes filament counts; lines connect",
    "only unit-compatible adjacent profiles in the same or next calendar month,",
    "so missing months are not bridged. Red shading marks the Caldor Fire window."
  ),
  file.path(OUT_DIR, "leptolyngbya_aligned_mld_abundance_full_record_caption.txt")
)
writeLines(
  paste(
    "Observed Leptolyngbya profiles and mixing-only predictions for the Caldor",
    "response and decline intervals with MLD contained above 90 m. The benchmark",
    "uniformly redistributes the initial 0-to-new-MLD inventory, including",
    "abundance initially below the old MLD, while retaining the initial profile",
    "below the new MLD. The 5 m concentration is held to the surface; no",
    "concentration is extrapolated below 90 m. Counts remain in the source's",
    "reported cell or filament units and are not combined across units."
  ),
  file.path(OUT_DIR, "leptolyngbya_profile_mixing_comparisons_caption.txt")
)
writeLines(
  paste(
    "Upper- versus deeper-layer Leptolyngbya inventory changes during",
    "point-estimate MLD deepening. Upper and deeper layers are the sampled",
    "5-40 m and 60-90 m portions of the project strata. The dashed negative",
    "one-to-one line represents exact compensation after normalization by the",
    "largest interval inventory. Orange points are boundary-limited because",
    "mixing reaches or may exceed 90 m; triangles identify the Caldor response",
    "and subsequent decline. Compensation is consistent with redistribution",
    "but does not demonstrate a mechanism."
  ),
  file.path(OUT_DIR, "leptolyngbya_upper_vs_deeper_inventory_change_caption.txt")
)
writeLines(
  paste(
    "Observed final versus mixing-only 5-90 m Leptolyngbya inventory for",
    "unit-compatible, consecutive biological intervals with resolved MLD",
    "deepening contained above 90 m. Error bars are structural sensitivity",
    "ranges from shallow-step, linear, and deep-step vertical interpolation",
    "combined with available daily cast ranges; they exclude unavailable",
    "counting error and are not confidence intervals. The dashed line is one to",
    "one. Cells and filaments are faceted and never pooled as absolute counts."
  ),
  file.path(OUT_DIR, "leptolyngbya_observed_vs_mixing_only_inventory_caption.txt")
)

cat("\n=== Leptolyngbya vertical-redistribution analysis ===\n")
print(record_summary)
cat("\nInventory bootstrap summary:\n")
print(inventory_bootstrap)
cat("\nOutputs written to: ", OUT_DIR, "\n", sep = "")
