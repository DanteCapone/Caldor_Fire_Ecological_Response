# =============================================================================
# Seasonal physical opportunity window for Leptolyngbya in Lake Tahoe
#
# Purpose
#   Quantify observation-bounded autumn physical transitions independently of
#   Leptolyngbya, compare the 2011 and 2021 occurrences, and test simple
#   descriptive associations between interval-specific abundance change and
#   physical conditions. This is an observational single-lake analysis. It
#   does not identify mixing as a cause of population mortality.
#
# Run from the repository root:
#   Rscript scripts/leptolyngbya_seasonal_opportunity.R
#
# Important data choices
#   * LTP mixed-layer depth (MLD) uses the corrected surface-referenced
#     TEOS-10 +0.1 kg m^-3 density threshold. Right-censored casts remain
#     lower bounds and are never treated as exact MLD values.
#   * Schmidt stability is the whole-lake MLTP metric (J m^-2) requiring a
#     profile at least 400 m deep. It is not station-aligned with LTP biology.
#   * Abundance inventories use the audited fixed 5, 20, 40, 60, 75, and 90 m
#     LTP profiles. Counts are cells in 2011 and filaments in 2021-2022, so
#     raw magnitudes are not compared across occurrences.
#   * Log rates require positive inventories at both endpoints. No pseudocount
#     is used, and every excluded interval is exported with its reason.
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(mgcv)
  library(patchwork)
  library(ragg)
})

# ---- Paths and fixed analysis choices ---------------------------------------

LTP_MLD_FILE <- file.path(
  "data", "processed", "ctd",
  "ltp_mixed_layer_depth_density_2005_2025.csv"
)
LTP_MLD_CAST_FILE <- file.path(
  "data", "processed", "ctd",
  "ltp_mixed_layer_depth_density_casts_2005_2025.csv"
)
MLTP_MLD_FILE <- file.path(
  "data", "processed", "ctd",
  "mltp_mixed_layer_depth_density_2005_2025.csv"
)
SCHMIDT_FILE <- file.path(
  "data", "processed", "ctd",
  "mltp_schmidt_stability_2005_2025.csv"
)
LEGACY_MLD_FILE <- file.path(
  "data", "processed", "mltp_mixed_layer_depth_density_2005_2025.csv"
)
PROFILE_METRICS_FILE <- file.path(
  "figures", "supplemental", "leptolyngbya_vertical_redistribution",
  "leptolyngbya_profile_metrics.csv"
)
PROFILE_INTERPOLATION_SENSITIVITY_FILE <- file.path(
  "figures", "supplemental", "leptolyngbya_vertical_redistribution",
  "leptolyngbya_profile_metrics_interpolation_sensitivity.csv"
)
PHYTO_FILE <- file.path(
  "data", "lake_environmental_data", "phytoplankton",
  "caldor_fire_phytoplankton_LTP_2005_2025_selected_depths.csv"
)
SMOKE_SUPPORT_FILE <- file.path(
  "data", "processed", "leptolyngbya_smoke_amplification",
  "daily_smoke_observation_support.csv"
)
CTD_INFO_FILE <- file.path(
  "data", "lake_environmental_data", "ctd", "ctd_casts",
  "ctd_info_2005_2025.csv"
)
EXISTING_GAM_FILE <- file.path(
  "figures", "supplemental", "leptolyngbya_gam_winter_destabilization",
  "leptolyngbya_gam_transition_summary.csv"
)

DATA_OUT_DIR <- file.path(
  "data", "processed", "leptolyngbya_seasonal_opportunity"
)
FIGURE_OUT_DIR <- file.path(
  "figures", "supplemental", "leptolyngbya_seasonal_opportunity"
)
dir.create(DATA_OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIGURE_OUT_DIR, recursive = TRUE, showWarnings = FALSE)

required_inputs <- c(
  LTP_MLD_FILE, LTP_MLD_CAST_FILE, MLTP_MLD_FILE, SCHMIDT_FILE,
  PROFILE_METRICS_FILE, PROFILE_INTERPOLATION_SENSITIVITY_FILE, PHYTO_FILE,
  SMOKE_SUPPORT_FILE, CTD_INFO_FILE
)
missing_inputs <- required_inputs[!file.exists(required_inputs)]
if (length(missing_inputs) > 0L) {
  stop("Missing required input(s): ", paste(missing_inputs, collapse = ", "))
}

FIRE_START <- as.Date("2021-08-14")
FIRE_END <- as.Date("2021-10-21")
SEASON_YEARS <- 2005:2025
MLD_THRESHOLDS_M <- c(20, 30, 40, 90)
PHYSICAL_MATCH_TOLERANCE_DAYS <- 14L
GAM_SIMULATIONS <- 4000L
GAM_SEED <- 20260919L
FIGURE_WIDTH_CM <- 17.8
FIGURE_HEIGHT_CM <- 22
FIGURE_DPI <- 600
FONT_FAMILY <- "Times New Roman"

COL_MLD <- "#D55E00"
COL_STABILITY <- "#6A3D9A"
COL_TOTAL <- "#0072B2"
COL_UPPER <- "#6BAED6"
COL_DEEP <- "#08519C"
COL_FIRE <- "firebrick"

date_na <- function() as.Date(NA)

season_date <- function(year, month_day) {
  as.Date(sprintf("%04d-%s", as.integer(year), month_day))
}

season_bounds <- function(year) {
  tibble(
    season_year = as.integer(year),
    seasonal_max_start = season_date(year, "06-01"),
    transition_search_start = season_date(year, "07-01"),
    season_end = season_date(year + 1L, "03-31")
  )
}

aicc <- function(model) {
  n <- stats::nobs(model)
  k <- length(stats::coef(model)) + 1L
  if (!is.finite(n) || n <= k + 1L) return(NA_real_)
  stats::AIC(model) + 2 * k * (k + 1) / (n - k - 1)
}

save_figure_pair <- function(plot, stem, width_cm, height_cm) {
  png_path <- file.path(FIGURE_OUT_DIR, paste0(stem, ".png"))
  pdf_path <- file.path(FIGURE_OUT_DIR, paste0(stem, ".pdf"))
  ragg::agg_png(
    png_path, width = width_cm, height = height_cm, units = "cm",
    res = FIGURE_DPI, background = "white"
  )
  print(plot)
  grDevices::dev.off()
  ggsave(
    pdf_path, plot, width = width_cm, height = height_cm, units = "cm",
    device = grDevices::cairo_pdf, family = FONT_FAMILY
  )
  invisible(c(png_path, pdf_path))
}

window_theme <- function(base_size = 8.5) {
  theme_bw(base_size = base_size, base_family = FONT_FAMILY) +
    theme(
      text = element_text(family = FONT_FAMILY),
      axis.text = element_text(size = 8, colour = "black"),
      axis.title = element_text(size = 8.5),
      strip.text = element_text(size = 8.5, face = "bold"),
      strip.background = element_rect(fill = "#F2F2F2", colour = "grey70"),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#E8E8E8", linewidth = 0.25),
      legend.position = "bottom",
      legend.title = element_text(size = 8, face = "bold"),
      legend.text = element_text(size = 8),
      plot.tag = element_text(size = 9, face = "bold"),
      plot.tag.position = "topleft",
      plot.margin = margin(3, 4, 3, 4, unit = "mm")
    )
}

# ---- Physical observations --------------------------------------------------

read_mld <- function(path, station_code, raw_station_label) {
  read_csv(path, show_col_types = FALSE) %>%
    transmute(
      date = as.Date(date),
      station = station_code,
      raw_station_label = raw_station_label,
      mld_exact_m = as.numeric(mixed_layer_depth_m),
      mld_lower_bound_m = as.numeric(mixed_layer_depth_lower_bound_m),
      mld_censored = as.logical(mld_censored_below_profile),
      maximum_profile_depth_m = as.numeric(maximum_profile_depth_m),
      n_casts = as.integer(n_casts),
      n_resolved_casts = as.integer(n_resolved_casts),
      n_censored_casts = as.integer(n_censored_casts),
      mld_plot_m = coalesce(mld_exact_m, mld_lower_bound_m)
    ) %>%
    arrange(date)
}

mld_ltp <- read_mld(LTP_MLD_FILE, "LTP", "Index")
mld_mltp <- read_mld(MLTP_MLD_FILE, "MLTP", "Mid-lake")

schmidt <- read_csv(SCHMIDT_FILE, show_col_types = FALSE) %>%
  transmute(
    date = as.Date(date),
    station = "MLTP",
    raw_station_label = "Mid-lake",
    schmidt_j_m2 = as.numeric(schmidt_stability_j_m2),
    maximum_profile_depth_m = as.numeric(maximum_depth_m),
    deep_enough = as.logical(deep_enough)
  ) %>%
  filter(deep_enough, is.finite(schmidt_j_m2)) %>%
  group_by(date, station, raw_station_label) %>%
  summarise(
    schmidt_j_m2 = mean(schmidt_j_m2),
    maximum_profile_depth_m = max(maximum_profile_depth_m),
    n_casts = n(),
    .groups = "drop"
  ) %>%
  arrange(date)

transition_row <- function(
    season_year, definition_id, definition_label, analysis_role, metric,
    station, raw_station_label, units, threshold = NA_real_,
    status, last_preceding_date = date_na(),
    last_preceding_value = NA_real_, last_preceding_censored = NA,
    first_indicating_date = date_na(), first_indicating_value = NA_real_,
    first_indicating_censored = NA, confirmation_date = date_na(),
    confirmation_value = NA_real_, seasonal_max_date = date_na(),
    seasonal_max_value = NA_real_, observations_n = NA_integer_,
    observed_start = date_na(), observed_end = date_na(),
    definition_detail) {
  tibble(
    season_year = as.integer(season_year),
    definition_id = as.character(definition_id),
    definition_label = as.character(definition_label),
    analysis_role = as.character(analysis_role),
    metric = as.character(metric),
    station = as.character(station),
    raw_station_label = as.character(raw_station_label),
    units = as.character(units),
    threshold = as.numeric(threshold),
    status = as.character(status),
    last_observation_preceding_transition = as.Date(last_preceding_date),
    last_preceding_value = as.numeric(last_preceding_value),
    last_preceding_censored = as.logical(last_preceding_censored),
    first_observation_indicating_transition = as.Date(first_indicating_date),
    first_indicating_value = as.numeric(first_indicating_value),
    first_indicating_censored = as.logical(first_indicating_censored),
    confirmation_observation_date = as.Date(confirmation_date),
    confirmation_value = as.numeric(confirmation_value),
    seasonal_maximum_date = as.Date(seasonal_max_date),
    seasonal_maximum_value = as.numeric(seasonal_max_value),
    transition_interval_days = as.numeric(
      as.Date(first_indicating_date) - as.Date(last_preceding_date)
    ),
    observations_n = as.integer(observations_n),
    observed_start = as.Date(observed_start),
    observed_end = as.Date(observed_end),
    definition_detail = as.character(definition_detail)
  )
}

not_detected_status <- function(series, season_end) {
  record_end <- suppressWarnings(max(series$date, na.rm = TRUE))
  if (is.finite(as.numeric(record_end)) && record_end < season_end) {
    "not_detected_before_record_end"
  } else {
    "not_detected_in_observed_season"
  }
}

detect_sustained_transition <- function(
    series, year, direction = c("increase", "decrease"),
    definition_id, definition_label, metric, station, raw_station_label,
    units) {
  direction <- match.arg(direction)
  bounds <- season_bounds(year)
  d <- series %>%
    filter(
      date >= bounds$seasonal_max_start,
      date <= bounds$season_end
    ) %>%
    arrange(date)
  finite_dates <- d$date[is.finite(d$value)]
  obs_start <- if (length(finite_dates)) min(finite_dates) else date_na()
  obs_end <- if (length(finite_dates)) max(finite_dates) else date_na()
  candidate <- integer()
  if (nrow(d) >= 3L) {
    for (i in 2:(nrow(d) - 1L)) {
      vals <- d$value[(i - 1L):(i + 1L)]
      if (
        d$date[i] >= bounds$transition_search_start &&
        all(is.finite(vals))
      ) {
        changes <- diff(vals)
        directional <- if (direction == "increase") {
          all(changes > 0)
        } else {
          all(changes < 0)
        }
        if (directional) {
          candidate <- i
          break
        }
      }
    }
  }
  detail <- paste0(
    "First of two consecutive observed ",
    if_else(direction == "increase", "increases", "decreases"),
    " (three consecutive observations) on or after 1 July; no magnitude ",
    "cutoff and no temporal interpolation. Censored MLD cannot establish ",
    "a directional change."
  )
  if (!length(candidate)) {
    return(transition_row(
      year, definition_id, definition_label, "directional screening definition",
      metric, station, raw_station_label, units,
      status = not_detected_status(series, bounds$season_end),
      observations_n = sum(is.finite(d$value)),
      observed_start = obs_start, observed_end = obs_end,
      definition_detail = detail
    ))
  }
  i <- candidate
  transition_row(
    year, definition_id, definition_label, "directional screening definition",
    metric, station, raw_station_label, units, status = "bracketed",
    last_preceding_date = d$date[i - 1L],
    last_preceding_value = d$value[i - 1L],
    last_preceding_censored = d$censored[i - 1L],
    first_indicating_date = d$date[i],
    first_indicating_value = d$value[i],
    first_indicating_censored = d$censored[i],
    confirmation_date = d$date[i + 1L],
    confirmation_value = d$value[i + 1L],
    observations_n = sum(is.finite(d$value)),
    observed_start = obs_start, observed_end = obs_end,
    definition_detail = detail
  )
}

detect_mld_threshold <- function(
    series, year, threshold_m, station, raw_station_label) {
  bounds <- season_bounds(year)
  d <- series %>%
    filter(
      date >= bounds$transition_search_start,
      date <= bounds$season_end
    ) %>%
    arrange(date) %>%
    mutate(
      definitely_below = is.finite(mld_exact_m) & mld_exact_m < threshold_m,
      definitely_at_or_above =
        (is.finite(mld_exact_m) & mld_exact_m >= threshold_m) |
        (is.finite(mld_lower_bound_m) &
           mld_lower_bound_m >= threshold_m),
      reported_value = coalesce(mld_exact_m, mld_lower_bound_m)
    )
  finite_rows <- is.finite(d$reported_value)
  obs_start <- if (any(finite_rows)) min(d$date[finite_rows]) else date_na()
  obs_end <- if (any(finite_rows)) max(d$date[finite_rows]) else date_na()
  crossing_index <- which(d$definitely_at_or_above)
  crossing_index <- crossing_index[
    map_lgl(
      crossing_index,
      ~ any(d$definitely_below[seq_len(.x - 1L)], na.rm = TRUE)
    )
  ]
  detail <- paste0(
    "First observation at or above ", threshold_m,
    " m after a definitely resolved observation below it, searched from ",
    "1 July through 31 March. A right-censored lower bound at or above the ",
    "threshold proves that the threshold was reached but is not an exact MLD."
  )
  definition_id <- paste0("mld_", threshold_m, "m_", tolower(station))
  definition_label <- paste0(station, " MLD reaches ", threshold_m, " m")
  if (!length(crossing_index)) {
    status <- if (any(d$definitely_at_or_above, na.rm = TRUE)) {
      "threshold_met_without_observed_below_bracket"
    } else {
      not_detected_status(series, bounds$season_end)
    }
    return(transition_row(
      year, definition_id, definition_label, "threshold sensitivity",
      "mixed-layer depth", station, raw_station_label, "m",
      threshold = threshold_m, status = status,
      observations_n = sum(finite_rows),
      observed_start = obs_start, observed_end = obs_end,
      definition_detail = detail
    ))
  }
  first_index <- crossing_index[1]
  below_indices <- which(
    d$definitely_below & seq_len(nrow(d)) < first_index
  )
  last_index <- max(below_indices)
  transition_row(
    year, definition_id, definition_label, "threshold sensitivity",
    "mixed-layer depth", station, raw_station_label, "m",
    threshold = threshold_m, status = "bracketed",
    last_preceding_date = d$date[last_index],
    last_preceding_value = d$reported_value[last_index],
    last_preceding_censored = d$mld_censored[last_index],
    first_indicating_date = d$date[first_index],
    first_indicating_value = d$reported_value[first_index],
    first_indicating_censored = d$mld_censored[first_index],
    observations_n = sum(finite_rows),
    observed_start = obs_start, observed_end = obs_end,
    definition_detail = detail
  )
}

detect_schmidt_half_max <- function(series, year) {
  bounds <- season_bounds(year)
  maximum_window_end <- season_date(year, "10-31")
  d <- series %>%
    filter(
      date >= bounds$seasonal_max_start,
      date <= bounds$season_end,
      is.finite(value)
    ) %>%
    arrange(date)
  max_candidates <- d %>% filter(date <= maximum_window_end)
  detail <- paste(
    "First observed whole-lake Schmidt stability at or below 50% of the",
    "observed June-October seasonal maximum, after that maximum. The",
    "transition is bounded by the last preceding observation above the",
    "cutoff and the first observation at or below it; no date interpolation."
  )
  if (nrow(max_candidates) == 0L) {
    return(transition_row(
      year, "schmidt_below_50pct_mltp",
      "MLTP Schmidt stability below 50% of seasonal maximum",
      "threshold sensitivity", "Schmidt stability", "MLTP", "Mid-lake",
      "J m^-2", status = "seasonal_maximum_unavailable",
      observations_n = nrow(d),
      observed_start = if (nrow(d)) min(d$date) else date_na(),
      observed_end = if (nrow(d)) max(d$date) else date_na(),
      definition_detail = detail
    ))
  }
  max_row <- max_candidates %>%
    slice_max(value, n = 1, with_ties = FALSE)
  cutoff <- 0.5 * max_row$value
  after_max <- d %>% filter(date > max_row$date)
  first_below <- after_max %>%
    filter(value <= cutoff) %>%
    slice_head(n = 1)
  if (nrow(first_below) == 0L) {
    return(transition_row(
      year, "schmidt_below_50pct_mltp",
      "MLTP Schmidt stability below 50% of seasonal maximum",
      "threshold sensitivity", "Schmidt stability", "MLTP", "Mid-lake",
      "J m^-2", threshold = cutoff,
      status = not_detected_status(series, bounds$season_end),
      seasonal_max_date = max_row$date,
      seasonal_max_value = max_row$value,
      observations_n = nrow(d), observed_start = min(d$date),
      observed_end = max(d$date), definition_detail = detail
    ))
  }
  last_above <- d %>%
    filter(date < first_below$date, date >= max_row$date, value > cutoff) %>%
    slice_tail(n = 1)
  if (nrow(last_above) == 0L) {
    return(transition_row(
      year, "schmidt_below_50pct_mltp",
      "MLTP Schmidt stability below 50% of seasonal maximum",
      "threshold sensitivity", "Schmidt stability", "MLTP", "Mid-lake",
      "J m^-2", threshold = cutoff,
      status = "threshold_met_without_observed_above_bracket",
      first_indicating_date = first_below$date,
      first_indicating_value = first_below$value,
      first_indicating_censored = FALSE,
      seasonal_max_date = max_row$date,
      seasonal_max_value = max_row$value,
      observations_n = nrow(d), observed_start = min(d$date),
      observed_end = max(d$date), definition_detail = detail
    ))
  }
  transition_row(
    year, "schmidt_below_50pct_mltp",
    "MLTP Schmidt stability below 50% of seasonal maximum",
    "threshold sensitivity", "Schmidt stability", "MLTP", "Mid-lake",
    "J m^-2", threshold = cutoff, status = "bracketed",
    last_preceding_date = last_above$date,
    last_preceding_value = last_above$value,
    last_preceding_censored = FALSE,
    first_indicating_date = first_below$date,
    first_indicating_value = first_below$value,
    first_indicating_censored = FALSE,
    seasonal_max_date = max_row$date,
    seasonal_max_value = max_row$value,
    observations_n = nrow(d), observed_start = min(d$date),
    observed_end = max(d$date), definition_detail = detail
  )
}

mld_ltp_trend <- mld_ltp %>%
  transmute(date, value = mld_exact_m, censored = mld_censored)
mld_mltp_trend <- mld_mltp %>%
  transmute(date, value = mld_exact_m, censored = mld_censored)
schmidt_trend <- schmidt %>%
  transmute(date, value = schmidt_j_m2, censored = FALSE)

physical_transitions <- map_dfr(SEASON_YEARS, function(year) {
  bind_rows(
    detect_sustained_transition(
      mld_ltp_trend, year, direction = "increase",
      definition_id = "mld_sustained_ltp",
      definition_label = "LTP first post-July sustained MLD increase",
      metric = "mixed-layer depth", station = "LTP",
      raw_station_label = "Index", units = "m"
    ),
    detect_sustained_transition(
      mld_mltp_trend, year, direction = "increase",
      definition_id = "mld_sustained_mltp",
      definition_label = "MLTP first post-July sustained MLD increase",
      metric = "mixed-layer depth", station = "MLTP",
      raw_station_label = "Mid-lake", units = "m"
    ),
    detect_sustained_transition(
      schmidt_trend, year, direction = "decrease",
      definition_id = "schmidt_sustained_decline_mltp",
      definition_label = "MLTP first post-July sustained Schmidt decline",
      metric = "Schmidt stability", station = "MLTP",
      raw_station_label = "Mid-lake", units = "J m^-2"
    ),
    detect_schmidt_half_max(schmidt_trend, year),
    map_dfr(
      MLD_THRESHOLDS_M,
      ~ detect_mld_threshold(mld_ltp, year, .x, "LTP", "Index")
    ),
    map_dfr(
      MLD_THRESHOLDS_M,
      ~ detect_mld_threshold(mld_mltp, year, .x, "MLTP", "Mid-lake")
    )
  )
})

# ---- Disturbance-date scenarios and opportunity windows --------------------

smoke_support <- read_csv(SMOKE_SUPPORT_FILE, show_col_types = FALSE) %>%
  mutate(date = as.Date(date))

first_qualified_smoke <- smoke_support %>%
  filter(
    date >= FIRE_START, date <= FIRE_END,
    wildfire_smoke_day %in% TRUE,
    joint_observed %in% TRUE,
    pm25_observed_noninterpolated %in% TRUE
  ) %>%
  arrange(date) %>%
  slice_head(n = 1)

first_substantial_smoke <- smoke_support %>%
  filter(
    date >= FIRE_START, date <= FIRE_END,
    wildfire_medium_day %in% TRUE,
    joint_observed %in% TRUE,
    pm25_observed_noninterpolated %in% TRUE
  ) %>%
  arrange(date) %>%
  slice_head(n = 1)

if (nrow(first_qualified_smoke) != 1L || nrow(first_substantial_smoke) != 1L) {
  stop("Could not identify both requested observed 2021 smoke-onset dates.")
}

disturbance_scenarios <- tibble(
  season_year = SEASON_YEARS,
  disturbance_scenario = "hypothetical_14_august",
  disturbance_date = as.Date(sprintf("%04d-08-14", SEASON_YEARS)),
  disturbance_definition = "Hypothetical disturbance on 14 August"
) %>%
  bind_rows(
    tibble(
      season_year = 2021L,
      disturbance_scenario = "first_qualified_smoke_after_ignition",
      disturbance_date = first_qualified_smoke$date,
      disturbance_definition = paste(
        "First observed, non-interpolated day after ignition with NOAA HMS",
        "smoke over Lake Tahoe and PM2.5 >=9.1 ug m^-3"
      )
    ),
    tibble(
      season_year = 2021L,
      disturbance_scenario = "first_substantial_smoke_after_ignition",
      disturbance_date = first_substantial_smoke$date,
      disturbance_definition = paste(
        "First observed, non-interpolated day after ignition in the existing",
        ">=35.5 ug m^-3 category with NOAA HMS smoke over Lake Tahoe"
      )
    )
  )

physical_opportunity_windows <- physical_transitions %>%
  left_join(disturbance_scenarios, by = "season_year", relationship = "many-to-many") %>%
  mutate(
    opportunity_window_lower_days = as.numeric(
      last_observation_preceding_transition - disturbance_date
    ),
    opportunity_window_upper_days = as.numeric(
      first_observation_indicating_transition - disturbance_date
    ),
    descriptive_midpoint_days = rowMeans(
      cbind(opportunity_window_lower_days, opportunity_window_upper_days),
      na.rm = FALSE
    ),
    interval_interpretation = case_when(
      status != "bracketed" ~ "not estimated",
      opportunity_window_upper_days < 0 ~
        "physical transition preceded disturbance",
      opportunity_window_lower_days <= 0 &
        opportunity_window_upper_days >= 0 ~
        "physical transition interval straddled disturbance",
      TRUE ~ "physical transition followed disturbance"
    ),
    date_precision = paste(
      "Observation-bounded interval; midpoint is descriptive only and is not",
      "an inferred daily transition date"
    )
  ) %>%
  arrange(season_year, disturbance_scenario, definition_id)

# ---- Input and corrected-MLD audits -----------------------------------------

profile_metrics <- read_csv(PROFILE_METRICS_FILE, show_col_types = FALSE) %>%
  mutate(date = as.Date(date)) %>%
  arrange(date)

profile_interpolation_sensitivity <- read_csv(
  PROFILE_INTERPOLATION_SENSITIVITY_FILE, show_col_types = FALSE
) %>%
  mutate(date = as.Date(date)) %>%
  arrange(interpolation_scheme, date)

phyto <- read_csv(PHYTO_FILE, show_col_types = FALSE) %>%
  mutate(date = as.Date(date), depth_num = as.numeric(depth_num))

lepto_source <- phyto %>%
  filter(taxon == "Leptolyngbya spp.")

input_audit <- bind_rows(
  tibble(
    input = "LTP corrected mixed-layer depth",
    station = "LTP", raw_station_label = "Index",
    date_start = min(mld_ltp$date), date_end = max(mld_ltp$date),
    records_n = nrow(mld_ltp), units = "m",
    temporal_resolution = paste0(
      "Irregular casts; median gap ",
      median(diff(mld_ltp$date)), " days"
    ),
    notes = paste(
      "Surface-referenced TEOS-10 density threshold +0.1 kg m^-3;",
      "resolved depths and right-censored lower bounds retained separately."
    )
  ),
  tibble(
    input = "MLTP corrected mixed-layer depth",
    station = "MLTP", raw_station_label = "Mid-lake",
    date_start = min(mld_mltp$date), date_end = max(mld_mltp$date),
    records_n = nrow(mld_mltp), units = "m",
    temporal_resolution = paste0(
      "Irregular casts; median gap ",
      median(diff(mld_mltp$date)), " days"
    ),
    notes = paste(
      "Same corrected threshold as LTP; used as a same-station sensitivity",
      "for MLTP Schmidt stability."
    )
  ),
  tibble(
    input = "MLTP whole-lake Schmidt stability",
    station = "MLTP", raw_station_label = "Mid-lake",
    date_start = min(schmidt$date), date_end = max(schmidt$date),
    records_n = nrow(schmidt), units = "J m^-2",
    temporal_resolution = paste0(
      "Irregular deep casts; median gap ",
      median(diff(schmidt$date)), " days"
    ),
    notes = paste(
      "Whole-lake Lake-Tools metric; qualifying profiles reach >=400 m;",
      "not station-aligned with LTP phytoplankton."
    )
  ),
  tibble(
    input = "LTP Leptolyngbya integrated-profile model input",
    station = "LTP", raw_station_label = "Index",
    date_start = min(profile_metrics$date),
    date_end = max(profile_metrics$date),
    records_n = nrow(profile_metrics), units = "reported units m^-2",
    temporal_resolution = paste0(
      "Irregular profiles; ",
      sum(profile_metrics$core_profile_complete %in% TRUE),
      " complete fixed-depth dates"
    ),
    notes = paste(
      "Actual biological model input: audited 5-90 m profile metrics at",
      "5, 20, 40, 60, 75, and 90 m. Includes explicit zero/incomplete dates;",
      "positive 2011-2014 values are cells and positive 2021-2025 values",
      "are filaments.",
      paste0(
        "Generated by R/internal/supporting/phytoplankton/",
        "leptolyngbya_vertical_redistribution.R."
      )
    )
  ),
  tibble(
    input = "LTP Leptolyngbya vertical-integration sensitivity",
    station = "LTP", raw_station_label = "Index",
    date_start = min(profile_interpolation_sensitivity$date),
    date_end = max(profile_interpolation_sensitivity$date),
    records_n = nrow(profile_interpolation_sensitivity),
    units = "reported units m^-2",
    temporal_resolution = paste0(
      n_distinct(profile_interpolation_sensitivity$date),
      " profile dates by three vertical-integration schemes"
    ),
    notes = paste(
      "Audits the primary piecewise-linear trapezoidal inventory against",
      "shallow-step and deep-step alternatives at the same six fixed depths;",
      "used to identify apparent-rate sign sensitivity."
    )
  ),
  tibble(
    input = "Raw LTP Leptolyngbya taxon-depth provenance",
    station = "LTP", raw_station_label = "Index",
    date_start = min(lepto_source$date), date_end = max(lepto_source$date),
    records_n = nrow(lepto_source), units = "reported units L^-1",
    temporal_resolution = paste0(
      "Irregular profiles at observed depths ",
      paste(sort(unique(lepto_source$depth_num)), collapse = ", "), " m"
    ),
    notes = paste(
      "Raw selected-depth records audited against the integrated-profile",
      "product; these raw-row counts are not the model sample size."
    )
  )
)

ltp_mld_casts <- read_csv(LTP_MLD_CAST_FILE, show_col_types = FALSE) %>%
  mutate(date = as.Date(date))

ctd_info <- read_csv(
  CTD_INFO_FILE,
  col_select = c(
    CTD_ID, Event_ID, Station_ID, Date_Time_Local, Instrument, Duplicate,
    Flag, Max_Pressure, Depth_Flag, Temperature_Flag, Conductivity_Flag,
    Density_Flag
  ),
  show_col_types = FALSE
)

ctd_2021_2022_mld_audit <- ltp_mld_casts %>%
  filter(date >= as.Date("2021-07-01"), date <= as.Date("2022-01-31")) %>%
  left_join(ctd_info, by = c("CTD_ID", "Event_ID", "Instrument")) %>%
  transmute(
    date, CTD_ID, Event_ID, analysis_station = "LTP",
    raw_station_label = Station_ID, Instrument,
    mixed_layer_depth_m = as.numeric(mixed_layer_depth_m),
    mixed_layer_depth_lower_bound_m =
      as.numeric(mixed_layer_depth_lower_bound_m),
    mld_censored_below_profile = as.logical(mld_censored_below_profile),
    processed_maximum_profile_depth_m = as.numeric(maximum_profile_depth_m),
    raw_max_pressure_dbar = as.numeric(Max_Pressure),
    surface_reference_density_kg_m3 =
      as.numeric(surface_reference_density_kg_m3),
    accepted_cast_flag = as.integer(Flag),
    duplicate = as.integer(Duplicate),
    depth_flag = as.integer(Depth_Flag),
    temperature_flag = as.integer(Temperature_Flag),
    conductivity_flag = as.integer(Conductivity_Flag),
    source = "final assembled CTD downcast and corrected MLD product"
  )

legacy_corrected_mld_audit <- tibble()
if (file.exists(LEGACY_MLD_FILE)) {
  legacy_mld <- read_csv(LEGACY_MLD_FILE, show_col_types = FALSE) %>%
    transmute(date = as.Date(date), legacy_mld_m = as.numeric(mld_m))
  legacy_corrected_mld_audit <- legacy_mld %>%
    filter(date >= as.Date("2021-06-01"), date <= as.Date("2022-02-28")) %>%
    full_join(
      mld_mltp %>%
        filter(date >= as.Date("2021-06-01"), date <= as.Date("2022-02-28")) %>%
        transmute(
          date, corrected_mltp_mld_m = mld_exact_m,
          corrected_mltp_lower_bound_m = mld_lower_bound_m,
          corrected_mltp_censored = mld_censored
        ),
      by = "date"
    ) %>%
    arrange(date) %>%
    mutate(
      legacy_status = paste(
        "Archived in-situ-density calculation; not used because hydrostatic",
        "compressibility can create shallow crossings and no-crossing casts",
        "were dropped."
      ),
      corrected_status = paste(
        "Surface-referenced TEOS-10 +0.1 kg m^-3 threshold with explicit",
        "right censoring; used in this analysis."
      )
    )
}

# ---- Biological profiles and exact log rates -------------------------------

occurrence_windows <- tribble(
  ~occurrence_year, ~occurrence_label, ~occurrence_start, ~occurrence_end,
  ~expected_positive_unit,
  2011L, "2011 occurrence", as.Date("2011-01-01"),
  as.Date("2012-06-30"), "cell",
  2021L, "2021 occurrence", as.Date("2021-04-01"),
  as.Date("2022-06-30"), "filament"
)

occurrence_profiles <- map_dfr(seq_len(nrow(occurrence_windows)), function(i) {
  w <- occurrence_windows[i, ]
  profile_metrics %>%
    filter(date >= w$occurrence_start, date <= w$occurrence_end) %>%
    mutate(
      occurrence_year = w$occurrence_year,
      occurrence_label = w$occurrence_label,
      expected_positive_unit = w$expected_positive_unit
    )
}) %>%
  arrange(occurrence_year, date)

growth_intervals <- occurrence_profiles %>%
  group_by(occurrence_year, occurrence_label, expected_positive_unit) %>%
  arrange(date, .by_group = TRUE) %>%
  transmute(
    interval_start_date = date,
    interval_end_date = lead(date),
    elapsed_days = as.numeric(lead(date) - date),
    start_inventory_units_m2 = total_5_90_inventory_units_m2,
    end_inventory_units_m2 = lead(total_5_90_inventory_units_m2),
    start_profile_complete = core_profile_complete,
    end_profile_complete = lead(core_profile_complete),
    start_counting_unit = profile_counting_unit,
    end_counting_unit = lead(profile_counting_unit)
  ) %>%
  filter(!is.na(interval_end_date)) %>%
  mutate(
    units_compatible =
      start_counting_unit == expected_positive_unit &
      end_counting_unit == expected_positive_unit,
    exclusion_reason = case_when(
      !start_profile_complete & !end_profile_complete ~
        "both endpoint profiles incomplete",
      !start_profile_complete ~ "start profile incomplete",
      !end_profile_complete ~ "end profile incomplete",
      !is.finite(start_inventory_units_m2) &
        !is.finite(end_inventory_units_m2) ~
        "both endpoint inventories missing",
      !is.finite(start_inventory_units_m2) ~ "start inventory missing",
      !is.finite(end_inventory_units_m2) ~ "end inventory missing",
      start_inventory_units_m2 <= 0 &
        end_inventory_units_m2 <= 0 ~
        "both endpoint inventories nonpositive",
      start_inventory_units_m2 <= 0 ~
        "start inventory nonpositive; log rate undefined",
      end_inventory_units_m2 <= 0 ~
        "end inventory nonpositive; log rate undefined",
      !units_compatible ~ "endpoint counting units incompatible",
      !is.finite(elapsed_days) | elapsed_days <= 0 ~
        "nonpositive elapsed time",
      TRUE ~ NA_character_
    ),
    rate_included = is.na(exclusion_reason),
    apparent_net_rate_ln_per_day = if_else(
      rate_included,
      (log(end_inventory_units_m2) - log(start_inventory_units_m2)) /
        elapsed_days,
      NA_real_
    ),
    observed_change = case_when(
      !rate_included ~ "excluded",
      apparent_net_rate_ln_per_day > 0 ~ "accumulation",
      apparent_net_rate_ln_per_day < 0 ~ "decline",
      TRUE ~ "no change"
    ),
    interval_midpoint_date = interval_start_date +
      floor(elapsed_days / 2)
  ) %>%
  ungroup()

nearest_observation <- function(series, target_date, tolerance_days) {
  candidates <- series %>%
    filter(is.finite(value)) %>%
    mutate(
      signed_gap_days = as.numeric(date - target_date),
      absolute_gap_days = abs(signed_gap_days)
    ) %>%
    filter(absolute_gap_days <= tolerance_days) %>%
    arrange(absolute_gap_days, signed_gap_days > 0, date)
  if (nrow(candidates) == 0L) {
    return(tibble(
      matched_date = date_na(), matched_value = NA_real_,
      signed_gap_days = NA_real_
    ))
  }
  candidates %>%
    slice_head(n = 1) %>%
    transmute(
      matched_date = date, matched_value = value, signed_gap_days
    )
}

preceding_observation <- function(series, target_date, tolerance_days) {
  candidates <- series %>%
    filter(is.finite(value), date <= target_date) %>%
    mutate(gap_days = as.numeric(target_date - date)) %>%
    filter(gap_days <= tolerance_days) %>%
    arrange(gap_days, desc(date))
  if (nrow(candidates) == 0L) {
    return(tibble(
      matched_date = date_na(), matched_value = NA_real_, gap_days = NA_real_
    ))
  }
  candidates %>%
    slice_head(n = 1) %>%
    transmute(matched_date = date, matched_value = value, gap_days)
}

summarise_physical_interval <- function(
    start_date, end_date, series, prefix, tolerance_days) {
  inside <- series %>%
    filter(date > start_date, date <= end_date, is.finite(value)) %>%
    arrange(date)
  start_match <- nearest_observation(series, start_date, tolerance_days)
  end_match <- nearest_observation(series, end_date, tolerance_days)
  preceding_start_match <- preceding_observation(
    series, start_date, tolerance_days
  )
  change_value <- if (
    is.finite(start_match$matched_value) &&
    is.finite(end_match$matched_value) &&
    start_match$matched_date != end_match$matched_date
  ) {
    end_match$matched_value - start_match$matched_value
  } else {
    NA_real_
  }
  tibble(
    "{prefix}_interval_observations_n" := nrow(inside),
    "{prefix}_interval_mean" :=
      if (nrow(inside)) mean(inside$value) else NA_real_,
    "{prefix}_interval_first_date" :=
      if (nrow(inside)) min(inside$date) else date_na(),
    "{prefix}_interval_last_date" :=
      if (nrow(inside)) max(inside$date) else date_na(),
    "{prefix}_start_match_date" := start_match$matched_date,
    "{prefix}_start_match_value" := start_match$matched_value,
    "{prefix}_start_match_signed_gap_days" := start_match$signed_gap_days,
    "{prefix}_preceding_start_date" := preceding_start_match$matched_date,
    "{prefix}_preceding_start_value" := preceding_start_match$matched_value,
    "{prefix}_preceding_start_gap_days" := preceding_start_match$gap_days,
    "{prefix}_end_match_date" := end_match$matched_date,
    "{prefix}_end_match_value" := end_match$matched_value,
    "{prefix}_end_match_signed_gap_days" := end_match$signed_gap_days,
    "{prefix}_matched_change" := change_value
  )
}

mld_exact_series <- mld_ltp %>%
  transmute(date, value = mld_exact_m)
schmidt_series <- schmidt %>%
  transmute(date, value = schmidt_j_m2)

physical_match_audit <- pmap_dfr(
  growth_intervals %>%
    select(occurrence_year, interval_start_date, interval_end_date),
  function(occurrence_year, interval_start_date, interval_end_date) {
    mld_summary <- summarise_physical_interval(
      interval_start_date, interval_end_date, mld_exact_series, "mld",
      PHYSICAL_MATCH_TOLERANCE_DAYS
    )
    schmidt_summary <- summarise_physical_interval(
      interval_start_date, interval_end_date, schmidt_series, "schmidt",
      PHYSICAL_MATCH_TOLERANCE_DAYS
    )
    interval_mld <- mld_ltp %>%
      filter(date >= interval_start_date, date <= interval_end_date) %>%
      mutate(known_minimum_mld_m = coalesce(mld_exact_m, mld_lower_bound_m))
    tibble(
      occurrence_year = occurrence_year,
      interval_start_date = interval_start_date,
      interval_end_date = interval_end_date
    ) %>%
      bind_cols(mld_summary, schmidt_summary) %>%
      mutate(
        maximum_known_interval_mld_m = if (
          any(is.finite(interval_mld$known_minimum_mld_m))
        ) {
          max(interval_mld$known_minimum_mld_m, na.rm = TRUE)
        } else {
          NA_real_
        },
        any_interval_mld_censored =
          any(interval_mld$mld_censored %in% TRUE),
        mld_reached_or_exceeded_90_m =
          is.finite(maximum_known_interval_mld_m) &
          maximum_known_interval_mld_m >= 90,
        match_rule = paste0(
          "Interval means use observed values in (start, end]. Changes use ",
          "nearest observations within ", PHYSICAL_MATCH_TOLERANCE_DAYS,
          " d of each endpoint; signed date offsets are retained and no ",
          "physical values are interpolated. Preceding-start sensitivities use ",
          "the latest observation on or before the start within the same ",
          PHYSICAL_MATCH_TOLERANCE_DAYS,
          "-d tolerance. Boundary checks use [start, end]."
        )
      )
  }
)

growth_intervals <- growth_intervals %>%
  left_join(
    physical_match_audit,
    by = c("occurrence_year", "interval_start_date", "interval_end_date")
  ) %>%
  rename(
    mld_interval_mean_m = mld_interval_mean,
    mld_change_m = mld_matched_change,
    schmidt_interval_mean_j_m2 = schmidt_interval_mean,
    schmidt_change_j_m2 = schmidt_matched_change,
    mld_preceding_start_m = mld_preceding_start_value,
    schmidt_preceding_start_j_m2 = schmidt_preceding_start_value
  ) %>%
  mutate(
    mld_deepening_m = mld_change_m,
    schmidt_decline_j_m2 = -schmidt_change_j_m2,
    rate_units = "ln inventory change per day",
    inventory_scope = "fixed sampled 5-90 m LTP profile",
    zero_handling = paste(
      "No pseudocount. A log rate is excluded unless both endpoint",
      "inventories are positive, complete, and unit-compatible."
    )
  )

# All-record rates retain the same strict sequencing rule but are not limited
# to the two focal occurrence windows. Intervals are formed before any
# completeness or positivity filter, so an unusable visit is never bridged.
all_year_growth_intervals <- profile_metrics %>%
  arrange(date) %>%
  transmute(
    interval_id = row_number(),
    interval_start_date = date,
    interval_end_date = lead(date),
    elapsed_days = as.numeric(lead(date) - date),
    start_inventory_units_m2 = total_5_90_inventory_units_m2,
    end_inventory_units_m2 = lead(total_5_90_inventory_units_m2),
    start_profile_complete = core_profile_complete,
    end_profile_complete = lead(core_profile_complete),
    start_counting_unit = profile_counting_unit,
    end_counting_unit = lead(profile_counting_unit)
  ) %>%
  filter(!is.na(interval_end_date)) %>%
  mutate(
    recognized_positive_units =
      start_counting_unit %in% c("cell", "filament") &
      end_counting_unit %in% c("cell", "filament"),
    units_compatible = recognized_positive_units &
      coalesce(start_counting_unit == end_counting_unit, FALSE),
    exclusion_reason = case_when(
      !start_profile_complete & !end_profile_complete ~
        "both endpoint profiles incomplete",
      !start_profile_complete ~ "start profile incomplete",
      !end_profile_complete ~ "end profile incomplete",
      !is.finite(start_inventory_units_m2) &
        !is.finite(end_inventory_units_m2) ~
        "both endpoint inventories missing",
      !is.finite(start_inventory_units_m2) ~ "start inventory missing",
      !is.finite(end_inventory_units_m2) ~ "end inventory missing",
      start_inventory_units_m2 <= 0 &
        end_inventory_units_m2 <= 0 ~
        "both endpoint inventories nonpositive",
      start_inventory_units_m2 <= 0 ~
        "start inventory nonpositive; log rate undefined",
      end_inventory_units_m2 <= 0 ~
        "end inventory nonpositive; log rate undefined",
      !units_compatible ~ "endpoint counting units incompatible",
      !is.finite(elapsed_days) | elapsed_days <= 0 ~
        "nonpositive elapsed time",
      TRUE ~ NA_character_
    ),
    rate_included = is.na(exclusion_reason),
    apparent_net_rate_ln_per_day = if_else(
      rate_included,
      (log(end_inventory_units_m2) - log(start_inventory_units_m2)) /
        elapsed_days,
      NA_real_
    ),
    observed_change = case_when(
      !rate_included ~ "excluded",
      apparent_net_rate_ln_per_day > 0 ~ "accumulation",
      apparent_net_rate_ln_per_day < 0 ~ "decline",
      TRUE ~ "no change"
    ),
    interval_midpoint_date = interval_start_date + floor(elapsed_days / 2),
    interval_start_year = year(interval_start_date),
    interval_midpoint_year = year(interval_midpoint_date),
    midpoint_day_of_year = yday(interval_midpoint_date),
    standard_gap_eligible =
      elapsed_days >= 7 & elapsed_days <= 45 &
      (year(interval_end_date) * 12 + month(interval_end_date)) -
        (year(interval_start_date) * 12 + month(interval_start_date)) <= 1,
    rate_units = "ln inventory change per day",
    inventory_scope = "fixed sampled 5-90 m LTP profile",
    zero_handling = paste(
      "No pseudocount. A log rate is excluded unless both consecutive",
      "actual-visit endpoint inventories are positive, complete, and",
      "reported in the same recognized counting unit."
    )
  )

all_year_rate_interpolation_sensitivity <-
  profile_interpolation_sensitivity %>%
  group_by(interpolation_scheme) %>%
  arrange(date, .by_group = TRUE) %>%
  transmute(
    interval_start_date = date,
    interval_end_date = lead(date),
    elapsed_days = as.numeric(lead(date) - date),
    start_inventory_units_m2 = total_5_90_inventory_units_m2,
    end_inventory_units_m2 = lead(total_5_90_inventory_units_m2),
    start_profile_complete = core_profile_complete,
    end_profile_complete = lead(core_profile_complete),
    start_counting_unit = profile_counting_unit,
    end_counting_unit = lead(profile_counting_unit)
  ) %>%
  filter(!is.na(interval_end_date)) %>%
  mutate(
    units_compatible =
      start_counting_unit %in% c("cell", "filament") &
      end_counting_unit %in% c("cell", "filament") &
      coalesce(start_counting_unit == end_counting_unit, FALSE),
    rate_included =
      start_profile_complete & end_profile_complete &
      is.finite(start_inventory_units_m2) &
      is.finite(end_inventory_units_m2) &
      start_inventory_units_m2 > 0 & end_inventory_units_m2 > 0 &
      units_compatible & is.finite(elapsed_days) & elapsed_days > 0,
    apparent_net_rate_ln_per_day = if_else(
      rate_included,
      (log(end_inventory_units_m2) - log(start_inventory_units_m2)) /
        elapsed_days,
      NA_real_
    ),
    standard_gap_eligible =
      elapsed_days >= 7 & elapsed_days <= 45 &
      (year(interval_end_date) * 12 + month(interval_end_date)) -
        (year(interval_start_date) * 12 + month(interval_start_date)) <= 1
  ) %>%
  ungroup()

all_year_rate_sign_sensitivity <-
  all_year_rate_interpolation_sensitivity %>%
  filter(rate_included) %>%
  select(
    interval_start_date, interval_end_date, elapsed_days,
    standard_gap_eligible, interpolation_scheme,
    apparent_net_rate_ln_per_day
  ) %>%
  pivot_wider(
    names_from = interpolation_scheme,
    values_from = apparent_net_rate_ln_per_day,
    names_prefix = "rate_"
  ) %>%
  rowwise() %>%
  mutate(
    schemes_available_n = sum(
      is.finite(c_across(starts_with("rate_")))
    ),
    rate_signs_n = n_distinct(
      sign(c_across(starts_with("rate_"))[
        is.finite(c_across(starts_with("rate_")))
      ])
    ),
    rate_sign_consistent = schemes_available_n == 3L && rate_signs_n == 1L
  ) %>%
  ungroup()

all_year_physical_match_audit <- pmap_dfr(
  all_year_growth_intervals %>%
    select(interval_id, interval_start_date, interval_end_date),
  function(interval_id, interval_start_date, interval_end_date) {
    mld_summary <- summarise_physical_interval(
      interval_start_date, interval_end_date, mld_exact_series, "mld",
      PHYSICAL_MATCH_TOLERANCE_DAYS
    )
    schmidt_summary <- summarise_physical_interval(
      interval_start_date, interval_end_date, schmidt_series, "schmidt",
      PHYSICAL_MATCH_TOLERANCE_DAYS
    )
    interval_mld <- mld_ltp %>%
      filter(date >= interval_start_date, date <= interval_end_date) %>%
      mutate(known_minimum_mld_m = coalesce(mld_exact_m, mld_lower_bound_m))
    interval_mld_state <- mld_ltp %>%
      filter(date > interval_start_date, date <= interval_end_date) %>%
      mutate(known_minimum_mld_m = coalesce(mld_exact_m, mld_lower_bound_m))
    exact_mld <- interval_mld$mld_exact_m[
      is.finite(interval_mld$mld_exact_m)
    ]
    known_mld <- interval_mld$known_minimum_mld_m[
      is.finite(interval_mld$known_minimum_mld_m)
    ]
    any_censored <- any(interval_mld$mld_censored %in% TRUE)
    state_exact_mld <- interval_mld_state$mld_exact_m[
      is.finite(interval_mld_state$mld_exact_m)
    ]
    state_known_mld <- interval_mld_state$known_minimum_mld_m[
      is.finite(interval_mld_state$known_minimum_mld_m)
    ]
    state_any_censored <- any(interval_mld_state$mld_censored %in% TRUE)
    tibble(
      interval_id = interval_id,
      interval_start_date = interval_start_date,
      interval_end_date = interval_end_date
    ) %>%
      bind_cols(mld_summary, schmidt_summary) %>%
      mutate(
        mld_interval_resolved_observations_n = length(state_exact_mld),
        mld_interval_censored_observations_n = sum(
          interval_mld_state$mld_censored %in% TRUE
        ),
        mld_interval_any_censored = state_any_censored,
        mld_interval_mean_known_m = if (length(state_known_mld)) {
          mean(state_known_mld)
        } else {
          NA_real_
        },
        mld_interval_mean_censor_safe_m = if (
          length(state_exact_mld) && !state_any_censored
        ) {
          mean(state_exact_mld)
        } else {
          NA_real_
        },
        mld_interval_mean_status = case_when(
          !length(state_known_mld) ~ "no MLD observation",
          state_any_censored ~ "right-censored lower-bound mean",
          TRUE ~ "resolved interval mean"
        ),
        mld_interval_max_known_m = if (length(known_mld)) {
          max(known_mld)
        } else {
          NA_real_
        },
        mld_interval_max_exact_m = if (
          length(exact_mld) && !any_censored
        ) {
          max(exact_mld)
        } else {
          NA_real_
        },
        mld_interval_max_status = case_when(
          !length(known_mld) ~ "no MLD observation",
          any_censored ~ "right-censored lower bound",
          TRUE ~ "resolved interval maximum"
        ),
        match_rule = paste0(
          "Schmidt and MLD means use observations in (start, end]; MLD ",
          "boundary maxima use [start, end]. An MLD interval mean containing ",
          "a right-censored cast is displayed as a mean lower bound and ",
          "excluded from the exact MLD regression. No physical values are ",
          "interpolated."
        )
      )
  }
)

all_year_growth_intervals <- all_year_growth_intervals %>%
  left_join(
    all_year_physical_match_audit,
    by = c("interval_id", "interval_start_date", "interval_end_date")
  ) %>%
  rename(
    mld_interval_mean_m = mld_interval_mean,
    schmidt_interval_mean_j_m2 = schmidt_interval_mean
  )

# Domain-specific rates use the same adjacent actual visits as the integrated
# response, but positivity is evaluated separately within each sampled depth
# band. A profile with a zero upper or deeper inventory therefore cannot enter
# that band's log-rate model even when its total 5-90 m inventory is positive.
rate_response_domains <- tribble(
  ~response_domain, ~response_label, ~response_order,
  "total_5_90", "Integrated 5-90 m", 1L,
  "upper_5_40", "Upper 5-40 m", 2L,
  "deeper_60_90", "Deeper 60-90 m", 3L
)

all_year_domain_growth_intervals <- profile_metrics %>%
  arrange(date) %>%
  mutate(interval_id = row_number()) %>%
  select(
    interval_id, date, core_profile_complete, profile_counting_unit,
    total_5_90_inventory_units_m2,
    upper_5_40_inventory_units_m2,
    deeper_60_90_inventory_units_m2
  ) %>%
  pivot_longer(
    cols = ends_with("_inventory_units_m2"),
    names_to = "inventory_column",
    values_to = "inventory_units_m2"
  ) %>%
  mutate(
    response_domain = recode(
      inventory_column,
      total_5_90_inventory_units_m2 = "total_5_90",
      upper_5_40_inventory_units_m2 = "upper_5_40",
      deeper_60_90_inventory_units_m2 = "deeper_60_90"
    )
  ) %>%
  left_join(rate_response_domains, by = "response_domain") %>%
  group_by(response_domain, response_label, response_order) %>%
  arrange(date, .by_group = TRUE) %>%
  transmute(
    interval_id,
    interval_start_date = date,
    interval_end_date = lead(date),
    elapsed_days = as.numeric(lead(date) - date),
    start_inventory_units_m2 = inventory_units_m2,
    end_inventory_units_m2 = lead(inventory_units_m2),
    start_profile_complete = core_profile_complete,
    end_profile_complete = lead(core_profile_complete),
    start_counting_unit = profile_counting_unit,
    end_counting_unit = lead(profile_counting_unit)
  ) %>%
  filter(!is.na(interval_end_date)) %>%
  ungroup() %>%
  mutate(
    recognized_positive_units =
      start_counting_unit %in% c("cell", "filament") &
      end_counting_unit %in% c("cell", "filament"),
    units_compatible = recognized_positive_units &
      coalesce(start_counting_unit == end_counting_unit, FALSE),
    exclusion_reason = case_when(
      !start_profile_complete & !end_profile_complete ~
        "both endpoint profiles incomplete",
      !start_profile_complete ~ "start profile incomplete",
      !end_profile_complete ~ "end profile incomplete",
      !is.finite(start_inventory_units_m2) &
        !is.finite(end_inventory_units_m2) ~
        "both endpoint inventories missing",
      !is.finite(start_inventory_units_m2) ~ "start inventory missing",
      !is.finite(end_inventory_units_m2) ~ "end inventory missing",
      start_inventory_units_m2 <= 0 & end_inventory_units_m2 <= 0 ~
        "both endpoint inventories nonpositive",
      start_inventory_units_m2 <= 0 ~
        "start inventory nonpositive; log rate undefined",
      end_inventory_units_m2 <= 0 ~
        "end inventory nonpositive; log rate undefined",
      !units_compatible ~ "endpoint counting units incompatible",
      !is.finite(elapsed_days) | elapsed_days <= 0 ~
        "nonpositive elapsed time",
      TRUE ~ NA_character_
    ),
    rate_included = is.na(exclusion_reason),
    apparent_net_rate_ln_per_day = if_else(
      rate_included,
      (log(end_inventory_units_m2) - log(start_inventory_units_m2)) /
        elapsed_days,
      NA_real_
    ),
    observed_change = case_when(
      !rate_included ~ "excluded",
      apparent_net_rate_ln_per_day > 0 ~ "accumulation",
      apparent_net_rate_ln_per_day < 0 ~ "decline",
      TRUE ~ "no change"
    ),
    interval_midpoint_date = interval_start_date + floor(elapsed_days / 2),
    interval_start_year = year(interval_start_date),
    interval_midpoint_year = year(interval_midpoint_date),
    midpoint_day_of_year = yday(interval_midpoint_date),
    standard_gap_eligible =
      elapsed_days >= 7 & elapsed_days <= 45 &
      (year(interval_end_date) * 12 + month(interval_end_date)) -
        (year(interval_start_date) * 12 + month(interval_start_date)) <= 1,
    rate_units = "ln inventory change per day",
    zero_handling = paste(
      "No pseudocount. Domain-specific log rates require positive, complete,",
      "same-unit inventories at two strictly consecutive actual visits."
    )
  )

# The one-visit lag uses physical observations in the immediately preceding,
# nonoverlapping actual-visit window (t0, t1] to predict the biological rate
# over (t1, t2]. Both the response and lag windows must independently meet the
# established 7-45 d/no-skipped-month screen. This preserves chronology and
# never bridges an unsampled visit.
all_year_lagged_physical_match_audit <-
  all_year_physical_match_audit %>%
  left_join(
    all_year_growth_intervals %>%
      select(
        interval_id, lag_window_elapsed_days = elapsed_days,
        lag_window_standard_gap_eligible = standard_gap_eligible
      ),
    by = "interval_id"
  ) %>%
  transmute(
    interval_id = interval_id + 1L,
    lag_window_start_date = interval_start_date,
    lag_window_end_date = interval_end_date,
    lag_window_elapsed_days,
    lag_window_standard_gap_eligible,
    schmidt_lagged_interval_observations_n =
      schmidt_interval_observations_n,
    schmidt_lagged_interval_mean_j_m2 = schmidt_interval_mean,
    schmidt_lagged_interval_first_date = schmidt_interval_first_date,
    schmidt_lagged_interval_last_date = schmidt_interval_last_date,
    mld_lagged_interval_resolved_observations_n =
      mld_interval_resolved_observations_n,
    mld_lagged_interval_censored_observations_n =
      mld_interval_censored_observations_n,
    mld_lagged_interval_first_date = mld_interval_first_date,
    mld_lagged_interval_last_date = mld_interval_last_date,
    mld_lagged_interval_mean_known_m = mld_interval_mean_known_m,
    mld_lagged_interval_mean_censor_safe_m =
      mld_interval_mean_censor_safe_m,
    mld_lagged_interval_mean_status = mld_interval_mean_status,
    schmidt_lagged_includes_response_start_date =
      schmidt_interval_last_date == interval_end_date,
    mld_lagged_includes_response_start_date =
      mld_interval_last_date == interval_end_date,
    lag_definition = paste(
      "Physical observations in the immediately preceding actual-visit",
      "window (t0, t1] predict the biological rate over (t1, t2].",
      "A physical observation on t1 is an initial-state value, not strictly",
      "antecedent. No temporal interpolation or skipped biological visit."
    )
  ) %>%
  left_join(
    all_year_growth_intervals %>%
      select(
        interval_id,
        response_interval_start_date = interval_start_date,
        response_interval_end_date = interval_end_date
      ),
    by = "interval_id"
  ) %>%
  filter(lag_window_end_date == response_interval_start_date)

all_year_domain_growth_intervals <- all_year_domain_growth_intervals %>%
  left_join(
    all_year_physical_match_audit,
    by = c("interval_id", "interval_start_date", "interval_end_date")
  ) %>%
  left_join(
    all_year_lagged_physical_match_audit,
    by = "interval_id"
  ) %>%
  rename(
    mld_interval_mean_m = mld_interval_mean,
    schmidt_interval_mean_j_m2 = schmidt_interval_mean
  )

all_year_domain_rate_interpolation_sensitivity <-
  profile_interpolation_sensitivity %>%
  arrange(interpolation_scheme, date) %>%
  select(
    interpolation_scheme, date, core_profile_complete,
    profile_counting_unit, total_5_90_inventory_units_m2,
    upper_5_40_inventory_units_m2, deeper_60_90_inventory_units_m2
  ) %>%
  pivot_longer(
    cols = ends_with("_inventory_units_m2"),
    names_to = "inventory_column",
    values_to = "inventory_units_m2"
  ) %>%
  mutate(
    response_domain = recode(
      inventory_column,
      total_5_90_inventory_units_m2 = "total_5_90",
      upper_5_40_inventory_units_m2 = "upper_5_40",
      deeper_60_90_inventory_units_m2 = "deeper_60_90"
    )
  ) %>%
  left_join(rate_response_domains, by = "response_domain") %>%
  group_by(
    interpolation_scheme, response_domain, response_label, response_order
  ) %>%
  arrange(date, .by_group = TRUE) %>%
  transmute(
    interval_start_date = date,
    interval_end_date = lead(date),
    elapsed_days = as.numeric(lead(date) - date),
    start_inventory_units_m2 = inventory_units_m2,
    end_inventory_units_m2 = lead(inventory_units_m2),
    start_profile_complete = core_profile_complete,
    end_profile_complete = lead(core_profile_complete),
    start_counting_unit = profile_counting_unit,
    end_counting_unit = lead(profile_counting_unit)
  ) %>%
  filter(!is.na(interval_end_date)) %>%
  ungroup() %>%
  mutate(
    units_compatible =
      start_counting_unit %in% c("cell", "filament") &
      end_counting_unit %in% c("cell", "filament") &
      coalesce(start_counting_unit == end_counting_unit, FALSE),
    rate_included =
      start_profile_complete & end_profile_complete &
      is.finite(start_inventory_units_m2) &
      is.finite(end_inventory_units_m2) &
      start_inventory_units_m2 > 0 & end_inventory_units_m2 > 0 &
      units_compatible & is.finite(elapsed_days) & elapsed_days > 0,
    apparent_net_rate_ln_per_day = if_else(
      rate_included,
      (log(end_inventory_units_m2) - log(start_inventory_units_m2)) /
        elapsed_days,
      NA_real_
    ),
    standard_gap_eligible =
      elapsed_days >= 7 & elapsed_days <= 45 &
      (year(interval_end_date) * 12 + month(interval_end_date)) -
        (year(interval_start_date) * 12 + month(interval_start_date)) <= 1
  )

all_year_domain_rate_sign_sensitivity <-
  all_year_domain_rate_interpolation_sensitivity %>%
  filter(rate_included) %>%
  select(
    response_domain, response_label, response_order,
    interval_start_date, interval_end_date, elapsed_days,
    standard_gap_eligible, interpolation_scheme,
    apparent_net_rate_ln_per_day
  ) %>%
  pivot_wider(
    names_from = interpolation_scheme,
    values_from = apparent_net_rate_ln_per_day,
    names_prefix = "rate_"
  ) %>%
  rowwise() %>%
  mutate(
    schemes_available_n = sum(is.finite(c_across(starts_with("rate_")))),
    rate_signs_n = n_distinct(
      sign(c_across(starts_with("rate_"))[
        is.finite(c_across(starts_with("rate_")))
      ])
    ),
    rate_sign_consistent = schemes_available_n == 3L && rate_signs_n == 1L
  ) %>%
  ungroup()

# Primary rate inference is restricted to the focal seasonal window. The
# broader occurrence windows are retained only as an explicitly labeled
# sensitivity because spring intervals are not direct tests of autumn loss of
# physical opportunity.
focal_rate_intervals <- growth_intervals %>%
  mutate(
    focal_season_start = as.Date(sprintf("%04d-07-01", occurrence_year)),
    focal_season_end = as.Date(sprintf("%04d-03-31", occurrence_year + 1L)),
    in_focal_july_march =
      interval_start_date >= focal_season_start &
      interval_end_date <= focal_season_end
  ) %>%
  filter(in_focal_july_march)

# ---- Observed and GAM-estimated biological transitions ---------------------

identify_observed_transition <- function(year) {
  w <- occurrence_windows %>% filter(occurrence_year == year)
  d <- occurrence_profiles %>%
    filter(
      occurrence_year == year,
      date >= season_date(year, "08-01"),
      date <= season_date(year + 1L, "03-31"),
      core_profile_complete,
      profile_counting_unit == w$expected_positive_unit,
      is.finite(total_5_90_inventory_units_m2),
      total_5_90_inventory_units_m2 > 0
    ) %>%
    arrange(date)
  if (nrow(d) < 2L) {
    return(tibble(
      occurrence_year = year, occurrence_label = w$occurrence_label,
      inventory_unit = w$expected_positive_unit,
      observed_peak_date = date_na(), observed_peak_inventory = NA_real_,
      first_decline_observation_date = date_na(),
      first_decline_inventory = NA_real_,
      transition_lower_date = date_na(), transition_upper_date = date_na(),
      transition_interval_days = NA_real_,
      transition_rate_ln_per_day = NA_real_,
      status = "insufficient_positive_complete_profiles"
    ))
  }
  peak <- d %>% slice_max(
    total_5_90_inventory_units_m2, n = 1, with_ties = FALSE
  )
  first_decline <- growth_intervals %>%
    filter(
      occurrence_year == year,
      interval_start_date == peak$date,
      rate_included,
      apparent_net_rate_ln_per_day < 0
    ) %>%
    slice_head(n = 1)
  if (nrow(first_decline) == 0L) {
    return(tibble(
      occurrence_year = year, occurrence_label = w$occurrence_label,
      inventory_unit = w$expected_positive_unit,
      observed_peak_date = peak$date,
      observed_peak_inventory = peak$total_5_90_inventory_units_m2,
      first_decline_observation_date = date_na(),
      first_decline_inventory = NA_real_,
      transition_lower_date = peak$date, transition_upper_date = date_na(),
      transition_interval_days = NA_real_,
      transition_rate_ln_per_day = NA_real_,
      status = "peak_observed_but_next_valid_decline_unavailable"
    ))
  }
  tibble(
    occurrence_year = year,
    occurrence_label = w$occurrence_label,
    inventory_unit = w$expected_positive_unit,
    observed_peak_date = peak$date,
    observed_peak_inventory = peak$total_5_90_inventory_units_m2,
    first_decline_observation_date = first_decline$interval_end_date,
    first_decline_inventory = first_decline$end_inventory_units_m2,
    transition_lower_date = peak$date,
    transition_upper_date = first_decline$interval_end_date,
    transition_interval_days = first_decline$elapsed_days,
    transition_rate_ln_per_day =
      first_decline$apparent_net_rate_ln_per_day,
    status = "observed_peak_to_next_lower_complete_profile"
  )
}

observed_biological_transitions <- map_dfr(
  occurrence_windows$occurrence_year, identify_observed_transition
)

gam_data <- occurrence_profiles %>%
  filter(
    occurrence_year == 2021L,
    date >= as.Date("2021-04-01"), date <= as.Date("2022-06-30"),
    core_profile_complete,
    profile_counting_unit == "filament",
    is.finite(total_5_90_inventory_units_m2),
    total_5_90_inventory_units_m2 > 0
  ) %>%
  arrange(date) %>%
  mutate(
    time_days = as.numeric(date - min(date)),
    log10_inventory = log10(total_5_90_inventory_units_m2)
  )

if (nrow(gam_data) < 8L) {
  stop("Insufficient positive, complete 2021-2022 profiles for the GAM.")
}

gam_fit <- mgcv::gam(
  log10_inventory ~ s(time_days, k = 5, bs = "tp"),
  data = gam_data, method = "REML"
)

gam_prediction <- tibble(
  date = seq(min(gam_data$date), max(gam_data$date), by = "1 day")
) %>%
  mutate(time_days = as.numeric(date - min(gam_data$date)))

gam_prediction_raw <- predict(
  gam_fit, newdata = gam_prediction, se.fit = TRUE
)
gam_prediction <- gam_prediction %>%
  mutate(
    estimate_log10 = as.numeric(gam_prediction_raw$fit),
    se_log10 = as.numeric(gam_prediction_raw$se.fit),
    lower_log10 = estimate_log10 - 1.96 * se_log10,
    upper_log10 = estimate_log10 + 1.96 * se_log10,
    estimate_inventory_units_m2 = 10^estimate_log10,
    lower_inventory_units_m2 = 10^lower_log10,
    upper_inventory_units_m2 = 10^upper_log10
  )

gam_turning_row <- gam_prediction %>%
  slice_max(estimate_log10, n = 1, with_ties = FALSE)

set.seed(GAM_SEED)
gam_coefficient_draws <- MASS::mvrnorm(
  n = GAM_SIMULATIONS,
  mu = coef(gam_fit),
  Sigma = vcov(gam_fit, unconditional = TRUE)
)
gam_lpmatrix <- predict(
  gam_fit, newdata = gam_prediction, type = "lpmatrix"
)
gam_simulated_curves <- gam_lpmatrix %*% t(gam_coefficient_draws)
gam_peak_indices <- apply(gam_simulated_curves, 2, which.max)
gam_turning_simulations <- tibble(
  simulation = seq_len(GAM_SIMULATIONS),
  turning_date = gam_prediction$date[gam_peak_indices]
)
gam_turning_interval <- as.Date(
  quantile(
    as.numeric(gam_turning_simulations$turning_date),
    c(0.025, 0.975), na.rm = TRUE
  ),
  origin = "1970-01-01"
)

existing_turning_date <- date_na()
existing_turning_lower <- date_na()
existing_turning_upper <- date_na()
if (file.exists(EXISTING_GAM_FILE)) {
  existing_gam <- read_csv(EXISTING_GAM_FILE, show_col_types = FALSE)
  existing_turning_date <- as.Date(
    existing_gam$gam_identified_inflection_date[1]
  )
  existing_turning_lower <- as.Date(
    existing_gam$inflection_date_simulation_95_lower[1]
  )
  existing_turning_upper <- as.Date(
    existing_gam$inflection_date_simulation_95_upper[1]
  )
}

gam_turning_summary <- tibble(
  response = "LTP Leptolyngbya fixed 5-90 m inventory",
  response_unit = "reported filaments m^-2",
  model = "Gaussian GAM of log10(positive inventory)",
  zero_handling = paste(
    "No pseudocount; all profiles in the fitted 2021-2022 window were",
    "positive, complete, and reported as filaments."
  ),
  smoothing_method = "REML",
  smooth_basis = "thin-plate regression spline",
  basis_dimension_k = 5L,
  observations_n = nrow(gam_data),
  model_start = min(gam_data$date),
  model_end = max(gam_data$date),
  smooth_edf = unname(summary(gam_fit)$s.table[1, "edf"]),
  smooth_f = unname(summary(gam_fit)$s.table[1, "F"]),
  smooth_p = unname(summary(gam_fit)$s.table[1, "p-value"]),
  turning_date = gam_turning_row$date,
  turning_lower = gam_turning_interval[1],
  turning_upper = gam_turning_interval[2],
  coefficient_simulations = GAM_SIMULATIONS,
  simulation_seed = GAM_SEED,
  fitted_peak_inventory_units_m2 =
    gam_turning_row$estimate_inventory_units_m2,
  prior_export_turning_date = existing_turning_date,
  prior_export_turning_lower = existing_turning_lower,
  prior_export_turning_upper = existing_turning_upper,
  reproduced_prior_turning_date =
    gam_turning_row$date == existing_turning_date,
  inference = paste(
    "Turning interval is conditional on the GAM specification and",
    "coefficient covariance; it is not a process or causal interval."
  )
)

# ---- Physical-to-biological timing lags -------------------------------------

physical_biological_lags <- physical_transitions %>%
  filter(season_year %in% c(2011L, 2021L), status == "bracketed") %>%
  left_join(
    observed_biological_transitions,
    by = c("season_year" = "occurrence_year")
  ) %>%
  mutate(
    observed_lag_earliest_days = as.numeric(
      transition_lower_date - first_observation_indicating_transition
    ),
    observed_lag_latest_days = as.numeric(
      transition_upper_date - last_observation_preceding_transition
    ),
    observed_timing_interpretation = case_when(
      observed_lag_earliest_days > 0 ~
        "physical transition precedes observed biological transition",
      observed_lag_latest_days < 0 ~
        "physical transition follows observed biological transition",
      TRUE ~ "observation-bounded timing intervals overlap"
    ),
    gam_turning_lower = if_else(
      season_year == 2021L, gam_turning_summary$turning_lower, date_na()
    ),
    gam_turning_date = if_else(
      season_year == 2021L, gam_turning_summary$turning_date, date_na()
    ),
    gam_turning_upper = if_else(
      season_year == 2021L, gam_turning_summary$turning_upper, date_na()
    ),
    gam_lag_earliest_days = as.numeric(
      gam_turning_lower - first_observation_indicating_transition
    ),
    gam_lag_latest_days = as.numeric(
      gam_turning_upper - last_observation_preceding_transition
    ),
    gam_timing_interpretation = case_when(
      season_year != 2021L ~ NA_character_,
      gam_lag_earliest_days > 0 ~
        "physical transition precedes GAM turning interval",
      gam_lag_latest_days < 0 ~
        "physical transition follows GAM turning interval",
      TRUE ~ "physical and GAM timing intervals overlap"
    ),
    lag_definition = paste(
      "Earliest lag uses biological lower bound minus physical upper bound;",
      "latest lag uses biological upper bound minus physical lower bound.",
      "Positive values mean the physical transition occurred first."
    )
  )

# ---- Rates before and after independently defined physical transitions -----

primary_transition_ids <- c(
  "mld_sustained_ltp", "schmidt_sustained_decline_mltp"
)

rate_period_assignments <- growth_intervals %>%
  filter(rate_included) %>%
  inner_join(
    physical_transitions %>%
      filter(
        definition_id %in% primary_transition_ids,
        season_year %in% c(2011L, 2021L),
        status == "bracketed"
      ) %>%
      select(
        season_year, definition_id, definition_label,
        physical_lower_date = last_observation_preceding_transition,
        physical_upper_date = first_observation_indicating_transition
      ),
    by = c("occurrence_year" = "season_year"),
    relationship = "many-to-many"
  ) %>%
  mutate(
    physical_period = case_when(
      interval_end_date <= physical_lower_date ~ "before",
      interval_start_date >= physical_upper_date ~ "after",
      TRUE ~ "straddles transition interval"
    )
  )

physical_period_rate_summary <- rate_period_assignments %>%
  group_by(
    occurrence_year, definition_id, definition_label, physical_period
  ) %>%
  summarise(
    intervals_n = n(),
    mean_rate_ln_per_day = mean(apparent_net_rate_ln_per_day),
    median_rate_ln_per_day = median(apparent_net_rate_ln_per_day),
    minimum_rate_ln_per_day = min(apparent_net_rate_ln_per_day),
    maximum_rate_ln_per_day = max(apparent_net_rate_ln_per_day),
    .groups = "drop"
  ) %>%
  mutate(
    inference = paste(
      "Descriptive intervals from a single occurrence; biological intervals",
      "are not independent disturbance replicates."
    )
  )

physical_period_rate_contrasts <- physical_period_rate_summary %>%
  filter(physical_period %in% c("before", "after")) %>%
  select(
    occurrence_year, definition_id, definition_label, physical_period,
    intervals_n, mean_rate_ln_per_day
  ) %>%
  pivot_wider(
    names_from = physical_period,
    values_from = c(intervals_n, mean_rate_ln_per_day)
  ) %>%
  mutate(
    mean_after_minus_before_ln_per_day =
      mean_rate_ln_per_day_after - mean_rate_ln_per_day_before,
    inference = "Descriptive effect size only; no independent event replicates."
  )

# ---- Piecewise models anchored to physical-transition uncertainty ----------

fit_anchored_piecewise <- function(transition, anchor_date, anchor_bound) {
  d <- gam_data %>%
    mutate(
      days_from_model_start = as.numeric(date - min(date)),
      anchor_day = as.numeric(anchor_date - min(date)),
      days_after_anchor = pmax(0, days_from_model_start - anchor_day),
      ln_inventory = log(total_5_90_inventory_units_m2)
    )
  before_n <- sum(d$date < anchor_date)
  after_n <- sum(d$date >= anchor_date)
  if (before_n < 3L || after_n < 3L) {
    return(tibble(
      definition_id = transition$definition_id,
      definition_label = transition$definition_label,
      anchor_bound = anchor_bound, anchor_date = anchor_date,
      observations_n = nrow(d), before_n = before_n, after_n = after_n,
      pre_slope_ln_per_day = NA_real_, post_slope_ln_per_day = NA_real_,
      post_slope_95_lower = NA_real_, post_slope_95_upper = NA_real_,
      post_slope_p = NA_real_, anchored_aicc = NA_real_,
      linear_aicc = NA_real_, delta_aicc_linear_minus_anchored = NA_real_,
      status = "insufficient observations on one side of anchor"
    ))
  }
  anchored <- lm(
    ln_inventory ~ days_from_model_start + days_after_anchor, data = d
  )
  linear <- lm(ln_inventory ~ days_from_model_start, data = d)
  beta <- coef(anchored)
  covariance <- vcov(anchored)
  post_slope <- beta[["days_from_model_start"]] +
    beta[["days_after_anchor"]]
  post_se <- sqrt(
    covariance["days_from_model_start", "days_from_model_start"] +
      covariance["days_after_anchor", "days_after_anchor"] +
      2 * covariance["days_from_model_start", "days_after_anchor"]
  )
  post_ci <- post_slope +
    c(-1, 1) * qt(0.975, df.residual(anchored)) * post_se
  tibble(
    definition_id = transition$definition_id,
    definition_label = transition$definition_label,
    anchor_bound = anchor_bound, anchor_date = anchor_date,
    observations_n = nrow(d), before_n = before_n, after_n = after_n,
    pre_slope_ln_per_day = beta[["days_from_model_start"]],
    post_slope_ln_per_day = post_slope,
    post_slope_95_lower = post_ci[1],
    post_slope_95_upper = post_ci[2],
    post_slope_p =
      2 * pt(-abs(post_slope / post_se), df = df.residual(anchored)),
    anchored_aicc = aicc(anchored),
    linear_aicc = aicc(linear),
    delta_aicc_linear_minus_anchored = aicc(linear) - aicc(anchored),
    status = "fit",
    inference = paste(
      "Breakpoint fixed independently at an observation bound; uncertainty",
      "is represented by separate lower- and upper-bound fits. Conditional",
      "slope p-values are descriptive."
    )
  )
}

piecewise_transitions_2021 <- physical_transitions %>%
  filter(
    season_year == 2021L,
    definition_id %in% primary_transition_ids,
    status == "bracketed"
  )

anchored_piecewise_models <- map_dfr(
  seq_len(nrow(piecewise_transitions_2021)),
  function(i) {
    transition <- piecewise_transitions_2021[i, ]
    bind_rows(
      fit_anchored_piecewise(
        transition, transition$last_observation_preceding_transition,
        "last preceding observation"
      ),
      fit_anchored_piecewise(
        transition, transition$first_observation_indicating_transition,
        "first indicating observation"
      )
    )
  }
)

# ---- Simple physical association models ------------------------------------

predictor_specifications <- tribble(
  ~predictor, ~predictor_label, ~predictor_units, ~expected_direction,
  "mld_interval_mean_m", "Mean LTP mixed-layer depth", "m",
  "more negative rate with deeper MLD",
  "mld_deepening_m", "LTP mixed-layer deepening", "m per interval",
  "more negative rate with greater deepening",
  "schmidt_interval_mean_j_m2", "Mean MLTP Schmidt stability", "J m^-2",
  "more positive rate with greater stability",
  "schmidt_decline_j_m2", "MLTP Schmidt stability decline", "J m^-2 per interval",
  "more negative rate with greater decline"
)

fit_rate_model_set <- function(
    spec_row, rate_data, model_scope = "focal July-March") {
  predictor <- spec_row$predictor
  d <- rate_data %>%
    filter(
      rate_included,
      is.finite(.data[[predictor]])
    ) %>%
    mutate(
      occurrence_factor = factor(occurrence_year),
      seasonal_day = as.numeric(
        interval_midpoint_date -
          as.Date(sprintf("%04d-08-14", occurrence_year))
      ),
      seasonal_day_z = as.numeric(scale(seasonal_day)),
      predictor_raw = .data[[predictor]],
      predictor_z = as.numeric(scale(predictor_raw))
    ) %>%
    filter(is.finite(seasonal_day_z), is.finite(predictor_z))
  if (nrow(d) < 8L || n_distinct(d$occurrence_year) < 2L) {
    return(list(
      comparison = tibble(
        predictor = predictor, predictor_label = spec_row$predictor_label,
        predictor_units = spec_row$predictor_units,
        expected_direction = spec_row$expected_direction,
        model_scope = model_scope,
        observations_n = nrow(d), occurrence_years_n =
          n_distinct(d$occurrence_year),
        model = NA_character_, aicc = NA_real_,
        delta_aicc_from_time_baseline = NA_real_,
        status = "insufficient common support"
      ),
      coefficient = tibble(
        predictor = predictor, predictor_label = spec_row$predictor_label,
        predictor_units = spec_row$predictor_units,
        expected_direction = spec_row$expected_direction,
        model_scope = model_scope,
        observations_n = nrow(d),
        occurrence_years_n = n_distinct(d$occurrence_year),
        estimate_per_predictor_sd = NA_real_,
        standard_error = NA_real_, conf_low = NA_real_, conf_high = NA_real_,
        t_value = NA_real_, p_value = NA_real_,
        raw_predictor_sd = NA_real_, time_baseline_aicc = NA_real_,
        time_plus_physical_aicc = NA_real_,
        delta_aicc_time_minus_time_plus_physical = NA_real_,
        status = "insufficient common support"
      ),
      data = d
    ))
  }
  occurrence_only <- lm(
    apparent_net_rate_ln_per_day ~ occurrence_factor, data = d
  )
  time_baseline <- lm(
    apparent_net_rate_ln_per_day ~ occurrence_factor + seasonal_day_z,
    data = d
  )
  physical_only <- lm(
    apparent_net_rate_ln_per_day ~ occurrence_factor + predictor_z,
    data = d
  )
  time_plus_physical <- lm(
    apparent_net_rate_ln_per_day ~
      occurrence_factor + seasonal_day_z + predictor_z,
    data = d
  )
  model_list <- list(
    occurrence_only = occurrence_only,
    time_only = time_baseline,
    physical_only = physical_only,
    time_plus_physical = time_plus_physical
  )
  comparison <- imap_dfr(model_list, function(fit, model_name) {
    fit_aicc <- aicc(fit)
    tibble(
      predictor = predictor, predictor_label = spec_row$predictor_label,
      predictor_units = spec_row$predictor_units,
      expected_direction = spec_row$expected_direction,
      model_scope = model_scope,
      observations_n = nrow(d),
      occurrence_years_n = n_distinct(d$occurrence_year),
      model = model_name, aicc = fit_aicc,
      delta_aicc_from_time_baseline = aicc(time_baseline) - fit_aicc,
      status = "fit"
    )
  })
  coefficient_table <- summary(time_plus_physical)$coefficients
  coefficient <- tibble(
    predictor = predictor, predictor_label = spec_row$predictor_label,
    predictor_units = spec_row$predictor_units,
    expected_direction = spec_row$expected_direction,
    model_scope = model_scope,
    observations_n = nrow(d),
    occurrence_years_n = n_distinct(d$occurrence_year),
    estimate_per_predictor_sd = coefficient_table[
      "predictor_z", "Estimate"
    ],
    standard_error = coefficient_table[
      "predictor_z", "Std. Error"
    ],
    conf_low = estimate_per_predictor_sd +
      qt(0.025, df.residual(time_plus_physical)) * standard_error,
    conf_high = estimate_per_predictor_sd +
      qt(0.975, df.residual(time_plus_physical)) * standard_error,
    t_value = coefficient_table["predictor_z", "t value"],
    p_value = coefficient_table["predictor_z", "Pr(>|t|)"],
    raw_predictor_sd = sd(d$predictor_raw),
    time_baseline_aicc = aicc(time_baseline),
    time_plus_physical_aicc = aicc(time_plus_physical),
    delta_aicc_time_minus_time_plus_physical =
      aicc(time_baseline) - aicc(time_plus_physical),
    status = "fit",
    inference = paste(
      "Ordinary least-squares coefficient adjusted for occurrence and",
      "linear seasonal day. Intervals are not independent event replicates;",
      "p-values are exploratory."
    )
  )
  list(comparison = comparison, coefficient = coefficient, data = d)
}

rate_model_fits <- map(
  seq_len(nrow(predictor_specifications)),
  ~ fit_rate_model_set(
    predictor_specifications[.x, ], focal_rate_intervals,
    "Intervals wholly within 1 July-31 March"
  )
)
rate_model_comparison <- map_dfr(rate_model_fits, "comparison")
rate_model_coefficients <- map_dfr(rate_model_fits, "coefficient") %>%
  mutate(
    p_bh = p.adjust(p_value, method = "BH"),
    multiplicity_correction =
      paste(
        "Benjamini-Hochberg across four prespecified physical coefficients",
        "for intervals wholly within 1 July-31 March"
      )
  )

full_occurrence_rate_model_fits <- map(
  seq_len(nrow(predictor_specifications)),
  ~ fit_rate_model_set(
    predictor_specifications[.x, ], growth_intervals,
    "Full occurrence-window sensitivity"
  )
)
full_occurrence_rate_model_comparison <- map_dfr(
  full_occurrence_rate_model_fits, "comparison"
)
full_occurrence_rate_model_coefficients <- map_dfr(
  full_occurrence_rate_model_fits, "coefficient"
) %>%
  mutate(
    p_bh = p.adjust(p_value, method = "BH"),
    multiplicity_correction = paste(
      "Benjamini-Hochberg across four prespecified physical coefficients",
      "in the full occurrence-window sensitivity"
    )
  )

preceding_state_specifications <- tribble(
  ~predictor, ~predictor_label, ~predictor_units, ~expected_direction,
  "mld_preceding_start_m", "Preceding LTP mixed-layer depth", "m",
  "more negative rate with deeper preceding MLD",
  "schmidt_preceding_start_j_m2", "Preceding MLTP Schmidt stability", "J m^-2",
  "more positive rate with greater preceding stability"
)
preceding_state_model_fits <- map(
  seq_len(nrow(preceding_state_specifications)),
  ~ fit_rate_model_set(
    preceding_state_specifications[.x, ], focal_rate_intervals,
    "Focal July-March preceding-start state within 14 days"
  )
)
preceding_state_model_comparison <- map_dfr(
  preceding_state_model_fits, "comparison"
)
preceding_state_model_coefficients <- map_dfr(
  preceding_state_model_fits, "coefficient"
) %>%
  mutate(
    p_bh = p.adjust(p_value, method = "BH"),
    multiplicity_correction = paste(
      "Benjamini-Hochberg across two prespecified preceding-start state",
      "sensitivities; separate from the four primary physical coefficients"
    )
  )

selected_rate_predictor <- rate_model_coefficients %>%
  filter(status == "fit", is.finite(delta_aicc_time_minus_time_plus_physical)) %>%
  slice_max(
    delta_aicc_time_minus_time_plus_physical,
    n = 1, with_ties = FALSE
  )
if (nrow(selected_rate_predictor) != 1L) {
  stop("No physical rate model had sufficient common support.")
}

selected_rate_index <- match(
  selected_rate_predictor$predictor, predictor_specifications$predictor
)
selected_rate_model_data <- rate_model_fits[[selected_rate_index]]$data
selected_rate_model_fit <- lm(
  apparent_net_rate_ln_per_day ~
    occurrence_factor + seasonal_day_z + predictor_z,
  data = selected_rate_model_data
)

selected_rate_leave_one_out <- map_dfr(
  seq_len(nrow(selected_rate_model_data)),
  function(i) {
    d <- selected_rate_model_data[-i, , drop = FALSE] %>%
      mutate(
        seasonal_day_z = as.numeric(scale(seasonal_day)),
        predictor_z = as.numeric(scale(predictor_raw))
      )
    fit <- lm(
      apparent_net_rate_ln_per_day ~
        occurrence_factor + seasonal_day_z + predictor_z,
      data = d
    )
    coefficient_table <- summary(fit)$coefficients
    tibble(
      predictor = selected_rate_predictor$predictor,
      model_scope = selected_rate_predictor$model_scope,
      omitted_occurrence_year = selected_rate_model_data$occurrence_year[i],
      omitted_interval_start =
        selected_rate_model_data$interval_start_date[i],
      omitted_interval_end = selected_rate_model_data$interval_end_date[i],
      observations_n = nrow(d),
      estimate_per_predictor_sd =
        coefficient_table["predictor_z", "Estimate"],
      p_value = coefficient_table["predictor_z", "Pr(>|t|)"],
      time_plus_physical_aicc = aicc(fit),
      inference = paste(
        "Leave-one-interval-out influence sensitivity; adjacent intervals",
        "share biological endpoints, so these are not independent replicates."
      )
    )
  }
)

selected_rate_influence <- selected_rate_model_data %>%
  transmute(
    predictor = selected_rate_predictor$predictor,
    occurrence_year, interval_start_date, interval_end_date,
    externally_studentized_residual = rstudent(selected_rate_model_fit),
    cooks_distance = cooks.distance(selected_rate_model_fit),
    hat_value = hatvalues(selected_rate_model_fit)
  )

rate_terms_improving_time_n <- rate_model_coefficients %>%
  filter(status == "fit", delta_aicc_time_minus_time_plus_physical >= 2) %>%
  nrow()

# ---- All-record rate associations -----------------------------------------

# HC3 covariance is the primary small-sample uncertainty estimator for the
# all-record regressions. It is complemented by year-clustered and leave-one-
# year-out diagnostics because shared endpoints still induce dependence.
hc3_vcov <- function(model) {
  x <- model.matrix(model)
  residual <- residuals(model)
  leverage <- hatvalues(model)
  bread <- solve(crossprod(x))
  adjusted_score_design <- x * as.numeric(residual / (1 - leverage))
  covariance <- bread %*% crossprod(adjusted_score_design) %*% bread
  dimnames(covariance) <- list(colnames(x), colnames(x))
  covariance
}

# Small-sample cluster-robust covariance, clustered by interval start year.
# This keeps the model transparent while acknowledging that multiple rates
# within a year, including adjacent intervals that share an endpoint, are not
# independent observations. With only a few year clusters, inference remains
# explicitly exploratory.
cluster_robust_vcov <- function(model, cluster) {
  x <- model.matrix(model)
  residual <- residuals(model)
  cluster <- factor(cluster)
  n <- nrow(x)
  k <- ncol(x)
  clusters_n <- nlevels(cluster)
  if (clusters_n < 2L || n <= k) {
    return(matrix(NA_real_, nrow = k, ncol = k,
                  dimnames = list(colnames(x), colnames(x))))
  }
  bread <- solve(crossprod(x))
  meat <- matrix(0, nrow = k, ncol = k)
  for (level in levels(cluster)) {
    index <- which(cluster == level)
    score <- crossprod(x[index, , drop = FALSE], residual[index])
    meat <- meat + tcrossprod(score)
  }
  correction <- (clusters_n / (clusters_n - 1)) *
    ((n - 1) / (n - k))
  covariance <- correction * bread %*% meat %*% bread
  dimnames(covariance) <- list(colnames(x), colnames(x))
  covariance
}

all_year_predictor_specifications <- tribble(
  ~predictor, ~predictor_label, ~predictor_units, ~expected_direction,
  "schmidt_interval_mean_j_m2", "Mean MLTP Schmidt stability", "J m^-2",
  "more positive rate with greater stability",
  "mld_interval_mean_censor_safe_m", "Mean resolved LTP mixed-layer depth", "m",
  "more negative rate with deeper MLD"
)

fit_all_year_rate_model <- function(spec_row, rate_data) {
  predictor <- spec_row$predictor
  d <- rate_data %>%
    filter(rate_included, is.finite(.data[[predictor]])) %>%
    mutate(
      predictor_raw = .data[[predictor]],
      predictor_z = as.numeric(scale(predictor_raw)),
      reporting_unit = factor(start_counting_unit),
      seasonal_sin = sin(2 * pi * midpoint_day_of_year / 365.25),
      seasonal_cos = cos(2 * pi * midpoint_day_of_year / 365.25)
    ) %>%
    filter(is.finite(predictor_z)) %>%
    droplevels()
  if (
    nrow(d) < 15L || n_distinct(d$interval_start_year) < 4L ||
      n_distinct(d$reporting_unit) < 2L
  ) {
    return(list(
      comparison = tibble(
        predictor = predictor, predictor_label = spec_row$predictor_label,
        predictor_units = spec_row$predictor_units,
        observations_n = nrow(d),
        interval_start_years_n = n_distinct(d$interval_start_year),
        model = NA_character_, aicc = NA_real_,
        delta_aicc_from_season_reporting_baseline = NA_real_,
        status = "insufficient common support"
      ),
      coefficient = tibble(
        predictor = predictor, predictor_label = spec_row$predictor_label,
        predictor_units = spec_row$predictor_units,
        expected_direction = spec_row$expected_direction,
        observations_n = nrow(d),
        interval_start_years_n = n_distinct(d$interval_start_year),
        estimate_per_predictor_sd = NA_real_,
        hc3_standard_error = NA_real_, hc3_conf_low = NA_real_,
        hc3_conf_high = NA_real_, hc3_p_value = NA_real_,
        cluster_robust_standard_error = NA_real_,
        cluster_robust_conf_low = NA_real_,
        cluster_robust_conf_high = NA_real_,
        cluster_robust_p_value = NA_real_,
        ordinary_standard_error = NA_real_, ordinary_p_value = NA_real_,
        raw_predictor_sd = NA_real_,
        delta_aicc_season_reporting_minus_physical = NA_real_,
        status = "insufficient common support"
      ),
      data = d, baseline_model = NULL, full_model = NULL,
      hc3_vcov = NULL, cluster_vcov = NULL
    ))
  }
  baseline_model <- lm(
    apparent_net_rate_ln_per_day ~
      reporting_unit + seasonal_sin + seasonal_cos,
    data = d
  )
  full_model <- lm(
    apparent_net_rate_ln_per_day ~
      reporting_unit + seasonal_sin + seasonal_cos + predictor_z,
    data = d
  )
  robust_vcov <- cluster_robust_vcov(
    full_model, d$interval_start_year
  )
  hc3_covariance <- hc3_vcov(full_model)
  coefficient_table <- summary(full_model)$coefficients
  estimate <- coefficient_table["predictor_z", "Estimate"]
  hc3_se <- sqrt(hc3_covariance["predictor_z", "predictor_z"])
  hc3_df <- df.residual(full_model)
  hc3_t <- estimate / hc3_se
  hc3_p <- 2 * pt(-abs(hc3_t), df = hc3_df)
  hc3_critical <- qt(0.975, df = hc3_df)
  robust_se <- sqrt(robust_vcov["predictor_z", "predictor_z"])
  cluster_df <- n_distinct(d$interval_start_year) - 1L
  robust_t <- estimate / robust_se
  robust_p <- 2 * pt(-abs(robust_t), df = cluster_df)
  robust_critical <- qt(0.975, df = cluster_df)
  comparison <- bind_rows(
    tibble(model = "reporting-unit + annual-season baseline",
           fit = list(baseline_model)),
    tibble(model = "baseline + physical indicator", fit = list(full_model))
  ) %>%
    mutate(
      predictor = predictor,
      predictor_label = spec_row$predictor_label,
      predictor_units = spec_row$predictor_units,
      observations_n = nrow(d),
      interval_start_years_n = n_distinct(d$interval_start_year),
      aicc = map_dbl(fit, aicc),
      delta_aicc_from_season_reporting_baseline =
        aicc(baseline_model) - aicc,
      status = "fit"
    ) %>%
    select(-fit)
  coefficient <- tibble(
    predictor = predictor,
    predictor_label = spec_row$predictor_label,
    predictor_units = spec_row$predictor_units,
    expected_direction = spec_row$expected_direction,
    observations_n = nrow(d),
    interval_start_years_n = n_distinct(d$interval_start_year),
    cell_intervals_n = sum(d$start_counting_unit == "cell"),
    filament_intervals_n = sum(d$start_counting_unit == "filament"),
    estimate_per_predictor_sd = estimate,
    hc3_standard_error = hc3_se,
    hc3_conf_low = estimate - hc3_critical * hc3_se,
    hc3_conf_high = estimate + hc3_critical * hc3_se,
    hc3_t_value = hc3_t,
    hc3_df = hc3_df,
    hc3_p_value = hc3_p,
    cluster_robust_standard_error = robust_se,
    cluster_robust_conf_low = estimate - robust_critical * robust_se,
    cluster_robust_conf_high = estimate + robust_critical * robust_se,
    cluster_robust_t_value = robust_t,
    cluster_robust_df = cluster_df,
    cluster_robust_p_value = robust_p,
    ordinary_standard_error = coefficient_table[
      "predictor_z", "Std. Error"
    ],
    ordinary_p_value = coefficient_table[
      "predictor_z", "Pr(>|t|)"
    ],
    raw_predictor_sd = sd(d$predictor_raw),
    season_reporting_baseline_aicc = aicc(baseline_model),
    season_reporting_physical_aicc = aicc(full_model),
    delta_aicc_season_reporting_minus_physical =
      aicc(baseline_model) - aicc(full_model),
    status = "fit",
    inference = paste(
      "Coefficient adjusted for reporting unit and annual sine/cosine",
      "seasonality. HC3 is the primary small-sample uncertainty estimator;",
      "year-clustered estimates and leave-one-year-out fits are diagnostics.",
      "Shared endpoints and the small number of years make inference",
      "exploratory."
    )
  )
  list(
    comparison = comparison, coefficient = coefficient, data = d,
    baseline_model = baseline_model, full_model = full_model,
    hc3_vcov = hc3_covariance, cluster_vcov = robust_vcov
  )
}

all_year_rate_model_fits <- map(
  seq_len(nrow(all_year_predictor_specifications)),
  ~ fit_all_year_rate_model(
    all_year_predictor_specifications[.x, ], all_year_growth_intervals
  )
)
all_year_rate_model_comparison <- map_dfr(
  all_year_rate_model_fits, "comparison"
) %>%
  mutate(
    model_scope = paste(
      "All strictly consecutive positive, complete, same-unit intervals"
    )
  )
all_year_rate_model_coefficients <- map_dfr(
  all_year_rate_model_fits, "coefficient"
) %>%
  mutate(
    p_bh = p.adjust(hc3_p_value, method = "BH"),
    model_scope = paste(
      "All strictly consecutive positive, complete, same-unit intervals"
    ),
    multiplicity_correction = paste(
      "Benjamini-Hochberg across the two prespecified all-record physical",
      "indicator models"
    )
  )

all_year_gap_rate_model_fits <- map(
  seq_len(nrow(all_year_predictor_specifications)),
  ~ fit_all_year_rate_model(
    all_year_predictor_specifications[.x, ],
    all_year_growth_intervals %>% filter(standard_gap_eligible)
  )
)
all_year_gap_rate_model_comparison <- map_dfr(
  all_year_gap_rate_model_fits, "comparison"
) %>%
  mutate(
    model_scope = paste(
      "Sensitivity restricted to 7-45 d intervals without a skipped",
      "calendar month"
    )
  )
all_year_gap_rate_model_coefficients <- map_dfr(
  all_year_gap_rate_model_fits, "coefficient"
) %>%
  mutate(
    p_bh = p.adjust(hc3_p_value, method = "BH"),
    model_scope = paste(
      "Sensitivity restricted to 7-45 d intervals without a skipped",
      "calendar month"
    ),
    multiplicity_correction = paste(
      "Benjamini-Hochberg across the two prespecified gap-screened",
      "physical indicator models"
    )
  )

all_year_rate_leave_one_year_out <- map_dfr(
  seq_along(all_year_gap_rate_model_fits),
  function(model_index) {
    fit_object <- all_year_gap_rate_model_fits[[model_index]]
    d <- fit_object$data
    if (is.null(fit_object$full_model)) return(tibble())
    map_dfr(sort(unique(d$interval_start_year)), function(omitted_year) {
      reduced <- d %>%
        filter(interval_start_year != omitted_year) %>%
        droplevels()
      if (
        nrow(reduced) < 12L ||
          n_distinct(reduced$interval_start_year) < 4L ||
          n_distinct(reduced$reporting_unit) < 2L
      ) {
        return(tibble(
          predictor = all_year_predictor_specifications$predictor[
            model_index
          ],
          omitted_interval_start_year = omitted_year,
          observations_n = nrow(reduced),
          interval_start_years_n = n_distinct(
            reduced$interval_start_year
          ),
          estimate_per_full_data_predictor_sd = NA_real_,
          hc3_conf_low = NA_real_,
          hc3_conf_high = NA_real_,
          status = "insufficient reduced support"
        ))
      }
      reduced_fit <- lm(
        apparent_net_rate_ln_per_day ~
          reporting_unit + seasonal_sin + seasonal_cos + predictor_z,
        data = reduced
      )
      reduced_vcov <- hc3_vcov(reduced_fit)
      reduced_estimate <- coef(reduced_fit)["predictor_z"]
      reduced_se <- sqrt(reduced_vcov["predictor_z", "predictor_z"])
      reduced_df <- df.residual(reduced_fit)
      reduced_critical <- qt(0.975, reduced_df)
      tibble(
        predictor = all_year_predictor_specifications$predictor[model_index],
        omitted_interval_start_year = omitted_year,
        observations_n = nrow(reduced),
        interval_start_years_n = n_distinct(reduced$interval_start_year),
        estimate_per_full_data_predictor_sd = reduced_estimate,
        hc3_conf_low =
          reduced_estimate - reduced_critical * reduced_se,
        hc3_conf_high =
          reduced_estimate + reduced_critical * reduced_se,
        status = "fit"
      )
    })
  }
)

# ---- Depth-domain and one-visit-lag rate associations ----------------------

depth_lag_physical_specifications <- tribble(
  ~physical_timing, ~physical_timing_label, ~timing_order,
  ~physical_indicator, ~predictor, ~predictor_label, ~predictor_units,
  ~effect_increment, ~effect_increment_label, ~expected_direction,
  "contemporaneous", "Current interval mean", 1L,
  "schmidt", "schmidt_interval_mean_j_m2", "MLTP Schmidt stability",
  "J m^-2", 10000, "per 10,000 J m^-2",
  "more positive rate with greater stability",
  "one_visit_lag", "Previous-visit window mean", 2L,
  "schmidt", "schmidt_lagged_interval_mean_j_m2",
  "MLTP Schmidt stability", "J m^-2", 10000, "per 10,000 J m^-2",
  "more positive rate with greater preceding stability",
  "contemporaneous", "Current interval mean", 1L,
  "mld", "mld_interval_mean_censor_safe_m", "LTP mixed-layer depth",
  "m", 10, "per 10 m", "more negative rate with deeper MLD",
  "one_visit_lag", "Previous-visit window mean", 2L,
  "mld", "mld_lagged_interval_mean_censor_safe_m",
  "LTP mixed-layer depth", "m", 10, "per 10 m",
  "more negative rate with deeper preceding MLD"
)

depth_lag_model_specifications <- crossing(
  rate_response_domains,
  depth_lag_physical_specifications
) %>%
  arrange(response_order, physical_indicator, timing_order) %>%
  mutate(
    model_id = paste(response_domain, physical_indicator, physical_timing,
                     sep = "__")
  )

fit_depth_lag_model <- function(spec_row) {
  timing <- spec_row$physical_timing[[1]]
  response <- spec_row$response_domain[[1]]
  model_data <- all_year_domain_growth_intervals %>%
    filter(
      response_domain == response,
      standard_gap_eligible
    )
  if (timing == "one_visit_lag") {
    model_data <- model_data %>%
      filter(lag_window_standard_gap_eligible %in% TRUE)
  }
  fit <- fit_all_year_rate_model(
    spec_row %>%
      select(
        predictor, predictor_label, predictor_units, expected_direction
      ),
    model_data
  )
  lag_boundary_date_column <- if (
    spec_row$physical_indicator[[1]] == "schmidt"
  ) {
    "schmidt_lagged_interval_last_date"
  } else {
    "mld_lagged_interval_last_date"
  }
  lag_predictor_response_start_n <- if (
    timing == "one_visit_lag" && nrow(fit$data) > 0L
  ) {
    sum(
      fit$data[[lag_boundary_date_column]] ==
        fit$data$interval_start_date,
      na.rm = TRUE
    )
  } else {
    NA_integer_
  }
  metadata <- spec_row %>%
    select(
      model_id, response_domain, response_label, response_order,
      physical_timing, physical_timing_label, timing_order,
      physical_indicator, effect_increment, effect_increment_label
    ) %>%
    mutate(
      lag_predictor_response_start_observations_n =
        lag_predictor_response_start_n,
      lag_predictor_response_start_observations_fraction = if_else(
        physical_timing == "one_visit_lag" & nrow(fit$data) > 0L,
        lag_predictor_response_start_n / nrow(fit$data),
        NA_real_
      )
    )
  fit$comparison <- fit$comparison %>%
    crossing(metadata) %>%
    mutate(
      model_scope = if_else(
        physical_timing == "one_visit_lag",
        paste(
          "Response and immediately preceding actual-visit windows each",
          "restricted to 7-45 d without a skipped calendar month"
        ),
        paste(
          "Response interval restricted to 7-45 d without a skipped",
          "calendar month"
        )
      )
    )
  fit$coefficient <- fit$coefficient %>%
    crossing(metadata) %>%
    mutate(
      estimate_per_increment =
        estimate_per_predictor_sd / raw_predictor_sd * effect_increment,
      hc3_conf_low_per_increment =
        hc3_conf_low / raw_predictor_sd * effect_increment,
      hc3_conf_high_per_increment =
        hc3_conf_high / raw_predictor_sd * effect_increment,
      cluster_conf_low_per_increment =
        cluster_robust_conf_low / raw_predictor_sd * effect_increment,
      cluster_conf_high_per_increment =
        cluster_robust_conf_high / raw_predictor_sd * effect_increment,
      model_scope = if_else(
        physical_timing == "one_visit_lag",
        paste(
          "Response and immediately preceding actual-visit windows each",
          "restricted to 7-45 d without a skipped calendar month"
        ),
        paste(
          "Response interval restricted to 7-45 d without a skipped",
          "calendar month"
        )
      )
    )
  fit
}

all_year_depth_lag_model_fits <- map(
  seq_len(nrow(depth_lag_model_specifications)),
  ~ fit_depth_lag_model(depth_lag_model_specifications[.x, ])
)

all_year_depth_lag_model_comparison <- map_dfr(
  all_year_depth_lag_model_fits, "comparison"
)

all_year_depth_lag_model_coefficients <- map_dfr(
  all_year_depth_lag_model_fits, "coefficient"
) %>%
  mutate(
    p_bh_across_12 = p.adjust(hc3_p_value, method = "BH")
  ) %>%
  group_by(physical_timing) %>%
  mutate(
    p_bh_within_timing_6 = p.adjust(hc3_p_value, method = "BH")
  ) %>%
  ungroup() %>%
  mutate(
    p_bh = p_bh_across_12,
    reporting_unit_support_flag = case_when(
      cell_intervals_n < 3L | filament_intervals_n < 3L ~
        "fragile: fewer than three intervals in one reporting-unit era",
      cell_intervals_n < 5L | filament_intervals_n < 5L ~
        "limited: fewer than five intervals in one reporting-unit era",
      TRUE ~ "at least five intervals in each reporting-unit era"
    ),
    multiplicity_correction = paste(
      "Primary q value is Benjamini-Hochberg across 12 coefficients:",
      "three biological depth domains by two physical indicators by two",
      "timings. A six-test within-timing q value is also exported."
    )
  ) %>%
  arrange(physical_indicator, response_order, timing_order)

all_year_depth_lag_leave_one_year_out <- map_dfr(
  seq_along(all_year_depth_lag_model_fits),
  function(model_index) {
    fit_object <- all_year_depth_lag_model_fits[[model_index]]
    spec <- depth_lag_model_specifications[model_index, ]
    d <- fit_object$data
    if (is.null(fit_object$full_model)) return(tibble())
    full_predictor_sd <- fit_object$coefficient$raw_predictor_sd[[1]]
    map_dfr(sort(unique(d$interval_start_year)), function(omitted_year) {
      reduced <- d %>%
        filter(interval_start_year != omitted_year) %>%
        droplevels()
      if (
        nrow(reduced) < 12L ||
          n_distinct(reduced$interval_start_year) < 4L ||
          n_distinct(reduced$reporting_unit) < 2L
      ) {
        return(tibble(
          model_id = spec$model_id,
          response_domain = spec$response_domain,
          physical_indicator = spec$physical_indicator,
          physical_timing = spec$physical_timing,
          omitted_interval_start_year = omitted_year,
          observations_n = nrow(reduced),
          interval_start_years_n = n_distinct(reduced$interval_start_year),
          estimate_per_full_data_predictor_sd = NA_real_,
          estimate_per_increment = NA_real_,
          hc3_conf_low_per_increment = NA_real_,
          hc3_conf_high_per_increment = NA_real_,
          status = "insufficient reduced support"
        ))
      }
      reduced_fit <- lm(
        apparent_net_rate_ln_per_day ~
          reporting_unit + seasonal_sin + seasonal_cos + predictor_z,
        data = reduced
      )
      reduced_vcov <- hc3_vcov(reduced_fit)
      reduced_estimate <- coef(reduced_fit)["predictor_z"]
      reduced_se <- sqrt(reduced_vcov["predictor_z", "predictor_z"])
      reduced_df <- df.residual(reduced_fit)
      reduced_critical <- qt(0.975, reduced_df)
      increment_multiplier <- spec$effect_increment / full_predictor_sd
      hc3_estimable <- is.finite(reduced_se)
      tibble(
        model_id = spec$model_id,
        response_domain = spec$response_domain,
        physical_indicator = spec$physical_indicator,
        physical_timing = spec$physical_timing,
        omitted_interval_start_year = omitted_year,
        observations_n = nrow(reduced),
        interval_start_years_n = n_distinct(reduced$interval_start_year),
        estimate_per_full_data_predictor_sd = reduced_estimate,
        estimate_per_increment = reduced_estimate * increment_multiplier,
        hc3_conf_low_per_increment = if_else(
          hc3_estimable,
          (reduced_estimate - reduced_critical * reduced_se) *
            increment_multiplier,
          NA_real_
        ),
        hc3_conf_high_per_increment = if_else(
          hc3_estimable,
          (reduced_estimate + reduced_critical * reduced_se) *
            increment_multiplier,
          NA_real_
        ),
        status = if_else(
          hc3_estimable, "fit",
          "coefficient fit; HC3 not estimable due perfect leverage"
        )
      )
    })
  }
)

# Influence and leave-one-interval-out diagnostics are exported for every
# depth-by-indicator-by-timing fit. These diagnostics do not create additional
# hypothesis tests; they show whether a coefficient is concentrated in one
# interval or year in this sparse, endpoint-sharing observational record.
all_year_depth_lag_influence <- map_dfr(
  seq_along(all_year_depth_lag_model_fits),
  function(model_index) {
    fit_object <- all_year_depth_lag_model_fits[[model_index]]
    spec <- depth_lag_model_specifications[model_index, ]
    d <- fit_object$data
    fit <- fit_object$full_model
    if (is.null(fit) || nrow(d) == 0L) return(tibble())
    parameters_n <- length(coef(fit))
    leverage_threshold <- 2 * parameters_n / nrow(d)
    cooks_threshold <- 4 / nrow(d)
    dfbeta_threshold <- 2 / sqrt(nrow(d))
    predictor_dfbeta <- dfbetas(fit)[, "predictor_z"]
    tibble(
      model_id = spec$model_id,
      response_domain = spec$response_domain,
      physical_indicator = spec$physical_indicator,
      physical_timing = spec$physical_timing,
      interval_id = d$interval_id,
      interval_start_date = d$interval_start_date,
      interval_end_date = d$interval_end_date,
      interval_start_year = d$interval_start_year,
      reporting_unit = as.character(d$reporting_unit),
      externally_studentized_residual = rstudent(fit),
      cooks_distance = cooks.distance(fit),
      hat_value = hatvalues(fit),
      predictor_dfbeta = predictor_dfbeta,
      leverage_threshold_2p_over_n = leverage_threshold,
      cooks_threshold_4_over_n = cooks_threshold,
      absolute_dfbeta_threshold_2_over_sqrt_n = dfbeta_threshold,
      high_leverage = hat_value > leverage_threshold,
      high_cooks_distance = cooks_distance > cooks_threshold,
      high_absolute_predictor_dfbeta =
        abs(predictor_dfbeta) > dfbeta_threshold
    )
  }
)

all_year_depth_lag_leave_one_interval_out <- map_dfr(
  seq_along(all_year_depth_lag_model_fits),
  function(model_index) {
    fit_object <- all_year_depth_lag_model_fits[[model_index]]
    spec <- depth_lag_model_specifications[model_index, ]
    d <- fit_object$data
    if (is.null(fit_object$full_model) || nrow(d) == 0L) return(tibble())
    full_predictor_sd <- fit_object$coefficient$raw_predictor_sd[[1]]
    map_dfr(seq_len(nrow(d)), function(omitted_index) {
      reduced <- d[-omitted_index, , drop = FALSE] %>% droplevels()
      sufficient_support <-
        nrow(reduced) >= 12L &&
        n_distinct(reduced$interval_start_year) >= 4L &&
        n_distinct(reduced$reporting_unit) >= 2L
      if (!sufficient_support) {
        return(tibble(
          model_id = spec$model_id,
          response_domain = spec$response_domain,
          physical_indicator = spec$physical_indicator,
          physical_timing = spec$physical_timing,
          omitted_interval_id = d$interval_id[omitted_index],
          omitted_interval_start_date = d$interval_start_date[omitted_index],
          omitted_interval_end_date = d$interval_end_date[omitted_index],
          observations_n = nrow(reduced),
          estimate_per_increment = NA_real_,
          status = "insufficient reduced support"
        ))
      }
      reduced_fit <- tryCatch(
        lm(
          apparent_net_rate_ln_per_day ~
            reporting_unit + seasonal_sin + seasonal_cos + predictor_z,
          data = reduced
        ),
        error = function(e) NULL
      )
      reduced_estimate <- if (is.null(reduced_fit)) {
        NA_real_
      } else {
        unname(coef(reduced_fit)["predictor_z"])
      }
      tibble(
        model_id = spec$model_id,
        response_domain = spec$response_domain,
        physical_indicator = spec$physical_indicator,
        physical_timing = spec$physical_timing,
        omitted_interval_id = d$interval_id[omitted_index],
        omitted_interval_start_date = d$interval_start_date[omitted_index],
        omitted_interval_end_date = d$interval_end_date[omitted_index],
        observations_n = nrow(reduced),
        estimate_per_increment =
          reduced_estimate * spec$effect_increment / full_predictor_sd,
        status = if_else(
          is.finite(reduced_estimate), "fit", "fit failed or singular"
        )
      )
    })
  }
)

all_year_depth_lag_model_diagnostics <- all_year_depth_lag_influence %>%
  group_by(
    model_id, response_domain, physical_indicator, physical_timing
  ) %>%
  summarise(
    observations_n = n(),
    parameters_n = round(first(leverage_threshold_2p_over_n) * n() / 2),
    maximum_hat_value = max(hat_value, na.rm = TRUE),
    high_leverage_intervals_n = sum(high_leverage, na.rm = TRUE),
    maximum_cooks_distance = max(cooks_distance, na.rm = TRUE),
    high_cooks_distance_intervals_n =
      sum(high_cooks_distance, na.rm = TRUE),
    maximum_absolute_predictor_dfbeta =
      max(abs(predictor_dfbeta), na.rm = TRUE),
    high_absolute_predictor_dfbeta_intervals_n =
      sum(high_absolute_predictor_dfbeta, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(
    map_dfr(
      seq_along(all_year_depth_lag_model_fits),
      function(model_index) {
        fit_object <- all_year_depth_lag_model_fits[[model_index]]
        spec <- depth_lag_model_specifications[model_index, ]
        if (is.null(fit_object$full_model)) return(tibble())
        tibble(
          model_id = spec$model_id,
          design_matrix_condition_number = kappa(
            model.matrix(fit_object$full_model), exact = TRUE
          )
        )
      }
    ),
    by = "model_id"
  ) %>%
  left_join(
    all_year_depth_lag_leave_one_interval_out %>%
      filter(status == "fit") %>%
      group_by(model_id) %>%
      summarise(
        leave_one_interval_estimate_min =
          min(estimate_per_increment, na.rm = TRUE),
        leave_one_interval_estimate_max =
          max(estimate_per_increment, na.rm = TRUE),
        leave_one_interval_signs_n =
          n_distinct(sign(estimate_per_increment)),
        .groups = "drop"
      ),
    by = "model_id"
  ) %>%
  left_join(
    all_year_depth_lag_leave_one_year_out %>%
      filter(status == "fit", is.finite(estimate_per_increment)) %>%
      group_by(model_id) %>%
      summarise(
        leave_one_year_estimate_min =
          min(estimate_per_increment, na.rm = TRUE),
        leave_one_year_estimate_max =
          max(estimate_per_increment, na.rm = TRUE),
        leave_one_year_signs_n = n_distinct(sign(estimate_per_increment)),
        .groups = "drop"
      ),
    by = "model_id"
  ) %>%
  left_join(
    all_year_depth_lag_model_coefficients %>%
      select(
        model_id, cell_intervals_n, filament_intervals_n,
        reporting_unit_support_flag,
        lag_predictor_response_start_observations_n,
        lag_predictor_response_start_observations_fraction
      ),
    by = "model_id"
  ) %>%
  mutate(
    diagnostic_interpretation = paste(
      "Influence thresholds are hat > 2p/n and Cook's distance > 4/n.",
      "Leave-one-interval and leave-one-start-year ranges are descriptive;",
      "adjacent rates share endpoints and reporting unit is confounded with era."
    )
  )

all_year_depth_lag_support_by_year <-
  all_year_domain_growth_intervals %>%
  filter(rate_included) %>%
  group_by(
    response_domain, response_label, response_order,
    interval_start_year, start_counting_unit
  ) %>%
  summarise(
    rate_intervals_n = n(),
    response_gap_intervals_n = sum(standard_gap_eligible, na.rm = TRUE),
    current_schmidt_model_supported_n = sum(
      standard_gap_eligible & is.finite(schmidt_interval_mean_j_m2),
      na.rm = TRUE
    ),
    current_mld_model_supported_n = sum(
      standard_gap_eligible &
        is.finite(mld_interval_mean_censor_safe_m),
      na.rm = TRUE
    ),
    lagged_schmidt_model_supported_n = sum(
      standard_gap_eligible & lag_window_standard_gap_eligible %in% TRUE &
        is.finite(schmidt_lagged_interval_mean_j_m2),
      na.rm = TRUE
    ),
    lagged_mld_model_supported_n = sum(
      standard_gap_eligible & lag_window_standard_gap_eligible %in% TRUE &
        is.finite(mld_lagged_interval_mean_censor_safe_m),
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  arrange(response_order, interval_start_year)

all_year_depth_band_rate_exclusion_summary <-
  all_year_domain_growth_intervals %>%
  mutate(
    inclusion_status = if_else(
      rate_included, "included positive same-unit interval", exclusion_reason
    )
  ) %>%
  count(
    response_domain, response_label, response_order, inclusion_status,
    name = "intervals_n"
  ) %>%
  arrange(response_order, desc(intervals_n))

all_year_rate_support_by_year <- all_year_growth_intervals %>%
  filter(rate_included) %>%
  group_by(interval_start_year, start_counting_unit) %>%
  summarise(
    rate_intervals_n = n(),
    standard_gap_intervals_n = sum(standard_gap_eligible),
    schmidt_supported_n = sum(is.finite(schmidt_interval_mean_j_m2)),
    any_mld_supported_n = sum(is.finite(mld_interval_mean_known_m)),
    exact_mld_model_supported_n = sum(
      is.finite(mld_interval_mean_censor_safe_m)
    ),
    .groups = "drop"
  )

all_year_rate_exclusion_summary <- all_year_growth_intervals %>%
  mutate(
    inclusion_status = if_else(
      rate_included, "included positive same-unit interval", exclusion_reason
    )
  ) %>%
  count(inclusion_status, name = "intervals_n") %>%
  arrange(desc(intervals_n))

# ---- Redistribution versus sampled-column decline --------------------------

redistribution_intervals <- occurrence_profiles %>%
  group_by(occurrence_year, occurrence_label, expected_positive_unit) %>%
  arrange(date, .by_group = TRUE) %>%
  transmute(
    interval_start_date = date,
    interval_end_date = lead(date),
    elapsed_days = as.numeric(lead(date) - date),
    start_complete = core_profile_complete,
    end_complete = lead(core_profile_complete),
    start_unit = profile_counting_unit,
    end_unit = lead(profile_counting_unit),
    start_upper_5_40 = upper_5_40_inventory_units_m2,
    end_upper_5_40 = lead(upper_5_40_inventory_units_m2),
    start_deeper_60_90 = deeper_60_90_inventory_units_m2,
    end_deeper_60_90 = lead(deeper_60_90_inventory_units_m2),
    start_total_5_90 = total_5_90_inventory_units_m2,
    end_total_5_90 = lead(total_5_90_inventory_units_m2),
    start_deeper_fraction = deeper_fraction_of_total_5_90,
    end_deeper_fraction = lead(deeper_fraction_of_total_5_90)
  ) %>%
  filter(!is.na(interval_end_date)) %>%
  ungroup() %>%
  mutate(
    unit_compatible =
      start_unit == expected_positive_unit &
      end_unit == expected_positive_unit,
    interval_eligible =
      start_complete & end_complete & unit_compatible &
      is.finite(start_upper_5_40) & is.finite(end_upper_5_40) &
      is.finite(start_deeper_60_90) & is.finite(end_deeper_60_90) &
      is.finite(start_total_5_90) & is.finite(end_total_5_90),
    exclusion_reason = case_when(
      interval_eligible ~ NA_character_,
      !start_complete | !end_complete ~
        "one or both endpoint profiles incomplete",
      !unit_compatible ~ "endpoint counting units incompatible",
      TRUE ~ "one or more endpoint inventories missing"
    ),
    upper_change_units_m2 = if_else(
      interval_eligible, end_upper_5_40 - start_upper_5_40, NA_real_
    ),
    deeper_change_units_m2 = if_else(
      interval_eligible, end_deeper_60_90 - start_deeper_60_90, NA_real_
    ),
    total_change_units_m2 = if_else(
      interval_eligible, end_total_5_90 - start_total_5_90, NA_real_
    ),
    deeper_fraction_change = if_else(
      interval_eligible,
      end_deeper_fraction - start_deeper_fraction,
      NA_real_
    )
  ) %>%
  left_join(
    physical_match_audit %>%
      select(
        occurrence_year, interval_start_date, interval_end_date,
        maximum_known_interval_mld_m, any_interval_mld_censored,
        mld_reached_or_exceeded_90_m
      ),
    by = c("occurrence_year", "interval_start_date", "interval_end_date")
  ) %>%
  mutate(
    redistribution_assessment = case_when(
      !interval_eligible ~ "not assessed",
      upper_change_units_m2 < 0 & deeper_change_units_m2 > 0 &
        total_change_units_m2 < 0 ~
        "deeper redistribution signal plus sampled-column inventory decline",
      upper_change_units_m2 < 0 & deeper_change_units_m2 > 0 &
        total_change_units_m2 >= 0 ~
        "deeper redistribution signal without sampled-column inventory decline",
      upper_change_units_m2 < 0 & deeper_change_units_m2 <= 0 &
        total_change_units_m2 < 0 ~
        "decline across sampled upper and deeper bands",
      total_change_units_m2 < 0 ~
        "sampled-column inventory decline without a simple redistribution signature",
      total_change_units_m2 > 0 ~
        "sampled-column accumulation",
      TRUE ~ "no sampled-column inventory change"
    ),
    boundary_interpretation = case_when(
      mld_reached_or_exceeded_90_m ~ paste(
        "Boundary-limited: MLD reached or exceeded the deepest sampled",
        "phytoplankton depth, so redistribution below 90 m cannot be",
        "separated from whole-population loss."
      ),
      TRUE ~ paste(
        "MLD did not demonstrably reach 90 m during the interval;",
        "lateral exchange, export, and biological change remain unresolved."
      )
    )
  ) %>%
  left_join(
    observed_biological_transitions %>%
      select(
        occurrence_year, observed_peak_date,
        first_decline_observation_date
      ),
    by = "occurrence_year"
  ) %>%
  mutate(
    observed_peak_decline_interval =
      interval_start_date == observed_peak_date &
      interval_end_date == first_decline_observation_date
  )

# ---- Programmatic methods and manuscript statistics ------------------------

methods_table <- tribble(
  ~item, ~value,
  "analysis_scope",
  paste(
    "Observation-bounded seasonal physical transitions, 2005-2025;",
    "biological timing and association focus on the 2011 and 2021",
    "Leptolyngbya occurrences; apparent-rate associations are additionally",
    "evaluated across every year with eligible positive consecutive profiles."
  ),
  "season_definition",
  paste(
    "Season year begins before the focal summer; transition searches use",
    "observations from 1 July through 31 March of the following year.",
    "The Schmidt seasonal maximum is the observed maximum from 1 June",
    "through 31 October."
  ),
  "sustained_transition_rule",
  paste(
    "First of two consecutive observed directional changes, requiring three",
    "consecutive observations. No minimum magnitude is imposed. Transition",
    "uncertainty is the interval from the last preceding observation to the",
    "first indicating observation; the third observation confirms sustainment.",
    "This screening rule can identify summer fluctuations and is not alone",
    "interpreted as termination of the seasonal opportunity window."
  ),
  "mld_definition",
  paste(
    "Corrected surface-referenced TEOS-10 density threshold: linearly",
    "interpolated first depth below 5 m that is 0.1 kg m^-3 above the mean density of valid 1 m bins from 1 through 5 m.",
    "Right-censored no-crossing casts remain lower bounds."
  ),
  "mld_threshold_censoring",
  paste(
    "A censored lower bound at or above 20, 30, 40, or 90 m proves that the",
    "threshold was reached; a lower bound below a threshold is indeterminate.",
    "Censored depths are not used as exact values in trends or regressions."
  ),
  "schmidt_definition",
  paste(
    "Whole-lake MLTP Schmidt stability in J m^-2 from profiles reaching at",
    "least 400 m. MLTP is not station-aligned with LTP biology; it is kept",
    "separate from the LTP Sahoo 1-100 m stability index."
  ),
  "disturbance_dates",
  paste(
    "Primary historical windows use 14 August in each year. For 2021,",
    "separate observed smoke scenarios use the first post-ignition NOAA HMS",
    "+ PM2.5 >=9.1 day and the first >=35.5 ug m^-3 day; both require",
    "non-interpolated PM2.5."
  ),
  "biological_inventory",
  paste(
    "Audited piecewise-linear trapezoidal integration over fixed LTP depths",
    "5, 20, 40, 60, 75, and 90 m. No abundance is extrapolated below 90 m.",
    "Upper and deeper sampled bands are 5-40 and 60-90 m."
  ),
  "counting_units",
  paste(
    "Positive 2011-2014 abundance is reported as cells and positive",
    "2021-2025 abundance as filaments. Every rate requires identical units",
    "at its two endpoints. Magnitudes are not compared across eras; reporting",
    "unit is included in all-record models but remains confounded with era."
  ),
  "apparent_rate",
  paste(
    "For response domain d (integrated 5-90 m, upper 5-40 m, or deeper",
    "60-90 m), apparent rate is r_d = [ln B_d(t2) - ln B_d(t1)] /",
    "(t2 - t1) d^-1 for strictly adjacent actual profile dates. Both endpoint",
    "inventories must be finite and positive, reported in the same recognized",
    "unit (cell or filament), and derived from globally complete profiles.",
    "No pseudocount is used, and excluded visits are not bridged."
  ),
  "global_profile_completeness",
  paste(
    "Global profile completeness requires an enumerated LTP sample at each",
    "fixed depth (5, 20, 40, 60, 75, and 90 m) at both rate endpoints.",
    "The same six-depth criterion is applied to all three response domains;",
    "a profile complete only within the upper or deeper band remains excluded."
  ),
  "physical_matching",
  paste0(
    "Interval means use observed physical values in (t1,t2]. Changes use ",
    "nearest observations within ", PHYSICAL_MATCH_TOLERANCE_DAYS,
    " days of both endpoints. Dates and signed offsets are exported; no ",
    "daily interpolation is introduced."
  ),
  "gam_turning_point",
  paste0(
    "REML Gaussian GAM of log10 positive 5-90 m inventory with a thin-plate ",
    "spline (k=5). The fitted daily maximum defines the turning date; ",
    GAM_SIMULATIONS, " coefficient simulations give a conditional 95% ",
    "interval. No pseudocount is required in the positive event window."
  ),
  "rate_models",
  paste(
    "Four prespecified one-predictor physical models are compared with an",
    "occurrence-plus-linear-seasonal-time baseline on identical support for",
    "each predictor. Primary models require both interval endpoints within",
    "1 July-31 March; the full occurrence window is a labeled sensitivity.",
    "Added physical coefficients are standardized and BH adjusted across",
    "four tests. Two separate preceding-start-state sensitivities use the",
    "latest physical observation on or before interval start within 14 days.",
    "Adjacent rates share abundance endpoints, so model intervals",
    "are conditional and exploratory."
  ),
  "all_record_rate_models",
  paste(
    "All 58 strictly consecutive positive, complete, same-unit intervals are",
    "displayed where each physical variable is observed. Adjusted regressions",
    "use the established 7-45 d and no-skipped-calendar-month sensitivity",
    "subset. Mean MLTP Schmidt stability and censor-safe mean resolved LTP",
    "MLD in (start, end] are modeled separately as standardized terms, each",
    "with reporting unit and annual sine/cosine seasonality. HC3 intervals are",
    "primary; year-clustered and leave-one-year-out estimates are diagnostics.",
    "The two-panel raw-data figure retains these two total-column",
    "contemporaneous fits, while multiplicity is evaluated in the expanded",
    "12-model family below. MLD lower-bound intervals are displayed as",
    "censored but excluded from the continuous MLD fit."
  ),
  "depth_timing_definition",
  paste(
    "Contemporaneous predictors are arithmetic means of observed physical",
    "values in the response window (t1,t2]. One-visit-lag predictors are means",
    "in the immediately preceding, nonoverlapping actual-visit window (t0,t1]",
    "and predict the biological rate over (t1,t2]. No biological visit or",
    "physical value is interpolated. The response window, and for lagged",
    "models the preceding window, independently must be 7-45 d long without",
    "a skipped calendar month. A t1 physical observation represents the",
    "response's initial state and is not strictly antecedent. An MLD mean enters",
    "an exact-value model only with resolved observations and no censored cast."
  ),
  "depth_timing_rate_models",
  paste(
    "Twelve one-predictor OLS models cross three biological response domains,",
    "two physical indicators (whole-lake MLTP Schmidt stability and LTP MLD),",
    "and two timings. Each model uses predictor-specific support and adjusts",
    "for reporting unit and annual sine/cosine seasonality. Models require at",
    "least 15 intervals, four start years, and both reporting units. HC3",
    "confidence intervals are primary; start-year-clustered, leave-one-year-out,",
    "leave-one-interval-out, leverage, Cook's-distance, and DFBETA results are",
    "diagnostics. Effects are exported per predictor SD and per 10,000 J m^-2",
    "Schmidt stability or 10 m MLD. Primary BH correction covers all 12",
    "physical coefficients; six-test within-timing corrections are secondary."
  ),
  "rate_integration_sensitivity",
  paste(
    "The primary apparent rate uses piecewise-linear trapezoidal integration",
    "between 5, 20, 40, 60, 75, and 90 m. Rate signs are audited against",
    "shallow-step and deep-step integrations on the identical profile pairs;",
    "a sign is labeled sensitive when the three schemes do not agree."
  ),
  "redistribution",
  paste(
    "Signs of changes in sampled 5-40 m, 60-90 m, and total 5-90 m",
    "inventories distinguish a deeper redistribution signal from",
    "sampled-column loss. If MLD reaches 90 m, export below sampling is unresolved."
  ),
  "causal_scope",
  paste(
    "MLD is a proxy for physical mixing conditions, not turbulent intensity.",
    "Seasonality, cross-station Schmidt measurements, sparse observations,",
    "and lack of independent disturbance replicates preclude causal claims."
  )
)

get_transition <- function(year, id) {
  physical_transitions %>%
    filter(season_year == year, definition_id == id) %>%
    slice_head(n = 1)
}

transition_2021_mld40 <- get_transition(2021L, "mld_40m_ltp")
transition_2021_mld90 <- get_transition(2021L, "mld_90m_ltp")
transition_2021_mld_sustained <- get_transition(
  2021L, "mld_sustained_ltp"
)
transition_2021_schmidt_sustained <- get_transition(
  2021L, "schmidt_sustained_decline_mltp"
)
transition_2021_schmidt_half <- get_transition(
  2021L, "schmidt_below_50pct_mltp"
)

peak_decline_redistribution <- redistribution_intervals %>%
  filter(observed_peak_decline_interval)

piecewise_fit_summary <- anchored_piecewise_models %>%
  filter(status == "fit")
piecewise_best_delta_aicc <- max(
  piecewise_fit_summary$delta_aicc_linear_minus_anchored,
  na.rm = TRUE
)
piecewise_post_intervals_include_zero <- all(
  piecewise_fit_summary$post_slope_95_lower <= 0 &
    piecewise_fit_summary$post_slope_95_upper >= 0
)
full_occurrence_selected_rate <- full_occurrence_rate_model_coefficients %>%
  filter(predictor == selected_rate_predictor$predictor) %>%
  slice_head(n = 1)
all_year_schmidt_result <- all_year_gap_rate_model_coefficients %>%
  filter(predictor == "schmidt_interval_mean_j_m2") %>%
  slice_head(n = 1)
all_year_mld_result <- all_year_gap_rate_model_coefficients %>%
  filter(predictor == "mld_interval_mean_censor_safe_m") %>%
  slice_head(n = 1)
deep_lagged_schmidt_result <- all_year_depth_lag_model_coefficients %>%
  filter(
    response_domain == "deeper_60_90",
    physical_indicator == "schmidt",
    physical_timing == "one_visit_lag"
  ) %>%
  slice_head(n = 1)
deep_lagged_schmidt_diagnostics <-
  all_year_depth_lag_model_diagnostics %>%
  filter(model_id == "deeper_60_90__schmidt__one_visit_lag") %>%
  slice_head(n = 1)
depth_lag_minimum_q12 <- min(
  all_year_depth_lag_model_coefficients$p_bh_across_12,
  na.rm = TRUE
)
depth_lag_supported_q12_n <- sum(
  all_year_depth_lag_model_coefficients$p_bh_across_12 < 0.05,
  na.rm = TRUE
)
depth_lag_aicc_improvement_2_n <- sum(
  all_year_depth_lag_model_coefficients$
    delta_aicc_season_reporting_minus_physical >= 2,
  na.rm = TRUE
)
depth_domain_rate_summary <- all_year_domain_growth_intervals %>%
  group_by(response_domain, response_label, response_order) %>%
  summarise(
    eligible_rates_n = sum(rate_included, na.rm = TRUE),
    gap_screened_rates_n = sum(
      rate_included & standard_gap_eligible, na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  left_join(
    all_year_domain_rate_sign_sensitivity %>%
      filter(standard_gap_eligible) %>%
      group_by(response_domain) %>%
      summarise(
        integration_sensitive_sign_n = sum(
          !rate_sign_consistent, na.rm = TRUE
        ),
        .groups = "drop"
      ),
    by = "response_domain"
  ) %>%
  arrange(response_order)
total_domain_rate_summary <- depth_domain_rate_summary %>%
  filter(response_domain == "total_5_90")
upper_domain_rate_summary <- depth_domain_rate_summary %>%
  filter(response_domain == "upper_5_40")
deeper_domain_rate_summary <- depth_domain_rate_summary %>%
  filter(response_domain == "deeper_60_90")
total_lagged_mld_result <- all_year_depth_lag_model_coefficients %>%
  filter(
    response_domain == "total_5_90",
    physical_indicator == "mld",
    physical_timing == "one_visit_lag"
  ) %>%
  slice_head(n = 1)
all_year_rate_n <- sum(all_year_growth_intervals$rate_included)
all_year_gap_rate_n <- sum(
  all_year_growth_intervals$rate_included &
    all_year_growth_intervals$standard_gap_eligible
)
all_year_rate_years_n <- n_distinct(
  all_year_growth_intervals$interval_start_year[
    all_year_growth_intervals$rate_included
  ]
)
all_year_schmidt_display_n <- sum(
  all_year_growth_intervals$rate_included &
    is.finite(all_year_growth_intervals$schmidt_interval_mean_j_m2)
)
all_year_mld_display_n <- sum(
  all_year_growth_intervals$rate_included &
    is.finite(all_year_growth_intervals$mld_interval_mean_known_m)
)
all_year_mld_censored_display_n <- sum(
  all_year_growth_intervals$rate_included &
    all_year_growth_intervals$mld_interval_mean_status ==
      "right-censored lower-bound mean",
  na.rm = TRUE
)
all_year_sign_sensitive_n <- sum(
  all_year_rate_sign_sensitivity$standard_gap_eligible &
    !all_year_rate_sign_sensitivity$rate_sign_consistent,
  na.rm = TRUE
)
all_year_2021_peak_decline_sensitivity <-
  all_year_rate_sign_sensitivity %>%
  filter(
    interval_start_date == as.Date("2021-11-29"),
    interval_end_date == as.Date("2021-12-17")
  ) %>%
  slice_head(n = 1)

manuscript_statistics <- bind_rows(
  tibble(
    statistic = "First qualified wildfire-smoke exposure after ignition",
    value = first_qualified_smoke$pm25_ug_m3,
    value_date = as.character(first_qualified_smoke$date),
    units_or_scope = "ug m^-3; NOAA HMS + PM2.5 >=9.1",
    method = "Observed non-interpolated PM2.5 and over-lake HMS smoke",
    interpretation = "Current project smoke-day onset sensitivity"
  ),
  tibble(
    statistic = "First substantial wildfire-smoke exposure after ignition",
    value = first_substantial_smoke$pm25_ug_m3,
    value_date = as.character(first_substantial_smoke$date),
    units_or_scope = "ug m^-3; NOAA HMS + PM2.5 >=35.5",
    method = "Observed non-interpolated PM2.5 and over-lake HMS smoke",
    interpretation = paste(
      "Prespecified substantial category; exposure is wildfire-qualified",
      "but cannot be uniquely sourced to the Caldor Fire"
    )
  ),
  tibble(
    statistic = c(
      "2021 LTP MLD 40 m crossing: last below",
      "2021 LTP MLD 40 m crossing: first above",
      "2021 LTP MLD 90 m crossing: last below",
      "2021 LTP MLD 90 m crossing: first above",
      "2021 integrated abundance GAM turning date",
      "2021 integrated abundance GAM lower 95% date",
      "2021 integrated abundance GAM upper 95% date"
    ),
    value = c(
      transition_2021_mld40$last_preceding_value,
      transition_2021_mld40$first_indicating_value,
      transition_2021_mld90$last_preceding_value,
      transition_2021_mld90$first_indicating_value,
      NA_real_, NA_real_, NA_real_
    ),
    value_date = c(
      as.character(
        transition_2021_mld40$last_observation_preceding_transition
      ),
      as.character(
        transition_2021_mld40$first_observation_indicating_transition
      ),
      as.character(
        transition_2021_mld90$last_observation_preceding_transition
      ),
      as.character(
        transition_2021_mld90$first_observation_indicating_transition
      ),
      as.character(gam_turning_summary$turning_date),
      as.character(gam_turning_summary$turning_lower),
      as.character(gam_turning_summary$turning_upper)
    ),
    units_or_scope = c(
      rep("m; corrected LTP density-threshold MLD", 4),
      rep("date; 5-90 m reported-filament inventory GAM", 3)
    ),
    method = c(
      rep("Observation-bounded threshold crossing", 4),
      "Maximum of fitted daily GAM",
      "2.5th percentile of coefficient simulations",
      "97.5th percentile of coefficient simulations"
    ),
    interpretation = c(
      rep("Physical threshold sensitivity; no crossing-date interpolation", 4),
      rep("Conditional on the prespecified GAM", 3)
    )
  ),
  observed_biological_transitions %>%
    transmute(
      statistic = paste0(
        occurrence_year,
        " observed peak-to-next-decline transition"
      ),
      value = transition_rate_ln_per_day,
      value_date = paste(
        transition_lower_date, transition_upper_date, sep = " to "
      ),
      units_or_scope = paste0(
        "ln(", inventory_unit, " m^-2) d^-1; fixed 5-90 m"
      ),
      method = status,
      interpretation = paste(
        "Observed transition interval; a later rebound does not erase the",
        "initial decline and is retained in the full interval table"
      )
    ),
  selected_rate_predictor %>%
    transmute(
      statistic = paste0(
        "Selected descriptive rate association: ", predictor_label
      ),
      value = estimate_per_predictor_sd,
      value_date = NA_character_,
      units_or_scope = "ln inventory d^-1 per predictor SD",
      method = paste0(
        "Adjusted for occurrence and linear seasonal day; 95% CI ",
        signif(conf_low, 3), " to ", signif(conf_high, 3),
        "; BH q=", signif(p_bh, 3),
        "; delta AICc vs time-only=",
        signif(delta_aicc_time_minus_time_plus_physical, 3)
      ),
      interpretation = paste(
        "Largest within-support AICc change among four focal July-March",
        "models; model-conditional because adjacent rates share endpoints",
        "and the two occurrences are not independent event replicates"
      )
    ),
  all_year_depth_lag_model_coefficients %>%
    arrange(response_order, physical_indicator, timing_order) %>%
    transmute(
      statistic = paste0(
        "Depth-by-timing apparent-rate association: ", response_label,
        "; ", predictor_label, "; ", physical_timing_label
      ),
      value = estimate_per_increment,
      value_date = NA_character_,
      units_or_scope = paste("ln inventory d^-1", effect_increment_label),
      method = paste0(
        "Reporting-unit + annual sine/cosine adjusted OLS; HC3 95% CI ",
        signif(hc3_conf_low_per_increment, 3), " to ",
        signif(hc3_conf_high_per_increment, 3),
        "; nominal p=", signif(hc3_p_value, 3),
        "; BH q12=", signif(p_bh_across_12, 3),
        "; within-timing q6=", signif(p_bh_within_timing_6, 3),
        "; delta AICc baseline-minus-physical=",
        signif(delta_aicc_season_reporting_minus_physical, 3),
        "; n=", observations_n, " (cell=", cell_intervals_n,
        ", filament=", filament_intervals_n, ")"
      ),
      interpretation = case_when(
        p_bh_across_12 < 0.05 ~ paste(
          "Association retained after the primary 12-test correction;",
          "observational and not evidence of a mixing mechanism."
        ),
        physical_timing == "one_visit_lag" &
          physical_indicator == "mld" ~ paste(
            "Association did not retain support after the primary 12-test",
            "correction. The previous-visit MLD mean often includes an",
            "initial-state observation on t1 and is not strictly antecedent."
          ),
        TRUE ~ paste(
          "Association did not retain support after the primary 12-test",
          "correction; observational and not evidence of a mixing mechanism."
        )
      )
    ),
  tibble(
    statistic = "Apparent-rate sign sensitivity to vertical integration",
    value = all_year_sign_sensitive_n,
    value_date = "all eligible gap-screened intervals",
    units_or_scope = paste0(
      "intervals of ", all_year_gap_rate_n, " gap-screened rates"
    ),
    method = paste(
      "Piecewise-linear primary integration compared with shallow-step and",
      "deep-step integrations at the six fixed depths"
    ),
    interpretation = paste0(
      "The 2021-11-29 to 2021-12-17 rate ranges from ",
      signif(all_year_2021_peak_decline_sensitivity$rate_shallow_step, 3),
      " to ",
      signif(all_year_2021_peak_decline_sensitivity$rate_deep_step, 3),
      " ln inventory d^-1 and changes sign across schemes."
    )
  ),
  tibble(
    statistic = c(
      "Best anchored-piecewise AICc improvement over linear time",
      paste0(
        "Full-occurrence sensitivity: ",
        full_occurrence_selected_rate$predictor_label
      )
    ),
    value = c(
      piecewise_best_delta_aicc,
      full_occurrence_selected_rate$estimate_per_predictor_sd
    ),
    value_date = NA_character_,
    units_or_scope = c(
      "linear-model AICc minus anchored-piecewise AICc",
      "ln inventory d^-1 per predictor SD"
    ),
    method = c(
      paste0(
        "Four fits at lower/upper bounds of two physical screens; all ",
        "post-break 95% intervals include zero=",
        piecewise_post_intervals_include_zero
      ),
      paste0(
        "Full occurrence-window model; BH q=",
        signif(full_occurrence_selected_rate$p_bh, 3),
        "; delta AICc vs time-only=",
        signif(
          full_occurrence_selected_rate$delta_aicc_time_minus_time_plus_physical,
          3
        )
      )
    ),
    interpretation = c(
      "No anchored breakpoint improved on linear time by 2 AICc units",
      paste(
        "Broader-season sensitivity only; not the primary autumn-window",
        "test and not robust evidence of independent replication"
      )
    )
  ),
  peak_decline_redistribution %>%
    transmute(
      statistic = paste0(
        occurrence_year,
        " peak-decline sampled-column inventory change"
      ),
      value = total_change_units_m2,
      value_date = paste(
        interval_start_date, interval_end_date, sep = " to "
      ),
      units_or_scope = paste0(
        expected_positive_unit, " m^-2 over fixed 5-90 m"
      ),
      method = paste0(
        "Upper change=", signif(upper_change_units_m2, 4),
        "; deeper change=", signif(deeper_change_units_m2, 4)
      ),
      interpretation = paste(
        redistribution_assessment, boundary_interpretation
      )
    )
)

physical_window_sensitivity_summary <- physical_opportunity_windows %>%
  filter(disturbance_scenario == "hypothetical_14_august") %>%
  group_by(
    definition_id, definition_label, analysis_role, metric, station, units
  ) %>%
  summarise(
    seasons_total_n = n(),
    seasons_bracketed_n = sum(status == "bracketed"),
    seasons_not_bracketed_n = sum(status != "bracketed"),
    median_lower_days = median(
      opportunity_window_lower_days[status == "bracketed"], na.rm = TRUE
    ),
    median_upper_days = median(
      opportunity_window_upper_days[status == "bracketed"], na.rm = TRUE
    ),
    minimum_lower_days = min(
      opportunity_window_lower_days[status == "bracketed"], na.rm = TRUE
    ),
    maximum_upper_days = max(
      opportunity_window_upper_days[status == "bracketed"], na.rm = TRUE
    ),
    median_transition_interval_days = median(
      transition_interval_days[status == "bracketed"], na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  mutate(
    across(
      c(
        median_lower_days, median_upper_days, minimum_lower_days,
        maximum_upper_days, median_transition_interval_days
      ),
      ~ if_else(is.infinite(.x) | is.nan(.x), NA_real_, .x)
    ),
    inference = paste(
      "Across-year descriptive distribution; missing or unbracketed seasons",
      "are not treated as non-events."
    )
  )

# ---- Write numerical and provenance outputs --------------------------------

write_csv(
  physical_transitions,
  file.path(DATA_OUT_DIR, "physical_transition_observations.csv")
)
write_csv(
  physical_opportunity_windows,
  file.path(DATA_OUT_DIR, "physical_opportunity_windows.csv")
)
write_csv(
  physical_window_sensitivity_summary,
  file.path(DATA_OUT_DIR, "physical_window_sensitivity_summary.csv")
)
write_csv(input_audit, file.path(DATA_OUT_DIR, "input_audit.csv"))
write_csv(
  ctd_2021_2022_mld_audit,
  file.path(DATA_OUT_DIR, "ctd_2021_2022_mld_audit.csv")
)
if (nrow(legacy_corrected_mld_audit) > 0L) {
  write_csv(
    legacy_corrected_mld_audit,
    file.path(DATA_OUT_DIR, "legacy_vs_corrected_mld_audit.csv")
  )
}
write_csv(
  occurrence_profiles,
  file.path(DATA_OUT_DIR, "leptolyngbya_occurrence_profiles.csv")
)
write_csv(
  growth_intervals,
  file.path(DATA_OUT_DIR, "leptolyngbya_growth_intervals.csv")
)
write_csv(
  all_year_growth_intervals,
  file.path(DATA_OUT_DIR, "all_year_leptolyngbya_growth_intervals.csv")
)
write_csv(
  all_year_physical_match_audit,
  file.path(DATA_OUT_DIR, "all_year_physical_match_audit.csv")
)
write_csv(
  all_year_rate_interpolation_sensitivity,
  file.path(DATA_OUT_DIR, "all_year_rate_interpolation_sensitivity.csv")
)
write_csv(
  all_year_rate_sign_sensitivity,
  file.path(DATA_OUT_DIR, "all_year_rate_sign_sensitivity.csv")
)
write_csv(
  all_year_rate_support_by_year,
  file.path(DATA_OUT_DIR, "all_year_rate_support_by_year.csv")
)
write_csv(
  all_year_rate_exclusion_summary,
  file.path(DATA_OUT_DIR, "all_year_rate_exclusion_summary.csv")
)
write_csv(
  physical_match_audit,
  file.path(DATA_OUT_DIR, "physical_match_audit.csv")
)
write_csv(
  observed_biological_transitions,
  file.path(DATA_OUT_DIR, "observed_biological_transitions.csv")
)
write_csv(
  gam_data,
  file.path(DATA_OUT_DIR, "gam_observations_2021_2022.csv")
)
write_csv(
  gam_prediction,
  file.path(DATA_OUT_DIR, "gam_predictions_2021_2022.csv")
)
write_csv(
  gam_turning_simulations,
  file.path(DATA_OUT_DIR, "gam_turning_date_simulations.csv")
)
write_csv(
  gam_turning_summary,
  file.path(DATA_OUT_DIR, "turning_point_summary.csv")
)
write_csv(
  physical_biological_lags,
  file.path(DATA_OUT_DIR, "physical_biological_lags.csv")
)
write_csv(
  rate_period_assignments,
  file.path(DATA_OUT_DIR, "physical_period_rate_assignments.csv")
)
write_csv(
  physical_period_rate_summary,
  file.path(DATA_OUT_DIR, "physical_period_rate_summary.csv")
)
write_csv(
  physical_period_rate_contrasts,
  file.path(DATA_OUT_DIR, "physical_period_rate_contrasts.csv")
)
write_csv(
  anchored_piecewise_models,
  file.path(DATA_OUT_DIR, "anchored_piecewise_models.csv")
)
write_csv(
  rate_model_comparison,
  file.path(DATA_OUT_DIR, "rate_model_comparison.csv")
)
write_csv(
  rate_model_coefficients,
  file.path(DATA_OUT_DIR, "rate_model_coefficients.csv")
)
write_csv(
  full_occurrence_rate_model_comparison,
  file.path(
    DATA_OUT_DIR, "rate_model_comparison_full_occurrence_sensitivity.csv"
  )
)
write_csv(
  full_occurrence_rate_model_coefficients,
  file.path(
    DATA_OUT_DIR, "rate_model_coefficients_full_occurrence_sensitivity.csv"
  )
)
write_csv(
  preceding_state_model_comparison,
  file.path(DATA_OUT_DIR, "rate_model_comparison_preceding_state.csv")
)
write_csv(
  preceding_state_model_coefficients,
  file.path(DATA_OUT_DIR, "rate_model_coefficients_preceding_state.csv")
)
write_csv(
  all_year_rate_model_comparison,
  file.path(DATA_OUT_DIR, "all_year_rate_model_comparison.csv")
)
write_csv(
  all_year_rate_model_coefficients,
  file.path(DATA_OUT_DIR, "all_year_rate_model_coefficients.csv")
)
write_csv(
  all_year_gap_rate_model_comparison,
  file.path(DATA_OUT_DIR, "all_year_gap_rate_model_comparison.csv")
)
write_csv(
  all_year_gap_rate_model_coefficients,
  file.path(DATA_OUT_DIR, "all_year_gap_rate_model_coefficients.csv")
)
write_csv(
  all_year_rate_leave_one_year_out,
  file.path(DATA_OUT_DIR, "all_year_rate_model_leave_one_year_out.csv")
)
write_csv(
  all_year_domain_growth_intervals,
  file.path(DATA_OUT_DIR, "all_year_depth_band_rates.csv")
)
write_csv(
  all_year_lagged_physical_match_audit,
  file.path(DATA_OUT_DIR, "all_year_depth_band_lagged_physical_audit.csv")
)
write_csv(
  all_year_domain_rate_interpolation_sensitivity,
  file.path(
    DATA_OUT_DIR, "all_year_depth_band_rate_interpolation_sensitivity.csv"
  )
)
write_csv(
  all_year_domain_rate_sign_sensitivity,
  file.path(DATA_OUT_DIR, "all_year_depth_band_rate_sign_sensitivity.csv")
)
write_csv(
  all_year_depth_lag_model_comparison,
  file.path(DATA_OUT_DIR, "all_year_depth_lag_model_comparison.csv")
)
write_csv(
  all_year_depth_lag_model_coefficients,
  file.path(DATA_OUT_DIR, "all_year_depth_lag_model_coefficients.csv")
)
write_csv(
  all_year_depth_lag_support_by_year,
  file.path(DATA_OUT_DIR, "all_year_depth_lag_support_by_year.csv")
)
write_csv(
  all_year_depth_band_rate_exclusion_summary,
  file.path(DATA_OUT_DIR, "all_year_depth_band_rate_exclusion_summary.csv")
)
write_csv(
  all_year_depth_lag_leave_one_year_out,
  file.path(DATA_OUT_DIR, "all_year_depth_lag_leave_one_year_out.csv")
)
write_csv(
  all_year_depth_lag_leave_one_interval_out,
  file.path(DATA_OUT_DIR, "all_year_depth_lag_leave_one_interval_out.csv")
)
write_csv(
  all_year_depth_lag_influence,
  file.path(DATA_OUT_DIR, "all_year_depth_lag_influence.csv")
)
write_csv(
  all_year_depth_lag_model_diagnostics,
  file.path(DATA_OUT_DIR, "all_year_depth_lag_model_diagnostics.csv")
)
write_csv(
  selected_rate_leave_one_out,
  file.path(DATA_OUT_DIR, "selected_rate_model_leave_one_interval_out.csv")
)
write_csv(
  selected_rate_influence,
  file.path(DATA_OUT_DIR, "selected_rate_model_influence.csv")
)
write_csv(
  redistribution_intervals,
  file.path(DATA_OUT_DIR, "redistribution_assessment.csv")
)
write_csv(methods_table, file.path(DATA_OUT_DIR, "methods.csv"))
write_csv(
  manuscript_statistics,
  file.path(DATA_OUT_DIR, "manuscript_statistics.csv")
)

# ---- Figure 1: 2021-2022 physical and biological timing --------------------

display_start <- as.Date("2021-04-01")
display_end <- as.Date("2022-06-30")

transition_bands_2021 <- physical_transitions %>%
  filter(
    season_year == 2021L,
    definition_id %in% primary_transition_ids,
    status == "bracketed"
  ) %>%
  transmute(
    definition_id,
    transition = recode(
      definition_id,
      mld_sustained_ltp = "LTP MLD directional screen",
      schmidt_sustained_decline_mltp =
        "MLTP Schmidt directional screen"
    ),
    xmin = last_observation_preceding_transition,
    xmax = first_observation_indicating_transition
  )

transition_fill <- c(
  "LTP MLD directional screen" = COL_MLD,
  "MLTP Schmidt directional screen" = COL_STABILITY
)

fire_rect <- tibble(
  xmin = FIRE_START, xmax = FIRE_END, ymin = -Inf, ymax = Inf
)

mld_ltp_display <- mld_ltp %>%
  filter(date >= display_start, date <= display_end) %>%
  arrange(date) %>%
  mutate(
    exact_line_segment = cumsum(!is.finite(mld_exact_m))
  )

plot_2021_mld <- ggplot(
  mld_ltp_display,
  aes(date, mld_plot_m)
) +
  geom_rect(
    data = fire_rect,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    inherit.aes = FALSE, fill = COL_FIRE, alpha = 0.07
  ) +
  geom_rect(
    data = transition_bands_2021 %>%
      filter(definition_id == "mld_sustained_ltp"),
    aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = transition),
    inherit.aes = FALSE, alpha = 0.14
  ) +
  geom_hline(
    yintercept = 90, linetype = "dotted", linewidth = 0.35,
    colour = "grey35"
  ) +
  geom_line(
    data = mld_ltp_display %>% filter(is.finite(mld_exact_m)),
    aes(date, mld_exact_m, group = exact_line_segment),
    colour = COL_MLD, linewidth = 0.65
  ) +
  geom_point(
    data = mld_ltp_display %>% filter(is.finite(mld_exact_m)),
    aes(date, mld_exact_m, shape = "Resolved MLD"),
    colour = COL_MLD, fill = "white", size = 2, stroke = 0.45
  ) +
  geom_point(
    data = mld_ltp_display %>% filter(is.finite(mld_lower_bound_m)),
    aes(date, mld_lower_bound_m, shape = "Right-censored lower bound"),
    colour = COL_MLD, fill = "white", size = 2.2, stroke = 0.45
  ) +
  scale_shape_manual(
    name = "MLD observation",
    values = c("Resolved MLD" = 21, "Right-censored lower bound" = 25),
    guide = guide_legend(order = 1, nrow = 1, byrow = TRUE)
  ) +
  scale_fill_manual(
    name = "Physical transition", values = transition_fill,
    limits = names(transition_fill), drop = FALSE,
    guide = guide_legend(order = 2, nrow = 1, byrow = TRUE)
  ) +
  scale_y_reverse(limits = c(170, 0), breaks = c(0, 30, 60, 90, 120, 150)) +
  scale_x_date(
    limits = c(display_start, display_end),
    date_breaks = "3 months", date_labels = "%b\n%Y"
  ) +
  labs(
    x = NULL, y = "LTP mixed-layer depth (m)", tag = "a"
  ) +
  window_theme() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

plot_2021_schmidt <- ggplot(
  schmidt %>% filter(date >= display_start, date <= display_end),
  aes(date, schmidt_j_m2)
) +
  geom_rect(
    data = fire_rect,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    inherit.aes = FALSE, fill = COL_FIRE, alpha = 0.07
  ) +
  geom_rect(
    data = transition_bands_2021 %>%
      filter(definition_id == "schmidt_sustained_decline_mltp"),
    aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = transition),
    inherit.aes = FALSE, alpha = 0.14
  ) +
  geom_line(colour = COL_STABILITY, linewidth = 0.65) +
  geom_point(
    shape = 22, colour = COL_STABILITY, fill = "white",
    size = 2, stroke = 0.45
  ) +
  scale_fill_manual(
    name = "Physical transition", values = transition_fill,
    limits = names(transition_fill), drop = FALSE,
    guide = guide_legend(order = 2, nrow = 1, byrow = TRUE)
  ) +
  guides(fill = "none") +
  scale_x_date(
    limits = c(display_start, display_end),
    date_breaks = "3 months", date_labels = "%b\n%Y"
  ) +
  scale_y_continuous(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  labs(
    x = NULL,
    y = expression("MLTP Schmidt stability (J m"^{-2}*")"),
    tag = "b"
  ) +
  window_theme() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

gam_ci_rect <- tibble(
  xmin = gam_turning_summary$turning_lower,
  xmax = gam_turning_summary$turning_upper,
  ymin = -Inf, ymax = Inf
)

# Finite rectangle bounds avoid infinite log transformations while retaining
# full-height transition shading on the positive inventory axis.
biology_rect_min <- min(
  c(
    gam_data$total_5_90_inventory_units_m2,
    gam_prediction$lower_inventory_units_m2
  ),
  na.rm = TRUE
) / 2
biology_rect_max <- max(
  c(
    gam_data$total_5_90_inventory_units_m2,
    gam_prediction$upper_inventory_units_m2
  ),
  na.rm = TRUE
) * 1.05

plot_2021_biology <- ggplot() +
  geom_rect(
    data = fire_rect %>%
      mutate(ymin = biology_rect_min, ymax = biology_rect_max),
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    inherit.aes = FALSE, fill = COL_FIRE, alpha = 0.07
  ) +
  geom_rect(
    data = transition_bands_2021,
    aes(xmin = xmin, xmax = xmax, fill = transition),
    ymin = biology_rect_min, ymax = biology_rect_max,
    inherit.aes = FALSE, alpha = 0.10
  ) +
  geom_rect(
    data = gam_ci_rect,
    aes(xmin = xmin, xmax = xmax),
    ymin = biology_rect_min, ymax = biology_rect_max,
    inherit.aes = FALSE, fill = "grey40", alpha = 0.10
  ) +
  geom_ribbon(
    data = gam_prediction,
    aes(
      date, ymin = lower_inventory_units_m2,
      ymax = upper_inventory_units_m2
    ),
    fill = COL_TOTAL, alpha = 0.16
  ) +
  geom_line(
    data = gam_prediction,
    aes(date, estimate_inventory_units_m2),
    colour = COL_TOTAL, linewidth = 0.65
  ) +
  geom_line(
    data = gam_data,
    aes(date, total_5_90_inventory_units_m2),
    colour = "grey35", linewidth = 0.4
  ) +
  geom_point(
    data = gam_data,
    aes(date, total_5_90_inventory_units_m2),
    shape = 21, colour = COL_TOTAL, fill = "white",
    size = 2, stroke = 0.45
  ) +
  geom_vline(
    xintercept = gam_turning_summary$turning_date,
    linetype = "longdash", linewidth = 0.45
  ) +
  scale_fill_manual(
    name = "Physical transition", values = transition_fill,
    limits = names(transition_fill), drop = FALSE,
    guide = guide_legend(order = 2, nrow = 1, byrow = TRUE)
  ) +
  guides(fill = "none") +
  scale_x_date(
    limits = c(display_start, display_end),
    date_breaks = "3 months", date_labels = "%b\n%Y"
  ) +
  scale_y_log10(
    limits = c(biology_rect_min, biology_rect_max),
    labels = scales::label_number(scale_cut = scales::cut_short_scale())
  ) +
  labs(
    x = NULL,
    y = expression(
      italic(Leptolyngbya)~"inventory (reported filaments m"^{-2}*"; 5-90 m)"
    ),
    tag = "c"
  ) +
  window_theme()

figure_2021 <- (
  plot_2021_mld / plot_2021_schmidt / plot_2021_biology
) +
  plot_layout(heights = c(1, 1, 1.25), guides = "collect") &
  theme(legend.position = "bottom", legend.box = "vertical")

save_figure_pair(
  figure_2021, "leptolyngbya_2021_2022_opportunity_window",
  FIGURE_WIDTH_CM, FIGURE_HEIGHT_CM
)

caption_2021 <- paste(
  "Physical and biological transition timing during 2021-2022.",
  "(a) Corrected LTP density-threshold mixed-layer depth (MLD); downward",
  "triangles are right-censored lower bounds, and the dotted line marks the",
  "deepest phytoplankton sampling depth (90 m).",
  "(b) Whole-lake Schmidt stability from qualifying deep MLTP profiles.",
  "(c) Fixed-depth 5-90 m LTP Leptolyngbya inventory and the prespecified",
  "REML GAM fit on a logarithmic ordinate; the blue ribbon is the approximate",
  "pointwise 95% interval for the fitted mean. Orange and purple bands are",
  "observation intervals for the first post-July sequences of two observed",
  "MLD increases and two Schmidt-stability declines,",
  "respectively. The black dashed line and grey band are the GAM-fitted",
  "maximum and its conditional 95% simulation interval. Firebrick shading",
  "marks the Caldor Fire window. Lines connect observations and do not imply",
  "daily physical measurements. MLTP Schmidt stability is not station-aligned",
  "with LTP biology, and temporal alignment does not establish causation."
)
writeLines(
  caption_2021,
  file.path(
    FIGURE_OUT_DIR,
    "leptolyngbya_2021_2022_opportunity_window_caption.txt"
  ),
  useBytes = TRUE
)

# ---- Figure 2: 2011 and 2021 comparison, including redistribution -----------

comparison_profile_data <- map_dfr(
  occurrence_windows$occurrence_year,
  function(year) {
    start <- season_date(year, "07-01")
    end <- season_date(year + 1L, "03-31")
    occurrence_profiles %>%
      filter(
        occurrence_year == year, date >= start, date <= end,
        core_profile_complete,
        profile_counting_unit == expected_positive_unit,
        is.finite(total_5_90_inventory_units_m2),
        total_5_90_inventory_units_m2 > 0
      ) %>%
      mutate(
        aligned_date = as.Date("2000-07-01") + as.numeric(date - start),
        normalized_total_inventory =
          total_5_90_inventory_units_m2 /
          max(total_5_90_inventory_units_m2),
        deeper_fraction_percent = 100 * deeper_fraction_of_total_5_90
      )
  }
)

comparison_mld_data <- map_dfr(
  occurrence_windows$occurrence_year,
  function(year) {
    start <- season_date(year, "07-01")
    end <- season_date(year + 1L, "03-31")
    mld_ltp %>%
      filter(date >= start, date <= end) %>%
      arrange(date) %>%
      mutate(
        occurrence_year = year,
        occurrence_label = paste(year, "occurrence"),
        aligned_date = as.Date("2000-07-01") + as.numeric(date - start),
        exact_line_segment = cumsum(!is.finite(mld_exact_m))
      )
  }
)

comparison_schmidt_data <- map_dfr(
  occurrence_windows$occurrence_year,
  function(year) {
    start <- season_date(year, "07-01")
    end <- season_date(year + 1L, "03-31")
    schmidt %>%
      filter(date >= start, date <= end) %>%
      mutate(
        occurrence_year = year,
        occurrence_label = paste(year, "occurrence"),
        aligned_date = as.Date("2000-07-01") + as.numeric(date - start)
      )
  }
)

comparison_transition_bands <- physical_transitions %>%
  filter(
    season_year %in% c(2011L, 2021L),
    definition_id %in% primary_transition_ids,
    status == "bracketed"
  ) %>%
  mutate(
    occurrence_label = paste(season_year, "occurrence"),
    season_start = as.Date(sprintf("%04d-07-01", season_year)),
    xmin = as.Date("2000-07-01") +
      as.numeric(last_observation_preceding_transition - season_start),
    xmax = as.Date("2000-07-01") +
      as.numeric(first_observation_indicating_transition - season_start),
    transition = recode(
      definition_id,
      mld_sustained_ltp = "LTP MLD directional screen",
      schmidt_sustained_decline_mltp =
        "MLTP Schmidt directional screen"
    )
  )

comparison_bio_bands <- observed_biological_transitions %>%
  mutate(
    occurrence_label = paste(occurrence_year, "occurrence"),
    season_start = as.Date(sprintf("%04d-07-01", occurrence_year)),
    xmin = as.Date("2000-07-01") +
      as.numeric(transition_lower_date - season_start),
    xmax = as.Date("2000-07-01") +
      as.numeric(transition_upper_date - season_start)
  )

aligned_aug14 <- as.Date("2000-08-14")
aligned_scale <- scale_x_date(
  limits = c(as.Date("2000-07-01"), as.Date("2001-03-31")),
  date_breaks = "2 months", date_labels = "%b"
)

comparison_inventory_plot <- ggplot(
  comparison_profile_data,
  aes(aligned_date, normalized_total_inventory)
) +
  geom_rect(
    data = comparison_transition_bands,
    aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = transition),
    inherit.aes = FALSE, alpha = 0.09
  ) +
  geom_rect(
    data = comparison_bio_bands,
    aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
    inherit.aes = FALSE, fill = "grey35", alpha = 0.10
  ) +
  geom_vline(
    xintercept = aligned_aug14, linetype = "dotted", linewidth = 0.35
  ) +
  geom_line(colour = COL_TOTAL, linewidth = 0.6) +
  geom_point(
    shape = 21, colour = COL_TOTAL, fill = "white", size = 1.8,
    stroke = 0.4
  ) +
  facet_grid(. ~ occurrence_label) +
  scale_fill_manual(
    name = "Physical transition", values = transition_fill,
    limits = names(transition_fill), drop = FALSE,
    guide = guide_legend(order = 2, nrow = 1, byrow = TRUE)
  ) +
  guides(fill = "none") +
  aligned_scale +
  scale_y_continuous(labels = scales::label_percent(accuracy = 1)) +
  labs(
    x = NULL, y = "5-90 m inventory\n(% occurrence maximum)", tag = "a"
  ) +
  window_theme() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

comparison_depth_plot <- ggplot(
  comparison_profile_data,
  aes(aligned_date, deeper_fraction_percent)
) +
  geom_rect(
    data = comparison_transition_bands,
    aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = transition),
    inherit.aes = FALSE, alpha = 0.09
  ) +
  geom_vline(
    xintercept = aligned_aug14, linetype = "dotted", linewidth = 0.35
  ) +
  geom_line(colour = COL_DEEP, linewidth = 0.6) +
  geom_point(
    shape = 22, colour = COL_DEEP, fill = "white", size = 1.8,
    stroke = 0.4
  ) +
  facet_grid(. ~ occurrence_label) +
  scale_fill_manual(
    name = "Physical transition", values = transition_fill,
    limits = names(transition_fill), drop = FALSE,
    guide = guide_legend(order = 2, nrow = 1, byrow = TRUE)
  ) +
  guides(fill = "none") +
  aligned_scale +
  scale_y_continuous(labels = scales::label_percent(scale = 1)) +
  labs(
    x = NULL,
    y = "Observed 60-90 m share\nof 5-90 m inventory (%)",
    tag = "b"
  ) +
  window_theme() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

comparison_mld_plot <- ggplot(
  comparison_mld_data,
  aes(aligned_date, mld_plot_m)
) +
  geom_rect(
    data = comparison_transition_bands %>%
      filter(definition_id == "mld_sustained_ltp"),
    aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = transition),
    inherit.aes = FALSE, alpha = 0.12
  ) +
  geom_vline(
    xintercept = aligned_aug14, linetype = "dotted", linewidth = 0.35
  ) +
  geom_hline(
    yintercept = 90, linetype = "dashed", colour = "grey35",
    linewidth = 0.3
  ) +
  geom_line(
    data = comparison_mld_data %>% filter(is.finite(mld_exact_m)),
    aes(aligned_date, mld_exact_m, group = exact_line_segment),
    colour = COL_MLD, linewidth = 0.6
  ) +
  geom_point(
    data = comparison_mld_data %>% filter(is.finite(mld_exact_m)),
    aes(aligned_date, mld_exact_m, shape = "Resolved MLD"),
    colour = COL_MLD, fill = "white", size = 1.8, stroke = 0.4
  ) +
  geom_point(
    data = comparison_mld_data %>%
      filter(is.finite(mld_lower_bound_m)),
    aes(
      aligned_date, mld_lower_bound_m,
      shape = "Right-censored lower bound"
    ),
    colour = COL_MLD, fill = "white", size = 2, stroke = 0.4
  ) +
  facet_grid(. ~ occurrence_label) +
  scale_shape_manual(
    name = "MLD observation",
    values = c("Resolved MLD" = 21, "Right-censored lower bound" = 25),
    guide = guide_legend(order = 1, nrow = 1, byrow = TRUE)
  ) +
  scale_fill_manual(
    name = "Physical transition", values = transition_fill,
    limits = names(transition_fill), drop = FALSE,
    guide = guide_legend(order = 2, nrow = 1, byrow = TRUE)
  ) +
  guides(fill = "none") +
  aligned_scale +
  scale_y_reverse(limits = c(170, 0), breaks = c(0, 30, 60, 90, 120, 150)) +
  labs(x = NULL, y = "LTP mixed-layer depth (m)", tag = "c") +
  window_theme() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

comparison_schmidt_plot <- ggplot(
  comparison_schmidt_data,
  aes(aligned_date, schmidt_j_m2)
) +
  geom_rect(
    data = comparison_transition_bands %>%
      filter(definition_id == "schmidt_sustained_decline_mltp"),
    aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = transition),
    inherit.aes = FALSE, alpha = 0.12
  ) +
  geom_vline(
    xintercept = aligned_aug14, linetype = "dotted", linewidth = 0.35
  ) +
  geom_line(colour = COL_STABILITY, linewidth = 0.6) +
  geom_point(
    shape = 22, colour = COL_STABILITY, fill = "white",
    size = 1.8, stroke = 0.4
  ) +
  facet_grid(. ~ occurrence_label) +
  scale_fill_manual(
    name = "Physical transition", values = transition_fill,
    limits = names(transition_fill), drop = FALSE,
    guide = guide_legend(order = 2, nrow = 1, byrow = TRUE)
  ) +
  aligned_scale +
  scale_y_continuous(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  labs(
    x = "Seasonal timing",
    y = expression("MLTP Schmidt stability (J m"^{-2}*")"),
    tag = "d"
  ) +
  window_theme()

comparison_figure <- (
  comparison_inventory_plot /
    comparison_depth_plot /
    comparison_mld_plot /
    comparison_schmidt_plot
) +
  plot_layout(heights = c(1, 1, 1.1, 1), guides = "collect") &
  theme(legend.position = "bottom", legend.box = "vertical")

save_figure_pair(
  comparison_figure, "leptolyngbya_2011_2021_comparison",
  FIGURE_WIDTH_CM, FIGURE_HEIGHT_CM
)

comparison_caption <- paste(
  "Seasonal comparison of the 2011 and 2021 Leptolyngbya occurrences.",
  "(a) Total fixed-depth 5-90 m inventory normalized within each occurrence;",
  "normalization is necessary because positive values were reported as cells",
  "in 2011 and filaments in 2021-2022. Grey bands bound the observed",
  "peak-to-next-decline transition. (b) Fraction of the 5-90 m inventory in the",
  "observed 60-90 m band. (c) Corrected LTP mixed-layer depth, with censored",
  "lower bounds shown as triangles and the 90 m sampling boundary dashed.",
  "(d) Whole-lake MLTP Schmidt stability. Orange and purple bands bound the",
  "first post-July two-change directional screens for MLD and Schmidt",
  "stability; the dotted vertical line is 14 August. The 5-40 and 60-90 m",
  "bands do not exhaust the 5-90 m integral because the 40-60 m interval is",
  "not assigned to either descriptive band. MLTP Schmidt stability is a",
  "cross-station physical indicator."
)
writeLines(
  comparison_caption,
  file.path(
    FIGURE_OUT_DIR, "leptolyngbya_2011_2021_comparison_caption.txt"
  ),
  useBytes = TRUE
)

# ---- Figure 3: all-record apparent rates and physical indicators -----------

# Retain the focal selected-model data for the focal-occurrence report and
# export, while replacing the displayed eight-point plot with the requested
# all-record view.
selected_name <- selected_rate_predictor$predictor
selected_label <- selected_rate_predictor$predictor_label
selected_units <- selected_rate_predictor$predictor_units
rate_plot_data <- selected_rate_model_data %>%
  mutate(selected_predictor_value = predictor_raw)

build_adjusted_prediction_grid <- function(fit_object) {
  d <- fit_object$data
  fit <- fit_object$full_model
  if (is.null(fit) || nrow(d) == 0L) return(tibble())
  predictor_grid <- tibble(
    grid_id = seq_len(200L),
    predictor_raw = seq(
      min(d$predictor_raw), max(d$predictor_raw), length.out = 200L
    )
  ) %>%
    mutate(
      predictor_z =
        (predictor_raw - mean(d$predictor_raw)) / sd(d$predictor_raw)
    )
  expanded <- crossing(
    grid_id = predictor_grid$grid_id,
    observation_id = seq_len(nrow(d))
  ) %>%
    left_join(predictor_grid, by = "grid_id") %>%
    mutate(
      reporting_unit = factor(
        as.character(d$reporting_unit[observation_id]),
        levels = levels(d$reporting_unit)
      ),
      seasonal_sin = d$seasonal_sin[observation_id],
      seasonal_cos = d$seasonal_cos[observation_id]
    )
  design <- model.matrix(delete.response(terms(fit)), data = expanded)
  average_design <- rowsum(
    design, group = expanded$grid_id, reorder = TRUE
  ) / nrow(d)
  estimate <- as.vector(average_design %*% coef(fit))
  standard_error <- sqrt(diag(
    average_design %*% fit_object$hc3_vcov %*% t(average_design)
  ))
  critical <- qt(0.975, df = df.residual(fit))
  predictor_grid %>%
    transmute(
      predictor_raw, fit = estimate,
      conf_low = estimate - critical * standard_error,
      conf_high = estimate + critical * standard_error
    )
}

schmidt_all_year_index <- match(
  "schmidt_interval_mean_j_m2",
  all_year_predictor_specifications$predictor
)
mld_all_year_index <- match(
  "mld_interval_mean_censor_safe_m",
  all_year_predictor_specifications$predictor
)
schmidt_all_year_fit <- all_year_gap_rate_model_fits[[
  schmidt_all_year_index
]]
mld_all_year_fit <- all_year_gap_rate_model_fits[[mld_all_year_index]]
schmidt_all_year_coefficient <- all_year_depth_lag_model_coefficients %>%
  filter(
    response_domain == "total_5_90",
    physical_indicator == "schmidt",
    physical_timing == "contemporaneous"
  ) %>%
  slice_head(n = 1)
mld_all_year_coefficient <- all_year_depth_lag_model_coefficients %>%
  filter(
    response_domain == "total_5_90",
    physical_indicator == "mld",
    physical_timing == "contemporaneous"
  ) %>%
  slice_head(n = 1)

schmidt_rate_plot_data <- all_year_growth_intervals %>%
  filter(rate_included, is.finite(schmidt_interval_mean_j_m2)) %>%
  mutate(
    physical_value = schmidt_interval_mean_j_m2,
    panel = "Mean MLTP Schmidt stability"
  )
mld_rate_plot_data <- all_year_growth_intervals %>%
  filter(rate_included, is.finite(mld_interval_mean_known_m)) %>%
  mutate(
    physical_value = mld_interval_mean_known_m,
    mld_support = factor(
      if_else(
        mld_interval_mean_status == "resolved interval mean",
        "Resolved interval mean",
        "Right-censored mean lower bound"
      ),
      levels = c(
        "Resolved interval mean",
        "Right-censored mean lower bound"
      )
    ),
    panel = "Mean observed LTP mixed-layer depth"
  )

schmidt_adjusted_prediction <- build_adjusted_prediction_grid(
  schmidt_all_year_fit
)
mld_adjusted_prediction <- build_adjusted_prediction_grid(mld_all_year_fit)

rate_year_breaks <- sort(unique(
  c(
    schmidt_rate_plot_data$interval_start_year,
    mld_rate_plot_data$interval_start_year
  )
))
rate_year_colours <- setNames(
  grDevices::hcl.colors(length(rate_year_breaks), palette = "viridis"),
  as.character(rate_year_breaks)
)
all_rate_y_values <- c(
  schmidt_rate_plot_data$apparent_net_rate_ln_per_day,
  mld_rate_plot_data$apparent_net_rate_ln_per_day
)
rate_y_range <- range(all_rate_y_values[is.finite(all_rate_y_values)])
rate_y_padding <- 0.06 * diff(rate_y_range)
rate_y_limits <- rate_y_range + c(-rate_y_padding, rate_y_padding)

coefficient_annotation <- function(coefficient) {
  paste0(
    "Adjusted beta/SD = ",
    sprintf("%.3f", coefficient$estimate_per_predictor_sd),
    " (95% HC3 CI ",
    sprintf("%.3f", coefficient$hc3_conf_low), " to ",
    sprintf("%.3f", coefficient$hc3_conf_high), "); BH q = ",
    sprintf("%.3f", coefficient$p_bh),
    "\nAICc(base - physical) = ",
    sprintf(
      "%.2f",
      coefficient$delta_aicc_season_reporting_minus_physical
    ),
    "\nn = ", coefficient$observations_n, " intervals; ",
    coefficient$interval_start_years_n, " start years"
  )
}

rate_colour_scale <- scale_colour_manual(
  name = "Interval start year", values = rate_year_colours,
  breaks = as.character(rate_year_breaks),
  guide = guide_legend(
    nrow = 1, byrow = TRUE, order = 1,
    override.aes = list(shape = 21, fill = "white")
  )
)

schmidt_rate_plot <- ggplot(
  schmidt_rate_plot_data,
  aes(
    physical_value, apparent_net_rate_ln_per_day,
    colour = factor(interval_start_year)
  )
) +
  geom_hline(yintercept = 0, linetype = "dotted", linewidth = 0.35) +
  geom_ribbon(
    data = schmidt_adjusted_prediction,
    aes(x = predictor_raw, ymin = conf_low, ymax = conf_high),
    inherit.aes = FALSE, fill = "grey55", alpha = 0.18
  ) +
  geom_line(
    data = schmidt_adjusted_prediction,
    aes(predictor_raw, fit), inherit.aes = FALSE,
    colour = "black", linewidth = 0.65
  ) +
  geom_point(shape = 21, fill = "white", size = 2.1, stroke = 0.55) +
  rate_colour_scale +
  guides(colour = "none") +
  coord_cartesian(ylim = rate_y_limits) +
  labs(
    subtitle = coefficient_annotation(schmidt_all_year_coefficient),
    x = expression("Mean MLTP Schmidt stability (J m"^{-2}*")"),
    y = expression("Apparent net rate, r (ln inventory d"^{-1}*")"),
    tag = "a"
  ) +
  window_theme() +
  theme(
    plot.subtitle = element_text(
      size = 7.5, lineheight = 1, margin = margin(b = 1.5, unit = "mm")
    )
  )

mld_rate_plot <- ggplot(
  mld_rate_plot_data,
  aes(
    physical_value, apparent_net_rate_ln_per_day,
    colour = factor(interval_start_year), shape = mld_support
  )
) +
  geom_hline(yintercept = 0, linetype = "dotted", linewidth = 0.35) +
  geom_ribbon(
    data = mld_adjusted_prediction,
    aes(x = predictor_raw, ymin = conf_low, ymax = conf_high),
    inherit.aes = FALSE, fill = "grey55", alpha = 0.18
  ) +
  geom_line(
    data = mld_adjusted_prediction,
    aes(predictor_raw, fit), inherit.aes = FALSE,
    colour = "black", linewidth = 0.65
  ) +
  geom_point(fill = "white", size = 2.2, stroke = 0.55) +
  rate_colour_scale +
  scale_shape_manual(
    name = "MLD support",
    values = c(
      "Resolved interval mean" = 21,
      "Right-censored mean lower bound" = 62
    ),
    guide = guide_legend(order = 2)
  ) +
  coord_cartesian(ylim = rate_y_limits) +
  labs(
    subtitle = coefficient_annotation(mld_all_year_coefficient),
    x = "Mean LTP mixed-layer depth or lower bound (m)",
    y = expression("Apparent net rate, r (ln inventory d"^{-1}*")"),
    tag = "b"
  ) +
  window_theme() +
  theme(
    plot.subtitle = element_text(
      size = 7.5, lineheight = 1, margin = margin(b = 1.5, unit = "mm")
    )
  )

rate_plot <- (schmidt_rate_plot / mld_rate_plot) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.box = "vertical")

save_figure_pair(
  rate_plot, "leptolyngbya_rate_physical_association",
  FIGURE_WIDTH_CM, 18
)

schmidt_single_observation_n <- sum(
  schmidt_rate_plot_data$schmidt_interval_observations_n == 1L
)
mld_censored_display_n <- sum(
  mld_rate_plot_data$mld_interval_mean_status ==
    "right-censored lower-bound mean"
)
rate_caption <- paste(
  "All-record associations between interval-specific apparent net",
  "Leptolyngbya abundance-change rates and physical conditions.",
  "Rates use strictly consecutive actual visits with complete, positive",
  "fixed 5-90 m inventories reported in the same counting unit; zero",
  "endpoints are excluded without a pseudocount.",
  "(a) Mean observed whole-lake MLTP Schmidt stability in (start, end];",
  schmidt_single_observation_n, "of", nrow(schmidt_rate_plot_data),
  "plotted intervals contain one Schmidt observation.",
  "(b) Mean observed LTP mixed-layer depth in (start, end]. Right-pointing",
  "symbols average the known minimum depths for intervals containing a",
  "no-crossing cast and therefore remain lower bounds; they are displayed",
  "but excluded from the fitted MLD model;",
  mld_censored_display_n, "of", nrow(mld_rate_plot_data),
  "displayed MLD intervals are censored.",
  "Black lines and grey ribbons are reporting-unit- and",
  "annual-season-adjusted effects with HC3 95% intervals, fitted to the",
  "established 7-45 d",
  "and no-skipped-month subset; delta AICc compares",
  "each physical model with its same-support reporting-unit plus annual",
    "sine/cosine baseline; BH q values use the expanded 12-test",
    "depth-by-indicator-by-timing family. Points are colored by interval start year.",
    "Reporting unit",
  "is completely confounded with era, adjacent rates can share an endpoint,",
  "and MLTP Schmidt stability is not station-aligned with LTP biology; these",
  "are descriptive associations rather than independent disturbance",
  "replicates or evidence of a mixing mechanism."
)
writeLines(
  rate_caption,
  file.path(
    FIGURE_OUT_DIR, "leptolyngbya_rate_physical_association_caption.txt"
  ),
  useBytes = TRUE
)
write_csv(
  rate_plot_data,
  file.path(DATA_OUT_DIR, "rate_figure_data_focal_2011_2021.csv")
)
write_csv(
  bind_rows(
    schmidt_rate_plot_data %>%
      transmute(
        panel, interval_id, interval_start_date, interval_end_date,
        interval_start_year, start_counting_unit,
        physical_value, physical_status = "resolved Schmidt mean",
        apparent_net_rate_ln_per_day,
        model_support = standard_gap_eligible
      ),
    mld_rate_plot_data %>%
      transmute(
        panel, interval_id, interval_start_date, interval_end_date,
        interval_start_year, start_counting_unit,
        physical_value, physical_status = as.character(mld_support),
        apparent_net_rate_ln_per_day,
        model_support =
          standard_gap_eligible &
          is.finite(mld_interval_mean_censor_safe_m)
      )
  ),
  file.path(DATA_OUT_DIR, "rate_figure_data.csv")
)

# ---- Figure 3 companion: depth domains by physical timing ------------------

depth_lag_coefficient_figure_data <-
  all_year_depth_lag_model_coefficients %>%
  filter(status == "fit") %>%
  mutate(
    timing_display = factor(
      physical_timing,
      levels = c("contemporaneous", "one_visit_lag"),
      labels = c("Current interval", "Previous-visit window")
    ),
    response_axis_y = 4 - response_order,
    response_axis_y_plot = response_axis_y + if_else(
      physical_timing == "contemporaneous", 0.12, -0.12
    ),
    n_label = paste0("n = ", observations_n)
  )

build_depth_lag_coefficient_plot <- function(
  indicator, panel_title, x_label, panel_tag
) {
  d <- depth_lag_coefficient_figure_data %>%
    filter(physical_indicator == indicator)
  ggplot(d) +
    geom_vline(
      xintercept = 0, linetype = "dotted", colour = "grey35",
      linewidth = 0.4
    ) +
    geom_segment(
      aes(
        x = hc3_conf_low_per_increment,
        xend = hc3_conf_high_per_increment,
        y = response_axis_y_plot, yend = response_axis_y_plot,
        colour = timing_display
      ),
      linewidth = 0.65
    ) +
    geom_point(
      aes(
        x = estimate_per_increment, y = response_axis_y_plot,
        shape = timing_display, colour = timing_display,
        fill = timing_display
      ),
      size = 2.6, stroke = 0.75
    ) +
    geom_text(
      aes(
        x = Inf, y = response_axis_y_plot, label = n_label,
        colour = timing_display
      ),
      hjust = 1.08, size = 2.35, family = FONT_FAMILY,
      show.legend = FALSE
    ) +
    scale_y_continuous(
      breaks = c(3, 2, 1),
      labels = c("Integrated 5-90 m", "Upper 5-40 m", "Deeper 60-90 m"),
      limits = c(0.55, 3.45)
    ) +
    scale_x_continuous(expand = expansion(mult = c(0.08, 0.28))) +
    scale_shape_manual(
      name = "Physical timing",
      values = c("Current interval" = 21, "Previous-visit window" = 23)
    ) +
    scale_colour_manual(
      name = "Physical timing",
      values = c("Current interval" = "black", "Previous-visit window" = COL_TOTAL)
    ) +
    scale_fill_manual(
      name = "Physical timing",
      values = c("Current interval" = "black", "Previous-visit window" = "white")
    ) +
    coord_cartesian(clip = "off") +
    labs(
      title = panel_title, x = x_label, y = NULL, tag = panel_tag
    ) +
    window_theme() +
    theme(
      plot.title = element_text(size = 8.5, face = "bold"),
      panel.grid.major.y = element_blank(),
      legend.position = "bottom"
    )
}

schmidt_depth_lag_plot <- build_depth_lag_coefficient_plot(
  "schmidt", "MLTP Schmidt stability",
  expression("Adjusted change in r per 10,000 J m"^{-2}), "a"
)
mld_depth_lag_plot <- build_depth_lag_coefficient_plot(
  "mld", "LTP mixed-layer depth",
  "Adjusted change in r per 10 m", "b"
)

depth_lag_coefficient_plot <-
  (schmidt_depth_lag_plot | mld_depth_lag_plot) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

save_figure_pair(
  depth_lag_coefficient_plot,
  "leptolyngbya_rate_depth_lag_coefficients",
  FIGURE_WIDTH_CM, 10.8
)

depth_lag_caption <- paste(
  "Adjusted associations between apparent net Leptolyngbya inventory-change",
  "rates and (a) MLTP Schmidt stability or (b) resolved LTP mixed-layer depth",
  "for the integrated 5-90 m, upper 5-40 m, and deeper 60-90 m response",
  "domains. Points are OLS coefficients and horizontal bars are HC3 95%",
  "confidence intervals; effects are shown per 10,000 J m^-2 Schmidt",
  "stability or per 10 m MLD. Filled circles use physical observations in the",
  "current response interval (t1,t2]; open diamonds use the immediately",
  "preceding actual-visit window (t0,t1] to predict the response over (t1,t2].",
  "Both response and preceding windows meet the 7-45 d/no-skipped-month screen.",
  "Models adjust for reporting unit and annual sine/cosine seasonality; n is",
  "shown beside each estimate. No coefficient retained support after",
  "Benjamini-Hochberg correction across the 12 depth-by-indicator-by-timing",
  "tests (minimum q =", sprintf("%.3f", depth_lag_minimum_q12), "). The",
  "previous-window MLD predictor often includes an observation on t1, which is",
  "an initial-state measurement rather than a strictly antecedent exposure.",
  "The upper and deeper bands exclude the 40-60 m transition band and therefore",
  "do not sum to the 5-90 m integral. Counting unit is confounded with era,",
  "adjacent rates share endpoints, and MLTP Schmidt stability is not",
  "station-aligned with LTP biology; associations are exploratory and not causal."
)
writeLines(
  depth_lag_caption,
  file.path(
    FIGURE_OUT_DIR,
    "leptolyngbya_rate_depth_lag_coefficients_caption.txt"
  ),
  useBytes = TRUE
)
write_csv(
  depth_lag_coefficient_figure_data,
  file.path(DATA_OUT_DIR, "depth_lag_coefficient_figure_data.csv")
)

# ---- Figure 4: across-year physical-window sensitivity ----------------------

sensitivity_definition_order <- c(
  "mld_sustained_ltp",
  "schmidt_sustained_decline_mltp",
  "schmidt_below_50pct_mltp",
  paste0("mld_", MLD_THRESHOLDS_M, "m_ltp")
)

sensitivity_plot_data <- physical_opportunity_windows %>%
  filter(
    disturbance_scenario == "hypothetical_14_august",
    definition_id %in% sensitivity_definition_order,
    status == "bracketed"
  ) %>%
  mutate(
    definition_label = factor(
      definition_label,
      levels = physical_transitions %>%
        filter(definition_id %in% sensitivity_definition_order) %>%
        distinct(definition_id, definition_label) %>%
        mutate(
          order = match(definition_id, sensitivity_definition_order)
        ) %>%
        arrange(order) %>%
        pull(definition_label)
    )
  )

sensitivity_plot <- ggplot(
  sensitivity_plot_data,
  aes(season_year, descriptive_midpoint_days, colour = station)
) +
  geom_hline(yintercept = 0, linetype = "dotted", linewidth = 0.3) +
  geom_vline(xintercept = 2021, colour = "grey75", linewidth = 0.35) +
  geom_linerange(
    aes(
      ymin = opportunity_window_lower_days,
      ymax = opportunity_window_upper_days
    ),
    linewidth = 0.45
  ) +
  geom_point(
    aes(shape = station), fill = "white", size = 1.8, stroke = 0.5
  ) +
  geom_point(
    data = sensitivity_plot_data %>% filter(season_year == 2021L),
    aes(shape = station), fill = "white", size = 2.5, stroke = 0.9
  ) +
  facet_wrap(~ definition_label, ncol = 2, scales = "free_y") +
  scale_colour_manual(
    name = "Station",
    values = c("LTP" = COL_MLD, "MLTP" = COL_STABILITY)
  ) +
  scale_shape_manual(
    name = "Station", values = c("LTP" = 21, "MLTP" = 22)
  ) +
  scale_x_continuous(
    breaks = seq(2005, 2025, by = 5),
    minor_breaks = seq(2005, 2025, by = 1)
  ) +
  labs(
    x = "Season year",
    y = "Days from hypothetical 14 August disturbance"
  ) +
  window_theme()

save_figure_pair(
  sensitivity_plot, "physical_opportunity_window_sensitivity",
  FIGURE_WIDTH_CM, FIGURE_HEIGHT_CM
)

sensitivity_caption <- paste(
  "Sensitivity of the seasonal physical opportunity window to prespecified",
  "transition definitions. Segments are observation-bounded intervals from",
  "the last observation preceding a transition to the first observation",
  "indicating it; points are descriptive interval midpoints, not inferred",
  "daily transition dates. Zero is a hypothetical disturbance on 14 August.",
  "Panels show LTP corrected mixed-layer depth and true whole-lake MLTP",
  "Schmidt stability. Thresholds were specified as sensitivity analyses and",
  "were not selected to maximize biological associations. Missing years in",
  "a panel were not bracketed by the observed record and are not treated as",
  "absence of a physical transition. The vertical grey line and enlarged",
  "symbol identify 2021; panel-specific y-axis ranges differ."
)
writeLines(
  sensitivity_caption,
  file.path(
    FIGURE_OUT_DIR, "physical_opportunity_window_sensitivity_caption.txt"
  ),
  useBytes = TRUE
)

# ---- Manuscript-ready methods and results text ------------------------------

fmt_date <- function(x) {
  if (length(x) == 0L || is.na(x[1])) return("not bracketed")
  format(as.Date(x[1]), "%d %B %Y")
}

fmt_num <- function(x, digits = 3) {
  if (length(x) == 0L || !is.finite(x[1])) return("NA")
  format(signif(x[1], digits), trim = TRUE, scientific = FALSE)
}

fmt_sci <- function(x, digits = 3) {
  if (length(x) == 0L || !is.finite(x[1])) return("NA")
  formatC(x[1], format = "e", digits = digits - 1)
}

window_days_text <- function(transition, disturbance_date) {
  lower <- as.numeric(
    transition$last_observation_preceding_transition - disturbance_date
  )
  upper <- as.numeric(
    transition$first_observation_indicating_transition - disturbance_date
  )
  paste0(lower, "-", upper, " d")
}

transition_2011_mld40 <- get_transition(2011L, "mld_40m_ltp")
transition_2011_mld90 <- get_transition(2011L, "mld_90m_ltp")
transition_2011_schmidt_half <- get_transition(
  2011L, "schmidt_below_50pct_mltp"
)

observed_2011 <- observed_biological_transitions %>%
  filter(occurrence_year == 2011L)
observed_2021 <- observed_biological_transitions %>%
  filter(occurrence_year == 2021L)
redistribution_2011 <- peak_decline_redistribution %>%
  filter(occurrence_year == 2011L)
redistribution_2021 <- peak_decline_redistribution %>%
  filter(occurrence_year == 2021L)

rate_counts <- growth_intervals %>%
  count(occurrence_year, rate_included, name = "intervals_n")
rate_2011_n <- rate_counts %>%
  filter(occurrence_year == 2011L, rate_included) %>%
  pull(intervals_n)
rate_2021_n <- rate_counts %>%
  filter(occurrence_year == 2021L, rate_included) %>%
  pull(intervals_n)
if (length(rate_2011_n) == 0L) rate_2011_n <- 0L
if (length(rate_2021_n) == 0L) rate_2021_n <- 0L
focal_rate_2011_n <- sum(
  focal_rate_intervals$occurrence_year == 2011L &
    focal_rate_intervals$rate_included
)
focal_rate_2021_n <- sum(
  focal_rate_intervals$occurrence_year == 2021L &
    focal_rate_intervals$rate_included
)
selected_rate_2011_n <- sum(rate_plot_data$occurrence_year == 2011L)
selected_rate_2021_n <- sum(rate_plot_data$occurrence_year == 2021L)

mld_directional_screen_summary <- physical_window_sensitivity_summary %>%
  filter(definition_id == "mld_sustained_ltp") %>%
  slice_head(n = 1)

selected_rate_loo_p_min <- min(
  selected_rate_leave_one_out$p_value, na.rm = TRUE
)
selected_rate_loo_p_max <- max(
  selected_rate_leave_one_out$p_value, na.rm = TRUE
)

selected_rate_sampling_sentence <- if (
  selected_name == "schmidt_interval_mean_j_m2"
) {
  single_observation_n <- sum(
    selected_rate_model_data$schmidt_interval_observations_n == 1L
  )
  includes_2011_peak_decline <- any(
    selected_rate_model_data$occurrence_year == 2011L &
      selected_rate_model_data$interval_start_date ==
        observed_2011$transition_lower_date &
      selected_rate_model_data$interval_end_date ==
        observed_2011$transition_upper_date
  )
  includes_2021_peak_decline <- any(
    selected_rate_model_data$occurrence_year == 2021L &
      selected_rate_model_data$interval_start_date ==
        observed_2021$transition_lower_date &
      selected_rate_model_data$interval_end_date ==
        observed_2021$transition_upper_date
  )
  paste0(
    single_observation_n, " of ", nrow(selected_rate_model_data),
    " matched intervals contained one in-interval Schmidt observation; the ",
    "matched set ",
    if_else(includes_2011_peak_decline, "included", "excluded"),
    " the 2011 peak-decline interval and ",
    if_else(includes_2021_peak_decline, "included", "excluded"),
    " the 2021 peak-decline interval."
  )
} else {
  paste(
    "Physical support and all observation dates are reported in the matching",
    "audit; no physical values were interpolated."
  )
}

preceding_schmidt_rate <- preceding_state_model_coefficients %>%
  filter(predictor == "schmidt_preceding_start_j_m2") %>%
  slice_head(n = 1)
preceding_schmidt_sentence <- if (
  nrow(preceding_schmidt_rate) == 1L && preceding_schmidt_rate$status == "fit"
) {
  paste0(
    "The prespecified preceding-start Schmidt sensitivity used ",
    preceding_schmidt_rate$observations_n, " intervals and estimated ",
    fmt_num(preceding_schmidt_rate$estimate_per_predictor_sd, 3),
    " ln inventory d^-1 per predictor SD (95% CI ",
    fmt_num(preceding_schmidt_rate$conf_low, 3), " to ",
    fmt_num(preceding_schmidt_rate$conf_high, 3), "; BH q=",
    fmt_num(preceding_schmidt_rate$p_bh, 3), ")."
  )
} else {
  paste(
    "The preceding-start Schmidt sensitivity had insufficient common support",
    "for the prespecified model."
  )
}

post_peak_rebounds_2021 <- growth_intervals %>%
  filter(
    occurrence_year == 2021L, rate_included,
    interval_start_date >= observed_2021$observed_peak_date,
    apparent_net_rate_ln_per_day > 0
  ) %>%
  nrow()

association_description <- if (
  selected_rate_predictor$conf_low <= 0 &&
  selected_rate_predictor$conf_high >= 0
) {
  "The conditional 95% interval included zero."
} else {
  "The conditional 95% interval excluded zero, but the estimate remains exploratory."
}
association_support <- if (
  selected_rate_predictor$delta_aicc_time_minus_time_plus_physical >= 2
) {
  "The added physical term reduced AICc by at least 2 relative to the time-only model on the same support."
} else {
  "The added physical term did not reduce AICc by 2 relative to the time-only model on the same support."
}

get_2021_lag <- function(definition) {
  physical_biological_lags %>%
    filter(season_year == 2021L, definition_id == definition) %>%
    slice_head(n = 1)
}

lag_2021_mld_sustained <- get_2021_lag("mld_sustained_ltp")
lag_2021_schmidt_sustained <- get_2021_lag(
  "schmidt_sustained_decline_mltp"
)
lag_2021_schmidt_half <- get_2021_lag("schmidt_below_50pct_mltp")
lag_2021_mld40 <- get_2021_lag("mld_40m_ltp")
lag_2021_mld90 <- get_2021_lag("mld_90m_ltp")

methods_paragraph <- paste(
  "For each 2005-2025 season, we estimated physical-transition brackets",
  "without reference to Leptolyngbya abundance. The directional screens were",
  "the first of two consecutive observed increases in mixed-layer depth",
  "(MLD) and the first of two consecutive observed decreases in Schmidt",
  "stability, each requiring three consecutive observations after 1 July;",
  "because these rules can detect summer fluctuations, they were not alone",
  "interpreted as termination of opportunity.",
  "Sensitivity definitions were Schmidt stability falling below 50% of its",
  "observed June-October maximum and MLD crossing 20, 30, 40, or 90 m.",
  "MLD was calculated at LTP (Index) as the interpolated first depth at which",
  "surface-referenced TEOS-10 density exceeded the mean density of valid 1 m bins from 1 through 5 m by",
  "0.1 kg m^-3; no-crossing profiles were retained as right-censored lower",
  "bounds. Schmidt stability was the whole-lake MLTP metric from profiles",
  "reaching at least 400 m and was therefore a cross-station indicator.",
  "Each transition was reported as the interval between the last preceding",
  "observation and the first indicating observation, without interpolation.",
  "Opportunity windows were calculated from 14 August in every year and, in",
  "2021, from the first observed post-ignition HMS-smoke day with PM2.5",
  ">=35.5 ug m^-3. Leptolyngbya abundance was integrated over the fixed",
  "5-90 m LTP profile. Apparent net change between consecutive visits was",
  "r = [ln(B_t2) - ln(B_t1)]/(t2-t1); intervals with nonpositive, incomplete,",
  "or unit-incompatible endpoints were excluded without a pseudocount.",
  "Four prespecified physical predictors were evaluated separately against",
  "an occurrence-plus-linear-seasonal-time model for intervals wholly within",
  "1 July-31 March, with BH correction across their added coefficients; the",
  "full occurrence window was retained as a sensitivity. Separate short-lag",
  "sensitivities used the latest MLD or Schmidt observation on or before the",
  "interval start within 14 d. For the all-record extension, adjacent pairs",
  "were formed across all actual profile dates before requiring two positive,",
  "complete, same-unit endpoints derived from globally complete six-depth",
  "profiles. Apparent log-change rates were calculated separately for the",
  "integrated 5-90 m, upper 5-40 m, and deeper 60-90 m inventories. Mean",
  "Schmidt stability and censor-safe mean resolved MLD in the response interval",
  "(t1,t2] were tested alongside one-visit-lag means from the immediately",
  "preceding window (t0,t1]. Both response and preceding windows independently",
  "met the 7-45 d/no-skipped-month screen. A physical observation on t1 was",
  "treated as the response's initial state rather than as strictly antecedent.",
  "Each model adjusted for reporting unit and annual sine/cosine terms. HC3",
  "intervals were primary and BH correction covered all 12 depth-domain by",
  "indicator by timing coefficients; year-clustered, leave-one-year-out, and",
  "influence estimates were diagnostics. Censored MLD lower bounds were",
  "audited but not fit as exact values. Piecewise-linear inventory rates were",
  "also compared with shallow- and deep-step vertical integrations. Adjacent",
  "rates share an abundance endpoint, so model intervals are conditional.",
  "Piecewise log-inventory models fixed breakpoints at both observation bounds",
  "of each directional screen and were compared with linear time. A REML",
  "GAM of positive 2021-2022 inventory",
  "(thin-plate spline, k=5) reproduced the existing integrated-abundance",
  "turning-point analysis. All associations were interpreted descriptively",
  "because physical and biological sampling was intermittent and the two",
  "occurrences were not independent disturbance replicates."
)

results_paragraph <- paste0(
  "The corrected LTP MLD record did not support the earlier approximately ",
  "10-30 m depiction. MLD crossed 40 m between ",
  fmt_date(transition_2021_mld40$last_observation_preceding_transition),
  " (", fmt_num(transition_2021_mld40$last_preceding_value), " m) and ",
  fmt_date(transition_2021_mld40$first_observation_indicating_transition),
  " (", fmt_num(transition_2021_mld40$first_indicating_value), " m), and ",
  "crossed 90 m between ",
  fmt_date(transition_2021_mld90$last_observation_preceding_transition),
  " (", fmt_num(transition_2021_mld90$last_preceding_value), " m) and ",
  fmt_date(transition_2021_mld90$first_observation_indicating_transition),
  " (", fmt_num(transition_2021_mld90$first_indicating_value), " m). These ",
  "correspond to observation-bounded windows of ",
  window_days_text(transition_2021_mld40, FIRE_START), " and ",
  window_days_text(transition_2021_mld90, FIRE_START),
  " after 14 August, respectively; using the first >=35.5 ug m^-3 smoke ",
  "exposure on ", fmt_date(first_substantial_smoke$date),
  " shortens each bound by one day. The first post-July sequence of two LTP ",
  "MLD increases was bounded by ",
  fmt_date(
    transition_2021_mld_sustained$last_observation_preceding_transition
  ), " to ",
  fmt_date(
    transition_2021_mld_sustained$first_observation_indicating_transition
  ), ", whereas the first post-July sequence of two MLTP Schmidt declines was ",
  "bounded by ",
  fmt_date(
    transition_2021_schmidt_sustained$
      last_observation_preceding_transition
  ), " and ",
  fmt_date(
    transition_2021_schmidt_sustained$
      first_observation_indicating_transition
  ), ". Schmidt stability fell below half of its observed seasonal maximum ",
  "between ",
  fmt_date(
    transition_2021_schmidt_half$last_observation_preceding_transition
  ), " and ",
  fmt_date(
    transition_2021_schmidt_half$first_observation_indicating_transition
  ), ". Leptolyngbya inventory peaked on ",
  fmt_date(observed_2021$observed_peak_date),
  " and was lower at the next complete profile on ",
  fmt_date(observed_2021$first_decline_observation_date),
  " (r=", fmt_num(observed_2021$transition_rate_ln_per_day, 3),
  " d^-1). The fitted 5-90 m GAM maximum was ",
  fmt_date(gam_turning_summary$turning_date), " (conditional 95% interval ",
  fmt_date(gam_turning_summary$turning_lower), " to ",
  fmt_date(gam_turning_summary$turning_upper),
  "). The prior integrated-GAM export had the same maximum date and a ",
  "conditional interval of ",
  fmt_date(gam_turning_summary$prior_export_turning_lower), " to ",
  fmt_date(gam_turning_summary$prior_export_turning_upper),
  "; the small interval difference reflects the positive-only refit and ",
  "simulation. The MLD and Schmidt directional-screen brackets preceded the ",
  "observed biological bracket, with ",
  "possible lags of ", lag_2021_mld_sustained$observed_lag_earliest_days,
  "-", lag_2021_mld_sustained$observed_lag_latest_days, " d and ",
  lag_2021_schmidt_sustained$observed_lag_earliest_days, "-",
  lag_2021_schmidt_sustained$observed_lag_latest_days,
  " d, respectively. Across seasons, however, the median LTP directional ",
  "screen was ", mld_directional_screen_summary$median_lower_days, " to ",
  mld_directional_screen_summary$median_upper_days,
  " d relative to 14 August, so this no-magnitude rule was not interpreted ",
  "alone as termination of opportunity. In contrast, the half-maximum ",
  "Schmidt, 40-m MLD, and ",
  "90-m MLD brackets overlapped the observed biological bracket; only the ",
  "90-m bracket also overlapped the conditional GAM turning interval. The observed ",
  "decline was not monotonic: ", post_peak_rebounds_2021,
  " positive interval(s) occurred after the November peak. In 2011, the ",
  "observed peak-to-decline transition was ",
  fmt_date(observed_2011$transition_lower_date), " to ",
  fmt_date(observed_2011$transition_upper_date), " (r=",
  fmt_num(observed_2011$transition_rate_ln_per_day, 3),
  " d^-1), and the 40- and 90-m thresholds were both first established ",
  "between ", fmt_date(
    transition_2011_mld40$last_observation_preceding_transition
  ), " and ", fmt_date(
    transition_2011_mld40$first_observation_indicating_transition
  ), "; the latter observation was a censored lower bound. Across ",
  selected_rate_2011_n, " matched 2011 intervals and ",
  selected_rate_2021_n, " matched 2021 intervals wholly within July-March, ",
  "the physical term with the largest within-support AICc change was ",
  selected_rate_predictor$predictor_label,
  " (standardized adjusted coefficient ",
  fmt_num(selected_rate_predictor$estimate_per_predictor_sd, 3),
  " ln inventory d^-1, 95% CI ",
  fmt_num(selected_rate_predictor$conf_low, 3), " to ",
  fmt_num(selected_rate_predictor$conf_high, 3), "; BH q=",
  fmt_num(selected_rate_predictor$p_bh, 3), "; delta AICc versus the ",
  "same-support time-only model=",
  fmt_num(
    selected_rate_predictor$delta_aicc_time_minus_time_plus_physical, 3
  ), "). ", association_description, " ", association_support, " ",
  selected_rate_sampling_sentence, " ", preceding_schmidt_sentence,
  " Leave-one-interval-out nominal p-values ",
  "ranged from ", fmt_num(selected_rate_loo_p_min, 3), " to ",
  fmt_num(selected_rate_loo_p_max, 3), ". The full-occurrence sensitivity ",
  "gave a standardized coefficient of ",
  fmt_num(full_occurrence_selected_rate$estimate_per_predictor_sd, 3),
  " (BH q=", fmt_num(full_occurrence_selected_rate$p_bh, 3),
  "), but included pre-August and following-spring intervals. Across all ",
  "profile dates, the integrated 5-90 m, upper 5-40 m, and deeper 60-90 m ",
  "domains yielded ", total_domain_rate_summary$eligible_rates_n, ", ",
  upper_domain_rate_summary$eligible_rates_n, ", and ",
  deeper_domain_rate_summary$eligible_rates_n,
  " strictly consecutive positive same-unit rates, respectively; ",
  total_domain_rate_summary$gap_screened_rates_n, ", ",
  upper_domain_rate_summary$gap_screened_rates_n, ", and ",
  deeper_domain_rate_summary$gap_screened_rates_n,
  " also met the 7-45 d/no-skipped-month screen. None of the 12 current- or ",
  "previous-visit-window physical coefficients retained support after BH ",
  "correction (minimum q=", fmt_num(depth_lag_minimum_q12, 3), "), and none ",
  "improved its same-support seasonal/reporting-unit baseline by 2 AICc units. ",
  "The largest signal was a more positive subsequent deeper 60-90 m rate with ",
  "greater Schmidt stability in the previous-visit window: ",
  fmt_num(deep_lagged_schmidt_result$estimate_per_increment, 3),
  " ln inventory d^-1 per 10,000 J m^-2 (HC3 95% CI ",
  fmt_num(deep_lagged_schmidt_result$hc3_conf_low_per_increment, 3), " to ",
  fmt_num(deep_lagged_schmidt_result$hc3_conf_high_per_increment, 3),
  "; nominal p=", fmt_num(deep_lagged_schmidt_result$hc3_p_value, 3),
  "; BH q=", fmt_num(deep_lagged_schmidt_result$p_bh_across_12, 3),
  "; baseline-minus-physical delta AICc=",
  fmt_num(
    deep_lagged_schmidt_result$
      delta_aicc_season_reporting_minus_physical, 3
  ), "). Its leave-one-start-year-out estimates remained positive (",
  fmt_num(deep_lagged_schmidt_diagnostics$leave_one_year_estimate_min, 3),
  " to ",
  fmt_num(deep_lagged_schmidt_diagnostics$leave_one_year_estimate_max, 3),
  "), but uncertainty was not uniformly separated from zero and only ",
  deep_lagged_schmidt_result$cell_intervals_n,
  " of its ", deep_lagged_schmidt_result$observations_n,
  " intervals came from the cell-reporting era. ",
  deep_lagged_schmidt_diagnostics$high_leverage_intervals_n,
  " intervals exceeded the 2p/n leverage threshold, ",
  deep_lagged_schmidt_diagnostics$high_cooks_distance_intervals_n,
  " exceeded the 4/n Cook's-distance threshold, and ",
  deep_lagged_schmidt_diagnostics$
    high_absolute_predictor_dfbeta_intervals_n,
  " exceeded the 2/sqrt(n) absolute-DFBETA threshold; leave-one-interval ",
  "estimates remained positive (",
  fmt_num(
    deep_lagged_schmidt_diagnostics$leave_one_interval_estimate_min, 3
  ), " to ",
  fmt_num(
    deep_lagged_schmidt_diagnostics$leave_one_interval_estimate_max, 3
  ), "). We therefore treat it as a directionally consistent exploratory ",
  "association rather than evidence of ",
  "delayed physical control. The total-column previous-window MLD model ",
  "included a t1 initial-state MLD observation in ",
  total_lagged_mld_result$lag_predictor_response_start_observations_n,
  " of ", total_lagged_mld_result$observations_n,
  " intervals and thus was not a strictly antecedent exposure test. Rate signs ",
  "changed across vertical-integration schemes for ",
  total_domain_rate_summary$integration_sensitive_sign_n, " of ",
  total_domain_rate_summary$gap_screened_rates_n, " integrated, ",
  upper_domain_rate_summary$integration_sensitive_sign_n, " of ",
  upper_domain_rate_summary$gap_screened_rates_n, " upper, and ",
  deeper_domain_rate_summary$integration_sensitive_sign_n, " of ",
  deeper_domain_rate_summary$gap_screened_rates_n,
  " deeper gap-screened rates. None of the ",
  "four independently anchored piecewise fits improved on linear time by 2 ",
  "AICc units (largest improvement ", fmt_num(piecewise_best_delta_aicc, 3),
  "), and all post-break slope intervals included zero.",
  " During both observed peak-to-decline intervals, upper-water inventory ",
  "decreased while the sampled 60-90 m inventory increased, but total 5-90 m ",
  "inventory also decreased. The 2021 interval was boundary-limited because ",
  "MLD reached ", fmt_num(
    redistribution_2021$maximum_known_interval_mld_m, 4
  ), " m, deeper than the 90 m phytoplankton boundary. Thus the profiles ",
  "are consistent with both a downward-redistribution signal and a decline ",
  "in the primary trapezoid-integrated sampled-column inventory. For the ",
  "2021 peak-to-decline interval, however, the apparent total-column rate ",
  "ranged from ",
  fmt_num(all_year_2021_peak_decline_sensitivity$rate_shallow_step, 4),
  " to ",
  fmt_num(all_year_2021_peak_decline_sensitivity$rate_deep_step, 4),
  " d^-1 and changed sign across vertical-integration schemes. The profiles ",
  "therefore cannot distinguish export below 90 m from whole-population loss ",
  "or demonstrate mixing-induced mortality."
)

manuscript_text <- c(
  "# Manuscript-ready text",
  "",
  "## Methods",
  "",
  methods_paragraph,
  "",
  "## Results",
  "",
  results_paragraph,
  "",
  "## Interpretation boundary",
  "",
  paste(
    "These results address whether loss of seasonal physical opportunity",
    "preceded or coincided with declining sampled abundance. They do not",
    "show that mixed-layer deepening caused cell or filament mortality.",
    "MLD is a density-defined proxy rather than a direct measure of turbulent",
    "mixing, true Schmidt stability is measured at MLTP rather than LTP, and",
    "deep redistribution becomes unobservable once MLD reaches 90 m."
  )
)
writeLines(
  manuscript_text,
  file.path(FIGURE_OUT_DIR, "manuscript_methods_results.md"),
  useBytes = TRUE
)

analysis_report <- c(
  "# Leptolyngbya seasonal physical opportunity analysis",
  "",
  "## Outcome",
  "",
  results_paragraph,
  "",
  "## Data and definitions",
  "",
  paste0(
    "- Corrected LTP MLD records: ", nrow(mld_ltp),
    " dates (", sum(is.finite(mld_ltp$mld_exact_m)), " resolved; ",
    sum(is.finite(mld_ltp$mld_lower_bound_m)), " censored lower bounds)."
  ),
  paste0(
    "- Whole-lake MLTP Schmidt stability: ", nrow(schmidt),
    " unique dates; station mismatch with LTP biology is explicit."
  ),
  paste0(
    "- Positive log-rate intervals: ", rate_2011_n, " in 2011 and ",
    rate_2021_n, " in 2021-2022; every excluded interval and reason is in ",
    "leptolyngbya_growth_intervals.csv."
  ),
  paste0(
    "- Focal July-March positive intervals before physical matching: ",
    focal_rate_2011_n, " in 2011 and ", focal_rate_2021_n,
    " in 2021; the original two-occurrence model remains available in the",
    " focal numerical outputs."
  ),
  paste0(
    "- All-record strictly consecutive positive, complete, same-unit rates: ",
    all_year_rate_n, " across ", all_year_rate_years_n,
    " interval start years; ", all_year_gap_rate_n,
    " meet the 7-45 d/no-skipped-month model screen. The figure displays ",
    all_year_schmidt_display_n, " Schmidt-supported intervals and ",
    all_year_mld_display_n, " MLD-supported intervals (",
    all_year_mld_censored_display_n, " censored lower bounds); fitted n = ",
    all_year_schmidt_result$observations_n, " and ",
    all_year_mld_result$observations_n, ", respectively."
  ),
  paste0(
    "- Expanded response-domain rates (eligible/gap-screened): integrated ",
    "5-90 m ", total_domain_rate_summary$eligible_rates_n, "/",
    total_domain_rate_summary$gap_screened_rates_n, "; upper 5-40 m ",
    upper_domain_rate_summary$eligible_rates_n, "/",
    upper_domain_rate_summary$gap_screened_rates_n, "; deeper 60-90 m ",
    deeper_domain_rate_summary$eligible_rates_n, "/",
    deeper_domain_rate_summary$gap_screened_rates_n, ". None of the 12 ",
    "current/previous-window coefficients passed BH correction (minimum q=",
    fmt_num(depth_lag_minimum_q12, 3), ")."
  ),
  paste0(
    "- First current-rule smoke day after ignition: ",
    first_qualified_smoke$date, " (", first_qualified_smoke$pm25_ug_m3,
    " ug m^-3); first >=35.5 ug m^-3 day: ",
    first_substantial_smoke$date, " (",
    first_substantial_smoke$pm25_ug_m3, " ug m^-3)."
  ),
  "",
  "## Important limitations",
  "",
  "- Abundance is reported as cells in 2011-2014 and filaments in 2021-2025; reporting unit is completely confounded with era even though each rate uses compatible endpoints.",
  "- Rate results are conditional on two positive endpoints; zero-associated intervals and isolated positive profiles are not modeled.",
  "- MLTP Schmidt stability and LTP biology are not co-located.",
  "- Transition dates are observation intervals, not daily estimates.",
  "- Right-censored MLD values are lower bounds and are not used as exact regression values.",
  paste0(
    "- Previous-visit windows end on the response start date; the total-column ",
    "lagged MLD model includes same-day t1 initial-state observations in ",
    total_lagged_mld_result$lag_predictor_response_start_observations_n,
    " of ", total_lagged_mld_result$observations_n,
    " fitted intervals and is not a strictly antecedent exposure test."
  ),
  "- Consecutive biological rates share abundance endpoints and may be serially dependent; ordinary-model intervals are conditional.",
  paste0(
    "- Integration-sensitive signs occur in ",
    total_domain_rate_summary$integration_sensitive_sign_n, "/",
    total_domain_rate_summary$gap_screened_rates_n, " integrated, ",
    upper_domain_rate_summary$integration_sensitive_sign_n, "/",
    upper_domain_rate_summary$gap_screened_rates_n, " upper, and ",
    deeper_domain_rate_summary$integration_sensitive_sign_n, "/",
    deeper_domain_rate_summary$gap_screened_rates_n,
    " deeper gap-screened rates; apparent rates can include redistribution,",
    " lateral transport, and export below 90 m as well as population change."
  ),
  "- The no-magnitude directional screen often begins before 14 August and is not alone an opportunity-ending date.",
  "- When MLD reaches 90 m, loss below the sampled profile cannot be separated from population loss.",
  "",
  "## Reproducibility",
  "",
  paste0(
    "Run from the repository root: Rscript ",
    "scripts/leptolyngbya_seasonal_opportunity.R"
  ),
  "",
  paste0("Numerical outputs: ", DATA_OUT_DIR),
  "",
  paste0("Figures, captions, and manuscript text: ", FIGURE_OUT_DIR)
)
writeLines(
  analysis_report,
  file.path(FIGURE_OUT_DIR, "analysis_report.md"),
  useBytes = TRUE
)

# ---- Assertions and console summary -----------------------------------------

if (first_substantial_smoke$date != as.Date("2021-08-15")) {
  stop("Unexpected first >=35.5 ug m^-3 smoke date after ignition.")
}
if (
  transition_2021_mld90$last_observation_preceding_transition !=
    as.Date("2021-12-10") ||
  transition_2021_mld90$first_observation_indicating_transition !=
    as.Date("2021-12-17")
) {
  stop("Corrected 2021 LTP 90 m crossing no longer matches its audit.")
}
if (
  !is.na(gam_turning_summary$prior_export_turning_date) &&
  !gam_turning_summary$reproduced_prior_turning_date
) {
  warning(
    "Positive-only GAM did not reproduce the prior +1-unit GAM turning date.",
    call. = FALSE
  )
}

cat("\n=== Leptolyngbya seasonal opportunity analysis ===\n")
cat("First substantial post-ignition smoke exposure:",
    as.character(first_substantial_smoke$date), "\n")
cat(
  "2021 LTP 40 m crossing:",
  as.character(transition_2021_mld40$last_observation_preceding_transition),
  "to",
  as.character(transition_2021_mld40$first_observation_indicating_transition),
  "\n"
)
cat(
  "2021 LTP 90 m crossing:",
  as.character(transition_2021_mld90$last_observation_preceding_transition),
  "to",
  as.character(transition_2021_mld90$first_observation_indicating_transition),
  "\n"
)
cat(
  "2021 observed biological transition:",
  as.character(observed_2021$transition_lower_date), "to",
  as.character(observed_2021$transition_upper_date), "\n"
)
cat(
  "2021 GAM turning date:",
  as.character(gam_turning_summary$turning_date), "(",
  as.character(gam_turning_summary$turning_lower), "to",
  as.character(gam_turning_summary$turning_upper), ")\n"
)
cat(
  "Selected descriptive rate indicator:",
  selected_rate_predictor$predictor_label, "\n"
)
cat(
  "All-record eligible rates:", all_year_rate_n,
  "(", all_year_gap_rate_n, "gap-screened across",
  all_year_rate_years_n, "start years)\n"
)
cat(
  "All-record Schmidt beta per SD (HC3 p; BH q):",
  signif(all_year_schmidt_result$estimate_per_predictor_sd, 4), "(",
  signif(all_year_schmidt_result$hc3_p_value, 4), ";",
  signif(all_year_schmidt_result$p_bh, 4), ")\n"
)
cat(
  "All-record MLD beta per SD (HC3 p; BH q):",
  signif(all_year_mld_result$estimate_per_predictor_sd, 4), "(",
  signif(all_year_mld_result$hc3_p_value, 4), ";",
  signif(all_year_mld_result$p_bh, 4), ")\n"
)
cat(
  "Gap-screened rates with integration-sensitive sign:",
  all_year_sign_sensitive_n, "of", all_year_gap_rate_n, "\n"
)
cat(
  "Expanded depth/timing models passing BH across 12:",
  depth_lag_supported_q12_n, "of 12; models with delta AICc >= 2:",
  depth_lag_aicc_improvement_2_n, "\n"
)
cat(
  "Deeper 60-90 m previous-window Schmidt effect per 10,000 J m^-2",
  "(HC3 p; BH q12; delta AICc):",
  signif(deep_lagged_schmidt_result$estimate_per_increment, 4), "(",
  signif(deep_lagged_schmidt_result$hc3_p_value, 4), ";",
  signif(deep_lagged_schmidt_result$p_bh_across_12, 4), ";",
  signif(
    deep_lagged_schmidt_result$
      delta_aicc_season_reporting_minus_physical, 4
  ), ")\n"
)
cat("Numerical outputs:", DATA_OUT_DIR, "\n")
cat("Figures and report:", FIGURE_OUT_DIR, "\n")
