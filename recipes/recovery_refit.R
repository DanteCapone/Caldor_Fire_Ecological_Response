Sys.setenv(CALDOR_RECOVERY_OUT_DIR="results/recovery", CALDOR_RECOVERY_SUMMARY_ONLY="1", CALDOR_RECOVERY_SAVED_SERIES="figures/supplemental/resistance_and_resilience/pathway_resistance_resilience_timeseries.csv")
# =============================================================================
# pathway_resistance_resilience.R
# Caldor Fire Ecosystem Response Project
#
# Supplemental synthesis of pathway-specific resistance and resilience.
#
# Each observation is compared with a seasonally explicit historical reference
# state estimated from non-disturbance, pre-fire years. Following Figure 2,
# monthly means are first calculated within each historical year and the
# reference envelope is the 95% t confidence interval around the across-year
# monthly climatological mean. Primary
# recovery is the first of two consecutive observations inside that envelope,
# measured from 14 August 2021. Sensitivity estimates use one and three required
# consecutive observations.
#
# Outputs:
#   data/processed/pathway_resistance_resilience_summary.csv
#   figures/supplemental/resistance_and_resilience/
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(readxl)
  library(vegan)
  library(mgcv)
  library(patchwork)
  library(ragg)
})

# ---- Project paths and shared plotting settings -----------------------------
proj_root <- normalizePath(".", winslash = "/")
setwd(proj_root)
source("R/shared/aesthetics.R")
source("R/shared/community_departure.R")

DATA_DIR <- file.path(proj_root, "data", "lake_environmental_data")
PROC_DIR <- file.path(proj_root, "data", "processed")
CANONICAL_OUT_DIR <- file.path(proj_root, "figures", "supplemental",
                               "resistance_and_resilience")
OUT_DIR <- Sys.getenv("CALDOR_RECOVERY_OUT_DIR", CANONICAL_OUT_DIR)
include_disturbance_years <- Sys.getenv("CALDOR_RECOVERY_INCLUDE_DISTURBANCE_YEARS") == "1"
saved_series_path <- Sys.getenv("CALDOR_RECOVERY_SAVED_SERIES")
if (include_disturbance_years || nzchar(saved_series_path)) {
  if (tolower(normalizePath(OUT_DIR, winslash = "/", mustWork = FALSE)) ==
      tolower(normalizePath(CANONICAL_OUT_DIR, winslash = "/", mustWork = FALSE))) {
    stop("Set CALDOR_RECOVERY_OUT_DIR to a separate directory for a historical-reference rerun.")
  }
}
CANONICAL_MARKERS <- file.path(CANONICAL_OUT_DIR, "pathway_resistance_resilience_markers.csv")
summary_only <- Sys.getenv("CALDOR_RECOVERY_SUMMARY_ONLY") == "1"
PLOT_DIR <- file.path(OUT_DIR, "individual_plots")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
if (!summary_only) dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)

FIRE_START <- as.Date("2021-08-14")
FIRE_END <- as.Date("2021-10-21")
INITIAL_RESPONSE_END <- as.Date("2022-12-31")
FOLLOW_UP_END <- as.Date("2025-12-31")
PEAK_WINDOW_END <- FIRE_END %m+% months(6)
FIRE_YEAR <- 2021L
MONTH_DAYS <- 30.44
NON_DISTURBANCE_END <- FIRE_START - 1L
# Known non-reference periods are excluded: the 2011 Leptolyngbya event and
# its 2012 recovery window, the 2020 smoke event, and the 2021 fire year.
# All post-fire observations are additionally excluded by date.
EXCLUDED_BASELINE_YEARS <- if (include_disturbance_years) {
  2021L
} else {
  c(2011L, 2012L, 2020L, 2021L)
}
series_records <- list()
marker_records <- list()

# ---- Shared seasonal-baseline and recovery methods --------------------------
# Preserve the native sampling resolution: recovery is based on observations,
# not seasonal or monthly averages. Seasonality is removed only through the
# expected-value model.
to_observation_dates <- function(df) {
  df %>%
    mutate(date = as.Date(date),
           year = year(date), month = month(date)) %>%
    filter(!is.na(date), is.finite(value)) %>%
    group_by(date, year, month) %>%
    summarise(value = mean(value), .groups = "drop") %>%
    arrange(date)
}

standardize_seasonally <- function(df, excluded_baseline_years = EXCLUDED_BASELINE_YEARS) {
  obs <- to_observation_dates(df) %>%
    mutate(
      doy = yday(date),
      season = case_when(
        month %in% c(12L, 1L, 2L) ~ "Winter",
        month %in% 3:5 ~ "Spring",
        month %in% 6:8 ~ "Summer",
        TRUE ~ "Fall"
      )
    )
  hist <- obs %>%
    filter(date <= NON_DISTURBANCE_END,
           !year %in% excluded_baseline_years)
  if (nrow(hist) < 4L) {
    return(obs %>% mutate(
      expected = NA_real_, reference_lo = NA_real_, reference_hi = NA_real_,
      scale_sd = NA_real_, n_hist = nrow(hist), anomaly_sd = NA_real_,
      reference_lo_sd = NA_real_, reference_hi_sd = NA_real_,
      within_envelope = FALSE,
      reference_method = "insufficient non-disturbance historical baseline"
    ))
  }

  # Match Figure 2 exactly: years, rather than individual high-frequency
  # observations, are the replicates for each calendar month.
  fallback_sd <- sd(hist$value, na.rm = TRUE)
  if (!is.finite(fallback_sd) || fallback_sd <= 0) fallback_sd <- 1
  month_ref <- hist %>%
    group_by(year, month) %>%
    summarise(year_month_value = mean(value, na.rm = TRUE), .groups = "drop") %>%
    group_by(month) %>%
    summarise(
      expected = mean(year_month_value, na.rm = TRUE),
      month_sd = sd(year_month_value, na.rm = TRUE),
      n_hist = n(), .groups = "drop"
    ) %>%
    mutate(
      ci_half_width = if_else(
        n_hist >= 2L & is.finite(month_sd),
        qt(0.975, df = pmax(n_hist - 1L, 1L)) * month_sd /
          sqrt(pmax(n_hist, 1L)), NA_real_
      ),
      reference_lo = pmax(0, expected - ci_half_width),
      reference_hi = expected + ci_half_width,
      # Retain observations in months whose historical values were uniformly
      # zero (common for Leptolyngbya). The CI can correctly collapse to zero,
      # while a pooled historical SD supplies a finite anomaly denominator.
      scale_sd = if_else(is.finite(month_sd) & month_sd > 0,
                         month_sd, fallback_sd)
    )
  out <- obs %>%
    left_join(month_ref, by = "month") %>%
    mutate(reference_method =
             "Figure 2 monthly climatological mean + 95% t confidence interval")

  out %>%
    mutate(
      anomaly_sd = (value - expected) / scale_sd,
      reference_lo_sd = (reference_lo - expected) / scale_sd,
      reference_hi_sd = (reference_hi - expected) / scale_sd,
      within_envelope = value >= reference_lo & value <= reference_hi
    ) %>%
    filter(is.finite(anomaly_sd), is.finite(reference_lo_sd), is.finite(reference_hi_sd)) %>%
    arrange(date)
}

# Use daily observations within each calendar month for PM2.5 because the
# standard reference covers 2019 only. Preserve that sampling unit for reruns.
standardize_daily_climatology <- function(df,
                                          excluded_baseline_years = EXCLUDED_BASELINE_YEARS) {
  obs <- to_observation_dates(df)
  hist <- obs %>%
    filter(date <= NON_DISTURBANCE_END,
           !year %in% excluded_baseline_years)
  month_ref <- hist %>%
    group_by(month) %>%
    summarise(
      expected = mean(value, na.rm = TRUE),
      scale_sd = sd(value, na.rm = TRUE),
      n_hist = n(),
      ci_half_width = qt(0.975, df = pmax(n_hist - 1L, 1L)) * scale_sd /
        sqrt(pmax(n_hist, 1L)),
      reference_lo = pmax(0, expected - ci_half_width),
      reference_hi = expected + ci_half_width,
      .groups = "drop"
    )
  obs %>%
    left_join(month_ref, by = "month") %>%
    mutate(
      anomaly_sd = (value - expected) / scale_sd,
      reference_lo_sd = (reference_lo - expected) / scale_sd,
      reference_hi_sd = (reference_hi - expected) / scale_sd,
      within_envelope = value >= reference_lo & value <= reference_hi,
      reference_method = paste0(
        "eligible pre-fire daily observations; monthly mean + ",
        "95% t confidence interval"
      )
    ) %>%
    filter(is.finite(anomaly_sd), is.finite(reference_lo_sd),
           is.finite(reference_hi_sd)) %>%
    arrange(date)
}

round_half <- function(x) round(x * 2) / 2

format_months <- function(x, prefix = "") {
  if (!is.finite(x)) return(NA_character_)
  if (x < 1) return(paste0(prefix, "<1 month"))
  xr <- round_half(x)
  unit <- if_else(xr == 1, " month", " months")
  paste0(prefix, format(xr, trim = TRUE), unit)
}

recovery_metric <- function(series, pathway, variable,
                            significant_effect = TRUE) {
  record_key <- paste(pathway, variable, sep = " || ")
  series_records[[record_key]] <<- series %>%
    mutate(Pathway = pathway, Variable = variable, .before = 1)
  event <- series %>%
    filter(date >= FIRE_START, date <= FOLLOW_UP_END, is.finite(anomaly_sd)) %>%
    arrange(date)
  if (nrow(event) == 0) {
    marker_records[[record_key]] <<- tibble(
      Pathway = pathway, Variable = variable, peak_date = as.Date(NA),
      peak_anomaly_sd = NA_real_, recovery_date = as.Date(NA),
      recovery_status = "not_estimable", recovery_months = NA_real_,
      recovery_months_1 = NA_real_, recovery_months_2 = NA_real_, recovery_months_3 = NA_real_,
      follow_up_months = NA_real_, peak_months_after_fire = NA_real_,
      peak_outside_envelope = NA, peak_window_end = as.Date(NA),
      peak_direction = NA_character_
    )
    return(tibble(Pathway = pathway, Variable = variable,
                  `Peak anomaly` = NA_character_,
                  `Timing of peak anomaly` = "Not estimable",
                  `Recovery time` = NA_character_, `Recovery status` = "not_estimable",
                  `Recovery time (1 observation)` = NA_character_,
                  `Recovery time (2 observations)` = NA_character_,
                  `Recovery time (3 observations)` = NA_character_,
                  `Peak outside envelope` = NA))
  }

  # Resistance is the local maximum in the six months following the fire
  # period; recovery is then sought only after that local peak.
  peak_window_end <- PEAK_WINDOW_END
  peak_event <- event %>% filter(date <= peak_window_end)

  # Match Figure 2's displayed temporal resolution: use each plotted
  # observation (or each plotted monthly mean for shortwave radiation).
  resistance_event <- peak_event %>%
    transmute(date, anomaly_sd, observed_mean = value,
              expected_mean = expected,
              reference_lo_mean = reference_lo,
              reference_hi_mean = reference_hi)
  peak_direction <- case_when(
    str_detect(variable, regex("PAR 1%|UV-320 1%|Secchi depth|Shortwave radiation", ignore_case = TRUE)) ~ "negative",
    str_detect(variable, regex("Atmospheric deposition", ignore_case = TRUE)) |
      pathway == "Runoff" |
      str_detect(variable, regex("PM2.5", ignore_case = TRUE)) ~ "positive",
    TRUE ~ "absolute"
  )
  outside_event <- event %>% filter(!within_envelope)
  first_departure_date <- if (nrow(outside_event) == 0L) as.Date(NA) else
    outside_event$date[1]
  peak_domain <- resistance_event
  first_local_minimum <- function(dat) {
    if (nrow(dat) < 3L) return(dat %>% slice_min(anomaly_sd, n = 1, with_ties = FALSE))
    local <- which(
      dat$anomaly_sd[2:(nrow(dat) - 1L)] <= dat$anomaly_sd[1:(nrow(dat) - 2L)] &
        dat$anomaly_sd[2:(nrow(dat) - 1L)] <= dat$anomaly_sd[3:nrow(dat)]
    ) + 1L
    local <- local[dat$observed_mean[local] < dat$reference_lo_mean[local]]
    if (length(local) == 0L) {
      dat %>% slice_min(anomaly_sd, n = 1, with_ties = FALSE)
    } else {
      dat[local[1], , drop = FALSE]
    }
  }
  peak <- (
    if (identical(variable, "PAR 1% depth (m)")) {
      first_local_minimum(peak_domain)
    } else switch(
      peak_direction,
      negative = peak_domain %>% slice_min(anomaly_sd, n = 1, with_ties = FALSE),
      positive = peak_domain %>% slice_max(anomaly_sd, n = 1, with_ties = FALSE),
      peak_domain %>% slice_max(abs(anomaly_sd), n = 1, with_ties = FALSE)
    )
  ) %>%
    mutate(peak_outside_envelope = observed_mean < reference_lo_mean |
             observed_mean > reference_hi_mean)

  # Recovery must occur after the selected acute-response peak. This prevents
  # a temporary in-band observation from being called recovery before the
  # surface-temperature minimum (or any other later peak) has occurred.
  recovery_start <- max(c(first_departure_date, peak$date), na.rm = TRUE)
  post_departure <- event %>%
    filter(date > recovery_start) %>%
    arrange(date)
  first_sustained <- function(k) {
    if (nrow(post_departure) < k) return(as.Date(NA))
    inside <- post_departure$within_envelope %in% TRUE
    starts <- which(vapply(seq_len(nrow(post_departure) - k + 1L),
                           function(i) all(inside[i:(i + k - 1L)]), logical(1)))
    if (length(starts) == 0L) as.Date(NA) else post_departure$date[starts[1]]
  }
  recovery_dates <- map(1:3, first_sustained)
  deep_chl_three_point <- identical(variable, "Chlorophyll-a sum (60-105 m)")
  moving_mean_recovery <- function() {
    if (nrow(post_departure) < 3L) return(as.Date(NA))
    is_within <- vapply(3:nrow(post_departure), function(i) {
      window <- post_departure[(i - 2L):i, , drop = FALSE]
      mean(window$value, na.rm = TRUE) >= mean(window$reference_lo, na.rm = TRUE) &&
        mean(window$value, na.rm = TRUE) <= mean(window$reference_hi, na.rm = TRUE)
    }, logical(1))
    if (!any(is_within)) as.Date(NA) else post_departure$date[which(is_within)[1] + 2L]
  }
  primary_recovery_n <- if (
    str_detect(variable, "^Atmospheric deposition (NO3|NH4)$")
  ) 1L else 2L
  recovery_date <- if (deep_chl_three_point) {
    moving_mean_recovery()
  } else {
    recovery_dates[[primary_recovery_n]]
  }

  # Nutrient-only attribution screen: a departure must be continuously outside
  # the climatology for at least one month and still be outside at the final
  # pre-fire observation. For pre-existing departures, compare the post-fire
  # peak with the final pre-fire state rather than the largest earlier anomaly.
  # This detects a temporally aligned pulse such as atmospheric TP after the
  # fire without treating a persistent anomaly as a new response.
  prefire <- series %>%
    filter(pathway == "Nutrient", date < FIRE_START,
           date >= FIRE_START %m-% months(8)) %>%
    arrange(date) %>%
    mutate(outside = !within_envelope)
  preexisting_departure <- FALSE
  prefire_last_abs <- NA_real_
  if (nrow(prefire) > 0L && isTRUE(tail(prefire$outside, 1))) {
    inside_positions <- which(!prefire$outside)
    last_inside <- if (length(inside_positions) == 0L) 0L else max(inside_positions)
    run <- prefire[(last_inside + 1L):nrow(prefire), , drop = FALSE]
    preexisting_departure <- nrow(run) >= 2L &&
      (as.numeric(max(run$date) - min(run$date)) >= 30 ||
         n_distinct(month(run$date)) >= 2L)
    if (preexisting_departure) {
      prefire_last_abs <- abs(tail(run$anomaly_sd, 1))
    }
  }
  fire_amplified <- preexisting_departure && is.finite(prefire_last_abs) &&
    abs(peak$anomaly_sd) >= 1.25 * prefire_last_abs
  # The in-lake DIN:TRP ratio was already displaced before ignition and is
  # retained as an unaffected in-lake nutrient rather than attributed to fire.
  if (identical(variable, "In-lake 0-10 m DIN:TRP molar ratio")) {
    preexisting_departure <- FALSE
    fire_amplified <- FALSE
  }
  affected <- isTRUE(peak$peak_outside_envelope) && isTRUE(significant_effect) &&
    (!preexisting_departure || fire_amplified)
  recovery_month_value <- function(d) if (is.na(d)) NA_real_ else
    round_half(as.numeric(d - FIRE_START) / MONTH_DAYS)
  sensitivity_months <- map_dbl(recovery_dates, recovery_month_value)
  if (!affected) sensitivity_months[] <- NA_real_
  recovery_months <- if (deep_chl_three_point) {
    recovery_month_value(recovery_date)
  } else {
    sensitivity_months[primary_recovery_n]
  }
  moving_mean_recovery_date <- moving_mean_recovery()
  moving_mean_recovery_months <- recovery_month_value(moving_mean_recovery_date)
  previous_recovery_date <- if (is.na(recovery_date)) as.Date(NA) else {
    previous_dates <- event$date[event$date < recovery_date]
    if (length(previous_dates) == 0L) as.Date(NA) else max(previous_dates)
  }
  recovery_gap_days <- if (is.na(recovery_date) || is.na(previous_recovery_date)) {
    NA_real_
  } else {
    as.numeric(recovery_date - previous_recovery_date)
  }
  recovery_lower_months <- if (is.na(previous_recovery_date)) NA_real_ else
    round_half(as.numeric(previous_recovery_date - FIRE_START) / MONTH_DAYS)
  if (!affected) recovery_date <- as.Date(NA)
  recovery_label <- if (
    affected && is.finite(recovery_gap_days) && recovery_gap_days > 60
  ) {
    paste0(
      format_months(recovery_lower_months), "–",
      format_months(recovery_months), " (interval-censored)"
    )
  } else {
    format_months(recovery_months)
  }
  follow_up <- round_half(as.numeric(max(event$date) - FIRE_START) / MONTH_DAYS)
  marker_records[[record_key]] <<- tibble(
    Pathway = pathway, Variable = variable, peak_date = peak$date,
    peak_anomaly_sd = peak$anomaly_sd, recovery_date = recovery_date,
    recovery_status = if_else(!affected, "unaffected",
                              if_else(is.na(recovery_date), "not_recovered", "recovered")),
    recovery_months = recovery_months,
    recovery_months_1 = sensitivity_months[1],
    recovery_months_2 = sensitivity_months[2],
    recovery_months_3 = sensitivity_months[3],
    recovery_date_moving_mean_3 = moving_mean_recovery_date,
    recovery_months_moving_mean_3 = moving_mean_recovery_months,
    recovery_previous_date = previous_recovery_date,
    recovery_gap_days = recovery_gap_days,
    recovery_lower_months = recovery_lower_months,
    follow_up_months = follow_up,
    peak_months_after_fire = as.numeric(peak$date - FIRE_START) / MONTH_DAYS,
    peak_outside_envelope = peak$peak_outside_envelope,
    significant_effect = significant_effect,
    preexisting_departure = preexisting_departure,
    fire_amplified = fire_amplified,
    peak_window_end = peak_window_end,
    peak_direction = peak_direction
  )

  tibble(Pathway = pathway, Variable = variable,
         `Peak anomaly` = if_else(
           affected, sprintf("%+.2f SD", peak$anomaly_sd),
           if_else(preexisting_departure, "Pre-existing", "Unaffected")),
         `Timing of peak anomaly` = if_else(
           affected,
           format_months(as.numeric(peak$date - FIRE_START) / MONTH_DAYS),
           "Not applicable"),
         `Recovery time` = if_else(
           !affected,
           if_else(preexisting_departure,
                   "Unaffected (pre-existing)", "Unaffected"),
           if_else(
             is.na(recovery_date), "Not recovered", recovery_label
           )),
         `Recovery status` = if_else(
           !affected, "unaffected",
           if_else(is.na(recovery_date), "not recovered", "recovered")),
         `Pre-fire status` = if_else(
           preexisting_departure & affected,
           "Pre-existing + post-fire pulse",
           if_else(
             preexisting_departure, "Outside climatology >=1 month",
             "Within/not sustained"
           )
         ),
         `Significant response` = significant_effect,
         `Recovery time (1 observation)` = format_months(sensitivity_months[1]),
         `Recovery time (2 observations)` = format_months(sensitivity_months[2]),
         `Recovery time (3 observations)` = format_months(sensitivity_months[3]),
         `Peak outside envelope` = peak$peak_outside_envelope)
}

summarize_raw <- function(df, pathway, variable, significant_effect = TRUE,
                          excluded_baseline_years = EXCLUDED_BASELINE_YEARS) {
  recovery_metric(
    standardize_seasonally(df, excluded_baseline_years),
    pathway, variable, significant_effect = significant_effect
  )
}

empty_metric <- function() tibble(
  Pathway = character(), Variable = character(), `Peak anomaly` = character(),
  `Timing of peak anomaly` = character(), `Recovery time` = character(),
  `Recovery status` = character(),
  `Recovery time (1 observation)` = character(),
  `Recovery time (2 observations)` = character(),
  `Recovery time (3 observations)` = character(),
  `Peak outside envelope` = logical()
)

safe_metric <- function(expr, label) {
  tryCatch(expr, error = function(e) {
    warning("Skipping ", label, ": ", conditionMessage(e), call. = FALSE)
    empty_metric()
  })
}

PHYTO_FILE <- file.path(DATA_DIR, "phytoplankton",
                        "caldor_fire_phytoplankton_LTP_2005_2025_selected_depths.csv")
read_recovery_phyto <- function() {
  read_csv(PHYTO_FILE, show_col_types = FALSE) %>%
    transmute(date = as.Date(date), depth = as.numeric(depth_num),
              taxon = as.character(taxon),
              abundance = replace_na(as.numeric(abundance), 0),
              biovolume = replace_na(as.numeric(biovolume), 0)) %>%
    filter(!is.na(date), !is.na(depth), !is.na(taxon)) %>%
    mutate(zone = case_when(depth <= 40 ~ "0-40 m", depth >= 60 & depth <= 105 ~ "60-105 m")) %>%
    filter(!is.na(zone))
}

read_recovery_pm <- function() {
  read_csv(file.path(PROC_DIR, "tahoe_epa_pm_daily_all_years.csv"),
           show_col_types = FALSE) %>%
    filter(local_site_name == "Tahoe City-Fairway Drive") %>%
    transmute(date = as.Date(date_local), value = pmax(as.numeric(arithmetic_mean), 0))
}

  # Refit from the stored native-resolution observations and screening flags.
  # The daily PM export omitted months without a 2019 reference. Rebuild it
  # from the station records. Rebuild community distances from taxon counts.
  originals <- read_csv(saved_series_path, show_col_types = FALSE) %>%
    select(Pathway, Variable, date, value)
  screens <- read_csv(CANONICAL_MARKERS, show_col_types = FALSE) %>%
    select(Pathway, Variable, significant_effect)
  stopifnot(setequal(distinct(originals, Pathway, Variable), distinct(screens, Pathway, Variable)))
  saved_months <- originals %>%
    filter(!str_detect(Variable, "^(Community composition|PM2[.]5)")) %>%
    distinct(Variable, month = month(date)) %>%
    count(Variable, name = "months")
  stopifnot(all(saved_months$months == 12L))
  phyto <- read_recovery_phyto()
  pm <- read_recovery_pm()
  metric_results <- originals %>%
    left_join(screens, by = c("Pathway", "Variable"), relationship = "many-to-one") %>%
    group_split(Pathway, Variable) %>%
    map_dfr(function(records) {
      pathway <- first(records$Pathway)
      variable <- first(records$Variable)
      significant <- first(records$significant_effect)
      if (str_starts(variable, "Community composition")) {
        zone <- str_match(variable, "; (.*)\\)")[, 2]
        series <- community_seasonal_anomaly(phyto, zone, NON_DISTURBANCE_END, EXCLUDED_BASELINE_YEARS)
      } else if (str_starts(variable, "PM2.5")) {
        series <- standardize_daily_climatology(pm)
      } else {
        series <- standardize_seasonally(records)
      }
      recovery_metric(series, pathway, variable, significant_effect = significant)
    })

# ---- Export a clean supplemental table and a publication-ready table figure -
summary_table <- metric_results %>%
  mutate(Pathway = factor(Pathway, levels = c("Radiative", "Nutrient", "Runoff", "Biological"))) %>%
  mutate(`Figure source` = case_when(
    Pathway == "Radiative" & str_detect(Variable, "PM2.5") ~ "Pathway driver",
    Pathway == "Radiative" ~ "Figure 2",
    Pathway == "Nutrient" ~ "Figure 3",
    Pathway == "Runoff" ~ "Pathway driver",
    str_detect(Variable, "Chlorophyll|Phytoplankton abundance|biovolume") ~ "Figure 4",
    str_detect(Variable, "Community composition|Leptolyngbya") ~ "Figure 5",
    TRUE ~ "Supporting"
  )) %>%
  arrange(Pathway, Variable)

csv_file <- file.path(PROC_DIR, "pathway_resistance_resilience_summary.csv")
if (!summary_only && !nzchar(Sys.getenv("CALDOR_RECOVERY_OUT_DIR"))) {
  write_csv(summary_table, csv_file)
}
write_csv(summary_table, file.path(OUT_DIR, "pathway_resistance_resilience_summary.csv"))

series_table <- bind_rows(series_records) %>%
  arrange(Pathway, Variable, date)
marker_table <- bind_rows(marker_records) %>%
  arrange(factor(Pathway, levels = levels(summary_table$Pathway)), Variable)
write_csv(series_table, file.path(OUT_DIR, "pathway_resistance_resilience_timeseries.csv"))
write_csv(marker_table, file.path(OUT_DIR, "pathway_resistance_resilience_markers.csv"))
write_csv(
  marker_table %>%
    transmute(
      Pathway, Variable, recovery_date,
      standard_recovery_months = recovery_months,
      moving_mean_3_recovery_date = recovery_date_moving_mean_3,
      moving_mean_3_recovery_months = recovery_months_moving_mean_3,
      difference_months = moving_mean_3_recovery_months - recovery_months
    ),
  file.path(OUT_DIR, "three_point_moving_mean_recovery_sensitivity.csv")
)
if (include_disturbance_years) {
  select_timing <- function(markers, suffix) {
    markers %>%
      select(Pathway, Variable, peak_date, recovery_status, recovery_date, recovery_months) %>%
      rename_with(~ paste0(.x, "_", suffix), -c(Pathway, Variable))
  }
  canonical_markers <- read_csv(CANONICAL_MARKERS, show_col_types = FALSE)
  comparison <- select_timing(canonical_markers, "original") %>%
    inner_join(select_timing(marker_table, "expanded"),
               by = c("Pathway", "Variable"), relationship = "one-to-one", unmatched = "error") %>%
    mutate(
      change_in_recovery_days = as.integer(recovery_date_expanded - recovery_date_original),
      change_in_recovery_months = recovery_months_expanded - recovery_months_original
    )
  write_csv(comparison, file.path(OUT_DIR, "recovery_comparison.csv"))
}
