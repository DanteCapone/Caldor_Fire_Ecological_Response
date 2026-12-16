# =============================================================================
# Lake Tahoe upper-water stability following Sahoo et al. (2016), with the
# January 2026 CTD-processing draft's TEOS-10 conductivity-density pathway.
#
# This module is sourced by ctd_profiles_stability.R. It replaces whole-lake
# Schmidt stability in manuscript-facing Figure S8 with the simple upper-water
# stability index (SI) proposed specifically for Lake Tahoe's upper 100 m;
# Figure S8 pairs LTP stability with LTP density-threshold mixed-layer depth
# and July 2021-January 2022 LTP temperature profiles with climatologies.
# Raw CTD data are never modified.
# =============================================================================

suppressPackageStartupMessages(library(gsw))

ctd_long_file <- file.path(
  proj_root, "data", "lake_environmental_data", "ctd", "ctd_casts",
  "ctd_data_2005_2025.csv"
)
ctd_info_file <- file.path(
  proj_root, "data", "lake_environmental_data", "ctd", "ctd_casts",
  "ctd_info_2005_2025.csv"
)
processed_profiles_1m_file <- file.path(
  proj_root, "data", "processed", "ctd",
  "ctd_unesco1983_profiles_1m_2005_2025.csv"
)
mld_fallback_validation_file <- file.path(
  proj_root, "data", "processed", "ctd",
  "ctd_mld_processed_1m_fallback_validation.csv"
)
ltp_mld_file <- file.path(
  proj_root, "data", "processed", "ctd",
  "ltp_mixed_layer_depth_density_2005_2025.csv"
)
mixed_density_metrics_file <- file.path(
  proj_root, "data", "processed", "ctd",
  "ctd_mixed_source_stability_mld_2005_2025.csv"
)

metrics_file_sahoo <- file.path(
  proc_dir, "ctd_sahoo_upper100_stability_teos10_2005_2025.csv"
)
metric_plot_file_sahoo <- file.path(
  proc_dir, "ctd_sahoo_upper100_stability_teos10_2019_2023_plot_data.csv"
)
temperature_profile_plot_file <- file.path(
  proc_dir, "ctd_ltp_temperature_profiles_jul2021_jan2022_plot_data.csv"
)
temperature_profile_mld_file <- file.path(
  proc_dir, "ctd_ltp_temperature_profile_mld_jul2021_jan2022.csv"
)
audit_file_sahoo <- file.path(
  proc_dir, "ctd_sahoo_upper100_stability_teos10_2021_audit.csv"
)
pair_file_sahoo <- file.path(
  proc_dir, "ctd_sahoo_upper100_stability_teos10_2021_station_pairs.csv"
)
validation_file_sahoo <- file.path(
  proc_dir, "ctd_sahoo_upper100_stability_teos10_validation.csv"
)
methods_file_sahoo <- file.path(
  proc_dir, "ctd_sahoo_upper100_stability_teos10_methods.csv"
)

required_inputs <- c(ctd_long_file, ctd_info_file, ltp_mld_file)
missing_inputs <- required_inputs[!file.exists(required_inputs)]
if (length(missing_inputs)) {
  stop(
    "Missing CTD inputs for the Sahoo upper-water SI: ",
    paste(missing_inputs, collapse = ", ")
  )
}

accepted_instruments <- c("SBE19", "SBE25", "SBE25+", "RBR")
excluded_instrument <- "SBE25err"
upper_depths_m <- 1:100
profile_depths_m <- 1:150
upper_centroid_m <- mean(range(upper_depths_m))
upper_bin_width_m <- 1
minimum_upper_bins <- length(upper_depths_m)
gravity_m_s2 <- 9.80665
density_smoothing_window_bins <- 5L
focal_start <- as.Date("2019-01-01")
focal_end <- as.Date("2023-12-31")
fire_start <- as.Date("2021-08-14")
fire_end <- as.Date("2021-10-21")
climatology_excluded_years <- c(2021L, 2022L)
minimum_climatology_years <- 3L
ctd_gap_start <- as.Date("2022-02-01")
ctd_gap_end <- as.Date("2022-04-30")
temperature_profile_months <- c(7L, 8L, 9L, 10L, 11L, 12L, 1L)
temperature_profile_window_start <- as.Date("2021-07-01")
temperature_profile_window_end <- as.Date("2022-01-31")
use_processed_1m_fallback <- tolower(
  Sys.getenv("CALDOR_S8_USE_PROCESSED_1M_FALLBACK", unset = "0")
) %in% c("1", "true", "yes")
known_incomplete_surface_cast <- "CTDSBE25120070627001001"

# Representative station coordinates are used only by the GSW conversion from
# Practical to Absolute Salinity. LTP coordinates are from the long-term disk
# station description; MLTP coordinates are from the TERC/NOAA station record.
# The Absolute-Salinity correction is very small at Lake Tahoe salinities, but
# retaining station-specific coordinates makes the implementation explicit.
station_coordinates <- data.table::data.table(
  Station_ID = c("Index", "Mid-lake"),
  longitude_deg_east = c(-120.150000, -120.015417),
  latitude_deg_north = c(39.093833, 39.141667)
)

mean_or_na <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)) mean(x) else NA_real_
}

first_or_na <- function(x) {
  x <- x[!is.na(x)]
  if (length(x)) x[[1]] else NA
}

sahoo_upper_water_si <- function(depth_m, density_kg_m3) {
  keep <- is.finite(depth_m) & is.finite(density_kg_m3) &
    depth_m %in% upper_depths_m
  z <- depth_m[keep]
  rho <- density_kg_m3[keep]
  ord <- order(z)
  z <- z[ord]
  rho <- rho[ord]
  if (!identical(as.integer(z), as.integer(upper_depths_m))) return(NA_real_)

  # Eq. 5 of Sahoo et al. (2016). The published discrete sum assumes 1 m
  # spacing and has units kg m^-2. We use observed bins 1-100 m and therefore
  # zbar = 50.5 m; no synthetic surface observation is introduced.
  sum((z - upper_centroid_m) * rho)
}

maximum_buoyancy_frequency <- function(depth_m, density_kg_m3) {
  keep <- is.finite(depth_m) & is.finite(density_kg_m3) &
    depth_m %in% upper_depths_m
  z <- depth_m[keep]
  rho <- density_kg_m3[keep]
  ord <- order(z)
  z <- z[ord]
  rho <- rho[ord]
  if (!identical(as.integer(z), as.integer(upper_depths_m))) {
    return(c(
      maximum_buoyancy_frequency_s_1 = NA_real_,
      maximum_buoyancy_frequency_squared_s_2 = NA_real_,
      maximum_buoyancy_frequency_depth_m = NA_real_
    ))
  }

  rho_smoothed <- data.table::frollmean(
    rho, n = density_smoothing_window_bins,
    align = "center", fill = NA_real_
  )
  density_gradient_kg_m4 <- rep(NA_real_, length(z))
  interior <- 2:(length(z) - 1L)
  density_gradient_kg_m4[interior] <-
    (rho_smoothed[interior + 1L] - rho_smoothed[interior - 1L]) /
    (z[interior + 1L] - z[interior - 1L])
  n_squared_s_2 <- gravity_m_s2 / rho_smoothed * density_gradient_kg_m4
  stable <- which(is.finite(n_squared_s_2) & n_squared_s_2 > 0)
  if (!length(stable)) {
    return(c(
      maximum_buoyancy_frequency_s_1 = NA_real_,
      maximum_buoyancy_frequency_squared_s_2 = NA_real_,
      maximum_buoyancy_frequency_depth_m = NA_real_
    ))
  }
  maximum_index <- stable[which.max(n_squared_s_2[stable])]
  c(
    maximum_buoyancy_frequency_s_1 = sqrt(n_squared_s_2[maximum_index]),
    maximum_buoyancy_frequency_squared_s_2 = n_squared_s_2[maximum_index],
    maximum_buoyancy_frequency_depth_m = z[maximum_index]
  )
}

if (!use_processed_1m_fallback) {
message("Reading final assembled CTD downcasts for TEOS-10 upper-water SI...")
ctd <- data.table::fread(
  ctd_long_file,
  select = c(
    "CTD_ID", "Event_ID", "Station_ID", "Cast_Date_Time_Local",
    "Instrument", "Cast_Duplicate", "Cast_Flag", "Depth", "Temperature",
    "Conductivity", "Absolute_Pressure", "Practical_Salinity", "Density"
  ),
  na.strings = c("", "NA", "NULL"),
  showProgress = FALSE
)
ctd_info <- readr::read_csv(
  ctd_info_file, show_col_types = FALSE, progress = FALSE, lazy = FALSE
) %>%
  transmute(
    CTD_ID,
    information_duplicate = suppressWarnings(as.integer(Duplicate)),
    information_cast_flag = suppressWarnings(as.integer(Flag)),
    depth_flag = suppressWarnings(as.integer(Depth_Flag)),
    temperature_flag = suppressWarnings(as.integer(Temperature_Flag)),
    conductivity_flag = suppressWarnings(as.integer(Conductivity_Flag)),
    pressure_flag = suppressWarnings(as.integer(Hydrostatic_Pressure_Flag)),
    archived_salinity_flag = suppressWarnings(as.integer(Practical_Salinity_Flag)),
    archived_density_flag = suppressWarnings(as.integer(Density_Flag)),
    metadata_note = Note
  ) %>%
  as.data.table()

ctd[, date := as.IDate(substr(Cast_Date_Time_Local, 1L, 10L))]
ctd[, `:=`(
  Cast_Duplicate = as.integer(Cast_Duplicate),
  Cast_Flag = as.integer(Cast_Flag)
)]
ctd <- merge(ctd, ctd_info, by = "CTD_ID", all.x = TRUE, sort = FALSE)
ctd[, `:=`(
  duplicate_use = data.table::fcoalesce(
    Cast_Duplicate, information_duplicate, 0L
  ),
  cast_flag_use = data.table::fcoalesce(
    information_cast_flag, Cast_Flag, 5L
  )
)]
ctd[, valid_upper_row :=
      duplicate_use == 0L & cast_flag_use <= 3L &
      data.table::fcoalesce(depth_flag, 5L) <= 3L &
      data.table::fcoalesce(temperature_flag, 5L) <= 3L &
      data.table::fcoalesce(conductivity_flag, 5L) <= 3L &
      data.table::fcoalesce(pressure_flag, 5L) <= 3L &
      Instrument %chin% accepted_instruments &
      Station_ID %chin% c("Index", "Mid-lake") &
      is.finite(Depth) & Depth >= 0.5 & Depth <= 150.5 &
      is.finite(Temperature) &
      is.finite(Conductivity) & Conductivity > 0 &
      is.finite(Absolute_Pressure) & Absolute_Pressure >= 0]

message("Averaging final 0.2 m downcast data into 1 m upper-water bins...")
profile_rows <- ctd[valid_upper_row == TRUE]
profile_rows[, depth_m := round(Depth / upper_bin_width_m) * upper_bin_width_m]
profiles <- profile_rows[
  depth_m %in% profile_depths_m,
  .(
    temperature_its90_c = mean(Temperature),
    conductivity_us_cm = mean(Conductivity),
    pressure_dbar = mean(Absolute_Pressure),
    archived_practical_salinity = mean_or_na(Practical_Salinity),
    archived_density_kg_m3 = mean_or_na(Density),
    archived_salinity_qc_usable = all(
      data.table::fcoalesce(archived_salinity_flag, 5L) <= 3L
    ),
    archived_density_qc_usable = all(
      data.table::fcoalesce(archived_density_flag, 5L) <= 3L
    ),
    raw_0_2m_rows = .N,
    metadata_note = first_or_na(metadata_note)
  ),
  by = .(
    CTD_ID, Event_ID, Station_ID, Instrument, date, depth_m
  )
]
profiles <- merge(
  profiles, station_coordinates, by = "Station_ID", all.x = TRUE,
  sort = FALSE
)
data.table::setorder(profiles, CTD_ID, depth_m)
} else {
  message(
    "Using the validated processed unsmoothed 1 m profile fallback for S8..."
  )
  fallback_validation <- data.table::fread(
    mld_fallback_validation_file, showProgress = FALSE
  )
  if (
    nrow(fallback_validation) != 675L ||
      any(fallback_validation$unexpected_validation_failure)
  ) {
    stop(
      "S8 processed-profile fallback requires a passing MLD fallback audit: ",
      mld_fallback_validation_file
    )
  }
  canonical_cast_ids <- fallback_validation$CTD_ID
  profiles <- data.table::fread(
    processed_profiles_1m_file,
    select = c(
      "CTD_ID", "Event_ID", "Station_ID", "Instrument", "date", "depth_m",
      "temperature_its90_c_unsmoothed",
      "conductivity_us_cm_unsmoothed",
      "archived_absolute_pressure_dbar"
    ),
    showProgress = FALSE
  )[
    CTD_ID %chin% canonical_cast_ids &
      Instrument %chin% accepted_instruments &
      Station_ID %chin% c("Index", "Mid-lake") &
      is.finite(depth_m) & depth_m %in% profile_depths_m &
      is.finite(temperature_its90_c_unsmoothed) &
      is.finite(conductivity_us_cm_unsmoothed) &
      conductivity_us_cm_unsmoothed > 0 &
      is.finite(archived_absolute_pressure_dbar) &
      archived_absolute_pressure_dbar >= 0,
    .(
      temperature_its90_c = mean(temperature_its90_c_unsmoothed),
      conductivity_us_cm = mean(conductivity_us_cm_unsmoothed),
      pressure_dbar = mean(archived_absolute_pressure_dbar),
      archived_practical_salinity = NA_real_,
      archived_density_kg_m3 = NA_real_,
      archived_salinity_qc_usable = FALSE,
      archived_density_qc_usable = FALSE,
      raw_0_2m_rows = NA_integer_,
      metadata_note = "Validated processed unsmoothed 1 m fallback"
    ),
    by = .(CTD_ID, Event_ID, Station_ID, Instrument, date, depth_m)
  ]
  profiles[, date := as.IDate(date)]
  profiles <- merge(
    profiles, station_coordinates, by = "Station_ID", all.x = TRUE,
    sort = FALSE
  )
  data.table::setorder(profiles, CTD_ID, depth_m)
}

message("Applying the draft protocol's GSW/TEOS-10 conductivity pathway...")
profiles[, practical_salinity_gsw := gsw::gsw_SP_from_C(
  conductivity_us_cm / 1000, temperature_its90_c, pressure_dbar
)]
profiles[, absolute_salinity_g_kg := gsw::gsw_SA_from_SP(
  practical_salinity_gsw, pressure_dbar,
  longitude_deg_east, latitude_deg_north
)]
profiles[, conservative_temperature_c := gsw::gsw_CT_from_t(
  absolute_salinity_g_kg, temperature_its90_c, pressure_dbar
)]
profiles[, `:=`(
  density_insitu_teos10_kg_m3 = gsw::gsw_rho(
    absolute_salinity_g_kg, conservative_temperature_c, pressure_dbar
  ),
  density_reference_p0_teos10_kg_m3 = gsw::gsw_rho(
    absolute_salinity_g_kg, conservative_temperature_c, rep(0, .N)
  )
)]
profiles[, conservative_temperature_freshwater_c := gsw::gsw_CT_from_t(
  rep(0, .N), temperature_its90_c, pressure_dbar
)]
profiles[, density_temperature_only_p0_teos10_kg_m3 := gsw::gsw_rho(
  rep(0, .N), conservative_temperature_freshwater_c, rep(0, .N)
)]

# Retain only mathematically complete, finite 1-100 m profiles. Missing bins are
# not silently interpolated, and no artificial 0 m observation is introduced.
message("Calculating Sahoo upper-water SI and TEOS-10 buoyancy frequency...")
metrics <- profiles[
  , {
    upper_profile <- depth_m %in% upper_depths_m
    complete_upper_profile <-
      data.table::uniqueN(depth_m[upper_profile]) == minimum_upper_bins &&
      all(upper_depths_m %in% depth_m) &&
      all(is.finite(density_reference_p0_teos10_kg_m3[upper_profile]))
    si_reference <- if (complete_upper_profile) {
      sahoo_upper_water_si(depth_m, density_reference_p0_teos10_kg_m3)
    } else NA_real_
    si_insitu <- if (complete_upper_profile) {
      sahoo_upper_water_si(depth_m, density_insitu_teos10_kg_m3)
    } else NA_real_
    si_temperature <- if (complete_upper_profile) {
      sahoo_upper_water_si(
        depth_m, density_temperature_only_p0_teos10_kg_m3
      )
    } else NA_real_
    buoyancy <- if (complete_upper_profile) {
      maximum_buoyancy_frequency(
        depth_m, density_reference_p0_teos10_kg_m3
      )
    } else c(
      maximum_buoyancy_frequency_s_1 = NA_real_,
      maximum_buoyancy_frequency_squared_s_2 = NA_real_,
      maximum_buoyancy_frequency_depth_m = NA_real_
    )
    .(
      Event_ID = data.table::first(Event_ID),
      Station_ID = data.table::first(Station_ID),
      Instrument = data.table::first(Instrument),
      date = as.Date(data.table::first(date)),
      minimum_depth_m = min(depth_m),
      maximum_depth_m = max(depth_m),
      n_upper_1m_bins = data.table::uniqueN(depth_m[upper_profile]),
      complete_upper_profile = complete_upper_profile,
      upper_water_si_kg_m2 = si_reference,
      upper_water_si_insitu_density_kg_m2 = si_insitu,
      pressure_compressibility_effect_kg_m2 = si_insitu - si_reference,
      upper_water_si_temperature_only_kg_m2 = si_temperature,
      conductivity_density_effect_kg_m2 = si_reference - si_temperature,
      maximum_buoyancy_frequency_s_1 = unname(
        buoyancy["maximum_buoyancy_frequency_s_1"]
      ),
      maximum_buoyancy_frequency_squared_s_2 = unname(
        buoyancy["maximum_buoyancy_frequency_squared_s_2"]
      ),
      maximum_buoyancy_frequency_depth_m = unname(
        buoyancy["maximum_buoyancy_frequency_depth_m"]
      ),
      mean_temperature_1_10m_c = mean(
        temperature_its90_c[depth_m >= 1 & depth_m <= 10]
      ),
      mean_temperature_90_100m_c = mean(
        temperature_its90_c[depth_m >= 90 & depth_m <= 100]
      ),
      temperature_contrast_1_10_minus_90_100m_c =
        mean(temperature_its90_c[depth_m >= 1 & depth_m <= 10]) -
        mean(temperature_its90_c[depth_m >= 90 & depth_m <= 100]),
      mean_density_1_10m_kg_m3 = mean(
        density_reference_p0_teos10_kg_m3[depth_m >= 1 & depth_m <= 10]
      ),
      mean_density_90_100m_kg_m3 = mean(
        density_reference_p0_teos10_kg_m3[depth_m >= 90 & depth_m <= 100]
      ),
      density_contrast_90_100_minus_1_10m_kg_m3 =
        mean(density_reference_p0_teos10_kg_m3[
          depth_m >= 90 & depth_m <= 100
        ]) -
        mean(density_reference_p0_teos10_kg_m3[
          depth_m >= 1 & depth_m <= 10
        ])
    )
  },
  by = CTD_ID
]
metrics[, `:=`(
  station = factor(
    data.table::fcase(
      Station_ID == "Index", "LTP",
      Station_ID == "Mid-lake", "MLTP",
      default = Station_ID
    ),
    levels = c("LTP", "MLTP")
  ),
  year = lubridate::year(date),
  month = lubridate::month(date)
)]
data.table::setorder(metrics, date, Station_ID, CTD_ID)
if (use_processed_1m_fallback) {
  reconstructed_metrics <- data.table::copy(metrics)
  canonical_metrics <- data.table::fread(
    metrics_file_sahoo, na.strings = c("", "NA"), showProgress = FALSE
  )
  metric_check <- merge(
    reconstructed_metrics[, .(
      CTD_ID,
      reconstructed_complete_upper_profile = complete_upper_profile,
      reconstructed_upper_water_si_kg_m2 = upper_water_si_kg_m2,
      reconstructed_mean_temperature_1_10m_c = mean_temperature_1_10m_c,
      reconstructed_mean_density_1_10m_kg_m3 = mean_density_1_10m_kg_m3
    )],
    canonical_metrics[, .(
      CTD_ID,
      canonical_complete_upper_profile = complete_upper_profile,
      canonical_upper_water_si_kg_m2 = upper_water_si_kg_m2,
      canonical_mean_temperature_1_10m_c = mean_temperature_1_10m_c,
      canonical_mean_density_1_10m_kg_m3 = mean_density_1_10m_kg_m3
    )],
    by = "CTD_ID", all = TRUE, sort = FALSE
  )
  metric_check[, invalid :=
    is.na(reconstructed_complete_upper_profile) |
      is.na(canonical_complete_upper_profile) |
      reconstructed_complete_upper_profile != canonical_complete_upper_profile |
      (
        canonical_complete_upper_profile &
          (
            !is.finite(reconstructed_upper_water_si_kg_m2) |
              abs(
                reconstructed_upper_water_si_kg_m2 -
                  canonical_upper_water_si_kg_m2
              ) > 1e-8
          )
      ) |
      (
        CTD_ID != known_incomplete_surface_cast &
          (
            abs(
              reconstructed_mean_temperature_1_10m_c -
                canonical_mean_temperature_1_10m_c
            ) > 1e-8 |
              abs(
                reconstructed_mean_density_1_10m_kg_m3 -
                  canonical_mean_density_1_10m_kg_m3
              ) > 1e-8
          )
      )]
  if (nrow(metric_check) != 675L || any(metric_check$invalid)) {
    stop("Processed S8 profile reconstruction differs from canonical metrics.")
  }
  canonical_metrics[, `:=`(
    date = as.Date(date),
    station = factor(as.character(station), levels = c("LTP", "MLTP"))
  )]
  metrics <- canonical_metrics
  message("Canonical Sahoo metrics validated and preserved unchanged.")
} else {
  readr::write_csv(as_tibble(metrics), metrics_file_sahoo, na = "")
}

# Build the mixed-source product only after the primary conductivity-qualified
# SI file has been refreshed, so the normal Supporting Information entrypoint
# has no stale-output or circular dependency.
sys.source(
  file.path(
    proj_root, "R", "internal", "supporting", "physical",
    "lisst_temperature_density_gap_fill.R"
  ),
  envir = new.env(parent = environment())
)
if (!file.exists(mixed_density_metrics_file)) {
  stop("The LISST mixed-source density module did not create: ",
       mixed_density_metrics_file)
}

# Validation reproduces the draft protocol's archived salinity and in-situ
# density. The surface-referenced density is intentionally used only for the
# stability metrics so pressure-driven compression is not counted as thermal
# stratification.
if (!use_processed_1m_fallback) {
validation_summary <- dplyr::bind_rows(
  profiles[
    archived_salinity_qc_usable & is.finite(archived_practical_salinity) &
      is.finite(practical_salinity_gsw),
    {
      difference <- practical_salinity_gsw - archived_practical_salinity
      .(
        comparison = "Recomputed GSW practical salinity minus archived practical salinity",
        n_depth_bins = .N,
        median_difference = median(difference),
        mean_difference = mean(difference),
        root_mean_square_difference = sqrt(mean(difference^2)),
        maximum_absolute_difference = max(abs(difference))
      )
    },
    by = .(Instrument, Station_ID)
  ],
  profiles[
    archived_density_qc_usable & is.finite(archived_density_kg_m3) &
      is.finite(density_insitu_teos10_kg_m3),
    {
      difference <- density_insitu_teos10_kg_m3 - archived_density_kg_m3
      .(
        comparison = "Recomputed TEOS-10 in-situ density minus archived density (kg m-3)",
        n_depth_bins = .N,
        median_difference = median(difference),
        mean_difference = mean(difference),
        root_mean_square_difference = sqrt(mean(difference^2)),
        maximum_absolute_difference = max(abs(difference))
      )
    },
    by = .(Instrument, Station_ID)
  ]
) %>%
  arrange(comparison, Instrument, Station_ID)
readr::write_csv(validation_summary, validation_file_sahoo, na = "")
} else {
  message("Preserving the existing raw-profile salinity/density validation.")
}

daily_metrics <- metrics[
  complete_upper_profile & is.finite(upper_water_si_kg_m2),
  .(
    upper_water_si_kg_m2 = mean(upper_water_si_kg_m2),
    upper_water_si_temperature_only_kg_m2 = mean(
      upper_water_si_temperature_only_kg_m2
    ),
    conductivity_density_effect_kg_m2 = mean(
      conductivity_density_effect_kg_m2
    ),
    pressure_compressibility_effect_kg_m2 = mean(
      pressure_compressibility_effect_kg_m2
    ),
    maximum_buoyancy_frequency_s_1 = mean(
      maximum_buoyancy_frequency_s_1
    ),
    temperature_contrast_1_10_minus_90_100m_c = mean(
      temperature_contrast_1_10_minus_90_100m_c
    ),
    density_contrast_90_100_minus_1_10m_kg_m3 = mean(
      density_contrast_90_100_minus_1_10m_kg_m3
    ),
    n_casts = .N
  ),
  by = .(date, Station_ID, station, year, month)
]

make_station_metric_data <- function(
    metric_source, value_column, metric_name, station_name = "LTP") {
  climatology_source <- metric_source[
    station == station_name &
      !year %in% climatology_excluded_years & is.finite(get(value_column)),
    .(year_month_value = mean(get(value_column))),
    by = .(station, year, month)
  ]
  climatology <- climatology_source[
    , .(
      n_years = .N,
      clim_mean = mean(year_month_value),
      clim_sd = stats::sd(year_month_value)
    ),
    by = .(station, month)
  ][n_years >= minimum_climatology_years]
  climatology[, `:=`(
    clim_lo = clim_mean - data.table::fcoalesce(clim_sd, 0),
    clim_hi = clim_mean + data.table::fcoalesce(clim_sd, 0)
  )]
  month_starts <- seq(
    lubridate::floor_date(focal_start, "month"),
    lubridate::floor_date(focal_end, "month"),
    by = "month"
  )
  months <- data.table::CJ(
    station = factor(station_name, levels = station_name),
    month_start = month_starts,
    unique = TRUE
  )
  months[, `:=`(
    date = month_start + lubridate::days(14),
    month = lubridate::month(month_start)
  )]
  months <- merge(
    months, climatology, by = c("station", "month"), all.x = TRUE
  )
  data.table::setorder(months, station, date)

  focal <- metric_source[
    station == station_name & date >= focal_start & date <= focal_end &
      is.finite(get(value_column)),
    .(
      metric = metric_name,
      series = "2019-2023 observations",
      station,
      date = as.Date(date),
      value = get(value_column),
      lower = NA_real_,
      upper = NA_real_,
      n = n_casts,
      observation_source = if (
        "observation_source" %in% names(metric_source)
      ) as.character(observation_source) else NA_character_
    )
  ][order(station, date)]
  focal[, segment := cumsum(
    data.table::fcoalesce(as.numeric(date - shift(date)) > 90, TRUE)
  ), by = station]
  climatology_export <- months[
    , .(
      metric = metric_name,
      series = "Other-year monthly climatology",
      station,
      date = as.Date(date),
      value = clim_mean,
      lower = clim_lo,
      upper = clim_hi,
      n = n_years,
      observation_source = NA_character_
    )
  ]
  list(
    focal = focal,
    climatology = months,
    export = data.table::rbindlist(
      list(focal[, !"segment"], climatology_export),
      use.names = TRUE, fill = TRUE
    )
  )
}

mixed_density_metrics <- data.table::fread(
  mixed_density_metrics_file, na.strings = c("", "NA"),
  showProgress = FALSE
)
mixed_density_metrics[, `:=`(
  station = as.character(station),
  date = as.IDate(date),
  year = lubridate::year(as.IDate(date)),
  month = lubridate::month(as.IDate(date))
)]
mixed_si_daily <- mixed_density_metrics[
  is.finite(upper_water_si_kg_m2),
  .(
    date, station = factor(station, levels = c("LTP", "MLTP")),
    year, month, upper_water_si_kg_m2,
    n_casts = as.integer(n_stability_casts),
    observation_source = stability_profile_source
  )
]
si_data <- make_station_metric_data(
  mixed_si_daily,
  "upper_water_si_kg_m2", "Sahoo upper-water SI (1-100 m)"
)
buoyancy_data <- make_station_metric_data(
  daily_metrics,
  "maximum_buoyancy_frequency_s_1",
  "Maximum buoyancy frequency (1-100 m)"
)

ltp_mld_daily <- mixed_density_metrics[
  station == "LTP" &
    (is.finite(mixed_layer_depth_m) |
       is.finite(mixed_layer_depth_lower_bound_m)),
  .(
    date,
    station = factor("LTP", levels = "LTP"),
    year, month,
    mixed_layer_depth_m,
    mixed_layer_depth_lower_bound_m,
    n_casts = as.integer(n_mld_casts),
    mld_censored_below_profile,
    maximum_profile_depth_m,
    observation_source = mld_profile_source
  )
]
mld_data <- make_station_metric_data(
  ltp_mld_daily,
  "mixed_layer_depth_m", "Density-threshold mixed-layer depth", "LTP"
)
mld_data$censored <- ltp_mld_daily[
  date >= focal_start & date <= focal_end &
    mld_censored_below_profile == TRUE &
    is.finite(mixed_layer_depth_lower_bound_m),
  .(
    metric = "Density-threshold mixed-layer depth",
    series = "Right-censored lower bound",
    station,
    date = as.Date(date),
    value = mixed_layer_depth_lower_bound_m,
    lower = NA_real_, upper = NA_real_, n = n_casts,
    observation_source
  )
]
mld_data$export <- data.table::rbindlist(
  list(mld_data$export, mld_data$censored), use.names = TRUE, fill = TRUE
)

add_gap_climatology <- function(metric_data) {
  observed_dates <- metric_data$focal$date
  if (!is.null(metric_data$censored)) {
    observed_dates <- c(observed_dates, metric_data$censored$date)
  }
  observed_months <- unique(lubridate::floor_date(
    as.Date(observed_dates), "month"
  ))
  metric_data$gap_climatology <- metric_data$climatology[
    date >= ctd_gap_start & date <= ctd_gap_end & is.finite(clim_mean) &
      !lubridate::floor_date(as.Date(date), "month") %in% observed_months
  ]
  metric_data
}
si_data <- add_gap_climatology(si_data)
mld_data <- add_gap_climatology(mld_data)

# Match Figure 4's profile convention for the new Figure S8 temperature row:
# the focal monthly mean is compared with the same-calendar-month historical
# mean +/-1 SD at each observed 1 m depth. The focal year is excluded separately
# for each month (2021 for July-December; 2022 for January).
ltp_temperature_profiles <- data.table::copy(
  profiles[Station_ID == "Index" & is.finite(temperature_its90_c)]
)
ltp_temperature_profiles[, `:=`(
  year = lubridate::year(date),
  month = lubridate::month(date),
  target_year = data.table::fifelse(
    lubridate::month(date) == 1L, 2022L, 2021L
  )
)]

temperature_profile_climatology <- ltp_temperature_profiles[
  month %in% temperature_profile_months & year != target_year,
  .(
    clim_mean = mean(temperature_its90_c),
    clim_sd = stats::sd(temperature_its90_c),
    clim_n = .N,
    clim_n_years = data.table::uniqueN(year)
  ),
  by = .(month, depth_m)
][clim_n >= 3L]
temperature_profile_climatology[, `:=`(
  clim_lo = clim_mean - data.table::fcoalesce(clim_sd, 0),
  clim_hi = clim_mean + data.table::fcoalesce(clim_sd, 0)
)]

temperature_profile_observed <- ltp_temperature_profiles[
  (year == 2021L & month %in% 7:12) | (year == 2022L & month == 1L),
  .(
    obs_mean = mean(temperature_its90_c),
    obs_sd = stats::sd(temperature_its90_c),
    obs_n = .N,
    obs_n_casts = data.table::uniqueN(CTD_ID)
  ),
  by = .(month, depth_m)
]

# Plot the monthly mean of the independently calculated per-cast MLD values
# against the monthly temperature profiles. A value below the 150 m display
# window is retained numerically and shown by a downward triangle at 150 m.
temperature_profile_mld <- ltp_mld_daily[
  (year == 2021L & month %in% 7:12) | (year == 2022L & month == 1L),
  .(
    mixed_layer_depth_m = mean_or_na(mixed_layer_depth_m),
    mixed_layer_depth_lower_bound_m = if (
      all(!is.finite(mixed_layer_depth_m)) &&
      any(is.finite(mixed_layer_depth_lower_bound_m))
    ) {
      as.numeric(min(mixed_layer_depth_lower_bound_m, na.rm = TRUE))
    } else {
      NA_real_
    },
    n_dates = .N,
    n_resolved_dates = sum(is.finite(mixed_layer_depth_m)),
    n_censored_dates = sum(mld_censored_below_profile)
  ),
  by = .(month)
]
temperature_profile_mld[, `:=`(
  station = "LTP",
  target_year = data.table::fifelse(month == 1L, 2022L, 2021L),
  plotted_mld_m = data.table::fcoalesce(
    mixed_layer_depth_m, mixed_layer_depth_lower_bound_m
  )
)]
temperature_profile_mld[, `:=`(
  below_profile_window = plotted_mld_m > 150,
  display_depth_m = pmin(plotted_mld_m, 149.2)
)]
data.table::setorder(temperature_profile_mld, target_year, month)

temperature_profile_export <- data.table::rbindlist(
  list(
    temperature_profile_observed[, .(
      series = "July 2021-January 2022 monthly mean",
      station = "LTP",
      month,
      target_year = data.table::fifelse(month == 1L, 2022L, 2021L),
      depth_m,
      value_temperature_c = obs_mean,
      lower_temperature_c = NA_real_,
      upper_temperature_c = NA_real_,
      n_cast_depth_values = obs_n,
      n_years = NA_integer_
    )],
    temperature_profile_climatology[, .(
      series = "Same-month historical climatology",
      station = "LTP",
      month,
      target_year = data.table::fifelse(month == 1L, 2022L, 2021L),
      depth_m,
      value_temperature_c = clim_mean,
      lower_temperature_c = clim_lo,
      upper_temperature_c = clim_hi,
      n_cast_depth_values = clim_n,
      n_years = clim_n_years
    )]
  ),
  use.names = TRUE, fill = TRUE
)
temperature_profile_export[, month_label := factor(
  month.abb[month], levels = month.abb[temperature_profile_months]
)]
data.table::setorder(temperature_profile_export, month_label, series, depth_m)
readr::write_csv(
  as_tibble(temperature_profile_export),
  temperature_profile_plot_file,
  na = ""
)
readr::write_csv(
  as_tibble(temperature_profile_mld),
  temperature_profile_mld_file,
  na = ""
)

readr::write_csv(
  as_tibble(data.table::rbindlist(
    list(si_data$export, buoyancy_data$export, mld_data$export),
    use.names = TRUE, fill = TRUE
  )),
  metric_plot_file_sahoo,
  na = ""
)

# Explain the 2021 MLTP signal against station-specific same-month values from
# every other available year. A year contributes one monthly mean so denser LTP
# sampling does not receive disproportionate weight.
mltp_year_month <- daily_metrics[
  station == "MLTP" & is.finite(upper_water_si_kg_m2),
  .(
    year_month_si_kg_m2 = mean(upper_water_si_kg_m2),
    year_month_temperature_contrast_c = mean(
      temperature_contrast_1_10_minus_90_100m_c
    )
  ),
  by = .(year, month)
]
mltp_climatology_2021 <- mltp_year_month[
  year != 2021L,
  .(
    comparison_years = .N,
    other_year_mean_si_kg_m2 = mean(year_month_si_kg_m2),
    other_year_median_si_kg_m2 = median(year_month_si_kg_m2),
    other_year_sd_si_kg_m2 = stats::sd(year_month_si_kg_m2),
    other_year_q25_si_kg_m2 = quantile(year_month_si_kg_m2, 0.25),
    other_year_q75_si_kg_m2 = quantile(year_month_si_kg_m2, 0.75),
    other_year_mean_temperature_contrast_c = mean(
      year_month_temperature_contrast_c
    ),
    other_year_sd_temperature_contrast_c = stats::sd(
      year_month_temperature_contrast_c
    )
  ),
  by = month
]

audit_2021 <- merge(
  daily_metrics[year == 2021L & station == "MLTP"],
  mltp_climatology_2021,
  by = "month", all.x = TRUE, sort = FALSE
)
audit_2021[, `:=`(
  si_difference_from_other_year_mean_kg_m2 =
    upper_water_si_kg_m2 - other_year_mean_si_kg_m2,
  si_z_score_vs_other_year_month = data.table::fifelse(
    is.finite(other_year_sd_si_kg_m2) & other_year_sd_si_kg_m2 > 0,
    (upper_water_si_kg_m2 - other_year_mean_si_kg_m2) /
      other_year_sd_si_kg_m2,
    NA_real_
  ),
  temperature_contrast_z_score_vs_other_year_month = data.table::fifelse(
    is.finite(other_year_sd_temperature_contrast_c) &
      other_year_sd_temperature_contrast_c > 0,
    (temperature_contrast_1_10_minus_90_100m_c -
       other_year_mean_temperature_contrast_c) /
      other_year_sd_temperature_contrast_c,
    NA_real_
  )
)]
data.table::setorder(audit_2021, date)
readr::write_csv(as_tibble(audit_2021), audit_file_sahoo, na = "")

ltp_2021 <- daily_metrics[year == 2021L & station == "LTP"]
nearest_ltp_rows <- lapply(seq_len(nrow(audit_2021)), function(i) {
  mltp_row <- audit_2021[i]
  if (!nrow(ltp_2021)) return(NULL)
  candidate <- data.table::copy(ltp_2021)
  candidate[, absolute_date_gap_days := abs(as.numeric(date - mltp_row$date))]
  data.table::setorder(candidate, absolute_date_gap_days, date)
  nearest <- candidate[1]
  if (nearest$absolute_date_gap_days > 14) return(NULL)
  data.table::data.table(
    mltp_date = as.Date(mltp_row$date),
    ltp_date = as.Date(nearest$date),
    date_gap_days = as.numeric(nearest$date - mltp_row$date),
    absolute_date_gap_days = nearest$absolute_date_gap_days,
    mltp_upper_water_si_kg_m2 = mltp_row$upper_water_si_kg_m2,
    ltp_upper_water_si_kg_m2 = nearest$upper_water_si_kg_m2,
    mltp_minus_ltp_si_kg_m2 =
      mltp_row$upper_water_si_kg_m2 - nearest$upper_water_si_kg_m2,
    mltp_temperature_contrast_c =
      mltp_row$temperature_contrast_1_10_minus_90_100m_c,
    ltp_temperature_contrast_c =
      nearest$temperature_contrast_1_10_minus_90_100m_c
  )
})
station_pairs_2021 <- data.table::rbindlist(
  nearest_ltp_rows, use.names = TRUE, fill = TRUE
)
readr::write_csv(as_tibble(station_pairs_2021), pair_file_sahoo, na = "")

readr::write_csv(
  tibble::tribble(
    ~item, ~value,
    "Raw source",
    paste(
      "Final assembled high-resolution downcast table created by the January",
      "2026 CTD processing workflow; raw data are not modified."
    ),
    "QC",
    paste(
      "Duplicate casts and flags 4-5 are excluded. Depth, temperature,",
      "conductivity, and pressure must each have QC <=3. SBE19, SBE25,",
      "SBE25+, and RBR are accepted; the documented SBE25err interval is",
      "excluded."
    ),
    "Vertical processing",
    paste(
      "Final approximately 0.2 m downcast observations are arithmetically",
      "averaged in 1 m bins. SI requires every observed bin from 1 through",
      "100 m; gaps are not interpolated and a synthetic 0 m value is not added."
    ),
    "LISST temperature-only gap fill",
    paste(
      "When a station-date metric is absent from the conductivity-qualified",
      "CTD product, LISST temperature profiles are used with Absolute",
      "Salinity fixed to zero. Pressure is estimated from depth only for",
      "conversion to Conservative Temperature; density is evaluated at p=0.",
      "Observed rounded 1 m bins are retained, and missing bins are linearly",
      "interpolated only across native LISST observations no more than 2.5 m",
      "apart. Every selected value is flagged by source in the mixed export."
    ),
    "Conductivity units",
    paste(
      "Archived conductivity is in microS cm-1 and is divided by 1000 before",
      "gsw_SP_from_C, which requires mS cm-1."
    ),
    "TEOS-10 sequence",
    paste(
      "SP = gsw_SP_from_C(C,t,p); SA = gsw_SA_from_SP(SP,p,lon,lat);",
      "CT = gsw_CT_from_t(SA,t,p); in-situ density = gsw_rho(SA,CT,p).",
      "This follows Draft_CTD_Data_Processing_and Storage_20260128.docx."
    ),
    "Metric density",
    paste(
      "SI and buoyancy frequency use gsw_rho(SA,CT,0), a surface-referenced",
      "TEOS-10 density, so hydrostatic compressibility is not counted as",
      "stratification. In-situ TEOS-10 density is retained for validation."
    ),
    "Sahoo upper-water SI",
    paste(
      "SI = sum[(z-zbar) rho(z)] for observed 1 m bins z=1,...,100 m,",
      "zbar=50.5 m. Units are kg m-2 under the published discrete 1 m",
      "convention. Greater positive SI indicates greater stability."
    ),
    "Buoyancy frequency",
    paste(
      "N2=(g/rho) d(rho)/dz for depth positive downward. Reference density",
      "receives a centered 5 m running mean before a centered gradient; the",
      "reported value is sqrt(maximum positive N2) within 1-100 m."
    ),
    "Mixed-layer depth",
    paste(
      "LTP mixed-layer depth is the linearly interpolated shallowest depth",
      "where surface-referenced TEOS-10 density is at least 0.1 kg m-3",
      "greater than the mean of the complete observed 1 m bins from 1 through 5 m. The",
      "threshold search begins below 5 m. Referencing density to p=0 removes",
      "hydrostatic compressibility. Profiles without a crossing are",
      "right-censored below their observed maximum depth."
    ),
    "Temperature profiles",
    paste(
      "Panel c shows LTP measured ITS-90 temperature after the same QC and",
      "arithmetic 1 m binning, from 1-150 m for July 2021-January 2022.",
      "Monthly focal profiles average all accepted cast-depth values."
    ),
    "Climatology",
    paste(
      "Figure ribbons are station-specific calendar-month means +/-1 SD of",
      "year-month means, excluding 2021 and 2022 and requiring >=3 years.",
      "A pale cross remains only for February 2022, when LTP has neither a",
      "conductivity-qualified nor a LISST temperature observation."
    ),
    "Temperature profile climatology",
    paste(
      "Following Figure 4's profile convention, panel c shows the same-month",
      "historical mean +/-1 SD at each 1 m depth and requires at least three",
      "accepted cast-depth values. The focal year is excluded separately:",
      "2021 for July-December and 2022 for January."
    ),
    "2021 audit",
    paste(
      "Each 2021 MLTP observation is compared with MLTP same-month",
      "year-month means from every available year except 2021. Nearest LTP",
      "pairs are retained only when sampled within 14 days."
    ),
    "Station timing",
    paste(
      "LTP is sampled more frequently than MLTP. Station observations are",
      "shown separately and are not interpreted as coincident unless included",
      "in the explicit nearest-date pairing output."
    ),
    "Low-salinity limitation",
    paste(
      "TEOS-10/GSW is a seawater thermodynamic framework. At Lake Tahoe's",
      "very low salinity it is used to follow the project protocol and retain",
      "the measured conductivity contribution, not to infer ionic composition."
    ),
    "GSW package version", as.character(utils::packageVersion("gsw")),
    "CTD protocol",
    "documents/Draft_CTD_Data_Processing_and Storage_20260128.docx",
    "SI source",
    paste(
      "Sahoo et al. 2016. Climate change impacts on lake thermal dynamics",
      "and ecosystem vulnerabilities. Limnology and Oceanography 61:496-507.",
      "doi:10.1002/lno.10228."
    )
  ),
  methods_file_sahoo
)

gap_climatology_colour <- "#91A6B6"

make_station_plot <- function(
    metric_data, y_label, panel_label, accuracy, panel_colour,
    reverse_y = FALSE, show_legend = FALSE, show_shape_legend = FALSE,
    connect_all = FALSE, include_censored_in_line = FALSE) {
  station_name <- as.character(metric_data$climatology$station[[1]])
  metric_colours <- stats::setNames(panel_colour, station_name)
  censored_data <- metric_data$censored
  if (is.null(censored_data)) {
    censored_data <- data.table::data.table(
      date = as.Date(character()), value = numeric(), station = character()
    )
  }
  focal_line_data <- data.table::copy(metric_data$focal)
  if (include_censored_in_line && nrow(censored_data) > 0L) {
    focal_line_data <- data.table::rbindlist(
      list(
        focal_line_data,
        censored_data[, .(
          metric, series, station, date, value, lower, upper, n,
          segment = NA_integer_
        )]
      ),
      use.names = TRUE, fill = TRUE
    )
  }
  data.table::setorder(focal_line_data, station, date)
  if (connect_all) {
    focal_line_data[, segment := 1L, by = station]
  }
  panel_label_y <- if (reverse_y) -Inf else Inf
  y_scale <- if (reverse_y) {
    scale_y_reverse(
      labels = scales::label_number(accuracy = accuracy, big.mark = ","),
      expand = expansion(mult = c(0.08, 0.02))
    )
  } else {
    scale_y_continuous(
      labels = scales::label_number(accuracy = accuracy, big.mark = ","),
      expand = expansion(mult = c(0.02, 0.08))
    )
  }

  p <- ggplot() +
    annotate(
      "rect", xmin = fire_start, xmax = fire_end,
      ymin = -Inf, ymax = Inf, fill = "firebrick", alpha = 0.07
    ) +
    geom_vline(
      xintercept = fire_start, colour = "firebrick",
      linetype = "dashed", linewidth = LO_LW_MID
    ) +
    geom_vline(
      xintercept = c(
        temperature_profile_window_start,
        temperature_profile_window_end
      ),
      colour = "black", linetype = "dashed", linewidth = LO_LW_THIN
    ) +
    geom_ribbon(
      data = metric_data$climatology,
      aes(
        x = date, ymin = clim_lo, ymax = clim_hi,
        fill = station, group = station
      ),
      alpha = 0.12, colour = NA, na.rm = TRUE
    ) +
    geom_line(
      data = metric_data$climatology,
      aes(
        x = date, y = clim_mean, colour = station,
        linetype = "Climatology", group = station
      ),
      linewidth = LO_LW_THICK, alpha = 0.65, na.rm = TRUE
    ) +
    geom_line(
      data = focal_line_data,
      aes(
        x = date, y = value, colour = station,
        linetype = "Observations", group = interaction(station, segment)
      ),
      linewidth = LO_LW_THICK, na.rm = TRUE
    ) +
    geom_point(
      data = metric_data$focal,
      aes(x = date, y = value, colour = station, shape = "Resolved MLD"),
      fill = "white", size = 1.3, stroke = 0.45, na.rm = TRUE
    ) +
    geom_point(
      data = censored_data,
      aes(
        x = date, y = value, colour = station,
        shape = "Right-censored lower bound"
      ),
      inherit.aes = FALSE, fill = "white",
      size = 1.8, stroke = 0.5, na.rm = TRUE
    ) +
    geom_point(
      data = metric_data$gap_climatology,
      aes(x = date, y = clim_mean),
      inherit.aes = FALSE, shape = 4, size = 2.7, stroke = 0.8,
      colour = gap_climatology_colour, alpha = 0.48, na.rm = TRUE
    ) +
    scale_colour_manual(
      values = metric_colours, breaks = station_name, name = NULL,
      guide = "none"
    ) +
    scale_fill_manual(values = metric_colours, guide = "none") +
    scale_shape_manual(
      values = c("Resolved MLD" = 21, "Right-censored lower bound" = 25),
      breaks = c("Resolved MLD", "Right-censored lower bound"),
      name = NULL,
      guide = if (show_shape_legend) {
        guide_legend(order = 1, override.aes = list(colour = panel_colour))
      } else "none"
    ) +
    scale_linetype_manual(
      values = c(
        "Observations" = "solid", "Climatology" = "dashed"
      ),
      breaks = c("Observations", "Climatology"), name = NULL,
      guide = if (show_legend) {
        guide_legend(order = 2, override.aes = list(colour = "black"))
      } else "none"
    ) +
    scale_x_date(
      limits = c(focal_start, focal_end),
      date_breaks = "1 year", date_labels = "%Y",
      expand = expansion(mult = c(0, 0))
    ) +
    y_scale +
    labs(x = NULL, y = y_label) +
    lo_theme(base_size = 9, family = LO_FONT) +
    theme(
      panel.grid.minor = element_blank(),
      legend.position = if (show_legend || show_shape_legend) "bottom" else "none",
      legend.title = element_blank(),
      legend.box = "vertical",
      legend.direction = "horizontal",
      legend.key.width = unit(8, "mm"),
      legend.box.margin = margin(t = 1, b = 2, unit = "mm"),
      plot.margin = margin(2, 2, 2, 2, unit = "mm")
    ) +
    annotate(
      "text", x = focal_start + lubridate::days(12), y = panel_label_y,
      label = panel_label, family = LO_FONT, fontface = "bold",
      size = lo_geom_text_size(9), hjust = 0, vjust = 1.15
    )

  # Identify the temperature-only gap fill while retaining the established
  # resolved-versus-censored marker distinction for mixed-layer depth.
  if ("observation_source" %in% names(metric_data$focal)) {
    p <- p + geom_point(
      data = metric_data$focal[grepl("LISST", observation_source)],
      aes(x = date, y = value), inherit.aes = FALSE,
      shape = 22, colour = panel_colour, fill = "white",
      size = 1.8, stroke = 0.55, na.rm = TRUE
    )
  }
  if (
    "observation_source" %in% names(censored_data) &&
      nrow(censored_data) > 0L
  ) {
    p <- p + geom_point(
      data = censored_data[grepl("LISST", observation_source)],
      aes(x = date, y = value), inherit.aes = FALSE,
      shape = 23, colour = panel_colour, fill = "white",
      size = 2.0, stroke = 0.55, na.rm = TRUE
    )
  }
  p
}

temperature_profile_limits <- range(
  c(
    temperature_profile_observed$obs_mean,
    temperature_profile_climatology$clim_lo,
    temperature_profile_climatology$clim_hi
  ),
  finite = TRUE
)
temperature_profile_limits <- c(
  floor(temperature_profile_limits[[1]]),
  ceiling(temperature_profile_limits[[2]])
)

make_temperature_profile_panel <- function(
    month_number, show_depth_axis = FALSE, show_temperature_ticks = FALSE) {
  observed <- temperature_profile_observed[month == month_number]
  climatology <- temperature_profile_climatology[month == month_number]
  monthly_mld <- temperature_profile_mld[month == month_number]
  month_title_hjust <- data.table::fcase(
    month_number == 7L, 0.35,
    month_number == 8L, 0.65,
    default = 0.5
  )

  p <- ggplot() +
    geom_hline(
      yintercept = c(40, 60), linetype = "dashed",
      colour = "grey55", linewidth = LO_LW_THIN
    ) +
    geom_ribbon(
      data = climatology,
      aes(y = depth_m, xmin = clim_lo, xmax = clim_hi),
      orientation = "y", alpha = 0.22, fill = "#F4A6A1",
      colour = NA, na.rm = TRUE
    ) +
    geom_path(
      data = climatology,
      aes(x = clim_mean, y = depth_m),
      colour = "#D73027", linewidth = LO_LW_THIN,
      linetype = "dashed", alpha = 0.60, na.rm = TRUE
    ) +
    geom_path(
      data = observed,
      aes(x = obs_mean, y = depth_m),
      colour = "#D73027", linewidth = LO_LW_MID, na.rm = TRUE
    ) +
    geom_point(
      data = observed,
      aes(x = obs_mean, y = depth_m),
      colour = "#D73027", fill = "#D73027", shape = 21,
      size = 0.60, stroke = 0.18, na.rm = TRUE
    ) +
    geom_hline(
      data = monthly_mld[below_profile_window == FALSE],
      aes(yintercept = display_depth_m),
      colour = "#222222", linetype = "dotdash",
      linewidth = LO_LW_MID, na.rm = TRUE
    ) +
    geom_point(
      data = monthly_mld[below_profile_window == TRUE],
      aes(x = temperature_profile_limits[[2]] - 0.35, y = display_depth_m),
      inherit.aes = FALSE, shape = 25, size = 1.7, stroke = 0.35,
      colour = "#222222", fill = "white", na.rm = TRUE
    ) +
    scale_x_continuous(
      limits = temperature_profile_limits,
      breaks = c(5, 10, 15, 20),
      labels = scales::label_number(accuracy = 1),
      expand = expansion(mult = c(0.03, 0.03))
    ) +
    scale_y_reverse(
      limits = c(150, 0), breaks = seq(0, 150, by = 30),
      expand = expansion(mult = c(0, 0))
    ) +
    labs(
      title = month.abb[[month_number]],
      x = NULL,
      y = if (show_depth_axis) "Depth (m)" else NULL
    ) +
    theme_classic(base_size = 7, base_family = LO_FONT) +
    theme(
      text = element_text(family = LO_FONT),
      plot.title = element_text(
        face = "bold", size = 6.6, hjust = month_title_hjust,
        margin = margin(b = 0.4, unit = "mm")
      ),
      axis.title = element_text(size = 7),
      axis.text = element_text(size = 6),
      axis.title.x = element_text(margin = margin(t = 0.5, unit = "mm")),
      axis.title.y = element_text(margin = margin(r = 0.5, unit = "mm")),
      panel.grid.major = element_line(colour = "#EBEBEB", linewidth = LO_LW_THIN),
      panel.grid.minor = element_blank(),
      plot.margin = margin(1, 0.5, 1, 0.5, unit = "mm")
    )

  if (!show_depth_axis) {
    p <- p + theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank()
    )
  }
  if (!show_temperature_ticks) {
    p <- p + theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank()
    )
  }
  p
}

temperature_profile_panels <- lapply(
  seq_along(temperature_profile_months),
  function(index) {
    make_temperature_profile_panel(
      temperature_profile_months[[index]],
      show_depth_axis = index == 1L,
      show_temperature_ticks = TRUE
    )
  }
)
temperature_profile_core <-
  patchwork::wrap_plots(temperature_profile_panels, nrow = 1) +
  patchwork::plot_annotation(
    caption = expression("LTP temperature ("*degree*"C)"),
    theme = theme(
      plot.caption = element_text(
        family = LO_FONT, size = 8, hjust = 0.5,
        margin = margin(t = 0.8, unit = "mm")
      )
    )
  )
temperature_profile_row <- patchwork::wrap_elements(
  full = temperature_profile_core
) +
  labs(tag = "c") +
  theme(
    plot.tag = element_text(face = "bold", size = 9, family = LO_FONT),
    plot.tag.position = c(0.005, 0.995)
  )

p_si <- make_station_plot(
  si_data,
  expression("Upper water column stability (kg m"^{-2}*")"),
  "a", 1, "#0072B2"
)
p_mld <- make_station_plot(
  mld_data,
  "LTP mixed-layer depth (m)",
  "b", 1, "#D55E00", reverse_y = TRUE,
  show_legend = FALSE, show_shape_legend = FALSE,
  connect_all = TRUE, include_censored_in_line = TRUE
)
stability_figure <-
  p_si / p_mld / temperature_profile_row +
  patchwork::plot_layout(heights = c(1, 1.12, 0.92))

ggsave(
  schmidt_file, stability_figure,
  width = LO_WIDTH_MAX, height = 15.2, units = "cm",
  dpi = LO_DPI_LINE, device = ragg::agg_png
)
ggsave(
  schmidt_pdf, stability_figure,
  width = LO_WIDTH_MAX, height = 15.2, units = "cm",
  device = cairo_pdf
)

writeLines(
  paste0(
    "Upper-water stability, mixed-layer depth, and temperature profiles. ",
    "(a) LTP upper water column stability, calculated using the simple SI of ",
    "Sahoo et al. (2016) as the sum of (z - zbar)rho(z) over complete ",
    "1 m profiles from 1 to 100 m (zbar = 50.5 m). ",
    "(b) LTP mixed-layer depth, defined as the linearly interpolated shallowest ",
    "depth where surface-referenced density is at least 0.1 kg m-3 greater ",
    "than the mean density of the complete observed 1 m bins from 1 through 5 m; the ",
    "threshold search begins below 5 m. Profiles without a threshold crossing ",
    "are right-censored below the maximum observed ",
    "depth. Circles identify conductivity-based resolved threshold depths; ",
    "downward triangles identify conductivity-based right-censored lower ",
    "bounds at each cast's maximum sampled depth. Open squares identify ",
    "temperature-only LISST observations in panel a, and open diamonds ",
    "identify right-censored LISST MLD lower bounds in panel b. Values at ",
    "150-160 m indicate mixing through the displayed 150 m ",
    "range. The ",
    "continuous orange line joins observed estimates and lower bounds as a ",
    "display aid. ",
    "(c) Monthly LTP temperature profiles ",
    "from July 2021 through January 2022 over 1-150 m. Thin solid red lines and ",
    "points show focal monthly ",
    "means; dashed red lines and pale red ribbons show same-calendar-month ",
    "historical means +/-1 SD at each depth, excluding 2021 for July-December ",
    "and 2022 for January. Black dot-dash lines show monthly mean LTP MLD; downward ",
    "triangles at 150 m indicate an MLD below the displayed depth range. ",
    "Horizontal dashed lines mark 40 and 60 m. All three panels use Index ",
    "(LTP) profiles. Final approximately ",
    "0.2 m downcast observations were ",
    "arithmetically averaged in 1 m bins after excluding duplicate casts, ",
    "flags 4-5, and the documented SBE25err interval. Conductivity was ",
    "converted from microS cm-1 to mS cm-1 before calculating Practical ",
    "Salinity, Absolute Salinity, Conservative Temperature, and density ",
    "with the GSW implementation of TEOS-10, following the January 2026 ",
    "CTD-processing draft. The metrics use density at p = 0 so hydrostatic ",
    "compressibility is not counted as stratification; recomputed in-situ ",
    "density is retained for validation against the archived density. For ",
    "station dates lacking a conductivity-qualified CTD metric, the ",
    "independent LISST temperature profile is used as a flagged gap fill. ",
    "Observed rounded 1 m LISST bins are retained and absent bins are ",
    "linearly interpolated only across native observations no more than ",
    "2.5 m apart. Pressure is estimated from depth, Absolute Salinity is ",
    "fixed to zero, and density is evaluated at p = 0; the LISST branch ",
    "therefore represents thermal density differences only and cannot ",
    "capture solute effects. ",
    "TEOS-10 is a seawater framework and is used for the Stability Index at ",
    "Lake Tahoe's very low ",
    "salinity to follow the project protocol and retain the measured ",
    "conductivity contribution, not to infer ionic composition. Solid lines ",
    "and points in panels a-b are observations; dashed lines and ",
    "ribbons are station-specific other-year calendar-month means +/-1 SD, ",
    "excluding 2021 and 2022. A pale translucent cross at February 2022 ",
    "shows the monthly climatological mean because no LTP observation is ",
    "available; it is not an observation or interpolated time-series value. ",
    "The two black dashed vertical lines in panels ",
    "a-b bracket 1 July 2021 through 31 January 2022, the temperature-profile ",
    "window shown in panel c. Red shading denotes the Caldor Fire window."
  ),
  schmidt_caption_file
)

cat("\n=== Sahoo/TEOS-10 upper-water stability products ===\n")
cat("Complete upper-water casts:", sum(metrics$complete_upper_profile), "\n")
cat(
  "Complete LTP / MLTP casts:",
  sum(metrics$complete_upper_profile & metrics$station == "LTP"), "/",
  sum(metrics$complete_upper_profile & metrics$station == "MLTP"), "\n"
)
cat("2021 MLTP observations:", nrow(audit_2021), "\n")
cat("2021 MLTP-LTP pairs within 14 days:", nrow(station_pairs_2021), "\n")
if (nrow(station_pairs_2021)) {
  cat(
    "Paired MLTP-LTP SI correlation:",
    round(stats::cor(
      station_pairs_2021$mltp_upper_water_si_kg_m2,
      station_pairs_2021$ltp_upper_water_si_kg_m2
    ), 3), "\n"
  )
}
cat(
  "Outputs:\n",
  paste(
    c(
      metrics_file_sahoo, metric_plot_file_sahoo, audit_file_sahoo,
      temperature_profile_plot_file, temperature_profile_mld_file,
      pair_file_sahoo,
      validation_file_sahoo, methods_file_sahoo,
      schmidt_file, schmidt_pdf, schmidt_caption_file
    ),
    collapse = "\n"
  ),
  "\n"
)
