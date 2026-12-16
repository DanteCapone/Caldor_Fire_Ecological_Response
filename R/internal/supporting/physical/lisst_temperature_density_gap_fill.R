# =============================================================================
# Temperature-only density metrics from LISST profiles and mixed-source export.
#
# The LISST files recover thermal profiles for events that are absent from the
# conductivity-qualified CTD products. Conductivity-based TEOS-10 estimates
# remain primary. LISST estimates are used only when the corresponding metric
# is unavailable and retain explicit source and method fields in every export.
# Raw LISST and CTD files are never modified.
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(lubridate)
  library(gsw)
})

LISST_DIR <- file.path(
  "data", "lake_environmental_data", "lisst_temperature"
)
LISST_FILES <- c(
  LTP = file.path(LISST_DIR, "LISST_LTP_2022.csv"),
  MLTP = file.path(LISST_DIR, "LISST_MLTP_2022.csv")
)
PROC_DIR <- file.path("data", "processed", "ctd")
PRIMARY_SI_FILE <- file.path(
  PROC_DIR, "ctd_sahoo_upper100_stability_teos10_2005_2025.csv"
)
PRIMARY_MLD_FILES <- c(
  LTP = file.path(PROC_DIR, "ltp_mixed_layer_depth_density_2005_2025.csv"),
  MLTP = file.path(PROC_DIR, "mltp_mixed_layer_depth_density_2005_2025.csv")
)
PROFILE_FILE <- file.path(
  PROC_DIR, "lisst_temperature_only_density_profiles_2022_2023.csv"
)
CAST_METRIC_FILE <- file.path(
  PROC_DIR, "lisst_temperature_only_stability_mld_casts_2022_2023.csv"
)
MIXED_METRIC_FILE <- file.path(
  PROC_DIR, "ctd_mixed_source_stability_mld_2005_2025.csv"
)
VALIDATION_FILE <- file.path(
  PROC_DIR, "lisst_temperature_only_density_validation.csv"
)
METHOD_FILE <- file.path(
  PROC_DIR, "lisst_temperature_only_density_methods.csv"
)

required_inputs <- c(LISST_FILES, PRIMARY_SI_FILE, PRIMARY_MLD_FILES)
missing_inputs <- required_inputs[!file.exists(required_inputs)]
if (length(missing_inputs)) {
  stop(
    "Missing inputs for the LISST temperature-only density gap fill: ",
    paste(missing_inputs, collapse = ", ")
  )
}
dir.create(PROC_DIR, recursive = TRUE, showWarnings = FALSE)

station_parameters <- data.table(
  station = c("LTP", "MLTP"),
  Station_ID = c("Index", "Mid-lake"),
  latitude_deg_north = c(39.093833, 39.141667),
  maximum_analysis_depth_m = c(160, 500)
)
upper_depths_m <- 1:100
upper_centroid_m <- mean(range(upper_depths_m))
delta_density_kg_m3 <- 0.1
minimum_profile_depth_m <- 30
maximum_interpolation_gap_m <- 2.5
surface_reference_depths_m <- 1:5

mean_or_na <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)) mean(x) else NA_real_
}

collapse_text <- function(x) {
  x <- unique(x[!is.na(x) & nzchar(x)])
  if (length(x)) paste(x, collapse = ";") else NA_character_
}

# Match the established threshold calculation: the reference is the mean of
# the valid 1 m bins from 1 through 5 m, and a non-crossing profile is
# right-censored.
threshold_mld <- function(depth_m, density_kg_m3) {
  keep <- is.finite(depth_m) & is.finite(density_kg_m3)
  z <- depth_m[keep]
  rho <- density_kg_m3[keep]
  ord <- order(z)
  z <- z[ord]
  rho <- rho[ord]

  surface_reference_n_bins <- sum(surface_reference_depths_m %in% z)
  complete_surface_reference <-
    surface_reference_n_bins == length(surface_reference_depths_m)
  insufficient_profile_depth <-
    length(z) < 3L || max(z) < minimum_profile_depth_m
  reference_bins <- z %in% surface_reference_depths_m
  if (
    insufficient_profile_depth || !complete_surface_reference
  ) {
    return(list(
      mixed_layer_depth_m = NA_real_,
      mixed_layer_depth_lower_bound_m = NA_real_,
      mld_censored_below_profile = FALSE,
      insufficient_depth = TRUE,
      insufficient_profile_depth = insufficient_profile_depth,
      incomplete_surface_reference = !complete_surface_reference,
      surface_reference_complete = complete_surface_reference,
      surface_reference_n_bins = surface_reference_n_bins,
      surface_reference_density_kg_m3 = NA_real_
    ))
  }

  surface_reference <- mean(rho[reference_bins])
  density_difference <- rho - surface_reference
  crossing_index <- which(
    z > max(surface_reference_depths_m) &
      density_difference >= delta_density_kg_m3
  )[1]
  if (is.na(crossing_index)) {
    return(list(
      mixed_layer_depth_m = NA_real_,
      mixed_layer_depth_lower_bound_m = as.numeric(max(z)),
      mld_censored_below_profile = TRUE,
      insufficient_depth = FALSE,
      insufficient_profile_depth = FALSE,
      incomplete_surface_reference = FALSE,
      surface_reference_complete = TRUE,
      surface_reference_n_bins = surface_reference_n_bins,
      surface_reference_density_kg_m3 = surface_reference
    ))
  }

  if (crossing_index == 1L) {
    crossing_depth <- as.numeric(z[[1]])
  } else {
    z0 <- z[[crossing_index - 1L]]
    z1 <- z[[crossing_index]]
    d0 <- density_difference[[crossing_index - 1L]]
    d1 <- density_difference[[crossing_index]]
    crossing_depth <- if (is.finite(d1 - d0) && d1 != d0) {
      z0 + (delta_density_kg_m3 - d0) * (z1 - z0) / (d1 - d0)
    } else {
      z1
    }
    crossing_depth <- max(max(surface_reference_depths_m), crossing_depth)
  }

  list(
    mixed_layer_depth_m = crossing_depth,
    mixed_layer_depth_lower_bound_m = NA_real_,
    mld_censored_below_profile = FALSE,
    insufficient_depth = FALSE,
    insufficient_profile_depth = FALSE,
    incomplete_surface_reference = FALSE,
    surface_reference_complete = TRUE,
    surface_reference_n_bins = surface_reference_n_bins,
    surface_reference_density_kg_m3 = surface_reference
  )
}

read_lisst <- function(path, station_name) {
  fread(path, na.strings = c("", "NA", "NULL"), showProgress = FALSE)[
    , .(
      station = station_name,
      Event_ID = as.character(Project),
      date = as.IDate(Datetime),
      raw_depth_m = as.numeric(Depth),
      temperature_c = as.numeric(Temp),
      source_file = basename(path)
    )
  ][
    is.finite(raw_depth_m) & raw_depth_m >= 0 &
      is.finite(temperature_c)
  ]
}

lisst_raw <- rbindlist(
  lapply(names(LISST_FILES), function(station_name) {
    read_lisst(LISST_FILES[[station_name]], station_name)
  }),
  use.names = TRUE
)
lisst_raw <- merge(
  lisst_raw, station_parameters, by = "station", all.x = TRUE,
  sort = FALSE
)
lisst_raw <- lisst_raw[
  raw_depth_m <= maximum_analysis_depth_m + 0.5
]
setorder(lisst_raw, station, Event_ID, raw_depth_m)

# LISST profiles are sampled on an irregular vertical grid near 1 m spacing.
# Preserve observed rounded-bin means and fill only absent 1 m bins by linear
# interpolation when the bracketing raw observations are no more than 2.5 m
# apart. This source-specific resampling is kept separate from the final CTD
# workflow, where observed-bin gaps remain uninterpolated.
build_one_metre_profile <- function(
    cast_rows, maximum_analysis_depth_m, latitude_deg_north) {
  raw <- cast_rows[
    , .(temperature_c = mean(temperature_c)),
    by = raw_depth_m
  ][order(raw_depth_m)]
  maximum_grid_depth_m <- min(
    floor(max(raw$raw_depth_m)),
    maximum_analysis_depth_m
  )
  grid <- data.table(depth_m = seq.int(1L, maximum_grid_depth_m))

  observed_bins <- data.table::copy(cast_rows)
  observed_bins[, depth_m := round(raw_depth_m)]
  observed_bins <- observed_bins[
    depth_m >= 1L & depth_m <= maximum_grid_depth_m,
    .(temperature_observed_bin_c = mean(temperature_c)),
    by = depth_m
  ]
  grid <- merge(grid, observed_bins, by = "depth_m", all.x = TRUE)

  raw_depth <- raw$raw_depth_m
  raw_temperature <- raw$temperature_c
  interpolated_temperature <- stats::approx(
    x = raw_depth, y = raw_temperature, xout = grid$depth_m,
    method = "linear", rule = 1, ties = mean
  )$y
  lower_index <- findInterval(grid$depth_m, raw_depth)
  upper_index <- lower_index + 1L
  exact_index <- match(grid$depth_m, raw_depth)
  bracketing_gap_m <- rep(NA_real_, nrow(grid))
  exact <- !is.na(exact_index)
  bracketing_gap_m[exact] <- 0
  bracketed <- !exact & lower_index >= 1L & upper_index <= length(raw_depth)
  bracketing_gap_m[bracketed] <-
    raw_depth[upper_index[bracketed]] - raw_depth[lower_index[bracketed]]

  grid[, `:=`(
    temperature_interpolated_c = interpolated_temperature,
    interpolation_bracketing_gap_m = bracketing_gap_m,
    temperature_was_interpolated =
      !is.finite(temperature_observed_bin_c) &
      is.finite(interpolated_temperature) &
      bracketing_gap_m <= maximum_interpolation_gap_m
  )]
  grid[, temperature_c := data.table::fcoalesce(
    temperature_observed_bin_c,
    data.table::fifelse(
      temperature_was_interpolated, temperature_interpolated_c, NA_real_
    )
  )]
  grid[, c(
    "temperature_observed_bin_c", "temperature_interpolated_c"
  ) := NULL]

  grid[, pressure_from_depth_dbar := gsw::gsw_p_from_z(
    -depth_m, latitude_deg_north
  )]
  grid[, conservative_temperature_freshwater_c := gsw::gsw_CT_from_t(
    rep(0, .N), temperature_c, pressure_from_depth_dbar
  )]
  grid[, density_temperature_only_p0_teos10_kg_m3 := gsw::gsw_rho(
    rep(0, .N), conservative_temperature_freshwater_c, rep(0, .N)
  )]
  grid
}

message("Calculating temperature-only reference density for LISST profiles...")
lisst_profiles <- lisst_raw[
  , build_one_metre_profile(
    .SD, maximum_analysis_depth_m[[1]], latitude_deg_north[[1]]
  ),
  by = .(
    station, Station_ID, Event_ID, date, source_file,
    latitude_deg_north, maximum_analysis_depth_m
  )
]
lisst_profiles[, `:=`(
  profile_source = "LISST temperature profile",
  density_source = "temperature-only TEOS-10; SA=0; pressure estimated from depth"
)]
setorder(lisst_profiles, station, date, Event_ID, depth_m)

lisst_cast_metrics <- lisst_profiles[
  , {
    upper <- depth_m %in% upper_depths_m
    complete_upper_profile <-
      uniqueN(depth_m[upper & is.finite(
        density_temperature_only_p0_teos10_kg_m3
      )]) == length(upper_depths_m) &&
      all(upper_depths_m %in% depth_m[
        upper & is.finite(density_temperature_only_p0_teos10_kg_m3)
      ])
    upper_water_si_kg_m2 <- if (complete_upper_profile) {
      sum(
        (depth_m[upper] - upper_centroid_m) *
          density_temperature_only_p0_teos10_kg_m3[upper]
      )
    } else {
      NA_real_
    }
    mld <- threshold_mld(
      depth_m, density_temperature_only_p0_teos10_kg_m3
    )
    c(
      list(
        n_1m_bins = .N,
        n_interpolated_1m_bins = sum(temperature_was_interpolated),
        n_interpolated_upper_1m_bins = sum(
          temperature_was_interpolated & upper
        ),
        n_interpolated_reference_1m_bins = sum(
          temperature_was_interpolated &
            depth_m %in% surface_reference_depths_m
        ),
        maximum_interpolation_bracketing_gap_m = {
          gaps <- interpolation_bracketing_gap_m[
            temperature_was_interpolated &
              is.finite(interpolation_bracketing_gap_m)
          ]
          if (length(gaps)) max(gaps) else 0
        },
        complete_upper_profile = complete_upper_profile,
        upper_water_si_kg_m2 = upper_water_si_kg_m2
      ),
      mld,
      list(maximum_profile_depth_m = as.numeric(max(depth_m)))
    )
  },
  by = .(
    station, Station_ID, Event_ID, date, source_file,
    profile_source, density_source
  )
]
lisst_cast_metrics[
  !is.finite(maximum_interpolation_bracketing_gap_m),
  maximum_interpolation_bracketing_gap_m := 0
]
setorder(lisst_cast_metrics, station, date, Event_ID)

primary_si <- fread(
  PRIMARY_SI_FILE, na.strings = c("", "NA"), showProgress = FALSE
)
primary_si[, `:=`(
  station = as.character(station),
  date = as.IDate(date)
)]
primary_si_daily <- primary_si[
  complete_upper_profile == TRUE & is.finite(upper_water_si_kg_m2),
  .(
    upper_water_si_kg_m2 = mean(upper_water_si_kg_m2),
    upper_water_si_temperature_only_kg_m2 = mean(
      upper_water_si_temperature_only_kg_m2
    ),
    n_stability_casts = .N,
    stability_event_ids = collapse_text(Event_ID),
    stability_profile_source = "final assembled CTD downcast",
    stability_density_source =
      "conductivity-based surface-referenced TEOS-10"
  ),
  by = .(station, date)
]
lisst_si_daily <- lisst_cast_metrics[
  complete_upper_profile == TRUE & is.finite(upper_water_si_kg_m2),
  .(
    upper_water_si_kg_m2 = mean(upper_water_si_kg_m2),
    upper_water_si_temperature_only_kg_m2 = mean(upper_water_si_kg_m2),
    n_stability_casts = .N,
    stability_event_ids = collapse_text(Event_ID),
    stability_profile_source = "LISST temperature profile",
    stability_density_source =
      "temperature-only TEOS-10; SA=0; pressure estimated from depth"
  ),
  by = .(station, date)
]
combined_si <- rbindlist(
  list(
    primary_si_daily[, source_priority := 1L],
    lisst_si_daily[, source_priority := 2L]
  ),
  use.names = TRUE
)
setorder(combined_si, station, date, source_priority)
combined_si <- combined_si[, .SD[1L], by = .(station, date)]
combined_si[, source_priority := NULL]

read_primary_mld <- function(path, station_name) {
  fread(path, na.strings = c("", "NA"), showProgress = FALSE)[
    , `:=`(
      station = station_name,
      date = as.IDate(date),
      mld_event_ids = NA_character_,
      mld_profile_source = "final assembled CTD downcast",
      mld_density_source =
        "conductivity-based surface-referenced TEOS-10"
    )
  ]
}
primary_mld <- rbindlist(
  lapply(names(PRIMARY_MLD_FILES), function(station_name) {
    read_primary_mld(PRIMARY_MLD_FILES[[station_name]], station_name)
  }),
  use.names = TRUE, fill = TRUE
)[
  is.finite(mixed_layer_depth_m) |
    is.finite(mixed_layer_depth_lower_bound_m)
]
setnames(primary_mld, "n_casts", "n_mld_casts")

lisst_mld <- lisst_cast_metrics[
  insufficient_depth == FALSE &
    (is.finite(mixed_layer_depth_m) |
       is.finite(mixed_layer_depth_lower_bound_m)),
  .(
    mixed_layer_depth_m = mean_or_na(mixed_layer_depth_m),
    mixed_layer_depth_lower_bound_m = if (
      all(mld_censored_below_profile)
    ) {
      min(mixed_layer_depth_lower_bound_m)
    } else {
      NA_real_
    },
    n_mld_casts = .N,
    n_resolved_casts = sum(is.finite(mixed_layer_depth_m)),
    n_censored_casts = sum(mld_censored_below_profile),
    mld_censored_below_profile = all(mld_censored_below_profile),
    maximum_profile_depth_m = max(maximum_profile_depth_m),
    mld_event_ids = collapse_text(Event_ID),
    mld_profile_source = "LISST temperature profile",
    mld_density_source =
      "temperature-only TEOS-10; SA=0; pressure estimated from depth"
  ),
  by = .(station, date)
]
combined_mld <- rbindlist(
  list(
    primary_mld[, source_priority := 1L],
    lisst_mld[, source_priority := 2L]
  ),
  use.names = TRUE, fill = TRUE
)
setorder(combined_mld, station, date, source_priority)
combined_mld <- combined_mld[, .SD[1L], by = .(station, date)]
combined_mld[, source_priority := NULL]

mixed_metrics <- merge(
  combined_si, combined_mld,
  by = c("station", "date"), all = TRUE, sort = FALSE
)
mixed_metrics[, `:=`(
  date = as.Date(date),
  year = lubridate::year(date),
  month = lubridate::month(date)
)]
setcolorder(
  mixed_metrics,
  c(
    "station", "date", "year", "month",
    setdiff(
      names(mixed_metrics), c("station", "date", "year", "month")
    )
  )
)
setorder(mixed_metrics, station, date)

# Overlap events quantify how the independent LISST thermal record compares
# with both the temperature-only and conductivity-based CTD calculations.
validation_si <- merge(
  lisst_cast_metrics[
    , .(
      station, Event_ID, date,
      lisst_temperature_only_si_kg_m2 = upper_water_si_kg_m2,
      lisst_complete_upper_profile = complete_upper_profile,
      lisst_interpolated_upper_bins = n_interpolated_upper_1m_bins
    )
  ],
  primary_si[
    , .(
      station, Event_ID, date,
      ctd_conductivity_si_kg_m2 = upper_water_si_kg_m2,
      ctd_temperature_only_si_kg_m2 =
        upper_water_si_temperature_only_kg_m2,
      ctd_complete_upper_profile = complete_upper_profile
    )
  ],
  by = c("station", "Event_ID", "date"), all.x = TRUE,
  sort = FALSE
)
validation_si[, `:=`(
  lisst_minus_ctd_temperature_only_si_kg_m2 =
    lisst_temperature_only_si_kg_m2 - ctd_temperature_only_si_kg_m2,
  lisst_minus_ctd_conductivity_si_kg_m2 =
    lisst_temperature_only_si_kg_m2 - ctd_conductivity_si_kg_m2
)]
setorder(validation_si, station, date, Event_ID)

validation_mld <- merge(
  lisst_cast_metrics[
    , .(
      station, Event_ID, date,
      lisst_mixed_layer_depth_m = mixed_layer_depth_m,
      lisst_mixed_layer_depth_lower_bound_m =
        mixed_layer_depth_lower_bound_m,
      lisst_mld_censored_below_profile = mld_censored_below_profile
    )
  ],
  primary_mld[
    , .(
      station, date,
      ctd_mixed_layer_depth_m = mixed_layer_depth_m,
      ctd_mixed_layer_depth_lower_bound_m =
        mixed_layer_depth_lower_bound_m,
      ctd_mld_censored_below_profile = mld_censored_below_profile
    )
  ],
  by = c("station", "date"), all.x = TRUE, sort = FALSE
)
validation_mld[, `:=`(
  lisst_minus_ctd_mixed_layer_depth_m =
    lisst_mixed_layer_depth_m - ctd_mixed_layer_depth_m,
  mld_censoring_status_agrees = data.table::fifelse(
    !is.na(ctd_mld_censored_below_profile),
    lisst_mld_censored_below_profile == ctd_mld_censored_below_profile,
    NA
  )
)]
validation <- merge(
  validation_si, validation_mld,
  by = c("station", "Event_ID", "date"), all = TRUE, sort = FALSE
)
setorder(validation, station, date, Event_ID)

write_csv(as_tibble(lisst_profiles), PROFILE_FILE, na = "")
write_csv(as_tibble(lisst_cast_metrics), CAST_METRIC_FILE, na = "")
write_csv(as_tibble(mixed_metrics), MIXED_METRIC_FILE, na = "")
write_csv(as_tibble(validation), VALIDATION_FILE, na = "")
write_csv(
  tribble(
    ~item, ~value,
    "Raw sources",
    paste(
      "LISST_LTP_2022.csv and LISST_MLTP_2022.csv; raw files are not",
      "modified. Source files contain station, event ID, date, depth, and",
      "temperature but no conductivity, pressure, or QC flags. The Temp",
      "column is interpreted as degrees C for calculation; its formal",
      "temperature-scale metadata are UNKNOWN in the supplied CSV files."
    ),
    "Source priority",
    paste(
      "Conductivity-qualified final CTD estimates remain primary. A LISST",
      "estimate is selected only when that station-date metric is absent."
    ),
    "Vertical processing",
    paste(
      "Arithmetic means are retained for observed rounded 1 m bins. Missing",
      "1 m bins are linearly interpolated only when bracketing native LISST",
      "observations are no more than", maximum_interpolation_gap_m,
      "m apart; this rule is specific to the irregular LISST grid."
    ),
    "Temperature-only density",
    paste(
      "Hydrostatic pressure is estimated from depth and station latitude",
      "with gsw_p_from_z. Conservative Temperature is calculated with",
      "Absolute Salinity fixed to zero, followed by gsw_rho(SA=0, CT, p=0).",
      "Thus only temperature contributes to vertical density differences,",
      "and hydrostatic compressibility is not counted as stratification."
    ),
    "Upper-water stability",
    paste(
      "Sahoo SI = sum[(z-50.5 m)rho(z)] over complete 1 m depths 1-100 m.",
      "All 100 density values must pass the stated LISST interpolation rule."
    ),
    "Mixed-layer depth",
    paste(
      "The first linearly interpolated depth where density is 0.1 kg m^-3",
      "above the mean density of the complete valid 1 m bins from 1 through",
      "5 m. The threshold search begins below 5 m. Profiles must reach 30 m;",
      "non-crossing casts are right-censored at maximum depth. Existing",
      "LISST interpolation flags identify any reference-layer bins filled",
      "under the <=2.5 m bracketing-gap rule."
    ),
    "Interpretation",
    paste(
      "The LISST branch is a temperature-only gap fill. It cannot represent",
      "solute-driven density variation and is not silently interchangeable",
      "with the conductivity-based CTD pathway."
    ),
    "GSW package version", as.character(packageVersion("gsw"))
  ),
  METHOD_FILE
)

cat("\n=== LISST temperature-only density gap fill ===\n")
cat("LISST casts:", nrow(lisst_cast_metrics), "\n")
cat(
  "Complete 1-100 m LISST casts:",
  sum(lisst_cast_metrics$complete_upper_profile), "\n"
)
cat(
  "Selected LISST SI gap-fill dates:",
  sum(grepl("LISST", mixed_metrics$stability_profile_source), na.rm = TRUE),
  "\n"
)
cat(
  "Selected LISST MLD gap-fill dates:",
  sum(grepl("LISST", mixed_metrics$mld_profile_source), na.rm = TRUE),
  "\n"
)
cat("Outputs:\n", paste(
  c(PROFILE_FILE, CAST_METRIC_FILE, MIXED_METRIC_FILE, VALIDATION_FILE,
    METHOD_FILE),
  collapse = "\n"
), "\n")
