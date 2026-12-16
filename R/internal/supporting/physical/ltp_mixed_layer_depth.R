# =============================================================================
# LTP density-threshold mixed-layer depth.
#
# MLD is the first interpolated depth where surface-referenced TEOS-10 density
# exceeds the mean density of the valid 1 m bins from 1 through 5 m by
# 0.1 kg m^-3. Referencing density to p = 0 removes hydrostatic
# compressibility, which otherwise produces an artificial density increase
# with depth. Raw CTD files are never modified.
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(lubridate)
  library(gsw)
})

DATA_FILE <- file.path(
  "data", "lake_environmental_data", "ctd", "ctd_casts",
  "ctd_data_2005_2025.csv"
)
INFO_FILE <- file.path(
  "data", "lake_environmental_data", "ctd", "ctd_casts",
  "ctd_info_2005_2025.csv"
)
FALLBACK_PROFILE_FILE <- file.path(
  "data", "processed", "ctd",
  "ctd_unesco1983_profiles_1m_2005_2025.csv"
)
FALLBACK_REFERENCE_FILE <- file.path(
  "data", "processed", "ctd",
  "ctd_sahoo_upper100_stability_teos10_2005_2025.csv"
)
FALLBACK_VALIDATION_FILE <- file.path(
  "data", "processed", "ctd",
  "ctd_mld_processed_1m_fallback_validation.csv"
)
OUT_FILE <- file.path(
  "data", "processed", "ctd", "ltp_mixed_layer_depth_density_2005_2025.csv"
)
MLTP_OUT_FILE <- file.path(
  "data", "processed", "ctd", "mltp_mixed_layer_depth_density_2005_2025.csv"
)
CAST_FILE <- file.path(
  "data", "processed", "ctd", "ltp_mixed_layer_depth_density_casts_2005_2025.csv"
)
MLTP_CAST_FILE <- file.path(
  "data", "processed", "ctd", "mltp_mixed_layer_depth_density_casts_2005_2025.csv"
)
METHOD_FILE <- file.path(
  "data", "processed", "ctd", "ltp_mixed_layer_depth_density_methods.csv"
)
MLTP_METHOD_FILE <- file.path(
  "data", "processed", "ctd", "mltp_mixed_layer_depth_density_methods.csv"
)
dir.create(dirname(OUT_FILE), recursive = TRUE, showWarnings = FALSE)

accepted_instruments <- c("SBE19", "SBE25", "SBE25+", "RBR")
delta_density_kg_m3 <- 0.1
minimum_profile_depth_m <- 30
surface_reference_depths_m <- 1:5
known_incomplete_surface_cast <- "CTDSBE25120070627001001"
use_processed_1m_fallback <- tolower(
  Sys.getenv("CALDOR_MLD_USE_PROCESSED_1M_FALLBACK", unset = "0")
) %in% c("1", "true", "yes")
station_parameters <- data.table(
  Station_ID = c("Index", "Mid-lake"),
  station = c("LTP", "MLTP"),
  longitude_deg_east = c(-120.150000, -120.015417),
  latitude_deg_north = c(39.093833, 39.141667),
  maximum_analysis_depth_m = c(160, 500)
)

mean_or_na <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)) mean(x) else NA_real_
}

# Return an interpolated threshold depth. If the threshold is not crossed,
# retain the observed maximum depth as a right-censoring lower bound.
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
    crossing_depth <- z[[1]]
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

if (!use_processed_1m_fallback) {
  message(
    "Reading final assembled LTP and MLTP CTD downcasts for mixed-layer depth..."
  )
  ctd <- fread(
    DATA_FILE,
    select = c(
      "CTD_ID", "Event_ID", "Station_ID", "Cast_Date_Time_Local",
      "Instrument", "Cast_Duplicate", "Cast_Flag", "Depth", "Temperature",
      "Conductivity", "Absolute_Pressure"
    ),
    na.strings = c("", "NA", "NULL"),
    showProgress = FALSE
  )
  ctd_info <- read_csv(
    INFO_FILE, show_col_types = FALSE, progress = FALSE, lazy = FALSE
  ) %>%
    transmute(
      CTD_ID,
      information_duplicate = suppressWarnings(as.integer(Duplicate)),
      information_cast_flag = suppressWarnings(as.integer(Flag)),
      depth_flag = suppressWarnings(as.integer(Depth_Flag)),
      temperature_flag = suppressWarnings(as.integer(Temperature_Flag)),
      conductivity_flag = suppressWarnings(as.integer(Conductivity_Flag)),
      pressure_flag = suppressWarnings(as.integer(Hydrostatic_Pressure_Flag))
    ) %>%
    as.data.table()

  ctd[, date := as.IDate(substr(Cast_Date_Time_Local, 1L, 10L))]
  ctd[, `:=`(
    Cast_Duplicate = as.integer(Cast_Duplicate),
    Cast_Flag = as.integer(Cast_Flag)
  )]
  ctd <- merge(ctd, ctd_info, by = "CTD_ID", all.x = TRUE, sort = FALSE)
  ctd[, `:=`(
    duplicate_use = fcoalesce(Cast_Duplicate, information_duplicate, 0L),
    cast_flag_use = fcoalesce(information_cast_flag, Cast_Flag, 5L)
  )]
  ctd[, valid_row :=
        duplicate_use == 0L & cast_flag_use <= 3L &
        fcoalesce(depth_flag, 5L) <= 3L &
        fcoalesce(temperature_flag, 5L) <= 3L &
        fcoalesce(conductivity_flag, 5L) <= 3L &
        fcoalesce(pressure_flag, 5L) <= 3L &
        Instrument %chin% accepted_instruments &
        Station_ID %chin% station_parameters$Station_ID &
        is.finite(Depth) & Depth >= 0.5 &
        is.finite(Temperature) &
        is.finite(Conductivity) & Conductivity > 0 &
        is.finite(Absolute_Pressure) & Absolute_Pressure >= 0]

  profile_rows <- ctd[valid_row == TRUE]
  profile_rows <- merge(
    profile_rows, station_parameters, by = "Station_ID", all.x = TRUE,
    sort = FALSE
  )
  profile_rows <- profile_rows[Depth <= maximum_analysis_depth_m + 0.5]
  profile_rows[, depth_m := round(Depth)]
  profiles <- profile_rows[
    depth_m >= 1 & depth_m <= maximum_analysis_depth_m,
    .(
      temperature_its90_c = mean(Temperature),
      conductivity_us_cm = mean(Conductivity),
      pressure_dbar = mean(Absolute_Pressure)
    ),
    by = .(
      CTD_ID, Event_ID, Station_ID, station, Instrument, date, depth_m,
      longitude_deg_east, latitude_deg_north
    )
  ]
  profile_input_source <- "final_assembled_raw_downcasts"
  profile_input_file <- DATA_FILE
  canonical_cast_allowlist_file <- NA_character_
  raw_row_pressure_filter_reproduced <- TRUE
  fallback_reference_casts <- NULL
} else {
  message(
    "Using explicit processed unsmoothed 1 m fallback for mixed-layer depth..."
  )
  fallback_reference_casts <- fread(
    FALLBACK_REFERENCE_FILE,
    select = c(
      "CTD_ID", "Event_ID", "Station_ID", "Instrument", "date",
      "complete_upper_profile", "mean_temperature_1_10m_c",
      "mean_density_1_10m_kg_m3", "upper_water_si_kg_m2"
    ),
    showProgress = FALSE
  )[, .(
    CTD_ID,
    ref_Event_ID = Event_ID,
    ref_Station_ID = Station_ID,
    ref_Instrument = Instrument,
    ref_date = as.IDate(date),
    complete_upper_profile,
    canonical_mean_temperature_1_10m_c = mean_temperature_1_10m_c,
    canonical_mean_density_1_10m_kg_m3 = mean_density_1_10m_kg_m3,
    canonical_upper_water_si_kg_m2 = upper_water_si_kg_m2
  )]
  if (
    nrow(fallback_reference_casts) != 675L ||
      anyDuplicated(fallback_reference_casts$CTD_ID) ||
      fallback_reference_casts[ref_Station_ID == "Index", .N] != 461L ||
      fallback_reference_casts[ref_Station_ID == "Mid-lake", .N] != 214L
  ) {
    stop("Fallback allow-list is not the expected 675 canonical CTD casts.")
  }

  fallback_rows <- fread(
    FALLBACK_PROFILE_FILE,
    select = c(
      "CTD_ID", "Event_ID", "Station_ID", "Instrument", "date", "depth_m",
      "temperature_its90_c_unsmoothed",
      "conductivity_us_cm_unsmoothed",
      "archived_absolute_pressure_dbar"
    ),
    showProgress = FALSE
  )
  fallback_rows[, date := as.IDate(date)]
  missing_casts <- setdiff(
    fallback_reference_casts$CTD_ID, unique(fallback_rows$CTD_ID)
  )
  if (length(missing_casts)) {
    stop("Processed 1 m fallback is missing canonical CTD casts: ",
         paste(missing_casts, collapse = ", "))
  }

  fallback_metadata <- unique(fallback_rows[, .(
    CTD_ID, Event_ID, Station_ID, Instrument, date
  )])
  if (any(fallback_metadata[, .N, by = CTD_ID]$N != 1L)) {
    stop("Processed 1 m fallback has non-unique cast metadata.")
  }
  metadata_check <- merge(
    fallback_reference_casts[, .(
      CTD_ID, ref_Event_ID, ref_Station_ID, ref_Instrument, ref_date
    )],
    fallback_metadata,
    by = "CTD_ID", all.x = TRUE, sort = FALSE
  )
  metadata_mismatch <- metadata_check[
    is.na(Event_ID) |
      Event_ID != ref_Event_ID |
      Station_ID != ref_Station_ID |
      Instrument != ref_Instrument |
      date != ref_date
  ]
  if (nrow(metadata_mismatch)) {
    stop("Processed 1 m fallback metadata differs from the canonical cast list.")
  }

  fallback_rows <- fallback_rows[
    CTD_ID %chin% fallback_reference_casts$CTD_ID
  ][, c("Event_ID", "Station_ID", "Instrument", "date") := NULL]
  fallback_rows <- merge(
    fallback_rows,
    fallback_reference_casts[, .(
      CTD_ID,
      Event_ID = ref_Event_ID,
      Station_ID = ref_Station_ID,
      Instrument = ref_Instrument,
      date = ref_date
    )],
    by = "CTD_ID", all.x = TRUE, sort = FALSE
  )
  fallback_rows <- merge(
    fallback_rows, station_parameters, by = "Station_ID", all.x = TRUE,
    sort = FALSE
  )
  profiles <- fallback_rows[
    Instrument %chin% accepted_instruments &
      is.finite(depth_m) & depth_m >= 1 &
      depth_m <= maximum_analysis_depth_m &
      is.finite(temperature_its90_c_unsmoothed) &
      is.finite(conductivity_us_cm_unsmoothed) &
      conductivity_us_cm_unsmoothed > 0 &
      is.finite(archived_absolute_pressure_dbar) &
      archived_absolute_pressure_dbar >= 0,
    .(
      temperature_its90_c = mean(temperature_its90_c_unsmoothed),
      conductivity_us_cm = mean(conductivity_us_cm_unsmoothed),
      pressure_dbar = mean(archived_absolute_pressure_dbar)
    ),
    by = .(
      CTD_ID, Event_ID, Station_ID, station, Instrument, date, depth_m,
      longitude_deg_east, latitude_deg_north
    )
  ]
  profile_input_source <- "processed_unsmoothed_1m_fallback"
  profile_input_file <- FALLBACK_PROFILE_FILE
  canonical_cast_allowlist_file <- FALLBACK_REFERENCE_FILE
  raw_row_pressure_filter_reproduced <- FALSE
}
setorder(profiles, CTD_ID, depth_m)

message("Calculating surface-referenced density and interpolated MLD...")
profiles[, practical_salinity_gsw := gsw_SP_from_C(
  conductivity_us_cm / 1000, temperature_its90_c, pressure_dbar
)]
profiles[, absolute_salinity_g_kg := gsw_SA_from_SP(
  practical_salinity_gsw, pressure_dbar,
  longitude_deg_east, latitude_deg_north
)]
profiles[, conservative_temperature_c := gsw_CT_from_t(
  absolute_salinity_g_kg, temperature_its90_c, pressure_dbar
)]
profiles[, density_reference_p0_teos10_kg_m3 := gsw_rho(
  absolute_salinity_g_kg, conservative_temperature_c, rep(0, .N)
)]

fallback_validation <- NULL
if (use_processed_1m_fallback) {
  fallback_validation <- profiles[
    , {
      in_1_10 <- depth_m %in% 1:10
      in_1_100 <- depth_m %in% 1:100
      complete_1_100 <- all(1:100 %in% depth_m)
      list(
        minimum_depth_m = min(depth_m),
        maximum_depth_m = max(depth_m),
        n_1_10m_bins = sum(in_1_10),
        reconstructed_mean_temperature_1_10m_c =
          mean(temperature_its90_c[in_1_10]),
        reconstructed_mean_density_1_10m_kg_m3 =
          mean(density_reference_p0_teos10_kg_m3[in_1_10]),
        surface_reference_n_bins = sum(surface_reference_depths_m %in% depth_m),
        surface_reference_complete = all(
          surface_reference_depths_m %in% depth_m
        ),
        reconstructed_complete_upper_profile = complete_1_100,
        reconstructed_upper_water_si_kg_m2 = if (complete_1_100) {
          sum(
            (depth_m[in_1_100] - 50.5) *
              density_reference_p0_teos10_kg_m3[in_1_100]
          )
        } else {
          NA_real_
        }
      )
    },
    by = .(CTD_ID, Event_ID, Station_ID, station, Instrument, date)
  ]
  fallback_validation <- merge(
    fallback_validation,
    fallback_reference_casts[, .(
      CTD_ID,
      canonical_complete_upper_profile = complete_upper_profile,
      canonical_mean_temperature_1_10m_c,
      canonical_mean_density_1_10m_kg_m3,
      canonical_upper_water_si_kg_m2
    )],
    by = "CTD_ID", all.x = TRUE, sort = FALSE
  )
  fallback_validation[, `:=`(
    mean_temperature_difference_c =
      reconstructed_mean_temperature_1_10m_c -
        canonical_mean_temperature_1_10m_c,
    mean_density_difference_kg_m3 =
      reconstructed_mean_density_1_10m_kg_m3 -
        canonical_mean_density_1_10m_kg_m3,
    upper_water_si_difference_kg_m2 =
      reconstructed_upper_water_si_kg_m2 -
        canonical_upper_water_si_kg_m2
  )]
  fallback_validation[, `:=`(
    mean_1_10m_validation_pass =
      is.finite(mean_temperature_difference_c) &
        abs(mean_temperature_difference_c) <= 1e-8 &
        is.finite(mean_density_difference_kg_m3) &
        abs(mean_density_difference_kg_m3) <= 1e-8,
    upper100_si_validation_pass =
      !canonical_complete_upper_profile |
        (
          reconstructed_complete_upper_profile &
            is.finite(upper_water_si_difference_kg_m2) &
            abs(upper_water_si_difference_kg_m2) <= 1e-8
        ),
    surface_reference_validation_pass = data.table::fifelse(
      CTD_ID == known_incomplete_surface_cast,
      !surface_reference_complete & surface_reference_n_bins == 4L &
        minimum_depth_m == 2,
      surface_reference_complete & surface_reference_n_bins == 5L
    )
  )]
  fallback_validation[, fallback_validation_status := data.table::fcase(
    CTD_ID == known_incomplete_surface_cast,
    "canonical_surface_reference_incomplete",
    canonical_complete_upper_profile,
    "validated_1_10m_and_upper100_si",
    default = "validated_1_10m"
  )]
  fallback_validation[, unexpected_validation_failure :=
    (
      CTD_ID != known_incomplete_surface_cast &
        !mean_1_10m_validation_pass
    ) |
      !upper100_si_validation_pass |
      !surface_reference_validation_pass]
  write_csv(as_tibble(fallback_validation), FALLBACK_VALIDATION_FILE, na = "")
  if (
    nrow(fallback_validation) != 675L ||
      fallback_validation[station == "LTP", .N] != 461L ||
      fallback_validation[station == "MLTP", .N] != 214L ||
      any(fallback_validation$unexpected_validation_failure)
  ) {
    stop(
      "Processed 1 m fallback failed canonical equivalence validation; see ",
      FALLBACK_VALIDATION_FILE
    )
  }
}

cast_mld <- profiles[
  , {
    result <- threshold_mld(depth_m, density_reference_p0_teos10_kg_m3)
    c(
      result,
      list(
        maximum_profile_depth_m = max(depth_m),
        n_depth_bins = .N
      )
    )
  },
  by = .(CTD_ID, Event_ID, Station_ID, station, Instrument, date)
]
cast_mld[, date := as.Date(date)]
cast_mld[, `:=`(
  ctd_profile_input_source = profile_input_source,
  ctd_profile_input_file = profile_input_file,
  ctd_profile_input_is_fallback = use_processed_1m_fallback,
  canonical_cast_allowlist_file = canonical_cast_allowlist_file,
  raw_row_pressure_filter_reproduced = raw_row_pressure_filter_reproduced,
  mld_unavailable_reason = data.table::fcase(
    incomplete_surface_reference,
    paste(
      "Complete 1-5 m surface density reference unavailable;",
      "mixed-layer depth was not estimated."
    ),
    insufficient_profile_depth,
    paste(
      "Profile does not reach the 30 m minimum;",
      "mixed-layer depth was not estimated."
    ),
    default = NA_character_
  )
)]
if (use_processed_1m_fallback) {
  cast_mld <- merge(
    cast_mld,
    fallback_validation[, .(CTD_ID, fallback_validation_status)],
    by = "CTD_ID", all.x = TRUE, sort = FALSE
  )
} else {
  cast_mld[, fallback_validation_status := "not_applicable_raw_input"]
}
cast_mld[
  CTD_ID == known_incomplete_surface_cast & incomplete_surface_reference,
  mld_unavailable_reason := paste(
    "Canonical conductivity-qualified profile begins at 2 m;",
    "complete 1-5 m surface reference unavailable."
  )
]
setorder(cast_mld, date, CTD_ID)

eligible_cast <-
  !cast_mld$insufficient_profile_depth &
  !cast_mld$incomplete_surface_reference
resolved_cast <- is.finite(cast_mld$mixed_layer_depth_m)
censored_cast <- cast_mld$mld_censored_below_profile
if (
  nrow(cast_mld) != 675L || anyDuplicated(cast_mld$CTD_ID) ||
    any(resolved_cast & cast_mld$mixed_layer_depth_m < 5 - 1e-8) ||
    any(eligible_cast & ((resolved_cast + censored_cast) != 1L)) ||
    any(
      censored_cast &
        abs(
          cast_mld$mixed_layer_depth_lower_bound_m -
            cast_mld$maximum_profile_depth_m
        ) > 1e-8
    )
) {
  stop("Cast-level mixed-layer-depth validation failed.")
}

daily_mld <- cast_mld[
  insufficient_profile_depth == FALSE &
    incomplete_surface_reference == FALSE,
  .(
    mixed_layer_depth_m = mean_or_na(mixed_layer_depth_m),
    mixed_layer_depth_lower_bound_m = if (all(mld_censored_below_profile)) {
      min(mixed_layer_depth_lower_bound_m)
    } else {
      NA_real_
    },
    n_casts = .N,
    n_resolved_casts = sum(is.finite(mixed_layer_depth_m)),
    n_censored_casts = sum(mld_censored_below_profile),
    mld_censored_below_profile = all(mld_censored_below_profile),
    maximum_profile_depth_m = max(maximum_profile_depth_m)
  ),
  by = .(Station_ID, station, date)
]
daily_mld[, `:=`(
  ctd_profile_input_source = profile_input_source,
  ctd_profile_input_file = profile_input_file,
  ctd_profile_input_is_fallback = use_processed_1m_fallback,
  canonical_cast_allowlist_file = canonical_cast_allowlist_file,
  raw_row_pressure_filter_reproduced = raw_row_pressure_filter_reproduced
)]
daily_mld[, date := as.Date(date)]
setorder(daily_mld, station, date)

write_csv(
  as_tibble(daily_mld[station == "LTP"][, c("Station_ID", "station") := NULL]),
  OUT_FILE, na = ""
)
write_csv(
  as_tibble(daily_mld[station == "MLTP"][, c("Station_ID", "station") := NULL]),
  MLTP_OUT_FILE, na = ""
)
write_csv(
  as_tibble(cast_mld[station == "LTP"][, c("Station_ID", "station") := NULL]),
  CAST_FILE, na = ""
)
write_csv(
  as_tibble(cast_mld[station == "MLTP"][, c("Station_ID", "station") := NULL]),
  MLTP_CAST_FILE, na = ""
)

method_source <- if (use_processed_1m_fallback) {
  paste(
    "Explicit opt-in fallback using unsmoothed temperature, conductivity,",
    "and archived pressure in ctd_unesco1983_profiles_1m_2005_2025.csv,",
    "restricted to the 675 canonical casts in",
    "ctd_sahoo_upper100_stability_teos10_2005_2025.csv."
  )
} else {
  paste(
    "Final assembled CTD downcasts in ctd_data_2005_2025.csv and",
    "cast/variable flags in ctd_info_2005_2025.csv."
  )
}
method_qc <- if (use_processed_1m_fallback) {
  paste(
    "The fallback uses the immutable accepted-cast list from the canonical",
    "Sahoo/TEOS-10 product and finite unsmoothed 1 m temperature,",
    "conductivity, and nonnegative pressure. Profiles shallower than 30 m",
    "do not receive an MLD estimate."
  )
} else {
  paste(
    "Duplicate casts, cast/depth/temperature/conductivity/pressure flags",
    "4-5, and the documented SBE25err interval are excluded; profiles",
    "shallower than 30 m do not receive an MLD estimate."
  )
}
method_vertical_processing <- if (use_processed_1m_fallback) {
  paste(
    "Uses the existing unsmoothed arithmetic 1 m bin means from the",
    "canonical processed profile product; no synthetic 0 m value or",
    "additional interpolation is added."
  )
} else {
  paste(
    "Final approximately 0.2 m downcast observations are arithmetically",
    "averaged within observed 1 m bins; no synthetic 0 m value is added."
  )
}
method_input_validation <- if (use_processed_1m_fallback) {
  paste(
    "Before MLD outputs are written, the fallback must reproduce the",
    "canonical 1-10 m TEOS-10 mean temperature and density and, for every",
    "complete profile, the 1-100 m Sahoo stability value within 1e-8. The",
    "per-cast audit is saved in ctd_mld_processed_1m_fallback_validation.csv."
  )
} else {
  "Not applicable; final assembled raw downcasts are read directly."
}

mld_methods <- function(station_name, depth_limit_m) {
  tribble(
    ~item, ~value,
    "Station", station_name,
    "Source", method_source,
    "QC", method_qc,
    "Vertical processing", paste(
      method_vertical_processing, "The station-specific analysis cap is",
      depth_limit_m, "m."
    ),
    "Input validation", method_input_validation,
    "Density", paste(
      "Conductivity is converted from microS cm^-1 to mS cm^-1 before",
      "GSW Practical Salinity, Absolute Salinity, Conservative Temperature,",
      "and density at p = 0 are calculated. Referencing to p = 0 prevents",
      "hydrostatic compressibility from being counted as stratification."
    ),
    "MLD definition", paste(
      "Linearly interpolated shallowest depth where surface-referenced",
      "density is at least 0.1 kg m^-3 greater than the mean density of the",
      "complete valid 1 m bins from 1 through 5 m. The threshold search",
      "begins below the 5 m reference layer."
    ),
    "Surface-reference completeness", paste(
      "All five observed bins at 1, 2, 3, 4, and 5 m are required. A cast",
      "missing any bin is retained in the cast audit but receives no MLD",
      "and is excluded from daily aggregation."
    ),
    "Unresolved MLD", paste(
      "If the 0.1 kg m^-3 threshold is not crossed, MLD is right-censored",
      "below the maximum observed profile depth and no finite estimate is",
      "invented. The observed maximum depth is retained as a lower bound."
    ),
    "Daily aggregation", paste(
      "Arithmetic mean of resolved estimates when more than one accepted",
      "cast occurs on a date; censoring counts are retained explicitly."
    ),
    "Scientific basis", paste(
      "The 0.1 kg m^-3 density-difference criterion is a standard deep-lake",
      "MLD threshold. Tahoe studies cited for S8 define thermocline depth by",
      "maximum temperature or density gradient, which is a distinct metric;",
      "Sahoo et al. (2016) defines upper-water stability and thermocline via",
      "maximum buoyancy frequency but does not define mixed-layer depth."
    )
  )
}
write_csv(mld_methods("Index (LTP)", 160), METHOD_FILE)
write_csv(mld_methods("Mid-lake (MLTP)", 500), MLTP_METHOD_FILE)

message("Saved corrected LTP mixed-layer depth: ", OUT_FILE)
message("Saved cast-level MLD audit: ", CAST_FILE)
message("Saved corrected MLTP mixed-layer depth: ", MLTP_OUT_FILE)
message("Saved MLTP cast-level MLD audit: ", MLTP_CAST_FILE)
if (use_processed_1m_fallback) {
  message("Saved processed-profile fallback validation: ", FALLBACK_VALIDATION_FILE)
}
