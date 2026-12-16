# =============================================================================
# Conductivity-based Lake Tahoe density, Schmidt stability, and buoyancy
# frequency using the historical UNESCO 1983 method requested for Figure S8.
#
# This module is called by ctd_profiles_stability.R after project paths,
# figure aesthetics, and the final S8 output paths have been established.
# =============================================================================

source(file.path(proj_root, "R", "shared", "ctd_unesco1983_helpers.R"))
validate_unesco1983_helpers()

ctd_long_file <- file.path(
  proj_root, "data", "lake_environmental_data", "ctd", "ctd_casts",
  "ctd_data_2005_2025.csv"
)
ctd_info_file <- file.path(
  proj_root, "data", "lake_environmental_data", "ctd", "ctd_casts",
  "ctd_info_2005_2025.csv"
)
hypsography_file <- file.path(
  proj_root, "data", "processed", "ctd", "lake_tahoe_hypsography_usgs.csv"
)

profile_inventory_file <- file.path(
  proc_dir, "ctd_conductivity_profile_inventory_2005_2025.csv"
)
profile_availability_summary_file <- file.path(
  proc_dir, "ctd_conductivity_profile_availability_2005_2025.csv"
)
derived_profiles_file <- file.path(
  proc_dir, "ctd_unesco1983_profiles_1m_2005_2025.csv"
)
metrics_file <- file.path(
  proc_dir, "ctd_stability_metrics_unesco1983_2005_2025.csv"
)
metric_plot_file <- file.path(
  proc_dir, "ctd_schmidt_buoyancy_unesco1983_2019_2023_plot_data.csv"
)
methods_file <- file.path(proc_dir, "ctd_unesco1983_methods.csv")
validation_file <- file.path(
  proc_dir, "ctd_unesco1983_validation_summary.csv"
)

required_conductivity_inputs <- c(
  ctd_long_file, ctd_info_file, hypsography_file
)
missing_conductivity_inputs <- required_conductivity_inputs[
  !file.exists(required_conductivity_inputs)
]
if (length(missing_conductivity_inputs)) {
  stop(
    "Missing conductivity-based stability inputs: ",
    paste(missing_conductivity_inputs, collapse = ", ")
  )
}

accepted_instruments <- c("SBE19", "SBE25", "SBE25+", "RBR")
excluded_instrument <- "SBE25err"
minimum_schmidt_depth_m <- 400
minimum_schmidt_bins <- 50L
maximum_buoyancy_search_depth_m <- 100
minimum_buoyancy_depth_m <- 100
minimum_buoyancy_bins_0_100m <- 80L
maximum_near_surface_depth_m <- 5
profile_bin_m <- 1
profile_median_window_bins <- 5L
density_mean_window_bins <- 5L
gravity_m_s2 <- 9.81
focal_start <- as.Date("2019-01-01")
focal_end <- as.Date("2023-12-31")
climatology_excluded_years <- c(2021L, 2022L)
minimum_climatology_years <- 3L

mean_or_na <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)) mean(x) else NA_real_
}

instrument_family <- function(instrument) {
  dplyr::case_when(
    instrument %in% c("SBE19", "SBE25", "SBE25+") ~ "Sea-Bird",
    instrument == excluded_instrument ~ "Sea-Bird documented error period",
    instrument == "RBR" ~ "RBR",
    TRUE ~ "Other or unknown"
  )
}

message("Reading assembled 2005-2025 CTD conductivity record...")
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
ctd[, valid_cast :=
      duplicate_use == 0L & cast_flag_use <= 3L &
      data.table::fcoalesce(depth_flag, 5L) <= 3L]
ctd[, valid_conductivity_row :=
      valid_cast &
      data.table::fcoalesce(temperature_flag, 5L) <= 3L &
      data.table::fcoalesce(conductivity_flag, 5L) <= 3L &
      is.finite(Depth) & Depth >= 0 &
      is.finite(Temperature) &
      is.finite(Conductivity) & Conductivity > 0]

cast_inventory <- ctd[
  , .(
    date = min(date, na.rm = TRUE),
    Station_ID = data.table::first(Station_ID),
    Instrument = data.table::first(Instrument),
    instrument_family = instrument_family(data.table::first(Instrument)),
    cast_flag = data.table::first(cast_flag_use),
    depth_flag = data.table::first(depth_flag),
    temperature_flag = data.table::first(temperature_flag),
    conductivity_flag = data.table::first(conductivity_flag),
    metadata_note = data.table::first(metadata_note),
    raw_rows = .N,
    valid_conductivity_rows = sum(valid_conductivity_row, na.rm = TRUE),
    minimum_valid_depth_m = if (any(valid_conductivity_row)) {
      min(Depth[valid_conductivity_row], na.rm = TRUE)
    } else NA_real_,
    maximum_valid_depth_m = if (any(valid_conductivity_row)) {
      max(Depth[valid_conductivity_row], na.rm = TRUE)
    } else NA_real_,
    valid_1m_depth_bins = if (any(valid_conductivity_row)) {
      data.table::uniqueN(round(Depth[valid_conductivity_row]))
    } else 0L,
    valid_1m_depth_bins_0_100m = if (any(valid_conductivity_row)) {
      data.table::uniqueN(
        round(Depth[valid_conductivity_row])[
          round(Depth[valid_conductivity_row]) >= 0 &
            round(Depth[valid_conductivity_row]) <= 100
        ]
      )
    } else 0L
  ),
  by = .(CTD_ID, Event_ID)
]
cast_inventory[, `:=`(
  year = lubridate::year(as.Date(date)),
  accepted_instrument = Instrument %chin% accepted_instruments,
  documented_error_period = Instrument == excluded_instrument,
  qc_usable_conductivity =
    Instrument %chin% accepted_instruments & valid_conductivity_rows > 0L,
  usable_for_buoyancy =
    Instrument %chin% accepted_instruments &
    Station_ID %chin% c("Index", "Mid-lake") &
    is.finite(minimum_valid_depth_m) &
    minimum_valid_depth_m <= maximum_near_surface_depth_m &
    is.finite(maximum_valid_depth_m) &
    round(maximum_valid_depth_m) >= minimum_buoyancy_depth_m &
    valid_1m_depth_bins_0_100m >= minimum_buoyancy_bins_0_100m,
  usable_for_schmidt =
    Instrument %chin% accepted_instruments & Station_ID == "Mid-lake" &
    is.finite(minimum_valid_depth_m) &
    minimum_valid_depth_m <= maximum_near_surface_depth_m &
    is.finite(maximum_valid_depth_m) &
    maximum_valid_depth_m >= minimum_schmidt_depth_m &
    valid_1m_depth_bins >= minimum_schmidt_bins
)]
cast_inventory[, exclusion_reason := dplyr::case_when(
  documented_error_period ~
    "Excluded: metadata identify SBE25err up/downcast conductivity mismatch",
  !accepted_instrument ~ "Excluded: instrument is not an accepted CTD source",
  valid_conductivity_rows == 0L ~
    "Excluded: no rows pass cast, depth, temperature, and conductivity QC",
  TRUE ~ "Conductivity profile retained"
)]
data.table::setorder(cast_inventory, date, Station_ID, CTD_ID)
readr::write_csv(as_tibble(cast_inventory), profile_inventory_file, na = "")

profile_availability_summary <- cast_inventory[
  , .(
    total_casts = .N,
    qc_usable_conductivity_casts = sum(qc_usable_conductivity),
    casts_with_100m_bin = sum(
      qc_usable_conductivity & round(maximum_valid_depth_m) >= 100,
      na.rm = TRUE
    ),
    casts_reaching_150m = sum(
      qc_usable_conductivity & maximum_valid_depth_m >= 150,
      na.rm = TRUE
    ),
    casts_reaching_400m = sum(
      qc_usable_conductivity & maximum_valid_depth_m >= 400,
      na.rm = TRUE
    ),
    buoyancy_eligible_casts = sum(usable_for_buoyancy),
    schmidt_eligible_casts = sum(usable_for_schmidt)
  ),
  by = .(year, Station_ID, instrument_family)
][order(year, Station_ID, instrument_family)]
readr::write_csv(
  as_tibble(profile_availability_summary),
  profile_availability_summary_file,
  na = ""
)

message("Binning accepted conductivity profiles to 1 m...")
profile_rows <- ctd[
  valid_conductivity_row & Instrument %chin% accepted_instruments
]
profile_rows[, depth_m := round(Depth / profile_bin_m) * profile_bin_m]
profiles <- profile_rows[
  , .(
    temperature_its90_c_unsmoothed = mean(Temperature),
    conductivity_us_cm_unsmoothed = mean(Conductivity),
    archived_practical_salinity = mean_or_na(Practical_Salinity),
    archived_density_kg_m3 = mean_or_na(Density),
    archived_absolute_pressure_dbar = mean_or_na(Absolute_Pressure),
    raw_rows = .N,
    cast_flag = data.table::first(cast_flag_use),
    depth_flag = data.table::first(depth_flag),
    temperature_flag = data.table::first(temperature_flag),
    conductivity_flag = data.table::first(conductivity_flag)
  ),
  by = .(
    CTD_ID, Event_ID, Station_ID, Instrument, date, depth_m
  )
]
data.table::setorder(profiles, CTD_ID, depth_m)
profiles[, `:=`(
  temperature_its90_c = centered_running_statistic(
    temperature_its90_c_unsmoothed,
    window = profile_median_window_bins,
    statistic = "median"
  ),
  conductivity_us_cm = centered_running_statistic(
    conductivity_us_cm_unsmoothed,
    window = profile_median_window_bins,
    statistic = "median"
  )
), by = CTD_ID]
profiles[, `:=`(
  instrument_family = instrument_family(Instrument),
  pressure_altitude_corrected_dbar = tahoe_altitude_pressure_dbar(depth_m)
)]
profiles[, practical_salinity_pss78 := practical_salinity_unesco1983(
  conductivity_us_cm,
  temperature_its90_c,
  pressure_altitude_corrected_dbar
)]
profiles[, density_method_range :=
      temperature_its90_c >= 0 & temperature_its90_c <= 30 &
      practical_salinity_pss78 >= 0 & practical_salinity_pss78 <= 0.6 &
      pressure_altitude_corrected_dbar >= 0 &
      pressure_altitude_corrected_dbar <= 1800]
profiles[, `:=`(
  density_insitu_eos80_kg_m3 = density_eos80_unesco1983(
    practical_salinity_pss78, temperature_its90_c,
    pressure_altitude_corrected_dbar
  ),
  density_reference_p0_eos80_kg_m3 = density_eos80_unesco1983(
    practical_salinity_pss78, temperature_its90_c, 0
  ),
  density_temperature_only_p0_eos80_kg_m3 = density_eos80_unesco1983(
    0, temperature_its90_c, 0
  )
)]
profiles[density_method_range == FALSE, `:=`(
  density_insitu_eos80_kg_m3 = NA_real_,
  density_reference_p0_eos80_kg_m3 = NA_real_,
  density_temperature_only_p0_eos80_kg_m3 = NA_real_
)]
data.table::setorder(profiles, date, Station_ID, CTD_ID, depth_m)
readr::write_csv(as_tibble(profiles), derived_profiles_file, na = "")

validation_summary <- dplyr::bind_rows(
  profiles[
    is.finite(practical_salinity_pss78) &
      is.finite(archived_practical_salinity),
    {
      difference <- practical_salinity_pss78 - archived_practical_salinity
      .(
        comparison = "Strict UNESCO 1983 PSS-78 minus archived practical salinity",
        n_depth_bins = .N,
        median_difference = median(difference),
        mean_difference = mean(difference),
        root_mean_square_difference = sqrt(mean(difference^2)),
        maximum_absolute_difference = max(abs(difference))
      )
    },
    by = .(instrument_family, Station_ID)
  ],
  profiles[
    is.finite(density_insitu_eos80_kg_m3) &
      is.finite(archived_density_kg_m3),
    {
      difference <- density_insitu_eos80_kg_m3 - archived_density_kg_m3
      .(
        comparison = "Altitude-pressure EOS-80 density minus archived density",
        n_depth_bins = .N,
        median_difference = median(difference),
        mean_difference = mean(difference),
        root_mean_square_difference = sqrt(mean(difference^2)),
        maximum_absolute_difference = max(abs(difference))
      )
    },
    by = .(instrument_family, Station_ID)
  ]
) %>%
  arrange(comparison, instrument_family, Station_ID)
readr::write_csv(validation_summary, validation_file, na = "")

hypsography <- readr::read_csv(
  hypsography_file, show_col_types = FALSE
) %>%
  filter(is.finite(depth_m), is.finite(area_m2)) %>%
  arrange(depth_m)
bathymetry_depth_m <- hypsography$depth_m
bathymetry_area_m2 <- hypsography$area_m2

message("Calculating conductivity-based MLTP Schmidt stability...")
schmidt_metrics <- profiles[
  Station_ID == "Mid-lake",
  {
    maximum_depth_m <- max(depth_m)
    minimum_depth_m <- min(depth_m)
    n_depth_bins <- data.table::uniqueN(depth_m)
    eligible <-
      minimum_depth_m <= maximum_near_surface_depth_m &
      maximum_depth_m >= minimum_schmidt_depth_m &
      n_depth_bins >= minimum_schmidt_bins
    conductivity_stability <- if (eligible) {
      tryCatch(
        schmidt_stability_from_density(
          depth_m, density_reference_p0_eos80_kg_m3,
          bathymetry_depth_m, bathymetry_area_m2
        ),
        error = function(error) NA_real_
      )
    } else NA_real_
    temperature_only_stability <- if (eligible) {
      tryCatch(
        schmidt_stability_from_density(
          depth_m, density_temperature_only_p0_eos80_kg_m3,
          bathymetry_depth_m, bathymetry_area_m2
        ),
        error = function(error) NA_real_
      )
    } else NA_real_
    .(
      Station_ID = data.table::first(Station_ID),
      Instrument = data.table::first(Instrument),
      instrument_family = data.table::first(instrument_family),
      date = data.table::first(date),
      minimum_depth_m = minimum_depth_m,
      maximum_depth_m = maximum_depth_m,
      n_depth_bins = n_depth_bins,
      eligible_for_metric = eligible,
      schmidt_stability_j_m2 = conductivity_stability,
      schmidt_stability_temperature_only_j_m2 = temperature_only_stability,
      schmidt_salinity_effect_j_m2 =
        conductivity_stability - temperature_only_stability,
      maximum_buoyancy_frequency_s_1 = NA_real_,
      maximum_buoyancy_frequency_squared_s_2 = NA_real_,
      maximum_buoyancy_frequency_depth_m = NA_real_,
      maximum_buoyancy_frequency_temperature_only_s_1 = NA_real_,
      buoyancy_salinity_effect_s_1 = NA_real_
    )
  },
  by = .(CTD_ID, Event_ID)
]

message("Calculating conductivity-based LTP and MLTP maximum buoyancy frequency...")
buoyancy_metrics <- profiles[
  Station_ID %chin% c("Index", "Mid-lake"),
  {
    maximum_depth_m <- max(depth_m)
    minimum_depth_m <- min(depth_m)
    n_depth_bins <- data.table::uniqueN(depth_m)
    bins_0_100m <- data.table::uniqueN(
      depth_m[depth_m >= 0 & depth_m <= maximum_buoyancy_search_depth_m]
    )
    eligible <-
      minimum_depth_m <= maximum_near_surface_depth_m &
      maximum_depth_m >= minimum_buoyancy_depth_m &
      bins_0_100m >= minimum_buoyancy_bins_0_100m
    conductivity_buoyancy <- if (eligible) {
      maximum_buoyancy_frequency_from_density(
        depth_m, density_reference_p0_eos80_kg_m3,
        maximum_search_depth_m = maximum_buoyancy_search_depth_m,
        smoothing_window_bins = density_mean_window_bins
      )
    } else c(
      maximum_buoyancy_frequency_s_1 = NA_real_,
      maximum_buoyancy_frequency_squared_s_2 = NA_real_,
      maximum_buoyancy_frequency_depth_m = NA_real_
    )
    temperature_only_buoyancy <- if (eligible) {
      maximum_buoyancy_frequency_from_density(
        depth_m, density_temperature_only_p0_eos80_kg_m3,
        maximum_search_depth_m = maximum_buoyancy_search_depth_m,
        smoothing_window_bins = density_mean_window_bins
      )
    } else c(
      maximum_buoyancy_frequency_s_1 = NA_real_,
      maximum_buoyancy_frequency_squared_s_2 = NA_real_,
      maximum_buoyancy_frequency_depth_m = NA_real_
    )
    .(
      Station_ID = data.table::first(Station_ID),
      Instrument = data.table::first(Instrument),
      instrument_family = data.table::first(instrument_family),
      date = data.table::first(date),
      minimum_depth_m = minimum_depth_m,
      maximum_depth_m = maximum_depth_m,
      n_depth_bins = n_depth_bins,
      eligible_for_metric = eligible,
      schmidt_stability_j_m2 = NA_real_,
      schmidt_stability_temperature_only_j_m2 = NA_real_,
      schmidt_salinity_effect_j_m2 = NA_real_,
      maximum_buoyancy_frequency_s_1 = unname(
        conductivity_buoyancy["maximum_buoyancy_frequency_s_1"]
      ),
      maximum_buoyancy_frequency_squared_s_2 = unname(
        conductivity_buoyancy[
          "maximum_buoyancy_frequency_squared_s_2"
        ]
      ),
      maximum_buoyancy_frequency_depth_m = unname(
        conductivity_buoyancy["maximum_buoyancy_frequency_depth_m"]
      ),
      maximum_buoyancy_frequency_temperature_only_s_1 = unname(
        temperature_only_buoyancy["maximum_buoyancy_frequency_s_1"]
      ),
      buoyancy_salinity_effect_s_1 = unname(
        conductivity_buoyancy["maximum_buoyancy_frequency_s_1"] -
          temperature_only_buoyancy["maximum_buoyancy_frequency_s_1"]
      )
    )
  },
  by = .(CTD_ID, Event_ID)
]

schmidt_metrics[, metric_type := "Schmidt stability"]
buoyancy_metrics[, metric_type := "Maximum buoyancy frequency"]
cast_metrics <- data.table::rbindlist(
  list(schmidt_metrics, buoyancy_metrics),
  use.names = TRUE,
  fill = TRUE
)
data.table::setorder(cast_metrics, date, Station_ID, CTD_ID)
readr::write_csv(as_tibble(cast_metrics), metrics_file, na = "")

daily_schmidt_metrics <- schmidt_metrics[
  , .(
    schmidt_stability_j_m2 = mean_or_na(schmidt_stability_j_m2),
    n_casts = .N,
    n_schmidt_casts = sum(is.finite(schmidt_stability_j_m2))
  ),
  by = .(date)
]
daily_schmidt_metrics[, `:=`(
  year = lubridate::year(as.Date(date)),
  month = lubridate::month(as.Date(date))
)]

daily_buoyancy_metrics <- buoyancy_metrics[
  , .(
    maximum_buoyancy_frequency_s_1 = mean_or_na(
      maximum_buoyancy_frequency_s_1
    ),
    n_casts = .N,
    n_buoyancy_casts = sum(is.finite(maximum_buoyancy_frequency_s_1))
  ),
  by = .(date, Station_ID)
]
daily_buoyancy_metrics[, `:=`(
  station = factor(
    data.table::fcase(
      Station_ID == "Index", "LTP",
      Station_ID == "Mid-lake", "MLTP",
      default = Station_ID
    ),
    levels = c("LTP", "MLTP")
  ),
  year = lubridate::year(as.Date(date)),
  month = lubridate::month(as.Date(date))
)]

make_metric_data <- function(value_column, metric_name, cast_count_column) {
  climatology_source <- daily_schmidt_metrics[
    !year %in% climatology_excluded_years &
      is.finite(get(value_column)),
    .(year_month_value = mean(get(value_column))),
    by = .(year, month)
  ]
  climatology <- climatology_source[
    , .(
      n = .N,
      clim_mean = mean(year_month_value),
      clim_sd = stats::sd(year_month_value)
    ),
    by = month
  ][n >= minimum_climatology_years]
  climatology[, `:=`(
    clim_lo = pmax(clim_mean - data.table::fcoalesce(clim_sd, 0), 0),
    clim_hi = clim_mean + data.table::fcoalesce(clim_sd, 0)
  )]
  months <- data.table::data.table(
    month_start = seq(
      lubridate::floor_date(focal_start, "month"),
      lubridate::floor_date(focal_end, "month"),
      by = "month"
    )
  )
  months[, `:=`(
    date = month_start + lubridate::days(14),
    month = lubridate::month(month_start)
  )]
  months <- merge(months, climatology, by = "month", all.x = TRUE)
  data.table::setorder(months, date)

  focal <- daily_schmidt_metrics[
    date >= focal_start & date <= focal_end & is.finite(get(value_column)),
    .(
      metric = metric_name,
      series = "2019-2023 observations",
      date = as.Date(date),
      value = get(value_column),
      lower = NA_real_,
      upper = NA_real_,
      n = get(cast_count_column)
    )
  ][order(date)]
  focal[, segment := cumsum(
    data.table::fcoalesce(as.numeric(date - shift(date)) > 90, TRUE)
  )]
  climatology_export <- months[
    , .(
      metric = metric_name,
      series = "Other-year monthly climatology",
      date = as.Date(date),
      value = clim_mean,
      lower = clim_lo,
      upper = clim_hi,
      n
    )
  ]
  list(
    focal = focal,
    climatology = months,
    export = data.table::rbindlist(
      list(focal[, !"segment"], climatology_export),
      use.names = TRUE,
      fill = TRUE
    )
  )
}

make_buoyancy_metric_data <- function() {
  climatology_source <- daily_buoyancy_metrics[
    !year %in% climatology_excluded_years &
      is.finite(maximum_buoyancy_frequency_s_1),
    .(
      year_month_value = mean(maximum_buoyancy_frequency_s_1)
    ),
    by = .(station, year, month)
  ]
  climatology <- climatology_source[
    , .(
      n = .N,
      clim_mean = mean(year_month_value),
      clim_sd = stats::sd(year_month_value)
    ),
    by = .(station, month)
  ][n >= minimum_climatology_years]
  climatology[, `:=`(
    clim_lo = pmax(clim_mean - data.table::fcoalesce(clim_sd, 0), 0),
    clim_hi = clim_mean + data.table::fcoalesce(clim_sd, 0)
  )]
  month_starts <- seq(
    lubridate::floor_date(focal_start, "month"),
    lubridate::floor_date(focal_end, "month"),
    by = "month"
  )
  months <- data.table::CJ(
    station = factor(c("LTP", "MLTP"), levels = c("LTP", "MLTP")),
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

  focal <- daily_buoyancy_metrics[
    date >= focal_start & date <= focal_end &
      is.finite(maximum_buoyancy_frequency_s_1),
    .(
      metric = "Maximum buoyancy frequency (1-100 m)",
      series = "2019-2023 observations",
      station,
      date = as.Date(date),
      value = maximum_buoyancy_frequency_s_1,
      lower = NA_real_,
      upper = NA_real_,
      n = n_buoyancy_casts
    )
  ][order(station, date)]
  focal[, segment := cumsum(
    data.table::fcoalesce(as.numeric(date - shift(date)) > 90, TRUE)
  ), by = station]
  climatology_export <- months[
    , .(
      metric = "Maximum buoyancy frequency (1-100 m)",
      series = "Other-year monthly climatology",
      station,
      date = as.Date(date),
      value = clim_mean,
      lower = clim_lo,
      upper = clim_hi,
      n
    )
  ]
  list(
    focal = focal,
    climatology = months,
    export = data.table::rbindlist(
      list(focal[, !"segment"], climatology_export),
      use.names = TRUE,
      fill = TRUE
    )
  )
}

schmidt_data <- make_metric_data(
  "schmidt_stability_j_m2", "Schmidt stability", "n_schmidt_casts"
)
buoyancy_data <- make_buoyancy_metric_data()
readr::write_csv(
  as_tibble(data.table::rbindlist(
    list(schmidt_data$export, buoyancy_data$export),
    use.names = TRUE,
    fill = TRUE
  )),
  metric_plot_file,
  na = ""
)

readr::write_csv(
  tibble::tribble(
    ~item, ~value,
    "CTD source",
    paste(
      "Assembled 2005-2025 CTD profile table; all QC-usable SBE19, SBE25,",
      "SBE25+, and RBR conductivity profiles are processed. The documented",
      "2013 SBE25err interval is excluded."
    ),
    "Vertical processing",
    paste(
      "Temperature and conductivity are averaged within 1 m bins and each",
      "receives a centered 5-bin moving median."
    ),
    "Temperature scale",
    "Archived Temperature is treated as ITS-90 and multiplied by 1.00024 for the IPTS-68 scale required by UNESCO 1983.",
    "Pressure",
    "Altitude-corrected hydrostatic pressure is max(depth / 1.019716 - 0.208, 0) dbar, following the supplied Sahoo et al. supporting information for Lake Tahoe at 1900 m elevation.",
    "Salinity",
    paste(
      "Strict UNESCO 1983 PSS-78 conductivity-ratio equations, with",
      "C(35,15,0) = 42.914 mS cm-1. No post-1983 low-salinity Hill",
      "correction is applied."
    ),
    "PSS-78 limitation",
    paste(
      "PSS-78 is formally defined for Practical Salinity 2-42; Lake Tahoe",
      "values are below this range. Results reproduce the requested",
      "historical algorithm and should be interpreted as a conductivity-based",
      "density correction, not composition-specific dissolved-solids salinity."
    ),
    "Density",
    paste(
      "EOS-80 density is exported at altitude-corrected in-situ pressure and",
      "at p = 0. The p = 0 reference-density field is used for stratification",
      "metrics so hydrostatic compressibility is not counted as stability;",
      "this is not formal potential density because temperature is not",
      "adiabatically referenced."
    ),
    "Density method range",
    "0-30 deg C, Practical Salinity 0-0.6, and pressure 0-1800 dbar, following the supplied supporting information.",
    "Schmidt stability",
    paste(
      "Hypsography-weighted whole-lake Schmidt stability from MLTP casts",
      "reaching at least 400 m, containing at least 50 one-metre bins, and",
      "sampling within 5 m of the surface. Density is extended as constant",
      "from the deepest observation to the deepest bathymetric layer."
    ),
    "Buoyancy frequency",
    paste(
      "N^2 = (g/rho) d(rho)/dz because depth is positive downward. LTP",
      "and MLTP casts must contain the 100 m depth bin, sample within 5 m",
      "of the surface, and contain",
      "at least 80 bins from 0-100 m. Reference density receives a centered",
      "5 m running mean before the centered gradient; the displayed metric",
      "is sqrt(maximum positive N^2) from 1-100 m."
    ),
    "Figure window",
    paste(
      "Figure S8 shows 2019-2023 observations. Calendar-month climatologies",
      "use all other available years except 2021 and 2022 and require at",
      "least three contributing years."
    ),
    "UNESCO source",
    "Fofonoff NP, Millard RC Jr. 1983. Algorithms for computation of fundamental properties of seawater. UNESCO Technical Papers in Marine Science 44.",
    "Source-study method",
    "Sahoo et al. 2016. Climate change impacts on lake thermal dynamics and ecosystem vulnerabilities. Limnology and Oceanography 61:496-507. doi:10.1002/lno.10228."
  ),
  methods_file
)

make_metric_plot <- function(
    metric_data, y_label, title, obs_colour, clim_colour,
    panel_label, show_event_label = TRUE,
    y_labeler = scales::label_number(accuracy = 1, big.mark = ",")) {
  plot <- ggplot() +
    annotate(
      "rect", xmin = fire_start, xmax = fire_end,
      ymin = -Inf, ymax = Inf, fill = "firebrick", alpha = 0.07
    ) +
    geom_vline(
      xintercept = fire_start, colour = "firebrick",
      linetype = "dashed", linewidth = LO_LW_MID
    ) +
    geom_ribbon(
      data = metric_data$climatology,
      aes(x = date, ymin = clim_lo, ymax = clim_hi),
      fill = clim_colour, alpha = 0.28, colour = NA, na.rm = TRUE
    ) +
    geom_line(
      data = metric_data$climatology,
      aes(x = date, y = clim_mean, linetype = "Climatology"),
      colour = clim_colour, linewidth = LO_LW_THICK, na.rm = TRUE
    ) +
    geom_line(
      data = metric_data$focal,
      aes(x = date, y = value, linetype = "2019-2023", group = segment),
      colour = obs_colour, linewidth = LO_LW_THICK, na.rm = TRUE
    ) +
    geom_point(
      data = metric_data$focal,
      aes(x = date, y = value),
      colour = obs_colour, fill = "white", shape = 21,
      size = 1.3, stroke = 0.45, na.rm = TRUE
    ) +
    scale_linetype_manual(
      values = c("2019-2023" = "solid", "Climatology" = "dashed"),
      breaks = c("2019-2023", "Climatology"),
      name = NULL,
      guide = guide_legend(override.aes = list(colour = "black"))
    ) +
    scale_x_date(
      limits = c(focal_start, focal_end),
      date_breaks = "1 year", date_labels = "%Y",
      expand = expansion(mult = c(0, 0))
    ) +
    scale_y_continuous(
      labels = y_labeler,
      expand = expansion(mult = c(0.02, 0.08))
    ) +
    labs(title = title, x = NULL, y = y_label) +
    lo_theme(base_size = 9, family = LO_FONT) +
    theme(
      panel.grid.minor = element_blank(),
      legend.position = "bottom",
      legend.title = element_blank(),
      legend.key.width = unit(8, "mm"),
      legend.box.margin = margin(t = 1, b = 2, unit = "mm"),
      plot.title = element_text(size = 9, face = "bold"),
      plot.margin = margin(2, 2, 2, 2, unit = "mm")
    ) +
    annotate(
      "text",
      x = focal_start + lubridate::days(12),
      y = Inf,
      label = panel_label,
      family = LO_FONT,
      fontface = "bold",
      size = lo_geom_text_size(9),
      hjust = 0,
      vjust = 1.15
    )
  if (show_event_label) {
    plot <- plot + annotate(
      "text",
      x = fire_start + (fire_end - fire_start) / 2,
      y = Inf,
      label = "Caldor Fire",
      colour = "firebrick",
      family = LO_FONT,
      size = lo_geom_text_size(8.5),
      vjust = 1.25
    )
  }
  plot
}

make_buoyancy_plot <- function(metric_data, panel_label) {
  station_colours <- c("LTP" = "#0072B2", "MLTP" = "#D55E00")
  station_shapes <- c("LTP" = 21, "MLTP" = 24)
  ggplot() +
    annotate(
      "rect", xmin = fire_start, xmax = fire_end,
      ymin = -Inf, ymax = Inf, fill = "firebrick", alpha = 0.07
    ) +
    geom_vline(
      xintercept = fire_start, colour = "firebrick",
      linetype = "dashed", linewidth = LO_LW_MID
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
      data = metric_data$focal,
      aes(
        x = date, y = value, colour = station,
        linetype = "2019-2023", group = interaction(station, segment)
      ),
      linewidth = LO_LW_THICK, na.rm = TRUE
    ) +
    geom_point(
      data = metric_data$focal,
      aes(x = date, y = value, colour = station, shape = station),
      fill = "white", size = 1.3, stroke = 0.45, na.rm = TRUE
    ) +
    scale_colour_manual(
      values = station_colours,
      breaks = c("LTP", "MLTP"),
      name = NULL,
      guide = guide_legend(order = 1)
    ) +
    scale_fill_manual(values = station_colours, guide = "none") +
    scale_shape_manual(
      values = station_shapes,
      breaks = c("LTP", "MLTP"),
      name = NULL,
      guide = guide_legend(order = 1)
    ) +
    scale_linetype_manual(
      values = c("2019-2023" = "solid", "Climatology" = "dashed"),
      breaks = c("2019-2023", "Climatology"),
      name = NULL,
      guide = guide_legend(
        order = 2,
        override.aes = list(colour = "black")
      )
    ) +
    scale_x_date(
      limits = c(focal_start, focal_end),
      date_breaks = "1 year", date_labels = "%Y",
      expand = expansion(mult = c(0, 0))
    ) +
    scale_y_continuous(
      labels = scales::label_number(accuracy = 0.01),
      expand = expansion(mult = c(0.02, 0.08))
    ) +
    labs(
      x = NULL,
      y = expression("Maximum buoyancy frequency, 1-100 m (s"^{-1}*")")
    ) +
    lo_theme(base_size = 9, family = LO_FONT) +
    theme(
      panel.grid.minor = element_blank(),
      legend.position = "bottom",
      legend.title = element_blank(),
      legend.box = "horizontal",
      legend.direction = "horizontal",
      legend.key.width = unit(8, "mm"),
      legend.box.margin = margin(t = 1, b = 2, unit = "mm"),
      plot.margin = margin(2, 2, 2, 2, unit = "mm")
    ) +
    annotate(
      "text",
      x = focal_start + lubridate::days(12),
      y = Inf,
      label = panel_label,
      family = LO_FONT,
      fontface = "bold",
      size = lo_geom_text_size(9),
      hjust = 0,
      vjust = 1.15
    )
}

p_schmidt <- make_metric_plot(
  schmidt_data,
  expression("Schmidt stability (J m"^{-2}*")"),
  NULL,
  "#6A3D9A", "#CAB2D6", "a"
)
p_buoyancy <- make_buoyancy_plot(buoyancy_data, "b")

stability_figure <-
  (p_schmidt + theme(legend.position = "none")) / p_buoyancy +
  patchwork::plot_layout(heights = c(1, 1.04))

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
    "Thermal stratification in Lake Tahoe, 2019-2023. ",
    "(a) Whole-lake Schmidt stability from qualifying Mid-lake (MLTP) ",
    "casts reaching at least 400 m. (b) Maximum stable buoyancy frequency ",
    "(N) within 1-100 m from qualifying Index (LTP) and MLTP casts ",
    "containing the 100 m depth bin; LTP provides the more frequently ",
    "sampled series. Temperature and conductivity were ",
    "averaged in 1 m bins and smoothed with centered 5-bin medians. ",
    "Practical salinity was recalculated from conductivity, temperature, ",
    "and Tahoe-altitude-corrected pressure using the UNESCO (1983) PSS-78 ",
    "algorithm. Density was then calculated with EOS-80. The displayed ",
    "stratification metrics use EOS-80 density referenced to surface ",
    "pressure so hydrostatic compressibility is not counted as stable ",
    "stratification; this is not formal potential density because measured ",
    "temperature was not adiabatically referenced. For panel b, ",
    "N^2 = (g/rho) d(rho)/dz because depth is positive downward; density ",
    "received a centered 5 m running mean before the centered gradient, and ",
    "N is the square root of the maximum positive N^2. All QC-usable ",
    "Sea-Bird and RBR profiles were processed; the documented 2013 ",
    "SBE25err interval was excluded because metadata report conductivity ",
    "mismatch between upcasts and downcasts. PSS-78 is formally defined ",
    "for Practical Salinity 2-42, well above Lake Tahoe values, so the ",
    "salinity calculation is retained as the requested historical ",
    "conductivity-based density correction rather than a ",
    "composition-specific dissolved-solids estimate. Observation dates and ",
    "profile-depth eligibility differ among metrics and stations and should ",
    "not be interpreted as fully paired casts. Solid lines and points are ",
    "observations; dashed lines and ribbons are station-specific other-year ",
    "calendar-month means +/-1 SD, excluding 2021 and 2022. Red shading ",
    "denotes the Caldor Fire window."
  ),
  schmidt_caption_file
)

cat("\n=== Conductivity-based CTD stability products ===\n")
cat("Accepted instruments:", paste(accepted_instruments, collapse = ", "), "\n")
cat(
  "Documented SBE25err casts excluded:",
  sum(cast_inventory$documented_error_period), "\n"
)
cat(
  "QC-usable conductivity casts:",
  sum(cast_inventory$qc_usable_conductivity), "\n"
)
cat(
  "Schmidt-eligible MLTP casts:",
  sum(cast_inventory$usable_for_schmidt), "\n"
)
cat(
  "Buoyancy-eligible LTP casts:",
  sum(
    cast_inventory$usable_for_buoyancy &
      cast_inventory$Station_ID == "Index"
  ), "\n"
)
cat(
  "Buoyancy-eligible MLTP casts:",
  sum(
    cast_inventory$usable_for_buoyancy &
      cast_inventory$Station_ID == "Mid-lake"
  ), "\n"
)
cat(
  "Figure observations, Schmidt / LTP buoyancy / MLTP buoyancy:",
  nrow(schmidt_data$focal), "/",
  sum(buoyancy_data$focal$station == "LTP"), "/",
  sum(buoyancy_data$focal$station == "MLTP"), "\n"
)
cat(
  "Outputs:\n",
  paste(
    c(
      profile_inventory_file, profile_availability_summary_file,
      derived_profiles_file, metrics_file, metric_plot_file, methods_file,
      validation_file, schmidt_file, schmidt_pdf, schmidt_caption_file
    ),
    collapse = "\n"
  ),
  "\n"
)
