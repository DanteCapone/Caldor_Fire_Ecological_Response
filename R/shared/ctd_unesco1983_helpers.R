# =============================================================================
# UNESCO 1983 conductivity, density, and lake-stratification helpers
#
# These functions implement the PSS-78 and EOS-80 equations documented by
# Fofonoff and Millard (1983, UNESCO Technical Papers in Marine Science 44).
# They are kept explicit because Lake Tahoe practical salinity is far below
# the oceanic range over which PSS-78 was defined. The implementation follows
# the requested historical method; it does not imply that practical salinity
# is a composition-specific measure of dissolved solids in Lake Tahoe.
# =============================================================================

temperature_its90_to_ipts68 <- function(temperature_its90_c) {
  temperature_its90_c * 1.00024
}

tahoe_altitude_pressure_dbar <- function(depth_m) {
  # Sahoo et al. (2016) supporting information gives
  # Pz = depth / 1.019716 - 0.208 dbar for Lake Tahoe (elevation 1900 m).
  # Negative values in the upper 0.21 m are set to zero because the requested
  # pressure is hydrostatic pressure relative to the local atmosphere.
  pmax(depth_m / 1.019716 - 0.208, 0)
}

practical_salinity_unesco1983 <- function(
    conductivity_us_cm, temperature_its90_c, pressure_dbar) {
  n <- max(
    length(conductivity_us_cm), length(temperature_its90_c),
    length(pressure_dbar)
  )
  conductivity_us_cm <- rep_len(conductivity_us_cm, n)
  temperature_its90_c <- rep_len(temperature_its90_c, n)
  pressure_dbar <- rep_len(pressure_dbar, n)
  output <- rep(NA_real_, n)

  valid <-
    is.finite(conductivity_us_cm) & conductivity_us_cm >= 0 &
    is.finite(temperature_its90_c) & is.finite(pressure_dbar)
  if (!any(valid)) return(output)

  # UNESCO 1983 uses conductivity ratio relative to 42.914 mS cm-1 at
  # Practical Salinity 35, 15 deg C (IPTS-68), and atmospheric pressure.
  conductivity_ratio <- conductivity_us_cm[valid] / 1000 / 42.914
  temperature_ipts68_c <-
    temperature_its90_to_ipts68(temperature_its90_c[valid])
  pressure <- pressure_dbar[valid]

  rt <-
    0.6766097 +
    2.00564e-2 * temperature_ipts68_c +
    1.104259e-4 * temperature_ipts68_c^2 -
    6.9698e-7 * temperature_ipts68_c^3 +
    1.0031e-9 * temperature_ipts68_c^4
  rp <- 1 +
    pressure * (
      2.070e-5 - 6.370e-10 * pressure + 3.989e-15 * pressure^2
    ) / (
      1 + 3.426e-2 * temperature_ipts68_c +
        4.464e-4 * temperature_ipts68_c^2 +
        (0.4215 - 3.107e-3 * temperature_ipts68_c) * conductivity_ratio
    )
  rt_salinity <- conductivity_ratio / (rp * rt)
  square_root_rt <- sqrt(pmax(rt_salinity, 0))
  delta_temperature <- temperature_ipts68_c - 15

  a <- c(0.0080, -0.1692, 25.3851, 14.0941, -7.0261, 2.7081)
  b <- c(0.0005, -0.0056, -0.0066, -0.0375, 0.0636, -0.0144)
  salinity_base <- Reduce(
    `+`, Map(function(coefficient, exponent) {
      coefficient * square_root_rt^exponent
    }, a, 0:5)
  )
  salinity_temperature_correction <- Reduce(
    `+`, Map(function(coefficient, exponent) {
      coefficient * square_root_rt^exponent
    }, b, 0:5)
  )
  salinity <- salinity_base +
    delta_temperature /
      (1 + 0.0162 * delta_temperature) *
      salinity_temperature_correction

  # This reproduces the zero-conductivity guard in UNESCO's SAL78 routine.
  salinity[conductivity_ratio <= 5e-4] <- 0
  output[valid] <- salinity
  output
}

density_eos80_unesco1983 <- function(
    practical_salinity, temperature_its90_c, pressure_dbar = 0) {
  n <- max(
    length(practical_salinity), length(temperature_its90_c),
    length(pressure_dbar)
  )
  practical_salinity <- rep_len(practical_salinity, n)
  temperature_its90_c <- rep_len(temperature_its90_c, n)
  pressure_dbar <- rep_len(pressure_dbar, n)
  output <- rep(NA_real_, n)
  valid <-
    is.finite(practical_salinity) & practical_salinity >= 0 &
    is.finite(temperature_its90_c) & is.finite(pressure_dbar)
  if (!any(valid)) return(output)

  salinity <- practical_salinity[valid]
  temperature <- temperature_its90_to_ipts68(temperature_its90_c[valid])
  pressure_bar <- pressure_dbar[valid] / 10

  pure_water_density <-
    999.842594 +
    6.793952e-2 * temperature -
    9.095290e-3 * temperature^2 +
    1.001685e-4 * temperature^3 -
    1.120083e-6 * temperature^4 +
    6.536332e-9 * temperature^5
  salinity_a <-
    8.24493e-1 -
    4.0899e-3 * temperature +
    7.6438e-5 * temperature^2 -
    8.2467e-7 * temperature^3 +
    5.3875e-9 * temperature^4
  salinity_b <-
    -5.72466e-3 +
    1.0227e-4 * temperature -
    1.6546e-6 * temperature^2
  density_at_surface_pressure <-
    pure_water_density +
    salinity_a * salinity +
    salinity_b * salinity^(3 / 2) +
    4.8314e-4 * salinity^2

  pure_water_bulk_modulus <-
    19652.21 +
    148.4206 * temperature -
    2.327105 * temperature^2 +
    1.360477e-2 * temperature^3 -
    5.155288e-5 * temperature^4
  bulk_modulus_surface <-
    pure_water_bulk_modulus +
    (54.6746 - 0.603459 * temperature +
       1.09987e-2 * temperature^2 -
       6.1670e-5 * temperature^3) * salinity +
    (7.944e-2 + 1.6483e-2 * temperature -
       5.3009e-4 * temperature^2) * salinity^(3 / 2)
  bulk_modulus_linear_pressure <-
    3.239908 +
    1.43713e-3 * temperature +
    1.16092e-4 * temperature^2 -
    5.77905e-7 * temperature^3 +
    (2.2838e-3 - 1.0981e-5 * temperature -
       1.6078e-6 * temperature^2) * salinity +
    1.91075e-4 * salinity^(3 / 2)
  bulk_modulus_quadratic_pressure <-
    8.50935e-5 -
    6.12293e-6 * temperature +
    5.2787e-8 * temperature^2 +
    (-9.9348e-7 + 2.0816e-8 * temperature +
       9.1697e-10 * temperature^2) * salinity
  bulk_modulus <-
    bulk_modulus_surface +
    bulk_modulus_linear_pressure * pressure_bar +
    bulk_modulus_quadratic_pressure * pressure_bar^2

  output[valid] <- density_at_surface_pressure /
    (1 - pressure_bar / bulk_modulus)
  output
}

centered_running_statistic <- function(
    values, window = 5L, statistic = c("median", "mean")) {
  statistic <- match.arg(statistic)
  stopifnot(window >= 1L, window %% 2L == 1L)
  half_window <- floor(window / 2L)
  vapply(seq_along(values), function(index) {
    selected <- seq.int(
      max(1L, index - half_window),
      min(length(values), index + half_window)
    )
    x <- values[selected]
    x <- x[is.finite(x)]
    if (!length(x)) return(NA_real_)
    if (statistic == "median") stats::median(x) else mean(x)
  }, numeric(1))
}

schmidt_stability_from_density <- function(
    depth_m, density_kg_m3, bathymetry_depth_m, bathymetry_area_m2,
    gravity_m_s2 = 9.81, integration_step_m = 0.1) {
  valid <- is.finite(depth_m) & is.finite(density_kg_m3)
  depth <- depth_m[valid]
  density <- density_kg_m3[valid]
  if (length(depth) < 3L) return(NA_real_)
  ordered <- order(depth)
  depth <- depth[ordered]
  density <- density[ordered]
  unique_depth <- !duplicated(depth)
  depth <- depth[unique_depth]
  density <- density[unique_depth]

  bathymetry_valid <-
    is.finite(bathymetry_depth_m) & is.finite(bathymetry_area_m2)
  bathymetry_depth <- bathymetry_depth_m[bathymetry_valid]
  bathymetry_area <- bathymetry_area_m2[bathymetry_valid]
  bathymetry_order <- order(bathymetry_depth)
  bathymetry_depth <- bathymetry_depth[bathymetry_order]
  bathymetry_area <- bathymetry_area[bathymetry_order]
  maximum_lake_depth <- max(bathymetry_depth)
  minimum_lake_depth <- min(bathymetry_depth)
  if (min(depth) > minimum_lake_depth) {
    depth <- c(minimum_lake_depth, depth)
    density <- c(density[1], density)
  }
  if (max(depth) < maximum_lake_depth) {
    depth <- c(depth, maximum_lake_depth)
    density <- c(density, density[length(density)])
  }

  integration_depth <- seq(
    minimum_lake_depth, maximum_lake_depth, by = integration_step_m
  )
  integration_density <- stats::approx(
    depth, density, integration_depth, rule = 2, ties = "ordered"
  )$y
  integration_area <- stats::approx(
    bathymetry_depth, bathymetry_area, integration_depth,
    rule = 2, ties = "ordered"
  )$y
  volume_center_depth <-
    sum(integration_depth * integration_area) / sum(integration_area)
  surface_area <- stats::approx(
    bathymetry_depth, bathymetry_area, minimum_lake_depth,
    rule = 2
  )$y
  sum(
    integration_density *
      (integration_depth - volume_center_depth) *
      integration_area
  ) * integration_step_m * gravity_m_s2 / surface_area
}

maximum_buoyancy_frequency_from_density <- function(
    depth_m, density_reference_kg_m3, maximum_search_depth_m = 100,
    smoothing_window_bins = 5L, gravity_m_s2 = 9.81) {
  valid <- is.finite(depth_m) & is.finite(density_reference_kg_m3)
  depth <- depth_m[valid]
  density <- density_reference_kg_m3[valid]
  if (length(depth) < 5L) {
    return(c(
      maximum_buoyancy_frequency_s_1 = NA_real_,
      maximum_buoyancy_frequency_squared_s_2 = NA_real_,
      maximum_buoyancy_frequency_depth_m = NA_real_
    ))
  }
  ordered <- order(depth)
  depth <- depth[ordered]
  density <- density[ordered]
  unique_depth <- !duplicated(depth)
  depth <- depth[unique_depth]
  density <- density[unique_depth]

  smoothed_density <- centered_running_statistic(
    density, window = smoothing_window_bins, statistic = "mean"
  )
  density_gradient_kg_m4 <- rep(NA_real_, length(depth))
  interior <- seq.int(2L, length(depth) - 1L)
  density_gradient_kg_m4[interior] <-
    (smoothed_density[interior + 1L] -
       smoothed_density[interior - 1L]) /
    (depth[interior + 1L] - depth[interior - 1L])
  buoyancy_frequency_squared_s_2 <-
    gravity_m_s2 / smoothed_density * density_gradient_kg_m4
  eligible <-
    depth >= 1 & depth <= maximum_search_depth_m &
    is.finite(buoyancy_frequency_squared_s_2) &
    buoyancy_frequency_squared_s_2 > 0
  if (!any(eligible)) {
    return(c(
      maximum_buoyancy_frequency_s_1 = NA_real_,
      maximum_buoyancy_frequency_squared_s_2 = NA_real_,
      maximum_buoyancy_frequency_depth_m = NA_real_
    ))
  }
  selected <- which.max(ifelse(
    eligible, buoyancy_frequency_squared_s_2, -Inf
  ))
  maximum_n2 <- buoyancy_frequency_squared_s_2[selected]
  c(
    maximum_buoyancy_frequency_s_1 = sqrt(maximum_n2),
    maximum_buoyancy_frequency_squared_s_2 = maximum_n2,
    maximum_buoyancy_frequency_depth_m = depth[selected]
  )
}

validate_unesco1983_helpers <- function(tolerance = 2e-6) {
  salinity_checks <- practical_salinity_unesco1983(
    conductivity_us_cm = c(42.914, 1.2 * 42.914, 0.65 * 42.914) * 1000,
    temperature_its90_c = c(15, 20, 5) / 1.00024,
    pressure_dbar = c(0, 2000, 1500)
  )
  expected_salinity <- c(35, 37.245628, 27.995347)
  density_check <- density_eos80_unesco1983(
    practical_salinity = 0,
    temperature_its90_c = 5 / 1.00024,
    pressure_dbar = 0
  )
  if (
    any(abs(salinity_checks - expected_salinity) > tolerance) ||
    abs(density_check - 999.96675) > tolerance
  ) {
    stop("UNESCO 1983 helper validation failed.")
  }
  invisible(TRUE)
}
