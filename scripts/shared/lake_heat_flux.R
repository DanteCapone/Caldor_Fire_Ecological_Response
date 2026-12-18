# Daily Coast Guard station heat budget following writing/heat_flux, Methods and Text S1-S2.
# Positive flux is into Lake Tahoe. Preserve the calendar dates printed in the hourly files.
lake_heat_flux <- function() {
  input <- "data/lake_environmental_data/heat_flux/heat_flux"
  requested <- c(2010:2013, 2015L, 2016L, 2018L)
  reference <- requested[file.exists(file.path(input, sprintf("Tahoe%d.csv", requested)))]
  missing <- setdiff(requested, reference)
  if (length(missing)) message("Reference CSV unavailable for ", paste(missing, collapse = ", "))
  stopifnot(length(reference) >= 2)
  variables <- c("AirT", "RH", "WS", "SrfT", "SWin", "SW0", "LWNet", "SE", "LE", "NSHF")
  daily <- purrr::map_dfr(c(reference, 2021L), function(yr) {
    hourly <- readr::read_csv(file.path(input, sprintf("Tahoe%d.csv", yr)),
      col_types = readr::cols(datetime = readr::col_character(), .default = readr::col_double()),
      na = c("", "NA", "NaN"), show_col_types = FALSE)
    stopifnot(!anyDuplicated(hourly$datetime))
    hourly |>
      dplyr::mutate(
        date = as.Date(substr(datetime, 1, 10)), year = lubridate::year(date),
        doy = lubridate::yday(date),
        LWNet = ifelse(dplyr::between(LWNet, -400, 100), LWNet, NA_real_),
        NSHF = SW0 + LWNet + SE + LE,
        NSHF = ifelse(abs(NSHF) <= 1500, NSHF, NA_real_)
      ) |>
      dplyr::filter(year == yr) |>
      tidyr::pivot_longer(dplyr::all_of(variables), names_to = "variable", values_to = "value") |>
      dplyr::summarise(hours = sum(is.finite(value)),
                       value = if (hours >= 18) mean(value[is.finite(value)]) else NA_real_,
                       .by = c(year, date, doy, variable))
  })
  # The reference document aligns by ordinal day, including in leap years.
  climatology <- daily |>
    dplyr::filter(year %in% reference, is.finite(value)) |>
    dplyr::summarise(reference_n = dplyr::n(), reference_years = paste(year, collapse = ","),
                     clim_mean = mean(value), clim_lo = min(value), clim_hi = max(value),
                     .by = c(variable, doy))
  smoke <- readr::read_csv(file.path(input, "smoke.csv"), show_col_types = FALSE,
                           na = c("", "NA", "NaN")) |>
    dplyr::select(date, PM25)
  stopifnot(!anyDuplicated(smoke$date))
  plot_data <- tidyr::crossing(date = seq(as.Date("2021-01-01"), as.Date("2021-12-31"), by = "day"),
                               variable = variables) |>
    dplyr::mutate(doy = lubridate::yday(date)) |>
    dplyr::left_join(daily |> dplyr::filter(year == 2021L) |> dplyr::select(-year),
                     by = c("date", "doy", "variable")) |>
    dplyr::left_join(climatology, by = c("doy", "variable")) |>
    dplyr::left_join(smoke, by = "date") |>
    dplyr::mutate(smoke_day = PM25 > 33)
  list(plot_data = plot_data, daily = daily, reference = reference)
}

# Compare the same seven ordinal days in every year, using 2021 Monday-Sunday
# weeks. Each eligible year contributes one complete weekly mean to the envelope.
weekly_net_heat_flux <- function(flux) {
  weekly <- flux$daily |>
    dplyr::filter(variable == "NSHF") |>
    dplyr::mutate(week_start = lubridate::floor_date(as.Date("2020-12-31") + doy,
                                                     "week", week_start = 1)) |>
    dplyr::filter(week_start >= as.Date("2021-01-01"), week_start + 6 <= as.Date("2021-12-31")) |>
    dplyr::summarise(valid_days = sum(is.finite(value)),
                     value = if (valid_days == 7L) mean(value) else NA_real_,
                     .by = c(year, week_start))
  reference <- weekly |>
    dplyr::filter(year %in% flux$reference, is.finite(value)) |>
    dplyr::summarise(reference_n = dplyr::n(), reference_years = paste(year, collapse = ","),
                     clim_mean = mean(value), clim_lo = min(value), clim_hi = max(value),
                     .by = week_start)
  tibble::tibble(week_start = seq(as.Date("2021-01-04"), as.Date("2021-12-20"), by = "week")) |>
    dplyr::left_join(weekly |> dplyr::filter(year == 2021) |> dplyr::select(-year),
                     by = "week_start") |>
    dplyr::left_join(reference, by = "week_start") |>
    dplyr::mutate(week_end = week_start + 6, date = week_start + 3,
                  valid_days = dplyr::coalesce(valid_days, 0L), units = "W m^-2")
}
