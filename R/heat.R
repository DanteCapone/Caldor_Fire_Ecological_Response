# Hourly heat fluxes follow the collaborators' MATLAB day convention.
heat_year <- function(yr) {
  read_csv(sprintf("data/lake_environmental_data/heat_flux/Tahoe%d.csv", yr),
           show_col_types = FALSE) %>%
    mutate(day = floor(datenum + 1e-6) - 719529,
           date = as.Date(day, origin = "1970-01-01"),
           QM = if_else(abs(QM) <= 1500, QM, NA_real_),
           LWNet = if_else(between(LWNet, -400, 100), LWNet, NA_real_)) %>%
    filter(year(date) == yr) %>%
    group_by(date, doy = yday(date), year = yr) %>%
    summarise(across(c(QM, SW0, LWNet, SE, LE, AirT, SrfT, RH, WS, SWin),
                     ~ if (sum(is.finite(.x)) >= 18) mean(.x, na.rm = TRUE) else NA_real_),
              .groups = "drop")
}
ref <- map_dfr(c(2010, 2012, 2013, 2015, 2016, 2018), heat_year)
envelope <- ref %>% filter(is.finite(QM)) %>% group_by(doy) %>%
  summarise(low = min(QM), high = max(QM), avg = mean(QM))
flux <- c("QM", "SW0", "LWNet", "SE", "LE")
common <- ref %>% drop_na(all_of(flux)) %>% group_by(doy) %>%
  summarise(across(all_of(flux), mean, .names = "{.col}_ref"))
heat <- map_dfr(c(2014, 2020, 2021), heat_year) %>%
  left_join(envelope, by = "doy") %>% left_join(common, by = "doy")
budget <- function(from, to) {
  d <- heat %>% filter(between(date, as.Date(from), as.Date(to)), QM < low)
  delta <- colSums(d[flux] - d[paste0(flux, "_ref")])
  tibble(from, to, days = nrow(d), deficit_MJ_m2 = sum(d$QM - d$low) * .0864,
         dates = paste(d$date, collapse = " "), term = flux[-1], share = unname(delta[-1] / delta[1]))
}
bind_rows(budget("2014-09-01","2014-09-30"), budget("2020-08-15","2020-09-15"),
          budget("2021-08-01","2021-08-31"), budget("2021-08-14","2021-08-31")) %>%
  write_csv("figures/heat_budget.csv")
