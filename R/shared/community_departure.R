# Direct Bray-Curtis distance to a fixed seasonal centroid and its reference bounds.
community_seasonal_anomaly <- function(phyto, zone_label, baseline_end,
                                       excluded_baseline_years) {
  comm <- phyto %>%
    filter(zone == zone_label) %>%
    mutate(year = year(date), month = month(date)) %>%
    group_by(date, year, month, taxon) %>%
    summarise(value = sum(abundance, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = taxon, values_from = value, values_fill = 0) %>%
    arrange(date)
  if (nrow(comm) < 4) return(tibble(date = as.Date(character()), anomaly_sd = numeric(), within_envelope = logical()))

  dates <- comm$date
  years <- comm$year
  months <- comm$month
  seasons <- case_when(
    months %in% c(12L, 1L, 2L) ~ "Winter",
    months %in% 3:5 ~ "Spring",
    months %in% 6:8 ~ "Summer",
    TRUE ~ "Fall"
  )
  mat <- comm %>% select(-date, -year, -month) %>% as.matrix()
  mat <- mat[, colSums(mat) > 0, drop = FALSE]
  hell <- vegan::decostand(mat, method = "hellinger")

  # Use one fixed historical centroid and one mean/CI for each season. This
  # avoids the jagged leave-one-out reference generated when the centroid and
  # bounds were recalculated separately for every observation.
  map_dfr(unique(seasons), function(season_i) {
    hist_i <- which(
      dates <= baseline_end &
        !years %in% excluded_baseline_years &
        seasons == season_i
    )
    obs_i <- which(seasons == season_i)
    if (length(hist_i) < 2) {
      return(tibble(date = dates[obs_i], anomaly_sd = NA_real_))
    }
    centroid <- colMeans(hell[hist_i, , drop = FALSE])
    bc <- function(x) as.numeric(vegan::vegdist(rbind(x, centroid), method = "bray"))
    hist_bc <- apply(hell[hist_i, , drop = FALSE], 1, bc)
    obs_bc <- apply(hell[obs_i, , drop = FALSE], 1, bc)
    expected <- mean(hist_bc, na.rm = TRUE)
    hsd <- sd(hist_bc)
    ci_half_width <- if (
      length(hist_bc) >= 2L && is.finite(hsd)
    ) {
      qt(0.975, df = length(hist_bc) - 1L) * hsd *
        sqrt(1 + 1 / length(hist_bc))
    } else {
      NA_real_
    }
    lower_bound <- pmax(0, expected - ci_half_width)
    threshold <- expected + ci_half_width
    tibble(
      date = dates[obs_i], value = obs_bc, expected = expected,
      reference_lo = lower_bound, reference_hi = threshold, scale_sd = hsd,
      anomaly_sd = if (is.finite(hsd) && hsd > 0) {
        (obs_bc - expected) / hsd
      } else rep(NA_real_, length(obs_i)),
      reference_lo_sd = if (is.finite(hsd) && hsd > 0) {
        (lower_bound - expected) / hsd
      } else NA_real_,
      reference_hi_sd = if (is.finite(hsd) && hsd > 0) {
        (threshold - expected) / hsd
      } else NA_real_,
      within_envelope = obs_bc <= threshold,
      n_hist = length(hist_i),
      reference_method = paste0(
        "fixed season-specific pre-fire abundance centroid + ",
        "95% t prediction interval of historical Bray-Curtis distance"
      )
    )
  }) %>%
    filter(is.finite(anomaly_sd)) %>% arrange(date)
}
