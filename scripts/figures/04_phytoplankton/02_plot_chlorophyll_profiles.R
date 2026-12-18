# Load chlorophyll data
read_chl_recent <- function(path, station_label) {
  read_csv(path, show_col_types = FALSE) %>%
    mutate(station = station_label, date = as.Date(Date),
           depth = as.numeric(Depth), chla = as.numeric(Chla)) %>%
    filter(!is.na(chla), !is.na(depth)) %>%
    select(station, date, depth, chla)
}

chl_ltp_recent <- read_chl_recent(CHL_LTP, "LTP")
chl_mltp_recent <- read_chl_recent(CHL_MLTP, "MLTP")

chl_all_raw <- tryCatch(
  read.csv(CHL_ALL, quote = "", stringsAsFactors = FALSE),
  error = function(e) read.csv(CHL_ALL, quote = "", stringsAsFactors = FALSE,
                                fill = TRUE, comment.char = "")
)

chl_all <- chl_all_raw %>%
  as_tibble() %>%
  filter(Sample_Type %in% c("FIELD","FLDDUP"),
         Station_ID  %in% c("Index", "Mid-lake")) %>%
  mutate(station = if_else(Station_ID == "Index", "LTP", "MLTP"),
         date    = as.Date(Date),
         depth   = suppressWarnings(as.numeric(Depth)),
         chla    = suppressWarnings(as.numeric(Chla))) %>%
  filter(!is.na(chla), !is.na(depth), chla > 0) %>%
  select(station, date, depth, chla)

chl_hist_only <- anti_join(chl_all, bind_rows(chl_ltp_recent, chl_mltp_recent),
                           by = c("station","date","depth"))

chl <- bind_rows(chl_hist_only, chl_ltp_recent, chl_mltp_recent) %>%
  mutate(year = year(date), month = month(date),
         month_lab  = month(date, label = TRUE, abbr = TRUE),
         month_date = floor_date(date, "month")) %>%
  filter(depth <= 150, chla < 50)

chl_ltp <- chl %>% filter(station == "LTP")
chl_mltp <- chl %>% filter(station == "MLTP")

cat("LTP Chl rows:", nrow(chl_ltp),
    "| date range:", format(range(chl_ltp$date)), "\n")
cat("MLTP Chl rows:", nrow(chl_mltp),
    "| date range:", format(range(chl_mltp$date)), "\n")

# Monthly Chl-a sums by depth zone (for secondary axis)
# Shallow: 0-40 m   |   Deep: 60-105 m
CHL_COL <- "#4CAF50"  # right-axis Chl point / axis colour

chl_shallow_ts <- chl_ltp %>%
  filter(year >= 2019, year <= 2025, depth <= 40) %>%
  group_by(month_date) %>%
  summarise(chl_mean = mean(chla, na.rm = TRUE),
            chl_sd   = sd(chla,  na.rm = TRUE),
            .groups  = "drop")

chl_deep_ts <- chl_ltp %>%
  filter(year >= 2019, year <= 2025, depth >= 60, depth <= 105) %>%
  group_by(month_date) %>%
  summarise(chl_mean = mean(chla, na.rm = TRUE),
            chl_sd   = sd(chla,  na.rm = TRUE),
            .groups  = "drop")

# Panels (a-c): Aug-Oct 2021 Chl depth profiles vs. historical
FIRE_MONTHS <- c(8L, 9L, 10L, 11L, 12L, 1L)

chl_clim_p1 <- chl_ltp %>%
  filter(month %in% FIRE_MONTHS) %>%
  mutate(target_year = if_else(month == 1L, 2022L, 2021L)) %>%
  filter(year != target_year) %>%
  group_by(month, depth) %>%
  summarise(clim_mean = mean(chla, na.rm = TRUE),
            clim_sd   = sd(chla,  na.rm = TRUE),
            clim_n    = n(), .groups = "drop") %>%
  filter(clim_n >= 3, month %in% FIRE_MONTHS)

chl_obs_p1 <- chl_ltp %>%
  filter((year == 2021 & month %in% 8:12) |
           (year == 2022 & month == 1L)) %>%
  group_by(month, depth) %>%
  summarise(obs_mean = mean(chla, na.rm = TRUE),
            obs_sd   = sd(chla,   na.rm = TRUE),
            obs_n    = n(), .groups = "drop")

stats_p1 <- chl_obs_p1 %>%
  left_join(chl_clim_p1, by = c("month","depth")) %>%
  filter(!is.na(clim_mean), !is.na(clim_sd), clim_sd > 0) %>%
  mutate(
    z_score    = (obs_mean - clim_mean) / (clim_sd / sqrt(clim_n)),
    p_approx   = 2 * pnorm(-abs(z_score)),
    sig_label  = case_when(p_approx < 0.01 ~ "**", p_approx < 0.05 ~ "*", TRUE ~ ""),
    depth_zone = factor(if_else(depth <= 40, "0-40 m", "60-105 m"),
                        levels = c("0-40 m", "60-105 m"))
  )

write_csv(
  stats_p1 %>%
    mutate(
      chlorophyll_units = "ug L^-1",
      climatology_band_definition = "+/- 1 same-month historical SD around the climatology mean"
    ),
  file.path(OUT_DIR, "figure_4_chla_profile_plot_data.csv")
)

# Test summed Chl-a in each depth bin using years as independent climatological
# replicates. Profile-panel asterisks come only from these bin-sum tests.
make_zone_sum_tests <- function(chl_df, station_type = c("LTP", "MLTP")) {
  station_type <- match.arg(station_type)
  zoned <- if (station_type == "LTP") {
    chl_df %>% mutate(depth_zone = case_when(
      depth <= 40 ~ "0-40 m",
      depth >= 60 & depth <= 105 ~ "60-105 m",
      TRUE ~ NA_character_
    ))
  } else {
    chl_df %>% mutate(depth_zone = if_else(depth <= 100, "0-100 m", ">100 m"))
  }
  profile_sums <- zoned %>%
    filter(month %in% FIRE_MONTHS, !is.na(depth_zone)) %>%
    group_by(year, month, date, depth_zone) %>%
    summarise(profile_chla_sum = sum(chla, na.rm = TRUE), .groups = "drop") %>%
    group_by(year, month, depth_zone) %>%
    summarise(chla_sum = mean(profile_chla_sum, na.rm = TRUE), .groups = "drop") %>%
    mutate(target_year = if_else(month == 1L, 2022L, 2021L))

  focal <- profile_sums %>%
    filter(year == target_year) %>%
    select(month, depth_zone, obs_sum = chla_sum)
  climatology <- profile_sums %>%
    filter(year != target_year) %>%
    group_by(month, depth_zone) %>%
    summarise(clim_sum = mean(chla_sum), clim_sd = sd(chla_sum),
              clim_n = n(), .groups = "drop")

  focal %>%
    left_join(climatology, by = c("month", "depth_zone")) %>%
    mutate(
      pred_se = clim_sd * sqrt(1 + 1 / pmax(clim_n, 1)),
      t_pred = if_else(clim_n >= 3 & is.finite(pred_se) & pred_se > 0,
                       (obs_sum - clim_sum) / pred_se, NA_real_),
      p_value = 2 * pt(-abs(t_pred), df = pmax(clim_n - 1, 1)),
      significant = !is.na(p_value) & p_value < 0.05,
      station = station_type
    )
}

# The six profile months and two LTP depth strata form one test family.
chl_zone_sum_tests_ltp <- make_zone_sum_tests(chl_ltp, "LTP") %>%
  mutate(p_adjusted_bh = p.adjust(p_value, method = "BH",
                                   n = length(FIRE_MONTHS) * 2L),
         significant = !is.na(p_adjusted_bh) & p_adjusted_bh < 0.05)
write_csv(chl_zone_sum_tests_ltp,
          file.path(OUT_DIR, "figure_4_ltp_chla_depth_bin_sum_tests.csv"))

zone_significance <- function(zone_tests_df, mon_num) {
  zone_tests_df %>%
    filter(month == mon_num, significant) %>%
    mutate(star_depth = case_when(
      depth_zone == "0-40 m" ~ 20,
      depth_zone == "60-105 m" ~ 82.5,
      depth_zone == "0-100 m" ~ 50,
      depth_zone == ">100 m" ~ 125,
      TRUE ~ NA_real_
    ))
}

# Trapezoidal integrated Chl-a for Aug/Sep/Oct 2021 vs. climatology
trap_int <- function(depth, value) {
  ord <- order(depth); d <- depth[ord]; v <- value[ord]
  ok  <- !is.na(v);    d <- d[ok];     v <- v[ok]
  if (length(d) < 2) return(NA_real_)
  sum(diff(d) * (head(v, -1) + tail(v, -1)) / 2)
}

integ_obs  <- stats_p1 %>% group_by(month) %>%
  summarise(int_obs = trap_int(depth, obs_mean), .groups = "drop")

integ_clim_yearly <- chl_ltp %>%
  filter(month %in% FIRE_MONTHS) %>%
  filter(!((month == 1L & year == 2022L) |
           (month != 1L & year == 2021L))) %>%
  group_by(year, month) %>%
  summarise(int_year = trap_int(depth, chla), .groups = "drop") %>%
  filter(!is.na(int_year))

integ_clim <- integ_clim_yearly %>%
  group_by(month) %>%
  summarise(int_clim    = mean(int_year, na.rm = TRUE),
            int_clim_sd = sd(int_year,  na.rm = TRUE),
            int_clim_n  = n(),
            .groups = "drop")

integ_p1 <- left_join(integ_obs, integ_clim, by = "month") %>%
  mutate(
    target_year = if_else(month == 1L, 2022L, 2021L),
    pred_se = int_clim_sd * sqrt(1 + 1 / pmax(int_clim_n, 1)),
    t_pred  = if_else(!is.na(pred_se) & pred_se > 0,
                      (int_obs - int_clim) / pred_se, NA_real_),
    p_pred  = 2 * pt(-abs(t_pred), df = pmax(int_clim_n - 1, 1)),
    sd_anom = if_else(!is.na(int_clim_sd) & int_clim_sd > 0,
                      (int_obs - int_clim) / int_clim_sd, NA_real_),
    p_text  = case_when(
      is.na(p_pred) ~ "p = NA",
      p_pred < 0.001 ~ "p < 0.001",
      TRUE ~ paste0("p = ", formatC(p_pred, digits = 2, format = "g"))
    ),
    narrative = sprintf(
      "2021 integrated Chl-a: %.1f mg m^-2\nhistorical same-month: %.1f +/- %.1f\nanomaly: %+.1f SD; %s",
      int_obs, int_clim, int_clim_sd, sd_anom, p_text
    )
  )

write_csv(integ_p1, file.path(OUT_DIR, "figure_4_integrated_chla_tests.csv"))

chl_theme <- theme_classic(base_size = 7, base_family = BASE_FAMILY) +
  theme(
    text             = element_text(family = BASE_FAMILY),
    axis.title       = element_text(size = 7, family = BASE_FAMILY),
    axis.text        = element_text(size = 6, family = BASE_FAMILY),
    plot.title       = element_text(face = "bold", size = 7, hjust = 0.62, family = BASE_FAMILY),
    panel.grid.major = element_line(colour = "#EBEBEB", linewidth = LO_LW_THIN),
    legend.position  = "bottom",
    legend.title     = element_text(face = "bold", size = LO_FS_LEGEND_TTL, family = BASE_FAMILY),
    legend.text      = element_text(size = 6, family = BASE_FAMILY),
    legend.key.size  = unit(1.2 * LO_FIG_SCALE, "mm"),
    legend.spacing.x = unit(0.3 * LO_FIG_SCALE, "mm"),
    legend.margin    = margin(0, 0, 0, 0, "mm"),
    axis.title.y    = element_text(margin = margin(r = -0.35, unit = "mm")),
    axis.title.x    = element_text(margin = margin(t = 0.5 * LO_FIG_SCALE, unit = "mm"))
  )

make_chl_panel <- function(mon_num, show_legend = FALSE,
                           show_y = TRUE, show_x_title = TRUE,
                           clim_df = chl_clim_p1,
                           stats_df = stats_p1,
                           zone_tests_df = chl_zone_sum_tests_ltp,
                           show_stars = TRUE,
                           line_scale = 1) {
  dat_clim <- clim_df %>% filter(month == mon_num)
  dat_obs  <- stats_df %>% filter(month == mon_num)
  marker_top <- max(c(dat_clim$clim_mean + dat_clim$clim_sd,
                      dat_obs$obs_mean), na.rm = TRUE)
  zone_stars <- zone_significance(zone_tests_df, mon_num) %>%
    mutate(marker_chla = 1.06 * marker_top)
  p <- ggplot() +
    geom_vline(xintercept = c(40, 60),
               linetype = "dashed", colour = "grey55", linewidth = LO_LW_THIN) +
    geom_ribbon(data = dat_clim,
                aes(x = depth, ymin = pmax(clim_mean - clim_sd, 0),
                    ymax = clim_mean + clim_sd),
                alpha = 0.20, fill = "#5AAE61") +
    geom_path(data = dat_clim, aes(x = depth, y = clim_mean),
              colour = "#5AAE61", linewidth = LO_LW_MID * line_scale, linetype = "dashed") +
    geom_path(data = dat_obs, aes(x = depth, y = obs_mean),
              colour = "#1B7837", linewidth = LO_LW_THICK * line_scale) +
    geom_point(data = dat_obs,
               aes(x = depth, y = obs_mean),
               colour = "#1B7837", fill = "#1B7837", shape = 21,
               size = 1.2 * LO_FIG_SCALE, stroke = 0.35 * LO_FIG_SCALE)
  if (show_stars) {
    p <- p + geom_text(
      data = zone_stars,
      aes(x = star_depth, y = marker_chla, label = "*"),
      inherit.aes = FALSE, colour = "black", fontface = "bold",
      family = BASE_FAMILY, size = 6.0 * LO_FIG_SCALE
    )
  }
  p <- p +
    scale_x_reverse(
      breaks = seq(0, 100, by = 10),
      labels = function(depth_m) if_else(depth_m %% 20 == 0, as.character(depth_m), "")
    ) +
    scale_y_continuous(limits = c(0, NA), breaks = scales::breaks_pretty(n = 2),
                       guide = guide_axis(check.overlap = TRUE),
                       expand = expansion(mult = c(0, 0.22))) +
    coord_flip(clip = "off") +
    labs(title = month.abb[mon_num],
         y     = expression("Chlorophyll-a ("*mu*"g L"^-1*")"),
         x     = "Depth (m)") +
    chl_theme +
    theme(axis.text.x = element_text(size = 6, angle = 0, hjust = 0.5,
                                     family = BASE_FAMILY),
          axis.text.y = element_text(size = 6, margin = margin(r = 0, unit = "pt")))

  p <- p + theme(legend.position = "none")
  if (!show_y)        p <- p + theme(axis.title.y = element_blank(),
                                     axis.text.y  = element_blank(),
                                     axis.ticks.y = element_blank())
  if (!show_x_title)  p <- p + theme(axis.title.x = element_blank())
  p
}

p1_aug <- make_chl_panel(8,  show_y = TRUE,  show_x_title = FALSE) + labs(tag = "a")
p1_sep <- make_chl_panel(9,  show_y = FALSE, show_x_title = FALSE) + labs(tag = "b")
p1_oct <- make_chl_panel(10, show_y = FALSE, show_x_title = TRUE)  + labs(tag = "c")
p1_nov <- make_chl_panel(11, show_y = FALSE, show_x_title = FALSE) + labs(tag = "d")
p1_dec <- make_chl_panel(12, show_y = FALSE, show_x_title = FALSE) + labs(tag = "e")
p1_jan <- make_chl_panel(1,  show_y = FALSE, show_x_title = FALSE) + labs(tag = "f")

chl_mltp_clim_p1 <- chl_mltp %>%
  filter(month %in% FIRE_MONTHS) %>%
  mutate(target_year = if_else(month == 1L, 2022L, 2021L)) %>%
  filter(year != target_year) %>%
  group_by(month, depth) %>%
  summarise(clim_mean = mean(chla, na.rm = TRUE),
            clim_sd   = sd(chla,  na.rm = TRUE),
            clim_n    = n(), .groups = "drop") %>%
  filter(clim_n >= 3, month %in% FIRE_MONTHS)

chl_mltp_obs_p1 <- chl_mltp %>%
  filter((year == 2021 & month %in% 8:12) |
           (year == 2022 & month == 1L)) %>%
  group_by(month, depth) %>%
  summarise(obs_mean = mean(chla, na.rm = TRUE),
            obs_sd   = sd(chla,   na.rm = TRUE),
            obs_n    = n(), .groups = "drop")

stats_mltp_p1 <- chl_mltp_obs_p1 %>%
  left_join(chl_mltp_clim_p1, by = c("month","depth")) %>%
  filter(!is.na(clim_mean), !is.na(clim_sd), clim_sd > 0) %>%
  mutate(
    z_score    = (obs_mean - clim_mean) / (clim_sd / sqrt(clim_n)),
    p_approx   = 2 * pnorm(-abs(z_score)),
    sig_label  = case_when(p_approx < 0.01 ~ "**", p_approx < 0.05 ~ "*", TRUE ~ ""),
    depth_zone = factor(if_else(depth <= 100, "0-100 m", ">100 m"),
                        levels = c("0-100 m", ">100 m"))
  )

chl_zone_sum_tests_mltp <- make_zone_sum_tests(chl_mltp, "MLTP")
write_csv(chl_zone_sum_tests_mltp,
          file.path(OUT_DIR, "figure_4_mltp_chla_depth_bin_sum_tests.csv"))

p_mltp_aug <- make_chl_panel(8,  show_y = TRUE,  show_x_title = FALSE,
                             clim_df = chl_mltp_clim_p1, stats_df = stats_mltp_p1,
                             zone_tests_df = chl_zone_sum_tests_mltp)
p_mltp_sep <- make_chl_panel(9,  show_y = FALSE, show_x_title = FALSE,
                             clim_df = chl_mltp_clim_p1, stats_df = stats_mltp_p1,
                             zone_tests_df = chl_zone_sum_tests_mltp)
p_mltp_oct <- make_chl_panel(10, show_y = FALSE, show_x_title = TRUE,
                             clim_df = chl_mltp_clim_p1, stats_df = stats_mltp_p1,
                             zone_tests_df = chl_zone_sum_tests_mltp)
p_mltp_nov <- make_chl_panel(11, show_y = FALSE, show_x_title = FALSE,
                             clim_df = chl_mltp_clim_p1, stats_df = stats_mltp_p1,
                             zone_tests_df = chl_zone_sum_tests_mltp)
p_mltp_dec <- make_chl_panel(12, show_y = FALSE, show_x_title = FALSE,
                             clim_df = chl_mltp_clim_p1, stats_df = stats_mltp_p1,
                             zone_tests_df = chl_zone_sum_tests_mltp)
p_mltp_jan <- make_chl_panel(1,  show_legend = TRUE, show_y = FALSE,
                             show_x_title = FALSE,
                             clim_df = chl_mltp_clim_p1, stats_df = stats_mltp_p1,
                             zone_tests_df = chl_zone_sum_tests_mltp)
