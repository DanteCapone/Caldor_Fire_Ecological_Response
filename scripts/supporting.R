# Numerical support for the comparisons in the text.
suppressPackageStartupMessages(library(tidyverse))
source("R/profiles.R")
source("R/smoke.R")
fire <- smoke %>% filter(between(date, as.Date("2021-08-14"), as.Date("2021-10-21")))
fire %>% summarise(days = sum(qualifies), above_35 = sum(qualifies & PM25 >= 35.5),
                   medium_heavy_only = sum(dense)) %>% write_csv("figures/fire_smoke.csv")

# S8 uses consecutive complete profiles, bridging a partial visit in July 2022.
stock <- inventory %>% filter(layer == "5–90 m", is.finite(stock), date >= as.Date("2021-04-01")) %>%
  arrange(date) %>% mutate(rate = (stock - lag(stock)) / as.numeric(date - lag(date)))
rates <- stock %>% filter(year(date) %in% 2022:2025, rate > 0)
anchor <- stock %>% filter(date == as.Date("2021-07-14"))
projection <- stock %>% filter(date >= anchor$date, date <= as.Date("2022-06-01")) %>%
  transmute(date, observed = stock, elapsed = as.numeric(date - anchor$date),
            mean_projection = anchor$stock + elapsed * mean(rates$rate),
            max_projection = anchor$stock + elapsed * max(rates$rate),
            vs_mean = observed / mean_projection, vs_max = observed / max_projection,
            stock_N_mg_m2 = bio * 330 * .094 / 1000)
write_csv(projection, "figures/projection.csv")
write_csv(rates, "figures/positive_intervals.csv")

# The August to October water comparison uses six depth samples from three dates.
d <- read_csv("figures/figure_3_nutrients/figure_3_v2_logfold_data.csv", show_col_types = FALSE)
d %>% filter(period == "2021", str_detect(metric, "DIN")) %>%
  group_by(source, metric) %>% summarise(n = n(), dates = n_distinct(Date), avg = mean(value),
                                        sd = sd(value), .groups = "drop") %>%
  write_csv("figures/molar_ratios.csv")
# Check sensitivity to the sampling unit by averaging concentrations within visit.
d %>% filter(source == "In-lake") %>% group_by(Date, metric, Month, period) %>%
  summarise(x = mean(value), .groups = "drop") %>% group_by(metric, Month) %>%
  mutate(y = log2(x / median(x[period == "Historical"]))) %>% group_by(metric) %>%
  summarise(p = wilcox.test(y[period == "2021"], y[period == "Historical"], exact = FALSE)$p.value) %>%
  mutate(q_six = p.adjust(p, "BH")) %>% write_csv("figures/water_visit_sensitivity.csv")

# Prorate the bulk loads by collection overlap. The files report g per hectare.
dep <- read_csv("data/lake_environmental_data/deposition/WY2025_TERC_Midlake_AD_Data_FINAL_edit3.csv",
                show_col_types = FALSE) %>% filter(QA_Code == "OK")
load_window <- function(begin, end) {
  dep %>% mutate(left = pmax(Start_Datetime, ymd_hm(begin)), right = pmin(End_Datetime, ymd_hm(end))) %>%
    filter(right > left) %>%
    mutate(days = as.numeric(difftime(right, left, units = "days")),
           fraction = days / as.numeric(difftime(End_Datetime, Start_Datetime, units = "days"))) %>%
    summarise(start = begin, end_exclusive = end, coverage = sum(days),
              DIN_mg_m2 = sum((NO3_Load + NH4_Load) * fraction * .1),
              TP_mg_m2 = sum(TP_Load * fraction * .1))
}
bind_rows(load_window("2021-08-14 00:00", "2021-10-22 00:00"),
          load_window("2021-08-26 00:00", "2021-09-11 00:00")) %>%
  write_csv("figures/bulk_loads.csv")

# Arithmetic site means provide a sensitivity comparison for the IDW estimates in Table S1.
read_csv("data/processed/ash_element_deposition_sites_2021_08_26_09_10.csv", show_col_types = FALSE) %>%
  select(TP_rate_ug_m2_d:Pb_rate_ug_m2_d) %>% pivot_longer(everything()) %>%
  group_by(name) %>% summarise(site_mean = mean(value), peak = max(value)) %>%
  mutate(tonnes = site_mean * 16 * 490e6 / 1e12, mixed_ug_l = site_mean * 16 / 13000) %>%
  write_csv("figures/ash_loads.csv")

# Upper Truckee loads use sample-date means and daily mean discharge.
flow <- read_csv("data/processed/usgs_tahoe_tributary_streamflow_daily_2015_2025.csv",
                 show_col_types = FALSE) %>%
  filter(site == "Upper Truckee River", between(date, as.Date("2021-10-24"), as.Date("2021-10-31")))
stopifnot(nrow(flow) == 8)
wq <- read_csv("data/processed/upper_truckee_water_quality.csv",
               col_select = c(sample_date, usgs_parameter_code, result_value, result_units,
                              sample_fraction, nondetect_flag), show_col_types = FALSE) %>%
  filter(as.integer(usgs_parameter_code) %in% c(600, 665), sample_fraction == "Unfiltered",
         tolower(result_units) == "mg/l", !coalesce(nondetect_flag, FALSE), is.finite(result_value)) %>%
  group_by(usgs_parameter_code, sample_date) %>% summarise(x = mean(result_value), .groups = "drop")
wq %>% group_by(usgs_parameter_code) %>% group_modify(function(d, key) {
  hist <- d %>% filter(year(sample_date) %in% 2000:2020, month(sample_date) %in% 10:11)
  event <- d %>% filter(between(sample_date, as.Date("2021-10-21"), as.Date("2021-10-31")))
  conc <- approx(event$sample_date, event$x, flow$date, rule = 2)$y
  tibble(mean_mg_l = mean(conc), baseline_mg_l = median(hist$x),
         load_kg = sum(conc * flow$flow_cms * 86.4),
         excess_kg = sum((conc - baseline_mg_l) * flow$flow_cms * 86.4))
}) %>% write_csv("figures/river_loads.csv")

# Historical abundance comparisons are based on depth means, not areal inventory.
taxa <- c("Dinobryon", "Synedra", "Cryptomonas", "Aulacoseira", "Gymnodinium")
complete <- profiles %>% mutate(zone = if_else(z <= 40, "upper", "lower")) %>%
  group_by(date, zone) %>% filter(n() == 3) %>% ungroup()
genus <- ltp %>% mutate(genus = word(taxon, 1)) %>% filter(genus %in% taxa) %>%
  group_by(date, z = depth_num, genus) %>% summarise(units_l = sum(abundance), .groups = "drop")
crossing(complete, genus = taxa) %>% left_join(genus, by = c("date", "z", "genus")) %>%
  group_by(zone, date, genus) %>% summarise(x = mean(replace_na(units_l, 0)), .groups = "drop") %>%
  group_by(zone, genus) %>% mutate(previous = max(x[year(date) <= 2020]), record = max(x)) %>%
  filter(between(date, as.Date("2021-10-22"), as.Date("2022-06-30"))) %>%
  slice_max(x, with_ties = FALSE) %>% mutate(fold = x / previous) %>%
  write_csv("figures/taxon_records.csv")

# S10 compares the observed post-fire months with all earlier visits in those months.
# The archived SIMPER windows end on different dates in the two layers.
ltp %>% mutate(layer = case_when(between(depth_num, 0, 40) ~ "upper",
                                 between(depth_num, 60, 105) ~ "lower")) %>%
  filter(!is.na(layer)) %>% group_by(layer, date, taxon) %>%
  summarise(x = sum(abundance, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = taxon, values_from = x, values_fill = 0) %>%
  group_by(layer) %>% group_modify(function(d, key) {
    ignition <- as.Date("2021-08-14")
    end <- as.Date(if (key$layer == "upper") "2022-03-08" else "2022-04-06")
    post <- between(d$date, ignition, end)
    pre <- d$date < ignition & month(d$date) %in% month(d$date[post])
    m <- as.matrix(select(d[pre | post, ], -date))
    h <- vegan::decostand(m, "hellinger")
    s <- vegan::simper(h, post[pre | post], permutations = 0)[[1]]
    tibble(taxon = colnames(m), n_pre = sum(pre), n_post = sum(post),
           percent = 100 * s$average / sum(s$average)) %>% arrange(desc(percent))
  }) %>% write_csv("figures/simper.csv")

# Retain the six deposition tests and their adjustment family when pooling depths.
read_csv("figures/figure_3_nutrients/figure_3_v2_mann_whitney_results.csv", show_col_types = FALSE) %>%
  left_join(read_csv("figures/water_visit_sensitivity.csv", show_col_types = FALSE),
            by = "metric") %>%
  mutate(p_visit = if_else(source == "In-lake", p, p_val), q_visit = p.adjust(p_visit, "BH")) %>%
  select(source, metric, p_val, p_adj_bh, p_visit, q_visit) %>%
  write_csv("figures/nutrient_sensitivity.csv")

# Preserve original counting units when comparing detections across years.
ltp %>% filter(str_detect(taxon, "^Leptolyngbya"), abundance > 0) %>%
  group_by(year = year(date), counting_unit) %>%
  summarise(first = min(date), last = max(date), visits = n_distinct(date), .groups = "drop") %>%
  write_csv("figures/detections.csv")

# Compare observed stocks on the peak and June survey dates.
stock %>% filter(date %in% as.Date(c("2021-11-29","2022-06-01"))) %>%
  summarise(peak = first(stock), june = last(stock), decline_percent = 100 * (1 - june / peak)) %>%
  write_csv("figures/winter_decline.csv")
