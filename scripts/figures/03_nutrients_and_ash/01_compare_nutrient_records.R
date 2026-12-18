# Compare August to October nutrient concentrations and deposition with historical observations.
suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(patchwork)
  library(scales)
  library(ragg)
})
source("scripts/shared/aesthetics.R")

NUTRI_MLTP <- file.path("data", "lake_environmental_data", "nutrients", "Tahoe_MLTP_Nutrient.csv")
DEPO_FILE <- file.path("data", "lake_environmental_data", "deposition", "WY2025_TERC_Midlake_AD_Data_FINAL_edit3.csv")
OUT_DIR <- file.path("figures", "figure_3_nutrients")
MIRROR_DIR <- file.path("figures_v2")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(MIRROR_DIR, showWarnings = FALSE, recursive = TRUE)

BASE_FAMILY <- "Times New Roman"
FIRE_YEAR <- 2021
SEASON_MONTHS <- 8:10
MAX_DEPTH_M <- 10
N_ATOMIC_MASS <- 14.0067
P_ATOMIC_MASS <- 30.973762
COL_DEP_HIST <- "#BDBDBD"
COL_DEP_2021 <- "#D55E00"
COL_LAK_2021 <- "#0072B2"
NUT_LEVELS_DEP <- c("NO3", "NH4", "TKN", "SRP", "TP")
NUT_LEVELS_LAKE <- c("NO3", "NH4", "TKN", "TRP", "THP")
NUT_LEVELS <- c("NO3", "NH4", "TKN", "SRP", "TP", "TRP", "THP")
NUT_DISPLAY <- c(
  NO3 = "NO\u2083\u207b", NH4 = "NH\u2084\u207a", TKN = "TKN", SRP = "SRP", TP = "TP",
  TRP = "TRP", THP = "THP"
)

# Lake nutrients and atmospheric deposition
lake_long <- read_csv(NUTRI_MLTP, show_col_types = FALSE) %>%
  mutate(Date = as.Date(Date), Year = year(Date), Month = month(Date)) %>%
  filter(Depth <= MAX_DEPTH_M, Month %in% SEASON_MONTHS) %>%
  select(Date, Year, Month, NO3, NH4, TRP, THP, TKN) %>%
  pivot_longer(c(NO3, NH4, TRP, THP, TKN), names_to = "nut_raw", values_to = "value") %>%
  mutate(nutrient = recode(nut_raw, TRP = "TRP", THP = "THP"),
         nutrient = factor(nutrient, levels = NUT_LEVELS_LAKE), source = "In-lake",
         period = if_else(Year == FIRE_YEAR, "2021", "Historical")) %>%
  filter(!is.na(value))

dep_raw <- read_csv(DEPO_FILE, show_col_types = FALSE) %>%
  filter(!is.na(Start_Datetime), !is.na(End_Datetime)) %>%
  mutate(Start_Date = as.Date(Start_Datetime), End_Date = as.Date(End_Datetime),
         Mid_Date = Start_Date + as.integer(End_Date - Start_Date) %/% 2L,
         Year = year(Mid_Date), Month = month(Mid_Date))

dep_long <- dep_raw %>%
  filter(Month %in% SEASON_MONTHS) %>%
  select(Date = Mid_Date, Year, Month, NO3 = NO3_Daily_Load, NH4 = NH4_Daily_Load,
         TKN = TKN_Daily_Load, SRP = SRP_Daily_Load, TP = TP_Daily_Load) %>%
  pivot_longer(c(NO3, NH4, TKN, SRP, TP), names_to = "nutrient", values_to = "value") %>%
  mutate(nutrient = factor(nutrient, levels = NUT_LEVELS_DEP), source = "Deposition",
         period = if_else(Year == FIRE_YEAR, "2021", "Historical")) %>%
  filter(!is.na(value))

box_data <- bind_rows(lake_long, dep_long)

# Adjust the 10 source-by-nutrient Wilcoxon tests using Benjamini-Hochberg.
wilcox_results <- box_data %>%
  group_by(source, nutrient) %>%
  summarise(
    n_hist = sum(period == "Historical"), n_2021 = sum(period == "2021"),
    p_val = {
      h <- value[period == "Historical"]
      f <- value[period == "2021"]
      if (length(h) >= 2 && length(f) >= 2) wilcox.test(h, f, exact = FALSE)$p.value else NA_real_
    }, .groups = "drop"
  ) %>%
  mutate(p_adj_bh = p.adjust(p_val, method = "BH"),
         sig_label = case_when(is.na(p_adj_bh) ~ "", p_adj_bh < .001 ~ "***",
                               p_adj_bh < .01 ~ "**", p_adj_bh < .05 ~ "*", TRUE ~ "ns"))

make_fold_summary <- function(data, source_name) {
  data %>%
    filter(source == source_name) %>%
    group_by(nutrient) %>%
    summarise(historical_median = median(value[period == "Historical"], na.rm = TRUE),
              historical_lo = quantile(value[period == "Historical"], .025, na.rm = TRUE),
              historical_hi = quantile(value[period == "Historical"], .975, na.rm = TRUE),
              estimate_2021 = median(value[period == "2021"], na.rm = TRUE), .groups = "drop") %>%
    left_join(wilcox_results %>% filter(source == source_name) %>%
                select(nutrient, p_val, p_adj_bh, sig_label), by = "nutrient") %>%
    mutate(fold = estimate_2021 / historical_median,
           interval_lo = historical_lo / historical_median,
           interval_hi = historical_hi / historical_median,
           nutrient = factor(nutrient, levels = if (source_name == "Deposition") NUT_LEVELS_DEP else NUT_LEVELS_LAKE))
}
dep_fold <- make_fold_summary(box_data, "Deposition")
lake_fold <- make_fold_summary(box_data, "In-lake")
safe_log2 <- function(x) log2(pmax(x, .Machine$double.eps))
