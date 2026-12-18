# Shared native observations and monthly references for the two historical context figures.
LEPTO_DEPTH_COLS <- c("0-40 m" = "#1B9E77", "60-105 m" = "#0072B2")
drivers_native <- read_csv(
  required_file(file.path(processed_dir, "physical_drivers_compiled.csv")),
  show_col_types = FALSE
) %>%
  mutate(date = as.Date(date))

mixed_layer_depth_native <- read_csv(
  required_file(file.path(
    processed_dir, "ctd", "ltp_mixed_layer_depth_density_2005_2025.csv"
  )),
  show_col_types = FALSE
) %>%
  transmute(
    date = as.Date(date), variable = "mixed_layer_depth_m",
    value = as.numeric(mixed_layer_depth_m)
  ) %>%
  filter(is.finite(value))

# LTP Secchi depth is used because the other optical and biological series on
# this figure are LTP measurements. Retain individual observations so the
# observed line and the month-specific historical reference use the same data.
secchi_native <- read_csv(
  required_file(file.path(
    project_root, "data", "lake_environmental_data", "secchi", "Secchi_LTP.csv"
  )),
  show_col_types = FALSE
) %>%
  transmute(
    date = as.Date(substr(Date_Time_Local, 1, 10)),
    variable = "secchi_depth_m",
    value = suppressWarnings(as.numeric(Secchi))
  ) %>%
  filter(!is.na(date), is.finite(value), value > 0)

# Use the same historical/recent LTP merge used by the Figure 4 workflow, but
# summarize concentration within the established biological depth zones. The
# result is a mean concentration in ug/L, not a depth-integrated areal value.
chla_source_dir <- Sys.getenv(
  "CALDOR_CHLA_SOURCE_DIR",
  unset = file.path(project_root, "data", "lake_environmental_data", "chla")
)
chl_ltp_recent <- read_csv(
  required_file(file.path(
    chla_source_dir, "Tahoe_LTP_Chl.csv"
  )),
  show_col_types = FALSE
) %>%
  transmute(
    station = "LTP", date = as.Date(Date), depth = as.numeric(Depth),
    chla_ugl = as.numeric(Chla)
  ) %>%
  filter(!is.na(date), is.finite(depth), is.finite(chla_ugl))

chl_all_raw <- tryCatch(
  read.csv(
    required_file(file.path(
      chla_source_dir, "terc_chla_all.csv"
    )),
    quote = "", stringsAsFactors = FALSE
  ),
  error = function(e) read.csv(
    required_file(file.path(
      chla_source_dir, "terc_chla_all.csv"
    )),
    quote = "", stringsAsFactors = FALSE, fill = TRUE, comment.char = ""
  )
)

chl_hist_ltp <- chl_all_raw %>%
  as_tibble() %>%
  filter(Sample_Type %in% c("FIELD", "FLDDUP"), Station_ID == "Index") %>%
  transmute(
    station = "LTP", date = as.Date(Date),
    depth = suppressWarnings(as.numeric(Depth)),
    chla_ugl = suppressWarnings(as.numeric(Chla))
  ) %>%
  filter(!is.na(date), is.finite(depth), is.finite(chla_ugl), chla_ugl > 0)

chla_zone_native <- bind_rows(
  anti_join(chl_hist_ltp, chl_ltp_recent, by = c("station", "date", "depth")),
  chl_ltp_recent
) %>%
  filter(depth >= 0, depth <= 105, chla_ugl >= 0, chla_ugl < 50) %>%
  group_by(date, depth) %>%
  summarise(chla_ugl = mean(chla_ugl, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    depth_zone = case_when(
      depth <= 40 ~ "0-40 m",
      depth >= 60 & depth <= 105 ~ "60-105 m",
      TRUE ~ NA_character_
    ),
    variable = recode(
      depth_zone,
      "0-40 m" = "chla_0_40_ugl",
      "60-105 m" = "chla_60_105_ugl"
    )
  ) %>%
  filter(!is.na(depth_zone)) %>%
  group_by(date, variable, depth_zone) %>%
  summarise(value = mean(chla_ugl, na.rm = TRUE), .groups = "drop")

supplemental_depth_native <- bind_rows(
  mixed_layer_depth_native %>% mutate(depth_zone = NA_character_),
  secchi_native %>% mutate(depth_zone = NA_character_),
  chla_zone_native
)

drivers_native <- bind_rows(
  drivers_native,
  supplemental_depth_native %>% select(date, variable, value)
)

drivers_monthly <- read_csv(
  required_file(file.path(processed_dir, "physical_drivers_monthly.csv")),
  show_col_types = FALSE
) %>%
  mutate(month_date = as.Date(month_date))

supplemental_depth_monthly <- supplemental_depth_native %>%
  mutate(year = year(date), month = month(date)) %>%
  group_by(variable, year, month) %>%
  summarise(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
  mutate(month_date = as.Date(sprintf("%04d-%02d-15", year, month)))

drivers_monthly <- bind_rows(
  drivers_monthly %>%
    filter(!variable %in% unique(supplemental_depth_monthly$variable)),
  supplemental_depth_monthly
)

lepto_monthly <- read_csv(
  required_file(file.path(
    project_root, "data", "lake_environmental_data", "phytoplankton",
    "caldor_fire_phytoplankton_LTP_2005_2025_selected_depths.csv"
  )),
  show_col_types = FALSE
) %>%
  transmute(
    date = floor_date(as.Date(date), "month") + days(14),
    depth_zone = depth_bin,
    taxon,
    value = suppressWarnings(as.numeric(abundance))
  ) %>%
  filter(
    taxon == "Leptolyngbya spp.",
    depth_zone %in% names(LEPTO_DEPTH_COLS),
    !is.na(value)
  ) %>%
  group_by(date, depth_zone) %>%
  summarise(value = mean(value, na.rm = TRUE), .groups = "drop")
