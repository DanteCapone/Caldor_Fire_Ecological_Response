# Locate sampling stations, compile daily smoke exposure and load the satellite image.
suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
  library(readr)
})

out <- "figures_v2"
proc <- "data/processed"
start <- as.Date("2021-08-26")
end <- as.Date("2021-09-10")
report <- "Chandra et al. (2022), Tahoe Wildfire Smoke Study Final Report, Table 1, p. 14"
# First collection only. Ground ash (GA) had no collector or measured rate.
buckets <- tibble::tribble(
  ~code, ~name, ~latitude, ~longitude, ~dry_ash_mg_m2_d,
  "STB", "South Tahoe Basin",                38.8818, -120.0223, 536,
  "SLT", "South Lake Tahoe",                 38.9404, -119.9449, 694,
  "TRPA","Tahoe Regional Planning Agency",   38.9662, -119.9310, 579,
  "CR",  "Cave Rock",                        39.0309, -119.9490,  86,
  "GB",  "Glenbrook",                        39.0871, -119.9396,  68,
  "AB",  "Alibi Brewery",                    39.2470, -119.9535,  36,
  "TC",  "Tahoe City field station",         39.1850, -120.1217,  22,
  "TH",  "Tahoma",                           39.0630, -120.1285, 100,
  "RB",  "Rubicon Bay",                      39.0112, -120.1157, 121,
  "CL",  "Cascade Lake",                     38.9469, -120.0887, 164
) |>
  mutate(role = "Dry-ash collector", source = report, collection_start = start,
         collection_end = end, dry_ash_kg_ha_d = dry_ash_mg_m2_d / 100)
site_check <- read_csv(file.path(proc, "ash_element_deposition_sites_2021_08_26_09_10.csv"),
                       show_col_types = FALSE)
idx <- match(buckets$code, site_check$site_code)
stopifnot(length(idx) == 10L, !anyNA(idx), all(buckets$latitude == site_check$latitude_deg[idx]),
          all(buckets$longitude == site_check$longitude_deg[idx]))
buckets$collector_id <- site_check$site_id[idx]
stopifnot(setequal(buckets$collector_id, 1:10))

profile_source <- "https://doi.org/10.6073/pasta/8edec77ed4e8f29f29aaa1dc8a1a2ee8"
jpl <- "https://laketahoe.jpl.nasa.gov/measurements"
air <- "data/processed/tahoe_epa_pm_monitor_locations.csv (EPA AQS)"
gauges <- "https://pubs.usgs.gov/publication/sir20265063/full"
stations <- tibble::tribble(
  ~code, ~name, ~role, ~latitude, ~longitude, ~source,
  "LTP", "Lake Tahoe Profile (index station)", "Lake profile", 39.0972, -120.1550, profile_source,
  "MLTP","Mid-Lake Tahoe Profile", "Lake profile", 39.1417, -120.0153, profile_source,
  "TB1", "TB1 buoy", "Midlake deposition", 39.1553311, -120.004269, jpl,
  "USCG","U.S. Coast Guard station", "Meteorology", 39 + 10.838/60, -(120 + 7.157/60), jpl,
  "TCPM","Tahoe City (Fairway Drive)", "PM2.5", 39.166017, -120.148833, air,
  "BWC", "Blackwood Creek (10336660)", "Stream gauge", 39.1074, -120.1621, gauges,
  "UTR", "Upper Truckee River (10336610)", "Stream gauge", 38.9224, -119.9916, gauges,
  "TKPM","Truckee fire station", "PM2.5", 39.32783, -120.184592, air,
  "BLISS","D. L. Bliss State Park", "PM2.5 reference station", 38.976, -120.103506, air
)
sites <- bind_rows(stations, buckets)
write_csv(sites, file.path(proc, "figure_1_study_sites.csv"), na = "")

pm_source <- file.path(proc, "figure_5_state_space", "pm25_priority_corrected_daily.csv")
hms_source <- file.path(proc, "tahoe_hms_smoke_daily.csv")
hms <- read_csv(hms_source, show_col_types = FALSE) |>
  select(date, hms_available = file_avail, hms_over_lake = smoke_day)
pm <- read_csv(pm_source, show_col_types = FALSE) |>
  mutate(year = as.integer(format(date, "%Y")), month_day = format(date, "%m-%d"))
stopifnot(!anyDuplicated(pm$date), !anyDuplicated(hms$date))
ref <- pm |>
  filter(between(year, 2006L, 2025L), !year %in% c(2020L, 2021L),
         month_day != "02-29", is.finite(pm25_max)) |>
  group_by(month_day) |>
  summarise(reference_mean_ug_m3 = mean(pm25_max), reference_sd_ug_m3 = sd(pm25_max),
            reference_years_n = n_distinct(year), .groups = "drop") |>
  mutate(reference_minus_sd_ug_m3 = reference_mean_ug_m3 - reference_sd_ug_m3,
         reference_plus_sd_ug_m3 = reference_mean_ug_m3 + reference_sd_ug_m3)
pm_panel <- tibble::tibble(date = seq(as.Date("2021-01-01"), as.Date("2021-12-31"), by = "day")) |>
  mutate(month_day = format(date, "%m-%d")) |>
  left_join(select(pm, date, observed_ug_m3 = pm25_max, pm25_source), by = "date") |>
  left_join(ref, by = "month_day") |>
  left_join(hms, by = "date") |>
  mutate(caldor_window = between(date, as.Date("2021-08-14"), as.Date("2021-10-21")),
         smoke_day = if_else(hms_available, hms_over_lake & observed_ug_m3 >= 9.1, NA),
         hms_source = hms_source,
         ignition = case_when(date == as.Date("2021-07-04") ~ "Tamarack",
                              date == as.Date("2021-07-13") ~ "Dixie",
                              date == as.Date("2021-08-14") ~ "Caldor"),
         reference = "Calendar-day mean, 2006-2025 excluding 2020 and 2021",
         source = pm_source)
stopifnot(nrow(pm_panel) == 365L, sum(pm_panel$caldor_window) == 69L,
          all(is.finite(pm_panel$observed_ug_m3)), all(pm_panel$hms_available), !anyNA(pm_panel$smoke_day),
          all(pm_panel$reference_years_n >= 2L), all(is.finite(pm_panel$reference_sd_ug_m3)))
write_csv(pm_panel, file.path(proc, "figure_1_pm25_2021.csv"), na = "")

local_crs <- "+proj=aeqd +lat_0=39.09 +lon_0=-120.045 +datum=WGS84 +units=km +no_defs"
project_points <- function(lon, lat) {
  st_coordinates(st_transform(st_as_sf(data.frame(lon, lat), coords = c("lon", "lat"),
                                       crs = 4326), local_crs))
}
xy <- project_points(sites$longitude, sites$latitude)
sites$x <- xy[, 1]
sites$y <- xy[, 2]
lake <- st_transform(st_read(file.path(proc, "lake_tahoe_nhd_waterbody.geojson"), quiet = TRUE),
                     local_crs)
# TRPA NHD Flowline layer 30, Lake Tahoe HUC8. Include perennial reaches and
# named stream/artificial-path reaches, omitting the Truckee River outlet.
streams <- st_transform(st_read(file.path(proc, "figure_1_basin_inflows.geojson"), quiet=TRUE), local_crs)
stopifnot(all(startsWith(streams$ReachCode, "16050101")), !any(streams$GNIS_Name == "Truckee River", na.rm=TRUE))
scar <- st_transform(st_read(file.path(proc, "figure_1_caldor_perimeter.geojson"), quiet=TRUE), local_crs)
stopifnot(nrow(scar)==1L, scar$FIRE_NAME=="CALDOR", scar$YEAR_==2021)
# The multipart source contains nested shells. Dissolve them for the exterior-only display.
parts <- st_cast(st_geometry(scar), "POLYGON")
dissolved <- st_cast(st_union(st_make_valid(parts)), "POLYGON")
scar_outline <- st_sfc(lapply(dissolved, function(p) st_polygon(p[1])), crs = st_crs(scar))
scene_name <- "figure_1_sentinel2b_2021_09_01_65km.png"
scene <- as.raster(png::readPNG(file.path(proc, "satellite", scene_name)))

# Keep Truckee in the source metadata for days it supplies to the PM2.5 series.
map_stations <- filter(stations, code != "TKPM")
labels <- tibble::tribble(
  ~code, ~label, ~tx, ~ty, ~just,
  "USCG", "U.S. Coast Guard station", -11.0, 14.6, 1,
  "TCPM", "Tahoe City PM2.5", -13.7, 7.4, 1,
  "BWC", "Blackwood Creek", -14.0, 2.2, 1,
  "LTP", "LTP", -13.3, -3.0, 1,
  "TB1", "TB1", 5.2, 8.0, 0,
  "MLTP", "MLTP", 4.5, 4.8, 0,
  "BLISS", "D. L. Bliss PM2.5", -10.7, -12.0, 1,
  "UTR", "Upper Truckee River", 0.9, -19.0, 1
)
labels <- left_join(labels, sites, by = "code", relationship = "one-to-one")
stopifnot(!anyNA(labels$x), setequal(labels$code, map_stations$code))
