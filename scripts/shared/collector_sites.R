# Figure 1. Study sites and Caldor perimeter, daily PM2.5 and September 1 Sentinel imagery.
# Run from the project root. Distances on the main map are in kilometres.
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
