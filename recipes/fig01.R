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

ink <- "#213E4C"
ash <- "#F39451"
ash_edge <- "#773D28"
paper <- "#FFFFFF"
radius <- function(rate_mg_m2_d) 0.070 * sqrt(rate_mg_m2_d)
draw_ash <- function(x, y, rate) {
  symbols(x, y, circles = radius(rate), inches = FALSE, add = TRUE,
          bg = ash, fg = ash_edge, lwd = 0.85)
}
map_text <- function(x, y, label, adj = c(0.5, 0.5), cex = 1.13, font = 2,
                     family = "Times New Roman") {
  text(x, y, label, adj=adj, cex=cex, font=font, family=family, col="#172A32")
}
frame_col <- "#ACB8B8"
png_path <- file.path(out, "figure_1_study_sites.png")
figure_scale <- 16.5 / 17.8
ragg::agg_png(png_path, width = 16.5, height = 21.4 * figure_scale, units = "cm", res = 600,
              background = paper)
par(family = "Times New Roman", ps = 9 * figure_scale, xaxs = "i", yaxs = "i", lend = "round")
map_fig <- c(0.014, 0.986, 0.323, 0.988)
par(fig = map_fig, mar = rep(0, 4))
plot.new()
plot.window(xlim = c(-76, 24), ylim = c(-60.8, 22), asp = 1)
extent <- par("usr")
rect(extent[1], extent[3], extent[2], extent[4], col=paper, border=NA)
plot(scar_outline, add=TRUE, col="#F9DDE1", border="#B72F40", lwd=0.95)
plot(st_geometry(streams), add=TRUE, col="#94BBCA", lwd=0.52)
plot(st_geometry(lake), add=TRUE, col="#71a3f5", border="#6594A5", lwd=0.85)
centre <- st_coordinates(st_centroid(st_union(st_geometry(lake))))
map_text(centre[1], centre[2], "Lake\nTahoe", font=4, cex=1.25)
text(-29, -46, "Caldor Fire", col="#88273A", font=2, cex=1.11)
leaders <- labels
near_text <- leaders$tx + ifelse(leaders$just == 0, -0.32, 0.32)
segments(leaders$x, leaders$y, near_text, leaders$ty, col = "#FFFFFFE6", lwd = 1.45)
segments(leaders$x, leaders$y, near_text, leaders$ty, col = "#38474A", lwd = 0.48)
collectors <- filter(sites, !is.na(collector_id))
points(labels$x, labels$y, pch = 23, cex = 1, bg = ink, col = paper, lwd = 0.95)
# Keep the labels outside the circles so their areas remain easy to compare.
offsets <- tibble::tribble(
  ~collector_id, ~dx, ~dy,
  1, -4.2, 0.1,
  2, 4.4, -1.5,
  3, 4.3, 0.7,
  4, -3.2, -0.35,
  5, 2.8, 0,
  6, 2.8, 0.1,
  7, 2.8, 0,
  8, 2.8, 0.1,
  9, 0.65, 2.8,
  10, 3.1, 0.1
)
numbered <- left_join(collectors, offsets, by = "collector_id", relationship = "one-to-one") |>
  mutate(label_x = x + dx, label_y = y + dy)
segments(numbered$x, numbered$y, numbered$label_x, numbered$label_y, col="#4A4A4A", lwd=0.6)
draw_ash(collectors$x, collectors$y, collectors$dry_ash_mg_m2_d)
id_cex <- 1.16
half_width <- strwidth("10", cex=id_cex, font=2)/2 + 0.34
half_height <- strheight("10", cex=id_cex, font=2)/2 + 0.32
rect(numbered$label_x-half_width, numbered$label_y-half_height,
     numbered$label_x+half_width, numbered$label_y+half_height,
     col=paper, border="#4A4A4A", lwd=0.55)
text(numbered$label_x, numbered$label_y, numbered$collector_id, cex=id_cex, font=2, col="black")
for (j in seq_len(nrow(labels))) {
  map_text(labels$tx[j], labels$ty[j], labels$label[j], adj = c(labels$just[j], 0.5))
}
map_text(extent[1]+1, extent[4]-1, "a", adj = c(0,1), font = 2, cex = 1.25)
# Scale and north are on the locally centred metric projection.
sx <- extent[2] - 25
sy <- extent[3] + 5.1
rect(sx, sy, sx+5, sy+0.32, col = ink, border = ink, lwd = 0.65)
rect(sx+5, sy, sx+10, sy+0.32, col = paper, border = ink, lwd = 0.55)
map_text(sx+c(0,5,10), sy-0.7, c("0","5","10 km"), cex = 0.88, adj = c(0.5,1))
nx <- extent[2]-7.4
ny <- sy+0.6
for (angle in (0:3)*pi/2) {
  tip <- c(cos(angle), sin(angle))
  side <- c(-tip[2], tip[1])
  for (s in c(-1, 1)) {
    blade <- rbind(c(0,0), 0.6*s*side + 0.6*tip, 2.55*tip)
    polygon(nx+blade[,1], ny+blade[,2], col=if (s==1) ink else paper, border=ink, lwd=0.65)
  }
}
map_text(nx+c(0,3.6,0,-3.6), ny+c(3.6,0,-3.6,0), c("N","E","S","W"), font=2, cex=0.81)

# The same radius function in map coordinates gives each legend mark its correct area.
kx <- extent[1]+8
ky <- -5.4
text(kx, ky, "Dry-ash deposition", adj = 0, font = 2, cex = 1.02, col = ink)
text(kx, ky-3.0, expression(bold(mg~m^{-2}~d^{-1})), adj = 0, cex = 0.88, col = ink)
breaks <- c(25, 200, 600)
bx <- kx+c(1.4, 8.4, 16.2)
draw_ash(bx, rep(ky-7.3,3), breaks)
text(bx, ky-11.4, breaks, font = 2, cex = 0.88, col = ink)
box(col = frame_col, lwd = 0.7)

# The locator box is the projected footprint of the detailed map.
inset_crs <- 3310
boundary <- st_as_sfc(st_bbox(c(xmin=extent[1], ymin=extent[3], xmax=extent[2],
                                 ymax=extent[4]), crs=st_crs(local_crs)))
region <- st_as_sf(maps::map("state", regions = c("california","nevada","oregon","arizona",
                                                  "utah","idaho"), fill=TRUE, plot=FALSE))
region <- st_transform(region, inset_crs)
bb <- st_bbox(region[region$ID == "california", ])
par(fig = c(0.090, 0.270, 0.790, 0.949), mar = rep(0,4), new = TRUE)
plot.new()
plot.window(xlim = c(bb["xmin"]-7e4, bb["xmax"]+8e4),
            ylim = c(bb["ymin"]-5e4, bb["ymax"]+4e4), asp=1)
b <- par("usr")
rect(b[1],b[3],b[2],b[4],col="#EAF1F2",border=NA)
plot(st_geometry(region), add = TRUE,
     col = ifelse(region$ID == "california", "#E1DCCB", "#F8F7F0"), border="#95A19C", lwd=0.65)
pin <- st_transform(boundary,inset_crs)
plot(pin,add=TRUE,col=NA,border=ash_edge,lwd=1.25)
inset_text <- function(lon,lat,label) {
  pos <- st_coordinates(st_transform(st_sfc(st_point(c(lon,lat)),crs=4326),inset_crs))
  text(pos[1],pos[2],label,font=2,cex=0.98,col=ink)
}
inset_text(-120.4,36.3,"CA")
inset_text(-116.9,39.3,"NV")
box(col=frame_col,lwd=0.75)

# Give the time series more vertical space and place its label in the outer left gutter.
par(fig=c(0.014,0.659,0.010,0.309), mar=c(2.05,3.65,0.4,0.45), new=TRUE,
    mgp=c(2.0,0.38,0), tcl=-0.18, font.axis=2)
x <- as.numeric(pm_panel$date)
ymax <- ceiling(max(pm_panel$observed_ug_m3)/50)*50
plot.new()
plot.window(xlim=range(x)+c(-0.5,0.5), ylim=c(0,ymax*1.04))
dates <- function(x) as.numeric(as.Date(x))
rect(dates("2021-08-14")-0.5,0,dates("2021-10-21")+0.5,ymax*1.04,col="#F7DCD1",border=NA)
yt <- pretty(c(0,ymax), n=4)
fires <- dates(c("2021-07-04","2021-07-13"))
segments(fires, 0, fires, c(ymax*0.84,ymax*0.65), col="#725546", lty=3, lwd=1.1)
smoke_col <- "#82263F"
non_smoke_col <- "#C65B10"
# Switch styles halfway between observations. Draw each run as one path so
# the dash pattern continues across adjacent days and isolated days retain their style.
runs <- rle(pm_panel$smoke_day)
ends <- cumsum(runs$lengths)
starts <- c(1L, head(ends, -1L) + 1L)
y <- pm_panel$observed_ug_m3
for (j in seq_along(ends)) {
  idx <- starts[j]:ends[j]
  left <- starts[j] - 0.5
  right <- ends[j] + 0.5
  pos <- c(left[left >= 1], idx, right[right <= length(x)])
  lines(approx(seq_along(x), x, pos)$y, approx(seq_along(y), y, pos)$y,
        col=if (runs$values[j]) smoke_col else non_smoke_col,
        lwd=2, lty=if (runs$values[j]) "solid" else "42", lend="butt")
}
text(fires[1]-3,ymax*0.86,"Tamarack\n4 Jul",adj=1,font=2,cex=0.96,col=ink)
text(fires[2]+3,ymax*0.66,"Dixie\n13 Jul",adj=0,font=2,cex=0.96,col=ink)
text(mean(dates(c("2021-08-14","2021-10-21"))),ymax*0.98,"Caldor",font=2,cex=0.98,col=ash_edge)
months <- seq(as.Date("2021-01-01"),as.Date("2021-12-01"),by="month")
axis(1, at=as.numeric(months)+14, labels=month.abb, cex.axis=0.96, gap.axis=0.2,
     col=ink, col.axis=ink)
axis(2,at=yt[yt<=ymax],las=1,cex.axis=0.97,col=ink,col.axis=ink)
mtext(expression(bold("PM2.5"~"("*mu*g~m^{-3}*")")),side=2,line=2.35,cex=1.08,col=ink)
text(grconvertX(0.023,from="ndc",to="user"), par("usr")[4], "b", adj=c(0,1),
     xpd=NA,font=2,cex=1.25,col=ink)
par(fig=c(0.674,0.986,0.038,0.298),mar=rep(0,4),new=TRUE)
plot.new()
# Fit the north-up RGB image at its native aspect ratio.
w <- ncol(scene)
h <- nrow(scene)
view_width <- h * par("pin")[1] / par("pin")[2]
plot.window(xlim = w/2 + c(-0.5, 0.5)*view_width, ylim = c(0,h))
rasterImage(scene,0,0,w,h,interpolate=TRUE)
text(par("usr")[1]+0.03*view_width,h*0.97,"c",adj=c(0,1),font=2,col=paper,cex=1.25)
scene_credit <- "September 1, 2021\nCopernicus Sentinel-2B"
credit_x <- par("usr")[2] - 0.04 * view_width
credit_y <- h * 0.96
credit_width <- strwidth(scene_credit, cex=0.91, font=2)
credit_height <- strheight(scene_credit, cex=0.91, font=2)
rect(credit_x-credit_width-0.02*view_width, credit_y-credit_height-0.017*h,
     credit_x+0.02*view_width, credit_y+0.017*h, col="#15232BE6", border=NA)
text(credit_x, credit_y, scene_credit, adj=c(1,1), cex=0.91, font=2, col=paper)
box(lwd=0.8,col=ink)
invisible(dev.off())

writeLines(c(
  "Figure 1. Lake Tahoe study sites, daily PM2.5 and the Caldor Fire.",
  paste("a, Pink shading and red outlines show the exterior of the final 2021 Caldor Fire perimeter mapped by CAL FIRE FRAP.",
        "Blue lines show mapped perennial reaches and named inflow channels in the Lake Tahoe basin.",
        "Only the two sampled tributaries are labelled. Diamonds locate monitoring stations, including",
        "the U.S. Coast Guard station. Circle area represents mean daily dry-ash deposition (mg m^-2 d^-1) across",
        "the 26 August to 10 September collection interval at each of ten sites (Chandra et al. 2022, Table 1)."),
  paste("Collector IDs match the deposition data.",
        paste(with(arrange(buckets, collector_id), paste(collector_id, name, sep = " = ")), collapse = ", ")),
  paste("b, Daily PM2.5 in 2021 (362 Tahoe City days and three Truckee days).",
        "Solid maroon marks smoke days (NOAA HMS smoke over the lake and daily PM2.5 of at least 9.1 ug m^-3). Dashed orange marks other days.",
        "Dotted vertical lines mark the Tamarack and Dixie ignitions. Shading marks the Caldor Fire window, 14 August to 21 October."),
  paste("c, True-color Sentinel-2B image of Lake Tahoe and the Caldor Fire area on 1 September 2021 at 12:03 p.m. PDT.",
        "The north-up view spans approximately 65 km and is centered 7.5 km west of the lake centroid. It uses Level-2A true color (red, green and blue bands).",
        "Contains modified Copernicus Sentinel data (2021).",
        "Scene tiles 10SGJ and 10SGH.",
        "https://earth-search.aws.element84.com/v1/collections/sentinel-2-l2a/items/S2B_10SGJ_20210901_0_L2A",
        "https://earth-search.aws.element84.com/v1/collections/sentinel-2-l2a/items/S2B_10SGH_20210901_0_L2A"),
  "Perimeter: CAL FIRE FRAP, California Historic Fire Perimeters, FIRE_NAME=CALDOR, YEAR_=2021.",
  "https://services1.arcgis.com/jUJYIo9tSA7EHvfZ/ArcGIS/rest/services/California_Historic_Fire_Perimeters/FeatureServer/0",
  "Lake shoreline: USGS NHD, reach 16050101000339. Streams: TRPA NHD Flowline, HUC8 16050101.",
  "https://maps.trpa.org/server/rest/services/DataDownloader_SoilsandHydro/MapServer/30",
  "Station metadata: data/processed/figure_1_study_sites.csv. Fire dates: https://www.fire.ca.gov/incidents/2021"
), file.path(out, "figure_1_study_sites_caption.txt"))
