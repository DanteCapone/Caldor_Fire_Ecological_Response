source("scripts/shared/collector_sites.R")
# Run from the project root. Figure 1a's site export contains the rates in Table 1 of
# https://www.tahoesciencecouncil.org/_files/ugd/c115bf_0ea7a6ff5ca4456f8ffc7a45da1fc578.pdf#page=14
suppressPackageStartupMessages(library(sf))
proc <- "data/processed"
stations <- read.csv(file.path(proc, "figure_1_study_sites.csv"))
ash <- subset(stations, role == "Dry-ash collector" &
                collection_start == "2021-08-26" & collection_end == "2021-09-10")
ash <- ash[order(ash$collector_id), ]
rates <- ash$dry_ash_mg_m2_d
stopifnot(identical(ash$collector_id, 1:10), all(is.finite(rates)), all(rates >= 0))

to_utm <- function(x) st_transform(st_as_sf(x, coords = c("longitude", "latitude"), crs = 4326), 32610)
sites <- to_utm(ash)
xy <- st_coordinates(sites)
buoy <- st_coordinates(to_utm(subset(stations, code == "TB1")))
lake <- st_transform(st_make_valid(st_read(file.path(proc, "lake_tahoe_nhd_waterbody.geojson"),
                                           quiet = TRUE)), 32610)
lake <- st_union(st_geometry(lake))
streams <- st_transform(st_read(file.path(proc, "figure_1_basin_inflows.geojson"), quiet = TRUE), 32610)
cell_m <- 1000
cells <- suppressWarnings(st_intersection(st_make_grid(lake, cellsize = cell_m), lake))
cells <- cells[as.numeric(st_area(cells)) > 0]
distance <- units::drop_units(st_distance(st_point_on_surface(cells), sites))
stopifnot(all(distance > 0))
weights <- distance^-2
estimated <- drop((weights / rowSums(weights)) %*% rates)
stopifnot(all(estimated >= min(rates)), all(estimated <= max(rates)))

out <- file.path("figures/supplemental_final", "Figure_Sxx_spatial_deposition_grid")
palette <- colorRampPalette(c("#FBE9AA", "#F6BA59", "#EB802D", "#B63D2B", "#701631"))(256)
maximum <- ceiling(max(rates) / 100) * 100
colour <- function(x) palette[1 + round(255 * x / maximum)]
radius <- function(rate) 45 * sqrt(rate)
bb <- st_bbox(lake)
xlim <- range(c(bb[c("xmin","xmax")], xy[,1])) + c(-4000, 4000)
ylim <- range(c(bb[c("ymin","ymax")], xy[,2])) + c(-2500, 2200)

ragg::agg_png(paste0(out, ".png"), width = 180, height = 206, units = "mm",
              res = 600, pointsize = 16, background = "white")
layout(matrix(1:2), heights = c(1, .15))
draw_map <- function() {
  par(family = "Times New Roman", cex = 1, xaxs = "i", yaxs = "i",
      mar = c(.1, .25, 1.5, .25))
  plot.new()
  plot.window(xlim, ylim, asp = 1)
  u <- par("usr")
  title(main = "26 August\u201310 September 2021", line = .15, cex.main = 1.15)
  plot(st_geometry(streams), add = TRUE, col = "#ADBDC5", lwd = .55)
  plot(cells, add = TRUE, col = colour(estimated),
       border = "#A89C89", lwd = .38)
  plot(lake, add = TRUE, col = NA, border = "#586A73", lwd = 1)
  # Use the grid origin even for shore collectors on land.
  origin <- as.numeric(bb[c("xmin", "ymin")])
  corner <- sweep(floor(sweep(xy, 2, origin, "-") / cell_m) * cell_m, 2, origin, "+")
  rect(corner[,1], corner[,2], corner[,1]+cell_m, corner[,2]+cell_m,
       col = colour(rates), border = "#A89C89", lwd = .38)
  offset_x <- c(-1.9, 2.0, 2.0,-1.7,1.7,-1.7,1.7,-1.7,-1.7,1.7) * 1000
  offset_y <- c(0,-.8,.6,-.5,0,0,0,0,.6,.4) * 1000
  lx <- xy[,1] + offset_x * 1.35
  ly <- xy[,2] + offset_y * 1.35
  segments(xy[,1], xy[,2], lx, ly, col = "#66574F", lwd = .7)
  symbols(xy[,1], xy[,2], circles = radius(rates), inches = FALSE,
          add = TRUE, bg = colour(rates), fg = "#773D28", lwd = .95)
  hw <- strwidth("10",font=2)/2 + 170
  hh <- strheight("10",font=2)/2 + 130
  rect(lx-hw, ly-hh, lx+hw, ly+hh, col="white", border="#65584F", lwd=.65)
  text(lx, ly, ash$collector_id, font=2)
  points(buoy, pch = 23, bg = "white", cex = 1.25)
  text(buoy, "TB1", pos = 4, offset = .45)
  sx <- u[1]+1300
  sy <- u[3]+1300
  segments(sx,sy,sx+5000,sy,lwd=2)
  text(sx+2500,sy,"5 km",pos=3)
}

draw_colour_bar <- function() {
  par(family = "Times New Roman", cex = 1, mar = c(0,.5,0,.5))
  plot.new()
  plot.window(c(-.05,1.05), c(0,1))
  text(.5,.81,expression(bold("Dry ash deposition (mg "*m^{-2}~d^{-1}*")")))
  edges <- seq(0,1,length.out=257)
  rect(head(edges,-1),.38,tail(edges,-1),.58,col=palette,border=NA)
  ticks <- seq(0, maximum, by = 100)
  text(ticks/maximum,.18,ticks, font = 2)
}
draw_map()
draw_colour_bar()
dev.off()
