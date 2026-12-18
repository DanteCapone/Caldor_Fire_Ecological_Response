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
