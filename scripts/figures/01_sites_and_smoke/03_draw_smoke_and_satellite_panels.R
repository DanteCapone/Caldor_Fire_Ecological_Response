# Add the daily PM2.5 series and the Sentinel-2B scene below the site map.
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
