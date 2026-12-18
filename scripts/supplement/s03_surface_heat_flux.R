# Figure S3. Plot the meteorological observations and heat flux components.
suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
})
source("scripts/shared/lake_heat_flux.R")
flux <- lake_heat_flux()
out <- "figures/supplemental_final/Figure_Sx_heat_flux_components"
daily <- flux$plot_data
units <- c(AirT = "deg C", RH = "%", WS = "m s^-1", SrfT = "deg C",
           SWin = "W m^-2", SW0 = "W m^-2", LWNet = "W m^-2", SE = "W m^-2",
           LE = "W m^-2", NSHF = "W m^-2")
daily |> mutate(units = unname(units[variable])) |>
  write_csv("data/processed/tahoe_heat_flux_2021_daily_reference.csv", na = "")

display_data <- filter(daily, between(date, as.Date("2021-04-01"), as.Date("2021-12-31")))
fire_bounds <- as.Date(c("2021-08-14", "2021-10-21"))
smoke <- display_data |> filter(smoke_day) |> distinct(date)
fields <- c("AirT", "SW0", "RH", "LWNet", "WS", "SE", "SrfT", "LE", "SWin", "NSHF")
labels <- c("Air temperature (\u00b0C)", "Net shortwave\n(W m\u207b\u00b2)", "Relative humidity (%)",
            "Net longwave\n(W m\u207b\u00b2)", "Wind speed (m s\u207b\u00b9)", "Sensible heat flux\n(W m\u207b\u00b2)",
            "Surface water\ntemperature (\u00b0C)", "Latent heat flux\n(W m\u207b\u00b2)",
            "Incoming shortwave\n(W m\u207b\u00b2)", "Net surface heat flux\n(W m\u207b\u00b2)")
panels <- map(seq_along(fields), function(i) {
  series <- filter(display_data, variable == fields[i])
  p <- ggplot(series, aes(date)) +
    geom_rect(data = smoke, aes(xmin = date - 0.5, xmax = date + 0.5),
              ymin = -Inf, ymax = Inf, inherit.aes = FALSE, fill = "#D1E6F4") +
    annotate("rect", xmin = fire_bounds[1], xmax = fire_bounds[2],
             ymin = -Inf, ymax = Inf, fill = "firebrick", alpha = 0.07) +
    geom_ribbon(aes(ymin = clim_lo, ymax = clim_hi), fill = "grey52", alpha = 0.24) +
    geom_line(aes(y = clim_mean), colour = "#E65100", linetype = "dashed", linewidth = 0.45) +
    geom_vline(xintercept = fire_bounds, colour = "firebrick", linetype = "solid", linewidth = 0.35) +
    geom_line(aes(y = value), colour = "#E65100", linewidth = 0.65, na.rm = TRUE) +
    scale_x_date(breaks = seq(as.Date("2021-04-01"), as.Date("2021-12-01"), by = "month"),
                 date_labels = "%b", expand = expansion(add = 0.5)) +
    labs(x = NULL, y = labels[i], tag = letters[i]) +
    theme_bw(base_size = 9, base_family = "Times New Roman") + theme(axis.title = element_text(face = "bold"), axis.text = element_text(face = "bold")) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = "grey93", linewidth = 0.22),
          axis.title.y = element_text(face = "bold", size = 9),
          axis.text = element_text(face = "bold", colour = "grey20", size = 8.5),
          plot.tag = element_text(size = 10, face = "bold", hjust = 0, vjust = 1),
          plot.margin = margin(4, 11, 3, 4),
          plot.tag.location = "panel", plot.tag.position = c(0.012, 0.985))
  if (i <= 8) p <- p + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  p
})
ggsave(paste0(out, ".png"), wrap_plots(panels, ncol = 2), width = 17.8, height = 19,
       units = "cm", dpi = 600, device = ragg::agg_png, bg = "white")
writeLines(enc2utf8(paste(
  "Figure Sx. Daily meteorology and surface heat fluxes at Lake Tahoe, 1 April through",
  "31 December 2021. The left column shows air temperature, relative humidity, wind speed,",
  "surface water temperature, and incoming shortwave radiation. The right column shows net",
  "shortwave, net longwave, sensible, latent, and net surface heat flux, respectively.",
  "Positive flux warms the lake. Solid lines show available 2021 daily means through October. Dashed lines and gray",
  "envelopes show the mean and observed range of daily means for the same day of year in",
  paste0(paste(flux$reference, collapse = ", "), "."),
  "Daily means require at least 18 valid hourly values. Light red shading and solid red lines mark the Caldor",
  "Fire window (14 August through 21 October 2021). Light blue bands mark days when daily PM\u2082.\u2085 exceeded 33 \u00b5g m\u207b\u00b3."
)), paste0(out, "_caption.txt"), useBytes = TRUE)
