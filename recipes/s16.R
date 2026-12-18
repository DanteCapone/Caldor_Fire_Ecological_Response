# Figure S16. Share the original S10a inputs and keep the 2011-2012 focal
# years excluded from every calendar-month historical reference.
suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(patchwork)
})
project_root <- "."
processed_dir <- "data/processed"
context_2012 <- Sys.getenv("CALDOR_CONTEXT_2012") == "1"
out <- if (context_2012) "figures/supplemental_final" else "figures/supplemental_final/numbered"
figure_stem <- if (context_2012) "fig_sx" else "fig_s16"
start <- as.Date(if (context_2012) "2012-01-01" else "2011-01-01")
end <- as.Date(if (context_2012) "2012-12-31" else "2012-04-30")
required_file <- function(path) {
  if (!file.exists(path)) stop("Missing environmental context input: ", path)
  path
}
sys.source("R/internal/supporting/assembly/environmental_context_inputs.R", envir = environment())
par_audit <- read_csv("figures/supplemental_final/numbered/fig_s16_par_data.csv", show_col_types = FALSE)

mld_path <- file.path(processed_dir, "ctd", "ltp_mixed_layer_depth_density_2005_2025.csv")
mld_all <- read_csv(mld_path, show_col_types = FALSE) |>
  mutate(plotted_depth_m = coalesce(mixed_layer_depth_m, mixed_layer_depth_lower_bound_m),
         lower_bound = is.na(mixed_layer_depth_m) & is.finite(mixed_layer_depth_lower_bound_m)) |>
  arrange(date)
mld <- filter(mld_all, between(date, start, end))
if (!context_2012) {
  write_csv(mld |> mutate(source_file = mld_path), file.path(out, "fig_s16_mld_data.csv"), na = "")
}

observed <- drivers_native |>
  filter(between(date, start, end), !variable %in% c("par_1pct_depth_m", "mixed_layer_depth_m")) |>
  bind_rows(par_audit |> transmute(date, variable = "par_1pct_depth_m", value = par_depth_m),
            mld |> transmute(date, variable = "mixed_layer_depth_m", value = plotted_depth_m),
            lepto_monthly |> filter(between(date, start, end)) |>
              transmute(date, variable = "lepto", value, depth_zone)) |>
  arrange(date)
# Include observed lower bounds to represent deep winter mixing in the reference.
mld_monthly <- mld_all |>
  filter(is.finite(plotted_depth_m)) |>
  mutate(year = year(date), month = month(date)) |>
  summarise(value = mean(plotted_depth_m), n_bounds = sum(lower_bound), .by = c(year, month)) |>
  mutate(variable = "mixed_layer_depth_m")
reference <- drivers_monthly |>
  filter(variable != "mixed_layer_depth_m") |>
  bind_rows(mld_monthly) |>
  filter(!year %in% c(2011L, 2012L), is.finite(value)) |>
  summarise(n = n(), ref = mean(value), sd = sd(value), .by = c(variable, month)) |>
  mutate(halfwidth = qt(0.975, pmax(n - 1, 1)) * sd / sqrt(n),
         lo = ref - halfwidth, hi = ref + halfwidth)
mld_reference <- filter(reference, variable == "mixed_layer_depth_m") |>
  left_join(mld_monthly |> filter(!year %in% c(2011L, 2012L)) |>
              summarise(n_lower_bounds = sum(n_bounds), .by = month), by = "month") |>
  arrange(month)
stopifnot(setequal(mld_reference$month, 1:12))
if (!context_2012) write_csv(mld_reference, file.path(out, "fig_s16_mld_reference.csv"))
calendar <- tibble(date = seq(start, floor_date(end, "month"), by = "month")) |>
  mutate(month = month(date))
ref_series <- cross_join(calendar, distinct(reference, variable)) |>
  left_join(reference, by = c("variable", "month"))
depths <- c("chla_0_40_ugl" = "0-40 m", "chla_60_105_ugl" = "60-105 m")
ref_series <- mutate(ref_series, depth_zone = unname(depths[variable]))
observed <- mutate(observed, depth_zone = coalesce(depth_zone, unname(depths[variable])))
panel_ids <- list("surface_temp_c", "pm25_ugm3", "upper_truckee_discharge_cms",
                  "din_srp_inlake_molar", "par_1pct_depth_m", "secchi_depth_m",
                  "sahoo_upper_water_si_kg_m2", "mixed_layer_depth_m", names(depths), "lepto")
ylabs <- list(expression(bold(atop("Temperature", (degree*C)))),
              expression(bold(atop(PM[2.5], (mu*g~m^{-3})))),
              expression(bold(atop("Discharge", (m^3~s^{-1})))), "DIN:TRP\n(molar)",
              "1% PAR depth\n(m)", "Secchi depth\n(m)",
              expression(bold(atop("Upper-water stability", (kg~m^{-2})))), "Mixed-layer depth\n(m)",
              expression(bold(atop("Chlorophyll"~bolditalic(a), (mu*g~L^{-1})))),
              expression(bold(atop(bolditalic(Leptolyngbya), abundance~(cells~L^{-1})))))
colours <- c("#DE4E6A", "#5831B8", "#BC5090", "#1565C0", "#2E7D32", "#00838F", "#5E35B1", "#8C510A")
date_breaks <- seq(start, end, by = "2 months")
date_labels <- ifelse(month(date_breaks) == 1, format(date_breaks, "%b\n%Y"), format(date_breaks, "%b"))

panels <- map(seq_along(panel_ids), function(i) {
  ids <- panel_ids[[i]]
  obs <- filter(observed, variable %in% ids)
  ref <- filter(ref_series, variable %in% ids)
  p <- ggplot()
  if (i <= length(colours)) {
    p <- p + geom_ribbon(data = ref, aes(date, ymin = lo, ymax = hi), fill = "grey80", alpha = 0.55, na.rm = TRUE) +
      geom_line(data = ref, aes(date, ref), linetype = "dashed", colour = "grey40", linewidth = 0.53, na.rm = TRUE)
    if (ids == "mixed_layer_depth_m") {
      intervals <- mutate(mld, next_date = lead(date), next_depth = lead(plotted_depth_m),
                          bound_interval = lower_bound | lead(lower_bound)) |> filter(!is.na(next_date))
      p <- p + geom_segment(data = intervals, aes(x = date, xend = next_date, y = plotted_depth_m,
                    yend = next_depth, linetype = bound_interval), colour = colours[i], linewidth = 0.75) +
        scale_linetype_manual(values = c("FALSE" = "solid", "TRUE" = "dashed"), guide = "none") +
        geom_point(data = filter(mld, lower_bound), aes(date, plotted_depth_m),
                   shape = 25, fill = "white", colour = colours[i], size = 1.55, stroke = 0.55)
    } else {
      p <- p + geom_line(data = obs, aes(date, value), colour = colours[i], linewidth = 0.75, na.rm = TRUE)
      if (ids == "par_1pct_depth_m") {
        p <- p + geom_point(data = filter(par_audit, source == "CTD PAR fit"), aes(date, par_depth_m),
                            shape = 21, fill = "white", colour = colours[i], size = 1.3, stroke = 0.5)
      }
    }
    if (ids == "din_srp_inlake_molar") {
      p <- p + geom_hline(yintercept = 16, linetype = "dotted", linewidth = 0.55)
    }
    if (ids %in% c("par_1pct_depth_m", "secchi_depth_m", "mixed_layer_depth_m")) p <- p + scale_y_reverse()
  } else {
    if (nrow(ref)) {
      p <- p + geom_ribbon(data = ref, aes(date, ymin = lo, ymax = hi, fill = depth_zone), alpha = 0.15) +
        geom_line(data = ref, aes(date, ref, colour = depth_zone), linetype = "dashed", linewidth = 0.55) +
        scale_fill_manual(values = LEPTO_DEPTH_COLS, guide = "none")
    }
    p <- p + geom_line(data = obs, aes(date, value, colour = depth_zone), linewidth = 0.75) +
      scale_colour_manual(NULL, values = LEPTO_DEPTH_COLS, guide = if (i == 10) "legend" else "none")
    if (i == 10) {
      p <- p + if (context_2012) {
        scale_y_continuous(breaks = c(0, 2e3, 4e3, 6e3),
                           labels = expression(0, 2 %*% 10^3, 4 %*% 10^3, 6 %*% 10^3))
      } else {
        scale_y_continuous(breaks = c(0, 5e4, 1e5), labels = expression(0, 5 %*% 10^4, 10^5))
      }
    }
  }
  p <- p + scale_x_date(limits = c(start, end), breaks = date_breaks, labels = date_labels,
                        expand = expansion(mult = 0.015)) +
    labs(x = NULL, y = ylabs[[i]], tag = letters[i]) +
    theme_bw(base_size = 8, base_family = "Times New Roman") +
    theme(panel.grid.minor = element_blank(), axis.text = element_text(size = 7, colour = "black", face = "bold"),
          axis.title.y = element_text(size = 8, face = "bold"),
          plot.tag = element_text(face = "bold", size = 9, hjust = 0, vjust = 1,
                                  margin = margin(1.2, 0, 0, 1.2, unit = "mm")),
          plot.tag.location = "panel", plot.tag.position = c(0, 1), plot.margin = margin(0.5, 1, 0.5, 0.5, unit = "mm"))
  if (i <= 8) p <- p + theme(axis.ticks.x = element_blank(), axis.text.x = element_blank())
  p
})
fig <- wrap_plots(panels, ncol = 2, guides = "collect") & theme(legend.position = "bottom",
        legend.margin = margin(0, 0, 0, 0), legend.key.height = grid::unit(3, "mm"))
ggsave(file.path(out, paste0(figure_stem, ".png")), fig, width = 12.7, height = 15.24, units = "cm",
       dpi = 1200, device = ragg::agg_png, bg = "white")
writeLines(paste(
  if (context_2012) "Figure Sx. Environmental context of Leptolyngbya in 2012 at Lake Tahoe." else
    "Figure S16. Environmental context of the 2011-2012 Leptolyngbya event at Lake Tahoe.",
  if (context_2012) "January-December 2012 observations are compared with same-month historical means and" else
    "Observations from January 2011 through April 2012 are compared with same-month historical means and",
  "95% t confidence intervals excluding 2011-2012. Shallow depths are at the top of the depth panels.",
  "In (e), the green line shows 1% PAR depth. Open circles identify supplementary CTD PAR fits.",
  "The original optical estimates take precedence. Both use 4.605/Kd, positive Kd and R-squared of at least 0.90.",
  "CTD fits regress log irradiance on depth over 1 m bins from the shallowest sampled metre to the first 1%",
  "light level or thermocline (temperature change exceeding 1 degree Celsius per metre), whichever is shallower,",
  "following the depth-interval definition of Watanabe et al. (2025, doi:10.1002/lol2.70021).",
  "In (h), triangles show MLD lower bounds where the cast ended before the density threshold was crossed.",
  "Dashed brown segments connect visits involving a lower bound. The gray historical MLD curve and band use",
  "monthly means of resolved depths and measured lower bounds, so they can understate true mixing depths.",
  "Green and blue lines in (i) and (j) represent the 0-40 m and 60-105 m biological depth strata, respectively."
), file.path(out, paste0(figure_stem, "_caption.txt")))
