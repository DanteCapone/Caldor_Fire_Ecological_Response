# The source figure uses hollow circles to flag non-QC observations. Figure 2
# excludes flagged values from trajectories; dotted bridges indicate the gap.
solidify_open_circle_layer <- function(plot) {
  for (i in seq_along(plot$layers)) {
    layer <- plot$layers[[i]]
    if (inherits(layer$geom, "GeomPoint") && identical(layer$aes_params$shape, 1)) {
      layer$aes_params$shape <- 16
      plot$layers[[i]] <- layer
    }
  }
  plot
}

# Skip flagged optical values. A dotted bridge joins the nearest accepted
# observations on either side, preserving the original QC classification.
connect_flagged_points <- function(plot) {
  flagged_idx <- which(vapply(plot$layers, function(layer)
    inherits(layer$geom, "GeomPoint") && identical(layer$aes_params$shape, 1),
    logical(1)))
  line_idx <- tail(which(vapply(plot$layers, function(layer)
    inherits(layer$geom, "GeomLine"), logical(1))), 1)
  if (!length(flagged_idx) || !length(line_idx)) return(plot)
  observed <- plot$layers[[line_idx]]$data %>%
    filter(qc_pass, is.finite(value)) %>% arrange(date)
  flagged <- plot$layers[[flagged_idx[[1]]]]$data
  if (!nrow(flagged)) return(plot)
  connections <- observed %>%
    mutate(next_date = lead(date), next_value = lead(value)) %>%
    filter(!is.na(next_date))
  connections$connection_type <- vapply(seq_len(nrow(connections)), function(i) {
    if (any(flagged$date > connections$date[i] &
            flagged$date < connections$next_date[i], na.rm = TRUE)) "dotted" else "solid"
  }, character(1))
  plot$layers[[line_idx]] <- geom_segment(
    data = connections,
    aes(x = date, y = value, xend = next_date, yend = next_value,
        linetype = connection_type),
    colour = COL_RADIATIVE, linewidth = 0.55, alpha = 0.75, na.rm = TRUE
  )
  plot + scale_linetype_identity()
}

# Match reference and observation colours; dashes identify the climatology.
style_pathway_lines <- function(plot, colour = NULL) {
  for (i in seq_along(plot$layers)) {
    layer <- plot$layers[[i]]
    if (inherits(layer$geom, "GeomLine") || inherits(layer$geom, "GeomSegment")) {
      if (!is.null(colour)) layer$aes_params$colour <- colour
      if ("clim_mean" %in% all.vars(layer$mapping$y))
        layer$aes_params$linetype <- "dashed"
    }
    if (inherits(layer$geom, "GeomText") && !is.null(layer$aes_params$size))
      layer$aes_params$size <- layer$aes_params$size + 1 / ggplot2::.pt
    plot$layers[[i]] <- layer
  }
  plot
}

p_rad_par <- connect_flagged_points(p_a) + labs(tag = "a", title = "Radiative pathway") + pathway_theme(RAD_BACK)
p_rad_uv <- connect_flagged_points(p_b) + labs(tag = "c") + pathway_theme(RAD_BACK)
p_rad_secchi <- solidify_open_circle_layer(connect_flagged_points(p_c)) + labs(tag = "e") + pathway_theme(RAD_BACK)
heat_flux <- lake_heat_flux()
weekly_heat <- weekly_net_heat_flux(heat_flux)
daily_heat <- filter(heat_flux$plot_data, variable == "NSHF")
write_csv(weekly_heat, "data/processed/tahoe_weekly_nshf_2021_reference.csv", na = "")
p_rad_heat <- ggplot(weekly_heat, aes(date)) +
  fire_layers +
  geom_ribbon(aes(ymin = clim_lo, ymax = clim_hi), fill = COL_CLIM, alpha = 0.24) +
  geom_line(aes(y = clim_mean), colour = COL_RADIATIVE, linetype = "dashed",
            linewidth = 0.46) +
  geom_line(data = daily_heat, aes(y = value), colour = COL_RADIATIVE,
            linewidth = 0.52, na.rm = TRUE) +
  year_axis + labs(tag = "g", y = "Net surface heat flux\n(W m\u207b\u00b2)") +
  base_theme + pathway_theme(RAD_BACK)
