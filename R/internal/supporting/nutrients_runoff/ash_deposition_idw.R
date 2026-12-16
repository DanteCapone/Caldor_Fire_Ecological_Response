# Estimate lake-wide elemental deposition with inverse-distance weighting (IDW).
#
# Ten shoreline collectors are projected to UTM Zone 10N. Interpolated rates
# are weighted by lake area within each grid cell to estimate the loads in Table S1.

suppressPackageStartupMessages({
  library(sf)
  library(tidyverse)
})

SITE_PATH <- file.path(
  "data", "processed",
  "ash_element_deposition_sites_2021_08_26_09_10.csv"
)
LAKE_PATH <- file.path(
  "data", "processed", "lake_tahoe_nhd_waterbody.geojson"
)
SCORDO_WORKBOOK_PATH <- file.path(
  "data", "Figure 3", "Figure 3", "Close_Far_Composition_Analysis",
  "ChemicalAshComposition_Close_Far_analysis.xlsx"
)
MLD_PATH <- file.path(
  "data", "processed", "ctd",
  "mltp_mixed_layer_depth_density_2005_2025.csv"
)
OUT_PATH <- file.path(
  "data", "processed",
  "ash_deposition_idw_equivalent_2021_08_26_09_10.csv"
)
SENSITIVITY_PATH <- file.path(
  "data", "processed",
  "ash_deposition_idw_sensitivity_2021_08_26_09_10.csv"
)
CV_PATH <- file.path(
  "data", "processed",
  "ash_deposition_idw_leave_one_out_cv_2021_08_26_09_10.csv"
)
METHOD_PATH <- file.path(
  "data", "processed", "ash_deposition_idw_method.txt"
)
FIGURE_DIR <- file.path(
  "figures", "supplemental", "ash_deposition_idw_spatial"
)
FIGURE_PDF_PATH <- file.path(
  FIGURE_DIR, "unnumbered_ash_deposition_idw_spatial.pdf"
)
FIGURE_CAPTION_PATH <- file.path(
  FIGURE_DIR, "unnumbered_ash_deposition_idw_spatial_caption.txt"
)

COLLECTION_START <- as.Date("2021-08-26")
COLLECTION_END <- as.Date("2021-09-10")
COLLECTION_DAYS <- 16
LAKE_AREA_M2 <- 490e6
MLD_DATE <- as.Date("2021-09-01")
PRIMARY_IDW_POWER <- 2
PRIMARY_GRID_M <- 250
SENSITIVITY_POWERS <- c(1, 2, 3)
SENSITIVITY_GRIDS_M <- c(100, 250, 500)
UTM_CRS <- 32610
FIGURE_WIDTH_IN <- 5
FIGURE_HEIGHT_IN <- 6
# These are continuous-tone spatial surfaces; 300 dpi is appropriate for the
# raster export, while the companion PDF preserves vector line/text elements.
FIGURE_DPI <- 300

element_columns <- c(
  TP = "TP_rate_ug_m2_d",
  Mg = "Mg_rate_ug_m2_d",
  K = "K_rate_ug_m2_d",
  Ca = "Ca_rate_ug_m2_d",
  Na = "Na_rate_ug_m2_d",
  Fe = "Fe_rate_ug_m2_d",
  Zn = "Zn_rate_ug_m2_d",
  Cu = "Cu_rate_ug_m2_d",
  Co = "Co_rate_ug_m2_d",
  Mn = "Mn_rate_ug_m2_d",
  As = "As_rate_ug_m2_d",
  Cd = "Cd_rate_ug_m2_d",
  Cr = "Cr_rate_ug_m2_d",
  Ni = "Ni_rate_ug_m2_d",
  Pb = "Pb_rate_ug_m2_d"
)

expected_manuscript_means <- c(
  TP = 3090.4, Mg = 4613.4, K = 8676.1, Ca = 36389.1,
  Na = 3362.6, Fe = 6197.7, Zn = 97.1, Cu = 19.5, Co = 3.5,
  Mn = 2187.8, As = 0.8, Cd = 0.7, Cr = 7.0, Ni = 5.8, Pb = 8.3
)

display_order <- c(
  "TP", "Mg", "K", "Ca", "Na",
  "Fe", "Mn", "Zn", "Cu", "Co",
  "As", "Cd", "Cr", "Ni", "Pb"
)

if (!file.exists(SITE_PATH)) {
  stop("Missing processed site-level elemental deposition input: ", SITE_PATH)
}
if (!file.exists(LAKE_PATH)) {
  stop(
    "Missing USGS NHD Lake Tahoe polygon: ", LAKE_PATH,
    ". See the method file/provenance notes for the query used to cache it."
  )
}
if (!file.exists(SCORDO_WORKBOOK_PATH)) {
  stop("Missing Scordo ash-composition/deposition workbook: ", SCORDO_WORKBOOK_PATH)
}
if (!file.exists(MLD_PATH)) {
  stop("Missing canonical MLTP mixed-layer-depth product: ", MLD_PATH)
}
dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)

mld_source <- read_csv(MLD_PATH, show_col_types = FALSE) |>
  mutate(date = as.Date(date)) |>
  filter(date == MLD_DATE)
if (
  nrow(mld_source) != 1L ||
    !is.finite(mld_source$mixed_layer_depth_m[[1]]) ||
    isTRUE(mld_source$mld_censored_below_profile[[1]])
) {
  stop("Expected one resolved canonical MLTP MLD on ", MLD_DATE, ".")
}
MIXED_LAYER_DEPTH_M <- mld_source$mixed_layer_depth_m[[1]]
MIXED_LAYER_VOLUME_L <- LAKE_AREA_M2 * MIXED_LAYER_DEPTH_M * 1000

sites <- read_csv(SITE_PATH, show_col_types = FALSE)
if (nrow(sites) != 10L || anyDuplicated(sites$site_id)) {
  stop("Expected exactly 10 uniquely identified deposition sites.")
}
if (any(!is.finite(as.matrix(sites[, unname(element_columns)])))) {
  stop("All site-by-element deposition rates must be finite.")
}

rate_matrix <- as.matrix(sites[, unname(element_columns)])
colnames(rate_matrix) <- names(element_columns)
site_means <- colMeans(rate_matrix)

# Verify that the processed spatial table retains the source deposition rates
# exactly. TP here is the Scordo workbook field TP_Dep_Rate_ug_m2_d; it is not
# the separate mid-lake atmospheric-deposition bucket TP time series.
scordo_raw <- readxl::read_excel(
  SCORDO_WORKBOOK_PATH, sheet = "Raw Selected Data"
) |>
  mutate(Name = as.character(Name)) |>
  arrange(match(Name, sites$site_code))

if (!identical(scordo_raw$Name, sites$site_code)) {
  stop("Scordo workbook site order/codes do not match the processed spatial table.")
}

for (element in names(element_columns)) {
  workbook_column <- paste0(element, "_Dep_Rate_ug_m2_d")
  processed_column <- element_columns[[element]]
  if (!workbook_column %in% names(scordo_raw)) {
    stop("Missing expected Scordo workbook field: ", workbook_column)
  }
  maximum_difference <- max(abs(
    as.numeric(scordo_raw[[workbook_column]]) - sites[[processed_column]]
  ))
  if (!is.finite(maximum_difference) || maximum_difference > 1e-8) {
    stop("Processed site rates do not match the Scordo workbook for ", element, ".")
  }
}

listed_element_totals <- rowSums(rate_matrix)
if (max(abs(
  listed_element_totals - sites$total_listed_elements_rate_ug_m2_d
)) > 0.02) {
  stop("Site-level listed-element totals do not match the constituent rates.")
}

# The machine-readable site table should reproduce the manuscript means to the
# precision reported in Table S1. A 0.05 tolerance also accommodates the TP
# mean of exactly 3090.35, which the manuscript reports using half-up rounding
# while R's round() uses ties-to-even.
if (any(abs(site_means - expected_manuscript_means) > 0.0500001)) {
  stop("Site-level rates do not reproduce the current Table S1 means.")
}

lake <- st_read(LAKE_PATH, quiet = TRUE) |>
  st_make_valid() |>
  st_transform(UTM_CRS) |>
  summarise(geometry = st_union(geometry))

lake_area_nhd_m2 <- as.numeric(st_area(lake))
if (!between(lake_area_nhd_m2 / 1e6, 490, 505)) {
  stop("Cached NHD polygon area is outside the expected Lake Tahoe range.")
}

sites_sf <- st_as_sf(
  sites, coords = c("longitude_deg", "latitude_deg"), crs = 4326,
  remove = FALSE
) |>
  st_transform(UTM_CRS)

site_distance_matrix_m <- units::drop_units(st_distance(sites_sf))
diag(site_distance_matrix_m) <- NA_real_

make_area_grid <- function(cell_size_m) {
  grid <- st_make_grid(lake, cellsize = cell_size_m, square = TRUE) |>
    st_as_sf()
  clipped <- suppressWarnings(st_intersection(grid, lake))
  clipped <- clipped[!st_is_empty(clipped), , drop = FALSE]
  clipped$cell_area_m2 <- as.numeric(st_area(clipped))
  clipped <- clipped[clipped$cell_area_m2 > 0, , drop = FALSE]
  prediction_points <- suppressWarnings(st_point_on_surface(clipped))
  list(cells = clipped, points = prediction_points)
}

predict_lake_mean <- function(area_grid, idw_power) {
  distances_m <- units::drop_units(st_distance(area_grid$points, sites_sf))
  if (any(distances_m <= 0)) {
    stop("A prediction point coincides with a collector; zero-distance handling is required.")
  }
  raw_weights <- distances_m^(-idw_power)
  weights <- raw_weights / rowSums(raw_weights)
  predictions <- weights %*% rate_matrix
  area_weights <- area_grid$cells$cell_area_m2 / sum(area_grid$cells$cell_area_m2)
  drop(crossprod(area_weights, predictions)) |>
    setNames(names(element_columns))
}

area_grids <- setNames(
  lapply(SENSITIVITY_GRIDS_M, make_area_grid),
  as.character(SENSITIVITY_GRIDS_M)
)

sensitivity <- tidyr::crossing(
  idw_power = SENSITIVITY_POWERS,
  grid_cell_size_m = SENSITIVITY_GRIDS_M
) |>
  mutate(
    lake_mean = map2(
      grid_cell_size_m, idw_power,
      ~ predict_lake_mean(area_grids[[as.character(.x)]], .y)
    )
  ) |>
  unnest_wider(lake_mean) |>
  pivot_longer(
    cols = all_of(names(element_columns)),
    names_to = "element", values_to = "idw_mean_rate_ug_m2_d"
  ) |>
  mutate(
    site_mean_rate_ug_m2_d = site_means[element],
    idw_to_site_mean_ratio = idw_mean_rate_ug_m2_d / site_mean_rate_ug_m2_d,
    collection_days = COLLECTION_DAYS,
    lake_area_m2 = LAKE_AREA_M2,
    mixed_layer_depth_m = MIXED_LAYER_DEPTH_M,
    mixed_layer_volume_L = MIXED_LAYER_VOLUME_L,
    areal_load_ug_m2 = idw_mean_rate_ug_m2_d * collection_days,
    total_deposition_tons = areal_load_ug_m2 * lake_area_m2 / 1e12,
    mixed_layer_concentration_ug_L =
      total_deposition_tons * 1e12 / mixed_layer_volume_L
  ) |>
  arrange(grid_cell_size_m, idw_power, match(element, names(element_columns)))

primary <- sensitivity |>
  filter(
    idw_power == PRIMARY_IDW_POWER,
    grid_cell_size_m == PRIMARY_GRID_M
  ) |>
  mutate(
    collection_start = COLLECTION_START,
    collection_end = COLLECTION_END,
    nhd_polygon_area_m2 = lake_area_nhd_m2,
    percent_change_vs_site_mean = 100 * (idw_to_site_mean_ratio - 1),
    concentration_check_ug_L = areal_load_ug_m2 /
      (mixed_layer_depth_m * 1000),
    method = "IDW over USGS NHD Lake Tahoe polygon; all 10 sites; UTM 10N"
  ) |>
  select(
    element, method, idw_power, grid_cell_size_m,
    site_mean_rate_ug_m2_d, idw_mean_rate_ug_m2_d,
    idw_to_site_mean_ratio, percent_change_vs_site_mean,
    collection_start, collection_end, collection_days,
    lake_area_m2, nhd_polygon_area_m2,
    mixed_layer_depth_m, mixed_layer_volume_L,
    areal_load_ug_m2, total_deposition_tons,
    mixed_layer_concentration_ug_L, concentration_check_ug_L
  )

# Retain the full primary prediction surface for the manuscript-facing maps.
# Each element receives its own absolute color scale because rates span more
# than five orders of magnitude among elements.
primary_area_grid <- area_grids[[as.character(PRIMARY_GRID_M)]]
primary_distances_m <- units::drop_units(st_distance(
  primary_area_grid$points, sites_sf
))
primary_raw_weights <- primary_distances_m^(-PRIMARY_IDW_POWER)
primary_weights <- primary_raw_weights / rowSums(primary_raw_weights)
primary_predictions <- primary_weights %*% rate_matrix

site_hull <- st_convex_hull(st_union(sites_sf))
lake_inside_site_hull <- suppressWarnings(st_intersection(lake, site_hull))
lake_bbox <- st_bbox(lake)

make_element_map <- function(element) {
  surface <- primary_area_grid$cells
  surface$rate_ug_m2_d <- primary_predictions[, element]

  ggplot() +
    geom_sf(
      data = surface,
      aes(fill = rate_ug_m2_d),
      color = NA,
      linewidth = 0
    ) +
    geom_sf(
      data = lake_inside_site_hull,
      fill = NA,
      color = "white",
      linewidth = 0.25,
      linetype = "22"
    ) +
    geom_sf(data = lake, fill = NA, color = "grey15", linewidth = 0.35) +
    scale_fill_viridis_c(
      option = "C",
      direction = -1,
      breaks = function(x) range(x, finite = TRUE),
      labels = scales::label_number(
        scale_cut = scales::cut_short_scale(),
        accuracy = 0.01,
        trim = TRUE
      ),
      guide = guide_colorbar(
        title.position = "top",
        title.hjust = 0.5,
        barwidth = grid::unit(20, "mm"),
        barheight = grid::unit(1.6, "mm"),
        ticks = TRUE
      )
    ) +
    coord_sf(
      xlim = c(lake_bbox[["xmin"]], lake_bbox[["xmax"]]),
      ylim = c(lake_bbox[["ymin"]], lake_bbox[["ymax"]]),
      datum = NA,
      expand = FALSE,
      clip = "on"
    ) +
    labs(
      title = element,
      fill = expression(paste(mu, "g ", m^{-2}, " ", d^{-1}))
    ) +
    theme_void(base_size = 8.5) +
    theme(
      plot.title = element_text(
        size = 9, face = "bold", hjust = 0.5, margin = margin(b = 1)
      ),
      legend.position = "bottom",
      legend.title = element_text(size = 7),
      legend.text = element_text(size = 6.5),
      legend.margin = margin(t = -2, r = 0, b = 0, l = 0),
      plot.margin = margin(2, 3, 2, 3)
    )
}

site_coordinates <- bind_cols(
  st_drop_geometry(sites_sf),
  as_tibble(st_coordinates(sites_sf), .name_repair = "minimal") |>
    setNames(c("x", "y"))
)
locator_xlim <- c(
  min(lake_bbox[["xmin"]], site_coordinates$x) - 1500,
  max(lake_bbox[["xmax"]], site_coordinates$x) + 1500
)
locator_ylim <- c(
  min(lake_bbox[["ymin"]], site_coordinates$y) - 1500,
  max(lake_bbox[["ymax"]], site_coordinates$y) + 1500
)

site_locator_map <- ggplot() +
  geom_sf(data = lake, fill = "grey92", color = "grey20", linewidth = 0.35) +
  geom_sf(
    data = lake_inside_site_hull,
    fill = NA,
    color = "grey45",
    linewidth = 0.3,
    linetype = "22"
  ) +
  geom_sf(
    data = sites_sf,
    shape = 21,
    size = 1.8,
    stroke = 0.4,
    fill = "white",
    color = "black"
  ) +
  ggrepel::geom_text_repel(
    data = site_coordinates,
    aes(x = x, y = y, label = site_code),
    size = 2.3,
    fontface = "bold",
    min.segment.length = 0,
    segment.size = 0.2,
    box.padding = 0.25,
    point.padding = 0.15,
    seed = 2021,
    max.overlaps = Inf
  ) +
  annotate(
    "text", x = Inf, y = Inf, label = "N\u2191",
    hjust = 1.15, vjust = 1.15, size = 2.4, fontface = "bold"
  ) +
  coord_sf(
    xlim = locator_xlim,
    ylim = locator_ylim,
    datum = NA,
    expand = FALSE,
    clip = "on"
  ) +
  labs(title = "Collector locations") +
  theme_void(base_size = 8.5) +
  theme(
    plot.title = element_text(
      size = 9, face = "bold", hjust = 0.5, margin = margin(b = 1)
    ),
    plot.margin = margin(2, 3, 2, 3)
  )

map_plots <- setNames(
  map(display_order, make_element_map),
  display_order
)

page_element_groups <- split(display_order, ceiling(seq_along(display_order) / 5))
page_plots <- imap(page_element_groups, function(elements, page_number) {
  patchwork::wrap_plots(
    c(map_plots[elements], list(site_locator_map)),
    ncol = 3,
    nrow = 2
  ) +
    patchwork::plot_annotation(
      title = paste0(
        "IDW-estimated elemental deposition across Lake Tahoe (",
        page_number, "/", length(page_element_groups), ")"
      ),
      subtitle = "26 August-10 September 2021; p = 2; 250-m grid",
      theme = theme(
        plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = 8, hjust = 0.5, color = "grey25"),
        plot.margin = margin(4, 4, 4, 4)
      )
    )
})

walk2(page_plots, seq_along(page_plots), function(page_plot, page_number) {
  ggsave(
    filename = file.path(
      FIGURE_DIR,
      sprintf("unnumbered_ash_deposition_idw_spatial_page%02d.png", page_number)
    ),
    plot = page_plot,
    width = FIGURE_WIDTH_IN,
    height = FIGURE_HEIGHT_IN,
    units = "in",
    dpi = FIGURE_DPI,
    bg = "white"
  )
})

grDevices::pdf(
  FIGURE_PDF_PATH,
  width = FIGURE_WIDTH_IN,
  height = FIGURE_HEIGHT_IN,
  onefile = TRUE,
  useDingbats = FALSE
)
walk(page_plots, print)
grDevices::dev.off()

writeLines(
  paste(
    "Unnumbered supplemental figure. Spatial distributions of 16-day elemental",
    "deposition rates across Lake Tahoe estimated by inverse distance weighting",
    "of the 10 Scordo ash collectors (power = 2) on a 250-m grid in UTM zone",
    "10N and clipped to the USGS National Hydrography Dataset Lake Tahoe",
    "waterbody polygon. Colors show element-specific absolute deposition rates;",
    "each panel therefore has its own scale. The locator panel on each page",
    "identifies the 10 collectors, and the dashed",
    "white line bounds the portion of the lake inside the collector convex hull",
    "(86.95% of polygon area). Areas outside that line are spatial extrapolations.",
    "IDW is descriptive and does not model wind, plume direction, topography,",
    "particle settling, solubility, retention, bioavailability, or removal."
  ),
  FIGURE_CAPTION_PATH,
  useBytes = TRUE
)

if (max(abs(
  primary$mixed_layer_concentration_ug_L - primary$concentration_check_ug_L
)) > 1e-10) {
  stop("The stated mixed-layer volume and depth-based concentration formulas disagree.")
}

# Leave-one-out prediction error quantifies whether spatial weighting improves
# prediction at omitted collectors relative to an unweighted mean of the other
# nine sites. It is diagnostic only; the primary interpolation retains p = 2.
cv_rows <- map_dfr(SENSITIVITY_POWERS, function(idw_power) {
  map_dfr(seq_len(nrow(sites)), function(held_out) {
    training <- setdiff(seq_len(nrow(sites)), held_out)
    distances <- site_distance_matrix_m[held_out, training]
    weights <- distances^(-idw_power)
    weights <- weights / sum(weights)
    idw_prediction <- drop(weights %*% rate_matrix[training, , drop = FALSE])
    mean_prediction <- colMeans(rate_matrix[training, , drop = FALSE])
    tibble(
      idw_power = idw_power,
      held_out_site_id = sites$site_id[held_out],
      held_out_site_code = sites$site_code[held_out],
      element = names(element_columns),
      observed_rate_ug_m2_d = rate_matrix[held_out, ],
      idw_predicted_rate_ug_m2_d = idw_prediction,
      other_sites_mean_predicted_rate_ug_m2_d = mean_prediction,
      idw_error_ug_m2_d = idw_prediction - rate_matrix[held_out, ],
      other_sites_mean_error_ug_m2_d = mean_prediction - rate_matrix[held_out, ]
    )
  })
})

cv_summary <- cv_rows |>
  group_by(idw_power, element) |>
  summarise(
    n_sites = n(),
    idw_rmse_ug_m2_d = sqrt(mean(idw_error_ug_m2_d^2)),
    site_mean_rmse_ug_m2_d = sqrt(mean(other_sites_mean_error_ug_m2_d^2)),
    idw_mae_ug_m2_d = mean(abs(idw_error_ug_m2_d)),
    site_mean_mae_ug_m2_d = mean(abs(other_sites_mean_error_ug_m2_d)),
    idw_to_site_mean_rmse_ratio =
      idw_rmse_ug_m2_d / site_mean_rmse_ug_m2_d,
    .groups = "drop"
  ) |>
  arrange(idw_power, match(element, names(element_columns)))

lake_area_inside_site_hull_m2 <- as.numeric(st_area(
  lake_inside_site_hull
))
lake_percent_inside_site_hull <-
  100 * lake_area_inside_site_hull_m2 / lake_area_nhd_m2

write_csv(primary, OUT_PATH)
write_csv(sensitivity, SENSITIVITY_PATH)
write_csv(cv_summary, CV_PATH)

primary_grid_area_m2 <- sum(
  area_grids[[as.character(PRIMARY_GRID_M)]]$cells$cell_area_m2
)
primary_cv <- cv_summary |>
  filter(idw_power == PRIMARY_IDW_POWER)

writeLines(
  c(
    paste0("Collection interval: ", COLLECTION_START, " to ", COLLECTION_END,
           " (", COLLECTION_DAYS, " inclusive days)"),
    "Elemental rates: Scordo ChemicalAshComposition_Close_Far_analysis.xlsx, Raw Selected Data sheet; rates are ug m-2 d-1.",
    "TP source: TP_Dep_Rate_ug_m2_d in the Scordo workbook; the mid-lake atmospheric-deposition bucket TP time series is not used.",
    "Coordinates: CollectionPointsCoordinates.xlsx from DDWEP-Model V1.0 (Zenodo DOI 10.5281/zenodo.17703857).",
    "Lake polygon: USGS NHD Waterbody - Small Scale, OBJECTID 423999, GNIS_NAME Lake Tahoe, REACHCODE 16050101000339.",
    paste0("NHD geometry area: ", format(lake_area_nhd_m2, scientific = FALSE), " m2; used for interpolation weights only."),
    paste0("Loading area retained from manuscript calculation: ", format(LAKE_AREA_M2, scientific = FALSE), " m2."),
    paste0("Primary IDW: power = ", PRIMARY_IDW_POWER, "; projected CRS EPSG:", UTM_CRS,
           "; clipped grid cell size = ", PRIMARY_GRID_M, " m; all 10 sites used."),
    paste0("Primary clipped-grid area: ", format(primary_grid_area_m2, scientific = FALSE), " m2."),
    paste0("Lake area inside the collector convex hull: ",
           format(round(lake_percent_inside_site_hull, 2), nsmall = 2), "% (",
           format(lake_area_inside_site_hull_m2, scientific = FALSE), " m2)."),
    "IDW formula at grid point x: z(x) = sum(z_i / d_i^p) / sum(1 / d_i^p), using projected Euclidean distances.",
    "Lake-wide IDW rate is the clipped-cell-area-weighted mean of the grid predictions.",
    "Total deposition (tons) = IDW rate (ug m-2 d-1) * 16 d * 490e6 m2 / 1e12 ug ton-1.",
    paste0(
      "Mixed-layer concentration (ug L-1) = total deposition (ug) / ",
      format(MIXED_LAYER_VOLUME_L, scientific = FALSE),
      " L; equivalent to areal load / (", MIXED_LAYER_DEPTH_M,
      " m * 1000 L m-3)."
    ),
    paste0(
      "MLTP MLD source: ", MLD_PATH, "; date = ", MLD_DATE,
      "; complete 1-5 m mean-density reference; +0.1 kg m-3 threshold."
    ),
    "Sensitivity outputs use powers 1, 2, and 3 and grid cells of 100, 250, and 500 m.",
    paste0("For p = 2, leave-one-out IDW RMSE was lower than the nine-site mean RMSE for ",
           sum(primary_cv$idw_to_site_mean_rmse_ratio < 1), " of ", nrow(primary_cv), " elements."),
    "Interpretation: IDW is a descriptive spatial interpolation. It does not account for wind fields, orographic deposition, solubility, bioavailability, retention, or removal.",
    paste0("Spatial figure: ", FIGURE_PDF_PATH, " and three page-specific PNG files.")
  ),
  METHOD_PATH,
  useBytes = TRUE
)

message("IDW elemental-deposition outputs written under data/processed.")
