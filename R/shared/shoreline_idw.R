# Manuscript shoreline elemental loading from the power-2 IDW surface on the clipped 250 m grid.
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
SENSITIVITY_POWERS <- PRIMARY_IDW_POWER
SENSITIVITY_GRIDS_M <- PRIMARY_GRID_M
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


write_csv(primary, OUT_PATH)
