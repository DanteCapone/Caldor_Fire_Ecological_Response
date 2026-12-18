source("scripts/tables/shoreline_deposition/01_estimate_loads.R")
# Format Table S1 from the spatially integrated IDW ash-deposition estimates.
# Both displayed mean rates use the lake-wide IDW estimate. The maximum is
# the highest observed collector rate averaged over the collection period.

suppressPackageStartupMessages({
  library(tidyverse)
})

OUT_DIR <- file.path("figures", "supplemental_final")
PROC_DIR <- file.path("data", "processed")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

COLLECTION_START <- as.Date("2021-08-26")
COLLECTION_END <- as.Date("2021-09-10")
COLLECTION_DAYS <- 16
LAKE_AREA_M2 <- 490e6
MLD_DATE <- as.Date("2021-09-01")
WHOLE_LAKE_VOLUME_L <- 150e12
IDW_PATH <- file.path(
  PROC_DIR, "ash_deposition_idw_equivalent_2021_08_26_09_10.csv"
)
TABLE_DATA_PATH <- file.path(
  PROC_DIR, "ash_deposition_table_s1_idw_2021_08_26_09_10.csv"
)
TABLE_STEM <- "Table_S1_ash_deposition_IDW"
SITE_PATH <- file.path(PROC_DIR, "ash_element_deposition_sites_2021_08_26_09_10.csv")

if (!file.exists(IDW_PATH)) {
  stop(
    "Missing IDW output: ", IDW_PATH,
    ". Check the shoreline collector, lake polygon and mixed-layer depth inputs."
  )
}

element_order <- c(
  "TP", "Mg", "K", "Ca", "Na", "Fe", "Zn", "Cu", "Co", "Mn",
  "As", "Cd", "Cr", "Ni", "Pb"
)

idw_primary <- read_csv(IDW_PATH, show_col_types = FALSE) |>
  arrange(match(element, element_order))

if (
  nrow(idw_primary) != length(element_order) ||
  !identical(idw_primary$element, element_order) ||
  any(idw_primary$idw_power != 2) ||
  any(idw_primary$grid_cell_size_m != 250)
) {
  stop("IDW primary output does not contain the expected 15 elements and method.")
}

# The IDW calculation records its resolved 1 September MLTP depth for every element.
MLD_M <- unique(idw_primary$mixed_layer_depth_m)
stopifnot(length(MLD_M) == 1, is.finite(MLD_M), MLD_M > 0)
MIXED_LAYER_VOLUME_L <- LAKE_AREA_M2 * MLD_M * 1000

sites <- read_csv(SITE_PATH, show_col_types = FALSE)
site_rates <- sites |> select(all_of(paste0(element_order, "_rate_ug_m2_d")))
stopifnot(nrow(sites) == 10L, n_distinct(sites$site_code) == 10L,
          all(is.finite(as.matrix(site_rates))),
          all(abs(colMeans(site_rates) - idw_primary$site_mean_rate_ug_m2_d) < 1e-8))

ash_table_data <- idw_primary |>
  mutate(
    idw_mean_rate_kg_ha_d = idw_mean_rate_ug_m2_d * 1e4 / 1e9,
    max_site_rate_ug_m2_d = unname(vapply(site_rates, max, numeric(1))),
    collection_days = COLLECTION_DAYS,
    lake_area_m2 = LAKE_AREA_M2,
    mld_date = MLD_DATE,
    mixed_layer_depth_m = MLD_M,
    mixed_layer_volume_L = MIXED_LAYER_VOLUME_L,
    whole_lake_volume_L = WHOLE_LAKE_VOLUME_L,
    mixed_layer_concentration_ug_L =
      total_deposition_tons * 1e12 / mixed_layer_volume_L,
    whole_lake_concentration_ug_L =
      total_deposition_tons * 1e12 / whole_lake_volume_L,
    tp_source = if_else(
      element == "TP",
      paste(
        "Scordo ChemicalAshComposition_Close_Far_analysis.xlsx,",
        "Raw Selected Data!TP_Dep_Rate_ug_m2_d"
      ),
      NA_character_
    )
  )

if (max(abs(
  ash_table_data$mixed_layer_concentration_ug_L -
    idw_primary$mixed_layer_concentration_ug_L
)) > 1e-10) {
  stop("Table S1 mixed-layer concentration does not reproduce the IDW output.")
}

write_csv(ash_table_data, TABLE_DATA_PATH)

format_significant <- function(x, digits = 4) {
  map_chr(x, ~ format(
    signif(.x, digits),
    scientific = FALSE,
    trim = TRUE,
    big.mark = ","
  ))
}

table_display <- ash_table_data |>
  transmute(
    Element = element,
    `Mean rate (µg m⁻² d⁻¹)` =
      format_significant(idw_mean_rate_ug_m2_d, 5),
    `Mean rate (kg ha⁻¹ d⁻¹)` =
      format_significant(idw_mean_rate_kg_ha_d, 5),
    `Maximum rate (µg m⁻² d⁻¹)` =
      format_significant(max_site_rate_ug_m2_d, 5),
    `Total deposition (metric tons)` =
      format_significant(total_deposition_tons, 5),
    `Added concentration (µg L⁻¹)` =
      format_significant(mixed_layer_concentration_ug_L, 5)
  )

headings <- sub(" (", "<br>(", names(table_display), fixed = TRUE)
header <- paste(headings, collapse = " | ")
separator <- paste(rep("---", ncol(table_display)), collapse = " | ")
rows <- apply(table_display, 1, paste, collapse = " | ")
tsv_header <- gsub("<br>", " ", header, fixed = TRUE, useBytes = TRUE)
writeLines(
  gsub(" | ", "\t", c(tsv_header, rows), fixed = TRUE, useBytes = TRUE),
  file.path(OUT_DIR, paste0(TABLE_STEM, ".tsv")),
  useBytes = TRUE
)
caption <- paste(
  "Table S1. Estimated elemental deposition to Lake Tahoe from ash collected",
  "at ten sites from 26 August through 10 September 2021."
)
note <- paste(
  "Both mean-rate columns give the lake-wide inverse-distance-weighted (IDW)",
  "mean in the indicated units. IDW used power 2 on a 250 m grid clipped to",
  "the lake shoreline, with each cell weighted by its lake area.",
  "The maximum is the highest measured 16-day average daily rate among the ten collectors.",
  "Total deposition applies the unrounded IDW mean to 490 km² for 16 days.",
  sprintf(paste("Added concentration assumes complete retention and uniform mixing",
                "through the %.3f m mixed layer measured at MLTP on 1 September 2021 (%.3f km³)."),
          MLD_M, MIXED_LAYER_VOLUME_L / 1e12),
  "TP denotes total phosphorus."
)
