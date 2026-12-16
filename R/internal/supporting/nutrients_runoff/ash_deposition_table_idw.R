# Format Table S1 from the spatially integrated IDW ash-deposition estimates.
# The table retains the arithmetic 10-site mean for comparison and reports
# both the September 2021 mixed-layer and 150-km3 whole-lake concentration
# equivalents so that these distinct dilution assumptions are not conflated.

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

mld_source <- read_csv(
  file.path(
    PROC_DIR, "ctd", "mltp_mixed_layer_depth_density_2005_2025.csv"
  ),
  show_col_types = FALSE
) |>
  mutate(date = as.Date(date)) |>
  filter(date == MLD_DATE)

if (
  nrow(mld_source) != 1L ||
    !is.finite(mld_source$mixed_layer_depth_m[[1]]) ||
    isTRUE(mld_source$mld_censored_below_profile[[1]])
) {
  stop("Expected one resolved canonical MLTP mixed-layer depth on 2021-09-01.")
}

MLD_M <- mld_source$mixed_layer_depth_m[[1]]
MIXED_LAYER_VOLUME_L <- LAKE_AREA_M2 * MLD_M * 1000

if (!file.exists(IDW_PATH)) {
  stop(
    "Missing IDW output: ", IDW_PATH,
    ". Run R/internal/supporting/nutrients_runoff/ash_deposition_idw.R first."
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

ash_table_data <- idw_primary |>
  mutate(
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
    `10-site arithmetic mean (µg m⁻² d⁻¹)` =
      format_significant(site_mean_rate_ug_m2_d, 5),
    `IDW lake-wide mean (µg m⁻² d⁻¹)` =
      format_significant(idw_mean_rate_ug_m2_d, 5),
    `IDW total, 16 days (metric tons)` =
      format_significant(total_deposition_tons, 5),
    `MLTP mixed-layer equivalent (µg L⁻¹)` =
      format_significant(mixed_layer_concentration_ug_L, 5),
    `150-km³ whole-lake equivalent (µg L⁻¹)` =
      format_significant(whole_lake_concentration_ug_L, 5)
  )

write_tsv(
  table_display,
  file.path(OUT_DIR, paste0(TABLE_STEM, ".tsv"))
)

header <- paste(names(table_display), collapse = " | ")
separator <- paste(rep("---", ncol(table_display)), collapse = " | ")
rows <- apply(table_display, 1, paste, collapse = " | ")
caption <- paste(
  "Table S1. Arithmetic mean elemental deposition rates across 10 sampling",
  "sites, inverse-distance-weighted (IDW) lake-wide mean rates, estimated",
  "total loading to Lake Tahoe during the 16-day collection period, and",
  "corresponding mixed-layer and whole-lake concentration equivalents."
)
note <- paste(
  "Note: IDW used power 2 on a 250-m UTM grid clipped to the USGS NHD Lake",
  "Tahoe polygon; the polygon supplied spatial weights, while loads retain the",
  "fixed 490-km² manuscript area. The load and concentration columns use the",
  "IDW lake-wide mean, not the arithmetic site mean. The mixed-layer equivalent",
  paste0(
    "uses the ", format(round(MLD_M, 3), nsmall = 3),
    "-m depth observed at MLTP on 1 September 2021 (",
    format(round(MIXED_LAYER_VOLUME_L / 1e12, 3), nsmall = 3),
    " km³); the"
  ),
  "150-km³ value is a whole-lake, not a mixed-layer, dilution equivalent.",
  "Both assume complete retention and uniform mixing and do not account for",
  "solubility, bioavailability, or removal. TP is from the Scordo ash workbook",
  "field TP_Dep_Rate_ug_m2_d, not the mid-lake deposition-bucket TP series."
)

md_path <- file.path(OUT_DIR, paste0(TABLE_STEM, ".md"))
writeLines(
  c(
    caption,
    "",
    paste0("| ", header, " |"),
    paste0("| ", separator, " |"),
    paste0("| ", rows, " |"),
    "",
    note
  ),
  md_path,
  useBytes = TRUE
)

docx_path <- file.path(OUT_DIR, paste0(TABLE_STEM, ".docx"))
pandoc_status <- system2(
  "quarto",
  c("pandoc", shQuote(md_path), "--output", shQuote(docx_path))
)
if (!identical(pandoc_status, 0L) || !file.exists(docx_path)) {
  stop("Could not create the editable Word version of Table S1 with quarto pandoc.")
}

method_path <- file.path(OUT_DIR, paste0(TABLE_STEM, "_method.txt"))
writeLines(
  c(
    paste0(
      "Collection interval: ", COLLECTION_START, " to ", COLLECTION_END,
      " (", COLLECTION_DAYS, " inclusive days)"
    ),
    paste0("Lake area: ", format(LAKE_AREA_M2, scientific = FALSE), " m2"),
    paste0(
      "MLD: ", MLD_M, " m on ", MLD_DATE,
      "; density threshold = +0.1 kg m-3 relative to the complete mean density of observed 1 m bins from 1 through 5 m"
    ),
    paste0(
      "Mixed-layer volume: ",
      format(MIXED_LAYER_VOLUME_L, scientific = FALSE), " L"
    ),
    paste0(
      "Whole-lake volume: ",
      format(WHOLE_LAKE_VOLUME_L, scientific = FALSE), " L"
    ),
    paste(
      "Primary spatial method: IDW power 2; 250-m grid; UTM zone 10N;",
      "USGS NHD Lake Tahoe polygon; all 10 sites."
    ),
    paste(
      "Total deposition (metric tons) = IDW mean rate (ug m-2 d-1) *",
      "16 d * 490e6 m2 / 1e12 ug metric-ton-1."
    ),
    paste0(
      "Mixed-layer concentration (ug L-1) = total deposited mass (ug) / ",
      format(MIXED_LAYER_VOLUME_L, scientific = FALSE), " L."
    ),
    "Whole-lake concentration (ug L-1) = total deposited mass (ug) / 150e12 L.",
    paste(
      "TP source: Scordo ChemicalAshComposition_Close_Far_analysis.xlsx,",
      "Raw Selected Data sheet, TP_Dep_Rate_ug_m2_d; not the mid-lake",
      "deposition-bucket TP series."
    ),
    paste0("Numerical source: ", IDW_PATH),
    paste0("Table data: ", TABLE_DATA_PATH)
  ),
  method_path,
  useBytes = TRUE
)

message("IDW ash-deposition Table S1 written to ", OUT_DIR)
