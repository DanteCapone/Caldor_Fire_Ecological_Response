# Reproducible partial nitrogen budget for the 2021 Lake Tahoe
# Leptolyngbya bloom. Run from the project root.
#
# Scientific scope:
# - standing-stock N at the LTP station, integrated only across observed
#   fixed depths (5, 20, 40, 60, 75, and 90 m);
# - mid-lake bulk atmospheric deposition, with interval loads converted from
#   the workbook-authoritative g/ha to mg/m2;
# - a constrained comparison, not a causal attribution or closed whole-lake
#   budget.

suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(readxl)
  library(scales)
})

options(dplyr.summarise.inform = FALSE, scipen = 999)

ANALYSIS_DIR <- file.path("figures", "leptolyngbya_nitrogen_budget_2021")
OUTPUT_DIR <- file.path(ANALYSIS_DIR, "outputs")
FIGURE_DIR <- file.path(ANALYSIS_DIR, "figures")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)

FIRE_START <- as.Date("2021-08-14")
FIRE_END <- as.Date("2021-10-21")
TZ_LOCAL <- "America/Los_Angeles"
CORE_DEPTHS_M <- c(5, 20, 40, 60, 75, 90)
LAKE_AREA_M2 <- 490e6
MC_DRAWS <- 20000L
MC_SEED <- 20261027L

# Literature-based conversion inputs. The Leptolyngbya-specific density
# envelope is a measurement envelope, not a confidence interval.
DW_DENSITY_CENTRAL_FG_UM3 <- 330
DW_DENSITY_MIN_FG_UM3 <- 237.9
DW_DENSITY_MAX_FG_UM3 <- 459.2
N_FRACTION_CENTRAL <- 0.094
N_FRACTION_MIN <- 0.0919
N_FRACTION_MAX <- 0.0962

# For a source biovolume of 1 mm3/m3 (= 1e6 um3/L), the numeric dry-mass
# factor is density/1000 ug/L, and the N factor is density*N fraction/1000.
DW_FACTOR_CENTRAL <- DW_DENSITY_CENTRAL_FG_UM3 / 1000
N_FACTOR_CENTRAL <- DW_DENSITY_CENTRAL_FG_UM3 * N_FRACTION_CENTRAL / 1000
N_FACTOR_MIN <- DW_DENSITY_MIN_FG_UM3 * N_FRACTION_MIN / 1000
N_FACTOR_MAX <- DW_DENSITY_MAX_FG_UM3 * N_FRACTION_MAX / 1000
DIRECT_N_CONVERSION_UG_PER_UM3 <-
  DW_DENSITY_CENTRAL_FG_UM3 * N_FRACTION_CENTRAL * 1e-9

PROFILE_FILE <- file.path(
  "data", "processed", "leptolyngbya_smoke_amplification",
  "leptolyngbya_fixed_depth_profiles_2005_2025.csv"
)
DEPOSITION_CSV <- file.path(
  "data", "lake_environmental_data", "deposition",
  "WY2025_TERC_Midlake_AD_Data_FINAL_edit3.csv"
)
DEPOSITION_XLSX <- file.path(
  "data", "lake_environmental_data", "deposition",
  "WY2025_TERC_Midlake_AD_Data_FINAL.xlsx"
)
LAKE_N_FILE <- file.path(
  "data", "lake_environmental_data", "nutrients", "Tahoe_MLTP_Nutrient.csv"
)
LAKE_N_METADATA_FILE <- file.path(
  "data", "lake_environmental_data", "nutrients", "edi.1399.4.txt"
)
LTP_MLD_FILE <- file.path(
  "data", "processed", "ctd",
  "ltp_mixed_layer_depth_density_2005_2025.csv"
)
MLTP_MLD_FILE <- file.path(
  "data", "processed", "ctd",
  "mltp_mixed_layer_depth_density_2005_2025.csv"
)
RUNOFF_FILE <- file.path(
  "data", "processed",
  "upper_truckee_event_nutrient_flux_summary_2021_10_24_31.csv"
)

required_files <- c(
  PROFILE_FILE, DEPOSITION_CSV, DEPOSITION_XLSX, LAKE_N_FILE,
  LAKE_N_METADATA_FILE, LTP_MLD_FILE, MLTP_MLD_FILE, RUNOFF_FILE,
  file.path("R", "shared", "phytoplankton_gamm_helpers.R")
)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0) {
  stop("Missing required inputs: ", paste(missing_files, collapse = ", "))
}

write_output <- function(x, filename) {
  readr::write_csv(x, file.path(OUTPUT_DIR, filename), na = "")
}

trapz <- function(depth_m, value) {
  ord <- order(depth_m)
  x <- depth_m[ord]
  y <- value[ord]
  sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)
}

# Integrate a concentration-like profile from the surface to a requested
# bottom depth. For phytoplankton, the shallowest observation is at 5 m; the
# explicit surface-fill option holds that value constant through 0-5 m. The
# boundary value is linearly interpolated, and no value is extrapolated below
# the deepest observation.
integrate_surface_profile <- function(depth_m, value, bottom_m,
                                      hold_shallowest_to_surface = FALSE) {
  valid <- is.finite(depth_m) & is.finite(value)
  profile <- tibble(
    depth_m = as.numeric(depth_m[valid]),
    value = as.numeric(value[valid])
  ) %>%
    group_by(depth_m) %>%
    summarise(value = mean(value), .groups = "drop") %>%
    arrange(depth_m)

  if (!is.finite(bottom_m) || bottom_m <= 0 || nrow(profile) < 1) {
    return(NA_real_)
  }
  if (hold_shallowest_to_surface && min(profile$depth_m) > 0) {
    profile <- bind_rows(
      tibble(depth_m = 0, value = profile$value[[1]]), profile
    )
  }
  if (min(profile$depth_m) > 0 || bottom_m > max(profile$depth_m)) {
    return(NA_real_)
  }
  if (!any(abs(profile$depth_m - bottom_m) < 1e-10)) {
    boundary_value <- approx(
      profile$depth_m, profile$value, xout = bottom_m, rule = 1
    )$y
    profile <- bind_rows(
      profile, tibble(depth_m = bottom_m, value = boundary_value)
    ) %>%
      arrange(depth_m)
  }
  profile <- profile %>% filter(depth_m >= 0, depth_m <= bottom_m)
  if (nrow(profile) < 2 || any(!is.finite(profile$value))) {
    return(NA_real_)
  }
  trapz(profile$depth_m, profile$value)
}

profile_value_at_depth <- function(depth_m, value, target_depth_m,
                                   hold_shallowest_to_surface = FALSE) {
  valid <- is.finite(depth_m) & is.finite(value)
  profile <- tibble(
    depth_m = as.numeric(depth_m[valid]),
    value = as.numeric(value[valid])
  ) %>%
    group_by(depth_m) %>%
    summarise(value = mean(value), .groups = "drop") %>%
    arrange(depth_m)
  if (!is.finite(target_depth_m) || nrow(profile) < 1) return(NA_real_)
  if (hold_shallowest_to_surface && min(profile$depth_m) > 0) {
    profile <- bind_rows(
      tibble(depth_m = 0, value = profile$value[[1]]), profile
    )
  }
  if (target_depth_m < min(profile$depth_m) ||
      target_depth_m > max(profile$depth_m)) {
    return(NA_real_)
  }
  approx(
    profile$depth_m, profile$value, xout = target_depth_m, rule = 1
  )$y
}

overlap_days <- function(interval_start, interval_end,
                         window_start, window_end_exclusive) {
  pmax(
    0,
    as.numeric(difftime(
      pmin(interval_end, window_end_exclusive),
      pmax(interval_start, window_start),
      units = "days"
    ))
  )
}

as_local_midnight <- function(x) {
  # as.POSIXct(Date, tz=) first treats the Date as UTC and can shift the local
  # clock to the preceding afternoon. Reparse the calendar string so the
  # boundary is truly 00:00 in America/Los_Angeles.
  as.POSIXct(format(as.Date(x), "%Y-%m-%d"), tz = TZ_LOCAL)
}

quantile_or_na <- function(x, probability) {
  if (sum(is.finite(x)) == 0) return(NA_real_)
  unname(quantile(x, probability, na.rm = TRUE, type = 7))
}

# -----------------------------------------------------------------------------
# 1. Conversion assumptions and source-unit audit
# -----------------------------------------------------------------------------

deposition_workbook_raw <- suppressMessages(read_excel(
  DEPOSITION_XLSX,
  sheet = "AtmosphericDep_Monitoring",
  col_names = FALSE
))
deposition_metadata <- deposition_workbook_raw %>% slice_head(n = 12)
metadata_text <- paste(unlist(deposition_metadata), collapse = " | ")
metadata_cells <- str_trim(as.character(unlist(deposition_metadata)))
metadata_units_normalized <- str_remove_all(metadata_cells, fixed("(")) %>%
  str_remove_all(fixed(")"))
workbook_has_interval_units <- any(
  metadata_units_normalized == "g/ha", na.rm = TRUE
)
workbook_has_daily_units <- any(
  metadata_units_normalized == "g/ha/day", na.rm = TRUE
)
workbook_has_n_labels <- all(str_detect(metadata_text, c("NO3-N", "NH4-N")))

lake_n_metadata_text <- paste(
  readLines(LAKE_N_METADATA_FILE, warn = FALSE), collapse = "\n"
)
lake_metadata_has_ug_l <- str_detect(
  lake_n_metadata_text, fixed("microgramPerLiter")
)
lake_metadata_has_nox_definition <- str_detect(
  lake_n_metadata_text,
  fixed("Nitrate and Nitrite concentrations (NO2+NO3)")
)
lake_metadata_has_tkn_definition <- str_detect(
  lake_n_metadata_text, fixed("Total Kjeldahl nitrogen concentrations")
)

workbook_wy2021 <- tibble(
  water_year = suppressWarnings(as.integer(deposition_workbook_raw[[2]])),
  din_g_ha = suppressWarnings(as.numeric(deposition_workbook_raw[[3]])),
  tn_g_ha = suppressWarnings(as.numeric(deposition_workbook_raw[[4]]))
) %>%
  filter(water_year == 2021, din_g_ha > 1000, tn_g_ha > 1000) %>%
  slice_head(n = 1) %>%
  mutate(
    din_mg_m2 = din_g_ha * 0.1,
    tn_mg_m2 = tn_g_ha * 0.1
  )
if (nrow(workbook_wy2021) != 1) {
  stop("Could not identify the WY2021 annual DIN/TN summary in the workbook.")
}

conversion_assumptions <- tribble(
  ~parameter, ~central_value, ~minimum_value, ~maximum_value, ~unit,
  ~evidence_class, ~source, ~use_and_limitation,
  "Leptolyngbya dry-mass density", 330, 237.9, 459.2,
  "fg dry weight per um3 cell volume", "published culture measurement",
  "Mahlmann et al. 2008; https://doi.org/10.1080/09670260802168625",
  paste(
    "Central value is the reported Leptolyngbya foveolarum mean.",
    "Range is the Leptolyngbya measurement envelope, not a confidence interval;",
    "soil isolate, non-axenic agar culture at 18 C."
  ),
  "Cellular nitrogen fraction", 0.094, 0.0919, 0.0962,
  "g N per g dry weight", "published culture measurement",
  "Schipper et al. 2019; https://doi.org/10.1007/s10811-019-01763-3",
  paste(
    "Central value is illustrative; range spans reported temperature means.",
    "Marine Qatar strain in nutrient-replete culture, n=2 per temperature."
  ),
  "Central N conversion", DIRECT_N_CONVERSION_UG_PER_UM3,
  DW_DENSITY_MIN_FG_UM3 * N_FRACTION_MIN * 1e-9,
  DW_DENSITY_MAX_FG_UM3 * N_FRACTION_MAX * 1e-9,
  "ug N per um3 biovolume", "derived from published factors",
  "This analysis",
  "Product of dry-mass density and N fraction; linear conversion.",
  "Repository biovolume-to-N factor", N_FACTOR_CENTRAL, N_FACTOR_MIN,
  N_FACTOR_MAX, "ug N/L per (mm3 biovolume/m3), or mg N/m2 per (mm3/m2)",
  "derived unit conversion", "This analysis",
  paste(
    "1 mm3/m3 equals 1e6 um3/L. The same numeric factor applies after",
    "vertical integration because 1 ug/L times 1 m equals 1 mg/m2."
  ),
  "All-cyanobacteria density stress-test envelope", 264.8, 131.7, 459.2,
  "fg dry weight per um3 cell volume", "published cross-taxon context",
  "Mahlmann et al. 2008; https://doi.org/10.1080/09670260802168625",
  "Context only; not sampled in the primary Monte Carlo ensemble.",
  "Atmospheric interval-load conversion", 0.1, 0.1, 0.1,
  "mg/m2 per g/ha", "dimensional conversion verified from source workbook",
  "TERC MLTP atmospheric deposition workbook",
  "The stripped CSV retains g/ha values; existing mg/m2 labels are not reused.",
  "Lake area for tributary comparison", LAKE_AREA_M2, LAKE_AREA_M2,
  LAKE_AREA_M2, "m2", "existing manuscript convention",
  "Project ash-deposition workflow",
  "Used only for an explicitly labeled lake-area-equivalent runoff comparison."
)

method_assumptions <- tribble(
  ~parameter, ~central_value, ~minimum_value, ~maximum_value, ~unit,
  ~evidence_class, ~source, ~use_and_limitation,
  "Mass-balance framework", NA_real_, NA_real_, NA_real_,
  "framework only", "published conceptual framework",
  "Weis et al. 2022; https://doi.org/10.1029/2021GL097538",
  paste(
    "Anomalous biological stock is compared with independent external input",
    "and recycling. Iron-specific Fe:C, export, and regeneration parameters",
    "are not transferred to nitrogen."
  ),
  "Fire-window calendar convention", NA_real_, NA_real_, NA_real_,
  "2021-08-14 through 2021-10-21 inclusive", "project convention",
  "Caldor Fire exposure window (Materials and methods)",
  paste(
    "Implemented as true local-midnight half-open bounds; exact elapsed-time",
    "overlap is used for straddling collection intervals."
  ),
  "Biological vertical integration", NA_real_, 5, 90,
  "m observed depth", "analysis definition",
  paste(
    "R/shared/phytoplankton_gamm_helpers.R and",
    "scripts/leptolyngbya_smoke_amplification/01_prepare_data.R"
  ),
  paste(
    "Trapezoidal integration at 5, 20, 40, 60, 75, and 90 m; no",
    "extrapolation above 5 m or below 90 m."
  ),
  "Biological seasonal baseline", NA_real_, 2005, 2020,
  "year range", "analysis assumption",
  "This analysis",
  paste(
    "Median across pre-2021 year-specific same-month medians; analytical",
    "zeros retained and years weighted equally."
  ),
  "Primary atmospheric seasonal baseline", NA_real_, NA_real_, NA_real_,
  "same-calendar-month mg N/m2/day", "analysis assumption",
  "This analysis",
  paste(
    "Median of year-month rates with >=80% QA-OK coverage, excluding both",
    "2021 and 2022 so the accumulation and decline event cannot enter its",
    "own reference. All-non-2021 and pre-2021 medians are exported as",
    "sensitivities."
  ),
  "Atmospheric QA and missing-interval rule", NA_real_, NA_real_, NA_real_,
  "rule", "analysis assumption",
  "TERC workbook QA_Code and this analysis",
  paste(
    "QA_Code OK is observed. Missing/censored intervals use linear",
    "interpolation between adjacent interval-midpoint rates; observed and",
    "gap-filled coverage are reported separately."
  ),
  "Atmospheric DIN definition", NA_real_, NA_real_, NA_real_,
  "NO3-N + NH4-N", "source definition",
  paste(
    "Jassby et al. 1994; https://doi.org/10.1029/94WR00754;",
    "TERC deposition workbook"
  ),
  "Both components are already elemental N; no ion molecular conversion.",
  "Atmospheric operational total N definition", NA_real_, NA_real_, NA_real_,
  "NO3-N + TKN", "source definition",
  "TERC deposition workbook and Berry/TERC report",
  "TKN includes ammonium; NH4-N is not added a second time.",
  "Atmospheric bioavailability fraction", NA_real_, 0.25, 1,
  "fraction", "illustrative sensitivity assumption", "This analysis",
  "No Lake Tahoe event-specific bioavailability measurement was available.",
  "Atmospheric retention fraction", NA_real_, 0.25, 1,
  "fraction", "illustrative sensitivity assumption", "This analysis",
  "Represents aggregate retention after deposition; not an estimated rate.",
  "Standing-stock turnover cycles", NA_real_, 0, 3,
  "cycles", "illustrative scenario grid", "This analysis",
  "Evaluated at 0, 1, and 3 cycles; not a fitted physiological turnover rate.",
  "Recycled fraction", NA_real_, 0, 0.9,
  "fraction", "illustrative scenario grid", "This analysis",
  "Evaluated at 0, 0.5, and 0.9; internal recycling cannot create N mass.",
  "Lake-water N units and oxidized-N definition", NA_real_, NA_real_, NA_real_,
  "ug N/L; NO3 field is NO2+NO3", "source metadata",
  "data/lake_environmental_data/nutrients/edi.1399.4.txt",
  paste(
    "DIN is NO2+NO3 plus NH4; TN is TKN plus oxidized N. Concentrations",
    "provide context and are not converted to uptake."
  ),
  "Historical Tahoe atmospheric DIN context", 257, NA_real_, NA_real_,
  "mg N/m2/year", "published historical context",
  "Jassby et al. 1994; https://doi.org/10.1029/94WR00754",
  paste(
    "Ward Lake-level wet+dry estimate; shoreline collection and method",
    "changes limit comparison with the mid-lake 2021 bulk collector."
  ),
  "Historical Tahoe reconstructed atmospheric TN context", 562, NA_real_,
  NA_real_, "mg N/m2/year", "published reconstructed context",
  "Jassby et al. 1994; https://doi.org/10.1029/94WR00754",
  "Reconstructed rather than concurrently measured; context only.",
  "Mackey aerosol-addition particle scenario", 140, 140, 140,
  "mg total suspended particles/m2/day", "published experimental context",
  "Mackey et al. 2013; https://doi.org/10.1002/jgrg.20084",
  paste(
    "Three-day upper-20-m bottle experiment simulating one week of",
    "deposition; incubated aerosols were nonfire samples. It demonstrates",
    "response potential, not Caldor N loading or causation."
  ),
  "TERC WY2021 DIN", 445.8815, NA_real_, NA_real_,
  "mg N/m2/water year", "direct monitoring context",
  paste0(
    "Berry et al./TERC mid-lake deposition report;",
    "https://tahoe.ucdavis.edu/sites/g/files/dgvnsk4286/files/inline-files/",
    "TERC%202022%20Task%202%20MIDLAKE%20AD%20Report%20FINAL.pdf"
  ),
  "Bulk wet+dry collector; water year ends 2021-09-30 and is not a Caldor-only load.",
  "TERC WY2021 total N", 591.6737, NA_real_, NA_real_,
  "mg N/m2/water year", "direct monitoring context",
  "Berry et al./TERC mid-lake deposition report",
  "Operational total N from NO3-N + TKN; same bulk-collector limitations.",
  "Empirical production-demand scenario", NA_real_, NA_real_, NA_real_,
  "not implemented", "data-availability decision", "This analysis",
  paste(
    "No ambient time-integrated primary-production or carbon-biomass series",
    "was suitable; no C:N, N-fixation, export, or physiological rate was invented."
  )
)
conversion_assumptions <- bind_rows(conversion_assumptions, method_assumptions)
write_output(conversion_assumptions, "conversion_factors_and_assumptions.csv")

# -----------------------------------------------------------------------------
# 2. Biological standing-stock inventory
# -----------------------------------------------------------------------------

# Rebuild the strict fixed-depth profiles from the shared helper's zero-filled
# sample table, then compare with the established processed profile product.
source(file.path("R", "shared", "phytoplankton_gamm_helpers.R"))
lepto_samples <- build_leptolyngbya_samples(".") %>%
  transmute(
    date = as.Date(date), depth_m = as.numeric(depth_num),
    biovolume_mm3_m3 = as.numeric(biovolume),
    low_effort_sample = as.logical(low_effort_sample)
  ) %>%
  filter(depth_m %in% CORE_DEPTHS_M)

rebuilt_profiles <- lepto_samples %>%
  group_by(date) %>%
  summarise(
    sampled_depths_n = n_distinct(depth_m),
    any_low_effort = any(low_effort_sample),
    rebuilt_total_mm3_m2 = if_else(
      sampled_depths_n == length(CORE_DEPTHS_M) && !any_low_effort,
      trapz(depth_m, biovolume_mm3_m3),
      NA_real_
    ),
    rebuilt_upper_mm3_m2 = if_else(
      all(c(5, 20, 40) %in% depth_m) && !any_low_effort,
      trapz(
        depth_m[depth_m %in% c(5, 20, 40)],
        biovolume_mm3_m3[depth_m %in% c(5, 20, 40)]
      ),
      NA_real_
    ),
    rebuilt_deeper_mm3_m2 = if_else(
      all(c(60, 75, 90) %in% depth_m) && !any_low_effort,
      trapz(
        depth_m[depth_m %in% c(60, 75, 90)],
        biovolume_mm3_m3[depth_m %in% c(60, 75, 90)]
      ),
      NA_real_
    ),
    .groups = "drop"
  )

profiles <- read_csv(PROFILE_FILE, show_col_types = FALSE) %>%
  mutate(date = as.Date(date)) %>%
  filter(complete_primary_profile %in% TRUE) %>%
  select(
    date, year, calendar_month, sampled_depths_m, sampled_depths_n,
    primary_biovolume_mm3_m2, upper_5_40_biovolume_mm3_m2,
    deep_60_90_biovolume_mm3_m2, profile_counting_unit
  )

profile_identity <- profiles %>%
  left_join(rebuilt_profiles, by = "date") %>%
  mutate(
    total_abs_difference = abs(
      primary_biovolume_mm3_m2 - rebuilt_total_mm3_m2
    ),
    upper_abs_difference = abs(
      upper_5_40_biovolume_mm3_m2 - rebuilt_upper_mm3_m2
    ),
    deeper_abs_difference = abs(
      deep_60_90_biovolume_mm3_m2 - rebuilt_deeper_mm3_m2
    )
  )
profile_identity_unmatched_n <- profile_identity %>%
  filter(
    !is.finite(rebuilt_total_mm3_m2) |
      !is.finite(rebuilt_upper_mm3_m2) |
      !is.finite(rebuilt_deeper_mm3_m2)
  ) %>%
  nrow()
max_profile_identity_error <- max(
  c(
    profile_identity$total_abs_difference,
    profile_identity$upper_abs_difference,
    profile_identity$deeper_abs_difference
  ),
  na.rm = TRUE
)

zone_dictionary <- tribble(
  ~zone, ~inventory_column, ~depth_min_m, ~depth_max_m, ~layer_thickness_m,
  ~zone_label,
  "total_5_90", "primary_biovolume_mm3_m2", 5, 90, 85,
  "Total observed layer (5-90 m)",
  "upper_5_40", "upper_5_40_biovolume_mm3_m2", 5, 40, 35,
  "Upper observed band (5-40 m)",
  "deeper_60_90", "deep_60_90_biovolume_mm3_m2", 60, 90, 30,
  "Deeper observed band (60-90 m)"
)

bio_long <- profiles %>%
  pivot_longer(
    cols = c(
      primary_biovolume_mm3_m2, upper_5_40_biovolume_mm3_m2,
      deep_60_90_biovolume_mm3_m2
    ),
    names_to = "inventory_column", values_to = "biovolume_mm3_m2"
  ) %>%
  left_join(zone_dictionary, by = "inventory_column") %>%
  mutate(
    date = as.Date(date),
    year = year(date),
    calendar_month = month(date),
    dry_biomass_mg_m2 = biovolume_mm3_m2 * DW_FACTOR_CENTRAL,
    n_inventory_mg_m2 = biovolume_mm3_m2 * N_FACTOR_CENTRAL,
    n_inventory_min_mg_m2 = biovolume_mm3_m2 * N_FACTOR_MIN,
    n_inventory_max_mg_m2 = biovolume_mm3_m2 * N_FACTOR_MAX,
    n_concentration_equivalent_ug_l = n_inventory_mg_m2 / layer_thickness_m,
    conversion_scope = paste(
      "Literature conversion; local LTP standing stock; no extrapolation",
      "above 5 m, below 90 m, or across the lake"
    )
  )

# First aggregate multiple visits within year x month, then take the median
# across pre-Caldor years. This gives years equal weight.
bio_year_month <- bio_long %>%
  group_by(year, calendar_month, zone, zone_label) %>%
  summarise(
    year_month_median_biovolume_mm3_m2 = median(
      biovolume_mm3_m2, na.rm = TRUE
    ),
    visits_n = n(),
    .groups = "drop"
  )

bio_baseline <- bio_year_month %>%
  filter(year <= 2020) %>%
  group_by(calendar_month, zone, zone_label) %>%
  summarise(
    baseline_biovolume_median_mm3_m2 = median(
      year_month_median_biovolume_mm3_m2, na.rm = TRUE
    ),
    baseline_biovolume_q025_mm3_m2 = quantile_or_na(
      year_month_median_biovolume_mm3_m2, 0.025
    ),
    baseline_biovolume_q975_mm3_m2 = quantile_or_na(
      year_month_median_biovolume_mm3_m2, 0.975
    ),
    baseline_years_n = n_distinct(year),
    .groups = "drop"
  )

bio_inventory <- bio_long %>%
  left_join(
    bio_baseline,
    by = c("calendar_month", "zone", "zone_label")
  ) %>%
  mutate(
    historical_baseline_n_mg_m2 =
      baseline_biovolume_median_mm3_m2 * N_FACTOR_CENTRAL,
    excess_n_inventory_mg_m2 =
      n_inventory_mg_m2 - historical_baseline_n_mg_m2,
    nonnegative_excess_n_inventory_mg_m2 = pmax(excess_n_inventory_mg_m2, 0),
    nonnegative_excess_n_min_mg_m2 = pmax(
      biovolume_mm3_m2 - baseline_biovolume_median_mm3_m2, 0
    ) * N_FACTOR_MIN,
    nonnegative_excess_n_max_mg_m2 = pmax(
      biovolume_mm3_m2 - baseline_biovolume_median_mm3_m2, 0
    ) * N_FACTOR_MAX
  )

write_output(bio_inventory, "leptolyngbya_n_inventory_profiles.csv")
write_output(bio_year_month, "leptolyngbya_year_month_baseline_units.csv")

last_prefire <- bio_inventory %>%
  filter(zone == "total_5_90", date < FIRE_START) %>%
  slice_max(date, n = 1, with_ties = FALSE)

event_total <- bio_inventory %>%
  filter(
    zone == "total_5_90", date >= FIRE_START,
    date <= as.Date("2022-06-30")
  )
peak_bio <- event_total %>%
  slice_max(n_inventory_mg_m2, n = 1, with_ties = FALSE)
PEAK_DATE <- peak_bio$date[[1]]

peak_stock_increment <- peak_bio %>%
  transmute(
    peak_date = date,
    peak_biovolume_mm3_m2 = biovolume_mm3_m2,
    peak_n_inventory_mg_m2 = n_inventory_mg_m2,
    peak_excess_n_mg_m2 = nonnegative_excess_n_inventory_mg_m2,
    peak_excess_n_min_mg_m2 = nonnegative_excess_n_min_mg_m2,
    peak_excess_n_max_mg_m2 = nonnegative_excess_n_max_mg_m2,
    last_prefire_date = last_prefire$date[[1]],
    last_prefire_n_mg_m2 = last_prefire$n_inventory_mg_m2[[1]],
    peak_minus_last_prefire_n_mg_m2 =
      n_inventory_mg_m2 - last_prefire$n_inventory_mg_m2[[1]],
    interpretation = paste(
      "Net standing-stock increase, not gross uptake or cumulative production"
    )
  )
write_output(
  peak_stock_increment,
  "peak_biological_n_stock_increment.csv"
)

# -----------------------------------------------------------------------------
# 3. Atmospheric deposition with exact interval overlaps
# -----------------------------------------------------------------------------

dep_raw <- read_csv(
  DEPOSITION_CSV,
  col_types = cols(
    .default = col_guess(),
    Start_Datetime = col_character(),
    End_Datetime = col_character()
  ),
  show_col_types = FALSE
)

dep <- dep_raw %>%
  transmute(
    interval_id = row_number(),
    sample_id = Sample_ID,
    interval_start = ymd_hm(Start_Datetime, tz = TZ_LOCAL),
    interval_end = ymd_hm(End_Datetime, tz = TZ_LOCAL),
    qa_code = as.character(QA_Code),
    comment = as.character(Comment),
    no3_load_g_ha = as.numeric(NO3_Load),
    nh4_load_g_ha = as.numeric(NH4_Load),
    reported_din_load_g_ha = as.numeric(DIN_Load),
    tkn_load_g_ha = as.numeric(TKN_Load),
    reported_tn_load_g_ha = as.numeric(TN_Load)
  ) %>%
  mutate(
    interval_days = as.numeric(difftime(
      interval_end, interval_start, units = "days"
    )),
    interval_midpoint = interval_start + (interval_end - interval_start) / 2,
    no3_load_mg_m2 = no3_load_g_ha * 0.1,
    nh4_load_mg_m2 = nh4_load_g_ha * 0.1,
    din_load_mg_m2 = (no3_load_g_ha + nh4_load_g_ha) * 0.1,
    tkn_load_mg_m2 = tkn_load_g_ha * 0.1,
    tn_load_mg_m2 = (no3_load_g_ha + tkn_load_g_ha) * 0.1,
    no3_rate_source_mg_m2_d = no3_load_mg_m2 / interval_days,
    nh4_rate_source_mg_m2_d = nh4_load_mg_m2 / interval_days,
    din_rate_source_mg_m2_d = din_load_mg_m2 / interval_days,
    tkn_rate_source_mg_m2_d = tkn_load_mg_m2 / interval_days,
    tn_rate_source_mg_m2_d = tn_load_mg_m2 / interval_days,
    din_identity_error_g_ha = abs(
      reported_din_load_g_ha - no3_load_g_ha - nh4_load_g_ha
    ),
    tn_identity_error_g_ha = abs(
      reported_tn_load_g_ha - no3_load_g_ha - tkn_load_g_ha
    )
  )

fill_rate_information <- function(rate_source, qa_code, midpoint) {
  observed <- ifelse(qa_code == "OK" & is.finite(rate_source), rate_source, NA_real_)
  coordinate <- as.numeric(midpoint)
  valid <- is.finite(observed)
  central <- rep(NA_real_, length(observed))
  if (sum(valid) >= 2) {
    central <- approx(
      x = coordinate[valid], y = observed[valid], xout = coordinate,
      method = "linear", rule = 2, ties = "ordered"
    )$y
  }

  lower <- upper <- central
  missing_indices <- which(!valid)
  for (i in missing_indices) {
    previous <- which(valid & coordinate < coordinate[i])
    following <- which(valid & coordinate > coordinate[i])
    previous_value <- if (length(previous)) observed[max(previous)] else central[i]
    following_value <- if (length(following)) observed[min(following)] else central[i]
    lower[i] <- min(previous_value, following_value, na.rm = TRUE)
    upper[i] <- max(previous_value, following_value, na.rm = TRUE)
  }

  tibble(
    observed = observed,
    gapfilled = if_else(valid, observed, central),
    gapfill_lower = if_else(valid, observed, lower),
    gapfill_upper = if_else(valid, observed, upper),
    value_source = if_else(valid, "QA_OK_observed", "linear_gap_fill")
  )
}

for (analyte in c("no3", "nh4", "din", "tkn", "tn")) {
  rate_info <- fill_rate_information(
    dep[[paste0(analyte, "_rate_source_mg_m2_d")]],
    dep$qa_code,
    dep$interval_midpoint
  )
  dep[[paste0(analyte, "_rate_observed_mg_m2_d")]] <- rate_info$observed
  dep[[paste0(analyte, "_rate_gapfilled_mg_m2_d")]] <- rate_info$gapfilled
  dep[[paste0(analyte, "_rate_gapfill_lower_mg_m2_d")]] <- rate_info$gapfill_lower
  dep[[paste0(analyte, "_rate_gapfill_upper_mg_m2_d")]] <- rate_info$gapfill_upper
  dep[[paste0(analyte, "_value_source")]] <- rate_info$value_source
}

write_output(dep, "atmospheric_n_deposition_intervals.csv")

# Allocate each observed interval rate across calendar months. Year-month is
# the resampling unit so years, rather than individual collection intervals,
# receive equal weight in the historical baseline.
month_starts <- seq(
  floor_date(as.Date(min(dep$interval_start)), unit = "month"),
  floor_date(as.Date(max(dep$interval_end)), unit = "month"),
  by = "month"
)

dep_rate_long <- dep %>%
  select(
    interval_id, interval_start, interval_end, qa_code,
    din_rate_observed_mg_m2_d, tn_rate_observed_mg_m2_d
  ) %>%
  pivot_longer(
    cols = ends_with("_rate_observed_mg_m2_d"),
    names_to = "analyte", values_to = "observed_rate_mg_m2_d"
  ) %>%
  mutate(analyte = str_remove(analyte, "_rate_observed_mg_m2_d") %>% str_to_upper())

monthly_segments <- crossing(
  interval_id = dep$interval_id,
  month_start = as.Date(month_starts)
) %>%
  left_join(
    dep_rate_long, by = "interval_id", relationship = "many-to-many"
  ) %>%
  mutate(
    month_start_datetime = as_local_midnight(month_start),
    month_end_datetime = as_local_midnight(month_start %m+% months(1)),
    overlap_days_in_month = overlap_days(
      interval_start, interval_end,
      month_start_datetime, month_end_datetime
    ),
    valid_overlap_days = if_else(
      is.finite(observed_rate_mg_m2_d), overlap_days_in_month, 0
    )
  ) %>%
  filter(overlap_days_in_month > 0)

monthly_year_rates <- monthly_segments %>%
  group_by(month_start, analyte) %>%
  summarise(
    year = year(first(month_start)),
    calendar_month = month(first(month_start)),
    observed_load_mg_m2 = sum(
      observed_rate_mg_m2_d * overlap_days_in_month, na.rm = TRUE
    ),
    observed_coverage_days = sum(valid_overlap_days),
    month_elapsed_days = as.numeric(difftime(
      as_local_midnight(first(month_start) %m+% months(1)),
      as_local_midnight(first(month_start)),
      units = "days"
    )),
    coverage_fraction = observed_coverage_days / month_elapsed_days,
    year_month_rate_mg_m2_d = if_else(
      observed_coverage_days > 0,
      observed_load_mg_m2 / observed_coverage_days,
      NA_real_
    ),
    .groups = "drop"
  ) %>%
  mutate(baseline_eligible = coverage_fraction >= 0.80)

monthly_baseline <- monthly_year_rates %>%
  filter(baseline_eligible, is.finite(year_month_rate_mg_m2_d)) %>%
  group_by(calendar_month, analyte) %>%
  summarise(
    historical_median_rate_mg_m2_d = median(
      year_month_rate_mg_m2_d[!year %in% c(2021, 2022)], na.rm = TRUE
    ),
    historical_q025_rate_mg_m2_d = quantile_or_na(
      year_month_rate_mg_m2_d[!year %in% c(2021, 2022)], 0.025
    ),
    historical_q975_rate_mg_m2_d = quantile_or_na(
      year_month_rate_mg_m2_d[!year %in% c(2021, 2022)], 0.975
    ),
    historical_mean_rate_mg_m2_d = mean(
      year_month_rate_mg_m2_d[!year %in% c(2021, 2022)], na.rm = TRUE
    ),
    historical_years_n = n_distinct(year[!year %in% c(2021, 2022)]),
    all_non2021_median_rate_mg_m2_d = median(
      year_month_rate_mg_m2_d[year != 2021], na.rm = TRUE
    ),
    all_non2021_years_n = n_distinct(year[year != 2021]),
    prefire_median_rate_mg_m2_d = median(
      year_month_rate_mg_m2_d[year <= 2020], na.rm = TRUE
    ),
    prefire_years_n = n_distinct(year[year <= 2020]),
    .groups = "drop"
  )

write_output(monthly_year_rates, "atmospheric_n_year_month_rates.csv")
write_output(monthly_baseline, "atmospheric_n_deposition_monthly_baseline.csv")

integrate_deposition <- function(analyte, start_date, end_date_inclusive) {
  window_start <- as_local_midnight(start_date)
  window_end <- as_local_midnight(end_date_inclusive + days(1))
  duration <- as.numeric(difftime(window_end, window_start, units = "days"))
  interval_overlap <- overlap_days(
    dep$interval_start, dep$interval_end, window_start, window_end
  )
  observed_rate <- dep[[paste0(
    str_to_lower(analyte), "_rate_observed_mg_m2_d"
  )]]
  gapfilled_rate <- dep[[paste0(
    str_to_lower(analyte), "_rate_gapfilled_mg_m2_d"
  )]]
  observed_days <- sum(interval_overlap[is.finite(observed_rate)])
  tibble(
    analyte = analyte,
    start_date = as.Date(start_date),
    end_date_inclusive = as.Date(end_date_inclusive),
    window_days = duration,
    observed_coverage_days = observed_days,
    missing_coverage_days = duration - observed_days,
    measured_observed_mg_m2 = sum(
      observed_rate * interval_overlap, na.rm = TRUE
    ),
    measured_gapfilled_mg_m2 = sum(
      gapfilled_rate * interval_overlap, na.rm = TRUE
    )
  )
}

integrate_background <- function(analyte, start_date, end_date_inclusive,
                                 baseline_column,
                                 match_observed_coverage = FALSE) {
  analyte_name <- analyte
  days_table <- tibble(date = seq.Date(start_date, end_date_inclusive, by = "day")) %>%
    mutate(
      calendar_month = month(date),
      analyte = analyte_name,
      elapsed_days = as.numeric(difftime(
        as_local_midnight(date + days(1)),
        as_local_midnight(date),
        units = "days"
      ))
    ) %>%
    left_join(monthly_baseline, by = c("calendar_month", "analyte"))
  if (match_observed_coverage) {
    days_table <- days_table %>%
      mutate(
        elapsed_days = map_dbl(
          date,
          ~ integrate_deposition(analyte_name, .x, .x)$observed_coverage_days
        )
      )
  }
  sum(days_table[[baseline_column]] * days_table$elapsed_days, na.rm = TRUE)
}

biological_dates <- bio_inventory %>%
  filter(
    zone == "total_5_90", date >= FIRE_START,
    date <= as.Date("2022-06-30")
  ) %>%
  pull(date)

cutoff_dates <- tibble(
  cutoff_date = sort(unique(c(biological_dates, FIRE_END))),
  cutoff_type = case_when(
    cutoff_date == FIRE_END ~ "fire_end",
    cutoff_date == PEAK_DATE ~ "biological_peak",
    TRUE ~ "biological_observation"
  )
)

cumulative_deposition <- crossing(
  cutoff_dates,
  analyte = c("DIN", "TN")
) %>%
  pmap_dfr(function(cutoff_date, cutoff_type, analyte) {
    integrated <- integrate_deposition(analyte, FIRE_START, cutoff_date)
    integrated %>%
      mutate(
        cutoff_type = cutoff_type,
        historical_baseline_mg_m2 = integrate_background(
          analyte, FIRE_START, cutoff_date,
          "historical_median_rate_mg_m2_d"
        ),
        all_non2021_baseline_mg_m2 = integrate_background(
          analyte, FIRE_START, cutoff_date,
          "all_non2021_median_rate_mg_m2_d"
        ),
        prefire_baseline_mg_m2 = integrate_background(
          analyte, FIRE_START, cutoff_date,
          "prefire_median_rate_mg_m2_d"
        ),
        observed_coverage_matched_baseline_mg_m2 = integrate_background(
          analyte, FIRE_START, cutoff_date,
          "historical_median_rate_mg_m2_d",
          match_observed_coverage = TRUE
        ),
        excess_observed_mg_m2 =
          measured_observed_mg_m2 - observed_coverage_matched_baseline_mg_m2,
        excess_gapfilled_mg_m2 =
          measured_gapfilled_mg_m2 - historical_baseline_mg_m2,
        excess_all_non2021_baseline_mg_m2 =
          measured_gapfilled_mg_m2 - all_non2021_baseline_mg_m2,
        excess_prefire_baseline_mg_m2 =
          measured_gapfilled_mg_m2 - prefire_baseline_mg_m2
      )
  }) %>%
  select(
    cutoff_date = end_date_inclusive, cutoff_type, analyte, everything(),
    -start_date
  )

write_output(
  cumulative_deposition,
  "atmospheric_n_cumulative_at_biological_dates.csv"
)

# -----------------------------------------------------------------------------
# 4. Time-matched budget, deterministic scenarios, and partial mass balance
# -----------------------------------------------------------------------------

budget_tidy <- bio_inventory %>%
  filter(
    zone == "total_5_90", date >= FIRE_START,
    date <= as.Date("2022-06-30")
  ) %>%
  select(
    biological_date = date, zone, n_inventory_mg_m2,
    historical_baseline_n_mg_m2, excess_n_inventory_mg_m2,
    nonnegative_excess_n_inventory_mg_m2,
    nonnegative_excess_n_min_mg_m2,
    nonnegative_excess_n_max_mg_m2
  ) %>%
  left_join(
    cumulative_deposition,
    by = c("biological_date" = "cutoff_date"),
    relationship = "many-to-many"
  ) %>%
  mutate(
    cumulative_excess_input_to_current_stock_ratio = if_else(
      nonnegative_excess_n_inventory_mg_m2 > 0,
      pmax(excess_gapfilled_mg_m2, 0) /
        nonnegative_excess_n_inventory_mg_m2,
      NA_real_
    ),
    theoretical_supported_fraction_at_or_before_peak = if_else(
      biological_date <= PEAK_DATE,
      pmin(cumulative_excess_input_to_current_stock_ratio, 1),
      NA_real_
    ),
    ratio_interpretation = if_else(
      biological_date <= PEAK_DATE,
      paste(
        "Accumulation-phase comparison; assumes 100% bioavailability and",
        "retention"
      ),
      paste(
        "Post-peak cumulative-input/current-stock ratio is descriptive only;",
        "losses and turnover prevent a support-fraction interpretation"
      )
    ),
    deposition_scope = paste(
      "Excess mid-lake bulk deposition since fire ignition; not uniquely",
      "attributable to wildfire"
    ),
    biological_scope = paste(
      "LTP 5-90 m standing stock; not gross N uptake or whole-lake biomass"
    )
  )

write_output(budget_tidy, "nitrogen_budget_tidy.csv")

mass_balance_cutoffs <- tibble(
  input_window = c("fire_start_to_fire_end", "fire_start_to_biological_peak"),
  cutoff_date = c(FIRE_END, PEAK_DATE)
)

mass_balance_summary <- crossing(
  mass_balance_cutoffs,
  analyte = c("DIN", "TN")
) %>%
  left_join(
    cumulative_deposition %>%
      select(
        cutoff_date, analyte, window_days, observed_coverage_days,
        missing_coverage_days, measured_observed_mg_m2,
        measured_gapfilled_mg_m2, historical_baseline_mg_m2,
        all_non2021_baseline_mg_m2, prefire_baseline_mg_m2,
        excess_gapfilled_mg_m2, excess_all_non2021_baseline_mg_m2,
        excess_prefire_baseline_mg_m2
      ),
    by = c("cutoff_date", "analyte")
  ) %>%
  crossing(peak_stock_increment) %>%
  mutate(
    excess_atmospheric_n_mg_m2 = pmax(excess_gapfilled_mg_m2, 0),
    central_input_to_peak_stock_ratio =
      excess_atmospheric_n_mg_m2 / peak_excess_n_mg_m2,
    all_non2021_baseline_input_to_peak_stock_ratio = pmax(
      excess_all_non2021_baseline_mg_m2, 0
    ) / peak_excess_n_mg_m2,
    prefire_baseline_input_to_peak_stock_ratio = pmax(
      excess_prefire_baseline_mg_m2, 0
    ) / peak_excess_n_mg_m2,
    low_input_to_high_stock_ratio =
      excess_atmospheric_n_mg_m2 / peak_excess_n_max_mg_m2,
    high_input_to_low_stock_ratio =
      excess_atmospheric_n_mg_m2 / peak_excess_n_min_mg_m2,
    central_theoretically_supported_fraction = pmin(
      central_input_to_peak_stock_ratio, 1
    ),
    interpretation = paste(
      "Potential support under 100% bioavailability and retention; this is",
      "not evidence of source attribution or causation"
    )
  )

write_output(mass_balance_summary, "mass_balance_summary.csv")

scenario_grid <- crossing(
  mass_balance_summary,
  bioavailability_fraction = c(0.25, 0.50, 1.00),
  retention_fraction = c(0.25, 0.50, 1.00)
) %>%
  mutate(
    effective_atmospheric_n_mg_m2 = excess_atmospheric_n_mg_m2 *
      bioavailability_fraction * retention_fraction,
    effective_input_to_peak_stock_ratio =
      effective_atmospheric_n_mg_m2 / peak_excess_n_mg_m2,
    effective_supported_fraction = pmin(
      effective_input_to_peak_stock_ratio, 1
    ),
    residual_peak_stock_n_not_supplied_by_effective_excess_atmosphere_mg_m2 = pmax(
      peak_excess_n_mg_m2 - effective_atmospheric_n_mg_m2, 0
    )
  )
write_output(scenario_grid, "bioavailability_retention_scenarios.csv")

# -----------------------------------------------------------------------------
# 5. Monte Carlo sensitivity ensemble
# -----------------------------------------------------------------------------

sample_background_load <- function(analyte, end_date, draws) {
  month_counts <- tibble(date = seq.Date(FIRE_START, end_date, by = "day")) %>%
    mutate(
      calendar_month = month(date),
      elapsed_days = as.numeric(difftime(
        as_local_midnight(date + days(1)),
        as_local_midnight(date),
        units = "days"
      ))
    ) %>%
    group_by(calendar_month) %>%
    summarise(elapsed_days = sum(elapsed_days), .groups = "drop")
  total <- rep(0, draws)
  for (i in seq_len(nrow(month_counts))) {
    month_i <- month_counts$calendar_month[i]
    candidates <- monthly_year_rates %>%
      filter(
        analyte == !!analyte, calendar_month == month_i,
        !year %in% c(2021, 2022), baseline_eligible,
        is.finite(year_month_rate_mg_m2_d)
      ) %>%
      pull(year_month_rate_mg_m2_d)
    if (length(candidates) == 0) {
      stop("No historical deposition baseline candidates for month ", month_i)
    }
    total <- total + sample(candidates, draws, replace = TRUE) *
      month_counts$elapsed_days[i]
  }
  total
}

sample_measured_load <- function(analyte, end_date, draws) {
  window_start <- as_local_midnight(FIRE_START)
  window_end <- as_local_midnight(end_date + days(1))
  interval_overlap <- overlap_days(
    dep$interval_start, dep$interval_end, window_start, window_end
  )
  prefix <- str_to_lower(analyte)
  observed <- dep[[paste0(prefix, "_rate_observed_mg_m2_d")]]
  lower <- dep[[paste0(prefix, "_rate_gapfill_lower_mg_m2_d")]]
  upper <- dep[[paste0(prefix, "_rate_gapfill_upper_mg_m2_d")]]
  fixed <- sum(observed * interval_overlap, na.rm = TRUE)
  missing <- which(interval_overlap > 0 & !is.finite(observed))
  sampled <- rep(fixed, draws)
  if (length(missing) > 0) {
    for (i in missing) {
      sampled <- sampled + runif(draws, lower[i], upper[i]) * interval_overlap[i]
    }
  }
  sampled
}

set.seed(MC_SEED)
bio_baseline_candidates <- bio_year_month %>%
  filter(
    year <= 2020, calendar_month == month(PEAK_DATE),
    zone == "total_5_90"
  ) %>%
  pull(year_month_median_biovolume_mm3_m2)

mc_shared <- tibble(
  draw = seq_len(MC_DRAWS),
  dry_mass_density_fg_um3 = runif(
    MC_DRAWS, DW_DENSITY_MIN_FG_UM3, DW_DENSITY_MAX_FG_UM3
  ),
  n_fraction_dry_mass = runif(
    MC_DRAWS, N_FRACTION_MIN, N_FRACTION_MAX
  ),
  sampled_baseline_biovolume_mm3_m2 = sample(
    bio_baseline_candidates, MC_DRAWS, replace = TRUE
  ),
  bioavailability_fraction = runif(MC_DRAWS, 0.25, 1),
  retention_fraction = runif(MC_DRAWS, 0.25, 1)
) %>%
  mutate(
    n_factor_mg_m2_per_mm3_m2 =
      dry_mass_density_fg_um3 * n_fraction_dry_mass / 1000,
    biological_peak_excess_n_mg_m2 = pmax(
      peak_bio$biovolume_mm3_m2[[1]] -
        sampled_baseline_biovolume_mm3_m2,
      0
    ) * n_factor_mg_m2_per_mm3_m2
  )

mc_design <- crossing(
  mass_balance_cutoffs,
  analyte = c("DIN", "TN")
)

mc_draws <- pmap_dfr(mc_design, function(input_window, cutoff_date, analyte) {
  measured_load <- sample_measured_load(analyte, cutoff_date, MC_DRAWS)
  background_load <- sample_background_load(analyte, cutoff_date, MC_DRAWS)
  excess_load <- pmax(measured_load - background_load, 0)
  mc_shared %>%
    mutate(
    input_window = input_window,
    cutoff_date = cutoff_date,
    analyte = analyte,
    measured_deposition_mg_m2 = measured_load,
    sampled_background_deposition_mg_m2 = background_load,
    excess_deposition_mg_m2 = excess_load,
    theoretical_input_to_stock_ratio =
      excess_load / biological_peak_excess_n_mg_m2,
    effective_input_to_stock_ratio =
      excess_load * bioavailability_fraction * retention_fraction /
        biological_peak_excess_n_mg_m2
    )
})

mc_summary <- mc_draws %>%
  group_by(input_window, cutoff_date, analyte) %>%
  summarise(
    draws_n = n(),
    biological_peak_excess_median_mg_m2 = median(
      biological_peak_excess_n_mg_m2
    ),
    biological_peak_excess_q025_mg_m2 = quantile_or_na(
      biological_peak_excess_n_mg_m2, 0.025
    ),
    biological_peak_excess_q975_mg_m2 = quantile_or_na(
      biological_peak_excess_n_mg_m2, 0.975
    ),
    excess_deposition_median_mg_m2 = median(excess_deposition_mg_m2),
    excess_deposition_q025_mg_m2 = quantile_or_na(
      excess_deposition_mg_m2, 0.025
    ),
    excess_deposition_q975_mg_m2 = quantile_or_na(
      excess_deposition_mg_m2, 0.975
    ),
    theoretical_ratio_median = median(theoretical_input_to_stock_ratio),
    theoretical_ratio_q025 = quantile_or_na(
      theoretical_input_to_stock_ratio, 0.025
    ),
    theoretical_ratio_q975 = quantile_or_na(
      theoretical_input_to_stock_ratio, 0.975
    ),
    effective_ratio_median = median(effective_input_to_stock_ratio),
    effective_ratio_q025 = quantile_or_na(effective_input_to_stock_ratio, 0.025),
    effective_ratio_q975 = quantile_or_na(effective_input_to_stock_ratio, 0.975),
    ensemble_fraction_theoretical_ratio_ge_1 = mean(
      theoretical_input_to_stock_ratio >= 1
    ),
    ensemble_fraction_effective_ratio_ge_1 = mean(
      effective_input_to_stock_ratio >= 1
    ),
    uncertainty_interpretation = paste(
      "Sensitivity ensemble fraction, not a frequentist probability or",
      "confidence interval"
    ),
    .groups = "drop"
  )

write_output(mc_draws, "mass_balance_monte_carlo_draws.csv")
write_output(mc_summary, "mass_balance_monte_carlo_summary.csv")

# Turnover/recycling is algebraic because the repository has no ambient,
# time-integrated production or carbon-biomass series suitable for an empirical
# Weis-style production budget.
recycling_scenarios <- crossing(
  scenario_grid %>%
    select(
      input_window, cutoff_date, analyte, excess_atmospheric_n_mg_m2,
      bioavailability_fraction, retention_fraction,
      effective_atmospheric_n_mg_m2, peak_excess_n_mg_m2
    ),
  turnover_cycles = c(0, 1, 3),
  recycled_fraction = c(0, 0.5, 0.9)
) %>%
  mutate(
    minimum_nonrecycled_n_supply_requirement_mg_m2 = peak_excess_n_mg_m2 *
      (1 + turnover_cycles * (1 - recycled_fraction)),
    residual_n_not_supplied_by_effective_excess_atmosphere_mg_m2 = pmax(
      minimum_nonrecycled_n_supply_requirement_mg_m2 -
        effective_atmospheric_n_mg_m2,
      0
    ),
    scenario_scope = paste(
      "Illustrative standing-stock turnover algebra; no physiological",
      "turnover, export, or regeneration rate was estimated. The residual",
      "could include background atmospheric deposition, pre-existing lake N,",
      "entrainment, watershed input, or remineralization from other pools."
    )
  )
write_output(recycling_scenarios, "recycling_loss_scenarios.csv")

# -----------------------------------------------------------------------------
# 6. Supporting lake-water N and Upper Truckee runoff context
# -----------------------------------------------------------------------------

lake_n_raw <- read_csv(LAKE_N_FILE, show_col_types = FALSE) %>%
  mutate(
    Date = as.Date(Date),
    nox_ug_n_l = if_else(NO3_Flag == 1, as.numeric(NO3), NA_real_),
    nh4_ug_n_l = if_else(NH4_Flag == 1, as.numeric(NH4), NA_real_),
    tkn_ug_n_l = if_else(TKN_Flag == 1, as.numeric(TKN), NA_real_),
    din_ug_n_l = nox_ug_n_l + nh4_ug_n_l,
    tn_ug_n_l = nox_ug_n_l + tkn_ug_n_l
  )

lake_n <- lake_n_raw %>%
  filter(Depth <= 10) %>%
  group_by(Date) %>%
  summarise(
    surface_depths_n = n_distinct(Depth),
    nox_ug_n_l = mean(nox_ug_n_l, na.rm = TRUE),
    nh4_ug_n_l = mean(nh4_ug_n_l, na.rm = TRUE),
    tkn_ug_n_l = mean(tkn_ug_n_l, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    year = year(Date),
    calendar_month = month(Date),
    din_ug_n_l = nox_ug_n_l + nh4_ug_n_l,
    tn_ug_n_l = nox_ug_n_l + tkn_ug_n_l,
    nox_definition = "Source NO3 field is nitrate plus nitrite as N",
    tn_definition = "TKN plus oxidized N; NH4 is not added twice"
  )

lake_n_baseline <- lake_n %>%
  filter(year <= 2020) %>%
  group_by(calendar_month) %>%
  summarise(
    historical_din_median_ug_n_l = median(din_ug_n_l, na.rm = TRUE),
    historical_tn_median_ug_n_l = median(tn_ug_n_l, na.rm = TRUE),
    historical_years_n = n_distinct(year),
    .groups = "drop"
  )

lake_n_context <- lake_n %>%
  left_join(lake_n_baseline, by = "calendar_month") %>%
  mutate(
    din_difference_from_monthly_median_ug_n_l =
      din_ug_n_l - historical_din_median_ug_n_l,
    tn_difference_from_monthly_median_ug_n_l =
      tn_ug_n_l - historical_tn_median_ug_n_l,
    interpretation = paste(
      "Supporting concentration context only; concentration change is not",
      "converted to uptake"
    )
  )
write_output(lake_n_context, "lake_water_n_context.csv")

# -----------------------------------------------------------------------------
# 6a. Time-varying mixed-layer N accounting scenario
# -----------------------------------------------------------------------------

# This extension separates four quantities on an areal basis: a pre-fire
# water-column pool, cumulative excess atmospheric input, the increase in
# Leptolyngbya standing-stock N, and the arithmetic residual. It is an
# accounting scenario rather than a closed or source-attributed budget.
MIXED_LAYER_PREFIRE_BIO_DATE <- as.Date("2021-07-14")
MIXED_LAYER_PREFIRE_N_DATE <- as.Date("2021-08-06")
MIXED_LAYER_DISPLAY_END <- as.Date("2021-12-31")

ltp_mld <- read_csv(LTP_MLD_FILE, show_col_types = FALSE) %>%
  transmute(
    date = as.Date(date),
    mixed_layer_depth_m = as.numeric(mixed_layer_depth_m),
    mixed_layer_depth_lower_bound_m = as.numeric(
      mixed_layer_depth_lower_bound_m
    ),
    mld_censored_below_profile = as.logical(mld_censored_below_profile),
    mld_profile_maximum_depth_m = as.numeric(maximum_profile_depth_m),
    mld_input_source = ctd_profile_input_source
  )

mltp_mld <- read_csv(MLTP_MLD_FILE, show_col_types = FALSE) %>%
  transmute(
    date = as.Date(date),
    mixed_layer_depth_m = as.numeric(mixed_layer_depth_m),
    mixed_layer_depth_lower_bound_m = as.numeric(
      mixed_layer_depth_lower_bound_m
    ),
    mld_censored_below_profile = as.logical(mld_censored_below_profile),
    mld_profile_maximum_depth_m = as.numeric(maximum_profile_depth_m),
    mld_input_source = ctd_profile_input_source
  )

prefire_lepto_profile <- lepto_samples %>%
  filter(date == MIXED_LAYER_PREFIRE_BIO_DATE) %>%
  arrange(depth_m)
if (nrow(prefire_lepto_profile) != length(CORE_DEPTHS_M) ||
    any(prefire_lepto_profile$low_effort_sample)) {
  stop("The pre-fire Leptolyngbya reference profile is incomplete.")
}

lepto_mixed_layer_inventory <- lepto_samples %>%
  filter(
    date >= MIXED_LAYER_PREFIRE_BIO_DATE,
    date <= MIXED_LAYER_DISPLAY_END
  ) %>%
  group_by(date) %>%
  summarise(
    profile_depth_m = list(depth_m),
    profile_biovolume_mm3_m3 = list(biovolume_mm3_m3),
    biological_depths_n = n_distinct(depth_m),
    biological_maximum_depth_m = max(depth_m),
    any_low_effort_sample = any(low_effort_sample),
    .groups = "drop"
  ) %>%
  left_join(ltp_mld, by = "date") %>%
  rowwise() %>%
  mutate(
    mld_used_m = coalesce(
      mixed_layer_depth_m, mixed_layer_depth_lower_bound_m
    ),
    mld_used_is_lower_bound =
      !is.finite(mixed_layer_depth_m) &
      is.finite(mixed_layer_depth_lower_bound_m),
    integration_bottom_m = if_else(
      is.finite(mld_used_m),
      pmin(mld_used_m, biological_maximum_depth_m),
      NA_real_
    ),
    mixed_layer_coverage = case_when(
      !is.finite(mld_used_m) ~ "Not estimable: no exact or censored MLD",
      mld_used_m > biological_maximum_depth_m ~ paste(
        "Partial mixed layer: integrated 0-90 m because MLD exceeds",
        "the biological profile"
      ),
      mld_used_is_lower_bound ~ paste(
        "Partial mixed layer: MLD is a right-censored lower bound"
      ),
      TRUE ~ "Integrated over exact 0-MLD interval"
    ),
    profile_complete =
      biological_depths_n == length(CORE_DEPTHS_M) &&
      !any_low_effort_sample,
    biovolume_inventory_mm3_m2 = if_else(
      profile_complete,
      integrate_surface_profile(
        profile_depth_m, profile_biovolume_mm3_m3,
        integration_bottom_m, hold_shallowest_to_surface = TRUE
      ),
      NA_real_
    ),
    prefire_reference_biovolume_mm3_m2 = if_else(
      profile_complete,
      integrate_surface_profile(
        prefire_lepto_profile$depth_m,
        prefire_lepto_profile$biovolume_mm3_m3,
        integration_bottom_m, hold_shallowest_to_surface = TRUE
      ),
      NA_real_
    )
  ) %>%
  ungroup() %>%
  mutate(
    n_inventory_mg_m2 = biovolume_inventory_mm3_m2 * N_FACTOR_CENTRAL,
    n_inventory_min_mg_m2 = biovolume_inventory_mm3_m2 * N_FACTOR_MIN,
    n_inventory_max_mg_m2 = biovolume_inventory_mm3_m2 * N_FACTOR_MAX,
    prefire_reference_n_inventory_mg_m2 =
      prefire_reference_biovolume_mm3_m2 * N_FACTOR_CENTRAL,
    leptolyngbya_n_increment_mg_m2 =
      n_inventory_mg_m2 - prefire_reference_n_inventory_mg_m2,
    nonnegative_leptolyngbya_n_increment_mg_m2 = pmax(
      leptolyngbya_n_increment_mg_m2, 0
    ),
    integration_method = paste(
      "Trapezoidal integration over 0-min(MLD, 90 m); 5 m value held",
      "constant through 0-5 m; boundary concentration linearly interpolated"
    )
  ) %>%
  select(-profile_depth_m, -profile_biovolume_mm3_m3)

write_output(
  lepto_mixed_layer_inventory,
  "leptolyngbya_mixed_layer_n_inventory_2021.csv"
)

prefire_lake_n_profile <- lake_n_raw %>%
  filter(Date == MIXED_LAYER_PREFIRE_N_DATE) %>%
  transmute(
    depth_m = as.numeric(Depth),
    DIN = din_ug_n_l,
    TN = tn_ug_n_l
  ) %>%
  arrange(depth_m)
if (nrow(prefire_lake_n_profile) < 2 ||
    any(!is.finite(prefire_lake_n_profile$DIN)) ||
    any(!is.finite(prefire_lake_n_profile$TN))) {
  stop("The pre-fire MLTP nitrogen profile is incomplete.")
}

budget_deposition <- cumulative_deposition %>%
  filter(cutoff_date %in% lepto_mixed_layer_inventory$date) %>%
  transmute(
    date = cutoff_date, analyte,
    cumulative_excess_atmospheric_n_mg_m2 = pmax(
      excess_gapfilled_mg_m2, 0
    ),
    atmospheric_observed_coverage_days = observed_coverage_days,
    atmospheric_missing_coverage_days = missing_coverage_days,
    atmospheric_input_method = paste(
      "Cumulative excess mid-lake bulk deposition since fire ignition;",
      "gap-filled where interval chemistry was censored"
    )
  ) %>%
  bind_rows(crossing(
    date = MIXED_LAYER_PREFIRE_BIO_DATE,
    analyte = c("DIN", "TN"),
    cumulative_excess_atmospheric_n_mg_m2 = 0,
    atmospheric_observed_coverage_days = 0,
    atmospheric_missing_coverage_days = 0,
    atmospheric_input_method =
      "Zero before the 14 August 2021 fire-window start"
  )) %>%
  distinct(date, analyte, .keep_all = TRUE)

mixed_layer_n_budget <- map_dfr(c("DIN", "TN"), function(analyte_name) {
  background_values <- prefire_lake_n_profile[[analyte_name]]
  lepto_mixed_layer_inventory %>%
    mutate(
      analyte = analyte_name,
      background_mixed_layer_n_mg_m2 = map_dbl(
        integration_bottom_m,
        ~ integrate_surface_profile(
          prefire_lake_n_profile$depth_m, background_values, .x
        )
      )
    )
}) %>%
  left_join(budget_deposition, by = c("date", "analyte")) %>%
  mutate(
    assumed_available_n_budget_mg_m2 =
      background_mixed_layer_n_mg_m2 +
      cumulative_excess_atmospheric_n_mg_m2,
    accounting_residual_n_mg_m2 =
      assumed_available_n_budget_mg_m2 -
      nonnegative_leptolyngbya_n_increment_mg_m2,
    background_profile_date = MIXED_LAYER_PREFIRE_N_DATE,
    biological_reference_date = MIXED_LAYER_PREFIRE_BIO_DATE,
    lake_n_station = "MLTP",
    biological_station = "LTP",
    accounting_definition = paste(
      "Residual = pre-fire MLTP profile integrated over the date-specific",
      "LTP 0-min(MLD,90 m) interval + cumulative excess atmospheric input",
      "- nonnegative Leptolyngbya N increase over that same depth interval"
    ),
    inference_limit = paste(
      "Scenario residual, not a measured pool or closed budget; omits",
      "watershed inputs, recycling, losses, and spatial heterogeneity"
    )
  )

write_output(mixed_layer_n_budget, "mixed_layer_n_budget_time_series.csv")

mixed_layer_budget_assumptions <- tribble(
  ~item, ~value, ~units_or_scope,
  "Background lake-N profile date", as.character(MIXED_LAYER_PREFIRE_N_DATE),
  "Latest complete pre-fire MLTP nutrient profile",
  "Biological reference date", as.character(MIXED_LAYER_PREFIRE_BIO_DATE),
  "Last pre-fire LTP Leptolyngbya profile",
  "Mixed-layer depth", "Date-specific LTP density-threshold MLD",
  paste(
    "+0.1 kg m-3 relative to mean surface-referenced TEOS-10 density",
    "at exact 1-5 m bins"
  ),
  "Biological integration", "0-min(MLD, 90 m)",
  "5 m value held through 0-5 m; MLD boundary linearly interpolated",
  "DIN", "NO3 + NH4", "Elemental N; source concentrations in ug N L-1",
  "Operational TN", "NO3 + TKN",
  "NH4 is included in TKN and is not added twice",
  "Residual", "background pool + excess deposition - Leptolyngbya increase",
  "Accounting scenario; not a measured pool or closed budget"
)
write_output(
  mixed_layer_budget_assumptions,
  "mixed_layer_n_budget_assumptions.csv"
)

# Export the vertical profiles used to interpret the budget. The biological
# profile contains an explicit 0 m row carrying the measured 5 m value; the
# MLTP nutrient profile retains only QC-valid elemental-N observations.
lepto_n_profiles_2021 <- lepto_samples %>%
  filter(
    date >= MIXED_LAYER_PREFIRE_BIO_DATE,
    date <= MIXED_LAYER_DISPLAY_END
  ) %>%
  group_by(date) %>%
  group_modify(~ bind_rows(
    tibble(
      depth_m = 0,
      biovolume_mm3_m3 = .x$biovolume_mm3_m3[which.min(.x$depth_m)],
      low_effort_sample = .x$low_effort_sample[which.min(.x$depth_m)]
    ),
    .x %>% select(depth_m, biovolume_mm3_m3, low_effort_sample)
  )) %>%
  ungroup() %>%
  mutate(
    n_concentration_ug_n_l = biovolume_mm3_m3 * N_FACTOR_CENTRAL,
    surface_fill_assumption = depth_m == 0
  ) %>%
  left_join(
    lepto_mixed_layer_inventory %>%
      select(date, mld_used_m, integration_bottom_m, mixed_layer_coverage),
    by = "date"
  )
write_output(lepto_n_profiles_2021, "leptolyngbya_n_profiles_2021.csv")

lake_n_profiles_2021 <- lake_n_raw %>%
  filter(
    Date >= as.Date("2021-07-01"), Date <= MIXED_LAYER_DISPLAY_END,
    Depth <= 100
  ) %>%
  transmute(
    date = Date, sample_id = Sample_ID, depth_m = as.numeric(Depth),
    DIN = din_ug_n_l, TN = tn_ug_n_l
  ) %>%
  pivot_longer(
    cols = c(DIN, TN), names_to = "analyte",
    values_to = "n_concentration_ug_n_l"
  ) %>%
  filter(is.finite(n_concentration_ug_n_l)) %>%
  left_join(mltp_mld, by = "date") %>%
  mutate(
    profile_mld_display_m = pmin(
      coalesce(mixed_layer_depth_m, mixed_layer_depth_lower_bound_m), 100
    )
  )
write_output(lake_n_profiles_2021, "lake_water_n_profiles_2021.csv")

runoff_source <- read_csv(RUNOFF_FILE, show_col_types = FALSE)
runoff_din <- runoff_source %>%
  filter(plot_label %in% c("NH4/NH3 as N", "NO3 + NO2 as N")) %>%
  summarise(
    event_total_load_kg = sum(event_total_load_kg),
    historical_concentration_load_kg = sum(historical_concentration_load_kg),
    net_added_load_kg = sum(net_added_load_kg)
  ) %>%
  mutate(n_pool = "DIN")
runoff_tn <- runoff_source %>%
  filter(plot_label == "Total nitrogen") %>%
  transmute(
    event_total_load_kg,
    historical_concentration_load_kg,
    net_added_load_kg,
    n_pool = "TN"
  )
runoff_comparison <- bind_rows(runoff_din, runoff_tn) %>%
  mutate(
    event_start = as.Date("2021-10-24"),
    event_end = as.Date("2021-10-31"),
    event_total_lake_area_equivalent_mg_m2 =
      event_total_load_kg * 1e6 / LAKE_AREA_M2,
    net_lake_area_equivalent_mg_m2 =
      net_added_load_kg * 1e6 / LAKE_AREA_M2,
    scope = paste(
      "Upper Truckee only; approximate load from sparse chemistry; lake-area",
      "equivalent is not observed whole-lake delivery and is not extrapolated",
      "to Blackwood Creek or the full watershed"
    )
  )
write_output(runoff_comparison, "runoff_n_comparison.csv")

# -----------------------------------------------------------------------------
# 7. Figures
# -----------------------------------------------------------------------------

theme_budget <- function(base_size = 9) {
  theme_bw(base_size = base_size, base_family = "Times New Roman") +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      strip.background = element_rect(fill = "grey95", colour = "grey50"),
      legend.position = "bottom",
      plot.title.position = "plot",
      axis.title = element_text(size = rel(1)),
      axis.text = element_text(colour = "black")
    )
}

daily_2021 <- crossing(
  date = seq.Date(as.Date("2021-01-01"), as.Date("2021-12-31"), by = "day"),
  analyte = c("DIN", "TN")
) %>%
  pmap_dfr(function(date, analyte) {
    daily <- integrate_deposition(analyte, date, date)
    daily %>% transmute(
      date = date,
      analyte = analyte,
      observed_rate_mg_m2_d = if_else(
        observed_coverage_days >= 0.999,
        measured_observed_mg_m2,
        NA_real_
      ),
      gapfilled_rate_mg_m2_d = measured_gapfilled_mg_m2,
      observed_coverage_days
    )
  }) %>%
  mutate(calendar_month = month(date)) %>%
  left_join(monthly_baseline, by = c("calendar_month", "analyte"))

atmospheric_plot <- ggplot(daily_2021, aes(date)) +
  annotate(
    "rect", xmin = FIRE_START, xmax = FIRE_END + days(1),
    ymin = -Inf, ymax = Inf, fill = "#E69F00", alpha = 0.12
  ) +
  geom_ribbon(
    aes(
      ymin = historical_q025_rate_mg_m2_d,
      ymax = historical_q975_rate_mg_m2_d
    ),
    fill = "grey75", alpha = 0.6
  ) +
  geom_line(
    aes(y = historical_median_rate_mg_m2_d),
    colour = "grey30", linewidth = 0.55
  ) +
  geom_line(
    aes(y = gapfilled_rate_mg_m2_d),
    colour = "#56B4E9", linewidth = 0.45, linetype = "22"
  ) +
  geom_line(
    aes(y = observed_rate_mg_m2_d),
    colour = "#0072B2", linewidth = 0.7
  ) +
  facet_wrap(
    ~analyte, ncol = 1, scales = "free_y",
    labeller = as_labeller(c(DIN = "DIN", TN = "Operational TN"))
  ) +
  scale_x_date(date_breaks = "2 months", date_labels = "%b") +
  scale_y_continuous(labels = label_number(accuracy = 0.1)) +
  labs(
    title = "Mid-lake bulk atmospheric nitrogen deposition in 2021",
    subtitle = paste(
      "Blue: observed interval rate; dashed: gap-filled where censored;",
      "grey: 2021-2022 event-excluded monthly median and empirical 95% range"
    ),
    x = NULL, y = expression("N deposition"~(mg~N~m^{-2}~d^{-1}))
  ) +
  theme_budget()

bio_plot_data <- bio_inventory %>%
  filter(
    date >= as.Date("2021-04-01"), date <= as.Date("2022-06-30")
  ) %>%
  mutate(zone_label = factor(
    zone_label,
    levels = zone_dictionary$zone_label
  ))

biomass_plot <- ggplot(bio_plot_data, aes(date, n_inventory_mg_m2)) +
  annotate(
    "rect", xmin = FIRE_START, xmax = FIRE_END + days(1),
    ymin = -Inf, ymax = Inf, fill = "#E69F00", alpha = 0.12
  ) +
  geom_ribbon(
    aes(ymin = n_inventory_min_mg_m2, ymax = n_inventory_max_mg_m2),
    fill = "#009E73", alpha = 0.22
  ) +
  geom_line(colour = "#0072B2", linewidth = 0.7) +
  geom_point(colour = "#0072B2", size = 1.4) +
  facet_wrap(~zone_label, ncol = 1, scales = "free_y") +
  scale_x_date(date_breaks = "2 months", date_labels = "%b\n%Y") +
  scale_y_continuous(labels = label_number(accuracy = 0.1)) +
  labs(
    title = expression(
      "Depth-integrated " * italic(Leptolyngbya) * " standing-stock nitrogen"
    ),
    subtitle = paste(
      "Line: central literature conversion; ribbon: density x N-fraction",
      "sensitivity envelope; only upper/deeper bands omit 40-60 m"
    ),
    x = NULL, y = expression("Standing-stock N"~(mg~N~m^{-2}))
  ) +
  theme_budget()

mc_for_plot <- mc_summary %>%
  select(
    input_window, analyte,
    estimate = excess_deposition_median_mg_m2,
    lower = excess_deposition_q025_mg_m2,
    upper = excess_deposition_q975_mg_m2
  ) %>%
  mutate(component = paste("Excess", analyte))

bio_for_plot <- mc_summary %>%
  group_by(input_window) %>%
  summarise(
    estimate = mean(biological_peak_excess_median_mg_m2),
    lower = mean(biological_peak_excess_q025_mg_m2),
    upper = mean(biological_peak_excess_q975_mg_m2),
    .groups = "drop"
  ) %>%
  mutate(analyte = "Biomass", component = "Peak Leptolyngbya stock")

mass_plot_data <- bind_rows(mc_for_plot, bio_for_plot) %>%
  mutate(
    component = factor(
      component,
      levels = c("Excess DIN", "Excess TN", "Peak Leptolyngbya stock")
    ),
    input_window = recode(
      input_window,
      fire_start_to_fire_end = "Input through fire end",
      fire_start_to_biological_peak = "Input through biological peak"
    ),
    input_window = factor(
      input_window,
      levels = c("Input through fire end", "Input through biological peak")
    )
  )

mass_plot <- ggplot(
  mass_plot_data,
  aes(component, estimate, fill = component)
) +
  geom_col(width = 0.65, colour = "grey20", linewidth = 0.25) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.16) +
  facet_wrap(~input_window, ncol = 2) +
  scale_fill_manual(values = c(
    "Excess DIN" = "#0072B2",
    "Excess TN" = "#D55E00",
    "Peak Leptolyngbya stock" = "#009E73"
  )) +
  scale_x_discrete(labels = c(
    "Excess DIN" = "Excess DIN",
    "Excess TN" = "Excess TN",
    "Peak Leptolyngbya stock" = expression(
      "Peak " * italic(Leptolyngbya) * " stock"
    )
  )) +
  scale_y_continuous(labels = label_number(accuracy = 1), expand = expansion(mult = c(0, 0.08))) +
  labs(
    title = "Partial nitrogen mass balance",
    subtitle = paste(
      "Bars show sensitivity medians; intervals are 2.5-97.5% ensemble",
      "quantiles, not confidence intervals"
    ),
    x = NULL, y = expression("N inventory or input"~(mg~N~m^{-2}))
  ) +
  guides(fill = "none") +
  theme_budget() +
  theme(axis.text.x = element_text(angle = 22, hjust = 1))

mixed_layer_budget_plot_data <- mixed_layer_n_budget %>%
  filter(
    date <= MIXED_LAYER_DISPLAY_END,
    is.finite(assumed_available_n_budget_mg_m2),
    is.finite(nonnegative_leptolyngbya_n_increment_mg_m2),
    is.finite(accounting_residual_n_mg_m2)
  ) %>%
  select(
    date, analyte, mixed_layer_coverage,
    assumed_available_n_budget_mg_m2,
    cumulative_excess_atmospheric_n_mg_m2,
    nonnegative_leptolyngbya_n_increment_mg_m2,
    accounting_residual_n_mg_m2
  ) %>%
  pivot_longer(
    cols = ends_with("_mg_m2"),
    names_to = "component", values_to = "n_mg_m2"
  ) %>%
  mutate(
    component = recode(
      component,
      assumed_available_n_budget_mg_m2 = "Assumed available N budget",
      cumulative_excess_atmospheric_n_mg_m2 =
        "Cumulative excess atmospheric N added",
      nonnegative_leptolyngbya_n_increment_mg_m2 =
        "Leptolyngbya N increase",
      accounting_residual_n_mg_m2 = "Accounting residual N"
    ),
    component = factor(
      component,
      levels = c(
        "Assumed available N budget",
        "Cumulative excess atmospheric N added",
        "Leptolyngbya N increase",
        "Accounting residual N"
      )
    ),
    coverage = if_else(
      str_detect(mixed_layer_coverage, fixed("Partial")),
      "0-90 m partial mixed layer", "Exact 0-MLD interval"
    )
  )

mixed_layer_budget_plot <- ggplot(
  mixed_layer_budget_plot_data,
  aes(date, n_mg_m2, colour = component, linetype = component)
) +
  annotate(
    "rect", xmin = FIRE_START, xmax = FIRE_END + days(1),
    ymin = -Inf, ymax = Inf, fill = "#E69F00", alpha = 0.10
  ) +
  geom_line(linewidth = 0.75) +
  geom_point(aes(shape = coverage), size = 2.0, stroke = 0.6) +
  facet_wrap(
    ~analyte, ncol = 1, scales = "free_y",
    labeller = as_labeller(c(DIN = "DIN", TN = "Operational TN"))
  ) +
  scale_colour_manual(values = c(
    "Assumed available N budget" = "#000000",
    "Cumulative excess atmospheric N added" = "#0072B2",
    "Leptolyngbya N increase" = "#009E73",
    "Accounting residual N" = "#D55E00"
  )) +
  scale_linetype_manual(values = c(
    "Assumed available N budget" = "solid",
    "Cumulative excess atmospheric N added" = "22",
    "Leptolyngbya N increase" = "solid",
    "Accounting residual N" = "42"
  )) +
  scale_shape_manual(values = c(
    "Exact 0-MLD interval" = 16,
    "0-90 m partial mixed layer" = 17
  )) +
  scale_x_date(date_breaks = "1 month", date_labels = "%b") +
  scale_y_continuous(labels = label_number(accuracy = 1)) +
  labs(
    title = expression(
      "Time-varying mixed-layer N accounting for " * italic(Leptolyngbya)
    ),
    subtitle = paste(
      "Budget = 6 Aug pre-fire MLTP profile integrated to each LTP MLD",
      "+ cumulative excess deposition; residual = budget - bloom N increase"
    ),
    x = NULL, y = expression("Nitrogen"~(mg~N~m^{-2})),
    colour = NULL, linetype = NULL, shape = NULL
  ) +
  theme_budget() +
  theme(legend.box = "vertical")

profile_dates <- sort(unique(lepto_n_profiles_2021$date))
profile_palette <- setNames(
  c("#0072B2", "#56B4E9", "#009E73", "#E69F00", "#D55E00", "#CC79A7")[
    seq_along(profile_dates)
  ],
  as.character(profile_dates)
)

lepto_profile_markers <- lepto_n_profiles_2021 %>%
  group_by(date) %>%
  group_modify(~ tibble(
    depth_m = unique(.x$integration_bottom_m)[[1]],
    n_concentration_ug_n_l = profile_value_at_depth(
      .x$depth_m, .x$n_concentration_ug_n_l,
      unique(.x$integration_bottom_m)[[1]],
      hold_shallowest_to_surface = TRUE
    ),
    coverage = unique(.x$mixed_layer_coverage)[[1]]
  )) %>%
  ungroup()

lepto_profile_plot <- ggplot(
  lepto_n_profiles_2021,
  aes(n_concentration_ug_n_l, depth_m, colour = factor(date), group = date)
) +
  geom_path(linewidth = 0.7) +
  geom_point(size = 1.5) +
  geom_point(
    data = lepto_profile_markers,
    aes(shape = str_detect(coverage, fixed("Partial"))),
    size = 2.8, stroke = 0.8
  ) +
  scale_y_reverse(limits = c(90, 0), breaks = seq(0, 90, 15)) +
  scale_x_continuous(labels = label_number(accuracy = 0.1)) +
  scale_colour_manual(
    values = profile_palette,
    labels = format(as.Date(names(profile_palette)), "%d %b")
  ) +
  scale_shape_manual(
    values = c(`FALSE` = 18, `TRUE` = 17),
    labels = c(`FALSE` = "Exact MLD", `TRUE` = "MLD deeper than 90 m")
  ) +
  labs(
    title = expression(italic(Leptolyngbya) * " nitrogen profiles in 2021"),
    subtitle = paste(
      "LTP; diamonds mark exact MLD and triangle marks the 90 m profile",
      "limit when the mixed layer is deeper"
    ),
    x = expression("Biomass N concentration"~(mu*g~N~L^{-1})),
    y = "Depth (m)", colour = "Date", shape = NULL
  ) +
  theme_budget()

lake_profile_markers <- lake_n_profiles_2021 %>%
  group_by(date, analyte) %>%
  group_modify(~ tibble(
    depth_m = unique(.x$profile_mld_display_m)[[1]],
    n_concentration_ug_n_l = profile_value_at_depth(
      .x$depth_m, .x$n_concentration_ug_n_l,
      unique(.x$profile_mld_display_m)[[1]]
    )
  )) %>%
  ungroup() %>%
  filter(is.finite(depth_m), is.finite(n_concentration_ug_n_l))

lake_profile_dates <- sort(unique(lake_n_profiles_2021$date))
lake_profile_palette <- setNames(
  c("#0072B2", "#56B4E9", "#009E73", "#E69F00", "#D55E00", "#CC79A7")[
    seq_along(lake_profile_dates)
  ],
  as.character(lake_profile_dates)
)

lake_n_profile_plot <- ggplot(
  lake_n_profiles_2021,
  aes(n_concentration_ug_n_l, depth_m, colour = factor(date), group = date)
) +
  geom_path(linewidth = 0.7) +
  geom_point(size = 1.5) +
  geom_point(data = lake_profile_markers, shape = 18, size = 2.8) +
  facet_wrap(
    ~analyte, ncol = 2, scales = "free_x",
    labeller = as_labeller(c(DIN = "DIN", TN = "Operational TN"))
  ) +
  scale_y_reverse(limits = c(100, 0), breaks = seq(0, 100, 20)) +
  scale_x_continuous(labels = label_number(accuracy = 1)) +
  scale_colour_manual(
    values = lake_profile_palette,
    labels = format(as.Date(names(lake_profile_palette)), "%d %b")
  ) +
  labs(
    title = "MLTP nitrogen profiles in 2021",
    subtitle = paste(
      "QC-valid elemental-N concentrations; diamonds mark the interpolated",
      "concentration at each date's MLTP density-threshold MLD"
    ),
    x = expression("Water-column N concentration"~(mu*g~N~L^{-1})),
    y = "Depth (m)", colour = "Date"
  ) +
  theme_budget()

save_figure_pair <- function(plot, stem, width, height) {
  ggsave(
    file.path(FIGURE_DIR, paste0(stem, ".png")),
    plot = plot, width = width, height = height, units = "in", dpi = 600,
    bg = "white"
  )
  ggsave(
    file.path(FIGURE_DIR, paste0(stem, ".pdf")),
    plot = plot, width = width, height = height, units = "in",
    device = cairo_pdf, bg = "white"
  )
}

save_figure_pair(atmospheric_plot, "atmospheric_n_deposition_2021", 7.09, 5.4)
save_figure_pair(biomass_plot, "leptolyngbya_n_inventory_2021_2022", 7.09, 6.2)
save_figure_pair(mass_plot, "nitrogen_mass_balance", 7.09, 4.5)
save_figure_pair(
  mixed_layer_budget_plot, "mixed_layer_n_budget_2021", 7.09, 6.2
)
save_figure_pair(
  lepto_profile_plot, "leptolyngbya_n_profiles_2021", 7.09, 5.2
)
save_figure_pair(lake_n_profile_plot, "lake_water_n_profiles_2021", 7.09, 5.2)

# -----------------------------------------------------------------------------
# 8. Validation and generated Results-style summary
# -----------------------------------------------------------------------------

fire_validation <- integrate_deposition("DIN", FIRE_START, FIRE_END)
wy2021_din <- integrate_deposition(
  "DIN", as.Date("2020-10-01"), as.Date("2021-09-30")
)$measured_gapfilled_mg_m2
wy2021_tn <- integrate_deposition(
  "TN", as.Date("2020-10-01"), as.Date("2021-09-30")
)$measured_gapfilled_mg_m2
mixed_layer_budget_identity_error <- mixed_layer_n_budget %>%
  transmute(
    error = abs(
      accounting_residual_n_mg_m2 -
        (assumed_available_n_budget_mg_m2 -
           nonnegative_leptolyngbya_n_increment_mg_m2)
    )
  ) %>%
  summarise(max_error = max(error, na.rm = TRUE)) %>%
  pull(max_error)
mixed_layer_peak_inventory <- lepto_mixed_layer_inventory %>%
  filter(date == PEAK_DATE)

validations <- tribble(
  ~check, ~passed, ~value, ~expected_or_tolerance, ~scientific_reason,
  "Workbook declares interval loads in g/ha", workbook_has_interval_units,
  as.character(workbook_has_interval_units), "TRUE",
  "Prevents the known factor-of-ten atmospheric-load error",
  "Workbook declares daily loads in g/ha/day", workbook_has_daily_units,
  as.character(workbook_has_daily_units), "TRUE",
  "Confirms stripped CSV units",
  "Workbook labels NO3-N and NH4-N", workbook_has_n_labels,
  as.character(workbook_has_n_labels), "TRUE",
  "No ion-to-element molecular-weight conversion is applied",
  "Lake metadata declares concentrations in micrograms per liter",
  lake_metadata_has_ug_l,
  as.character(lake_metadata_has_ug_l), "TRUE",
  "Prevents the known ug/L versus umol/L interpretation conflict",
  "Lake metadata defines NO3 field as nitrate plus nitrite",
  lake_metadata_has_nox_definition,
  as.character(lake_metadata_has_nox_definition), "TRUE",
  "The source field is treated as oxidized N rather than nitrate alone",
  "Lake metadata identifies total Kjeldahl nitrogen",
  lake_metadata_has_tkn_definition,
  as.character(lake_metadata_has_tkn_definition), "TRUE",
  "Supports TN = TKN + oxidized N without adding NH4 twice",
  "Central direct conversion equals requested value",
  abs(DIRECT_N_CONVERSION_UG_PER_UM3 - 3.102e-8) < 1e-14,
  format(DIRECT_N_CONVERSION_UG_PER_UM3, scientific = TRUE), "3.102e-8 ug/um3",
  "Independent dimensional verification",
  "Calendar boundary is true local midnight",
  as.Date(as_local_midnight(FIRE_START), tz = TZ_LOCAL) == FIRE_START &&
    hour(as_local_midnight(FIRE_START)) == 0,
  format(as_local_midnight(FIRE_START), "%Y-%m-%d %H:%M %z"),
  "2021-08-14 00:00 local time",
  "Prevents a hidden 7-8 hour shift in all interval-overlap calculations",
  "Rebuilt and processed fixed-depth profiles agree",
  max_profile_identity_error < 1e-10,
  format(max_profile_identity_error, scientific = TRUE), "<1e-10 mm3/m2",
  "Confirms use of the shared zero-filling helper and trapezoidal integration",
  "Every processed strict profile matched a rebuilt profile",
  profile_identity_unmatched_n == 0,
  as.character(profile_identity_unmatched_n), "0 unmatched profiles",
  "Prevents max-error validation from silently ignoring unmatched dates",
  "All deposition intervals have positive duration",
  all(dep$interval_days > 0), as.character(min(dep$interval_days)), ">0 days",
  "Required for exact interval prorating",
  "DIN identity matches NO3-N + NH4-N",
  max(dep$din_identity_error_g_ha, na.rm = TRUE) <= 0.02,
  as.character(max(dep$din_identity_error_g_ha, na.rm = TRUE)), "<=0.02 g/ha",
  "Rounding-level source validation",
  "TN identity matches NO3-N + TKN",
  max(dep$tn_identity_error_g_ha, na.rm = TRUE) <= 0.02,
  as.character(max(dep$tn_identity_error_g_ha, na.rm = TRUE)), "<=0.02 g/ha",
  "Avoids NH4 double-counting within TKN",
  "Fire-window collection coverage is complete",
  abs(fire_validation$observed_coverage_days - 69) < 0.01,
  as.character(fire_validation$observed_coverage_days), "69 days",
  "No gap filling is needed for the primary fire-window input",
  "Peak date reproduces profile audit", PEAK_DATE == as.Date("2021-11-29"),
  as.character(PEAK_DATE), "2021-11-29",
  "Checks event-window peak selection",
  "Peak central N reproduces independent calculation",
  abs(peak_stock_increment$peak_n_inventory_mg_m2 - 267.803) < 0.01,
  as.character(peak_stock_increment$peak_n_inventory_mg_m2),
  "267.803 +/- 0.01 mg N/m2",
  "Checks biological conversion and integration",
  "All 2021 mixed-layer biological dates have an exact LTP MLD",
  all(
    is.finite(lepto_mixed_layer_inventory$mixed_layer_depth_m) &
      !lepto_mixed_layer_inventory$mld_used_is_lower_bound
  ),
  paste(
    sum(is.finite(lepto_mixed_layer_inventory$mixed_layer_depth_m)),
    nrow(lepto_mixed_layer_inventory), sep = " / "
  ),
  "6 / 6 exact MLD values",
  "Avoids silently substituting an interpolated or censored integration depth",
  "Peak mixed-layer Leptolyngbya N reproduces profile integration",
  abs(mixed_layer_peak_inventory$n_inventory_mg_m2 - 291.87794) < 0.001,
  as.character(mixed_layer_peak_inventory$n_inventory_mg_m2),
  "291.87794 +/- 0.001 mg N/m2",
  "Checks 0-5 m surface fill and exact 50.77 m boundary interpolation",
  "Mixed-layer accounting residual identity closes arithmetically",
  mixed_layer_budget_identity_error < 1e-10,
  format(mixed_layer_budget_identity_error, scientific = TRUE), "<1e-10 mg N/m2",
  "Confirms residual = assumed budget - nonnegative bloom N increase",
  "Workbook WY2021 DIN row converts to the TERC report total",
  abs(workbook_wy2021$din_mg_m2 - 445.8815) < 0.01,
  as.character(workbook_wy2021$din_mg_m2), "445.8815 +/- 0.01 mg N/m2",
  "Direct workbook/report unit cross-check",
  "Workbook WY2021 TN row converts to the TERC report total",
  abs(workbook_wy2021$tn_mg_m2 - 591.6737) < 0.01,
  as.character(workbook_wy2021$tn_mg_m2), "591.6737 +/- 0.01 mg N/m2",
  "Direct workbook/report unit cross-check",
  "Exact QA-screened WY2021 DIN reconstruction is within 10% of annual row",
  abs(wy2021_din - workbook_wy2021$din_mg_m2) /
    workbook_wy2021$din_mg_m2 < 0.10,
  paste(wy2021_din, workbook_wy2021$din_mg_m2, sep = " / "),
  "reconstruction / workbook; relative difference <10%",
  paste(
    "Annual summary and exact-window reconstruction differ in boundary-bucket",
    "assignment and censored-interval treatment"
  ),
  "Exact QA-screened WY2021 TN reconstruction is within 10% of annual row",
  abs(wy2021_tn - workbook_wy2021$tn_mg_m2) /
    workbook_wy2021$tn_mg_m2 < 0.10,
  paste(wy2021_tn, workbook_wy2021$tn_mg_m2, sep = " / "),
  "reconstruction / workbook; relative difference <10%",
  paste(
    "Annual summary and exact-window reconstruction differ in boundary-bucket",
    "assignment and censored-interval treatment"
  )
)
write_output(validations, "validation_checks.csv")

critical_checks <- validations %>%
  filter(check %in% c(
    "Workbook declares interval loads in g/ha",
    "Lake metadata declares concentrations in micrograms per liter",
    "Lake metadata defines NO3 field as nitrate plus nitrite",
    "Lake metadata identifies total Kjeldahl nitrogen",
    "Central direct conversion equals requested value",
    "Calendar boundary is true local midnight",
    "Rebuilt and processed fixed-depth profiles agree",
    "Every processed strict profile matched a rebuilt profile",
    "All deposition intervals have positive duration",
    "DIN identity matches NO3-N + NH4-N",
    "TN identity matches NO3-N + TKN",
    "Fire-window collection coverage is complete",
    "Peak date reproduces profile audit",
    "All 2021 mixed-layer biological dates have an exact LTP MLD",
    "Peak mixed-layer Leptolyngbya N reproduces profile integration",
    "Mixed-layer accounting residual identity closes arithmetically"
  ))
if (!all(critical_checks$passed)) {
  stop(
    "One or more critical validation checks failed: ",
    paste(critical_checks$check[!critical_checks$passed], collapse = "; ")
  )
}

fire_rows <- mass_balance_summary %>%
  filter(input_window == "fire_start_to_fire_end")
peak_rows <- mass_balance_summary %>%
  filter(input_window == "fire_start_to_biological_peak")
fire_din <- fire_rows %>% filter(analyte == "DIN")
fire_tn <- fire_rows %>% filter(analyte == "TN")
peak_din <- peak_rows %>% filter(analyte == "DIN")
peak_tn <- peak_rows %>% filter(analyte == "TN")
fire_mc_din <- mc_summary %>%
  filter(input_window == "fire_start_to_fire_end", analyte == "DIN")
fire_mc_tn <- mc_summary %>%
  filter(input_window == "fire_start_to_fire_end", analyte == "TN")
surface_event_n <- lake_n_context %>%
  filter(Date >= FIRE_START, Date <= PEAK_DATE)
runoff_din_context <- runoff_comparison %>% filter(n_pool == "DIN")
runoff_tn_context <- runoff_comparison %>% filter(n_pool == "TN")
upper_peak_context <- bio_inventory %>%
  filter(
    zone == "upper_5_40", date >= FIRE_START,
    date <= as.Date("2022-06-30")
  ) %>%
  slice_max(n_inventory_mg_m2, n = 1, with_ties = FALSE)
deeper_peak_context <- bio_inventory %>%
  filter(
    zone == "deeper_60_90", date >= FIRE_START,
    date <= as.Date("2022-06-30")
  ) %>%
  slice_max(n_inventory_mg_m2, n = 1, with_ties = FALSE)
mixed_layer_peak_din <- mixed_layer_n_budget %>%
  filter(date == PEAK_DATE, analyte == "DIN")
mixed_layer_peak_tn <- mixed_layer_n_budget %>%
  filter(date == PEAK_DATE, analyte == "TN")

results_lines <- c(
  "# Results-style summary",
  "",
  sprintf(
    paste(
      "Using the literature-based central conversion (330 fg dry weight",
      "um^-3 and 9.4%% N by dry mass), the depth-integrated *Leptolyngbya*",
      "standing-stock N inventory at LTP peaked on %s at %.1f mg N m^-2",
      "across the observed 5-90 m layer. This was a %.1f mg N m^-2 increase",
      "from the last pre-fire profile on %s. The seasonally matched",
      "2005-2020 median was zero; this baseline reflects the zero-inflated",
      "historical record."
    ),
    format(peak_stock_increment$peak_date),
    peak_stock_increment$peak_n_inventory_mg_m2,
    peak_stock_increment$peak_minus_last_prefire_n_mg_m2,
    format(peak_stock_increment$last_prefire_date)
  ),
  "",
  sprintf(
    paste(
      "Using the date-specific LTP mixed layer instead of the fixed 5-90 m",
      "layer, the 29 November profile contained %.1f mg N m^-2 over",
      "0-%.1f m. In the explicit accounting scenario, the 6 August",
      "pre-fire MLTP profile contributed %.1f mg DIN m^-2 over that depth",
      "and cumulative excess DIN deposition contributed %.1f mg N m^-2,",
      "giving an assumed available budget of %.1f mg N m^-2 and a signed",
      "residual of %.1f mg N m^-2 after subtracting the %.1f mg N m^-2",
      "Leptolyngbya increase. The operational-TN residual was %.1f mg N",
      "m^-2 because the pre-existing TKN + oxidized-N pool dominated that",
      "accounting basis. Residuals are scenarios, not measured pools."
    ),
    mixed_layer_peak_inventory$n_inventory_mg_m2,
    mixed_layer_peak_inventory$integration_bottom_m,
    mixed_layer_peak_din$background_mixed_layer_n_mg_m2,
    mixed_layer_peak_din$cumulative_excess_atmospheric_n_mg_m2,
    mixed_layer_peak_din$assumed_available_n_budget_mg_m2,
    mixed_layer_peak_din$accounting_residual_n_mg_m2,
    mixed_layer_peak_din$nonnegative_leptolyngbya_n_increment_mg_m2,
    mixed_layer_peak_tn$accounting_residual_n_mg_m2
  ),
  "",
  sprintf(
    paste(
      "The upper 5-40 m band peaked with the total inventory on %s at %.1f",
      "mg N m^-2, whereas the deeper 60-90 m band peaked later, on %s, at",
      "%.1f mg N m^-2. These partial bands omit the 40-60 m transition and",
      "describe changes in vertical distribution without identifying their cause."
    ),
    format(upper_peak_context$date),
    upper_peak_context$n_inventory_mg_m2,
    format(deeper_peak_context$date),
    deeper_peak_context$n_inventory_mg_m2
  ),
  "",
  sprintf(
    paste(
      "After converting the source workbook's g ha^-1 loads to mg m^-2 and",
      "prorating the approximately 10-day collection intervals, measured",
      "bulk deposition during the 69-day fire window was %.1f mg DIN m^-2",
      "and %.1f mg total N m^-2. Same-month 2021-2022 event-excluded",
      "baselines were %.1f and %.1f mg N m^-2, respectively, leaving",
      "estimated excesses of %.1f mg DIN m^-2 and %.1f mg total N m^-2."
    ),
    fire_din$measured_gapfilled_mg_m2,
    fire_tn$measured_gapfilled_mg_m2,
    fire_din$historical_baseline_mg_m2,
    fire_tn$historical_baseline_mg_m2,
    fire_din$excess_atmospheric_n_mg_m2,
    fire_tn$excess_atmospheric_n_mg_m2
  ),
  "",
  sprintf(
    paste(
      "Baseline choice was consequential near the sufficiency threshold.",
      "Using all non-2021 years gave fire-window input-to-stock ratios of",
      "%.2f (DIN) and %.2f (total N); restricting the reference to pre-2021",
      "years gave %.2f and %.2f, respectively."
    ),
    fire_din$all_non2021_baseline_input_to_peak_stock_ratio,
    fire_tn$all_non2021_baseline_input_to_peak_stock_ratio,
    fire_din$prefire_baseline_input_to_peak_stock_ratio,
    fire_tn$prefire_baseline_input_to_peak_stock_ratio
  ),
  "",
  sprintf(
    paste(
      "Under the deliberately limiting assumption of 100%% bioavailability",
      "and retention, fire-window excess deposition was equivalent to %.2f",
      "times (DIN) or %.2f times (total N) the central peak incremental",
      "standing stock. Cumulative excess deposition through the observed",
      "peak gave ratios of %.2f and %.2f, respectively, but the interval",
      "from 16-30 November was censored and therefore gap-filled."
    ),
    fire_din$central_input_to_peak_stock_ratio,
    fire_tn$central_input_to_peak_stock_ratio,
    peak_din$central_input_to_peak_stock_ratio,
    peak_tn$central_input_to_peak_stock_ratio
  ),
  "",
  sprintf(
    paste(
      "Across the sensitivity ensemble, the 2.5-97.5%% range for peak",
      "standing-stock N was %.1f-%.1f mg N m^-2. Fire-window theoretical",
      "input-to-stock ratios spanned %.2f-%.2f for DIN and %.2f-%.2f for",
      "total N. After sampling bioavailability and retention from 0.25 to",
      "1, the corresponding effective-ratio ranges were %.2f-%.2f and",
      "%.2f-%.2f. These are parameter-sensitivity ranges rather than",
      "confidence intervals or source-attribution probabilities."
    ),
    fire_mc_din$biological_peak_excess_q025_mg_m2,
    fire_mc_din$biological_peak_excess_q975_mg_m2,
    fire_mc_din$theoretical_ratio_q025,
    fire_mc_din$theoretical_ratio_q975,
    fire_mc_tn$theoretical_ratio_q025,
    fire_mc_tn$theoretical_ratio_q975,
    fire_mc_din$effective_ratio_q025,
    fire_mc_din$effective_ratio_q975,
    fire_mc_tn$effective_ratio_q025,
    fire_mc_tn$effective_ratio_q975
  ),
  "",
  paste(
    "The comparison therefore shows that estimated 2021 excess bulk N",
    "relative to seasonal baseline was of the same order as the observed",
    "peak *Leptolyngbya* standing-stock increment, so atmospheric N was",
    "potentially sufficient only under high",
    "bioavailability and retention. Lower availability or retention creates",
    "a residual requirement that could be met by pre-existing dissolved N,",
    "entrainment, watershed inputs, or internal remineralization.",
    "Within-bloom recycling can reduce replacement demand after turnover but",
    "cannot create N mass within the bloom. The available data do not support",
    "an empirical gross-production budget or establish N fixation."
  ),
  "",
  sprintf(
    paste(
      "On the %d available <=10 m sampling dates during the observed",
      "accumulation interval (%s), surface-water DIN ranged from %.2f to",
      "%.2f ug N L^-1, compared with same-month historical medians of",
      "%.2f-%.2f ug N L^-1. This concentration context does not identify",
      "uptake. The monitored October 24-31 Upper Truckee event had estimated",
      "loads %.0f kg DIN and %.0f kg total N above historical-concentration",
      "expectations; their",
      "lake-area equivalents were only %.2f and %.2f mg N m^-2 and are not",
      "whole-watershed or observed lake-wide loads."
    ),
    nrow(surface_event_n),
    paste(format(surface_event_n$Date), collapse = " and "),
    min(surface_event_n$din_ug_n_l, na.rm = TRUE),
    max(surface_event_n$din_ug_n_l, na.rm = TRUE),
    min(surface_event_n$historical_din_median_ug_n_l, na.rm = TRUE),
    max(surface_event_n$historical_din_median_ug_n_l, na.rm = TRUE),
    runoff_din_context$net_added_load_kg,
    runoff_tn_context$net_added_load_kg,
    runoff_din_context$net_lake_area_equivalent_mg_m2,
    runoff_tn_context$net_lake_area_equivalent_mg_m2
  ),
  "",
  paste(
    "This is a constrained partial mass balance. The atmospheric collector",
    "measures bulk wet and dry deposition and does not isolate the Caldor",
    "fraction; comparison years also include other fires. The biological",
    "inventory is local to LTP, the deposition record is local to MLTP, and",
    "neither is spatially resolved across Lake Tahoe. Observational timing",
    "and association do not establish that atmospheric N caused the bloom."
  )
)
writeLines(results_lines, file.path(OUTPUT_DIR, "results_style_summary.md"))
writeLines(
  capture.output(sessionInfo()),
  file.path(OUTPUT_DIR, "session_info.txt")
)

message("Nitrogen-budget analysis complete. Outputs: ", OUTPUT_DIR)
