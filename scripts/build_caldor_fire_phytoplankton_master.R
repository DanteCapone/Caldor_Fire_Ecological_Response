# =============================================================================
# build_caldor_fire_phytoplankton_master.R
# Caldor Fire Ecosystem Response Project
#
# Purpose: Combine the long-term Master 3 phytoplankton records with the
#          curated 2019-2025 LTP/MLTP counts-biovolume workbook.
#
# Output:
#   data/lake_environmental_data/phytoplankton/caldor_fire_phytoplankton_master.csv
#   data/lake_environmental_data/phytoplankton/caldor_fire_phytoplankton_master.xlsx
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(openxlsx)
  library(writexl)
  library(lubridate)
})

PHYTO_DIR <- file.path("data", "lake_environmental_data", "phytoplankton")

OLD_FILE <- file.path(PHYTO_DIR, "PhytoData_LTP_MLTP_2019-2025_counts_biovolume.xlsx")
NEW_FILE <- file.path(PHYTO_DIR, "Phytoplankton_Master_3_Data_LT_20200227.xlsx")

OUT_CSV  <- file.path(PHYTO_DIR, "caldor_fire_phytoplankton_master.csv")
OUT_XLSX <- file.path(PHYTO_DIR, "caldor_fire_phytoplankton_master.xlsx")

UNIT_BIOVOL_COL <- paste0("Unit_biovolume_(", intToUtf8(181), "m3)")

parse_excel_date <- function(x) {
  if (inherits(x, "Date")) return(x)
  if (inherits(x, "POSIXt")) return(as.Date(x))

  x <- trimws(as.character(x))
  d_iso <- suppressWarnings(as.Date(x, format = "%Y-%m-%d"))
  n <- suppressWarnings(as.numeric(x))
  d_serial <- as.Date(n, origin = as.Date("1899-12-30"))
  coalesce(d_iso, d_serial)
}

unit_col <- function(x) {
  hit <- grep("^Unit[_ ]biovolume|^Unit_biovolume", names(x), value = TRUE)
  if (length(hit) == 0) stop("Could not find a unit biovolume column.")
  hit[[1]]
}

standard_master_cols <- c(
  "Project_name",
  "Station_ID",
  "Event_ID",
  "Date",
  "Sample_type",
  "Depth_(m)",
  "Collection_depth_range_(m)",
  "Phylum",
  "Taxon",
  "Abundance_(units/L)",
  "Counting_unit",
  UNIT_BIOVOL_COL,
  "Total_biovolume",
  "Source_file",
  "Source_sheet"
)

old_ltp_raw <- read_excel(
  OLD_FILE,
  sheet = "LTP_2019-2025",
  col_types = c("text", "text", "text", "text", "text", "numeric",
                "text", "text", "numeric", "text", "numeric")
)
old_ltp_unit <- unit_col(old_ltp_raw)

old_ltp <- old_ltp_raw %>%
  transmute(
    Project_name = Project_name,
    Station_ID = Station_ID,
    Event_ID = Event_ID,
    Date = parse_excel_date(Date),
    Sample_type = Sample_type,
    `Depth_(m)` = as.numeric(.data[["Depth_(m)"]]),
    `Collection_depth_range_(m)` = NA_character_,
    Phylum = Phylum,
    Taxon = Taxon,
    `Abundance_(units/L)` = as.numeric(.data[["Abundance_(units/L)"]]),
    Counting_unit = Counting_unit,
    unit_biovolume_um3 = as.numeric(.data[[old_ltp_unit]]),
    Total_biovolume = `Abundance_(units/L)` * unit_biovolume_um3 / 1e6,
    Source_file = basename(OLD_FILE),
    Source_sheet = "LTP_2019-2025"
  ) %>%
  rename(!!UNIT_BIOVOL_COL := unit_biovolume_um3)

old_mltp_raw <- read_excel(
  OLD_FILE,
  sheet = "MLTP_2019-2025",
  col_types = c("text", "text", "text", "text", "text", "text",
                "text", "text", "numeric", "text", "numeric")
)
old_mltp_unit <- unit_col(old_mltp_raw)

old_mltp <- old_mltp_raw %>%
  transmute(
    Project_name = Project_name,
    Station_ID = Station_ID,
    Event_ID = Event_ID,
    Date = parse_excel_date(Date),
    Sample_type = Sample_type,
    `Depth_(m)` = NA_real_,
    `Collection_depth_range_(m)` = as.character(.data[["Collection_depth_range_(m)"]]),
    Phylum = Phylum,
    Taxon = Taxon,
    `Abundance_(units/L)` = as.numeric(.data[["Abundance_(units/L)"]]),
    Counting_unit = Counting_unit,
    unit_biovolume_um3 = as.numeric(.data[[old_mltp_unit]]),
    Total_biovolume = `Abundance_(units/L)` * unit_biovolume_um3 / 1e6,
    Source_file = basename(OLD_FILE),
    Source_sheet = "MLTP_2019-2025"
  ) %>%
  rename(!!UNIT_BIOVOL_COL := unit_biovolume_um3)

old_master <- bind_rows(old_ltp, old_mltp)

old_start_dates <- old_master %>%
  group_by(Station_ID) %>%
  summarise(first_old_date = min(Date, na.rm = TRUE), .groups = "drop")

# openxlsx handles this workbook without trying to materialize the inflated
# blank range that causes readxl to fail on this file.
new_raw <- read.xlsx(
  NEW_FILE,
  sheet = "Phytoplankton_Master_3_Data",
  cols = c(1, 2, 4, 5, 6, 7, 8, 16, 19, 20),
  detectDates = FALSE,
  check.names = FALSE
)

new_master <- new_raw %>%
  transmute(
    Project_name = "Lake Tahoe Phytoplankton",
    Station_ID = as.character(Station),
    Event_ID = as.character(Sample_ID),
    Date = as.Date(as.numeric(.data[["Sample.Date"]]), origin = "1899-12-30"),
    Sample_type = as.character(.data[["Sample.Type"]]),
    `Depth_(m)` = suppressWarnings(as.numeric(Depth)),
    `Collection_depth_range_(m)` = NA_character_,
    Phylum = as.character(Phyto_Group),
    Taxon = as.character(Species_Name),
    `Abundance_(units/L)` = as.numeric(.data[["Total.abundance.(cells/L)"]]),
    Counting_unit = NA_character_,
    unit_biovolume_um3 = as.numeric(.data[["Unit.biovolume"]]),
    reported_total_biovolume = as.numeric(.data[["Total.biovolume"]]),
    calculated_total_biovolume =
      `Abundance_(units/L)` * unit_biovolume_um3 / 1e6,
    Total_biovolume = if_else(
      is.na(reported_total_biovolume) |
        (reported_total_biovolume <= 0 &
           `Abundance_(units/L)` > 0 & unit_biovolume_um3 > 0),
      calculated_total_biovolume,
      reported_total_biovolume
    ),
    Source_file = basename(NEW_FILE),
    Source_sheet = "Phytoplankton_Master_3_Data"
  ) %>%
  rename(!!UNIT_BIOVOL_COL := unit_biovolume_um3) %>%
  filter(
    Station_ID %in% c("LTP", "MLTP"),
    !is.na(Date),
    !is.na(Taxon),
    !is.na(`Abundance_(units/L)`)
  ) %>%
  left_join(old_start_dates, by = "Station_ID") %>%
  filter(is.na(first_old_date) | Date < first_old_date) %>%
  select(all_of(standard_master_cols))

master <- bind_rows(
  new_master,
  old_master %>% select(all_of(standard_master_cols))
) %>%
  arrange(Station_ID, Date, coalesce(`Depth_(m)`, Inf), `Collection_depth_range_(m)`, Taxon)

write_csv(master, OUT_CSV, na = "")
write_xlsx(master, OUT_XLSX)

cat("Saved:", OUT_CSV, "\n")
cat("Saved:", OUT_XLSX, "\n")
cat("Rows:", nrow(master), "\n")
print(
  master %>%
    group_by(Station_ID) %>%
    summarise(
      first_date = min(Date, na.rm = TRUE),
      last_date = max(Date, na.rm = TRUE),
      n_dates = n_distinct(Date),
      n_taxa = n_distinct(Taxon),
      rows = n(),
      .groups = "drop"
    )
)