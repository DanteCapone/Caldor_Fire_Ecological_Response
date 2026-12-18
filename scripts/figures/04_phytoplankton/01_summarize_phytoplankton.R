# Summarize Lake Tahoe Index Station phytoplankton by month and depth zone.
suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(lubridate)
  library(scales)
  library(patchwork)
  library(ragg)
})
source("scripts/shared/aesthetics.R")
source("scripts/shared/figure_4_taxon_colours.R")

# Paths
CHL_LTP    <- file.path("data", "lake_environmental_data", "chla", "Tahoe_LTP_Chl.csv")
CHL_MLTP   <- file.path("data", "lake_environmental_data", "chla", "Tahoe_MLTP_Chl.csv")
CHL_ALL    <- file.path("data", "lake_environmental_data", "chla", "terc_chla_all.csv")
OUT_DIR    <- Sys.getenv(
  "CALDOR_FIG4_OUT_DIR",
  unset = file.path("figures", "figure_4_phytoplankton")
)
V2_DIR     <- Sys.getenv("CALDOR_FIG4_V2_DIR", unset = "figures_v2")
FIG4_FINAL_ONLY <- identical(Sys.getenv("CALDOR_FIG4_FINAL_ONLY"), "1")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(V2_DIR, showWarnings = FALSE, recursive = TRUE)

BASE_FAMILY  <- "Times New Roman"
CALDOR_START <- as.Date("2021-08-14")
CALDOR_END   <- as.Date("2021-10-21")
TOP_N        <- 10

# Load phytoplankton data
ltp_raw <- read_csv("data/lake_environmental_data/phytoplankton/LTP_2019-2025.csv", col_types=cols(.default=col_character()))

parse_excel_date <- function(x) {
  x <- trimws(as.character(x))
  # Try ISO text date first (e.g. "2025-01-16")
  d_iso <- suppressWarnings(as.Date(x, format = "%Y-%m-%d"))
  # Fall back to Excel serial number (Windows origin; e.g. "43493")
  n <- suppressWarnings(as.numeric(x))
  d_serial <- as.Date(n, origin = as.Date("1899-12-30"))
  coalesce(d_iso, d_serial)
}

clean_ltp <- ltp_raw %>%
  rename(station_id  = Station_ID,
         event_id    = Event_ID,
         depth_m     = `Depth_(m)`,
         phylum      = Phylum,
         taxon       = Taxon,
         abundance   = `Abundance_(units/L)`) %>%
  rename_with(~ "unit_biovol", matches("^Unit_biovolume")) %>%
  mutate(date        = parse_excel_date(Date),
         year        = year(date),
         month       = month(date),
         month_date  = floor_date(date, "month"),
         depth_m     = as.numeric(depth_m),
         abundance   = as.numeric(abundance),
         unit_biovol = as.numeric(unit_biovol),
         biovolume   = abundance * unit_biovol) %>%
  filter(!is.na(abundance), !is.na(depth_m), !is.na(date))

mltp_raw <- read_csv("data/lake_environmental_data/phytoplankton/MLTP_2019-2025.csv", col_types=cols(.default=col_character())) %>%
  rename_with(~ "unit_biovol", matches("Unit_biovolume")) %>%
  rename(station_id = Station_ID,
         event_id   = Event_ID,
         depth_m    = all_of("Collection_depth_range_(m)"),
         phylum     = Phylum,
         taxon      = Taxon,
         abundance  = all_of("Abundance_(units/L)"))

clean_mltp <- mltp_raw %>%
  mutate(date        = parse_excel_date(Date),
         year        = year(date),
         month       = month(date),
         month_date  = floor_date(date, "month"),
         depth_m     = as.character(depth_m),
         abundance   = as.numeric(abundance),
         unit_biovol = as.numeric(unit_biovol),
         biovolume   = abundance * unit_biovol) %>%
  filter(!is.na(abundance), !is.na(depth_m), !is.na(date))

# Top taxa & color palette
all_taxa_levels <- sort(unique(c(clean_ltp$taxon, clean_mltp$taxon)))
qual_cols <- c("#0072B2", "#E69F00", "#009E73", "#D55E00", "#9467BD",
               "#56B4E9", "#F0E442", "#8C564B", "#17BECF", "#CC79A7",
               "#999933", "#44AA99")
taxon_all_cols <- setNames(rep(qual_cols, length.out = length(all_taxa_levels)),
                           all_taxa_levels)
named_taxa <- intersect(names(taxon_all_cols), names(FIGURE_4_NAMED_TAXON_COLOURS))
taxon_all_cols[named_taxa] <- FIGURE_4_NAMED_TAXON_COLOURS[named_taxa]

top_taxa <- bind_rows(
  clean_ltp %>% select(taxon, abundance),
  clean_mltp %>% select(taxon, abundance)
) %>%
  group_by(taxon) %>%
  summarise(total = sum(abundance, na.rm = TRUE), .groups = "drop") %>%
  slice_max(total, n = TOP_N, with_ties = FALSE) %>%
  arrange(desc(total)) %>%
  pull(taxon)

# Manuscript statistics for the Leptolyngbya proliferation
# Sample-level maxima preserve concentration units. Monthly sums are also
# reported because the Figure 4 stacked bars sum observations across sampled
# depths within each month; those sums must not be described as concentrations.
lepto_sample <- clean_ltp %>%
  filter(taxon == "Leptolyngbya sp.", depth_m <= 40) %>%
  group_by(date, depth_m) %>%
  summarise(
    lepto_abundance_cells_L = sum(abundance, na.rm = TRUE),
    lepto_biovolume_um3_L = sum(biovolume, na.rm = TRUE),
    .groups = "drop"
  )

community_sample <- clean_ltp %>%
  filter(depth_m <= 40) %>%
  group_by(date, depth_m) %>%
  summarise(
    community_abundance_cells_L = sum(abundance, na.rm = TRUE),
    community_biovolume_um3_L = sum(biovolume, na.rm = TRUE),
    .groups = "drop"
  )

peak_sample <- lepto_sample %>%
  left_join(community_sample, by = c("date", "depth_m")) %>%
  mutate(
    abundance_percent = 100 * lepto_abundance_cells_L / community_abundance_cells_L,
    biovolume_percent = 100 * lepto_biovolume_um3_L / community_biovolume_um3_L
  ) %>%
  slice_max(lepto_abundance_cells_L, n = 1, with_ties = FALSE)

monthly_taxon_shallow <- clean_ltp %>%
  filter(depth_m <= 40) %>%
  group_by(month_date, taxon) %>%
  summarise(
    abundance_sum_cells_L = sum(abundance, na.rm = TRUE),
    biovolume_sum_um3_L = sum(biovolume, na.rm = TRUE),
    .groups = "drop"
  )

peak_month <- monthly_taxon_shallow %>%
  filter(taxon == "Leptolyngbya sp.",
         month_date == floor_date(peak_sample$date[[1]], "month")) %>%
  left_join(
    monthly_taxon_shallow %>%
      group_by(month_date) %>%
      summarise(
        community_abundance_sum_cells_L = sum(abundance_sum_cells_L),
        community_biovolume_sum_um3_L = sum(biovolume_sum_um3_L),
        .groups = "drop"
      ),
    by = "month_date"
  ) %>%
  mutate(
    abundance_percent = 100 * abundance_sum_cells_L /
      community_abundance_sum_cells_L,
    biovolume_percent = 100 * biovolume_sum_um3_L /
      community_biovolume_sum_um3_L
  )

long_ltp <- read_csv("data/lake_environmental_data/phytoplankton/LTP_2005-2025.csv", col_types=cols(.default=col_character())) %>%
  transmute(
    date = parse_excel_date(Date),
    depth_m = suppressWarnings(as.numeric(`Depth_(m)`)),
    taxon = Taxon,
    abundance = suppressWarnings(as.numeric(`Abundance_(units/L)`))
  ) %>%
  filter(
    taxon == "Leptolyngbya sp.", depth_m <= 40,
    date < as.Date("2021-01-01"), is.finite(abundance)
  ) %>%
  group_by(date, depth_m) %>%
  summarise(abundance_cells_L = sum(abundance), .groups = "drop")

pre_2021_peak <- long_ltp %>%
  slice_max(abundance_cells_L, n = 1, with_ties = FALSE)

lepto_manuscript_stats <- tibble(
  taxon = "Leptolyngbya sp.",
  depth_zone = "0-40 m",
  peak_sample_date = peak_sample$date,
  peak_sample_month = format(peak_sample$date, "%B %Y"),
  peak_sample_depth_m = peak_sample$depth_m,
  peak_abundance_cells_L = peak_sample$lepto_abundance_cells_L,
  peak_sample_abundance_percent = peak_sample$abundance_percent,
  peak_sample_biovolume_um3_L = peak_sample$lepto_biovolume_um3_L,
  peak_sample_biovolume_percent = peak_sample$biovolume_percent,
  peak_month_abundance_sum_cells_L_across_sampled_depths =
    peak_month$abundance_sum_cells_L,
  peak_month_abundance_percent = peak_month$abundance_percent,
  peak_month_biovolume_sum_um3_L_across_sampled_depths =
    peak_month$biovolume_sum_um3_L,
  peak_month_biovolume_percent = peak_month$biovolume_percent,
  pre_2021_record_peak_date = pre_2021_peak$date,
  pre_2021_record_peak_depth_m = pre_2021_peak$depth_m,
  pre_2021_record_peak_abundance_cells_L = pre_2021_peak$abundance_cells_L,
  peak_to_pre_2021_record_ratio = peak_sample$lepto_abundance_cells_L /
    pre_2021_peak$abundance_cells_L,
  focal_source = "LTP_2019-2025.csv",
  historical_source = "LTP_2005-2025.csv",
  method = paste(
    "Peak is the maximum sample-level Leptolyngbya concentration at LTP",
    "within 0-40 m; community percentages use the same date and depth.",
    "The historical comparator is the maximum pre-2021 sample concentration",
    "within 0-40 m in the 2005-2025 LTP workbook."
  ),
  statistical_correction = "none; descriptive statistics"
)

write_csv(
  lepto_manuscript_stats,
  file.path(OUT_DIR, "figure_4_leptolyngbya_manuscript_stats.csv")
)

taxon_cols <- c(taxon_all_cols[top_taxa], "Other" = FIGURE_4_OTHER_COLOUR)
mltp_qual_cols <- c("#0072B2", "#009E73", "#9467BD", "#C44E52", "#56B4E9",
                    "#CC79A7", "#8C564B", "#17BECF", "#999933", "#44AA99")
taxon_cols_mltp <- c(
  setNames(rep(mltp_qual_cols, length.out = length(top_taxa)), top_taxa),
  "Other" = "#BBBBBB"
)
taxon_cols_mltp[intersect(names(taxon_cols_mltp), "Leptolyngbya sp.")] <- "#009E73"
taxon_cols_mltp[intersect(names(taxon_cols_mltp), "Ankistrodesmus spiralis")] <- "#C05A9D"
FIG4_WIDTH_CM  <- 12.70
FIG4_HEIGHT_CM <- 15.24
FIG4_TS_START  <- as.Date("2019-01-01")
FIG4_TS_END    <- as.Date("2025-12-31")

recode_taxa <- function(x) {
  factor(if_else(x %in% top_taxa, x, "Other"),
         levels = rev(c(top_taxa, "Other")))
}

# Shared bar theme (L&O publication spec)
bar_theme <- theme_classic(base_size = 7, base_family = BASE_FAMILY) +
  theme(
    text              = element_text(family = BASE_FAMILY),
    axis.title        = element_text(size = 7, family = BASE_FAMILY),
    axis.text         = element_text(size = 6, family = BASE_FAMILY),
    plot.title        = element_text(face = "bold", size = 7, family = BASE_FAMILY),
    legend.position   = "bottom",
    legend.title      = element_text(face = "bold", size = 6, family = BASE_FAMILY),
    legend.text       = element_text(size = 6, family = BASE_FAMILY),
    legend.key.size   = unit(1.2 * LO_FIG_SCALE, "mm"),
    legend.key.spacing.x = unit(0.27 * LO_FIG_SCALE, "mm"),
    legend.key.spacing.y = unit(0.18 * LO_FIG_SCALE, "mm"),
    legend.margin     = margin(0, 0, 0, 0, "mm"),
    legend.box.spacing = unit(0.3 * LO_FIG_SCALE, "mm"),
    axis.title.y      = element_text(vjust = 0.5, margin = margin(r = 0.1 * LO_FIG_SCALE, unit = "mm")),
    panel.grid.major.y = element_line(colour = "#EBEBEB", linewidth = LO_LW_THIN),
    strip.text        = element_text(face = "bold", size = LO_FS_STRIP, family = BASE_FAMILY),
    strip.background  = element_rect(fill = "#F0F0F0", colour = "grey70")
  )
