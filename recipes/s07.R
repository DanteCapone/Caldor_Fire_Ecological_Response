# Revised manuscript figures S7 and S9. Run from the project root.
suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
})

final_dir <- file.path("figures", "supplemental_final", "numbered")
source_path <- file.path("data", "lake_environmental_data", "phytoplankton",
                         "caldor_fire_phytoplankton_LTP_2005_2025_selected_depths.csv")
dir.create(final_dir, recursive = TRUE, showWarnings = FALSE)
figure_theme <- theme_bw(base_size = 9, base_family = "Times New Roman") +
  theme(panel.grid.minor = element_blank(), axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black", face = "bold"),
        strip.text = element_text(face = "bold"), legend.position = "bottom")

# Use the same monthly means (over reported taxon records at each depth)
# as the source profiles. This retains the September 2021 surface sample.
raw_profiles <- read_csv("data/lake_environmental_data/phytoplankton/LTP_2005-2025.csv",
                         col_types = cols(.default = col_character())) |>
  rename_with(~"unit_volume", starts_with("Unit_biovolume")) |>
  transmute(date = coalesce(suppressWarnings(as.Date(Date, format="%Y-%m-%d")),
                            as.Date(suppressWarnings(as.numeric(Date)), origin="1899-12-30")),
            depth_m = as.numeric(`Depth_(m)`), abundance = as.numeric(`Abundance_(units/L)`),
            volume = as.numeric(unit_volume)) |>
  filter(!is.na(abundance), is.finite(depth_m), between(depth_m, 0, 105)) |>
  mutate(year = year(date), month = month(date), start_year = year - as.integer(month < 4L)) |>
  filter(start_year %in% c(2011L, 2021L)) |>
  summarise(biovolume_mm3_L = mean(abundance * volume / 1e9, na.rm=TRUE),
            .by=c(start_year,year,month,depth_m)) |>
  mutate(period=paste(start_year,start_year+1L,sep="-"))
profiles_2012 <- read_csv(source_path, show_col_types=FALSE) |>
  filter(station_id == "LTP", taxon == "Leptolyngbya spp.", depth_num <= 105,
         between(date,as.Date("2012-04-01"),as.Date("2013-03-31")), is.finite(biovolume)) |>
  mutate(year=year(date),month=month(date),depth_m=depth_num) |>
  summarise(biovolume_mm3_L=mean(biovolume)/1000,.by=c(year,month,depth_m)) |>
  mutate(period="2012-2013")
profile_data <- bind_rows(raw_profiles, profiles_2012) |>
  mutate(month_panel=factor(month.abb[month],levels=month.abb[c(4:12,1:3)]),
         plotted=is.finite(biovolume_mm3_L) & biovolume_mm3_L > 0) |>
  arrange(period,month_panel,depth_m) |>
  group_by(period,month_panel) |> mutate(segment=cumsum(!plotted)) |> ungroup()
write_csv(select(profile_data,period,year,month,depth_m,biovolume_mm3_L,plotted),
          file.path(final_dir,"fig_s7_monthly_means.csv"))


positive_profiles <- filter(profile_data, plotted)
profile_lines <- positive_profiles |> filter(n() > 1L, .by = c(period, month_panel, segment))
s7 <- ggplot(positive_profiles, aes(biovolume_mm3_L, depth_m, colour = period,
                                    shape = period, group = interaction(period, segment))) +
  geom_path(data = profile_lines, linewidth = 0.46) +
  geom_point(size = 1.65) +
  facet_wrap(~month_panel, ncol = 3, drop = FALSE) +
  scale_x_log10(breaks = 10^c(-5, -3, -1), labels = scales::label_log()) +
  scale_y_reverse(limits = c(105, 0), breaks = c(0, 20, 40, 60, 90)) +
  scale_colour_manual(NULL, values = c("2011-2012" = "#68A357", "2012-2013" = "#2167A4",
                                       "2021-2022" = "#005A37")) +
  scale_shape_manual(NULL, values = c("2011-2012" = 16, "2012-2013" = 15, "2021-2022" = 17)) +
  labs(x = expression(bold(bolditalic(Leptolyngbya)~biovolume~(mm^3~L^{-1}))), y = "Depth (m)") +
  figure_theme
ggsave(file.path(final_dir, "fig_s7.png"), s7, width = 12.7, height = 15.24, units = "cm",
       dpi = 1200, device = ragg::agg_png, bg = "white")
writeLines(paste(
  "Figure S7. Monthly Leptolyngbya biovolume profiles at the Lake Tahoe Index Station from April through March.",
  "Light green circles show 2011-2012, blue squares show 2012-2013, and dark green triangles show 2021-2022.",
  "Points are arithmetic means of reported",
  "taxon biovolume at each depth and month (cubic millimeters per liter). Lines connect observed depths.",
  "All panels use the same base-10 logarithmic scale. An absent series indicates no positive monthly depth mean."
), file.path(final_dir, "fig_s7_caption.txt"))
