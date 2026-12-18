# Cyanobacterial biovolume at the Lake Tahoe Index Station, 2019-2025.
suppressPackageStartupMessages(library(tidyverse))
src <- "data/lake_environmental_data/phytoplankton/caldor_fire_phytoplankton_LTP_2005_2025_selected_depths.csv"
stem <- "figures/supplemental_final/Figure_Sx_cyanobacteria_2019_2025"
counts <- read_csv(src, show_col_types = FALSE) |>
  filter(between(year, 2019, 2025), depth_num %in% c(5, 20, 40, 60, 75, 90)) |>
  mutate(zone = if_else(depth_num <= 40, "Upper (5-40 m)", "Deep (60-90 m)"))
visits <- counts |> summarise(n_depths = n_distinct(depth_num), .by = c(date, zone)) |>
  filter(n_depths == 3)
cyano <- counts |> filter(phylum == "Cyanobacteria") |> semi_join(visits, by = c("date", "zone"))
observed <- cyano |>
  summarise(value = sum(biovolume) / 3, recorded = TRUE, .by = c(date, zone, taxon_original))
# An unlisted taxon is zero only at a visit with all three routine depths sampled.
series <- crossing(visits, taxon_original = sort(unique(cyano$taxon_original))) |>
  left_join(observed, by = c("date", "zone", "taxon_original")) |>
  mutate(value = if_else(is.na(recorded), 0, value))
ranks <- series |>
  summarise(zone_mean = mean(value, na.rm = TRUE), .by = c(taxon_original, zone)) |>
  summarise(mean_biovolume = mean(zone_mean), .by = taxon_original) |>
  arrange(desc(mean_biovolume), taxon_original) |> mutate(rank = row_number())
print(ranks)
focal_taxa <- c("Leptolyngbya sp.", "cf. Phormidium")
shown <- series |> filter(taxon_original %in% focal_taxa) |>
  left_join(ranks, by = "taxon_original") |>
  mutate(zone = factor(zone, levels = c("Upper (5-40 m)", "Deep (60-90 m)")))
shown |> transmute(date, zone, taxon = taxon_original, rank, biovolume_mm3_m3 = value,
                   ranking_mean_mm3_m3 = mean_biovolume) |>
  write_csv(paste0(stem, "_data.csv"))

lines <- shown |> arrange(date) |>
  mutate(taxon_original = factor(taxon_original, levels = focal_taxa),
         key = paste(taxon_original, zone, sep = " | "))
fills <- c("Leptolyngbya sp. | Upper (5-40 m)" = "#66C2A5",
           "Leptolyngbya sp. | Deep (60-90 m)" = "#1B9E77",
           "cf. Phormidium | Upper (5-40 m)" = "#FDB863",
           "cf. Phormidium | Deep (60-90 m)" = "#B35806")
taxon_labels <- c("Leptolyngbya sp." = "italic(Leptolyngbya)~'sp.'",
                  "cf. Phormidium" = "'cf.'~italic(Phormidium)")
legend_labels <- expression(
  italic(Leptolyngbya)~"sp. | Upper (5-40 m)", italic(Leptolyngbya)~"sp. | Deep (60-90 m)",
  "cf."~italic(Phormidium)~"| Upper (5-40 m)", "cf."~italic(Phormidium)~"| Deep (60-90 m)")
p <- ggplot(lines, aes(date, value, colour = key, group = key)) +
  geom_line(linewidth = 0.65) +
  facet_wrap(~taxon_original, ncol = 1, labeller = as_labeller(taxon_labels, default = label_parsed)) +
  scale_colour_manual(NULL, values = fills, breaks = names(fills), labels = legend_labels,
                      guide = guide_legend(ncol = 2, byrow = TRUE)) +
  scale_x_date(breaks = as.Date(sprintf("%d-01-01", 2019:2025)), date_labels = "%Y",
               expand = expansion(add = 10),
               limits = c(as.Date("2019-01-01"), as.Date("2025-12-31"))) +
  scale_y_continuous(transform = scales::transform_pseudo_log(sigma = 0.0001, base = 10),
                     breaks = c(0, 10^(-3:2)),
                     labels = function(x) parse(text = ifelse(x == 0, "0", paste0("10^", log10(x))))) +
  labs(x = NULL, y = expression(bold(Biovolume~(mm^3~m^{-3})))) +
  theme_bw(base_size = 10, base_family = "Times New Roman") +
  theme(legend.position = "bottom", legend.key.size = grid::unit(2.6, "mm"),
        strip.text = element_text(face = "bold"), legend.text = element_text(face = "bold"), axis.text = element_text(face = "bold"),
        axis.title = element_text(face = "bold"), panel.grid.minor = element_blank())
ggsave(paste0(stem, ".png"), p, width = 17.8, height = 13, units = "cm", dpi = 600,
       device = ragg::agg_png, bg = "white")
