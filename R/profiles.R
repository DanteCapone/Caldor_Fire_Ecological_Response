# The depth table records counts per L and biovolume in mm3 per m3.
ltp <- read_csv("data/lake_environmental_data/phytoplankton/caldor_fire_phytoplankton_LTP_2005_2025_selected_depths.csv",
                col_select = c(date, depth_num, taxon, abundance, biovolume, counting_unit),
                show_col_types = FALSE)
depths <- c(5, 20, 40, 60, 75, 90)
profiles <- ltp %>% filter(depth_num %in% depths) %>%
  group_by(date, z = depth_num) %>%
  summarise(count = sum(abundance[str_detect(taxon, "^Leptolyngbya")]),
            volume = sum(biovolume[str_detect(taxon, "^Leptolyngbya")]), .groups = "drop") %>%
  arrange(date, z)
trap <- function(z, y) sum(diff(z) * (head(y, -1) + tail(y, -1)) / 2)
integrate_layer <- function(z_set, layer) {
  profiles %>% filter(z %in% z_set) %>% group_by(date) %>%
    summarise(n_depth = n(), stock = trap(z, count) * 1000, bio = trap(z, volume), .groups = "drop") %>%
    right_join(distinct(ltp, date), by = "date") %>% arrange(date) %>%
    mutate(across(c(stock, bio), ~ if_else(n_depth == length(z_set), .x, NA_real_)),
           layer = layer, start = lag(date), days = as.numeric(date - start),
           count_rate = (stock - lag(stock)) / days, bio_rate = (bio - lag(bio)) / days)
}
inventory <- bind_rows(integrate_layer(depths, "5–90 m"), integrate_layer(depths[1:3], "5–40 m"),
                       integrate_layer(depths[4:6], "60–90 m"))
physical <- read_csv("data/processed/ctd/ctd_mixed_source_stability_mld_2005_2025.csv",
                     show_col_types = FALSE) %>%
  filter(station == "LTP") %>%
  transmute(date, stability = upper_water_si_kg_m2, mld = mixed_layer_depth_m,
            bound = mixed_layer_depth_lower_bound_m, mld_profile_source, stability_profile_source)
dir.create("figures", showWarnings = FALSE)
write_csv(inventory, "figures/leptolyngbya_inventory.csv")
