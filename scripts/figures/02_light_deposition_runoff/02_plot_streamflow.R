flow_raw <- read_csv(
  file.path("data", "processed", "usgs_tahoe_tributary_streamflow_daily_2015_2025.csv"),
  show_col_types = FALSE
) %>%
  mutate(date = as.Date(date), year = year(date), month = month(date))

# The historical reference is the monthly mean of the combined daily flows,
# while 2021 retains the native daily observations for each tributary.
flow_daily <- flow_raw %>%
  group_by(date, year, month) %>%
  summarise(value = sum(flow_cms, na.rm = TRUE), n_sites = n_distinct(site_no),
            .groups = "drop") %>%
  filter(n_sites >= 2)
flow_month <- flow_daily %>%
  group_by(year, month) %>%
  summarise(value = mean(value), .groups = "drop")
flow_clim <- monthly_climatology(flow_month, "value", 2015L)
flow_2021 <- flow_raw %>%
  filter(year == 2021) %>%
  transmute(date, stream = site, value = flow_cms)

FLOW_COLS <- c("Upper Truckee River" = "#1F78B4", "Blackwood Creek" = "#E66101")

p_runoff <- ggplot() +
  fire_layers +
  geom_ribbon(data = flow_clim, aes(plot_date, ymin = clim_lo, ymax = clim_hi),
              fill = COL_CLIM, alpha = 0.24, colour = NA) +
  geom_line(data = flow_clim, aes(plot_date, clim_mean),
            colour = COL_CLIM, linewidth = 0.65) +
  geom_point(data = flow_clim, aes(plot_date, clim_mean),
             colour = COL_CLIM, size = 1.15) +
  geom_line(data = flow_2021, aes(date, value, colour = stream),
            linewidth = 0.48, alpha = 0.9) +
  scale_colour_manual(values = FLOW_COLS, name = NULL,
                      labels = c("Upper Truckee River" = "Upper Truckee",
                                 "Blackwood Creek" = "Blackwood")) +
  year_axis +
  labs(y = "Discharge (m\u00b3 s\u207b\u00b9)", title = "Runoff pathway", tag = "h") +
  guides(colour = guide_legend(ncol = 1, byrow = TRUE)) +
  base_theme +
  theme(
    legend.position = c(0.03, 0.84),
    legend.justification = c(0, 0.5),
    legend.background = element_rect(fill = alpha("white", 0.82), colour = "grey80"),
    legend.text = element_text(size = 5.3),
    legend.key.width = unit(4.2, "mm"),
    legend.key.height = unit(2.2, "mm")
  ) +
  pathway_theme(RUN_BACK)
