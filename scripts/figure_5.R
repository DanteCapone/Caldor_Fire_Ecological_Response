# Recovery, stability and filament inventories. Run Figure 3 before recovery screening.
suppressPackageStartupMessages({library(tidyverse)
  library(patchwork)})
source("R/recovery.R")
source("R/profiles.R")
recovery <- marker_table %>% filter(recovery_status == "recovered") %>%
  mutate(label = str_remove(Variable, "Atmospheric deposition ") %>%
           str_replace("Community composition \\(Bray-Curtis; ", "Community (") %>%
           str_replace("Runoff discharge.*", "Discharge") %>%
           str_replace("Phytoplankton", "Phyto."),
         label = fct_reorder(label, recovery_months, .desc = TRUE),
         lo = pmin(recovery_months_1, recovery_months_2, recovery_months_3, na.rm = TRUE),
         hi = pmax(recovery_months_1, recovery_months_2, recovery_months_3, na.rm = TRUE))
write_csv(recovery, "figures/recovery.csv")
a <- ggplot(recovery, aes(recovery_months, label, colour = Pathway)) +
  geom_vline(xintercept = 68/30.44, linetype = 2, colour = "firebrick") +
  geom_segment(aes(x = lo, xend = hi, yend = label), alpha = .65) +
  geom_point(aes(shape = peak_anomaly_sd < 0), size = 2.1) +
  scale_shape_manual(values = c(25,24), guide = "none") +
  scale_colour_manual(values = c(Radiative = "#D55E00", Nutrient = "#B95888", Runoff = "#0072B2", Biological = "#008560")) +
  scale_x_continuous(breaks = seq(0, 21, 3)) +
  labs(x = "Months since ignition", y = NULL, colour = NULL, tag = "a") +
  theme_bw(base_size = 8) + theme(legend.position = "bottom", legend.text = element_text(size = 7))
period <- as.Date(c("2021-04-01", "2022-06-30"))
bio <- inventory %>% filter(layer != "5–90 m", between(date, period[1], period[2]))
phy <- physical %>% filter(between(date, period[1], period[2]))
time_axis <- list(annotate("rect", xmin = as.Date("2021-08-14"), xmax = as.Date("2021-10-21"),
                           ymin = -Inf, ymax = Inf, fill = "#BE553C", alpha = .09),
                  scale_x_date(limits = period, date_breaks = "3 months", date_labels = "%b %y"),
                  theme_classic(base_size = 9), theme(axis.title.x = element_blank()))
b <- ggplot(phy, aes(date)) + time_axis +
  geom_line(aes(y = stability), colour = "#714986") +
  geom_point(aes(y = stability, shape = str_detect(stability_profile_source, "LISST")),
             colour = "#714986", show.legend = FALSE) +
  geom_line(aes(y = (160 - coalesce(mld, bound)) * 9), colour = "#BC5600") +
  geom_point(aes(y = (160 - coalesce(mld, bound)) * 9, shape = is.na(mld)),
             colour = "#BC5600", show.legend = FALSE) +
  scale_shape_manual(values = c(16, 6)) +
  scale_y_continuous("Stability (kg m⁻²)", sec.axis = sec_axis(~ 160 - . / 9, name = "MLD (m)")) +
  labs(tag = "b")
cols <- scale_colour_manual(values = c("#2389B3","#173D68"), name = NULL)
c_plot <- ggplot(bio, aes(date, stock + 1, colour = layer)) + time_axis[-1] +
  annotate("rect", xmin = as.Date("2021-08-14"), xmax = as.Date("2021-10-21"),
           ymin = 1, ymax = max(bio$stock), fill = "#BE553C", alpha = .09) +
  geom_line() + geom_point() + scale_y_log10() + cols +
  labs(y = "Filaments m⁻² (+1)", tag = "c") + theme(legend.position = "bottom")
d <- ggplot(bio, aes(date, count_rate / 1e9, colour = layer)) + time_axis +
  geom_hline(yintercept = 0, colour = "grey75") + geom_line() + geom_point() + cols +
  labs(y = "10⁹ filaments m⁻² d⁻¹", tag = "d") + theme(legend.position = "none")
ggsave("figures/figure_5.pdf", (a | (b / c_plot / d)) + plot_layout(widths = c(1.23, 1)),
       width = 11, height = 7.5, device = cairo_pdf)

# Hold the original peaks and response selection fixed. Compare a common two-visit
# return rule with prediction limits based on the same historical sampling units.
read_csv(file.path(OUT_DIR, "pathway_resistance_resilience_timeseries.csv"), show_col_types = FALSE) %>%
  inner_join(select(recovery, Variable, peak_date, recovery_months, recovery_months_2), by = "Variable") %>%
  filter(date > peak_date, date <= as.Date("2025-12-31")) %>%
  group_by(Variable, recovery_months, recovery_months_2) %>% arrange(date, .by_group = TRUE) %>%
  mutate(width = qt(.975, n_hist - 1) * coalesce(month_sd, scale_sd) * sqrt(1 + 1 / n_hist),
         inside = if_else(str_detect(Variable, "Community composition"), within_envelope,
                          abs(value - expected) <= width),
         pair = inside & lead(inside, default = FALSE)) %>%
  summarise(first_return = date[which(pair)[1]], .groups = "drop") %>%
  mutate(prediction_months_2 = round_half(as.numeric(first_return - FIRE_START) / MONTH_DAYS)) %>%
  write_csv("figures/return_sensitivity.csv")
