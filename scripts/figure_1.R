# Figure 1b and the annual smoke record. The site map and satellite image are separate artwork.
suppressPackageStartupMessages(library(tidyverse))
source("R/smoke.R")
dir.create("figures", showWarnings = FALSE)
annual <- smoke %>% group_by(year) %>%
  summarise(days = sum(qualifies, na.rm = TRUE), high = sum(qualifies & PM25 >= 35.5, na.rm = TRUE),
            medium_heavy_only = sum(dense, na.rm = TRUE), peak = max(PM25, na.rm = TRUE),
            pm_days = sum(is.finite(PM25)), pm_sum = sum(PM25, na.rm = TRUE),
            smoke_pm_sum = sum(PM25[qualifies], na.rm = TRUE))
write_csv(annual, "figures/smoke_by_year.csv")
daily <- smoke %>% filter(year == 2021) %>% arrange(date)
p <- ggplot(daily, aes(date, PM25)) +
  annotate("rect", xmin = as.Date("2021-08-14"), xmax = as.Date("2021-10-21"),
           ymin = 0, ymax = Inf, fill = "#F7DDD2") +
  geom_line(colour = "#C27D42", linetype = 2) +
  geom_segment(data = daily %>% mutate(next_date = lead(date), next_pm = lead(PM25)) %>% filter(qualifies),
               aes(xend = next_date, yend = next_pm), colour = "#842433", linewidth = .6) +
  geom_point(data = filter(daily, qualifies), colour = "#842433", size = .65) +
  scale_x_date(date_breaks = "1 month", date_labels = "%b", expand = expansion(.005)) +
  labs(x = NULL, y = expression(PM[2.5]~(mu*g~m^{-3}))) + theme_classic(base_size = 10)
ggsave("figures/figure_1b.pdf", p, width = 6, height = 2.4)
