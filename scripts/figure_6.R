# Sensitivity reconstruction. No matching source for the manuscript's three bin totals was found.
suppressPackageStartupMessages({library(tidyverse)
  library(patchwork)})
source("R/profiles.R")
source("R/smoke.R")
# Compare timing assumptions using complete, positive profiles at both endpoints.
# Require a measured value or a lower bound deeper than the entire sampled layer.
classify <- function(start, end, rule) {
  j <- switch(rule, start = physical$date == start, end = physical$date == end,
              interval = physical$date > start & physical$date <= end)
  m <- physical$mld[j]
  b <- physical$bound[j]
  known <- coalesce(m, b)
  if (!length(known) || anyNA(known)) return(NA_real_)
  if (anyNA(m) && mean(known) <= 90) return(NA_real_)
  mean(known)
}
v <- inventory %>% filter(layer == "5–90 m") %>%
  mutate(eligible = bio > 0 & lag(bio) > 0 & is.finite(bio_rate),
         positive = coalesce(eligible & bio_rate > 0, FALSE),
         sustained = positive & (lag(positive, default = FALSE) | lead(positive, default = FALSE)),
         state = case_when(sustained ~ "Sustained", positive ~ "Isolated", TRUE ~ "Other")) %>%
  filter(eligible)
matches <- map_dfr(c("start", "interval", "end"), function(rule) {
  v %>% mutate(match = rule, depth_or_bound = map2_dbl(start, date, classify, rule = rule),
               bin = cut(depth_or_bound, c(0, 20, 90, Inf), labels = c("≤20", "20–90", ">90")))
})
frequency <- matches %>% group_by(match, bin) %>%
  summarise(n = n(), runs = sum(sustained), fraction = runs/n, .groups = "drop")
write_csv(matches, "figures/intervals.csv")
write_csv(frequency, "figures/mld_sensitivity.csv")
years <- sort(unique(c(year(v$date), 2019, 2020)))
pal <- c(Sustained = "#77388D", Isolated = "#BC7600", Other = "#515E65")
a <- ggplot(filter(v, year(start) == year(date))) +
  geom_segment(aes(x = yday(start), xend = yday(date), y = match(year(date), years), yend = match(year(date), years), colour = state),
               linewidth = 2.8) +
  geom_point(data = filter(smoke, qualifies, year %in% years), aes(yday(date), match(year, years) - .26),
             colour = "#AC4B17", size = .6) + scale_colour_manual(values = pal) +
  scale_y_continuous(breaks = seq_along(years), labels = years) +
  scale_x_continuous(breaks = yday(make_date(2021, 1:12, 1)), labels = month.abb) +
  labs(x = NULL, y = NULL, tag = "a", colour = NULL)
b <- ggplot(filter(matches, match == "interval", !is.na(bin)), aes(depth_or_bound, bio_rate, colour = state)) +
  geom_vline(xintercept = 90, linetype = 2) + geom_point(size = 2, show.legend = FALSE) +
  scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 0.01, base = 10), breaks = c(-100,-1,0,1,100)) + scale_colour_manual(values = pal) +
  labs(x = "Interval mean MLD or lower bound (m)", y = "Net change (mm³ m⁻² d⁻¹)", tag = "b", colour = NULL)
d <- ggplot(filter(frequency, !is.na(bin)), aes(bin, fraction, fill = match)) +
  geom_col(position = "dodge") + geom_text(aes(label = paste0(runs, "/", n)), vjust = -.45,
                                           size = 2.6, position = position_dodge(.9)) +
  scale_fill_manual(values = c("#537385", "#216865", "#AF7940")) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(x = "MLD (m)", y = "Sustained intervals", tag = "c", fill = "Match")
fig <- (a / (b | d)) + plot_layout(guides = "collect") +
  plot_annotation(caption = "Sensitivity analysis. Dots below years indicate smoke days. Cross-year intervals enter the counts only.") &
  theme_classic(base_size = 10) & theme(legend.position = "bottom")
ggsave("figures/figure_6_sensitivity.pdf", fig, width = 9, height = 6, device = cairo_pdf)
