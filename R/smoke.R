# A smoke day requires both a lake intersection and an elevated daily PM2.5 value.
smoke <- read_csv("data/processed/tahoe_hms_smoke_daily.csv", show_col_types = FALSE) %>%
  left_join(read_csv("data/processed/tahoe_pm25_compiled.csv", show_col_types = FALSE) %>%
              select(date, PM25), by = "date", relationship = "one-to-one") %>%
  mutate(qualifies = smoke_day & PM25 >= 9.1, dense = (has_medium | has_high) & PM25 >= 9.1)
