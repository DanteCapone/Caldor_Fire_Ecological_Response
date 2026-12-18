# Convert Tahoe collection times to timestamps with their local UTC offsets.
deposition <- read.csv("data/lake_environmental_data/deposition/WY2025_TERC_Midlake_AD_Data_FINAL_edit3.csv")
local_timestamp <- function(value) {
  time <- as.POSIXct(value, format = "%Y-%m-%d %H:%M", tz = "America/Los_Angeles")
  format(time, "%Y-%m-%dT%H:%M:%S%z")
}
dates <- data.frame(
  sample_id = deposition$Sample_ID,
  start = local_timestamp(deposition$Start_Datetime),
  end = local_timestamp(deposition$End_Datetime)
)
dir.create("midlake_mg_rates", showWarnings = FALSE)
write.csv(dates, "midlake_mg_rates/collection_timestamps.csv", row.names = FALSE)
