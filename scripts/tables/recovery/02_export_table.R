library(tidyverse)
source("scripts/tables/recovery/01_estimate_recovery.R", local=TRUE)
word_table <- summary_table %>%
  transmute(
    Pathway = as.character(Pathway), Variable,
    `Peak anomaly` = `Peak anomaly`,
    `Peak timing after fire` = `Timing of peak anomaly`,
    `Recovery time` = coalesce(`Recovery time`, "Not estimable")
  )
write_tsv(word_table, "tables/pathway_resistance_recovery.tsv")
