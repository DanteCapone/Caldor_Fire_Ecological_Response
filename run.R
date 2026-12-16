# Run from the repository root with the matching data archive unpacked.
Sys.setenv(TZ = "UTC")
packages <- c("tidyverse", "patchwork", "readxl", "vegan", "mgcv", "ragg", "multcompView")
missing_pkgs <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) stop("Missing packages: ", paste(missing_pkgs, collapse = ", "))
manifest <- read.delim("inputs.tsv", colClasses = "character")
changed <- !file.exists(manifest$path) | tools::md5sum(manifest$path) != manifest$md5
if (any(changed)) stop("Missing or changed inputs:\n", paste(manifest$path[changed], collapse = "\n"))

# The recovery analysis uses the rank tests generated for Figure 3.
jobs <- c(paste0("figure_", 1:6), "nutrients_2020", "supporting")
for (job_name in jobs) {
  message("Running ", job_name)
  source(file.path("scripts", paste0(job_name, ".R")), encoding = "UTF-8")
}
outputs <- file.path("figures", c("recovery.csv", "positive_intervals.csv", "fire_smoke.csv", "simper.csv"))
stopifnot(all(file.exists(outputs)), all(file.size(outputs) > 0))
writeLines(capture.output(sessionInfo()), "figures/session.txt")
