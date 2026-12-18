# Run once from the extracted code repository.
if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv", repos = "https://cloud.r-project.org")
dir.create("r-library", showWarnings = FALSE)
renv::restore(lockfile = "renv.lock", library = normalizePath("r-library"), prompt = FALSE)
