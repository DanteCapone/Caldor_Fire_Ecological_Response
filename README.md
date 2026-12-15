# Caldor Fire and Lake Tahoe phytoplankton

## Run

Unpack the study inputs at the repository root so the paths match [inputs.tsv](inputs.tsv). In a fresh R session run

```r
install.packages(c("tidyverse", "patchwork", "readxl", "vegan", "mgcv", "ragg", "multcompView"))
source("run.R")
```

The runner checks the input files, writes PDFs and tables to `figures/`, and records package versions in `figures/session.txt`. Tested with R 4.5.0, Cairo and ggplot2 3.5 or newer. Font substitution can change spacing.

| Script in scripts/ | Output and scope |
| --- | --- |
| figure_1.R | Panel b and annual smoke days. |
| figure_2.R | Light, clarity, heat flux, deposition and inflow. Panel g uses the hourly heat records. Panel h matches each stream to its own reference. |
| figure_3.R | Nutrients in lake and deposition, ash composition and productivity. |
| figure_4.R | Chlorophyll-a profiles, phytoplankton composition and Fig_S6. |
| figure_5.R | Reconstructed recovery and winter profiles. Run Figure 3 first. |
| figure_6.R | Figure 6a and S14 sustained accumulation. Panels 6b and 6c are conceptual artwork. |
| nutrients_2020.R | S16, the 2020 comparison. |
| supporting.R | Smoke, S8 projections, S10 contributions, loads, record abundances and nutrient checks. Site means provide a sensitivity check for deposition, separate from the spatial estimates in Table S1. Requires Figure 3. |

## Data and scope

The data inputs include station records, hourly heat fluxes, ash incubation experiments, smoke, discharge, chemistry, ash and density profiles.
