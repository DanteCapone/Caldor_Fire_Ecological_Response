# Caldor Fire and Lake Tahoe phytoplankton

Analysis for the December 2026 manuscript. This review branch runs offline from a fixed set of monitoring, experiment and environmental records.

## Run

Unpack the study inputs at the repository root so the paths match [inputs.tsv](inputs.tsv). In a fresh R session run

```r
install.packages(c("tidyverse", "patchwork", "readxl", "vegan", "mgcv", "ragg", "multcompView"))
source("run.R")
```

The runner checks the input files, writes PDFs and tables to `figures/`, and records package versions in `figures/session.txt`. Tested with R 4.5.0, Cairo and ggplot2 3.5 or newer. Font substitution can change spacing.

| Script in scripts/ | Output and scope |
| --- | --- |
| figure_1.R | Panel b and annual smoke counts. The map and satellite image require separate artwork. |
| figure_2.R | Light, clarity, heat balance, deposition and inflow. Panel g uses the hourly heat records. Panel h matches each stream to its own reference. |
| figure_3.R | Nutrient contrasts, ash composition and productivity. Both elements are converted to moles assuming elemental mass units. |
| figure_4.R | Chlorophyll profiles, monthly taxon sums and S6. Includes a field-duplicate sensitivity check. |
| figure_5.R | Reconstructed recovery and winter profiles. Run Figure 3 first. The recovery table preserves the variable-specific return criteria. A second table compares two successive observations with prediction limits. |
| figure_6.R | Figure 6a and S14 sensitivity analysis. Three ways of assigning mixed-layer depth are compared. The S14 bin counts remain unresolved. Panels 6b and 6c are conceptual artwork. |
| nutrients_2020.R | S16, the 2020 comparison. |
| supporting.R | Smoke, S8 projections, S10 contributions, loads, record abundances and nutrient checks. Site means provide a sensitivity check for deposition, separate from the spatial estimates in Table S1. Requires Figure 3. |

## Data and scope

The 29 inputs include station records, hourly heat fluxes, ash incubations and prepared series for smoke, discharge, chemistry, ash and density profiles. The [earlier workflow](https://github.com/DanteCapone/Caldor_Fire_Ecological_Response/tree/ab20258ed9d3825614a491c655644beeb0da66d3) retains the download and preparation scripts. The figure run starts with the archived tables. It does not download data or reconstruct casts.

The input archive is excluded pending data permissions and accession numbers. Water chemistry units and the interval rule for S14 still need verification.
