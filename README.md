# Caldor Fire Ecosystem Response

Reproducible code for the main figures and supporting analyses in the Lake
Tahoe Caldor Fire study. Run all scripts from the repository root.

## Main figures

The five public entrypoints are in `scripts/main_figures/`:

```r
source("scripts/main_figures/figure_1.R")
source("scripts/main_figures/figure_2.R")
source("scripts/main_figures/figure_3.R")
source("scripts/main_figures/figure_4.R")
source("scripts/main_figures/figure_5.R")
```

## Supporting information

Five thematic entrypoints are in `scripts/supporting_information/`. Script
`01_data_preparation.R` rebuilds local processed inputs; network downloads are
enabled with `CALDOR_REFRESH_NETWORK_DATA=1`. Scripts 02-04 run the physical,
nutrient, and biological supporting analyses, respectively. After those
analyses, `05_build_supporting_information.R` assembles the final figure and
table set without recalculating them.

Shared code is organized under `R/shared/`, implementation modules under
`R/internal/`, and Lake-Tools Python code under `python/lake_tools/`. Project
data and generated figures are not included in this repository.

## Lake-Tools software citation

Valbuena, S. A. *Lake-Tools* [Python software], commit
[`f9cb02b`](https://github.com/savalbuena/Lake-Tools/tree/f9cb02b516275b7f9ac2dc0687485c66d6fc56fc).
The MLTP analysis adapts the upstream Schmidt stability, Lake Number and
water-side shear velocity functions. The upstream shear velocity routine
credits Jordan S. Read for the original implementation. See the local
[attribution notice](python/lake_tools/lake_tools_lake_params/NOTICE.md) and
[MIT license](python/lake_tools/lake_tools_lake_params/LICENSE).
