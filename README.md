# Caldor Fire and Lake Tahoe phytoplankton

Lake Tahoe monitoring and experiments from the 2021 Caldor Fire study.

| Figure | What it shows |
| --- | --- |
| [Fig. 1](scripts/figure_1.R) | Study sites and wildfire smoke over Lake Tahoe. Panel b shows daily PM₂.₅ and smoke exposure during the Caldor Fire. The map and satellite image are separate artwork. |
| [Fig. 2](scripts/figure_2.R) | Environmental pathways during the fire, including underwater light, water clarity, surface heat flux, atmospheric nutrient deposition, and tributary discharge. |
| [Fig. 3](scripts/figure_3.R) | Atmospheric deposition and surface-water nutrient responses, shoreline ash composition, and phytoplankton productivity in ash-addition experiments. |
| [Fig. 4](scripts/figure_4.R) | Vertical chlorophyll *a* profiles and changes in phytoplankton community biovolume in the upper (5–40 m) and lower (60–90 m) water column. |
| [Fig. 5](scripts/figure_5.R) | Ecosystem recovery times and the winter decline of the *Leptolyngbya* bloom as upper-water stability decreased and the mixed layer deepened. |
| [Fig. 6](scripts/figure_6.R) | Seasonal and physical constraints on *Leptolyngbya* accumulation. The script reconstructs the accumulation timeline in panel a. Panels b and c illustrate bloom initiation, persistence, and recovery after a July or October fire. |

## Running the figures

From the repository root, unpack the study data at the paths in [inputs.tsv](inputs.tsv), and run the following in R.

```r
install.packages(c("tidyverse", "patchwork", "readxl", "vegan", "mgcv", "ragg", "multcompView"))
source("run.R")
```

The runner checks the inputs and writes figures and tables to `figures/`. [Data preparation](scripts/supporting_information/01_data_preparation.R) and the supporting scripts use additional project records.

## Supporting analyses

- [Table S1](R/internal/supporting/nutrients_runoff/ash_deposition_idw.R) estimates lake-wide ash deposition by inverse-distance weighting. The archived calculation uses a 250 m grid. The manuscript caption specifies 1 km.
- [Fig. S12](scripts/run_nitrogen_budget.R) compares atmospheric nitrogen deposition, lake-water nitrogen inventories, and estimated nitrogen in *Leptolyngbya* biomass.
- [Physical profiles](R/internal/supporting/physical/ctd_profiles_teos10.R) combine CTD and LISST observations. Run the [mixed-layer depth calculation](R/internal/supporting/physical/ltp_mixed_layer_depth.R) first.
- The [seasonal opportunity analysis](scripts/leptolyngbya_seasonal_opportunity.R) relates changes in *Leptolyngbya* to autumn mixing. The Fig. 6 script compares three ways of assigning mixed-layer depth to sampling intervals. The Fig. S14 bin counts remain unverified.
- [Fig. S17](scripts/nutrients_2020.R) compares atmospheric deposition and surface-water nutrients in August–October 2020 with their historical distributions.
