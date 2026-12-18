# Lake Tahoe response to the 2021 Caldor Fire

R and Python scripts for six main figures, 18 supplemental figures and four supplemental tables.

**Code and data contact:** Dante A. Capone, UC Davis Tahoe Environmental Research Center. [Email](mailto:dalcapone@ucdavis.edu) · [ORCID](https://orcid.org/0009-0005-1232-359X)

**Suggested code citation:** Capone, D. A. (2026). *Lake Tahoe response to the 2021 Caldor Fire* [analysis code]. GitHub. Include the commit used for your analysis.

## Project summary

How long does a wildfire affect a lake after the smoke clears? This study compares conditions during and after the Caldor Fire with Lake Tahoe's seasonal monitoring record. It follows light, nutrient deposition and tributary runoff, then tracks changes in phytoplankton and the persistence of *Leptolyngbya* as the lake mixes.

## Data and repository layout

![Lake monitoring, smoke and map records, tributary measurements, and ash collections and experiments feed the Dryad archive. Scripts for figures, supplements and tables read those data and write to output.](docs/data-layout.svg)

The companion Dryad archive contains the measurements, processed time series, map layers and supplied artwork. For the matching archive, contact Dante using the email above. [inputs.csv](inputs.csv) lists the exact files used by each figure and table.

## Repository files

Each main figure has a folder. The numbered scripts follow the analysis from inputs to finished panels.

| Figure | What the scripts do |
|---|---|
| [1. Study sites and smoke](scripts/figures/01_sites_and_smoke) | Map the sampling sites and fire perimeter, then add daily PM2.5 and the Sentinel-2B scene. |
| [2. Light, deposition and runoff](scripts/figures/02_light_deposition_runoff) | Compare light penetration, heat flux, atmospheric nutrient deposition and tributary flow. |
| [3. Nutrients and ash](scripts/figures/03_nutrients_and_ash) | Compare 2021 nutrients with historical observations, then plot ash chemistry and experimental primary production. |
| [4. Phytoplankton](scripts/figures/04_phytoplankton) | Combine chlorophyll profiles with upper and lower water-column biovolume. Figure S6 uses abundance. |
| [5. Recovery](scripts/figures/05_recovery) | Plot recovery times alongside mixing depth, stability and changes in *Leptolyngbya* inventories. |
| [6. Seasonal accumulation](scripts/figures/06_seasonal_accumulation) | Calculate accumulation intervals, draw the seasonal calendar and add the supplied conceptual panels. Figure S14 uses the same intervals to examine mixing depth. |

- [Supplemental figures](scripts/supplement) are named by figure number and subject. S6 and S14 use the main-figure folders linked above.
- [Supplemental tables](scripts/tables) cover shoreline ash deposition, midlake nutrient deposition, top phytoplankton taxa by depth and recovery times. The recovery folder also refits the historical reference for 29 endpoints. Figure 5 reads the archived recovery synthesis.
- [Shared R functions](scripts/shared) handle calculations and plot settings used across analyses.
- [targets.csv](targets.csv) lists every figure and table ID, its entry script and its output. [verification.csv](verification.csv) records comparisons from the original Dryad rebuild.

## Run the analyses

Use R 4.5.1 and Python 3.10. Extract the data archive so that `dryad/datasets/` sits beside `reproduce.py`. From the repository root, run:

```sh
python -m pip install -r requirements.txt
Rscript install.R
python reproduce.py --check
python reproduce.py fig02
```

The last command writes `output/fig02.png` and `output/fig02.log`. Additional data tables go under `output/results/fig02/`.

| To | Run |
|---|---|
| List all figure and table IDs | `python reproduce.py --list` |
| Build a supplement or table | `python reproduce.py s09 table_midlake` |
| Build everything | `python reproduce.py` |
| Use another data folder | `python reproduce.py fig02 --data /path/to/archive` |
| Check R and Python syntax | `python check_scripts.py` |

Use `--output PATH` to change the results folder or `--rscript PATH` to select R. On Linux, building the R packages from source requires GDAL, GEOS, PROJ, udunits2 and font-rendering development libraries. The figures request Times New Roman.

## Acknowledgments

The analyses draw on long-term lake monitoring by UC Davis TERC, USGS tributary records, NOAA smoke observations, air-quality monitoring, and the teams that collected and analyzed ash. The study map uses CAL FIRE, TRPA, USGS and Copernicus Sentinel-2B data.

## References

- Chandra et al. (2022). *Tahoe Wildfire Smoke Study Final Report*, Table 1. [Report](https://www.tahoesciencecouncil.org/_files/ugd/c115bf_0ea7a6ff5ca4456f8ffc7a45da1fc578.pdf#page=14)
- Valbuena, S. *Lake-Tools*. Used for lake stability and mixing calculations. [Software attribution and license](attribution/NOTICE.md)
