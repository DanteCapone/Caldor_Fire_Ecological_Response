# Lake Tahoe response to the 2021 Caldor Fire

This repository rebuilds manuscript Figures 1–6, supplemental Figures S1–S18 and four supplemental table analyses from the accompanying Dryad data package. **Figure 1** is the study-site map, air-quality time series and satellite scene. **Figure 2** is Caldor forcing.

## Reproduce the figures and tables

1. Download this code and the matching Caldor data archive. Extract the data so that `dryad/files.csv` and `dryad/datasets/` sit alongside `reproduce.py`. You can keep the extracted data elsewhere and pass `--data PATH`.
2. Install R 4.5.1 and Python 3.10. Put `Rscript` on your PATH, or pass its location with `--rscript`. From the code directory, install Python dependencies with `python -m pip install -r requirements.txt` and R dependencies with `Rscript install.R`. The R installer uses the version manifest and a project-local library. On Linux, building sf and the graphics packages from source requires GDAL, GEOS, PROJ, udunits2 and the system font/rendering development libraries. Figures request Times New Roman. The graphics device uses an available substitute if that font is absent.
3. List targets, check the data download and render.

```shell
python reproduce.py --list
python reproduce.py --check
python reproduce.py fig02
python reproduce.py s09 table_shoreline_idw
python reproduce.py
```

Use `python check_scripts.py` to parse all R and Python files without running the analyses. Use `--output PATH` on the rendering command for a different results directory. Each target constructs a fresh temporary working directory containing its declared inputs. Plots are PNGs. The runner saves a log per target, a primary output named after the target and additional numerical exports under `output/results/`. A failed input check or render returns a nonzero process status. A full run requires disk space for rendering as well as the extracted data and outputs.

## Find an analysis

[targets.csv](targets.csv) maps figures and tables to the executable recipes and original authoring sources. Run the recipe through the launcher to resolve inputs. [inputs.csv](inputs.csv) identifies the data files for each target, the project path expected by the analysis and the release checksum. Shared calculations live under `R/` and `analysis/`.

| Target | Content |
|---|---|
| fig01–fig03 | Study sites and smoke exposure; radiative, deposition and runoff forcing; nutrient comparisons and ash experiments |
| fig04–fig06 | Phytoplankton and chlorophyll; ecosystem recovery and inventories; seasonal accumulation calendar and supplied schematics |
| s01–s06 | Annual smoke, mapped ash deposition, heat budget, nutrients, runoff and phytoplankton abundance |
| s07–s12 | Monthly biovolume profiles, projected accumulation, community departure, SIMPER, phytoplankton responders and nitrogen inventories |
| s13–s18 | Water-column physics, accumulation and mixing, environmental niche space, 2011–2012 context, 2020 nutrients and cyanobacterial biovolume |
| table_shoreline_idw | Site measurements, lake polygon and observed MLTP mixed-layer depth to IDW elemental loads and mixed-layer equivalents |
| table_midlake | Time-weighted midlake deposition from measured collection intervals for the 16-day and 69-day windows |
| table_recovery | Tab-delimited recovery table recalculated from the dated endpoint observations |
| table_taxa | Full-record taxon integration, top-20 ranking and seasonal community-distance summaries; Excel and Word exports |
| recovery_refit | Refit of the historical reference and recovery metrics from native-resolution observations, with PM and community series rebuilt for this analysis |

Figures 4/S6 and 6/S14 share their respective analysis code. Figure 6 includes the author's supplied conceptual panels. S7 recalculates monthly means from depth-specific taxon measurements. For S16 the optical input includes the visit-level accepted PAR estimates. Other processed inputs include conductivity-derived MLD and stability, seasonal visit tables and profile-based N budgets. The data README describes these starting points. The recovery table refits all 29 endpoint rows. Figure 5 also uses a separate saved synthesis with display classifications and persistence sensitivities. Table recipes use subjects because the working manuscript and saved tables use conflicting supplemental numbers.

Lake-Tools software used upstream for lake physics is credited in [the attribution notice](attribution/NOTICE.md). The upstream license accompanies the notice.
