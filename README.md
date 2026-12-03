# Agricultural drought hazard and revenue at risk in Germany: code and processed results

Code and processed results for the paper:

> Salmani, H., Niazkar, M., Taherifar, A. and Perez Blanco, C. D.: How methodological choices alter agricultural drought hazard and revenue-at-risk estimates: an observation-constrained assessment across Germany.

The reference will be completed when the paper is published.

The study evaluates the agricultural drought workflow of the CLIMAAX project for eight rainfed crops in Germany. It compares the default workflow with a version driven by observations (DWD station weather and DWD crop phenology, 2000–2024) and converts the simulated potential yield loss into revenue at risk. The code builds on the CLIMAAX DROUGHTS repository ([CLIMAAX/DROUGHTS](https://github.com/CLIMAAX/DROUGHTS)) at commit `e463b94`.

Archived version (code and all processed results): [Zenodo DOI, to be added]

## Contents

| Path | Content |
|---|---|
| `Germany_CLIMAAX_Agricultural_Drought_Hazard.ipynb` | Hazard notebook: FAO-56 soil water balance and potential yield loss with EURO-CORDEX (45 runs), with DWD observations and with the CORDEX baselines 2000–2024; crop calendar from DWD phenology |
| `Germany_CLIMAAX_Agricultural_Drought_Risk.ipynb` | Risk notebook: revenue at risk from the potential loss, MapSPAM rainfed production and Eurostat prices |
| `climaax_default_2000_2024.py` | CLIMAAX default set-up for 2000–2024 and the steps A–D from the observation-driven run to the default |
| `pack_figure_data.py` | Collects the gridded results used in the maps in `results_germany/figure_data_germany.nc` |
| `make_paper_figures.py` | Figures 1–6 and S1–S9 of the paper (the supplementary figures are saved as `FigS_change_matrix_<crop>` and `FigS_present_revenue_loss_maps`) |
| `make_figures_900dpi.py` | Runs `make_paper_figures.py` unchanged and saves the figures at 900 dpi, with the supplementary figures numbered S1–S9 |
| `analysis/` | Comparisons with national and district yields (Tables 3, S3 and S5), sensitivity tests (Tables 4 and S4), revenue comparison (Table 6), potato bound and the tests of the climate input (Tables S6 and S7); see `analysis/README.md` |
| `crop_table.csv` | Crop table of CLIMAAX (unchanged copy) |
| `crop_table_germany.csv` | Crop table with sowing, harvest and stage dates from DWD phenology |
| `results_germany/` | Processed results: national summaries (CSV) and gridded fields (NetCDF); see `results_germany/README.md` |
| `analysis/district_data/` | District yields 2000–2021 and the NUTS-3 regions of the grid cells, made by `analysis/build_district_inputs.py` |
| `data/` | Input data, not included; see `data/README.md` |
| `environment.yml` | Conda environment |

## Set-up

```bash
conda env create -f environment.yml
conda activate climaax_droughts
jupyter lab
```

The environment is the one of CLIMAAX/DROUGHTS, with `openpyxl` added to read the DWD Excel files.

## Input data

The notebooks download most inputs on first use: EURO-CORDEX data from the Copernicus Climate Data Store (CDS), the soil available water capacity (Zenodo), GMTED2010 elevation (USGS), the FAO thermal climate map, the boundary of Germany (Eurostat GISCO), the DWD station lists and, only if the crop calendar is rebuilt, the DWD phenology files. Eurostat prices are read with the `eurostat` package. Two inputs are prepared by hand: the DWD daily station data, as six Excel files, and the MapSPAM production file if its automatic download is refused. See `data/README.md`.

The CORDEX download needs a CDS account, the personal access token in `~/.cdsapirc` and the CORDEX licence accepted on the CDS website. Do not write the token into a notebook. The 45 future runs read 270 CORDEX files of about 210 GB in total.

## How to reproduce the results

Run all steps from the repository folder.

1. **Hazard notebook.** Run sections 1–9 (settings, download of missing input files, model definitions), then the sections that are needed:
   * 10–13: the 45 future CORDEX runs, summary tables and ensemble means (E4);
   * 15: the same runs driven by each model's mean year (E2 for CORDEX);
   * 16: the runs with observed DWD weather (O, E1 and E2 for DWD);
   * 17: the CORDEX baselines 2000–2024 (E3) and the change of each run relative to its own baseline;
   * 18: the crop calendar from DWD phenology. This section is skipped while `crop_table_germany.csv` exists, because a new table would invalidate the CORDEX runs.

   Section 14 is an extra benchmark that is not used in the paper.
2. **CLIMAAX default set-up:** `python climaax_default_2000_2024.py`. It needs the gridded DWD weather of section 16 and the CORDEX baseline input files of section 17.
3. **Risk notebook:** run all cells.
4. **Additional analyses:** see `analysis/README.md`. The comparison with district yields needs two files in `data/district/` (see `data/README.md`).
5. **Figures:** `python pack_figure_data.py`, then `python make_paper_figures.py` (output in `results_germany/paper_figures/`). For 900 dpi files: `python make_figures_900dpi.py --out figures_900dpi`.

`make_paper_figures.py` reads only files included in this repository, so the figures can be redrawn without running the models.

## Experiments and results

| Run | Set-up | Files in `results_germany/` |
|---|---|---|
| O | DWD daily weather, DWD crop calendar, sequential years, 2000–2024 | `dwd_observed/dwd_germany_calendar_2000_2024.nc`; `dwd_observed/dwd_annual_crop_summary.csv` and `dwd_period_crop_summary.csv` (variant `germany_calendar`) |
| E1 | As O, with the CLIMAAX crop calendar | `dwd_observed/dwd_climaax_original_2000_2024.nc`; same CSV files (variant `climaax_original`) |
| E1b | As O, with the DWD sowing and harvest dates and the stage fractions of the CLIMAAX crop table | `dwd_observed/dwd_germany_dates_climaax_fractions_2000_2024.nc`, `dwd_observed/calendar_decomposition_O_E1b_E1.csv` |
| E2 | Mean year instead of the daily weather, for DWD and for the 45 CORDEX runs | `dwd_observed/*_climatology_repeated.nc`, `dwd_observed/dwd_controlled_comparison.csv`, `methodological_ablation/controlled_*_crop_comparison.csv` |
| E3 | CORDEX baselines 2000–2024 (historical + RCP8.5), not bias adjusted | `cordex_baseline_2000_2024/` |
| E3<sub>BA</sub>, E4<sub>BA</sub> | Two GCM–RCM pairs on the 0.11° grid, without and with quantile mapping to the gridded DWD data: baseline 2000–2024 and RCP8.5 2081–2100 | `bias_adjustment/` |
| E4 | CORDEX, three RCPs and three periods, change relative to each model's baseline | `ensemble/`, `annual_*_crop_summary.csv`, `period_*_crop_summary.csv`, `cordex_baseline_2000_2024/change_vs_baseline_*.csv` |
| E4<sub>shift</sub> | As E4 for RCP8.5, 2081–2100, with the DWD crop calendar 14 days earlier, five GCM–RCM pairs | `shifted_calendar/` |
| A–D | From O to the CLIMAAX default set-up, one element at a time | `climaax_default_2000_2024/` |
| S | Soil water capacity, yield response factor and maximum rooting depth × 0.8 and × 1.2, one at a time | `dwd_observed/parameter_sensitivity_pm20.csv` (soil water capacity alone also in `soil_awc_sensitivity.csv`) |
| Risk | Revenue at risk, present day and future, and the potato bound | `risk/` |

The comparisons of the simulated losses with observed yields are in `risk/validation_vs_eurostat_yields.csv` and `risk/scale_comparison_vs_eurostat.csv` (national yields, Eurostat) and in `district_validation/` (district yields of Duden et al., 2024).

The gridded results of the single CORDEX runs for E4 (`cases/`, 45 files) and for E2 (`methodological_ablation/*_controlled.nc`, 45 files), 177 MB together, are too large for this repository and are archived with it on Zenodo. Copy them into `results_germany/` to run `pack_figure_data.py` or the risk notebook without running the models again.

## Changes to the CLIMAAX code

The hazard notebook keeps the FAO-56 core, the crop parameters and the soil data of the CLIMAAX workflow. Unlike the original day-of-year climatological mean, it runs every year separately, carries soil moisture from year to year, conserves annual precipitation when 360-, 365- and 366-day calendars are mapped to 365 model days, and assigns growing seasons that cross the new year to the harvest year. It also fixes a zero- versus one-based day-index inconsistency of the original code and states the off-season water balance explicitly. It adds the runs with DWD observations, the CORDEX baselines 2000–2024 and the crop calendar from DWD phenology. The notebook header and Section 2.2.2 of the paper describe the changes.

## Licence

Code and notebooks: `Apache-2.0 OR CC-BY-4.0`, the same licence as CLIMAAX/DROUGHTS; users may choose either licence. See `LICENSE-Apache-2.0`, `LICENSE-CC-BY-4.0` and `NOTICE`.

Processed results in `results_germany/`: CC BY 4.0. Some layers are derived from third-party data that keep their own terms:

* `AWC_mm_per_m` in the hazard NetCDF files: soil available water capacity from Hengl and Gupta (2019), CC BY-NC-SA 4.0;
* `thermal_zone`: FAO thermal climate zones, FAO terms of use;
* the outline of Germany (`germany_outline_wkt` in `figure_data_germany.nc`) and the cell masks derived from it: Eurostat GISCO NUTS 2021, non-commercial use, © EuroGeographics for the administrative boundaries;
* fields computed from EURO-CORDEX data: CORDEX terms of use (the CORDEX licence of the Climate Data Store);
* fields computed from DWD data: CC BY 4.0, source: Deutscher Wetterdienst;
* `production_t` in `risk/risk_maps.nc` and `risk/mapspam2020_germany_totals_by_technology.csv`: MapSPAM 2020 (IFPRI), terms of the Harvard Dataverse record;
* `district_validation/` and the files in `analysis/district_data/`: derived from the district crop data of Duden, Nacke and Offermann (OpenAgrar, CC BY 4.0, with data of the German statistical offices under the Data licence Germany – attribution – version 2.0) and from the NUTS-3 regions of Eurostat GISCO NUTS 2021 (non-commercial use, © EuroGeographics for the administrative boundaries).

## Data sources

* Deutscher Wetterdienst (DWD), Climate Data Center: daily station observations (kl, more_precip, solar) and phenological observations of crops (annual reporters). Source: Deutscher Wetterdienst.
* EURO-CORDEX EUR-11 (Jacob et al., 2014), obtained from the Copernicus Climate Data Store: CORDEX regional climate model data on single levels, https://doi.org/10.24381/cds.bc91edc3. Contains modified Copernicus Climate Change Service information 2026. Neither the European Commission nor ECMWF is responsible for any use that may be made of the Copernicus information or data it contains.
* Hengl, T. and Gupta, S.: Soil available water capacity in mm derived for 5 standard layers (0–10, 10–30, 30–60, 60–100 and 100–200 cm) at 250 m resolution (v0.1), Zenodo, https://doi.org/10.5281/zenodo.2629149, 2019.
* Danielson, J. J. and Gesch, D. B.: Global multi-resolution terrain elevation data 2010 (GMTED2010), U.S. Geological Survey Open-File Report 2011–1073, https://doi.org/10.3133/ofr20111073, 2011.
* FAO: Thermal climate zones of the world (FGGD), FAO Data Catalogue, https://data.fao.org/catalog/dataset/68790fd0-690c-11db-a5a5-000d939bc5d8, 2007.
* IFPRI: Global spatially-disaggregated crop production statistics data for 2020, version 2.0 release 2, Harvard Dataverse, https://doi.org/10.7910/DVN/SWPENT.
* Eurostat: selling prices of crop products (apri_ap_crpouta), https://doi.org/10.2908/APRI_AP_CRPOUTA, and crop production in EU standard humidity (apro_cpsh1), https://doi.org/10.2908/APRO_CPSH1.
* Eurostat GISCO: NUTS 2021, level 0, 1:10 million, and level 3, 1:3 million. © EuroGeographics for the administrative boundaries.
* Duden, C., Nacke, C. and Offermann, F.: Crop yields and area in Germany from 1979 to 2021 at a harmonized district-level, OpenAgrar, https://doi.org/10.3220/DATA20231117103252-0, 2023 (CC BY 4.0). Described in: Duden, C., Nacke, C. and Offermann, F.: German yield and area data for 11 crops from 1979 to 2021 at a harmonized spatial resolution of 397 districts, Sci. Data, 11, 95, https://doi.org/10.1038/s41597-024-02951-8, 2024.

CORDEX: We acknowledge the World Climate Research Programme's Working Group on Regional Climate, and the Working Group on Coupled Modelling, former coordinating body of CORDEX and responsible panel for CMIP5. We also thank the climate modelling groups (listed in Section 2.5 of the paper) for producing and making available their model output. We also acknowledge the Earth System Grid Federation infrastructure, an international effort led by the U.S. Department of Energy's Program for Climate Model Diagnosis and Intercomparison, the European Network for Earth System Modelling and other partners in the Global Organisation for Earth System Science Portals (GO-ESSP).

## Acknowledgements

We thank the developers of the CLIMAAX DROUGHTS workflow for making their code openly available, and the voluntary observers of the DWD phenological network.

## Citation

Please cite the paper and the archived version of this repository. GitHub shows the citation from `CITATION.cff` under "Cite this repository".
