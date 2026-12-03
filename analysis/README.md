# Additional analyses

Scripts for the comparisons with observed yields, the sensitivity tests, the revenue comparison, the potato bound and the two tests of the climate input. Scripts that rerun the water balance use the model functions of the hazard notebook unchanged (`nbdefs.py`); `cordex_common.py` holds the helpers shared by the two CORDEX tests. Scripts that rerun a saved configuration first reproduce it and stop if they do not.

| Script | Paper | Output (in `results_germany/` unless stated) | Inputs not included in this repository |
|---|---|---|---|
| `revenue_comparison.py` | Table 6 | `risk/revenue_at_risk_by_configuration.csv`, `revenue_at_risk_by_configuration_members.csv`, `annual_revenue_by_config_MEUR.csv` | – |
| `yield_comparison.py` | Table 3 (correlations) | `risk/validation_vs_eurostat_yields.csv` (with a short `_README.txt`), `eurostat_yield_anomalies_pct.csv` | – |
| `calendar_parameter_tests.py` | Table 4, Table S4 (E1b) | `dwd_observed/calendar_decomposition_O_E1b_E1.csv`, `parameter_sensitivity_pm20.csv`, `dwd_germany_dates_climaax_fractions_2000_2024.nc` | gridded DWD weather, GMTED2010 |
| `soil_awc_test.py` | Table 4 (soil water capacity only) | `dwd_observed/soil_awc_sensitivity.csv` | gridded DWD weather |
| `scale_comparison.py` | Table 3, Table S3 | `risk/scale_comparison_vs_eurostat.csv` | – |
| `build_district_inputs.py` | Table S5 (inputs) | `analysis/district_data/` | `data/district/` |
| `district_validation.py` | Table S5 | `district_validation/` | – |
| `mapspam_germany_totals.py` | Potato bound | `risk/mapspam2020_germany_totals_by_technology.csv` | MapSPAM CSV archives |
| `potato_bound.py` | Sections 2.9 and 3.7 | `risk/potato_irrigation_bound.csv` | – |
| `bias_adjusted_cordex.py` | Table S6 (E3<sub>BA</sub>, E4<sub>BA</sub>) | `bias_adjustment/` | CORDEX files, gridded DWD weather, GMTED2010 |
| `shifted_calendar_2081_2100.py` | Table S7 (E4<sub>shift</sub>) | `shifted_calendar/` | CORDEX files, `results_germany/cases/` (Zenodo) |

`data/README.md` describes where the inputs come from and where to put them.

Run from the repository folder, in the `climaax_droughts` environment. All output files of the scripts are included in this repository, so each line can be run on its own:

```bash
python analysis/revenue_comparison.py results_germany results_germany/risk
python analysis/yield_comparison.py results_germany results_germany/risk analysis/eurostat_apro_cpsh1_DE.json results_germany/risk/annual_revenue_by_config_MEUR.csv
python analysis/calendar_parameter_tests.py . results_germany/dwd_observed --data-dir data
python analysis/soil_awc_test.py . results_germany/dwd_observed --data-dir data
python analysis/scale_comparison.py results_germany analysis/eurostat_apro_cpsh1_DE.json results_germany/dwd_observed/dwd_germany_dates_climaax_fractions_2000_2024.nc results_germany/risk
python analysis/build_district_inputs.py data/district/Final_data.csv data/district/NUTS_RG_03M_2021_4326_LEVL_3.geojson results_germany/dwd_observed/dwd_germany_calendar_2000_2024.nc analysis/district_data
python analysis/district_validation.py results_germany results_germany/dwd_observed/dwd_germany_dates_climaax_fractions_2000_2024.nc analysis/district_data results_germany/district_validation
python analysis/mapspam_germany_totals.py data/mapspam_csv results_germany/risk/mapspam2020_germany_totals_by_technology.csv
python analysis/potato_bound.py results_germany results_germany/risk/mapspam2020_germany_totals_by_technology.csv results_germany/risk
python analysis/bias_adjusted_cordex.py --notebook Germany_CLIMAAX_Agricultural_Drought_Hazard.ipynb --crop-table crop_table_germany.csv --results results_germany --data-dir data --out results_germany/bias_adjustment --tmp <scratch folder, about 4 GB> --pairs NorESM1-M_RCA4 CNRM-CM5_RACMO22E
python analysis/shifted_calendar_2081_2100.py --notebook Germany_CLIMAAX_Agricultural_Drought_Hazard.ipynb --crop-table crop_table_germany.csv --results results_germany --data-dir data --out results_germany/shifted_calendar --pairs NorESM1-M_RCA4 MPI-ESM-LR_RCA4 CNRM-CM5_RACMO22E CNRM-CM5_ALADIN63 NorESM1-M_REMO2015
python analysis/shifted_calendar_2081_2100.py --notebook Germany_CLIMAAX_Agricultural_Drought_Hazard.ipynb --crop-table crop_table_germany.csv --results results_germany --data-dir data --out results_germany/shifted_calendar --combine
```

The five pairs of `shifted_calendar_2081_2100.py` can be split over several calls or computers; `--combine` makes the ensemble tables once all five are done.

## Revenue comparison

Eq. (4) of the paper is applied cell by cell to O, E1, E2, E3, C and D. The value of production is the MapSPAM rainfed production (`risk/risk_maps.nc`) times the price in `risk/risk_prices_used.csv`. CORDEX fields are remapped to the 0.11° grid with the rule of the hazard notebook (nearest valid native cell within 25 km). The script prints two checks: O reproduces `risk/risk_present_dwd_summary.csv`, and E3 reproduces the baseline losses in `risk/risk_future_member.csv`.

## Comparison with national yields

`yield_comparison.py` computes the Pearson and Spearman correlations between the simulated national potential loss of O and E1 and the detrended yield anomalies of Eurostat (`apro_cpsh1`, Germany), and Williams' t test for the difference between the two correlations. The Eurostat data are read from `eurostat_apro_cpsh1_DE.json`, downloaded on 1 December 2026; the same numbers are in `results_germany/risk/eurostat_apro_cpsh1_DE_2000_2025.csv`.

`scale_comparison.py` compares the size of the year-to-year changes for O, E1 and E1b: the ratio of the standard deviations of the simulated loss and of the yield anomaly (SD ratio), with a 95 % interval from 10 000 bootstrap samples of the years; the ordinary least-squares slope of the yield anomaly on the loss; the Pearson and Spearman correlations; the values of 2018; and Williams' test against O. The national loss is the area-weighted mean (cosine of latitude) over the valid cells and, as a check, the mean weighted by the value of rainfed production. The national series reproduce `dwd_observed/dwd_annual_crop_summary.csv` and `risk/annual_revenue_by_config_MEUR.csv`.

## Comparison with district yields

`build_district_inputs.py` reads two original files from `data/district/`: `Final_data.csv` of Duden, Nacke and Offermann (OpenAgrar) and the NUTS-3 regions of Eurostat GISCO. It writes three files to `analysis/district_data/`, which are included in this repository:

* `duden_districts.csv`: number, NUTS-3 code and name of the 397 districts;
* `duden_final_2000_2021_subset.csv`: the yields and areas of winter wheat (`ww`), winter barley (`wb`), winter rape (`wrape`), grain maize, silage maize, potatoes (`potat_tot`) and sugar beet (`sugarbeet`), and the arable land (`ArabLand`), 2000–2021, with the values as published (the authors set the value of outliers to NA);
* `grid_cell_nuts3_2021.csv`: for every cell of the 0.11° grid with at least one sub-point in Germany, the NUTS-3 region of the cell centre and the number of the cell's 5 × 5 sub-points in each region. The cell number is row × 86 + column of the grid of run O.

`district_validation.py` computes the district losses of O, E1 and E1b: the mean of the cell losses in the district, weighted by the cosine of latitude and by the number of the cell's sub-points in the district. Each district yield series is detrended linearly, and the loss is correlated with the yield anomaly over the common years (at least 15). The script reports, per crop and run, the median and interquartile range of the district correlations, the share and number of districts with a negative correlation, and pooled correlations of all district-years; it also compares the runs district by district. The districts are spatially correlated, so the p values of these comparisons are optimistic. Grain and silage maize are both compared with the maize loss; sunflower and soybean are not in the data set.

## Sensitivity tests

`calendar_parameter_tests.py` runs E1b, which keeps the DWD sowing and harvest dates of O but uses the stage fractions of the CLIMAAX crop table, and the one-at-a-time tests of run S: the soil water capacity, the yield response factor K<sub>y</sub> and the maximum rooting depth (RD2 in the crop table; the minimum rooting depth stays at 0.2 m) multiplied by 0.8 and by 1.2. It uses `run_annual_case` of the hazard notebook with DWD weather for 2000–2024 and stops unless O and E1 reproduce the saved runs. Inputs: soil water capacity, thermal zones and cell mask from the saved run O, cell elevation from the GMTED2010 raster `data/mn30_grd/w001001.adf`, and the gridded DWD weather (below).

`soil_awc_test.py` is the earlier test of the soil water capacity alone, with the same result for this parameter. It uses `run_annual_case` of the hazard notebook with the soil available water capacity × 0.8, × 1.0 and × 1.2, DWD weather 2000–2024 and `crop_table_germany.csv`. Inputs:

* soil water capacity and thermal zones from `results_germany/dwd_observed/dwd_germany_calendar_2000_2024.nc`;
* cell elevation from the GMTED2010 raster `data/mn30_grd/w001001.adf`, read with the notebook's `raster_to_grid`. If the raster is missing, the script uses `dwd_elev_recovered.npy`: elevations recovered from the saved annual ET₀ of run O by `invert_elevation.py`;
* the gridded DWD weather (below).

The script stops unless the run with × 1.0 reproduces the saved run O (same missing values, difference below 0.001 percentage points). Add `--quick` to test the set-up first (× 1.0 for 2000–2001 only, no output files).

## Potato bound

`mapspam_germany_totals.py` sums the MapSPAM 2020 production and physical area of Germany by technology (all, irrigated and rainfed) from the global CSV archives. `potato_bound.py` then scales the rainfed potato exposure of every cell by one national factor, so that 56 % of the potato area is rainfed, as in the statistics for 2022. It uses two assumptions: irrigated and rainfed fields have the same yield, or they keep the MapSPAM ratio of irrigated to rainfed yield. The national potato production is not changed.

## Tests of the climate input

`bias_adjusted_cordex.py` adjusts the six driving variables of two GCM–RCM pairs, NorESM1-M/RCA4 and CNRM-CM5/RACMO22E, to the gridded DWD data. The daily model fields are moved to the 0.11° grid (nearest valid model cell within 25 km) and adjusted by empirical quantile mapping for each grid cell and calendar month, with 2000–2024 as the calibration period. Values outside the calibration range get the correction of the nearest end of the range, as a difference for temperature and humidity and as a ratio for precipitation, wind and radiation; minimum temperature is then limited to the maximum temperature. The same transfer functions are applied to RCP8.5 for 2081–2100. To separate the adjustment from the change of grid, both pairs are also run on the 0.11° grid without adjustment. Inputs: the CORDEX files as downloaded by the hazard notebook, the gridded DWD weather and GMTED2010, and about 4 GB of scratch space.

`shifted_calendar_2081_2100.py` runs RCP8.5 for 2081–2100 for the five GCM–RCM pairs with the DWD calendar moved 14 days earlier: winter crops (wheat, barley, rapeseed) are harvested 14 days earlier and sown on the same date, and summer crops are sown and harvested 14 days earlier. The stage fractions are kept. For each pair it first computes 2081–2082 again with the frozen calendar and stops unless the result matches the saved run in `results_germany/cases/` (archived on Zenodo, see the main README). It also checks the frozen national changes and extra revenue against `cordex_baseline_2000_2024/change_vs_baseline_member.csv` and `risk/risk_future_member.csv`.

## Gridded DWD weather

`calendar_parameter_tests.py`, `soil_awc_test.py` and `bias_adjusted_cordex.py` read the gridded DWD weather in `results_germany/dwd_observed/gridded_forcing/039a0d09d363/`, written by section 16c of the hazard notebook and not included here (about 0.7 GB). The folder name is a hash of the DWD input file names and sizes and of the settings. With other input files it changes; pass the new name with `--forcing` (`calendar_parameter_tests.py`, `bias_adjusted_cordex.py`) or set `FDIR` in `soil_awc_test.py`.

## Checks

* `calendar_parameter_tests.py`: O and E1 reproduce the saved runs (largest differences 4.6 × 10⁻⁵ and 5.0 × 10⁻⁵ percentage points).
* `shifted_calendar_2081_2100.py`: the frozen calendar reproduces the saved 2081–2082 results of every pair (largest difference 4.6 × 10⁻⁵ percentage points), and the frozen national changes and extra revenue reproduce the saved tables.
* `bias_adjusted_cordex.py`: after quantile mapping, the monthly means of all six variables equal those of the DWD data (largest difference 0.005).
* `scale_comparison.py`: the national series reproduce `dwd_annual_crop_summary.csv` and `annual_revenue_by_config_MEUR.csv`.
* `build_district_inputs.py` and `district_validation.py`: the files in `analysis/district_data/` and `results_germany/district_validation/` were made with the commands above; they reproduce all values of Table S5 and the district results in the text of the paper.
