# Processed results

Results of the hazard notebook, the risk notebook and the scripts, as used in the paper. Run names (O, E1, E1b, E2, E3, E3<sub>BA</sub>, E4, E4<sub>BA</sub>, E4<sub>shift</sub>, A–D, S) follow Table 2 of the paper.

* Potential loss is the potential rainfed yield loss in percent, relative to a crop without water limitation. Changes are in percentage points (pp). Money is in million EUR (MEUR) or thousand EUR (kEUR), nominal prices.
* Grids: the DWD runs, the ensemble means, `figure_data_germany.nc`, `risk/risk_maps.nc` and the runs in `bias_adjustment/` use the regular 0.11° grid of the study (73 × 86 cells; `valid_mask` marks the 3719 cells of the study domain). The single CORDEX runs, including those in `shifted_calendar/`, use the native EUR-11 grid of each model.
* Paths in `processing_manifest.csv`, `spatial_ensemble_manifest.csv` and `run_config.json` are relative to the repository folder. They were absolute paths on the computer of the authors; nothing else was changed in the result files.

## Top level

| File | Content |
|---|---|
| `annual_member_crop_summary.csv` | E4: national potential loss per CORDEX run, year and crop (mean, median, 10th and 90th percentile over the native grid cells) |
| `annual_ensemble_crop_summary.csv` | E4: ensemble statistics of the five GCM–RCM pairs per year |
| `period_member_crop_summary.csv`, `period_ensemble_crop_summary.csv` | E4: period means per run and for the ensemble |
| `figure_data_germany.nc` | Period-mean potential loss on the 0.11° grid for the maps: O, DWD mean year, the 45 future runs and the five CORDEX baselines, with the outline of Germany (made by `pack_figure_data.py`) |
| `climate_input_manifest.csv` | The 270 CORDEX input files of the future runs (name and size) |
| `processing_manifest.csv`, `spatial_ensemble_manifest.csv`, `run_config.json` | Provenance of the future runs |
| `crop_parameters_original_selected.csv` | CLIMAAX crop parameters of the eight crops |

## `dwd_observed/` (O, E1, E1b, E2 with DWD weather, S)

| File | Content |
|---|---|
| `dwd_germany_calendar_2000_2024.nc` | O: yearly potential loss per crop (`yield_loss_pct`), annual ET₀ and precipitation, soil water capacity, thermal zone and cell mask |
| `dwd_climaax_original_2000_2024.nc` | E1: as O, with the CLIMAAX crop calendar |
| `dwd_germany_dates_climaax_fractions_2000_2024.nc` | E1b: as O, with the DWD sowing and harvest dates and the stage fractions of the CLIMAAX crop table |
| `calendar_decomposition_O_E1b_E1.csv` | Potential loss and revenue at risk of O, E1b and E1 per crop, the parts of the difference O − E1 due to the dates and to the stage fractions, and the stage lengths of the three calendars (Table S4; `analysis/calendar_parameter_tests.py`) |
| `*_climatology_repeated.nc` | E2: as O and E1, driven by the DWD mean year |
| `dwd_annual_crop_summary.csv` | National potential loss per year and crop for both calendars (variants `germany_calendar` and `climaax_original`), with annual precipitation and ET₀ |
| `dwd_period_crop_summary.csv` | 2000–2024 mean, interannual standard deviation and largest yearly loss |
| `dwd_controlled_comparison.csv` | E2: daily weather minus mean year, per crop and calendar |
| `dwd_top5_loss_years.csv` | The five years with the largest loss per crop |
| `dwd_station_qc_report.csv` | Stations and quality control per variable |
| `dwd_station_metadata_downloaded.csv` | Station coordinates and heights from the DWD station description files |
| `parameter_sensitivity_pm20.csv` | S: potential loss and revenue at risk with the soil water capacity, the yield response factor and the maximum rooting depth × 0.8 and × 1.2, one at a time (Table 4; `analysis/calendar_parameter_tests.py`) |
| `soil_awc_sensitivity.csv` | S: potential loss and revenue at risk with the soil water capacity × 0.8, × 1.0 and × 1.2 (`analysis/soil_awc_test.py`) |
| `phenology/germany_crop_calendar_from_dwd.csv` | DWD and CLIMAAX crop calendars: sowing, harvest and stage ends (Table S1) |
| `phenology/dwd_phenology_phase_summary.csv` | Median date, interquartile range and number of observations of every phase |
| `phenology/dwd_phenology_server_files.txt` | The DWD phenology files used |

## `cordex_baseline_2000_2024/` (E3, reference of E4)

| File | Content |
|---|---|
| `2000_2024__historical+rcp85__<GCM>__<RCM>.nc` | E3: yearly potential loss 2000–2024 of each GCM–RCM pair (historical 2000–2005 and RCP8.5 2006–2024), DWD crop calendar, native grid |
| `baseline_member_crop_summary.csv` | Mean, interannual standard deviation, precipitation and ET₀ of each baseline |
| `cordex_baseline_vs_dwd.csv` | Each baseline compared with O: bias of potential loss, precipitation and ET₀ |
| `change_vs_baseline_member.csv`, `change_vs_baseline_ensemble.csv` | E4: future change of each run relative to its own baseline |

## `ensemble/` (E4)

`Germany_ensemble_<rcp>_<period>.nc`: mean, standard deviation and number of members of the period-mean potential loss of the five GCM–RCM pairs on the 0.11° grid.

## `methodological_ablation/` (E2 with CORDEX)

`controlled_member_crop_comparison.csv` and `controlled_ensemble_crop_comparison.csv`: the 45 future runs with their daily weather and with their mean year (same model), per run and for the ensemble.

## `climaax_default_2000_2024/` (steps C and D)

| File | Content |
|---|---|
| `dwd_climatology_reference_climaax_calendar.nc` | C: DWD mean year, CLIMAAX calendar, original CLIMAAX single-year algorithm |
| `dwd_climatology_reference_germany_calendar.nc` | As C, with the DWD calendar (not part of the chain A–D) |
| `climaax_default_2000_2024__<GCM>__<RCM>.nc` | D: CLIMAAX default set-up, mean year of each CORDEX baseline, CLIMAAX calendar, original algorithm |
| `climaax_default_member_crop.csv` | D: national potential loss per GCM–RCM pair and crop |
| `climaax_default_decomposition.csv` | Potential loss of steps A–D and the change contributed by each step (Table 5) |

## `risk/`

| File | Content |
|---|---|
| `risk_prices_used.csv`, `eurostat_prices_available_DE.csv` | Eurostat selling prices, mean 2015–2024, and the items available for Germany |
| `risk_exposure_germany.csv` | Rainfed production (MapSPAM 2020) and its value per crop |
| `risk_present_dwd_annual.csv`, `risk_present_dwd_summary.csv` | Revenue at risk with O, per year and as a mean |
| `risk_future_member.csv`, `risk_future_ensemble.csv`, `risk_future_all_crops_total.csv` | Future revenue at risk: extra loss relative to each model's 2000–2024 baseline, per run and for the ensemble |
| `risk_maps.nc` | Production (t), present revenue at risk and future extra loss (kEUR) per grid cell |
| `revenue_at_risk_by_configuration.csv`, `revenue_at_risk_by_configuration_members.csv`, `annual_revenue_by_config_MEUR.csv` | Revenue at risk of O, E1, E2, E3, C and D (Table 6; `analysis/revenue_comparison.py`) |
| `validation_vs_eurostat_yields.csv`, `validation_vs_eurostat_yields_README.txt`, `eurostat_yield_anomalies_pct.csv`, `eurostat_apro_cpsh1_DE_2000_2025.csv` | Simulated losses compared with detrended Eurostat yields (Table 3; `analysis/yield_comparison.py`) |
| `scale_comparison_vs_eurostat.csv` | O, E1 and E1b compared with detrended Eurostat yields: correlations, SD ratio with bootstrap interval, slope, values of 2018 and Williams' test, for area- and value-weighted national losses (Tables 3 and S3; `analysis/scale_comparison.py`) |
| `mapspam2020_germany_totals_by_technology.csv` | MapSPAM 2020 production and physical area of Germany by technology: all, irrigated and rainfed (`analysis/mapspam_germany_totals.py`) |
| `potato_irrigation_bound.csv` | Potato and total revenue at risk if 56 % of the potato area is rainfed, for two yield assumptions (`analysis/potato_bound.py`) |

## `bias_adjustment/` (E3<sub>BA</sub>, E4<sub>BA</sub>)

Two GCM–RCM pairs, NorESM1-M/RCA4 and CNRM-CM5/RACMO22E, on the 0.11° grid (`analysis/bias_adjusted_cordex.py`).

| File | Content |
|---|---|
| `E3_grid__<GCM>__<RCM>.nc`, `E4_grid__<GCM>__<RCM>.nc` | Yearly potential loss without adjustment: baseline 2000–2024 (E3) and RCP8.5 2081–2100 (E4) |
| `E3_ba__<GCM>__<RCM>.nc`, `E4_ba__<GCM>__<RCM>.nc` | The same after quantile mapping to the gridded DWD data |
| `bias_adjustment_national.csv` | National potential loss, interannual standard deviation, revenue at risk, precipitation and ET₀ per run and crop, with O for comparison |
| `bias_adjustment_change.csv` | Change 2081–2100 relative to the baseline of the same run, without and with adjustment, and the additional revenue loss (Table S6) |

## `shifted_calendar/` (E4<sub>shift</sub>)

RCP8.5, 2081–2100, with the DWD crop calendar 14 days earlier (`analysis/shifted_calendar_2081_2100.py`).

| File | Content |
|---|---|
| `2081_2100__rcp85__<GCM>__<RCM>__calendar_minus14d.nc` | Yearly potential loss with the earlier calendar, native grid of the model |
| `shifted_calendar__<GCM>__<RCM>.csv` | Per crop: baseline loss, loss 2081–2100 with the frozen and with the earlier calendar, the changes, and the additional revenue loss |
| `shifted_calendar_rcp85_2081_2100_members.csv`, `shifted_calendar_rcp85_2081_2100_ensemble.csv`, `shifted_calendar_rcp85_2081_2100_pair_totals.csv` | The five pairs together, the ensemble mean and range, and the totals of each pair (Table S7) |

## `district_validation/` (comparison with district yields)

District yields of Duden et al. (2024), 2000–2021 (`analysis/district_validation.py`, with the inputs in `analysis/district_data/`).

| File | Content |
|---|---|
| `district_losses_O_E1_E1b_2000_2021.csv` | District potential loss of O, E1 and E1b per crop and year |
| `district_validation_per_district.csv` | Pearson and Spearman correlations between the district loss and the detrended district yield, per district, yield series and run |
| `district_validation_summary.csv` | Median and interquartile range of the correlations, share and number of districts with a negative correlation, and pooled correlations (Table S5) |
| `district_validation_run_comparison.csv` | The runs compared district by district: median difference of the correlations, share of districts where the first run has the more negative correlation, and Wilcoxon p |

## Not included

* `cases/` (E4, 45 files) and `methodological_ablation/*_controlled.nc` (E2 with CORDEX, 45 files): gridded results of the single CORDEX runs, 177 MB together. They are archived on Zenodo with this repository.
* `dwd_observed/station_tables/` and `dwd_observed/gridded_forcing/`: caches of the DWD station tables and of the gridded DWD weather (about 0.6 GB and 0.7 GB), rebuilt by section 16 of the hazard notebook.
* `maps/` (quick-look maps of section 12b), `paper_figures/` (made by `make_paper_figures.py`) and `climaax_climatology_reference/` (section 14, not used in the paper).
