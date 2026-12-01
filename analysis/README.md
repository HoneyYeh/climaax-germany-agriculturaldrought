# Additional analyses

Scripts for the revenue comparison, the yield comparison and the soil test of the paper. The first two read saved results only. The soil test reruns the water balance of run O with a changed soil water capacity, using the model functions of the hazard notebook unchanged (`nbdefs.py`).

| Script | Paper | Output |
|---|---|---|
| `revenue_comparison.py` | Table 5 | `results_germany/risk/revenue_at_risk_by_configuration.csv`, `revenue_at_risk_by_configuration_members.csv`, `annual_revenue_by_config_MEUR.csv` |
| `yield_comparison.py` | Table 3 | `results_germany/risk/validation_vs_eurostat_yields.csv` (with a short `_README.txt`), `eurostat_yield_anomalies_pct.csv` |
| `soil_awc_test.py` | Table 3, run S | `results_germany/dwd_observed/soil_awc_sensitivity.csv` |

Run from the repository folder, in the `climaax_droughts` environment:

```bash
python analysis/revenue_comparison.py results_germany results_germany/risk
python analysis/yield_comparison.py results_germany results_germany/risk analysis/eurostat_apro_cpsh1_DE.json results_germany/risk/annual_revenue_by_config_MEUR.csv
python analysis/soil_awc_test.py . results_germany/dwd_observed --data-dir data
```

## Revenue comparison

Eq. (4) of the paper is applied cell by cell to O, E1, E2, E3, C and D. The value of production is the MapSPAM rainfed production (`risk/risk_maps.nc`) times the price in `risk/risk_prices_used.csv`. CORDEX fields are remapped to the 0.11° grid with the rule of the hazard notebook (nearest valid native cell within 25 km). The script prints two checks: O reproduces `risk/risk_present_dwd_summary.csv`, and E3 reproduces the baseline losses in `risk/risk_future_member.csv`.

## Yield comparison

Pearson and Spearman correlations between the simulated national potential loss of O and E1 and the detrended yield anomalies of Eurostat (`apro_cpsh1`, Germany), and Williams' t test for the difference between the two correlations. The Eurostat data are read from `eurostat_apro_cpsh1_DE.json`, downloaded on 1 December 2026; the same numbers are in `results_germany/risk/eurostat_apro_cpsh1_DE_2000_2025.csv`.

## Soil test

`run_annual_case` of the hazard notebook with the soil available water capacity × 0.8, × 1.0 and × 1.2, DWD weather 2000–2024 and `crop_table_germany.csv`. Inputs:

* soil water capacity and thermal zones from `results_germany/dwd_observed/dwd_germany_calendar_2000_2024.nc`;
* cell elevation from the GMTED2010 raster `data/mn30_grd/w001001.adf`, read with the notebook's `raster_to_grid`. If the raster is missing, the script uses `dwd_elev_recovered.npy`: elevations recovered from the saved annual ET₀ of run O by `invert_elevation.py`;
* the gridded DWD weather `results_germany/dwd_observed/gridded_forcing/039a0d09d363/`, written by section 16c of the hazard notebook and not included here (about 0.7 GB). The folder name is a hash of the DWD input file names and sizes and of the settings; with other input files it changes, and `FDIR` in the script must be set to the new name.

The script stops unless the run with × 1.0 reproduces the saved run O (same missing values, difference below 0.001 percentage points). Add `--quick` to test the set-up first (× 1.0 for 2000–2001 only, no output files).
