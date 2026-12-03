# Input data

The input data are not part of this repository: they are large, and their providers distribute them. The notebooks store and look for them in this folder (`DATA_DIR = data/` in both notebooks).

## Downloaded by the notebooks

| In `data/` | Data set | Downloaded by |
|---|---|---|
| CORDEX NetCDF files, one per variable and run | CORDEX regional climate model data on single levels, EUR-11, daily, r1i1p1, Copernicus Climate Data Store (https://doi.org/10.24381/cds.bc91edc3) | Hazard notebook, sections 3 (2025–2100) and 17 (2000–2024). Needs a CDS account, the token in `~/.cdsapirc` and the accepted CORDEX licence. |
| `sol_available.water.capacity_usda.mm_m_250m_0..200cm_1950..2017_v0.1.tif` | Soil available water capacity, 0–200 cm, 250 m (Hengl and Gupta, 2019; https://doi.org/10.5281/zenodo.2629149) | Hazard notebook, section 4 |
| `mn30_grd/` | GMTED2010 elevation, 30 arc-seconds, mean (USGS) | Hazard notebook, section 4 |
| `therm_clim/` | FAO thermal climate zones (`Map4_1.zip`) | Hazard notebook, section 4 |
| `Germany.shp` | Eurostat GISCO NUTS 2021, level 0, 1:10 million, EPSG:4326 | Hazard notebook, section 2 |
| `spam2020V2r2_global_production/` | MapSPAM 2020, version 2.0 release 2, production GeoTIFFs (IFPRI; https://doi.org/10.7910/DVN/SWPENT) | Risk notebook, section 5, after an email address and an institution are entered in cell 1 (Dataverse guestbook). Otherwise download `spam2020V2r2_global_production.geotiff.zip` by hand and put it in `data/`. |

Eurostat prices (`apri_ap_crpouta`) are read online with the `eurostat` package (risk notebook, section 6). The yield comparison uses the Eurostat data saved in `analysis/eurostat_apro_cpsh1_DE.json`.

## Prepared by hand: DWD daily station data

Put six Excel files in `data/dwd/` (`DWD_DIR` in cell 16a of the hazard notebook). They were built from the daily station files of the DWD Climate Data Center: `kl`, `more_precip` and `solar` (https://opendata.dwd.de/climate_environment/CDC/observations_germany/climate/daily/).

| Variable | File name pattern | Unit |
|---|---|---|
| Precipitation | `DWD_PCP_wide_all_stations_2000_2024*.xlsx` | mm day⁻¹ |
| Maximum temperature | `DWD_TMAX_wide_all_stations_2000_2024*.xlsx` | °C |
| Minimum temperature | `DWD_TMIN_wide_all_stations_2000_2024*.xlsx` | °C |
| Relative humidity, daily mean | `DWD_HUMIDITY_wide_all_stations_2000_2024*.xlsx` | % |
| Wind speed, daily mean | `DWD_WIND_wide_all_stations_2000_2024*.xlsx` | m s⁻¹ |
| Global radiation | `DWD_SOLAR_wide_all_stations_2000_2024*.xlsx` | MJ m⁻² day⁻¹ |

Format, as read by section 16b:

* exactly one file per pattern; the first sheet is read;
* one row per day, 1 January 2000 to 31 December 2024;
* a column `date` (otherwise the first column is taken as the date);
* one column per station; the column name ends with the DWD station ID (for example `44` or `station_00044`);
* missing values are empty cells; values of −999 or less are also treated as missing.

Section 16b takes the station coordinates and heights from every one of these sources that exists: a file `data/dwd/dwd_station_metadata.csv` with the columns `station_id`, `lat`, `lon` and `elevation_m`; the station list of the published run, `results_germany/dwd_observed/dwd_station_metadata_downloaded.csv` (included here); and DWD station description files (`*Beschreibung_Stationen*.txt`) inside `data/dwd/`. Only if none exists, it downloads the DWD station description files.

## DWD phenology (only to rebuild the crop calendar)

Section 18 of the hazard notebook builds `crop_table_germany.csv` from the DWD phenological observations of crops (annual reporters, historical and recent). It runs only if `REBUILD_CROP_CALENDAR = True`; it then downloads the files into `data/dwd/phenology/`. The crop calendar used in the paper is `crop_table_germany.csv`; the DWD files it was built from are listed in `results_germany/dwd_observed/phenology/dwd_phenology_server_files.txt`.

## District yields and NUTS-3 regions (comparison with district yields)

`analysis/build_district_inputs.py` makes the files in `analysis/district_data/` from two files in `data/district/`:

| In `data/district/` | Data set |
|---|---|
| `Final_data.csv` (18.9 MB) | Duden, C., Nacke, C. and Offermann, F.: Crop yields and area in Germany from 1979 to 2021 at a harmonized district-level, OpenAgrar, https://doi.org/10.3220/DATA20231117103252-0, 2023 (CC BY 4.0). OpenAgrar also has a later record with data up to 2024; the paper uses the record above. |
| `NUTS_RG_03M_2021_4326_LEVL_3.geojson` (7.1 MB) | Eurostat GISCO: NUTS 2021, level 3, 1:3 million, EPSG:4326, https://gisco-services.ec.europa.eu/distribution/v2/nuts/geojson/NUTS_RG_03M_2021_4326_LEVL_3.geojson (downloaded on 3 December 2026) |

The files in `analysis/district_data/` are included in this repository, so `analysis/district_validation.py` also runs without these two files.

## MapSPAM CSV archives (potato bound)

`analysis/mapspam_germany_totals.py` reads `spam2020V2r2_global_production.csv.zip` and `spam2020V2r2_global_physical_area.csv.zip` from the MapSPAM 2020 record on Harvard Dataverse (https://doi.org/10.7910/DVN/SWPENT). Put them in `data/mapspam_csv/`. The script reads them without unpacking.
