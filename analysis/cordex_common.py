"""Shared helpers for the CORDEX tests (shifted calendars, bias adjustment).

All model code comes unchanged from the hazard notebook (loaded with nbdefs.py): the climate readers
(matching_nc, open_climate_datasets, uniform_365, climate_for_year, baseline_part_files, _subset_to_bbox,
open_baseline_datasets), raster_to_grid, crop_profiles, fao56_et0 and run_annual_case.
"""
import json, re, sys, warnings
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr
from scipy.interpolate import interp1d
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from nbdefs import load_model, load_function

CROPS = ["wheat", "maize", "rapeseed", "barley", "potato", "sugar_beet", "sunflower", "soybean"]
VARIABLES = {"10m_wind_speed": "sfcWind", "2m_relative_humidity": "hurs",
             "maximum_2m_temperature_in_the_last_24_hours": "tasmax", "mean_precipitation_flux": "pr",
             "minimum_2m_temperature_in_the_last_24_hours": "tasmin", "surface_solar_radiation_downwards": "rsds"}
MODELS = {  # (cds gcm, cds rcm, gcm id, rcm id), as in the notebook
    "NorESM1-M_REMO2015": ("ncc_noresm1_m", "gerics_remo2015", "NCC-NorESM1-M", "GERICS-REMO2015"),
    "MPI-ESM-LR_RCA4": ("mpi_m_mpi_esm_lr", "smhi_rca4", "MPI-M-MPI-ESM-LR", "SMHI-RCA4"),
    "CNRM-CM5_RACMO22E": ("cnrm_cerfacs_cm5", "knmi_racmo22e", "CNRM-CERFACS-CNRM-CM5", "KNMI-RACMO22E"),
    "CNRM-CM5_ALADIN63": ("cnrm_cerfacs_cm5", "cnrm_aladin63", "CNRM-CERFACS-CNRM-CM5", "CNRM-ALADIN63"),
    "NorESM1-M_RCA4": ("ncc_noresm1_m", "smhi_rca4", "NCC-NorESM1-M", "SMHI-RCA4"),
}
WINTER_CROPS = ("wheat", "barley", "rapeseed")


def notebook_namespace(notebook, data_dir, crop_table_path, run_config):
    """Namespace holding the notebook's own functions and the globals they use.
    run_config: results_germany/run_config.json of the hazard run (gives the bbox)."""
    import rasterio
    from rasterio.warp import transform as transform_coords
    NB = Path(notebook)
    ns = load_model(NB, crop_table_path)
    bbox = json.load(open(run_config))["bbox"]
    ns.update({"xr": xr, "re": re, "warnings": warnings, "interp1d": interp1d, "rasterio": rasterio,
               "transform_coords": transform_coords, "DATA_DIR": Path(data_dir), "VARIABLES": VARIABLES,
               "bbox": bbox, "CORDEX_BASELINE_PERIOD": (2000, 2024),
               "_NC_DATES": re.compile(r"day_(\d{8})-(\d{8})\.nc$", flags=re.IGNORECASE),
               "BASELINE_PARTS": [("historical", "historical", (2000, 2005)), ("rcp_8_5", "rcp85", (2006, 2024))]})
    for name in ("matching_nc", "open_climate_datasets", "uniform_365", "climate_for_year", "raster_to_grid",
                 "baseline_part_files", "_subset_to_bbox", "open_baseline_datasets"):
        load_function(NB, name, ns)
    return ns


def shifted_table(table, days=14, zones=(4,)):
    """Winter crops: harvest `days` earlier, sowing unchanged. Summer crops: sowing and harvest `days` earlier.
    Only the rows of the thermal zones in `zones` are changed (all valid German cells are in zone 4)."""
    t = table.copy()
    crops = t.index.get_level_values("Crop")
    zone_ok = t.index.get_level_values("Clim").isin(list(zones))
    win = crops.isin(WINTER_CROPS) & zone_ok
    summ = crops.isin([c for c in CROPS if c not in WINTER_CROPS]) & zone_ok
    t.loc[win, "Season End"] = t.loc[win, "Season End"] - days
    t.loc[summ, "Season start"] = t.loc[summ, "Season start"] - days
    t.loc[summ, "Season End"] = t.loc[summ, "Season End"] - days
    changed = win | summ
    assert (t.loc[changed, ["Season start", "Season End"]] >= 1).all().all()
    return t


def national_native(loss, valid):
    """Paper convention for native CORDEX grids: unweighted mean over valid cells per year,
    then the mean over the valid harvest years. loss (year, crop, y, x)."""
    out = {}
    for j, c in enumerate(CROPS):
        per_year = [np.mean(loss[k, j][valid]) for k in range(loss.shape[0]) if np.isfinite(loss[k, j][valid]).all()]
        out[c] = (np.mean(per_year), len(per_year))
    return out


EARTH_R = 6371.0
CHORD_25KM = 2 * np.sin(25.0 / EARTH_R / 2)


def xyz(lat, lon):
    la, lo = np.deg2rad(lat), np.deg2rad(lon)
    return np.stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)], axis=-1)


def remap_to_target(native_field, nat_lat, nat_lon, nat_valid, tgt_lat, tgt_lon, max_chord=CHORD_25KM):
    """native_field (..., ny, nx) -> target grid: nearest valid native cell (great-circle) within 25 km,
    the rule of the risk notebook."""
    ok = nat_valid.ravel().astype(bool)
    tree = cKDTree(xyz(nat_lat.ravel()[ok], nat_lon.ravel()[ok]))
    d, i = tree.query(xyz(tgt_lat.ravel(), tgt_lon.ravel()), k=1, distance_upper_bound=max_chord)
    hit = np.isfinite(d)
    lead = native_field.shape[:-2]
    flat = native_field.reshape(*lead, -1)[..., ok]
    res = np.full((*lead, tgt_lat.size), np.nan)
    res[..., hit] = flat[..., i[hit]]
    return res.reshape(*lead, *tgt_lat.shape)


def exposure_value(results_dir):
    rm = xr.open_dataset(Path(results_dir) / "risk" / "risk_maps.nc")
    prices = pd.read_csv(Path(results_dir) / "risk" / "risk_prices_used.csv").set_index("crop")["price_eur_per_t"]
    V = np.nan_to_num(rm["production_t"].values.astype("float64")) * prices.loc[CROPS].values[:, None, None]
    return V, rm["lat"].values, rm["lon"].values
