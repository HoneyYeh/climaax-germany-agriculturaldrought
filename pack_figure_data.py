# Pack everything needed for the paper maps into ONE small NetCDF file.
# Run once in a notebook cell (same kernel/environment as the hazard notebook):   %run pack_figure_data.py
# The file must sit in the repository folder, next to results_germany/ and data/.
# Or from a terminal in that folder:   python pack_figure_data.py
# Reads saved results only (nothing is recomputed).
from pathlib import Path
import re
import warnings

import numpy as np
import xarray as xr
import geopandas as gpd
from scipy.spatial import cKDTree

try:
    PROJECT_ROOT = Path(__file__).resolve().parent             # folder of this script, wherever it is started from
except NameError:
    PROJECT_ROOT = Path.cwd().resolve()
RESULTS_DIR = PROJECT_ROOT / "results_germany"                 # <- RESULTS_DIR of the German-calendar run
DATA_DIR = PROJECT_ROOT / "data"                               # holds Germany.shp
DWD_VARIANT = "germany_calendar"
MAX_REMAP_KM = 25                                              # same rule as the hazard notebook's ensemble maps
OUT = RESULTS_DIR / "figure_data_germany.nc"


def unit_xyz(lon, lat):
    a, b = np.deg2rad(np.asarray(lon, float)).ravel(), np.deg2rad(np.asarray(lat, float)).ravel()
    return np.column_stack((np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)))


def mean_over_years(path):
    with xr.open_dataset(path, engine="netcdf4") as ds:
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="Mean of empty slice")
            avg = ds["yield_loss_pct"].mean(dim="year", skipna=True).to_numpy()
        return avg, ds["lon"].to_numpy(), ds["lat"].to_numpy(), ds["valid_mask"].to_numpy().astype(bool), dict(ds.attrs)


# DWD grid = common 0.11 deg grid of all maps
dwd_dir = RESULTS_DIR / "dwd_observed"
runs = [p for p in dwd_dir.glob(f"dwd_{DWD_VARIANT}_*.nc") if "climatology" not in p.name and ".partial" not in p.name]
span = lambda p: (lambda m: int(m.group(2)) - int(m.group(1)))(re.search(r"_(\d{4})_(\d{4})\.nc$", p.name))
dwd_file = max(runs, key=span)
clim_file = dwd_file.with_name(dwd_file.stem + "_climatology_repeated.nc")
with xr.open_dataset(dwd_file, engine="netcdf4") as ds:
    crops = [str(c) for c in ds["crop"].values]
    LON, LAT = ds["lon"].to_numpy(), ds["lat"].to_numpy()
    VALID = ds["valid_mask"].to_numpy().astype(bool)
dwd_mean = mean_over_years(dwd_file)[0]
clim_mean = mean_over_years(clim_file)[0] if clim_file.is_file() else np.full(dwd_mean.shape, np.nan)
targets = unit_xyz(LON[VALID], LAT[VALID])


def to_grid(field, lon, lat, valid):
    ok = np.isfinite(field) & valid
    out = np.full(VALID.shape, np.nan, dtype="float32")
    if ok.any():
        dist, idx = cKDTree(unit_xyz(lon[ok], lat[ok])).query(targets)
        km = 6371.0 * 2.0 * np.arcsin(np.minimum(1.0, dist / 2.0))
        out[VALID] = np.where(km <= MAX_REMAP_KM, np.asarray(field[ok], float)[idx], np.nan)
    return out


# CORDEX: every future case and every 2000-2024 baseline, period means on the common grid
future, base, signatures = {}, {}, set()
for p in sorted((RESULTS_DIR / "cases").glob("*.nc")):
    if ".partial" in p.name:
        continue
    avg, lon, lat, valid, a = mean_over_years(p)
    future[(a["rcp"], a["period"], f"{a['gcm']}|{a['rcm']}")] = np.stack([to_grid(avg[k], lon, lat, valid) for k in range(len(crops))])
    signatures.add(a.get("model_signature"))
for p in sorted((RESULTS_DIR / "cordex_baseline_2000_2024").glob("*.nc")):
    if ".partial" in p.name:
        continue
    avg, lon, lat, valid, a = mean_over_years(p)
    base[f"{a['gcm']}|{a['rcm']}"] = np.stack([to_grid(avg[k], lon, lat, valid) for k in range(len(crops))])
    signatures.add(a.get("model_signature"))
if len(signatures) != 1:
    raise ValueError(f"Results from different model set-ups are mixed: {signatures}")

rcps = sorted({k[0] for k in future})
periods = sorted({k[1] for k in future})
models = sorted({k[2] for k in future} | set(base))
fut = np.full((len(rcps), len(periods), len(models), len(crops), *VALID.shape), np.nan, dtype="float32")
for (r, per, m), arr in future.items():
    fut[rcps.index(r), periods.index(per), models.index(m)] = arr
bas = np.full((len(models), len(crops), *VALID.shape), np.nan, dtype="float32")
for m, arr in base.items():
    bas[models.index(m)] = arr

germany = gpd.read_file(DATA_DIR / "Germany.shp").to_crs("EPSG:4326")
outline = (germany.geometry.union_all() if hasattr(germany.geometry, "union_all") else germany.geometry.unary_union)
outline_wkt = outline.simplify(0.005, preserve_topology=True).wkt

ds = xr.Dataset(
    {"dwd_mean_loss_pct": (("crop", "y", "x"), dwd_mean.astype("float32")),
     "dwd_climatology_mean_loss_pct": (("crop", "y", "x"), clim_mean.astype("float32")),
     "future_mean_loss_pct": (("rcp", "period", "model", "crop", "y", "x"), fut),
     "baseline_2000_2024_mean_loss_pct": (("model", "crop", "y", "x"), bas),
     "valid_mask": (("y", "x"), VALID.astype("uint8")),
     "germany_outline_wkt": ((), outline_wkt)},
    coords={"rcp": rcps, "period": periods, "model": models, "crop": crops,
            "lat": (("y", "x"), LAT), "lon": (("y", "x"), LON)},
    attrs={"dwd_run": dwd_file.name, "model_signature": next(iter(signatures)),
           "remapping": f"nearest valid native cell within {MAX_REMAP_KM} km (as hazard section 12)",
           "content": "period-mean potential rainfed yield loss (%) per crop on the common 0.11 deg grid"})
enc = {v: {"zlib": True, "complevel": 4} for v in ds.data_vars if v != "germany_outline_wkt"}
ds.to_netcdf(OUT, engine="netcdf4", encoding=enc)
print(f"Written {OUT}  ({OUT.stat().st_size / 1e6:.1f} MB) | {len(future)} future cases, {len(base)} baselines")