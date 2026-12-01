# What would the UNMODIFIED CLIMAAX approach give for 2000-2024, and how does each of its three
# choices move the result away from the observation-based estimate?
#
#   A  observed DWD weather, German (DWD phenology) calendar, year-by-year model   (existing result)
#   B  as A, but CLIMAAX crop calendar                                            (existing result)
#   C  as B, but the averaged 365-day climatology and the original CLIMAAX
#      single-year algorithm (soil reset on 1 Jan)                                (computed here, DWD)
#   D  as C, but raw EURO-CORDEX instead of DWD = CLIMAAX default                 (computed here, 5 models)
#
# Stand-alone: it does NOT need a running notebook kernel and re-runs nothing that is already done.
# It only copies the function definitions from the hazard notebook FILE (so the physics is identical),
# reads the CORDEX 2000-2024 input files and the cached gridded DWD weather, and writes new results.
#
# Run (from the repository folder, in the climaax_droughts environment):
#   python climaax_default_2000_2024.py
# or in a notebook cell:   import sys; !"{sys.executable}" climaax_default_2000_2024.py
import os
import sys
_lib_bin = os.path.join(sys.prefix, "Library", "bin")          # same Windows DLL fix as make_paper_figures.py
if os.name == "nt" and os.path.isdir(_lib_bin):
    os.environ["PATH"] = _lib_bin + os.pathsep + os.environ.get("PATH", "")
    os.add_dll_directory(_lib_bin)
    _gdal = os.path.join(sys.prefix, "Library", "share", "gdal")
    if os.path.isdir(_gdal):
        os.environ.setdefault("GDAL_DATA", _gdal)

import ast
import hashlib
import json
from contextlib import ExitStack
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

# ------------------------------------------------------------------ settings
PROJECT_ROOT = Path(__file__).resolve().parent
NOTEBOOK = None                       # None = newest Germany_CLIMAAX_Agricultural_Drought_Hazard*.ipynb here
ORIGINAL_CROP_TABLE = PROJECT_ROOT / "crop_table.csv"         # unmodified CLIMAAX crop table
# -------------------------------------------------------------------------

os.chdir(PROJECT_ROOT)
if NOTEBOOK is None:
    candidates = sorted(PROJECT_ROOT.glob("Germany_CLIMAAX_Agricultural_Drought_Hazard*.ipynb"),
                        key=lambda p: p.stat().st_mtime)
    if not candidates:
        raise FileNotFoundError("Hazard notebook not found next to this script; set NOTEBOOK")
    NOTEBOOK = candidates[-1]
print("Definitions taken from:", NOTEBOOK.name)
cells = ["".join(c["source"]) for c in json.load(open(NOTEBOOK, encoding="utf-8"))["cells"] if c["cell_type"] == "code"]


def cell_with(marker):
    hits = [c for c in cells if marker in c]
    if len(hits) != 1:
        raise RuntimeError(f"Expected one notebook cell containing {marker!r}, found {len(hits)}")
    return hits[0]


def keep_only(source, kinds):
    """Top-level statements of the given AST kinds (e.g. only function definitions)."""
    tree = ast.parse(source)
    tree.body = [n for n in tree.body if isinstance(n, kinds)]
    return compile(tree, "<notebook>", "exec")


ns = {"__name__": "notebook_definitions"}
config = cell_with("MODELS = [").replace("import matplotlib.pyplot as plt", "")
exec(compile(config, "<config>", "exec"), ns)                       # paths, models, variables, constants
exec(compile(cell_with('SHAPE_PATH = DATA_DIR / "Germany.shp"'), "<geometry>", "exec"), ns)
exec(compile(cell_with("AWC_TIF = DATA_DIR"), "<static>", "exec"), ns)  # files exist -> nothing downloaded
DEFS = (ast.FunctionDef, ast.Import, ast.ImportFrom)
for marker in ("def open_climate_datasets", "def raster_to_grid", "def fao56_et0", "def run_climaax_365_reference"):
    exec(keep_only(cell_with(marker), DEFS), ns)
exec(keep_only(cell_with("# 17a."), DEFS + (ast.Assign,)), ns)       # baseline period, file finder (no downloads)
exec(keep_only(cell_with("# 17b."), DEFS), ns)                       # open_baseline_datasets, baseline_target

RESULTS_DIR = ns["RESULTS_DIR"]
OUT = RESULTS_DIR / "climaax_default_2000_2024"
OUT.mkdir(parents=True, exist_ok=True)
CROPS = ns["CROPS"]
PERIOD = ns["CORDEX_BASELINE_PERIOD"]
read_table = lambda p: pd.read_csv(p, index_col=["Crop", "Clim"]).sort_index()
tables = {"climaax": ORIGINAL_CROP_TABLE, "germany": ns["CROP_TABLE_PATH"]}
sha = {k: hashlib.sha256(Path(p).read_bytes()).hexdigest() for k, p in tables.items()}
if sha["climaax"] == sha["germany"]:
    raise ValueError("crop_table.csv and the German crop table are identical; check ORIGINAL_CROP_TABLE")


def run_reference(climate, static, which):
    ns["crop_table"] = read_table(tables[which])          # used by get_static_grid / run_climaax_365_reference
    return ns["run_climaax_365_reference"](climate, static)


def save(path, loss, static, attrs):
    ds = xr.Dataset({"yield_loss_pct": (("crop", "y", "x"), loss),
                     "valid_mask": (("y", "x"), static["valid"].astype("uint8"))},
                    coords={"crop": CROPS, "lat": (("y", "x"), static["lat"]), "lon": (("y", "x"), static["lon"])},
                    attrs=attrs)
    ds.to_netcdf(path.with_suffix(".partial.nc"), engine="netcdf4")
    path.with_suffix(".partial.nc").replace(path)


def reusable(path, signature):
    if not path.is_file():
        return False
    with xr.open_dataset(path, engine="netcdf4") as ds:
        return ds.attrs.get("signature") == signature


def national_means(path, weighted):
    with xr.open_dataset(path, engine="netcdf4") as ds:
        loss, valid, lat = ds["yield_loss_pct"].values, ds["valid_mask"].values.astype(bool), ds["lat"].values
    w = np.where(valid, np.cos(np.deg2rad(lat)) if weighted else 1.0, 0.0)
    return {c: float(np.nansum(loss[k] * w) / np.sum(w * np.isfinite(loss[k]))) for k, c in enumerate(CROPS)}


# ------------------------------------------------ C: DWD climatology, original CLIMAAX algorithm
ns["crop_table"] = read_table(tables["climaax"])
forcing_dirs = [d for d in (RESULTS_DIR / "dwd_observed" / "gridded_forcing").glob("*")
                if len(list(d.glob("forcing_*.npz"))) >= PERIOD[1] - PERIOD[0] + 1]
if not forcing_dirs:
    raise FileNotFoundError("No complete gridded DWD forcing cache (hazard section 16c)")
forcing_dir = max(forcing_dirs, key=lambda d: max(f.stat().st_mtime for f in d.glob("*.npz")))
print("DWD gridded weather:", forcing_dir.name)
w, s, e, n = ns["bbox"]
LON, LAT = np.meshgrid(np.arange(w, e + 0.01, 0.11), np.arange(s, n + 0.01, 0.11))   # grid of hazard section 16c
dwd_static = ns["get_static_grid"](xr.Dataset(coords={"lon": (("y", "x"), LON), "lat": (("y", "x"), LAT)}))
dwd_results = {}
for which in ("climaax", "germany"):
    target = OUT / f"dwd_climatology_reference_{which}_calendar.nc"
    sig = hashlib.sha256(f"{forcing_dir.name}|{sha[which]}|{PERIOD}".encode()).hexdigest()
    if not reusable(target, sig):
        keys = ("tmax", "tmin", "precip", "wind2", "rh", "rad")
        sums = None
        for year in range(PERIOD[0], PERIOD[1] + 1):
            with np.load(forcing_dir / f"forcing_{year}.npz") as z:
                sums = {k: z[k].astype("float64") for k in keys} if sums is None else {k: sums[k] + z[k] for k in keys}
        climate = {k: (v / (PERIOD[1] - PERIOD[0] + 1)).astype("float32") for k, v in sums.items()}
        print(f"DWD climatology, {which} calendar, original CLIMAAX algorithm ...", flush=True)
        save(target, run_reference(climate, dwd_static, which), dwd_static,
             {"signature": sig, "weather": f"DWD mean 365-day climatology {PERIOD[0]}-{PERIOD[1]}",
              "crop_table": Path(tables[which]).name, "algorithm": "original CLIMAAX single synthetic year"})
    dwd_results[which] = national_means(target, weighted=True)

# ------------------------------------------------ D: CORDEX climatology = CLIMAAX default, 5 models
member_rows = []
for model in ns["MODELS"]:
    _, _, gm, rm = model
    target = OUT / f"climaax_default_{PERIOD[0]}_{PERIOD[1]}__{gm}__{rm}.nc"
    sig = hashlib.sha256(f"cordex|{gm}|{rm}|{sha['climaax']}|{PERIOD}".encode()).hexdigest()
    if not reusable(target, sig):
        print(f"CLIMAAX default: {gm} | {rm} (reads {PERIOD[0]}-{PERIOD[1]} daily data; takes a while) ...", flush=True)
        ns["crop_table"] = read_table(tables["climaax"])
        with ExitStack() as stack:
            datasets = ns["open_baseline_datasets"](model, stack)
            static = ns["get_static_grid"](datasets["tasmax"])
            climate = ns["climate_365_mean"](datasets, static, PERIOD)
        save(target, run_reference(climate, static, "climaax"), static,
             {"signature": sig, "gcm": gm, "rcm": rm, "crop_table": ORIGINAL_CROP_TABLE.name,
              "weather": f"raw EURO-CORDEX mean 365-day climatology {PERIOD[0]}-{PERIOD[1]} (historical + RCP8.5)",
              "algorithm": "original CLIMAAX single synthetic year"})
    else:
        print(f"reuse {target.name}")
    for crop, v in national_means(target, weighted=False).items():   # native CORDEX grids: unweighted, as elsewhere
        member_rows.append({"gcm": gm, "rcm": rm, "crop": crop, "climaax_default_loss_pct": v})
members = pd.DataFrame(member_rows)
members.to_csv(OUT / "climaax_default_member_crop.csv", index=False)

# ------------------------------------------------ A, B from the existing DWD results; decomposition table
dwd = pd.read_csv(RESULTS_DIR / "dwd_observed" / "dwd_period_crop_summary.csv")
A = dwd[dwd.variant == "germany_calendar"].set_index("crop")["period_mean_loss_pct"]
B = dwd[dwd.variant == "climaax_original"].set_index("crop")["period_mean_loss_pct"]
D = members.groupby("crop")["climaax_default_loss_pct"].agg(["mean", "min", "max"])
table = pd.DataFrame({
    "A_obs_german_calendar_daily": A,
    "B_obs_climaax_calendar_daily": B,
    "C_obs_climaax_calendar_averaged": pd.Series(dwd_results["climaax"]),
    "D_cordex_climaax_default_mean": D["mean"], "D_min": D["min"], "D_max": D["max"],
    "obs_german_calendar_averaged": pd.Series(dwd_results["germany"]),
}).loc[CROPS]
table.loc["mean_8_crops"] = table.mean()
table["calendar_effect_pp"] = table.B_obs_climaax_calendar_daily - table.A_obs_german_calendar_daily
table["averaging_effect_pp"] = table.C_obs_climaax_calendar_averaged - table.B_obs_climaax_calendar_daily
table["climate_model_effect_pp"] = table.D_cordex_climaax_default_mean - table.C_obs_climaax_calendar_averaged
table["total_default_minus_obs_pp"] = table.D_cordex_climaax_default_mean - table.A_obs_german_calendar_daily
table.round(2).to_csv(OUT / "climaax_default_decomposition.csv")
pd.set_option("display.width", 200)
print(table.round(1).to_string())
print("Saved:", OUT / "climaax_default_decomposition.csv")
