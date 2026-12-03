"""Calendar decomposition (run E1b) and one-at-a-time +-20 % parameter tests (run S), 2000-2024, DWD weather.

Runs, all with the hazard notebook's own crop_profiles and run_annual_case (loaded unchanged by nbdefs.py),
the gridded DWD weather of section 16c and the O grid (AWC, thermal zones, cell mask from the saved O run;
cell elevation from GMTED2010, read with the notebook's raster_to_grid):

  O     DWD sowing/harvest dates + DWD stage fractions      (crop_table_germany.csv)
  E1b   DWD sowing/harvest dates + CLIMAAX stage fractions  (lgp_f1..lgp_f4 taken from crop_table.csv)
  E1    CLIMAAX dates + CLIMAAX stage fractions             (crop_table.csv)
  S     O with AWC, Ky or RD2 (maximum rooting depth) x 0.8 and x 1.2, one at a time; RD1 is kept at 0.2 m

O and E1 must reproduce the saved runs (dwd_germany_calendar_2000_2024.nc, dwd_climaax_original_2000_2024.nc);
the script stops otherwise.

Usage (from the repository folder):
  python analysis/calendar_parameter_tests.py . results_germany/dwd_observed --data-dir data
"""
import argparse, contextlib, io, sys
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from nbdefs import load_model, load_function

ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
ap.add_argument("project", type=Path, help="repository folder (results_germany/, hazard notebook, crop tables)")
ap.add_argument("out", type=Path, help="output folder")
ap.add_argument("--data-dir", type=Path, default=None, help="folder with mn30_grd/ (GMTED2010); default <project>/data")
ap.add_argument("--notebook", default="Germany_CLIMAAX_Agricultural_Drought_Hazard.ipynb")
ap.add_argument("--forcing", default="039a0d09d363", help="name of the DWD forcing cache folder (section 16c)")
args = ap.parse_args()

P, OUT = args.project, args.out
RG = P / "results_germany"
NB = P / args.notebook
TOL_PP = 1e-3
YEARS = (2000, 2024)

ns = load_model(NB, P / "crop_table_germany.csv")
CROPS = ns["CROPS"]
T_DWD = pd.read_csv(P / "crop_table_germany.csv", index_col=["Crop", "Clim"]).sort_index()
T_CLX = pd.read_csv(P / "crop_table.csv", index_col=["Crop", "Clim"]).sort_index()
FR = ["lgp_f1", "lgp_f2", "lgp_f3", "lgp_f4"]
T_E1B = T_DWD.copy()
T_E1B.loc[:, FR] = T_CLX.loc[T_E1B.index, FR].values

ref = xr.open_dataset(RG / "dwd_observed" / "dwd_germany_calendar_2000_2024.nc")
ref_e1 = xr.open_dataset(RG / "dwd_observed" / "dwd_climaax_original_2000_2024.nc")
valid = ref["valid_mask"].values.astype(bool)
lon, lat = ref["lon"].values, ref["lat"].values

import rasterio
from rasterio.warp import transform as transform_coords
raster_to_grid = load_function(NB, "raster_to_grid", {"np": np, "rasterio": rasterio, "transform_coords": transform_coords})
ELEV = (args.data_dir or P / "data") / "mn30_grd" / "w001001.adf"
elev = raster_to_grid(ELEV, lon, lat).astype("float32")
assert np.isfinite(elev[valid]).all()
static = {"lon": lon, "lat": lat, "valid": valid, "awc": ref["AWC_mm_per_m"].values.astype("float32"),
          "elev": elev, "zone": ref["thermal_zone"].values.astype(int)}
FDIR = RG / "dwd_observed" / "gridded_forcing" / args.forcing


def dwd_forcing(year):
    with np.load(FDIR / f"forcing_{year}.npz") as z:
        return {k: z[k] for k in ("tmax", "tmin", "precip", "wind2", "rh", "rad")}


def run(table, awc_factor=1.0):
    ns["crop_table"] = table
    st = dict(static)
    st["awc"] = (static["awc"] * np.float32(awc_factor)).astype("float32")
    with contextlib.redirect_stdout(io.StringIO()):
        return ns["run_annual_case"](None, st, ns["crop_profiles"](st), YEARS, forcing_by_year=dwd_forcing)


def check(name, loss, saved_ds):
    saved = saved_ds["yield_loss_pct"].values
    same_nan = bool((np.isfinite(saved) == np.isfinite(loss)).all())
    both = np.isfinite(saved) & np.isfinite(loss)
    dmax = float(np.max(np.abs(saved[both] - loss[both])))
    print(f"{name} vs saved run: same missing values {same_nan}, max |diff| {dmax:.1e} pp")
    if not same_nan or dmax > TOL_PP:
        sys.exit(f"{name} does not reproduce the saved run")


w = np.where(valid, np.cos(np.deg2rad(lat)), 0.0)
rm = xr.open_dataset(RG / "risk" / "risk_maps.nc")
prices = pd.read_csv(RG / "risk" / "risk_prices_used.csv").set_index("crop")["price_eur_per_t"]
V = np.nan_to_num(rm["production_t"].values.astype("float64")) * prices.loc[CROPS].values[:, None, None]


def summarise(loss):
    """National area-weighted mean loss (%) and revenue at risk (MEUR/yr), means over complete years."""
    nat, rev = {}, {}
    for j, c in enumerate(CROPS):
        ok_years = [k for k in range(loss.shape[0]) if np.isfinite(loss[k, j][valid]).all()]
        nat[c] = np.mean([np.sum(w[valid] * loss[k, j][valid]) / np.sum(w[valid]) for k in ok_years])
        rev[c] = np.mean([np.nansum(V[j] * loss[k, j] / 100) / 1e6 for k in ok_years])
    return pd.Series(nat), pd.Series(rev)


def stage_days(table):
    rows = {}
    for c in CROPS:
        r = table.loc[(c, 4)]
        s, h = int(r["Season start"]), int(r["Season End"])
        lgp = ((h - s) % 365) + 1
        L = [int(round(lgp * r[f])) for f in FR[:3]]
        rows[c] = {"sowing_doy": s, "harvest_doy": ((h - 1) % 365) + 1, "season_days": lgp,
                   "initial_days": L[0], "development_days": L[1], "mid_days": L[2], "late_days": lgp - sum(L)}
    return pd.DataFrame(rows).T


OUT.mkdir(parents=True, exist_ok=True)
res = {}
years, lossO, et0O, pcpO = run(T_DWD); check("O", lossO, ref); res["O"] = summarise(lossO)
_, lossE1, _, _ = run(T_CLX); check("E1", lossE1, ref_e1); res["E1"] = summarise(lossE1)
_, lossE1b, _, _ = run(T_E1B); res["E1b"] = summarise(lossE1b)

pub = pd.read_csv(RG / "dwd_observed" / "dwd_period_crop_summary.csv")
for v, k in (("germany_calendar", "O"), ("climaax_original", "E1")):
    p = pub[pub.variant == v].set_index("crop")["period_mean_loss_pct"].loc[CROPS]
    print(f"{k} national means reproduce dwd_period_crop_summary.csv:", np.allclose(res[k][0].loc[CROPS].values, p.values, atol=1e-4))

# E1b gridded result, same layout as the saved DWD runs (used by the district comparison)
e1b = ref.copy(deep=True)
e1b["yield_loss_pct"] = (("year", "crop", "y", "x"), lossE1b, ref["yield_loss_pct"].attrs)
e1b.attrs.pop("run_signature", None)
e1b.attrs.update({"variant": "germany_dates_climaax_stage_fractions",
                  "crop_table_variant": "germany_dates_climaax_stage_fractions",
                  "crop_table": "crop_table_germany.csv with lgp_f1-lgp_f4 from crop_table.csv",
                  "created_utc": __import__("datetime").datetime.now(__import__("datetime").timezone.utc).isoformat()})
e1b.to_netcdf(OUT / "dwd_germany_dates_climaax_fractions_2000_2024.nc",
              encoding={"yield_loss_pct": {"zlib": True, "complevel": 3}})

dec = pd.DataFrame({"loss_pct_O": res["O"][0], "loss_pct_E1b": res["E1b"][0], "loss_pct_E1": res["E1"][0]}).loc[CROPS]
dec.loc["mean_8_crops"] = dec.mean()
dec["O_minus_E1_pp"] = dec.loss_pct_O - dec.loss_pct_E1
dec["dates_part_pp_E1b_minus_E1"] = dec.loss_pct_E1b - dec.loss_pct_E1
dec["fractions_part_pp_O_minus_E1b"] = dec.loss_pct_O - dec.loss_pct_E1b
rv = pd.DataFrame({"revenue_MEUR_O": res["O"][1], "revenue_MEUR_E1b": res["E1b"][1], "revenue_MEUR_E1": res["E1"][1]}).loc[CROPS]
rv.loc["mean_8_crops"] = rv.sum()                       # this row holds the 8-crop TOTAL for revenue
dec = dec.join(rv)
dec.index.name = "crop"
st = pd.concat({k: stage_days(t) for k, t in (("O", T_DWD), ("E1b", T_E1B), ("E1", T_CLX))}, axis=1)
st.columns = [f"{a}_{b}" for a, b in st.columns]
dec = dec.join(st)
dec.round(4).to_csv(OUT / "calendar_decomposition_O_E1b_E1.csv")

# one-at-a-time +-20 % tests
sens = {"base": res["O"]}
for f in (0.8, 1.2):
    _, l, _, _ = run(T_DWD, awc_factor=f); sens[f"AWC_x{f}"] = summarise(l)
    t = T_DWD.copy(); t["Ky"] = t["Ky"] * f
    _, l, _, _ = run(t); sens[f"Ky_x{f}"] = summarise(l)
    t = T_DWD.copy(); t["RD2"] = t["RD2"] * f
    assert (t.loc[CROPS, "RD2"] > t.loc[CROPS, "RD1"]).all()
    _, l, _, _ = run(t); sens[f"RD2_x{f}"] = summarise(l)
rows = []
for k, (nat, rev) in sens.items():
    r = {"run": k, **{f"loss_pct_{c}": nat[c] for c in CROPS}, "loss_pct_mean_8_crops": nat.loc[CROPS].mean(),
         **{f"revenue_MEUR_{c}": rev[c] for c in CROPS}, "revenue_bnEUR_total": rev.loc[CROPS].sum() / 1000}
    rows.append(r)
sdf = pd.DataFrame(rows).set_index("run")
sdf["diff_pp_mean_8_crops"] = sdf["loss_pct_mean_8_crops"] - sdf.loc["base", "loss_pct_mean_8_crops"]
sdf["diff_bnEUR_total"] = sdf["revenue_bnEUR_total"] - sdf.loc["base", "revenue_bnEUR_total"]
sdf.round(4).to_csv(OUT / "parameter_sensitivity_pm20.csv")

pd.set_option("display.width", 250)
print(dec[["loss_pct_O", "loss_pct_E1b", "loss_pct_E1", "dates_part_pp_E1b_minus_E1", "fractions_part_pp_O_minus_E1b",
           "revenue_MEUR_O", "revenue_MEUR_E1b", "revenue_MEUR_E1"]].round(2).to_string())
print(st.round(0).to_string())
print(sdf[["loss_pct_mean_8_crops", "diff_pp_mean_8_crops", "revenue_bnEUR_total", "diff_bnEUR_total"]].round(3).to_string())
