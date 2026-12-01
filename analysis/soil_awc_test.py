"""Soil test (run S, Table 3 of the paper): soil AWC +-20 % sensitivity with the notebook's own run_annual_case
(DWD weather 2000-2024, German crop calendar).

Cell elevation enters only the FAO-56 ET0 (air pressure and clear-sky radiation).
  * Normal case: it is read from the GMTED2010 raster <data dir>/mn30_grd/w001001.adf with the
    notebook's own raster_to_grid, i.e. exactly as get_static_grid does in the notebook.
  * Fallback, only if that raster is missing: the elevations recovered from the saved ET0 of the
    O run (dwd_elev_recovered.npy, made by invert_elevation.py). The script says which source it used.
Either way, the run with AWC x 1.0 must reproduce the saved O run; the script stops if it does not.

Usage (from the repository folder, climaax_droughts environment):
  python analysis/soil_awc_test.py . results_germany/dwd_observed --data-dir data
  add --quick to test the set-up first (AWC x 1.0, 2000-2001 only, no output files)
"""
import argparse, contextlib, io, sys, warnings
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from nbdefs import load_model, load_function

ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
ap.add_argument("workplace", type=Path, help="repository folder (with results_germany/, the hazard notebook and crop_table_germany.csv)")
ap.add_argument("out", type=Path, help="output folder for soil_awc_sensitivity.csv")
ap.add_argument("--data-dir", type=Path, default=None,
                help="the notebook's DATA_DIR (contains mn30_grd/); default: <workplace>/data")
ap.add_argument("--elev-fallback", type=Path, default=HERE / "dwd_elev_recovered.npy",
                help="recovered elevations, used only if the GMTED2010 raster is missing")
ap.add_argument("--notebook", default="Germany_CLIMAAX_Agricultural_Drought_Hazard.ipynb")
ap.add_argument("--quick", action="store_true", help="AWC x 1.0 for 2000-2001 only, check reproduction, write nothing")
args = ap.parse_args()
if args.out.suffix == ".npy":
    sys.exit("Usage: soil_awc_test.py <repository folder> <output folder> [--data-dir ...]. See analysis/README.md.")

WP, OUT = args.workplace, args.out
NB = WP / args.notebook
RG = WP / "results_germany"
ELEV_RASTER = (args.data_dir or WP / "data") / "mn30_grd" / "w001001.adf"
TOL_PP = 1e-3                                   # allowed |difference| to the saved O run (percentage points)

ns = load_model(NB, WP / "crop_table_germany.csv")
CROPS = ns["CROPS"]
ref = xr.open_dataset(RG / "dwd_observed" / "dwd_germany_calendar_2000_2024.nc")
valid = ref["valid_mask"].values.astype(bool)
lon, lat = ref["lon"].values, ref["lat"].values


def cell_elevation():
    if ELEV_RASTER.is_file():
        import rasterio
        from rasterio.warp import transform as transform_coords
        raster_to_grid = load_function(NB, "raster_to_grid",
                                       {"np": np, "rasterio": rasterio, "transform_coords": transform_coords})
        elev = raster_to_grid(ELEV_RASTER, lon, lat).astype("float32")
        print("Elevation: GMTED2010 raster", ELEV_RASTER)
        if args.elev_fallback.is_file():
            d = np.abs(elev[valid] - np.load(args.elev_fallback)[valid])
            print(f"  check against the recovered elevations: max |diff| = {np.nanmax(d):.2f} m, mean = {np.nanmean(d):.3f} m")
    else:
        warnings.warn(f"GMTED2010 raster not found ({ELEV_RASTER}); using the recovered elevations "
                      f"{args.elev_fallback}. Point --data-dir to the folder that holds mn30_grd/.")
        elev = np.load(args.elev_fallback).astype("float32")
        print("Elevation: recovered from the saved ET0 of the O run (fallback)", args.elev_fallback)
    assert np.isfinite(elev[valid]).all(), "elevation missing in valid cells"
    return elev


static = {"lon": lon, "lat": lat, "valid": valid,
          "awc": ref["AWC_mm_per_m"].values.astype("float32"),
          "elev": cell_elevation(),
          "zone": ref["thermal_zone"].values.astype(int)}
FDIR = RG / "dwd_observed" / "gridded_forcing" / "039a0d09d363"


def dwd_forcing(year):
    with np.load(FDIR / f"forcing_{year}.npz") as z:
        return {k: z[k] for k in ("tmax", "tmin", "precip", "wind2", "rh", "rad")}


def run(factor, period):
    st = dict(static); st["awc"] = (static["awc"] * np.float32(factor)).astype("float32")
    with contextlib.redirect_stdout(io.StringIO()):
        return ns["run_annual_case"](None, st, ns["crop_profiles"](st), period, forcing_by_year=dwd_forcing)


def check_against_saved(years, loss):
    saved = ref["yield_loss_pct"].sel(year=list(years)).values
    same_nan = bool((np.isfinite(saved) == np.isfinite(loss)).all())
    both = np.isfinite(saved) & np.isfinite(loss)
    dmax = float(np.max(np.abs(saved[both] - loss[both])))
    print(f"AWC x 1.0 vs saved O run ({years[0]}-{years[-1]}): same missing values: {same_nan} | max |diff| = {dmax:.2e} pp")
    if not same_nan or dmax > TOL_PP:
        sys.exit("The AWC x 1.0 run does not reproduce the saved O run: check the elevation source and the inputs.")


if args.quick:
    years, loss, _, _ = run(1.0, (2000, 2001))
    check_against_saved(years, loss)
    sys.exit(0)

OUT.mkdir(parents=True, exist_ok=True)
w = np.where(valid, np.cos(np.deg2rad(lat)), 0.0)
rm = xr.open_dataset(RG / "risk" / "risk_maps.nc")
prices = pd.read_csv(RG / "risk" / "risk_prices_used.csv").set_index("crop")["price_eur_per_t"]
V = np.nan_to_num(rm["production_t"].values.astype("float64")) * prices.loc[CROPS].values[:, None, None]


def summarise(loss, years):
    nat, rev = {}, {}
    for j, c in enumerate(CROPS):
        vals = []
        for k in range(len(years)):
            L = loss[k, j]
            ok = valid & np.isfinite(L)
            if ok.sum() < valid.sum():          # incomplete year (first winter season) -> skip
                continue
            vals.append(np.sum(w[ok] * L[ok]) / np.sum(w[ok]))
        nat[c] = np.mean(vals)
        rev[c] = np.mean([np.nansum(V[j] * loss[k, j] / 100) / 1e6 for k in range(len(years))
                          if np.isfinite(loss[k, j][valid]).all()])
    return pd.Series(nat), pd.Series(rev)


results = {}
for factor in (1.0, 0.8, 1.2):
    years, loss, et0, ppt = run(factor, (2000, 2024))
    if factor == 1.0:
        check_against_saved(years, loss)
    results[factor] = summarise(loss, years)
    np.save(OUT / f"awc_x{factor:.1f}_loss.npy", loss)

pub = pd.read_csv(RG / "dwd_observed" / "dwd_period_crop_summary.csv")
pub = pub[pub.variant == "germany_calendar"].set_index("crop")["period_mean_loss_pct"]
print("x1.0 national means reproduce dwd_period_crop_summary.csv:",
      np.allclose(results[1.0][0].loc[CROPS].values, pub.loc[CROPS].values, atol=1e-4))

tab = pd.DataFrame({
    "loss_pct_AWC_x0.8": results[0.8][0], "loss_pct_AWC_x1.0": results[1.0][0], "loss_pct_AWC_x1.2": results[1.2][0]}).loc[CROPS]
tab.loc["mean_8_crops"] = tab.mean()
tab["diff_pp_minus20_vs_base"] = tab["loss_pct_AWC_x0.8"] - tab["loss_pct_AWC_x1.0"]
tab["diff_pp_plus20_vs_base"] = tab["loss_pct_AWC_x1.2"] - tab["loss_pct_AWC_x1.0"]
rev = pd.DataFrame({"revenue_at_risk_MEUR_AWC_x0.8": results[0.8][1], "revenue_at_risk_MEUR_AWC_x1.0": results[1.0][1],
                    "revenue_at_risk_MEUR_AWC_x1.2": results[1.2][1]}).loc[CROPS]
rev.loc["mean_8_crops"] = rev.sum()          # row holds the 8-crop TOTAL for revenue columns
tab = tab.join(rev)
tab["revenue_diff_MEUR_minus20"] = tab["revenue_at_risk_MEUR_AWC_x0.8"] - tab["revenue_at_risk_MEUR_AWC_x1.0"]
tab["revenue_diff_MEUR_plus20"] = tab["revenue_at_risk_MEUR_AWC_x1.2"] - tab["revenue_at_risk_MEUR_AWC_x1.0"]
tab.index.name = "crop"
tab.round(4).to_csv(OUT / "soil_awc_sensitivity.csv")
pd.set_option("display.width", 250)
print(tab.round(2).to_string())
