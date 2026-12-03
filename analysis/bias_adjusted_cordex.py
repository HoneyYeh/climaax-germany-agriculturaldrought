"""Bias-adjusted CORDEX test (runs E3_ba and E4_ba) for two GCM-RCM pairs.

The paper uses EURO-CORDEX without bias adjustment, as the CLIMAAX workflow does. This test asks how much of the gap
between the CORDEX baselines (E3) and the DWD-driven benchmark (O) closes when the six driving variables are
quantile-mapped to the gridded DWD data, and whether the projected change for RCP8.5, 2081-2100, changes.

Method
  * Daily CORDEX fields are read and converted with the hazard notebook's own functions (open_baseline_datasets,
    open_climate_datasets, climate_for_year: 365-day years, precipitation conserved) and moved to the 0.11 deg DWD
    grid by taking, for every valid grid cell, the nearest valid native cell within 25 km.
  * Empirical quantile mapping per grid cell and calendar month, calibrated on 2000-2024 against the gridded DWD
    forcing of experiment O (tmax, tmin, precip, wind2, rh, rad). A model value is given its mid-rank non-exceedance
    probability in the 2000-2024 model sample (tied values share their mean rank) and replaced by the DWD value at the
    same probability. Values outside the calibration range are shifted by the correction at the nearest end of the
    range: additively for tmax, tmin and rh, multiplicatively for precip, wind2 and rad. Afterwards tmin is limited to
    tmax, rh to 0-100 % and the other variables to values >= 0.
  * The same transfer functions are applied to 2081-2100 (RCP8.5).
  * Four runs per pair on the 0.11 deg grid, with the static data and crop table of O (DWD calendar):
      E3_grid  2000-2024, unadjusted CORDEX moved to the grid      E3_ba  2000-2024, quantile-mapped
      E4_grid  2081-2100, unadjusted CORDEX moved to the grid      E4_ba  2081-2100, quantile-mapped
    E3_grid and E4_grid isolate the effect of the adjustment from that of the grid change.
Outputs (in --out): bias_adjustment_national.csv (national loss, interannual SD, revenue at risk, rainfall and ET0
per run), bias_adjustment_change.csv (change 2081-2100 vs the run's own baseline, in percentage points and as extra
revenue loss with the formula of the risk notebook), and one NetCDF of losses per run and pair.

Usage (from the repository folder):
  python analysis/bias_adjusted_cordex.py --notebook Germany_CLIMAAX_Agricultural_Drought_Hazard.ipynb \
     --crop-table crop_table_germany.csv --results results_germany --data-dir data --out results_germany/bias_adjustment \
     --tmp <scratch folder, about 4 GB> --pairs NorESM1-M_RCA4 CNRM-CM5_RACMO22E
"""
import argparse, shutil, sys, time, warnings
from contextlib import ExitStack
from datetime import datetime, timezone
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from cordex_common import CROPS, MODELS, notebook_namespace, xyz, exposure_value, CHORD_25KM

ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
ap.add_argument("--notebook", type=Path, required=True)
ap.add_argument("--crop-table", type=Path, required=True)
ap.add_argument("--results", type=Path, required=True)
ap.add_argument("--data-dir", type=Path, required=True, help="folder with the CORDEX files and mn30_grd/")
ap.add_argument("--forcing", default="039a0d09d363", help="DWD forcing cache folder (hazard notebook section 16c)")
ap.add_argument("--out", type=Path, required=True)
ap.add_argument("--tmp", type=Path, required=True)
ap.add_argument("--pairs", nargs="+", required=True, choices=list(MODELS))
args = ap.parse_args()
args.out.mkdir(parents=True, exist_ok=True); args.tmp.mkdir(parents=True, exist_ok=True)

VARS = ["tmax", "tmin", "precip", "wind2", "rh", "rad"]
ADDITIVE = {"tmax", "tmin", "rh"}
BASE, FUT = (2000, 2024), (2081, 2100)
NB_, NF_ = BASE[1] - BASE[0] + 1, FUT[1] - FUT[0] + 1
MONTH = np.repeat(np.arange(12), [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31])   # 365-day years
MIN_BASE_REMAINING_PCT = 5.0

ns = notebook_namespace(args.notebook, args.data_dir, args.crop_table, args.results / "run_config.json")
ns["crop_table"] = pd.read_csv(args.crop_table, index_col=["Crop", "Clim"]).sort_index()

# ---------------- O grid and static data (as in calendar_parameter_tests.py)
ref = xr.open_dataset(args.results / "dwd_observed" / "dwd_germany_calendar_2000_2024.nc")
valid = ref["valid_mask"].values.astype(bool)
lon, lat = ref["lon"].values, ref["lat"].values
elev = ns["raster_to_grid"](args.data_dir / "mn30_grd" / "w001001.adf", lon, lat).astype("float32")
assert np.isfinite(elev[valid]).all()
static = {"lon": lon, "lat": lat, "valid": valid, "awc": ref["AWC_mm_per_m"].values.astype("float32"),
          "elev": elev, "zone": ref["thermal_zone"].values.astype(int)}
IY, IX = np.nonzero(valid)
NC = len(IY)
W = np.cos(np.deg2rad(lat))[valid]
V, _, _ = exposure_value(args.results)
profile = ns["crop_profiles"](static)


def mm(name, n_years, mode="r"):
    path = args.tmp / f"{name}.npy"
    if mode == "w+":
        return np.lib.format.open_memmap(path, mode="w+", dtype="float32", shape=(n_years * 365, NC))
    return np.load(path, mmap_mode="r")


# ---------------- DWD forcing (2000-2024) on the valid cells
FDIR = args.results / "dwd_observed" / "gridded_forcing" / args.forcing
if not all((args.tmp / f"dwd_{v}.npy").exists() for v in VARS):
    obs = {v: mm(f"dwd_{v}", NB_, "w+") for v in VARS}
    for k, year in enumerate(range(BASE[0], BASE[1] + 1)):
        z = np.load(FDIR / f"forcing_{year}.npz")
        for v in VARS:
            obs[v][k * 365:(k + 1) * 365] = z[v][:, IY, IX]
    for v in VARS:
        assert np.isfinite(obs[v]).all(), v
        obs[v].flush()
    del obs


def qm_fit(model_sample):
    """Sorted unique model values and their mid-rank non-exceedance probabilities (ties share their mean rank)."""
    n = model_sample.size
    u, first, counts = np.unique(np.sort(model_sample), return_index=True, return_counts=True)
    return u, (first + (counts - 1) / 2.0 + 0.5) / n


def qm_apply(x, u, p_u, obs_sorted, additive):
    """Empirical quantile mapping of x; constant additive or multiplicative correction outside the model range."""
    p_o = (np.arange(obs_sorted.size) + 0.5) / obs_sorted.size
    y = np.interp(np.interp(x, u, p_u), p_o, obs_sorted)
    lo_edge = np.interp(p_u[0], p_o, obs_sorted)
    hi_edge = np.interp(p_u[-1], p_o, obs_sorted)
    lo, hi = x < u[0], x > u[-1]
    if additive:
        y[lo] = x[lo] + (lo_edge - u[0])
        y[hi] = x[hi] + (hi_edge - u[-1])
    else:
        y[lo] = x[lo] * (lo_edge / u[0]) if u[0] > 0 else lo_edge
        y[hi] = x[hi] * (hi_edge / u[-1]) if u[-1] > 0 else x[hi]
    return y


def make_forcing(prefix, years0, nyears):
    arrays = {v: mm(f"{prefix}_{v}", nyears) for v in VARS}

    def forcing_by_year(year):
        k = year - years0
        out = {}
        for v in VARS:
            full = np.full((365, *valid.shape), np.nan, dtype="float32")
            full[:, IY, IX] = arrays[v][k * 365:(k + 1) * 365]
            out[v] = full
        return out
    return forcing_by_year


def run(prefix, period):
    fby = make_forcing(prefix, period[0], period[1] - period[0] + 1)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=RuntimeWarning)
        years, loss, et0, ppt = ns["run_annual_case"](None, static, profile, period, forcing_by_year=fby)
    assert all(np.isfinite(loss[k, j][valid]).all() or not np.isfinite(loss[k, j][valid]).any()
               for k in range(loss.shape[0]) for j in range(len(CROPS)))
    return years, loss, et0, ppt


def national(years, loss, et0, ppt):
    """cos(lat)-weighted national loss per year (complete years), its mean and SD, revenue at risk, climate."""
    rows = {}
    for j, c in enumerate(CROPS):
        s = pd.Series({int(y): np.sum(W * loss[k, j][valid]) / W.sum() for k, y in enumerate(years)
                       if np.isfinite(loss[k, j][valid]).all()})
        r = [np.nansum(np.nan_to_num(V[j]) * loss[k, j] / 100) / 1e6 for k, y in enumerate(years) if int(y) in s.index]
        rows[c] = {"mean_loss_pct": s.mean(), "interannual_sd_pp": s.std(ddof=1), "n_years": len(s),
                   "revenue_at_risk_MEUR": float(np.mean(r))}
    clim = {"annual_precip_mm": float(np.mean([np.sum(W * ppt[k][valid]) / W.sum() for k in range(len(years))])),
            "annual_et0_mm": float(np.mean([np.sum(W * et0[k][valid]) / W.sum() for k in range(len(years))]))}
    return rows, clim


def period_mean(loss):
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Mean of empty slice")
        return np.nanmean(loss, axis=0)


def extra_revenue(fut_mean, base_mean):
    out = {}
    for j, c in enumerate(CROPS):
        v = np.where(valid, V[j], np.nan)
        ok = np.isfinite(v) & np.isfinite(fut_mean[j]) & np.isfinite(base_mean[j])
        extra = v[ok] * (fut_mean[j][ok] - base_mean[j][ok]) / np.maximum(100 - base_mean[j][ok], MIN_BASE_REMAINING_PCT)
        out[c] = extra.sum() / 1e6
    return out


def save(name, years, loss, gm, rm, note):
    xr.Dataset({"yield_loss_pct": (("year", "crop", "y", "x"), loss)},
               coords={"year": years, "crop": CROPS, "lat": (("y", "x"), lat), "lon": (("y", "x"), lon)},
               attrs={"gcm": gm, "rcm": rm, "run": name, "grid": "0.11 deg DWD grid of experiment O",
                      "crop_table": "crop_table_germany.csv", "note": note,
                      "created_utc": datetime.now(timezone.utc).isoformat()}
               ).to_netcdf(args.out / f"{name}__{gm}__{rm}.nc", encoding={"yield_loss_pct": {"zlib": True, "complevel": 3}})


nat_rows, chg_rows = [], []
# O itself on the same footing
o_years = ref["year"].values
o_loss = ref["yield_loss_pct"].values
o_rows, o_clim = national(o_years, o_loss, ref["annual_et0_mm"].values, ref["annual_precip_mm"].values)
for c in CROPS:
    nat_rows.append({"gcm": "DWD", "rcm": "observed", "run": "O", "crop": c, **o_rows[c], **o_clim})

for pair in args.pairs:
    t0 = time.time()
    model = MODELS[pair]
    gm, rm = model[2], model[3]
    base_nc = xr.open_dataset(args.results / "cordex_baseline_2000_2024" / f"2000_2024__historical+rcp85__{gm}__{rm}.nc")
    nvalid = base_nc["valid_mask"].values.astype(bool)
    nlon, nlat = base_nc["lon"].values, base_nc["lat"].values
    flat_valid = np.flatnonzero(nvalid.ravel())
    d, i = cKDTree(xyz(nlat.ravel()[flat_valid], nlon.ravel()[flat_valid])).query(xyz(lat[valid], lon[valid]))
    assert (d <= CHORD_25KM).all(), f"{(d > CHORD_25KM).sum()} grid cells without a valid native cell within 25 km"
    src = flat_valid[i]                                   # flat native index for every valid 0.11 deg cell
    # ---- read and move the daily fields to the grid
    with ExitStack() as stack:
        bds = ns["open_baseline_datasets"](model, stack)
        assert np.allclose(bds["tasmax"]["lon"].values, nlon) and np.allclose(bds["tasmax"]["lat"].values, nlat)
        fds = ns["open_climate_datasets"](FUT, ("rcp_8_5", "rcp85"), model, stack)
        assert np.allclose(fds["tasmax"]["lon"].values, nlon) and np.allclose(fds["tasmax"]["lat"].values, nlat)
        for prefix, dsets, period in (("raw_base", bds, BASE), ("raw_fut", fds, FUT)):
            n = period[1] - period[0] + 1
            arr = {v: mm(f"{prefix}_{v}", n, "w+") for v in VARS}
            for k, year in enumerate(range(period[0], period[1] + 1)):
                dat = ns["climate_for_year"](dsets, year, required_mask=nvalid)
                for v in VARS:
                    arr[v][k * 365:(k + 1) * 365] = dat[v].reshape(365, -1)[:, src]
            for v in VARS:
                assert np.isfinite(arr[v]).all(), (prefix, v)
                arr[v].flush()
            del arr
    print(f"{pair}: daily fields on the grid ({time.time() - t0:.0f} s)", flush=True)
    # ---- quantile mapping, per variable, month and cell
    rows_b = [np.flatnonzero(np.tile(MONTH, NB_) == m) for m in range(12)]
    rows_f = [np.flatnonzero(np.tile(MONTH, NF_) == m) for m in range(12)]
    for v in VARS:
        O, Mb, Mf = mm(f"dwd_{v}", NB_), mm(f"raw_base_{v}", NB_), mm(f"raw_fut_{v}", NF_)
        Ab, Af = mm(f"qm_base_{v}", NB_, "w+"), mm(f"qm_fut_{v}", NF_, "w+")
        for m in range(12):
            ob = np.sort(np.asarray(O[rows_b[m]], dtype="float64"), axis=0)
            mb = np.asarray(Mb[rows_b[m]], dtype="float64")
            mf = np.asarray(Mf[rows_f[m]], dtype="float64")
            ab, af = np.empty_like(mb), np.empty_like(mf)
            for c in range(NC):
                u, p_u = qm_fit(mb[:, c])
                ab[:, c] = qm_apply(mb[:, c], u, p_u, ob[:, c], v in ADDITIVE)
                af[:, c] = qm_apply(mf[:, c], u, p_u, ob[:, c], v in ADDITIVE)
            Ab[rows_b[m]] = ab; Af[rows_f[m]] = af
        Ab.flush(); Af.flush()
        del O, Mb, Mf, Ab, Af
    for prefix, n in (("qm_base", NB_), ("qm_fut", NF_)):
        a = {v: np.lib.format.open_memmap(args.tmp / f"{prefix}_{v}.npy", mode="r+") for v in VARS}
        a["tmin"][:] = np.minimum(a["tmin"], a["tmax"])
        a["rh"][:] = np.clip(a["rh"], 0, 100)
        for v in ("precip", "wind2", "rad"):
            a[v][:] = np.maximum(a[v], 0)
        for v in VARS:
            a[v].flush()
        del a
    # check: the adjusted baseline reproduces the DWD monthly means
    for v in VARS:
        O, Ab = mm(f"dwd_{v}", NB_), mm(f"qm_base_{v}", NB_)
        dev = max(abs(float(np.mean(Ab[rows_b[m]])) - float(np.mean(O[rows_b[m]]))) for m in range(12))
        print(f"  {v}: max |monthly mean QM - DWD| over months = {dev:.4f}", flush=True)
    print(f"{pair}: quantile mapping done ({time.time() - t0:.0f} s)", flush=True)
    # ---- four model runs
    res = {}
    for name, prefix, period in (("E3_grid", "raw_base", BASE), ("E3_ba", "qm_base", BASE),
                                 ("E4_grid", "raw_fut", FUT), ("E4_ba", "qm_fut", FUT)):
        years, loss, et0, ppt = run(prefix, period)
        res[name] = (years, loss)
        rows, clim = national(years, loss, et0, ppt)
        for c in CROPS:
            nat_rows.append({"gcm": gm, "rcm": rm, "run": name, "crop": c, **rows[c], **clim})
        save(name, years, loss, gm, rm, "quantile-mapped to gridded DWD 2000-2024" if "ba" in name
             else "unadjusted CORDEX, nearest valid native cell within 25 km")
        print(f"{pair}: {name} done ({time.time() - t0:.0f} s)", flush=True)
    natdf = pd.DataFrame(nat_rows)
    for raw_or_ba, b, f in (("unadjusted (grid)", "E3_grid", "E4_grid"), ("quantile-mapped", "E3_ba", "E4_ba")):
        nb = natdf[(natdf.gcm == gm) & (natdf.rcm == rm) & (natdf.run == b)].set_index("crop")
        nf = natdf[(natdf.gcm == gm) & (natdf.rcm == rm) & (natdf.run == f)].set_index("crop")
        ex = extra_revenue(period_mean(res[f][1]), period_mean(res[b][1]))
        for c in CROPS:
            chg_rows.append({"gcm": gm, "rcm": rm, "forcing": raw_or_ba, "crop": c,
                             "baseline_2000_2024_pct": nb.loc[c, "mean_loss_pct"],
                             "rcp85_2081_2100_pct": nf.loc[c, "mean_loss_pct"],
                             "change_pp": nf.loc[c, "mean_loss_pct"] - nb.loc[c, "mean_loss_pct"],
                             "extra_loss_MEUR": ex[c]})
    natdf.to_csv(args.out / "bias_adjustment_national.csv", index=False, float_format="%.4f")
    pd.DataFrame(chg_rows).to_csv(args.out / "bias_adjustment_change.csv", index=False, float_format="%.4f")
    for f in args.tmp.glob("raw_*.npy"):
        f.unlink()
    for f in args.tmp.glob("qm_*.npy"):
        f.unlink()
    print(f"{pair}: finished in {time.time() - t0:.0f} s", flush=True)

pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
natdf = pd.DataFrame(nat_rows)
summary = natdf.groupby(["gcm", "rcm", "run"], sort=False).agg(
    mean_loss_8_crops=("mean_loss_pct", "mean"), sd_8_crops=("interannual_sd_pp", "mean"),
    revenue_MEUR=("revenue_at_risk_MEUR", "sum"), precip_mm=("annual_precip_mm", "first"),
    et0_mm=("annual_et0_mm", "first"))
print(summary.round(2).to_string())
chg = pd.DataFrame(chg_rows)
print(chg.groupby(["gcm", "rcm", "forcing"], sort=False).agg(change_pp_8=("change_pp", "mean"),
                                                             extra_MEUR=("extra_loss_MEUR", "sum")).round(2).to_string())
