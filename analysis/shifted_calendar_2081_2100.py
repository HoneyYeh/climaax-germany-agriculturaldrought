"""Shifted crop calendar for RCP8.5, 2081-2100 (run E4_shift).

The projections (E4) keep the 2000-2024 DWD calendar (crop_table_germany.csv) up to 2100. This test moves it
14 days earlier, as a simple stand-in for earlier phenology in a warmer climate:
  winter crops (wheat, barley, rapeseed): harvest ("Season End") 14 days earlier, sowing unchanged;
  summer crops (maize, potato, sugar beet, sunflower, soybean): sowing and harvest 14 days earlier.
The stage fractions lgp_f1..lgp_f4 are kept, so the stages of the winter crops shorten in proportion.

For each GCM-RCM pair the script
  1. re-runs 2081-2082 with the frozen calendar and stops unless it reproduces the saved case file
     (results/cases/2081_2100__rcp85__<GCM>__<RCM>.nc),
  2. runs 2081-2100 with the shifted calendar on the native CORDEX grid, with the hazard notebook's own functions
     (open_climate_datasets, climate_for_year, crop_profiles, run_annual_case; loaded unchanged by nbdefs.py),
  3. computes the national change against the pair's own 2000-2024 baseline (frozen calendar), as in
     change_vs_baseline_member.csv, and the extra revenue loss with the formula of the risk notebook
     (value x (L_future - L_base) / max(100 - L_base, 5)), as in risk_future_member.csv.
The frozen-calendar values of steps 3 are recomputed from the saved files and checked against those two tables.

Usage, one call per machine (writes one CSV and one NetCDF per pair, then the combined table):
  python analysis/shifted_calendar_2081_2100.py --notebook Germany_CLIMAAX_Agricultural_Drought_Hazard.ipynb \
      --crop-table crop_table_germany.csv --results results_germany --data-dir data --out results_germany/shifted_calendar \
      --pairs NorESM1-M_RCA4 MPI-ESM-LR_RCA4 CNRM-CM5_RACMO22E
  python analysis/shifted_calendar_2081_2100.py ... --combine      # after all five pairs are done
"""
import argparse, sys, time, warnings
from contextlib import ExitStack
from datetime import datetime, timezone
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from cordex_common import (CROPS, MODELS, notebook_namespace, shifted_table, xyz, exposure_value)
from scipy.spatial import cKDTree

ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
ap.add_argument("--notebook", type=Path, required=True)
ap.add_argument("--crop-table", type=Path, required=True)
ap.add_argument("--results", type=Path, required=True, help="results_germany folder (cases/, risk/, run_config.json)")
ap.add_argument("--data-dir", type=Path, required=True, help="folder with the CORDEX files and mn30_grd/")
ap.add_argument("--out", type=Path, required=True)
ap.add_argument("--pairs", nargs="*", default=[], choices=list(MODELS))
ap.add_argument("--days", type=int, default=14)
ap.add_argument("--combine", action="store_true")
args = ap.parse_args()
args.out.mkdir(parents=True, exist_ok=True)
PERIOD, SCEN = (2081, 2100), ("rcp_8_5", "rcp85")
TOL_PP = 1e-3
MAX_REMAP_KM, MIN_BASE_REMAINING_PCT = 25.0, 5.0


def period_mean(loss):
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Mean of empty slice")
        return np.nanmean(loss, axis=0)


def national(loss, valid):
    """Unweighted mean over the valid native cells per year, then mean over the complete years."""
    out = {}
    for j, c in enumerate(CROPS):
        per_year = [loss[k, j][valid].mean() for k in range(loss.shape[0]) if np.isfinite(loss[k, j][valid]).all()]
        out[c] = (float(np.mean(per_year)), len(per_year))
    return out


# ---------------- 0.11 deg grid, exposure value and the risk notebook's remapping (to_grid)
V, GLAT, GLON = exposure_value(args.results)
GVALID = xr.open_dataset(args.results / "dwd_observed" / "dwd_germany_calendar_2000_2024.nc")["valid_mask"].values.astype(bool)
GXYZ = xyz(GLAT[GVALID], GLON[GVALID])


def to_grid(field, lon, lat, valid):
    ok = np.isfinite(field) & valid
    out = np.full(GVALID.shape, np.nan)
    dist, idx = cKDTree(xyz(lat[ok], lon[ok])).query(GXYZ)
    km = 6371.0 * 2.0 * np.arcsin(np.minimum(1.0, dist / 2.0))
    out[GVALID] = np.where(km <= MAX_REMAP_KM, np.asarray(field[ok], float)[idx], np.nan)
    return out


def revenue(fut_native, base_native, lon, lat, valid, blon, blat, bvalid):
    rows = {}
    for j, c in enumerate(CROPS):
        fut = to_grid(fut_native[j], lon, lat, valid)
        base = to_grid(base_native[j], blon, blat, bvalid)
        v = np.where(GVALID, V[j], np.nan)
        ok = np.isfinite(v) & np.isfinite(fut) & np.isfinite(base)
        extra = v[ok] * (fut[ok] - base[ok]) / np.maximum(100 - base[ok], MIN_BASE_REMAINING_PCT)
        rows[c] = {"extra_MEUR": extra.sum() / 1e6, "abs_MEUR": (v[ok] * fut[ok] / 100).sum() / 1e6,
                   "base_MEUR": (v[ok] * base[ok] / 100).sum() / 1e6}
    return rows


if args.pairs:
    ns = notebook_namespace(args.notebook, args.data_dir, args.crop_table, args.results / "run_config.json")
    T =pd.read_csv(args.crop_table, index_col=["Crop", "Clim"]).sort_index()
    T_SHIFT = shifted_table(T, args.days)
    chg = pd.read_csv(args.results / "cordex_baseline_2000_2024" / "change_vs_baseline_member.csv")
    rfm = pd.read_csv(args.results / "risk" / "risk_future_member.csv")
    elev_path = args.data_dir / "mn30_grd" / "w001001.adf"

for pair in args.pairs:
    t0 = time.time()
    model = MODELS[pair]
    gm, rm = model[2], model[3]
    case = xr.open_dataset(args.results / "cases" / f"2081_2100__rcp85__{gm}__{rm}.nc")
    lon, lat = case["lon"].values, case["lat"].values
    valid = case["valid_mask"].values.astype(bool)
    elev = ns["raster_to_grid"](elev_path, lon, lat).astype("float32")
    assert np.isfinite(elev[valid]).all()
    static = {"lon": lon, "lat": lat, "valid": valid, "awc": case["AWC_mm_per_m"].values.astype("float32"),
              "elev": elev, "zone": case["thermal_zone"].values.astype(int),
              "inside": case["germany_mask"].values.astype(bool)}
    saved = case["yield_loss_pct"].values
    assert set(np.unique(static["zone"][valid])) == {4}, "the shift is defined for thermal zone 4 only"
    with ExitStack() as stack:
        ds = ns["open_climate_datasets"](PERIOD, SCEN, model, stack)
        assert np.allclose(ds["tasmax"]["lon"].values, lon) and np.allclose(ds["tasmax"]["lat"].values, lat)
        # 1. frozen calendar reproduces the saved case (first two years)
        ns["crop_table"] = T
        _, chk, _, _ = ns["run_annual_case"](ds, static, ns["crop_profiles"](static), (2081, 2082))
        both = np.isfinite(chk) & np.isfinite(saved[:2])
        assert (np.isfinite(chk) == np.isfinite(saved[:2])).all()
        dmax = float(np.max(np.abs(chk[both] - saved[:2][both])))
        print(f"{pair}: frozen calendar 2081-2082 vs saved case, max |diff| = {dmax:.2e} pp", flush=True)
        assert dmax < TOL_PP
        # 2. shifted calendar
        ns["crop_table"] = T_SHIFT
        years, loss, et0, ppt = ns["run_annual_case"](ds, static, ns["crop_profiles"](static), PERIOD)
    xr.Dataset({"yield_loss_pct": (("year", "crop", "y", "x"), loss)},
               coords={"year": years, "crop": CROPS, "lat": (("y", "x"), lat), "lon": (("y", "x"), lon)},
               attrs={"experiment": "E4_shift", "rcp": "rcp85", "gcm": gm, "rcm": rm, "period": "2081-2100",
                      "crop_calendar": f"crop_table_germany.csv; winter crops harvest {args.days} d earlier; "
                                       f"summer crops sowing and harvest {args.days} d earlier",
                      "created_utc": datetime.now(timezone.utc).isoformat()}
               ).to_netcdf(args.out / f"2081_2100__rcp85__{gm}__{rm}__calendar_minus{args.days}d.nc",
                           encoding={"yield_loss_pct": {"zlib": True, "complevel": 3}})
    # 3. national change and revenue, frozen (recomputed and checked) and shifted
    base = xr.open_dataset(args.results / "cordex_baseline_2000_2024" / f"2000_2024__historical+rcp85__{gm}__{rm}.nc")
    blon, blat, bvalid = base["lon"].values, base["lat"].values, base["valid_mask"].values.astype(bool)
    bmean = period_mean(base["yield_loss_pct"].values)
    nat_frozen, nat_shift = national(saved, valid), national(loss, valid)
    rev_frozen = revenue(period_mean(saved), bmean, lon, lat, valid, blon, blat, bvalid)
    rev_shift = revenue(period_mean(loss), bmean, lon, lat, valid, blon, blat, bvalid)
    rows = []
    for c in CROPS:
        ref = chg[(chg.period == "2081-2100") & (chg.rcp == "rcp85") & (chg.gcm == gm) & (chg.rcm == rm) & (chg.crop == c)].iloc[0]
        refr = rfm[(rfm.period == "2081-2100") & (rfm.rcp == "rcp85") & (rfm.gcm == gm) & (rfm.rcm == rm) & (rfm.crop == c)].iloc[0]
        assert abs(nat_frozen[c][0] - ref.member_period_mean_pct) < 1e-3, (c, nat_frozen[c], ref.member_period_mean_pct)
        assert abs(rev_frozen[c]["extra_MEUR"] - refr.extra_loss_vs_2000_2024_MEUR) < 1e-3, (c, rev_frozen[c], refr)
        rows.append({"gcm": gm, "rcm": rm, "crop": c, "baseline_2000_2024_pct": ref.baseline_mean_loss_pct,
                     "frozen_2081_2100_pct": nat_frozen[c][0], "shifted_2081_2100_pct": nat_shift[c][0],
                     "valid_harvest_years": nat_shift[c][1],
                     "change_frozen_pp": nat_frozen[c][0] - ref.baseline_mean_loss_pct,
                     "change_shifted_pp": nat_shift[c][0] - ref.baseline_mean_loss_pct,
                     "shift_effect_pp": nat_shift[c][0] - nat_frozen[c][0],
                     "extra_loss_frozen_MEUR": rev_frozen[c]["extra_MEUR"],
                     "extra_loss_shifted_MEUR": rev_shift[c]["extra_MEUR"],
                     "shift_effect_MEUR": rev_shift[c]["extra_MEUR"] - rev_frozen[c]["extra_MEUR"]})
    pd.DataFrame(rows).to_csv(args.out / f"shifted_calendar__{gm}__{rm}.csv", index=False, float_format="%.5f")
    print(f"{pair}: done in {time.time() - t0:.0f} s; frozen values reproduce the saved tables", flush=True)
    print(pd.DataFrame(rows)[["crop", "change_frozen_pp", "change_shifted_pp", "extra_loss_frozen_MEUR",
                              "extra_loss_shifted_MEUR"]].round(2).to_string(index=False), flush=True)

if args.combine:
    files = sorted(args.out.glob("shifted_calendar__*.csv"))
    assert len(files) == len(MODELS), f"{len(files)} of {len(MODELS)} pairs present"
    m = pd.concat([pd.read_csv(f) for f in files])
    m.to_csv(args.out / "shifted_calendar_rcp85_2081_2100_members.csv", index=False, float_format="%.5f")
    cols = ["change_frozen_pp", "change_shifted_pp", "shift_effect_pp",
            "extra_loss_frozen_MEUR", "extra_loss_shifted_MEUR", "shift_effect_MEUR"]
    ens = m.groupby("crop")[cols].agg(["mean", "min", "max"]).loc[CROPS]
    pairs = m.groupby(["gcm", "rcm"])
    mean8 = pairs[cols[:3]].mean()                       # unweighted mean over the eight crops, per pair
    tot = pairs[cols[3:]].sum()                          # all crops, per pair
    allc = pd.concat([mean8, tot], axis=1)
    ens.loc["mean_8_crops / all crops"] = [f(allc[c]) for c in cols for f in (np.mean, np.min, np.max)]
    ens.columns = [f"{a}_{b}" for a, b in ens.columns]
    ens["pairs_with_larger_change_when_shifted"] = list(
        m.groupby("crop").apply(lambda d: int((d.change_shifted_pp > d.change_frozen_pp).sum())).loc[CROPS]) + [
        int((allc.change_shifted_pp > allc.change_frozen_pp).sum())]
    ens.to_csv(args.out / "shifted_calendar_rcp85_2081_2100_ensemble.csv", float_format="%.4f")
    allc.to_csv(args.out / "shifted_calendar_rcp85_2081_2100_pair_totals.csv", float_format="%.4f")
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
    print(ens.round(2).to_string()); print(allc.round(2).to_string())
