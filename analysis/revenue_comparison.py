"""Revenue comparison (Table 5 of the paper): revenue at risk (million EUR per year) for O (= step A),
E1 (= step B), E2, E3, C and D, computed cell by cell with Eq. (4).
Reads only files in results_germany. Writes revenue_at_risk_by_configuration.csv,
revenue_at_risk_by_configuration_members.csv and annual_revenue_by_config_MEUR.csv into OUT_DIR.
Usage (from the repository folder):
  python analysis/revenue_comparison.py results_germany results_germany/risk
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr
from scipy.spatial import cKDTree

R = Path(sys.argv[1])            # .../results_germany
OUT = Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
CROPS = ["wheat", "maize", "rapeseed", "barley", "potato", "sugar_beet", "sunflower", "soybean"]
MODELS = [("CNRM-CERFACS-CNRM-CM5", "CNRM-ALADIN63"), ("CNRM-CERFACS-CNRM-CM5", "KNMI-RACMO22E"),
          ("MPI-M-MPI-ESM-LR", "SMHI-RCA4"), ("NCC-NorESM1-M", "GERICS-REMO2015"), ("NCC-NorESM1-M", "SMHI-RCA4")]

# ---------------- exposure value V (EUR) on the 0.11 deg DWD grid
rm = xr.open_dataset(R / "risk" / "risk_maps.nc")
assert list(rm.crop.values) == CROPS
prices = pd.read_csv(R / "risk" / "risk_prices_used.csv").set_index("crop")["price_eur_per_t"]
prod = rm["production_t"].values.astype("float64")                 # (crop, y, x)
V = prod * prices.loc[CROPS].values[:, None, None]                 # EUR
LAT, LON = rm["lat"].values, rm["lon"].values
expo = pd.read_csv(R / "risk" / "risk_exposure_germany.csv").set_index("crop")
chk = pd.Series(np.nansum(V, axis=(1, 2)) / 1e6, index=CROPS)
assert np.allclose(chk.values, expo.loc[CROPS, "production_value_MEUR"].values, rtol=1e-6), (chk, expo)

def grid_check(ds):
    assert np.allclose(ds["lat"].values, LAT) and np.allclose(ds["lon"].values, LON)

def risk_field(L):
    """MEUR for one loss field (crop, y, x) in %; NaN loss where V>0 is reported."""
    L = L.astype("float64")
    miss = np.isnan(L) & (np.nan_to_num(V) > 0)
    return np.nansum(np.nan_to_num(V) * L / 100.0, axis=(1, 2)) / 1e6, miss.sum(axis=(1, 2))

def yearly_config(path):
    """Year-by-year runs: R per crop and year, then mean over the crop's valid years."""
    ds = xr.open_dataset(path); grid_check(ds)
    assert list(ds.crop.values) == CROPS
    L = ds["yield_loss_pct"].values                                  # (year, crop, y, x)
    years = ds["year"].values
    rows = []
    for k, y in enumerate(years):
        valid_year = np.isfinite(L[k]).any(axis=(1, 2))              # crop has a value this year
        r, miss = risk_field(L[k])
        for j, c in enumerate(CROPS):
            rows.append({"year": int(y), "crop": c, "MEUR": r[j] if valid_year[j] else np.nan,
                         "cells_missing_loss_with_value": int(miss[j]) if valid_year[j] else 0})
    ds.close()
    return pd.DataFrame(rows)

out = {}
annual = {}
for key, fname in [("A_O", "dwd_germany_calendar_2000_2024.nc"),
                   ("B_E1", "dwd_climaax_original_2000_2024.nc"),
                   ("E2_meanyear_DWDcal", "dwd_germany_calendar_2000_2024_climatology_repeated.nc"),
                   ("E2_meanyear_CLIMAAXcal", "dwd_climaax_original_2000_2024_climatology_repeated.nc")]:
    df = yearly_config(R / "dwd_observed" / fname)
    assert df["cells_missing_loss_with_value"].sum() == 0, (key, df[df.cells_missing_loss_with_value > 0])
    annual[key] = df
    out[key] = df.groupby("crop")["MEUR"].mean().loc[CROPS]          # mean over valid years of each crop

# reproduce the published present-day risk (risk notebook) for A
pub = pd.read_csv(R / "risk" / "risk_present_dwd_summary.csv").set_index("crop")["mean_annual_loss_MEUR"]
print("A reproduces risk_present_dwd_summary.csv:", np.allclose(out["A_O"].values, pub.loc[CROPS].values, rtol=1e-5))
pub_y = pd.read_csv(R / "risk" / "risk_present_dwd_annual.csv")
m = annual["A_O"].merge(pub_y, on=["crop", "year"])
print("A annual vs risk_present_dwd_annual.csv, max abs diff MEUR:", np.nanmax(np.abs(m.MEUR - m.revenue_loss_MEUR)))

# ---------------- C: DWD mean year, original single-year algorithm, CLIMAAX calendar
dsC = xr.open_dataset(R / "climaax_default_2000_2024" / "dwd_climatology_reference_climaax_calendar.nc"); grid_check(dsC)
rC, missC = risk_field(dsC["yield_loss_pct"].values); assert missC.sum() == 0
out["C"] = pd.Series(rC, index=CROPS)
dsCg = xr.open_dataset(R / "climaax_default_2000_2024" / "dwd_climatology_reference_germany_calendar.nc"); grid_check(dsCg)
rCg, missCg = risk_field(dsCg["yield_loss_pct"].values); assert missCg.sum() == 0
out["C_with_DWDcal"] = pd.Series(rCg, index=CROPS)

# ---------------- remapping native CORDEX grids -> 0.11 deg grid (nearest valid native cell within 25 km)
def xyz(lat, lon):
    la, lo = np.deg2rad(lat), np.deg2rad(lon)
    return np.stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)], axis=-1)
EARTH_R = 6371.0
CHORD_25KM = 2 * np.sin(25.0 / EARTH_R / 2)
target_xyz = xyz(LAT.ravel(), LON.ravel())

def remap(native_field, nat_lat, nat_lon, nat_valid):
    """native_field (crop, ny, nx); nearest valid native cell (by great-circle distance) within 25 km."""
    ok = nat_valid.ravel().astype(bool)
    tree = cKDTree(xyz(nat_lat.ravel()[ok], nat_lon.ravel()[ok]))
    d, i = tree.query(target_xyz, k=1, distance_upper_bound=CHORD_25KM)
    hit = np.isfinite(d)
    res = np.full((native_field.shape[0], LAT.size), np.nan)
    flat = native_field.reshape(native_field.shape[0], -1)[:, ok]
    res[:, hit] = flat[:, i[hit]]
    return res.reshape(native_field.shape[0], *LAT.shape)

# validate the remap against the notebook's remapped baselines (figure_data_germany.nc)
fig = xr.open_dataset(R / "figure_data_germany.nc"); grid_check(fig)
fig_models = [str(m) for m in fig["model"].values]
print("figure_data models:", fig_models)
E3 = {}
for gm, rmod in MODELS:
    nat = xr.open_dataset(R / "cordex_baseline_2000_2024" / f"2000_2024__historical+rcp85__{gm}__{rmod}.nc")
    assert list(nat.crop.values) == CROPS
    Lnat = nat["yield_loss_pct"].values
    with np.errstate(all="ignore"):
        Lmean = np.nanmean(Lnat, axis=0) if Lnat.ndim == 4 else Lnat
    valid = nat["valid_mask"].values if "valid_mask" in nat else np.isfinite(Lmean).all(axis=0)
    mine = remap(Lmean, nat["lat"].values, nat["lon"].values, valid)
    label = [m for m in fig_models if gm in m and rmod in m]
    assert len(label) == 1, (gm, rmod, fig_models)
    ref = fig["baseline_2000_2024_mean_loss_pct"].sel(model=label[0]).values
    both = np.isfinite(mine) & np.isfinite(ref)
    print(f"remap check {gm}/{rmod}: max|diff|={np.nanmax(np.abs(mine[both]-ref[both])):.2e}, "
          f"nan mismatch={int((np.isfinite(mine) != np.isfinite(ref)).sum())}")
    rE3, missE3 = risk_field(ref)        # use the notebook's own remapped field
    E3[f"{gm}__{rmod}"] = pd.Series(rE3, index=CROPS)
    if missE3.sum():
        print("  E3 cells with value but no loss:", dict(zip(CROPS, missE3)))
    nat.close()

# cross-check E3 with risk_future_member.csv baseline_abs_loss_MEUR
fm = pd.read_csv(R / "risk" / "risk_future_member.csv")
fmb = fm.groupby(["gcm", "rcm", "crop"])["baseline_abs_loss_MEUR"].agg(["mean", "std"]).reset_index()
for gm, rmod in MODELS:
    s = fmb[(fmb.gcm == gm) & (fmb.rcm == rmod)].set_index("crop")["mean"].loc[CROPS]
    print(f"E3 vs risk_future_member baseline_abs_loss {gm}/{rmod}: max|diff| MEUR = "
          f"{np.max(np.abs(s.values - E3[f'{gm}__{rmod}'].values)):.4f}")

# ---------------- D: CLIMAAX default (CORDEX mean year, original algorithm, CLIMAAX calendar), remapped
D = {}
for gm, rmod in MODELS:
    nat = xr.open_dataset(R / "climaax_default_2000_2024" / f"climaax_default_2000_2024__{gm}__{rmod}.nc")
    assert list(nat.crop.values) == CROPS
    f = remap(nat["yield_loss_pct"].values.astype("float64"), nat["lat"].values, nat["lon"].values,
              nat["valid_mask"].values)
    rD, missD = risk_field(f)
    if missD.sum():
        print(f"  D {gm}/{rmod}: cells with value but no remapped loss:", dict(zip(CROPS, missD)))
    D[f"{gm}__{rmod}"] = pd.Series(rD, index=CROPS)
    nat.close()

E3df, Ddf = pd.DataFrame(E3), pd.DataFrame(D)
members = []
for cfg, df in (("E3", E3df), ("D", Ddf)):
    for mem in df.columns:
        for c in CROPS:
            members.append({"configuration": cfg, "gcm_rcm": mem, "crop": c, "revenue_at_risk_MEUR_per_yr": df.loc[c, mem]})
        members.append({"configuration": cfg, "gcm_rcm": mem, "crop": "all_8_crops",
                        "revenue_at_risk_MEUR_per_yr": df[mem].sum()})
members = pd.DataFrame(members)

# ---------------- summary table
tab = pd.DataFrame({"production_value_MEUR": expo.loc[CROPS, "production_value_MEUR"]})
tab["A_O_obs_DWDcal_daily"] = out["A_O"]
tab["B_E1_obs_CLIMAAXcal_daily"] = out["B_E1"]
tab["E2_obs_DWDcal_meanyear_sequential"] = out["E2_meanyear_DWDcal"]
tab["E2_obs_CLIMAAXcal_meanyear_sequential"] = out["E2_meanyear_CLIMAAXcal"]
tab["E3_cordex_DWDcal_daily_mean"] = E3df.mean(axis=1)
tab["E3_min"] = E3df.min(axis=1); tab["E3_max"] = E3df.max(axis=1)
tab["C_obs_CLIMAAXcal_meanyear_singleyear"] = out["C"]
tab["D_climaax_default_mean"] = Ddf.mean(axis=1)
tab["D_min"] = Ddf.min(axis=1); tab["D_max"] = Ddf.max(axis=1)
tot = tab.sum()
for col, df in (("E3", E3df), ("D", Ddf)):          # range of the national totals, not sum of crop ranges
    tot[f"{col}_min"] = df.sum().min(); tot[f"{col}_max"] = df.sum().max()
tab.loc["all_8_crops"] = tot
tab["calendar_B_minus_A"] = tab.B_E1_obs_CLIMAAXcal_daily - tab.A_O_obs_DWDcal_daily
tab["averaging_and_single_year_C_minus_B"] = tab.C_obs_CLIMAAXcal_meanyear_singleyear - tab.B_E1_obs_CLIMAAXcal_daily
tab["climate_model_D_minus_C"] = tab.D_climaax_default_mean - tab.C_obs_CLIMAAXcal_meanyear_singleyear
tab["total_D_minus_A"] = tab.D_climaax_default_mean - tab.A_O_obs_DWDcal_daily
tab["averaging_E2_minus_A"] = tab.E2_obs_DWDcal_meanyear_sequential - tab.A_O_obs_DWDcal_daily
tab["climate_input_E3_minus_A"] = tab.E3_cordex_DWDcal_daily_mean - tab.A_O_obs_DWDcal_daily
tab["D_over_A"] = tab.D_climaax_default_mean / tab.A_O_obs_DWDcal_daily
tab.index.name = "crop"
tab.round(3).to_csv(OUT / "revenue_at_risk_by_configuration.csv")
members.round(3).to_csv(OUT / "revenue_at_risk_by_configuration_members.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
print(tab.round(1).T.to_string())
print("\nC with DWD calendar (not part of the A-D chain):", round(out["C_with_DWDcal"].sum(), 1))
print(members[members.crop == "all_8_crops"].round(1).to_string())
# annual series for later use
pd.concat({k: v.set_index(["year", "crop"])["MEUR"] for k, v in annual.items()}, axis=1).to_csv(OUT / "annual_revenue_by_config_MEUR.csv")
