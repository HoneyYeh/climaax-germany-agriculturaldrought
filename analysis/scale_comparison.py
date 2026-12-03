"""Scale of the simulated year-to-year losses against detrended Eurostat yields (Table 3, Table S3).

For each crop and run (O, E1, E1b) over the years with both a simulated national loss L and an observed yield:
  * Pearson r and Spearman rho between L and the yield anomaly A (% of the linear trend),
  * SD ratio = SD(L) / SD(A)  (both in %; 95 % bootstrap interval, years resampled in pairs),
  * OLS slope of A on L (% yield anomaly per percentage point of simulated loss, with 95 % interval);
    a slope of -1 would mean that the simulated and the observed year-to-year changes have the same size,
  * the 2018 values of L and A,
  * Williams' t test of r(O) against r(E1b).
National L is the cos(latitude)-weighted mean over the valid cells (paper convention) and, as a check, the
mean weighted by the production value of the cells (MapSPAM rainfed production x price).

Usage (from the repository folder):
  python analysis/scale_comparison.py results_germany analysis/eurostat_apro_cpsh1_DE.json \
         results_germany/dwd_observed/dwd_germany_dates_climaax_fractions_2000_2024.nc results_germany/risk
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr
from scipy import stats

R, EUROSTAT, E1B_NC, OUT = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4])
OUT.mkdir(parents=True, exist_ok=True)
CROPS = ["wheat", "maize", "rapeseed", "barley", "potato", "sugar_beet", "sunflower", "soybean"]
CODE = {"wheat": "C1111", "barley": "C1310", "rapeseed": "I1110", "maize": "C1500", "potato": "R1000",
        "sugar_beet": "R2000", "sunflower": "I1120", "soybean": "I1130"}
YEARS = np.arange(2000, 2025)
NBOOT, SEED = 10000, 20261203

# ---------------- observed yields and anomalies (same as yield_comparison.py)
es = json.load(open(EUROSTAT))["data"]
def anomalies(y):
    y = y.dropna()
    slope, intercept = np.polyfit(y.index.values.astype(float), y.values, 1)
    trend = intercept + slope * y.index.values
    return 100 * (y - trend) / trend
anom = {}
for c in CROPS:
    d = es[CODE[c]]
    ar = np.array([np.nan if v is None else v for v in d["AR"]], float)[:25]
    pr = np.array([np.nan if v is None else v for v in d["HPRD"]], float)[:25]
    anom[c] = anomalies(pd.Series(pr / ar, index=YEARS))
prev = pd.read_csv(R / "risk" / "eurostat_yield_anomalies_pct.csv", index_col=0)
for c in CROPS:
    assert np.allclose(prev[c].dropna().values, anom[c].values, atol=1e-3), c

# ---------------- exposure value per cell (EUR), same grid as the DWD runs
rm = xr.open_dataset(R / "risk" / "risk_maps.nc")
assert list(rm.crop.values) == CROPS
prices = pd.read_csv(R / "risk" / "risk_prices_used.csv").set_index("crop")["price_eur_per_t"]
V = np.nan_to_num(rm["production_t"].values.astype("float64")) * prices.loc[CROPS].values[:, None, None]

def national_series(path):
    """Annual national loss per crop: cos(lat)-weighted and production-value-weighted, complete years only."""
    ds = xr.open_dataset(path)
    assert list(ds.crop.values) == CROPS
    assert np.allclose(ds["lat"].values, rm["lat"].values) and np.allclose(ds["lon"].values, rm["lon"].values)
    valid = ds["valid_mask"].values.astype(bool)
    w = np.cos(np.deg2rad(ds["lat"].values))[valid]
    L = ds["yield_loss_pct"].values.astype("float64")
    area, value = {}, {}
    for j, c in enumerate(CROPS):
        a, v = {}, {}
        for k, y in enumerate(ds["year"].values):
            f = L[k, j][valid]
            if np.isfinite(f).all():
                a[int(y)] = np.sum(w * f) / np.sum(w)
                vv = V[j][valid]
                v[int(y)] = np.sum(vv * f) / np.sum(vv)
        area[c], value[c] = pd.Series(a), pd.Series(v)
    ds.close()
    return area, value

DW = R / "dwd_observed"
runs = {"O": DW / "dwd_germany_calendar_2000_2024.nc", "E1": DW / "dwd_climaax_original_2000_2024.nc", "E1b": E1B_NC}
series = {k: national_series(p) for k, p in runs.items()}

# checks against the saved annual summaries
ann = pd.read_csv(DW / "dwd_annual_crop_summary.csv")
eur = pd.read_csv(R / "risk" / "annual_revenue_by_config_MEUR.csv").set_index(["year", "crop"])
total_value = V.sum(axis=(1, 2))
for run, variant, cfg in (("O", "germany_calendar", "A_O"), ("E1", "climaax_original", "B_E1")):
    for j, c in enumerate(CROPS):
        s = ann[(ann.variant == variant) & (ann.crop == c)].set_index("year")["area_weighted_mean_loss_pct"].dropna()
        mine = series[run][0][c]
        assert list(s.index) == list(mine.index) and np.allclose(s.values, mine.values, atol=1e-3), (run, c)
        e = eur[cfg].xs(c, level="crop").dropna() / total_value[j] * 1e8
        assert np.allclose(e.values, series[run][1][c].loc[e.index].values, atol=1e-6), (run, c)
print("area- and value-weighted national series reproduce the saved annual files for O and E1")

def williams_t(r12, r13, r23, n):
    detR = 1 - r12**2 - r13**2 - r23**2 + 2 * r12 * r13 * r23
    rbar = (r12 + r13) / 2
    t = (r12 - r13) * np.sqrt((n - 1) * (1 + r23) / (2 * (n - 1) / (n - 3) * detR + rbar**2 * (1 - r23)**3))
    return t, 2 * stats.t.sf(abs(t), n - 3)

rng = np.random.default_rng(SEED)
rows = []
for c in CROPS:
    for wname, widx in (("area (cos lat)", 0), ("production value", 1)):
        for run in ("O", "E1", "E1b"):
            L = series[run][widx][c]
            df = pd.concat([L.rename("L"), anom[c].rename("A")], axis=1).dropna()
            n = len(df)
            x, y = df.L.values, df.A.values
            lr = stats.linregress(x, y)
            tcrit = stats.t.ppf(0.975, n - 2)
            sd_ratio = x.std(ddof=1) / y.std(ddof=1)
            idx = rng.integers(0, n, size=(NBOOT, n))
            bs = x[idx].std(axis=1, ddof=1) / y[idx].std(axis=1, ddof=1)
            row = {"crop": c, "national_weighting": wname, "run": run, "years": f"{df.index.min()}-{df.index.max()}",
                   "n_years": n, "pearson_r": stats.pearsonr(x, y).statistic, "pearson_p": stats.pearsonr(x, y).pvalue,
                   "spearman_rho": stats.spearmanr(x, y).statistic, "spearman_p": stats.spearmanr(x, y).pvalue,
                   "mean_loss_pct": x.mean(), "sd_loss_pct": x.std(ddof=1), "sd_yield_anomaly_pct": y.std(ddof=1),
                   "sd_ratio": sd_ratio, "sd_ratio_ci95_low": np.percentile(bs, 2.5),
                   "sd_ratio_ci95_high": np.percentile(bs, 97.5),
                   "ols_slope_anomaly_on_loss": lr.slope, "ols_slope_ci95_low": lr.slope - tcrit * lr.stderr,
                   "ols_slope_ci95_high": lr.slope + tcrit * lr.stderr,
                   "loss_2018_pct": df.L.get(2018, np.nan), "loss_2018_minus_mean_pp": df.L.get(2018, np.nan) - x.mean(),
                   "yield_anomaly_2018_pct": df.A.get(2018, np.nan)}
            if run != "O":
                both = pd.concat([series["O"][widx][c].rename("O"), L.rename("X"), anom[c].rename("A")], axis=1).dropna()
                if np.allclose(both.O, both.X):
                    row["williams_t_vs_O"], row["williams_p_vs_O"] = np.nan, np.nan
                else:
                    t, p = williams_t(stats.pearsonr(both.A, both.O).statistic, stats.pearsonr(both.A, both.X).statistic,
                                      stats.pearsonr(both.O, both.X).statistic, len(both))
                    row["williams_t_vs_O"], row["williams_p_vs_O"] = t, p
            rows.append(row)
res = pd.DataFrame(rows)
res.to_csv(OUT / "scale_comparison_vs_eurostat.csv", index=False, float_format="%.4f")

pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
cols = ["crop", "run", "n_years", "pearson_r", "pearson_p", "spearman_rho", "sd_ratio", "sd_ratio_ci95_low",
        "sd_ratio_ci95_high", "ols_slope_anomaly_on_loss", "ols_slope_ci95_low", "ols_slope_ci95_high",
        "loss_2018_pct", "loss_2018_minus_mean_pp", "yield_anomaly_2018_pct", "williams_p_vs_O"]
for w in ("area (cos lat)", "production value"):
    print(f"\n=== national weighting: {w}")
    print(res[res.national_weighting == w][cols].round(3).to_string(index=False))
