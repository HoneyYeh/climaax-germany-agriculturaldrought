"""District-level comparison of simulated losses with harmonised district yields (Duden et al., 2024), 2000-2021.

Yields: Final_data.csv of Duden, Nacke and Offermann (2024), OpenAgrar, doi:10.3220/DATA20231117103252-0
(397 districts, boundaries of 2020, outliers removed). Crops: winter wheat (ww), winter barley (wb), winter rape (wrape),
grain maize and silage maize (both compared with the maize loss), potatoes (potat_tot) and sugar beet (sugarbeet).
Sunflower and soybean are not in the data set.

District loss: mean of the 0.11 deg cell losses inside the district, weighted by cos(latitude) and by the number of
the cell's 5 x 5 sub-points that fall in the district (NUTS-3 2021 polygons of GISCO; file grid_cell_nuts3_2021.csv).
Only valid cells are used. Runs: O (DWD calendar), E1 (CLIMAAX calendar), E1b (DWD dates, CLIMAAX stage fractions).

Per district: linear trend of the yield over the years with data, anomaly = 100 (Y - trend) / trend; Pearson r and
Spearman rho between the district loss and the anomaly over the common years (at least 15). Per crop and run: median
and interquartile range of r and rho, share of districts with r < 0 and with r < 0 at p < 0.05, the pooled
(panel) r of all district-years with the loss expressed as departure from its district mean, and the same pooled r
weighted by the mean crop area of the district. Paired comparison of runs: median of the district differences in r
and the share of districts where O has the more negative r; Wilcoxon signed-rank p (districts are spatially
correlated, so this p is optimistic).

The three input files of the district data are made by build_district_inputs.py from the original files.

Usage:
  python analysis/district_validation.py results_germany <E1b NetCDF> <folder with duden_final_2000_2021_subset.csv,
         duden_districts.csv, grid_cell_nuts3_2021.csv> <out folder>
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr
from scipy import stats

R, E1B, DD, OUT = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4])
OUT.mkdir(parents=True, exist_ok=True)
YEARS = (2000, 2021)
MIN_YEARS = 15
PAIRS = [("wheat", "ww", "winter wheat"), ("barley", "wb", "winter barley"), ("rapeseed", "wrape", "winter rape"),
         ("maize", "grain_maize", "grain maize"), ("maize", "silage_maize", "silage maize"),
         ("potato", "potat_tot", "potatoes"), ("sugar_beet", "sugarbeet", "sugar beet")]
RUNS = {"O": R / "dwd_observed" / "dwd_germany_calendar_2000_2024.nc",
        "E1": R / "dwd_observed" / "dwd_climaax_original_2000_2024.nc", "E1b": E1B}

# ---------------- district weights of the grid cells
duden = pd.read_csv(DD / "duden_final_2000_2021_subset.csv", dtype={"district_no": str})
duden["district_no"] = duden.district_no.str.zfill(5)
districts = pd.read_csv(DD / "duden_districts.csv", dtype={"district_no": str})
cellmap = pd.read_csv(DD / "grid_cell_nuts3_2021.csv")
ref = xr.open_dataset(RUNS["O"])
valid = ref["valid_mask"].values.astype(bool)
ny, nx = valid.shape
coslat = np.cos(np.deg2rad(ref["lat"].values)).ravel()
cellmap = cellmap[cellmap.nuts_id.isin(districts.nuts_id)]
cellmap = cellmap[valid.ravel()[cellmap.cell.values]]
cellmap["w"] = cellmap.n_sub * coslat[cellmap.cell.values]
nuts2no = districts.set_index("nuts_id")["district_no"]
cellmap["district_no"] = cellmap.nuts_id.map(nuts2no)
missing = sorted(set(districts.district_no) - set(cellmap.district_no))
print(f"districts with valid cells: {cellmap.district_no.nunique()} of {len(districts)}; without: {len(missing)}")
D = sorted(cellmap.district_no.unique())
didx = {d: k for k, d in enumerate(D)}
Wm = np.zeros((len(D), ny * nx))                                   # district x cell weight matrix
Wm[cellmap.district_no.map(didx).values, cellmap.cell.values] = cellmap.w.values
Wm /= Wm.sum(axis=1, keepdims=True)

# ---------------- district losses per run, crop and year
loss_rows = []
dloss = {}
for run, path in RUNS.items():
    ds = xr.open_dataset(path)
    crops = list(ds.crop.values)
    L = ds["yield_loss_pct"].sel(year=slice(*YEARS)).values.astype("float64")   # year, crop, y, x
    yrs = ds["year"].sel(year=slice(*YEARS)).values
    for c in dict.fromkeys(p[0] for p in PAIRS):                         # fixed order: wheat, barley, ...
        j = crops.index(c)
        mat = np.full((len(D), len(yrs)), np.nan)
        for k, y in enumerate(yrs):
            f = L[k, j].ravel()
            if not np.isfinite(f[valid.ravel()]).all():
                continue                                                   # first year of a cross-year crop
            mat[:, k] = Wm @ np.nan_to_num(f)
        dloss[(run, c)] = pd.DataFrame(mat, index=D, columns=yrs)
        for d, row in dloss[(run, c)].iterrows():
            for y, v in row.items():
                if np.isfinite(v):
                    loss_rows.append({"run": run, "crop": c, "district_no": d, "year": int(y), "loss_pct": v})
pd.DataFrame(loss_rows).to_csv(OUT / "district_losses_O_E1_E1b_2000_2021.csv", index=False, float_format="%.4f")


def anomalies(s):
    s = s.dropna()
    if len(s) < MIN_YEARS:
        return None
    b, a = np.polyfit(s.index.values.astype(float), s.values, 1)
    trend = a + b * s.index.values
    if (trend <= 0).any():
        return None
    return 100 * (s - trend) / trend


# ---------------- per-district correlations
rows = []
area = duden[duden.measure == "area"].groupby(["var", "district_no"])["value"].mean()
for crop, var, label in PAIRS:
    y = duden[(duden["var"] == var) & (duden.measure == "yield")].pivot(index="district_no", columns="year", values="value")
    for d in D:
        if d not in y.index:
            continue
        an = anomalies(y.loc[d])
        if an is None:
            continue
        for run in RUNS:
            l = dloss[(run, crop)].loc[d].dropna()
            both = pd.concat([l.rename("L"), an.rename("A")], axis=1).dropna()
            if len(both) < MIN_YEARS:
                continue
            pr = stats.pearsonr(both.L, both.A); sr = stats.spearmanr(both.L, both.A)
            rows.append({"crop": crop, "duden_var": var, "yield_series": label, "run": run, "district_no": d,
                         "n_years": len(both), "pearson_r": pr.statistic, "pearson_p": pr.pvalue,
                         "spearman_rho": sr.statistic, "spearman_p": sr.pvalue,
                         "mean_crop_area_ha": area.get((var, d), np.nan),
                         "_L": both.L.values - both.L.values.mean(), "_A": both.A.values})
per = pd.DataFrame(rows)
per.drop(columns=["_L", "_A"]).to_csv(OUT / "district_validation_per_district.csv", index=False, float_format="%.4f")

# ---------------- summaries
summ = []
for (label, run), g in per.groupby(["yield_series", "run"], sort=False):
    Lp, Ap = np.concatenate(g._L.values), np.concatenate(g._A.values)
    w = np.concatenate([np.full(len(a), ar) for a, ar in zip(g._A.values, g.mean_crop_area_ha.values)])
    ok = np.isfinite(w) & (w > 0)
    wr = np.cov(Lp[ok], Ap[ok], aweights=w[ok])
    summ.append({"yield_series": label, "crop": g.crop.iloc[0], "run": run, "n_districts": len(g),
                 "district_years": len(Lp), "median_r": g.pearson_r.median(),
                 "r_q25": g.pearson_r.quantile(0.25), "r_q75": g.pearson_r.quantile(0.75),
                 "median_rho": g.spearman_rho.median(), "share_r_negative": (g.pearson_r < 0).mean(),
                 "share_r_negative_p05": ((g.pearson_r < 0) & (g.pearson_p < 0.05)).mean(),
                 "n_r_negative": int((g.pearson_r < 0).sum()),
                 "n_r_negative_p05": int(((g.pearson_r < 0) & (g.pearson_p < 0.05)).sum()),
                 "pooled_r": stats.pearsonr(Lp, Ap).statistic,
                 "pooled_r_area_weighted": wr[0, 1] / np.sqrt(wr[0, 0] * wr[1, 1])})
summ = pd.DataFrame(summ)
cmp_rows = []
for label in summ.yield_series.unique():
    for a, b in (("O", "E1"), ("O", "E1b"), ("E1b", "E1")):
        pa = per[(per.yield_series == label) & (per.run == a)].set_index("district_no").pearson_r
        pb = per[(per.yield_series == label) & (per.run == b)].set_index("district_no").pearson_r
        common = pa.index.intersection(pb.index)
        dlt = pa.loc[common] - pb.loc[common]
        nz = dlt[np.abs(dlt) > 1e-12]
        cmp_rows.append({"yield_series": label, "comparison": f"{a} vs {b}", "n_districts": len(common),
                         "median_difference_r": dlt.median(),
                         "share_more_negative_r_first": (dlt < 0).mean(),
                         "wilcoxon_p": stats.wilcoxon(nz).pvalue if len(nz) >= 10 else np.nan})
cmp_df = pd.DataFrame(cmp_rows)
summ.to_csv(OUT / "district_validation_summary.csv", index=False, float_format="%.4f")
cmp_df.to_csv(OUT / "district_validation_run_comparison.csv", index=False, float_format="%.4f")
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(summ.round(3).to_string(index=False)); print(cmp_df.round(3).to_string(index=False))
