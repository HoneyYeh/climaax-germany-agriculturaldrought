"""Yield comparison (Table 3 of the paper): correlation of the simulated annual national potential loss
(O and E1) with detrended Eurostat yield anomalies, and Williams' t test for O vs E1.
Usage (from the repository folder; the last file is written by revenue_comparison.py):
  python analysis/yield_comparison.py results_germany results_germany/risk analysis/eurostat_apro_cpsh1_DE.json results_germany/risk/annual_revenue_by_config_MEUR.csv
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

R = Path(sys.argv[1]); OUT = Path(sys.argv[2]); EUROSTAT = Path(sys.argv[3]); ANNUAL_EUR = Path(sys.argv[4])
CROPS = ["wheat", "barley", "rapeseed", "maize", "potato", "sugar_beet", "sunflower", "soybean"]
CODE = {"wheat": "C1111", "barley": "C1310", "rapeseed": "I1110", "maize": "C1500", "potato": "R1000",
        "sugar_beet": "R2000", "sunflower": "I1120", "soybean": "I1130"}
LABEL = {"C1111": "Common winter wheat and spelt", "C1310": "Winter barley", "I1110": "Rape and turnip rape seeds",
         "C1500": "Grain maize and corn-cob-mix", "R1000": "Potatoes (including seed potatoes)",
         "R2000": "Sugar beet (excluding seed)", "I1120": "Sunflower seed", "I1130": "Soya"}
YEARS = np.arange(2000, 2025)

es = json.load(open(EUROSTAT))["data"]
obs = {}
for c in CROPS:
    d = es[CODE[c]]
    ar = np.array([np.nan if v is None else v for v in d["AR"]], float)[:25]
    pr = np.array([np.nan if v is None else v for v in d["HPRD"]], float)[:25]
    obs[c] = pd.Series(pr / ar, index=YEARS)           # t/ha = 1000 t / 1000 ha; equals published YLD 2010-2024

def anomalies(y):
    y = y.dropna()
    slope, intercept = np.polyfit(y.index.values.astype(float), y.values, 1)
    trend = intercept + slope * y.index.values
    return 100 * (y - trend) / trend, slope

def williams_t(r12, r13, r23, n):
    """Williams (1959) t for H0: r12 == r13 (dependent, overlapping; Steiger 1980, Eq. 7). df = n-3."""
    detR = 1 - r12**2 - r13**2 - r23**2 + 2 * r12 * r13 * r23
    rbar = (r12 + r13) / 2
    t = (r12 - r13) * np.sqrt((n - 1) * (1 + r23) /
                              (2 * (n - 1) / (n - 3) * detR + rbar**2 * (1 - r23)**3))
    p = 2 * stats.t.sf(abs(t), n - 3)
    return t, p

ann = pd.read_csv(R / "dwd_observed" / "dwd_annual_crop_summary.csv")
eur = pd.read_csv(ANNUAL_EUR)                                         # MEUR by year/crop per configuration
value = pd.read_csv(R / "risk" / "risk_exposure_germany.csv").set_index("crop")["production_value_MEUR"]

rows = []
for c in CROPS:
    anom, slope = anomalies(obs[c])
    sims = {}
    for variant, cfg in (("germany_calendar", "A_O"), ("climaax_original", "B_E1")):
        s = ann[(ann.variant == variant) & (ann.crop == c)].set_index("year")["area_weighted_mean_loss_pct"]
        sims[("area", variant)] = s
        p = eur[eur.crop == c].set_index("year")[cfg] / value[c] * 100   # production-weighted loss (%)
        sims[("production", variant)] = p
    for weighting in ("area", "production"):
        sO, sE = sims[(weighting, "germany_calendar")], sims[(weighting, "climaax_original")]
        for variant, label in (("germany_calendar", "O"), ("climaax_original", "E1")):
            s = sims[(weighting, variant)]
            df = pd.concat([s.rename("loss"), anom.rename("anom")], axis=1).dropna()
            n = len(df)
            pr = stats.pearsonr(df.loss, df.anom); sr = stats.spearmanr(df.loss, df.anom)
            row = {"crop": c, "eurostat_code": CODE[c], "eurostat_item": LABEL[CODE[c]],
                   "configuration": label, "crop_calendar": "DWD phenology" if label == "O" else "CLIMAAX table",
                   "national_loss_weighting": "area (cos lat)" if weighting == "area" else "MapSPAM rainfed production value",
                   "years": f"{df.index.min()}-{df.index.max()}", "n_years": n,
                   "obs_yield_trend_t_ha_per_yr": slope,
                   "pearson_r": pr.statistic, "pearson_p": pr.pvalue,
                   "spearman_rho": sr.statistic, "spearman_p": sr.pvalue}
            if label == "E1":
                both = pd.concat([sO.rename("O"), sE.rename("E1"), anom.rename("anom")], axis=1).dropna()
                same = np.allclose(both.O, both.E1)
                if same:
                    row["williams_t_O_vs_E1"] = np.nan; row["williams_p_O_vs_E1"] = np.nan
                    row["note"] = "same calendar in O and E1 (CLIMAAX dates kept)"
                else:
                    r12 = stats.pearsonr(both.anom, both.O).statistic
                    r13 = stats.pearsonr(both.anom, both.E1).statistic
                    r23 = stats.pearsonr(both.O, both.E1).statistic
                    t, p = williams_t(r12, r13, r23, len(both))
                    row["williams_t_O_vs_E1"] = t; row["williams_p_O_vs_E1"] = p
                    row["note"] = "years common to O and E1" if len(both) != n else ""
            rows.append(row)
res = pd.DataFrame(rows)
note = ("Observed yield = harvested production in EU standard humidity / area (apro_cpsh1, DE); identical to the "
        "published YLD_HUMD_EU_T_HA where available (2010-2024). Anomaly = 100*(Y - linear trend)/trend. "
        "Negative r: more simulated loss in years with lower observed yield.")
res.to_csv(OUT / "validation_vs_eurostat_yields.csv", index=False, float_format="%.4f")
(OUT / "validation_vs_eurostat_yields_README.txt").write_text(note + "\n")
pd.set_option("display.width", 250)
print(res[["crop", "configuration", "national_loss_weighting", "n_years", "pearson_r", "pearson_p", "spearman_rho",
           "spearman_p", "williams_t_O_vs_E1", "williams_p_O_vs_E1"]].round(3).to_string())
# anomalies of key drought years
an = pd.DataFrame({c: anomalies(obs[c])[0] for c in CROPS})
print(an.loc[[2003, 2018, 2019, 2022, 2023]].round(1).to_string())
an.round(3).to_csv(OUT / "eurostat_yield_anomalies_pct.csv")
