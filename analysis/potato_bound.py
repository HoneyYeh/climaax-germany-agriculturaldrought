"""Bound for the potato revenue at risk if the rainfed share of potato area is that of 2022 statistics.

BZL (n.d.) and the Agrarstrukturerhebung 2023 report that 44 % of the German potato area was irrigated in 2022
(56 % rainfed). In MapSPAM 2020 (IFPRI, 2026) the rainfed class holds 87.2 % of the potato physical area and
84.1 % of the potato production. The rainfed potato exposure V_potato is scaled by one national factor k:

  k_equal_yield = 0.56 / s_R,prod
      rainfed and irrigated fields have the same yield, so 56 % of the area gives 56 % of the production;
  k_mapspam_yield = [0.56 Y_R / (0.56 Y_R + 0.44 Y_I)] / s_R,prod
      irrigated fields keep the MapSPAM yield ratio Y_I / Y_R; the national production is unchanged.

s_R,prod is MapSPAM's rainfed share of potato production and Y_R, Y_I the MapSPAM rainfed and irrigated yields
(production / physical area). The scaled potato revenue at risk is k times the value of experiment O, because the
factor is the same in every cell. Writes potato_irrigation_bound.csv.
Usage:
  python analysis/potato_bound.py results_germany results_germany/risk/mapspam2020_germany_totals_by_technology.csv <out folder>
"""
import sys
from pathlib import Path
import pandas as pd

R, TOT, OUT = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
IRRIGATED_AREA_SHARE_2022 = 0.44          # BZL (n.d.): 44 % of the potato area irrigated in 2022
t = pd.read_csv(TOT, index_col="crop").loc["potato"]
s_r_prod = t.production_t_R / t.production_t_A
s_r_area = t.physical_area_ha_R / t.physical_area_ha_A
y_r = t.production_t_R / t.physical_area_ha_R
y_i = t.production_t_I / t.physical_area_ha_I
rain = 1 - IRRIGATED_AREA_SHARE_2022
k_equal = rain / s_r_prod
k_ratio = (rain * y_r / (rain * y_r + IRRIGATED_AREA_SHARE_2022 * y_i)) / s_r_prod
rev = pd.read_csv(R / "risk" / "revenue_at_risk_by_configuration.csv", index_col="crop")["A_O_obs_DWDcal_daily"]
pot, tot = rev.loc["potato"], rev.loc["all_8_crops"]
rows = []
for name, k in (("equal yields", k_equal), ("MapSPAM yield ratio", k_ratio)):
    rows.append({"assumption": name, "mapspam_rainfed_share_of_production": s_r_prod,
                 "mapspam_rainfed_share_of_area": s_r_area, "mapspam_yield_irrigated_over_rainfed": y_i / y_r,
                 "rainfed_area_share_2022": rain, "scaling_factor_k": k,
                 "potato_revenue_at_risk_O_MEUR": pot, "potato_scaled_MEUR": k * pot,
                 "change_MEUR": (k - 1) * pot, "total_8_crops_O_MEUR": tot, "total_scaled_MEUR": tot + (k - 1) * pot})
res = pd.DataFrame(rows)
res.to_csv(OUT / "potato_irrigation_bound.csv", index=False, float_format="%.4f")
print(res.round(3).T.to_string())
