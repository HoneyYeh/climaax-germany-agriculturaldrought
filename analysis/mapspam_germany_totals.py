"""National totals of MapSPAM 2020 V2r2 production and physical area for Germany, by technology
(A = all, I = irrigated, R = rainfed), for the eight crops of the paper.
Reads the global CSV archives of IFPRI (2026) without unpacking them.
Usage:
  python analysis/mapspam_germany_totals.py <folder with spam2020V2r2_global_production.csv.zip and
         spam2020V2r2_global_physical_area.csv.zip> <out.csv>
"""
import sys, zipfile
from pathlib import Path
import pandas as pd

SRC, OUT = Path(sys.argv[1]), Path(sys.argv[2])
CROPS = {"whea": "wheat", "maiz": "maize", "barl": "barley", "pota": "potato", "soyb": "soybean",
         "sunf": "sunflower", "rape": "rapeseed", "sugb": "sugar_beet"}
rows = []
for var, zname, prefix in (("production_t", "spam2020V2r2_global_production.csv.zip",
                            "spam2020V2r2_global_production/spam2020V2r2_global_P_T"),
                           ("physical_area_ha", "spam2020V2r2_global_physical_area.csv.zip",
                            "spam2020V2r2_global_physical_area/spam2020V2r2_global_A_T")):
    with zipfile.ZipFile(SRC / zname) as z:
        for tech in "AIR":
            total = None
            with z.open(prefix + tech + ".csv") as f:
                for chunk in pd.read_csv(f, usecols=["FIPS0", *CROPS], chunksize=500_000):
                    s = chunk.loc[chunk.FIPS0 == "GM", list(CROPS)].sum()
                    total = s if total is None else total + s
            for code, crop in CROPS.items():
                rows.append({"crop": crop, "variable": var, "technology": tech, "value": total[code]})
res = pd.DataFrame(rows).pivot_table(index="crop", columns=["variable", "technology"], values="value")
res.columns = [f"{v}_{t}" for v, t in res.columns]
res.to_csv(OUT, float_format="%.1f")
print(res.round(0).to_string())
