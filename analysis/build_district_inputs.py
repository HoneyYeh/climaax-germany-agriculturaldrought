"""Inputs of the district comparison (district_validation.py), built from the original files.

Reads
  Final_data.csv of Duden, Nacke and Offermann (2023), "Crop yields and area in Germany from 1979 to 2021 at a
      harmonized district-level", OpenAgrar, https://doi.org/10.3220/DATA20231117103252-0 (CC BY 4.0; described in
      Duden et al., 2024, Sci. Data 11, 95);
  NUTS_RG_03M_2021_4326_LEVL_3.geojson of Eurostat GISCO (NUTS 2021, level 3, 1:3 million, EPSG:4326),
      https://gisco-services.ec.europa.eu/distribution/v2/nuts/geojson/NUTS_RG_03M_2021_4326_LEVL_3.geojson;
  the NetCDF file of run O (results_germany/dwd_observed/dwd_germany_calendar_2000_2024.nc) for the 0.11 deg grid.

Writes, in <out folder>,
  duden_districts.csv               district_no, nuts_id, district: the 397 districts of Final_data.csv;
  duden_final_2000_2021_subset.csv  district_no, var, measure, year, value: the rows of Final_data.csv for 2000-2021
                                    with the yields and areas of winter wheat (ww), winter barley (wb), winter rape
                                    (wrape), grain maize, silage maize, potatoes (potat_tot) and sugar beet (sugarbeet),
                                    and the arable land (ArabLand, area). Values as published; the authors set the
                                    value of outliers to NA;
  grid_cell_nuts3_2021.csv          cell, centre_nuts, nuts_id, n_sub: for every cell of the O grid with at least one
                                    sub-point in Germany (cell = row * n_columns + column), the NUTS-3 region that
                                    contains the cell centre (empty if none) and, for each German NUTS-3 region, the
                                    number of the cell's 5 x 5 sub-points inside it. The sub-points lie at -0.4, -0.2,
                                    0, 0.2 and 0.4 grid spacings from the centre in latitude and longitude; a point
                                    on a region boundary counts for no region (shapely contains_xy).

Usage (from the repository folder):
  python analysis/build_district_inputs.py data/district/Final_data.csv \
         data/district/NUTS_RG_03M_2021_4326_LEVL_3.geojson \
         results_germany/dwd_observed/dwd_germany_calendar_2000_2024.nc analysis/district_data
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import shapely
import xarray as xr
from shapely.geometry import shape

RAW, GEOJSON, O_NC, OUT = (Path(a) for a in sys.argv[1:5])
OUT.mkdir(parents=True, exist_ok=True)
YEARS = (2000, 2021)
CROPS = ["ww", "wb", "wrape", "grain_maize", "silage_maize", "potat_tot", "sugarbeet"]
BLOCKS = [(v, "yield") for v in CROPS] + [(v, "area") for v in CROPS] + [("ArabLand", "area")]
N_SUB = 5

# ---------------- district list and yield subset
raw = pd.read_csv(RAW, dtype={"district_no": str})
need = {"district_no", "district", "nuts_id", "year", "var", "measure", "value", "outlier"}
assert need <= set(raw.columns), f"unexpected columns in {RAW}: {list(raw.columns)}"
districts = raw[["district_no", "nuts_id", "district"]].drop_duplicates().sort_values("district_no")
assert districts.district_no.is_unique and districts.nuts_id.is_unique, "district number, NUTS code and name must match one to one"
districts.to_csv(OUT / "duden_districts.csv", index=False)

order = {b: k for k, b in enumerate(BLOCKS)}
sub = raw[raw.year.between(*YEARS)].copy()
sub["block"] = [order.get(b, -1) for b in zip(sub["var"], sub["measure"])]
sub = sub[sub.block >= 0].sort_values(["district_no", "block", "year"], kind="stable")
sub[["district_no", "var", "measure", "year", "value"]].to_csv(OUT / "duden_final_2000_2021_subset.csv", index=False)

# ---------------- NUTS-3 regions of the grid cells
features = [f for f in json.load(open(GEOJSON, encoding="utf-8"))["features"]
            if f["properties"]["CNTR_CODE"] == "DE" and f["properties"]["LEVL_CODE"] == 3]
ds = xr.open_dataset(O_NC)
lat, lon = ds["lat"].values, ds["lon"].values
assert np.allclose(lat, lat[:, :1]) and np.allclose(lon, lon[:1, :]), "the O grid must be a regular lat-lon grid"
la, lo = lat[:, 0], lon[0, :]
ny, nx = len(la), len(lo)
dy, dx = np.median(np.diff(la)), np.median(np.diff(lo))
off = (np.arange(N_SUB) + 0.5) / N_SUB - 0.5                      # -0.4, -0.2, 0, 0.2, 0.4
row, col = np.meshgrid(np.arange(ny), np.arange(nx), indexing="ij")
cy, cx = la[row].ravel(), lo[col].ravel()                         # cell centres, cell = row * nx + col
oy, ox = np.meshgrid(off * dy, off * dx, indexing="ij")
sy = (cy[:, None] + oy.ravel()[None, :]).ravel()                   # sub-points, N_SUB * N_SUB per cell
sx = (cx[:, None] + ox.ravel()[None, :]).ravel()

centre = np.full(ny * nx, "", dtype=object)
counts = {}
for f in features:
    g = shape(f["geometry"])
    shapely.prepare(g)
    centre[shapely.contains_xy(g, cx, cy)] = f["properties"]["NUTS_ID"]
    inside = shapely.contains_xy(g, sx, sy).reshape(ny * nx, N_SUB * N_SUB)
    n, first = inside.sum(axis=1), inside.argmax(axis=1)
    for c in np.nonzero(n)[0]:
        counts.setdefault(int(c), []).append((int(first[c]), f["properties"]["NUTS_ID"], int(n[c])))
# rows sorted by cell; within a cell, regions in the order of their first sub-point (south to north, west to east)
rows = [(c, centre[c], nuts, n) for c in sorted(counts) for _, nuts, n in sorted(counts[c])]
grid = pd.DataFrame(rows, columns=["cell", "centre_nuts", "nuts_id", "n_sub"])
grid.to_csv(OUT / "grid_cell_nuts3_2021.csv", index=False)

missing = sorted(set(districts.nuts_id) - set(grid.nuts_id))
print(f"districts: {len(districts)}; subset rows: {len(sub)} ({YEARS[0]}-{YEARS[1]}); German NUTS-3 regions: "
      f"{len(features)}; cells with sub-points in Germany: {grid.cell.nunique()}; districts without a cell: {len(missing)}")
