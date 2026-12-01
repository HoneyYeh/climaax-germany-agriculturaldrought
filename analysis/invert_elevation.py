"""Recover the GMTED2010 cell elevations used by the DWD runs from the saved annual ET0 sums.
z enters FAO-56 ET0 only through pressure and clear-sky radiation; the saved annual_et0_mm of the
O run (25 years) is matched with the notebook's own fao56_et0. GMTED values are whole metres.
Only needed as a fallback for soil_awc_test.py when the GMTED2010 raster is not available.
Usage (from the repository folder):  python analysis/invert_elevation.py . analysis/dwd_elev_recovered.npy
"""
import sys
from pathlib import Path
import numpy as np, xarray as xr
sys.path.insert(0, str(Path(__file__).parent))
from nbdefs import load_model

WP = Path(sys.argv[1]); OUTF = Path(sys.argv[2])
ns = load_model(WP / "Germany_CLIMAAX_Agricultural_Drought_Hazard.ipynb", WP / "crop_table_germany.csv")
fao56_et0 = ns["fao56_et0"]
RG = WP / "results_germany"
ds = xr.open_dataset(RG / "dwd_observed" / "dwd_germany_calendar_2000_2024.nc")
valid = ds["valid_mask"].values.astype(bool)
latrad = np.deg2rad(ds["lat"].values)[valid]
target = ds["annual_et0_mm"].values[:, valid]          # (25, ncell) float32
years = ds["year"].values
FDIR = RG / "dwd_observed" / "gridded_forcing" / "039a0d09d363"

def load_year(y):
    with np.load(FDIR / f"forcing_{y}.npz") as z:
        return {k: z[k][:, valid] for k in ("tmax", "tmin", "precip", "wind2", "rh", "rad")}

def annual_et0(dat, zgrid):
    """zgrid (nz, ncell) float32 -> annual ET0 (nz, ncell), accumulated like run_annual_case."""
    tot = np.zeros(zgrid.shape, dtype="float64")
    for d in range(365):
        e0 = fao56_et0(dat["tmax"][d], dat["tmin"][d], dat["rh"][d], dat["wind2"][d], latrad, zgrid, dat["rad"][d], d + 1)
        tot += e0
    return tot.astype("float32")

ncell = valid.sum()
cal_years = [2003, 2012, 2021]
data = {y: load_year(y) for y in cal_years}
tidx = {y: int(np.where(years == y)[0][0]) for y in cal_years}
coarse = np.arange(-40, 3001, 20, dtype="float32")
err = np.zeros((len(coarse), ncell))
for y in cal_years:
    s = annual_et0(data[y], np.broadcast_to(coarse[:, None], (len(coarse), ncell)).astype("float32"))
    err += (s.astype("float64") - target[tidx[y]][None, :]) ** 2
best = coarse[np.argmin(err, axis=0)]
# integer refinement within +-30 m of the coarse optimum
offs = np.arange(-30, 31, dtype="float32")
cand = (best[None, :] + offs[:, None]).astype("float32")
err2 = np.zeros(cand.shape)
for y in cal_years:
    s = annual_et0(data[y], cand)
    err2 += (s.astype("float64") - target[tidx[y]][None, :]) ** 2
z = cand[np.argmin(err2, axis=0), np.arange(ncell)]
edge = (np.argmin(err2, axis=0) == 0) | (np.argmin(err2, axis=0) == len(offs) - 1)
print("cells at refinement edge:", int(edge.sum()))
# verify with all 25 years
maxdiff = 0.0
for k, y in enumerate(years):
    s = annual_et0(load_year(int(y)), z[None, :].astype("float32"))[0]
    maxdiff = max(maxdiff, float(np.max(np.abs(s - target[k]))))
print(f"max |annual ET0 reproduced - saved| over 25 years and {ncell} cells: {maxdiff:.4f} mm")
print("elevation range of recovered z (m):", float(z.min()), float(z.max()), " median", float(np.median(z)))
elev = np.full(valid.shape, np.nan, dtype="float32"); elev[valid] = z
np.save(OUTF, elev)
