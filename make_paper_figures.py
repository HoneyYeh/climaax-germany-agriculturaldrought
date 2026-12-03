import math
from pathlib import Path
import os
import sys
# Started without "conda activate" (e.g. python.exe called directly, or a VS Code kernel that is not
# activated), Windows can pick up MKL/GDAL helper DLLs from other programs -> crash 0xc06d007f.
# Putting this environment's Library\bin first does what activation would do; harmless elsewhere.
_lib_bin = os.path.join(sys.prefix, "Library", "bin")
if os.name == "nt" and os.path.isdir(_lib_bin):
    os.environ["PATH"] = _lib_bin + os.pathsep + os.environ.get("PATH", "")
    os.add_dll_directory(_lib_bin)
    _gdal = os.path.join(sys.prefix, "Library", "share", "gdal")
    if os.path.isdir(_gdal):
        os.environ.setdefault("GDAL_DATA", _gdal)
import numpy as np
import pandas as pd
import xarray as xr
import warnings
import shapely, shapely.wkt
import matplotlib
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
# pyplot is not used: in some Jupyter set-ups it fails on import of IPython helpers (backend2gui).
from matplotlib.colors import BoundaryNorm, ListedColormap, LinearSegmentedColormap
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

# Run from the repository folder:   python make_paper_figures.py   (in a notebook: %run make_paper_figures.py)
try:
    PROJECT_ROOT = Path(__file__).resolve().parent
except NameError:
    PROJECT_ROOT = Path.cwd().resolve()
RESULTS_DIR = PROJECT_ROOT / "results_germany"          # <- RESULTS_DIR of the German-calendar run
OUT = RESULTS_DIR / "paper_figures"
F = {"figdata": RESULTS_DIR / "figure_data_germany.nc",
     "bias": RESULTS_DIR / "cordex_baseline_2000_2024" / "cordex_baseline_vs_dwd.csv",
     "risk_annual": RESULTS_DIR / "risk" / "risk_present_dwd_annual.csv",
     "risk_member": RESULTS_DIR / "risk" / "risk_future_member.csv",
     "risk_maps": RESULTS_DIR / "risk" / "risk_maps.nc",
     "table_climaax": PROJECT_ROOT / "crop_table.csv",
     "table_germany": PROJECT_ROOT / "crop_table_germany.csv"}
OUT.mkdir(parents=True, exist_ok=True)
matplotlib.rcParams.update({"font.size": 7, "axes.titlesize": 7, "axes.labelsize": 7, "legend.fontsize": 6.5,
                     "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "pdf.fonttype": 42, "ps.fonttype": 42,
                     "axes.linewidth": 0.5, "hatch.linewidth": 0.35, "hatch.color": "0.3",
                     "font.family": "DejaVu Sans"})
W2 = 7.1          # double-column width (in)
W1 = 3.5          # single-column width (in)
CROPS = ["wheat", "barley", "rapeseed", "maize", "potato", "sugar_beet", "sunflower", "soybean"]
LABEL = {"wheat": "Winter wheat", "barley": "Winter barley", "rapeseed": "Winter rapeseed", "maize": "Maize",
         "potato": "Potato", "sugar_beet": "Sugar beet", "sunflower": "Sunflower", "soybean": "Soybean"}
COLOR = {"wheat": "#c49a2c", "barley": "#e3c76b", "rapeseed": "#7d9a2e", "maize": "#d9762b",
         "potato": "#8c5a3c", "sugar_beet": "#b04a6f", "sunflower": "#f2b705", "soybean": "#5d8aa8"}
MODEL_SHORT = {"CNRM-CERFACS-CNRM-CM5|CNRM-ALADIN63": "CNRM-CM5 / ALADIN63",
               "CNRM-CERFACS-CNRM-CM5|KNMI-RACMO22E": "CNRM-CM5 / RACMO22E",
               "MPI-M-MPI-ESM-LR|SMHI-RCA4": "MPI-ESM-LR / RCA4",
               "NCC-NorESM1-M|GERICS-REMO2015": "NorESM1-M / REMO2015",
               "NCC-NorESM1-M|SMHI-RCA4": "NorESM1-M / RCA4"}
MODEL_COLOR = dict(zip(MODEL_SHORT, ["#1b9e77", "#66a61e", "#7570b3", "#e7298a", "#d95f02"]))


def subplots(nrows=1, ncols=1, figsize=(7.1, 3), gridspec_kw=None):
    fig = Figure(figsize=figsize)
    FigureCanvasAgg(fig)
    return fig, fig.subplots(nrows, ncols, gridspec_kw=gridspec_kw)


def text_overlaps(fig):
    """Titles/legends that overlap each other (checked on the final layout)."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    boxes = []
    for i, ax in enumerate(fig.axes):
        for t in (ax.title, ax._left_title, ax._right_title):
            if t.get_text():
                boxes.append((f"axes{i}:{t.get_text()[:25]!r}", t.get_window_extent(r)))
        if ax.get_legend() is not None:
            boxes.append((f"axes{i}:legend", ax.get_legend().get_window_extent(r)))
    for i, ax in enumerate(fig.axes):
        for t in (ax.xaxis.label, ax.yaxis.label):
            if t.get_text():
                boxes.append((f"axes{i}:label {t.get_text()[:25]!r}", t.get_window_extent(r)))
    clashes = [(a, b) for k, (a, ba) in enumerate(boxes) for b, bb in boxes[k + 1:] if ba.overlaps(bb)]
    fb = fig.bbox
    clashes += [(a, "figure edge") for a, ba in boxes if ba.x0 < fb.x0 - 1 or ba.x1 > fb.x1 + 1]
    return clashes


def save(fig, name):
    clash = text_overlaps(fig)
    if clash:
        print(f"  WARNING {name}: overlapping labels {clash[:3]}")
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=600, bbox_inches="tight")
    fig.clear()
    print("saved", name)


fd = xr.open_dataset(F["figdata"])
LON, LAT = fd["lon"].values, fd["lat"].values
VALID = fd["valid_mask"].values.astype(bool)
crop_index = {c: i for i, c in enumerate([str(c) for c in fd["crop"].values])}
outline = shapely.wkt.loads(str(fd["germany_outline_wkt"].values))
west, south, east, north = outline.bounds
ASPECT = 1 / math.cos(math.radians(0.5 * (south + north)))
NODATA = shapely.contains_xy(outline, LON, LAT) & ~VALID      # inside Germany but no valid soil/terrain data


def area_mean(field):
    w = np.where(VALID & np.isfinite(field), np.cos(np.deg2rad(LAT)), 0.0)
    return float(np.nansum(field * w) / w.sum())


def draw_outline(ax):
    geoms = getattr(outline, "geoms", [outline])
    for g in geoms:
        ax.plot(*g.exterior.xy, color="black", lw=0.45)


def nodata_layer(ax):
    if NODATA.any():
        ax.pcolormesh(LON, LAT, np.ma.masked_where(~NODATA, np.ones(LON.shape)), cmap=ListedColormap(["#9e9e9e"]),
                      shading="nearest", rasterized=True)


def map_axes(ax):
    ax.set_xlim(west - 0.15, east + 0.15); ax.set_ylim(south - 0.15, north + 0.15)
    ax.set_aspect(ASPECT); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)


PURD = LinearSegmentedColormap.from_list("purd_cut", matplotlib.colormaps.get_cmap("PuRd")(np.linspace(0.12, 1, 256)))


def crop_maps(fields, levels, cmap, extend, cbar_label, name, corner=None, hatch=None):
    fig, axes = subplots(2, 4, figsize=(W2, 4.6))
    cmap = PURD if cmap == "PuRd" else matplotlib.colormaps.get_cmap(cmap)
    norm = BoundaryNorm(levels, cmap.N, extend=extend)
    for k, crop in enumerate(CROPS):
        ax = axes.ravel()[k]
        f = np.where(VALID, fields[crop], np.nan)
        nodata_layer(ax)
        m = ax.pcolormesh(LON, LAT, np.ma.masked_invalid(f), cmap=cmap, norm=norm, shading="nearest", rasterized=True)
        if hatch is not None and np.any(hatch[crop]):
            ax.contourf(LON, LAT, hatch[crop].astype(float), levels=[0.5, 1.5], colors="none", hatches=["//////"])
        draw_outline(ax); map_axes(ax)
        extra = f"\n{corner[crop]}" if corner is not None else ""
        ax.set_title(f"({'abcdefgh'[k]}) {LABEL[crop]}{extra}", loc="left", pad=2)
    cb = fig.colorbar(m, ax=axes, orientation="horizontal", shrink=0.5, aspect=40, extend=extend, pad=0.02)
    cb.set_label(cbar_label); cb.ax.tick_params(width=0.4, length=2)
    save(fig, name)


# ---------------------------------------------------------------- Fig 1: crop calendars
base = pd.read_csv(F["table_climaax"]).set_index(["Crop", "Clim"])
ger = pd.read_csv(F["table_germany"]).set_index(["Crop", "Clim"])
NO_DWD_PHENOLOGY = {"potato", "soybean"}            # kept the CLIMAAX calendar (no DWD phenology series)
german = {c: (int(ger.loc[(c, 4), "Season start"]), int((ger.loc[(c, 4), "Season End"] - 1) % 365 + 1))
          for c in CROPS if c not in NO_DWD_PHENOLOGY}


def span(start, end):
    """Plot window: 1 Jul of the previous year (-184) ... 31 Dec; cross-year seasons start in the previous year."""
    return (start - 365, end) if end < start else (start, end)


fig, ax = subplots(figsize=(W2, 2.9))
for i, crop in enumerate(CROPS):
    y = len(CROPS) - 1 - i
    r = base.loc[(crop, 4)]
    s, e = int(r["Season start"]), int((r["Season End"] - 1) % 365 + 1)
    a, b = span(s, e)
    ax.barh(y + 0.19, b - a, left=a, height=0.32, color="0.75", edgecolor="0.4", lw=0.4)
    if crop in german:
        a, b = span(*german[crop])
        ax.barh(y - 0.19, b - a, left=a, height=0.32, color=COLOR[crop], edgecolor="0.2", lw=0.4)
    else:
        ax.barh(y - 0.19, b - a, left=a, height=0.32, color="white", edgecolor="0.4", lw=0.4, hatch="////")
months = pd.date_range("2022-07-01", "2023-12-01", freq="MS")
ticks = [(m - pd.Timestamp("2023-01-01")).days + 1 for m in months]
ax.set_xticks(ticks); ax.set_xticklabels([m.strftime("%b") for m in months])
ax.axvline(1, color="0.3", lw=0.5, ls=":")
ax.text(4, -0.62, "1 Jan", fontsize=6, va="bottom", ha="left", color="0.3")
ax.set_yticks(range(len(CROPS))); ax.set_yticklabels([LABEL[c] for c in CROPS[::-1]])
ax.set_xlim(-184, 365); ax.set_ylim(-0.7, len(CROPS) - 0.3)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
ax.legend(handles=[Patch(facecolor="0.75", edgecolor="0.4", label="CLIMAAX crop table (thermal zone 4)"),
                   Patch(facecolor="#c49a2c", edgecolor="0.2", label="DWD phenology, median 2000–2024"),
                   Patch(facecolor="white", edgecolor="0.4", hatch="////", label="no DWD phenology: CLIMAAX kept")],
          loc="lower left", bbox_to_anchor=(0, 1.03), ncol=3, frameon=False, borderaxespad=0)
ax.set_xlabel("Sowing to harvest (seasons crossing 1 January start in the previous year)")
save(fig, "Fig1_crop_calendars")

# ---------------------------------------------------------------- Fig 2: observed potential loss
dwd = {c: fd["dwd_mean_loss_pct"].values[crop_index[c]] for c in CROPS}
crop_maps(dwd, np.arange(0, 55, 5), "YlOrRd", "max",
          "Potential rainfed yield loss (%), observed DWD weather 2000–2024", "Fig2_DWD_observed_potential_loss",
          corner={c: f"{area_mean(dwd[c]):.1f}%" for c in CROPS})

# ---------------------------------------------------------------- Fig 3: averaging bias
clim = {c: fd["dwd_climatology_mean_loss_pct"].values[crop_index[c]] for c in CROPS}
bias = {c: dwd[c] - clim[c] for c in CROPS}
crop_maps(bias, np.arange(0, 22, 2), "PuRd", "max",
          "Actual daily weather minus repeated 365-day climatology (percentage points)\ngrey: no soil/terrain data",
          "Fig3_averaging_bias_DWD",
          corner={c: f"{area_mean(dwd[c]):.1f} vs {area_mean(clim[c]):.1f}%" for c in CROPS})

# ---------------------------------------------------------------- Fig 4: CORDEX baseline vs DWD
bv = pd.read_csv(F["bias"])
bv["model"] = bv.gcm + "|" + bv.rcm
fig, (a1, a2) = subplots(1, 2, figsize=(W2, 2.9), gridspec_kw={"width_ratios": [2.1, 1]})
for i, crop in enumerate(CROPS):
    sub = bv[bv.crop == crop]
    a1.scatter([i], sub.dwd_mean_loss_pct.iloc[:1], marker="D", s=22, color="black", zorder=3)
    for j, (mdl, col) in enumerate(MODEL_COLOR.items()):
        v = sub.loc[sub.model == mdl, "baseline_mean_loss_pct"]
        a1.scatter([i + (j - 2) * 0.09], v, s=10, color=col, zorder=2)
a1.set_xticks(range(len(CROPS))); a1.set_xticklabels([LABEL[c].replace("Winter ", "W. ") for c in CROPS], rotation=30, ha="right")
a1.set_ylabel("Mean potential loss 2000–2024 (%)"); a1.set_title("(a) Hazard: CORDEX baseline vs DWD", loc="left")
a1.grid(axis="y", lw=0.3, color="0.85"); a1.set_axisbelow(True)
for s in ("top", "right"):
    a1.spines[s].set_visible(False); a2.spines[s].set_visible(False)
clim_b = bv.drop_duplicates("model").set_index("model")
x = np.arange(len(MODEL_SHORT))
a2.bar(x - 0.18, clim_b.loc[list(MODEL_SHORT), "precip_bias_pct"], width=0.36, color="#4a7fb5", label="Precipitation")
a2.bar(x + 0.18, clim_b.loc[list(MODEL_SHORT), "et0_bias_pct"], width=0.36, color="#e08b3a", label="ET$_0$")
a2.axhline(0, color="black", lw=0.5)
a2.set_xticks(x); a2.set_xticklabels([MODEL_SHORT[m] for m in MODEL_SHORT], rotation=35, ha="right")
a2.set_ylabel("Bias vs DWD (%)"); a2.set_title("(b) Climate input bias", loc="left"); a2.legend(frameon=False)
handles = [Line2D([], [], marker="D", ls="", color="black", ms=4, label="O (DWD-driven)")] + \
          [Line2D([], [], marker="o", ls="", color=c, ms=3.5, label=MODEL_SHORT[m]) for m, c in MODEL_COLOR.items()]
a1.set_ylim(0, 58)
a1.legend(handles=handles, frameon=False, loc="upper left", ncol=2, columnspacing=0.8, handletextpad=0.2)
save(fig, "Fig4_CORDEX_baseline_vs_DWD")

# ---------------------------------------------------------------- Fig 5: future change (RCP8.5 2081-2100)
def change_fields(rcp, period):
    fut = fd["future_mean_loss_pct"].sel(rcp=rcp, period=period).values          # model, crop, y, x
    bas = fd["baseline_2000_2024_mean_loss_pct"].values
    d = fut - bas
    n = d.shape[0]
    agree = np.maximum((d > 0).sum(0), (d < 0).sum(0))
    with np.errstate(all="ignore"):
        import warnings; warnings.filterwarnings("ignore", message="Mean of empty slice")
        mean = np.nanmean(d, axis=0)
    low = (agree < math.ceil(0.8 * n)) & np.isfinite(mean) & VALID[None]
    return ({c: mean[crop_index[c]] for c in CROPS}, {c: low[crop_index[c]] for c in CROPS})


CH_LEVELS = np.arange(-16, 18, 2)
mean, low = change_fields("rcp85", "2081-2100")
crop_maps(mean, CH_LEVELS, "RdBu_r", "both",
          "Change in potential loss vs 2000–2024 (pp), RCP8.5 2081–2100\nhatched: fewer than 4 of 5 models agree on the sign",
          "Fig5_change_RCP85_2081_2100", corner={c: f"{area_mean(mean[c]):+.1f} pp" for c in CROPS}, hatch=low)

# ---------------------------------------------------------------- Fig 6: risk
ann = pd.read_csv(F["risk_annual"])
piv = ann.pivot(index="year", columns="crop", values="revenue_loss_MEUR").loc[2001:2024, CROPS] / 1000
mem = pd.read_csv(F["risk_member"])
tot = mem.groupby(["period", "rcp", "gcm", "rcm"]).extra_loss_vs_2000_2024_MEUR.sum().reset_index()
fig, (a1, a2) = subplots(1, 2, figsize=(W2, 2.8), gridspec_kw={"width_ratios": [1.75, 1]})
bottom = np.zeros(len(piv))
for crop in CROPS:
    a1.bar(piv.index, piv[crop], bottom=bottom, color=COLOR[crop], width=0.8, label=LABEL[crop], lw=0)
    bottom += piv[crop].fillna(0).values
a1.axhline(piv.sum(axis=1).mean(), color="black", lw=0.6, ls="--")
a1.text(2001, piv.sum(axis=1).mean() + 0.08, f"mean {piv.sum(axis=1).mean():.2f}", fontsize=6)
a1.set_ylabel("Revenue loss (bn EUR per year)"); a1.set_title("(a) Present day, observed DWD weather", loc="left")
a1.set_xlim(2000.3, 2024.7); a1.set_xticks([2002, 2006, 2010, 2014, 2018, 2022])
a1.legend(frameon=False, ncol=2, loc="upper left", fontsize=6)
periods = ["2025-2044", "2045-2064", "2081-2100"]
rcps = {"rcp26": ("RCP2.6", "#4a7fb5"), "rcp45": ("RCP4.5", "#e6a532"), "rcp85": ("RCP8.5", "#c0392b")}
for pi, per in enumerate(periods):
    for ri, (rcp, (lab, col)) in enumerate(rcps.items()):
        v = tot[(tot.period == per) & (tot.rcp == rcp)].extra_loss_vs_2000_2024_MEUR / 1000
        xpos = pi + (ri - 1) * 0.26
        a2.bar(xpos, v.mean(), width=0.24, color=col, alpha=0.85, label=lab if pi == 0 else None)
        a2.scatter(np.full(len(v), xpos), v, s=5, color="black", zorder=3, lw=0)
a2.axhline(0, color="black", lw=0.5)
a2.set_xticks(range(3)); a2.set_xticklabels(periods)
a2.set_ylabel("Extra loss vs 2000–2024 (bn EUR per year)"); a2.set_title("(b) Future, 5 CORDEX models", loc="left")
a2.legend(frameon=False, loc="upper left")
for ax in (a1, a2):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
save(fig, "Fig6_revenue_risk")

# ---------------------------------------------------------------- Supplement: change matrices per crop
for crop in CROPS:
    fig, axes = subplots(3, 3, figsize=(5.4, 6.4))
    norm = BoundaryNorm(CH_LEVELS, matplotlib.colormaps.get_cmap("RdBu_r").N, extend="both")
    for r, rcp in enumerate(["rcp26", "rcp45", "rcp85"]):
        for c, per in enumerate(periods):
            m_, l_ = change_fields(rcp, per)
            ax = axes[r, c]
            f = np.where(VALID, m_[crop], np.nan)
            nodata_layer(ax)
            mm = ax.pcolormesh(LON, LAT, np.ma.masked_invalid(f), cmap="RdBu_r", norm=norm, shading="nearest", rasterized=True)
            if np.any(l_[crop]):
                ax.contourf(LON, LAT, l_[crop].astype(float), levels=[0.5, 1.5], colors="none", hatches=["//////"])
            draw_outline(ax); map_axes(ax)
            ax.set_title(f"({'abcdefghi'[3*r+c]}) {rcps[rcp][0]}, {per.replace('-', '–')}\n{area_mean(m_[crop]):+.1f} pp",
                         loc="left", pad=2)
    cb = fig.colorbar(mm, ax=axes, orientation="horizontal", shrink=0.6, aspect=40, extend="both", pad=0.02)
    cb.set_label(f"{LABEL[crop]}: change in potential loss vs 2000–2024 (pp)")
    save(fig, f"FigS_change_matrix_{crop}")

# ---------------------------------------------------------------- Supplement: present expected revenue loss
# MapSPAM pixels (1/12 deg) were summed into 0.11 deg cells, so a cell holds 1 or 2 pixel rows/columns (striping).
# For display, cells are summed into 3 x 3 blocks (0.33 deg ~ 4 x 4 MapSPAM pixels), which removes the striping.
rm = xr.open_dataset(F["risk_maps"])
B = 3
ny, nx = LON.shape
py, px = (-ny) % B, (-nx) % B


def blocks(a, how):
    a = np.pad(a, ((0, py), (0, px)), constant_values=np.nan)
    a = a.reshape(a.shape[0] // B, B, a.shape[1] // B, B)
    return np.nansum(a, axis=(1, 3)) if how == "sum" else np.nanmean(a, axis=(1, 3))


with warnings.catch_warnings():
    warnings.filterwarnings("ignore", message="Mean of empty slice")
    BLON, BLAT = blocks(LON.astype(float), "mean"), blocks(LAT.astype(float), "mean")
    BVALID = blocks(VALID.astype(float), "sum") > 0
fig, axes = subplots(2, 4, figsize=(W2, 5.0))
for k, crop in enumerate(CROPS):
    ax = axes.ravel()[k]
    f = np.where(VALID, rm["present_expected_loss_kEUR"].sel(crop=crop).values, np.nan) / 1000.0   # M EUR
    fb = np.where(BVALID, blocks(f, "sum"), np.nan)
    fb = np.where(fb > 0, fb, np.nan)
    vmax = np.nanpercentile(fb, 98)
    m = ax.pcolormesh(BLON, BLAT, np.ma.masked_invalid(fb), cmap="Reds", vmin=0, vmax=vmax, shading="nearest", rasterized=True)
    draw_outline(ax); map_axes(ax)
    total = rm["present_expected_loss_kEUR"].sel(crop=crop).values[VALID].sum() / 1e6
    ax.set_title(f"({'abcdefgh'[k]}) {LABEL[crop]}\n{total:.2f} bn EUR per year", loc="left", pad=2)
    cb = fig.colorbar(m, ax=ax, orientation="horizontal", shrink=0.85, pad=0.01, extend="max")
    cb.ax.tick_params(labelsize=5.5, width=0.4, length=2)
fig.supxlabel("Expected annual revenue loss, observed DWD weather 2000–2024 (million EUR per 0.33° block)", fontsize=7)
save(fig, "FigS_present_revenue_loss_maps")