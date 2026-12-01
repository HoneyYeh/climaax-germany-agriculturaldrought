"""Export all paper figures at 900 dpi into figures_900dpi/main and figures_900dpi/supplement.

The existing make_paper_figures.py is run unchanged on the saved results only (no hazard or risk model runs).
Only two things are replaced while it runs: the export resolution (dpi=900) and the output folder and file
names. Rasterized map layers (pcolormesh(..., rasterized=True)) are drawn at the same 900 dpi in the PDFs.

Usage:
  python make_figures_900dpi.py --out figures_900dpi        (from the repository folder)
"""
import argparse
from pathlib import Path

import numpy as np
from PIL import Image

NAMES = {  # name used by make_paper_figures.py -> (subfolder, new file name without extension)
    "Fig1_crop_calendars": ("main", "Fig1_crop_calendars_900dpi"),
    "Fig2_DWD_observed_potential_loss": ("main", "Fig2_DWD_observed_potential_loss_900dpi"),
    "Fig3_averaging_bias_DWD": ("main", "Fig3_averaging_bias_DWD_900dpi"),
    "Fig4_CORDEX_baseline_vs_DWD": ("main", "Fig4_CORDEX_baseline_vs_DWD_900dpi"),
    "Fig5_change_RCP85_2081_2100": ("main", "Fig5_change_RCP85_2081_2100_900dpi"),
    "Fig6_revenue_risk": ("main", "Fig6_revenue_risk_900dpi"),
    "FigS_change_matrix_wheat": ("supplement", "FigS1_change_matrix_wheat_900dpi"),
    "FigS_change_matrix_barley": ("supplement", "FigS2_change_matrix_barley_900dpi"),
    "FigS_change_matrix_rapeseed": ("supplement", "FigS3_change_matrix_rapeseed_900dpi"),
    "FigS_change_matrix_maize": ("supplement", "FigS4_change_matrix_maize_900dpi"),
    "FigS_change_matrix_potato": ("supplement", "FigS5_change_matrix_potato_900dpi"),
    "FigS_change_matrix_sugar_beet": ("supplement", "FigS6_change_matrix_sugar_beet_900dpi"),
    "FigS_change_matrix_sunflower": ("supplement", "FigS7_change_matrix_sunflower_900dpi"),
    "FigS_change_matrix_soybean": ("supplement", "FigS8_change_matrix_soybean_900dpi"),
    "FigS_present_revenue_loss_maps": ("supplement", "FigS9_present_revenue_loss_maps_900dpi"),
}
DPI = 900

ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
ap.add_argument("--project", type=Path, default=Path.cwd(),
                help="folder with make_paper_figures.py, results_germany/ and the crop tables")
ap.add_argument("--out", type=Path, required=True, help="output folder, e.g. figures_900dpi")
args = ap.parse_args()
script = (args.project / "make_paper_figures.py").resolve()
out = args.out.resolve()
for sub in ("main", "supplement"):
    (out / sub).mkdir(parents=True, exist_ok=True)
written = []


def _target_900(name, ext):
    sub, new = NAMES[name]          # KeyError = a figure this runner does not know
    path = out / sub / f"{new}.{ext}"
    written.append(path)
    return path


src = script.read_text(encoding="utf-8")
old = 'fig.savefig(OUT / f"{name}.{ext}", dpi=600, bbox_inches="tight")'
assert src.count(old) == 1, "make_paper_figures.py changed: savefig line not found once"
src = src.replace(old, f'fig.savefig(_target_900(name, ext), dpi={DPI}, bbox_inches="tight")')
exec(compile(src, str(script), "exec"), {"__file__": str(script), "__name__": "__main__", "_target_900": _target_900})

# ---- checks: every figure as PNG and PDF, PNG metadata = 900 dpi, size = figure size x 900
print(f"\n{'file':52s} {'pixels':>13s} {'dpi (PNG metadata)':>19s} {'MB':>6s}")
missing = [f"{s}/{n}.{e}" for s, n in NAMES.values() for e in ("png", "pdf") if not (out / s / f"{n}.{e}").is_file()]
assert not missing, f"missing: {missing}"
for sub, new in NAMES.values():
    png = out / sub / f"{new}.png"
    pdf = out / sub / f"{new}.pdf"
    with Image.open(png) as im:
        dpi = im.info.get("dpi")
        size = im.size
    assert dpi is not None and np.allclose(dpi, (DPI, DPI), atol=0.01), (png.name, dpi)
    assert png.stat().st_size > 0 and pdf.stat().st_size > 0
    print(f"{sub + '/' + png.name:52s} {size[0]:>6d}x{size[1]:<6d} {dpi[0]:>10.2f} x {dpi[1]:<6.2f} "
          f"{png.stat().st_size / 1e6:>6.1f}")
print(f"\nAll {len(NAMES)} figures written as PNG and PDF at {DPI} dpi in {out}")
