"""Load model functions, unchanged, from the hazard notebook (Germany_CLIMAAX_Agricultural_Drought_Hazard.ipynb),
so that the analyses use exactly the code of the notebook."""
import ast, json
import numpy as np, pandas as pd


def _code_cells(notebook):
    return ["".join(c["source"]) for c in json.load(open(notebook, encoding="utf-8"))["cells"] if c["cell_type"] == "code"]


def load_model(notebook, crop_table_path):
    cells = _code_cells(notebook)
    ns = {"np": np, "pd": pd,
          "CROPS": ["wheat", "maize", "rapeseed", "barley", "potato", "sugar_beet", "sunflower", "soybean"],
          "ALBEDO": 0.23, "OFF_SEASON_KC_MODE": "kc_initial"}
    for marker in ("def fao56_et0", "def run_annual_case"):
        hits = [c for c in cells if marker in c]
        assert len(hits) == 1, marker
        tree = ast.parse(hits[0])
        tree.body = [n for n in tree.body if isinstance(n, ast.FunctionDef)]
        exec(compile(tree, "<notebook>", "exec"), ns)
    ns["crop_table"] = pd.read_csv(crop_table_path, index_col=["Crop", "Clim"]).sort_index()
    return ns


def load_function(notebook, name, ns):
    """Execute one function definition from the notebook (unchanged) into namespace ns and return it."""
    hits = [c for c in _code_cells(notebook) if f"def {name}(" in c]
    assert len(hits) == 1, f"def {name}( found in {len(hits)} code cells"
    tree = ast.parse(hits[0])
    tree.body = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == name]
    exec(compile(tree, "<notebook>", "exec"), ns)
    return ns[name]
