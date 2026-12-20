"""Collect every number used in the final report straight from the saved result files.

Writes figures/output/results_master.csv (one row per dataset x method: plain JS, same-type share,
real-neighbour share, within-type JS, COVET, each with the per-section range and an
approximate 95% interval of the cell-weighted mean) and prints a compact table.

Run from code/:  python figures/build_results.py
"""
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[1]          # code/
R = ROOT / "results"
OUT = ROOT / "figures" / "output"; OUT.mkdir(parents=True, exist_ok=True)

# (dataset, source folder, methods to take from it). Later sources never overwrite earlier ones,
# except where a newer run supersedes an older one (CosMx scGPT: raw-count rerun, scgpt_cosmx_v2).
SRC = {
    "MERFISH": [
        (R / "core_class", None),
        (R / "a4_banksy_class", ["BANKSY-0.8"]),
        (R / "new_models/gf_stagate/merfish/core", ["Geneformer", "STAGATE"]),
        (R / "new_models/graphst_novae_cellplm/merfish/core", ["GraphST"]),
    ],
    "Xenium": [
        (R / "xenium_core_class", None),
        (R / "new_models/gf_stagate/xenium/core", ["Geneformer", "STAGATE"]),
        (R / "new_models/graphst_novae_cellplm/xenium/core", ["GraphST", "Novae", "CellPLM"]),
    ],
    "CosMx": [
        (R / "new_models/scgpt_cosmx_v2/cosmx/core", ["scGPT", "scGPT-spatial"]),   # supersedes cosmx_core_class scGPT
        (R / "cosmx_core_class", None),
        (R / "new_models/gf_stagate/cosmx/core", ["Geneformer", "STAGATE"]),
        (R / "new_models/graphst_novae_cellplm/cosmx/core", ["GraphST", "Novae", "CellPLM"]),
    ],
}
# COVET runs: (dataset, folder with one sub-folder per model). Xenium/CosMx use 15,000 random query cells.
COVET = {
    "MERFISH": [R / "a5_score_fixed", R / "new_models/gf_stagate/merfish", R / "new_models/graphst_novae_cellplm/merfish"],
    "Xenium": [R / "xenium_covet", R / "new_models/gf_stagate/xenium", R / "new_models/graphst_novae_cellplm/xenium"],
    "CosMx": [R / "new_models/scgpt_cosmx_v2/cosmx", R / "cosmx_covet", R / "new_models/gf_stagate/cosmx",
              R / "new_models/graphst_novae_cellplm/cosmx"],
}
SKIP = ("(64-d)", "BANKSY-0.2")
RENAME = {"PCA-HVG": "PCA", "Oracle (type only)": "Type-only oracle", "BANKSY-0.8": "BANKSY"}


def wmean(v, w):
    return float(np.average(v, weights=w))


def wci(lo, hi, w):
    """approx. 95% CI of a cell-weighted mean of independent section means"""
    w = np.asarray(w, float) / np.sum(w)
    se = (np.asarray(hi) - np.asarray(lo)) / 3.92
    return float(np.sqrt(np.sum((w * se) ** 2)) * 1.96)


rows = {}
for ds, srcs in SRC.items():
    for folder, take in srcs:
        main = pd.read_csv(folder / "main_k30.csv")
        sweep = pd.read_csv(folder / "k_sweep.csv"); sweep = sweep[sweep.k == 30]
        within = pd.read_csv(folder / "within_type.csv")
        for m in main.method.unique():
            if any(s in m for s in SKIP) or (take is not None and m not in take):
                continue
            name = RENAME.get(m, m)
            if (ds, name) in rows:
                continue
            g = main[main.method == m]; s = sweep[sweep.method == m]
            r = dict(dataset=ds, method=name, kind=g.kind.iloc[0], n_cells=int(g.n.sum()), source=str(folder.relative_to(ROOT)),
                     js=wmean(g.js_mean, g.n), js_min=g.js_mean.min(), js_max=g.js_mean.max(),
                     js_ci=wci(s.js_lo, s.js_hi, s.n) if len(s) == len(g) else np.nan,
                     same_type=wmean(g.same_type_share, g.n),
                     real_nbr=wmean(g.sns_mean, g.n) if g.sns_mean.notna().all() else np.nan)
            wm = within[within.method == m]
            if len(wm):
                r.update(within_js=wmean(wm.js_within_type, wm.n), w_min=wm.js_within_type.min(),
                         w_max=wm.js_within_type.max(), w_ci=wci(wm.lo, wm.hi, wm.n))
            rows[(ds, name)] = r
        for m, name in [("Random same-type", "Random same-type"), ("Nearest same-type on tissue", "Nearest same-type on tissue")]:
            wm = within[within.method == m]
            if len(wm) and (ds, name) not in rows:
                rows[(ds, name)] = dict(dataset=ds, method=name, kind="control", source=str(folder.relative_to(ROOT)),
                                        within_js=wmean(wm.js_within_type, wm.n), w_min=wm.js_within_type.min(),
                                        w_max=wm.js_within_type.max(), w_ci=wci(wm.lo, wm.hi, wm.n))

# COVET (k = 30; weighted by query cells)
for ds, folders in COVET.items():
    for base in folders:
        for f in sorted(base.glob("*/summary_by_k.csv")):
            d = pd.read_csv(f); d = d[(d.k == 30) & ~d.section.astype(str).str.startswith("ALL")]
            model = f.parent.name.replace("covet_", "")
            for m in d.method.unique():
                if m not in (model, "Positive control", "Random", "Oracle (type only)"):
                    continue
                name = RENAME.get(m, m)
                if (ds, name) not in rows or "covet" in rows[(ds, name)]:
                    continue
                g = d[d.method == m]
                rows[(ds, name)]["covet"] = wmean(g.covet_mean, g.n_index_cells)
                rows[(ds, name)]["covet_cells"] = int(g.n_index_cells.sum())

df = pd.DataFrame(rows.values())
df.to_csv(OUT / "results_master.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 200)
print(df[["dataset", "method", "n_cells", "js", "js_ci", "same_type", "real_nbr", "within_js", "w_ci", "w_min", "w_max",
          "covet", "covet_cells"]].round(4).to_string(index=False))
