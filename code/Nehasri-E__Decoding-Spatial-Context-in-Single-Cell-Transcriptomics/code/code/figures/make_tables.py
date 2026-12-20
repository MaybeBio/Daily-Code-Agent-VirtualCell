"""LaTeX tables for Final_Report.tex, written straight from the result files (no hand-typed numbers,
except the fine-tuned Nicheformer score 0.102, which was printed by the Colab fine-tune run and is not in a CSV; see README).

tables/tab_main.tex      Table 1  main benchmark, k = 30, all cells, three datasets
tables/tab_more.tex      Table 2  readers, fine-tuning, mapping, second mouse, distance, niches, +neighbours
tables/tab_appendix.tex  Table 3  robustness: k, radius, subclass labels, +neighbours on all datasets
Run from code/ after build_results.py:  python figures/make_tables.py
"""
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[1]          # code/
R = ROOT / "results"
HERE = ROOT / "figures" / "output"
T = HERE / "tables"; T.mkdir(parents=True, exist_ok=True)
M = pd.read_csv(HERE / "results_master.csv"); M["dataset"] = M.dataset.str.strip()
COL = {"Novae": "pos", "STAGATE": "pos", "GraphST": "pos", "BANKSY": "pos", "scVI": "base", "PCA": "base",
       "Nicheformer": "fm", "UCE": "fm", "CellPLM": "fm", "Geneformer": "fm", "scGPT": "fm", "scGPT-spatial": "fm"}
NAME = {"BANKSY": r"BANKSY ($\lambda{=}0.8$)"}


def f3(v):
    return "---" if v is None or pd.isna(v) else f"{v:.3f}".lstrip("0").replace("-0.", "-.")


def f2(v):
    return "---" if v is None or pd.isna(v) else f"{v:.2f}".lstrip("0")


def name(m):
    n = NAME.get(m, m)
    return rf"\textcolor{{{COL[m]}}}{{{n}}}" if m in COL else n


def wavg(f, col, key="method", n="n", filt=None):
    d = pd.read_csv(f)
    if filt is not None:
        d = d[filt(d)]
    d = d.assign(p=d[n] * d[col])
    g = d.groupby(key).agg(p=("p", "sum"), n=(n, "sum"))
    return (g.p / g.n).to_dict()


def get(ds, m, col):
    r = M[(M.dataset == ds) & (M.method == m)]
    return r[col].iloc[0] if len(r) else np.nan


# ---------------------------------------------------------------- Table 1
order = [["Novae", "STAGATE", "GraphST", "BANKSY"], ["scVI", "PCA"],
         ["Nicheformer", "UCE", "CellPLM", "Geneformer", "scGPT", "scGPT-spatial"],
         ["Positive control", "Type-only oracle", "Random same-type", "Random"]]
lines = []
for grp in order:
    for m in grp:
        c = [name(m)]
        c += [f3(get("MERFISH", m, "js")), f2(get("MERFISH", m, "same_type")), f3(get("MERFISH", m, "real_nbr")),
              f3(get("MERFISH", m, "within_js")), f2(get("MERFISH", m, "covet"))]
        for ds in ("Xenium", "CosMx"):
            c += [f3(get(ds, m, "js")), f3(get(ds, m, "within_js")), f2(get(ds, m, "covet"))]
        lines.append(" & ".join(c) + r" \\")
    lines.append(r"\midrule")
lines = lines[:-1]
(T / "tab_main.tex").write_text("\n".join(lines) + "\n")

# ---------------------------------------------------------------- Table 2
rd = pd.read_csv(R / "a3_reader" / "a3_3seeds_summary.csv").set_index("method")["mean"]
uce = []
for s in (0, 1, 2):
    d = pd.read_csv(R / "a3_reader_uce" / f"seed{s}" / "summary_k30.csv") if (R / "a3_reader_uce" / f"seed{s}" / "summary_k30.csv").exists() else None
    if d is not None:
        uce.append(d[(d.section == "all test") & (d.method == "UCE + MLP head")].js_mean.iloc[0])
rx = pd.read_csv(R / "reader_xen_cosmx" / "reader_3seeds_summary.csv")
v2 = []
for s in (0, 1, 2):
    d = pd.read_csv(R / f"new_models/scgpt_cosmx_v2/reader/cosmx_seed{s}/summary_k30.csv"); v2.append(d[d.section == "all test"])
v2 = pd.concat(v2).groupby("method").js_mean.mean()
lin = pd.read_csv(R / "finetune" / "linear_reader" / "summary_k30.csv"); lin = lin[lin.section == "all test"].set_index("method").js_mean
ts = pd.read_csv(R / "extra_tests2" / "merfish" / "two_section.csv").set_index("method").js
tm = pd.read_csv(R / "two_mouse" / "mapping" / "two_mouse.csv"); tm = tm[tm.kind == "plain"]
tmn = pd.read_csv(R / "two_mouse" / "mapping_nf" / "two_mouse.csv"); tmn = tmn[tmn.kind == "plain"]
tmx = pd.concat([tm, tmn]).drop_duplicates(["query", "method"])
tmx = tmx.assign(p=tmx.n * tmx.js).groupby("method").agg(p=("p", "sum"), n=("n", "sum")); tmx = tmx.p / tmx.n
m3 = wavg(R / "two_mouse" / "core_mouse3_nf" / "within_type.csv", "js_within_type")
dist = wavg(R / "extra_tests3" / "merfish" / "lookalike_distance.csv", "dist_ratio")
nm = pd.read_csv(R / "new_models" / "summary.csv"); nm = nm[nm.dataset == "merfish"].drop_duplicates("method").set_index("method")
niche = pd.read_csv(R / "extra_tests3" / "merfish" / "niche_prediction_dim30.csv").set_index("method").acc
nbr = wavg(R / "extra_tests2" / "merfish" / "neighbours_added.csv", "within_js")


def rng(vals):
    vals = [v for v in vals if not pd.isna(v)]
    return f"{f3(min(vals))}--{f3(max(vals))}" if vals else "---"


def rng2(vals):
    return f"{f2(min(vals))}--{f2(max(vals))}"


xr = rx[rx.ds == "xenium"].set_index("method")["mean"]; cr = rx[rx.ds == "cosmx"].set_index("method")["mean"]
FT_NF = 0.102   # fine-tuned Nicheformer + linear head, MERFISH test sections 1-2 (Colab run log; not in a CSV)
rows = [
    ("Linear reader, JS $\\downarrow$", lin["scVI + linear head"], lin["PCA + linear head"], lin["Nicheformer + linear head"],
     "---", "---", f"{f3(lin['Type-average oracle'])} (type avg.)"),
    ("MLP reader, JS $\\downarrow$", rd["scVI + MLP head"], rd["PCA + MLP head"], rd["Nicheformer + MLP head"],
     rng([np.mean(uce), rd["scGPT-spatial + MLP head"], rd["CellPLM + MLP head"], rd["scGPT + MLP head"]]),
     f"{f3(rd['Novae + MLP head'])} (Novae)", f"{f3(rd['Type-average oracle'])} (type avg.)"),
    ("\\quad Xenium", xr["scVI + MLP head"], xr["PCA + MLP head"], xr["Nicheformer + MLP head"],
     rng([xr["UCE + MLP head"], xr["scGPT + MLP head"], xr["scGPT-spatial + MLP head"]]),
     f"{f3(xr['BANKSY-0.8 + MLP head'])} (BANKSY)", f"{f3(xr['Type-average oracle'])} (type avg.)"),
    ("\\quad CosMx", cr["scVI + MLP head"], cr["PCA + MLP head"], cr["Nicheformer + MLP head"],
     rng([cr["UCE + MLP head"], v2["scGPT + MLP head"], v2["scGPT-spatial + MLP head"]]),
     f"{f3(cr['BANKSY-0.8 + MLP head'])} (BANKSY)", f"{f3(cr['Type-average oracle'])} (type avg.)"),
    ("Fine-tuned + linear head, JS $\\downarrow$", None, None, FT_NF, "---", "---", f"{f3(lin['Type-average oracle'])} (type avg.)"),
    ("Section-to-section mapping, JS $\\downarrow$", ts["scVI"], ts["PCA-HVG"], ts["Nicheformer"],
     rng([ts["UCE"], ts["CellPLM"], ts["scGPT"], ts["scGPT-spatial"]]), f"{f3(ts['Novae'])} (Novae)",
     f"{f3(ts['Type-average oracle'])} (type avg.)"),
    ("Mouse-to-mouse mapping, JS $\\downarrow$", tmx["scVI"], tmx["PCA-HVG"], tmx["Nicheformer"], "---", "---",
     f"{f3(tmx['Type-average oracle'])} (type avg.)"),
    ("Second mouse, within-type JS $\\downarrow$", m3["scVI"], m3["PCA-HVG"], m3["Nicheformer"], "---", "---",
     f"{f3(m3['Random same-type'])} (rand.\\ same type)"),
    ("Tissue-distance ratio $\\downarrow$", dist["scVI"], dist["PCA-HVG"], dist["Nicheformer"],
     rng([dist["UCE"], dist["CellPLM"], dist["scGPT"], dist["scGPT-spatial"], nm.loc["Geneformer", "distance_ratio"]]),
     f"{f3(dist['BANKSY-0.8'])} (BANKSY)", "1 (rand.\\ same type)"),
    ("Niche accuracy, 30-d $\\uparrow$", niche["scVI"], niche["PCA-HVG"], niche["Nicheformer"],
     rng([niche["UCE"], niche["CellPLM"], niche["scGPT"], niche["scGPT-spatial"], nm.loc["Geneformer", "niche_acc_30d"]]),
     f"{f3(nm.loc['GraphST', 'niche_acc_30d'])} (GraphST)", f"{f3(niche['Type-only (most common niche of the type)'])} (type only)"),
    ("Within-type JS, +nbr $\\downarrow$", nbr["scVI + neighbours"], nbr["PCA-HVG + neighbours"],
     nbr["Nicheformer + neighbours"],
     rng([nbr["UCE + neighbours"], nbr["CellPLM + neighbours"], nbr["scGPT + neighbours"], nbr["scGPT-spatial + neighbours"],
          nm.loc["Geneformer", "within_js_plus_nbrs"]]),
     f"{f3(nbr['BANKSY-0.8'])} (BANKSY)", f"{f3(nbr['Random same-type'])} (rand.\\ same type)"),
]
out = []
for lab, a, b, c, d, e, f in rows:
    out.append(" & ".join([lab, f3(a), f3(b), f3(c), d, e, f]) + r" \\")
(T / "tab_more.tex").write_text("\n".join(out) + "\n")

# ---------------------------------------------------------------- Table 3
kr = pd.read_csv(R / "extra_tests" / "k_robust.csv")
kr_new = []
for tag in ("gf_stagate", "graphst_novae_cellplm"):
    for ds in ("merfish",):
        f = R / "new_models" / tag / ds / "extra1" / "within_type_k.csv"
        d = pd.read_csv(f); d = d.assign(p=d.n * d.js_within_type).groupby(["method", "k"]).agg(p=("p", "sum"), n=("n", "sum"))
        kr_new.append((d.p / d.n).unstack())
kr_new = pd.concat(kr_new); kr_new = kr_new[~kr_new.index.duplicated()]
km = kr[kr.dataset == "merfish"].set_index("method")
rad = wavg(R / "extra_tests2" / "merfish" / "radius_within.csv", "within_js_radius")
for tag in ("gf_stagate", "graphst_novae_cellplm"):
    rad.update({k: v for k, v in wavg(R / "new_models" / tag / "merfish" / "extra2" / "radius_within.csv", "within_js_radius").items() if k not in rad})
sub = wavg(R / "core_subclass" / "within_type.csv", "js_within_type")
sub.update({k: v for k, v in wavg(R / "a4_banksy_subclass" / "within_type.csv", "js_within_type").items() if k not in sub})
nb = {ds: wavg(R / "extra_tests2" / ds / "neighbours_added.csv", "within_js") for ds in ("merfish", "xenium", "cosmx")}
nb["cosmx"].update(wavg(R / "new_models/scgpt_cosmx_v2/cosmx/extra2/neighbours_added.csv", "within_js",
                        filt=lambda d: d.method.str.startswith("scGPT")))   # raw-count rerun supersedes old scGPT
for tag in ("gf_stagate", "graphst_novae_cellplm"):
    for ds in ("merfish", "xenium", "cosmx"):
        f = R / "new_models" / tag / ds / "extra2" / "neighbours_added.csv"
        if f.exists():
            nb[ds].update({k: v for k, v in wavg(f, "within_js").items() if k not in nb[ds]})
code = {"PCA": "PCA-HVG", "BANKSY": "BANKSY-0.8"}
# Table 3 is written transposed (settings as rows, methods as columns) so it fits on the last content page.
ORDER = ["scVI", "PCA", "Nicheformer", "UCE", "CellPLM", "Geneformer", "scGPT", "scGPT-spatial", "Novae", "STAGATE", "GraphST", "BANKSY",
         "Nearest same-type on tissue", "Random same-type"]
SHORT = {"Nicheformer": "NF", "CellPLM": "CPLM", "Geneformer": "GF", "scGPT-spatial": "scGPT-sp", "STAGATE": "STAG.",
         "GraphST": "GraphST", "BANKSY": "BANKSY", "Nearest same-type on tissue": "Near.", "Random same-type": "Rand."}
cols = {}
for m in ORDER:
    c = code.get(m, m)
    if c in km.index:
        k10, k30, k50 = km.loc[c, "10"], km.loc[c, "30"], km.loc[c, "50"]
    elif c in kr_new.index:
        k10, k30, k50 = kr_new.loc[c, 10], kr_new.loc[c, 30], kr_new.loc[c, 50]
    else:
        k10 = k30 = k50 = np.nan
    plus = [nb[ds].get(c + " + neighbours", np.nan) for ds in ("merfish", "xenium", "cosmx")]
    cols[m] = [k10, k30, k50, rad.get(c, np.nan), sub.get(c, np.nan)] + plus
def head(m):
    sm = SHORT.get(m, m)
    return rf"\textcolor{{{COL[m]}}}{{{sm}}}" if m in COL else sm
out = [" & ".join(["Setting"] + [head(m) for m in ORDER]) + r" \\", r"\midrule"]
labels = ["$k=10$", "$k=30$ (main)", "$k=50$", "Fixed radius", "120 subclasses", "+nbr, MERFISH", "+nbr, Xenium", "+nbr, CosMx"]
for r, lab in enumerate(labels):
    out.append(" & ".join([lab] + [f3(cols[m][r]) for m in ORDER]) + r" \\")
(T / "tab_appendix.tex").write_text("\n".join(out) + "\n")
for f in ("tab_main.tex", "tab_more.tex", "tab_appendix.tex"):
    print("=====", f); print((T / f).read_text())
