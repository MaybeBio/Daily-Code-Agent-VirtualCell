"""Figures for Final_Report.tex, drawn only from saved result files.

fig_main.pdf   plain and within-type JS for every method on the three datasets
               (marker = cell-weighted mean over sections, bar = range over the three sections)
fig_checks.pdf (a) blur control, (b) spike-in sensitivity, (c) paired equivalence with scVI (95% bootstrap CI)

One colour per kind of method, used in every figure and table of the report:
  foundation models (genes only)  #eb6834   classical baselines  #2a78d6
  position-aware methods          #1baf7a   controls             #6f6e69
Run from code/ after build_results.py:  python figures/make_figures.py
"""
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[1]          # code/
R = ROOT / "results"
HERE = ROOT / "figures" / "output"
FIG = HERE / "figs"; FIG.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.5, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "pdf.fonttype": 42})

C = {"fm": "#eb6834", "base": "#2a78d6", "pos": "#1baf7a", "ctrl": "#6f6e69"}
GROUP = {"Novae": "pos", "STAGATE": "pos", "GraphST": "pos", "BANKSY": "pos",
         "scVI": "base", "PCA": "base",
         "Nicheformer": "fm", "UCE": "fm", "CellPLM": "fm", "Geneformer": "fm", "scGPT": "fm", "scGPT-spatial": "fm",
         "Positive control": "ctrl", "Nearest same-type on tissue": "ctrl", "Type-only oracle": "ctrl",
         "Random same-type": "ctrl", "Random": "ctrl"}
ORDER = list(GROUP)
LABEL = {"Nearest same-type on tissue": "Nearest same-type (tissue)", "BANKSY": "BANKSY ($\\lambda$=0.8)"}
DS = [("MERFISH", "o", "MERFISH mouse brain"), ("Xenium", "s", "Xenium breast"), ("CosMx", "^", "CosMx lung")]
OFF = {"MERFISH": -0.24, "Xenium": 0.0, "CosMx": 0.24}


def clean(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(axis="x", color="#e4e3de", lw=0.5); ax.set_axisbelow(True)


# ------------------------------------------------------------------ Figure 2: main result
M = pd.read_csv(HERE / "results_master.csv")
M["dataset"] = M["dataset"].str.strip()
fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.55), sharey=True)
for ax, (col, lo, hi, title) in zip(axes, [("js", "js_min", "js_max", "(a) Plain JS: look-alikes vs real neighbours"),
                                           ("within_js", "w_min", "w_max", "(b) Within-type JS: same-type look-alikes only")]):
    for i, m in enumerate(ORDER):
        if i % 2 == 0:
            ax.axhspan(i - 0.5, i + 0.5, color="#f4f3ef", lw=0, zorder=0)
        for ds, mk, _ in DS:
            r = M[(M.dataset == ds) & (M.method == m)]
            if not len(r) or pd.isna(r[col].iloc[0]):
                continue
            r = r.iloc[0]; y = i + OFF[ds]
            ax.plot([r[lo], r[hi]], [y, y], color=C[GROUP[m]], lw=0.9, alpha=0.55, zorder=2)
            ax.scatter(r[col], y, marker=mk, s=17, color=C[GROUP[m]], edgecolor="white", lw=0.4, zorder=3)
    ax.set_title(title, fontsize=8, loc="left")
    ax.set_xlabel("JS divergence at $k$=30, bits (lower = better)", fontsize=6.8)
    ax.set_xlim(0, None); clean(ax)
axes[0].set_yticks(range(len(ORDER)))
axes[0].set_yticklabels([LABEL.get(m, m) for m in ORDER], fontsize=7)
for t, m in zip(axes[0].get_yticklabels(), ORDER):
    t.set_color(C[GROUP[m]])
axes[0].set_ylim(len(ORDER) - 0.5, -0.5)
h = [Line2D([], [], marker=mk, ls="", color="#333", label=lab, ms=4.5) for _, mk, lab in DS]
h += [Patch(color=C[k], label=l) for k, l in [("pos", "position-aware"), ("base", "classical baseline"),
                                             ("fm", "foundation model (genes only)"), ("ctrl", "control")]]
fig.legend(handles=h, loc="lower center", ncol=7, frameon=False, fontsize=6.3, bbox_to_anchor=(0.5, -0.005),
           handletextpad=0.3, columnspacing=0.9)
fig.tight_layout(rect=(0, 0.06, 1, 1), w_pad=0.6)
fig.savefig(FIG / "fig_main.pdf", bbox_inches="tight"); fig.savefig(FIG / "fig_main.png", dpi=200, bbox_inches="tight")
plt.close(fig)

# ------------------------------------------------------------------ Figure 3: three checks
fig, axes = plt.subplots(1, 3, figsize=(7.0, 2.15), gridspec_kw={"width_ratios": [1, 1, 1.15]})

# (a) blur control on MERFISH
b = pd.read_csv(R / "a6_blur" / "blur_curve.csv")
b["pj"] = b.n * b.js; b["ps"] = b.n * b.same_type
g = b.groupby(["curve", "level"]).agg(pj=("pj", "sum"), ps=("ps", "sum"), n=("n", "sum")).reset_index()
g["js"] = g.pj / g.n; g["st"] = g.ps / g.n
ax = axes[0]
sp = g[g.curve == "Spoiled type-only oracle"]
ax.plot(sp.st * 100, sp.js, "-o", color=C["ctrl"], ms=2.5, lw=1, label="oracle + random look-alikes")
pn = g[g.curve == "PCA + noise"]
ax.plot(pn.st * 100, pn.js, "--", color=C["base"], lw=0.9, label="PCA + noise")
mer = M[M.dataset == "MERFISH"].set_index("method")
for m in ["scVI", "PCA", "Nicheformer", "UCE", "CellPLM", "Geneformer", "scGPT", "scGPT-spatial"]:
    ax.scatter(mer.loc[m, "same_type"] * 100, mer.loc[m, "js"], s=14, color=C[GROUP[m]], edgecolor="white", lw=0.4, zorder=3)
for m, xt, yt in [("scGPT-spatial", 66, 0.372), ("scGPT", 78, 0.384)]:
    ax.annotate(m, (mer.loc[m, "same_type"] * 100, mer.loc[m, "js"]), xytext=(xt, yt), fontsize=5.6, color=C["fm"],
                arrowprops=dict(arrowstyle="-", color=C["fm"], lw=0.4))
ax.set_xlabel("look-alikes of the cell's own type (%)", fontsize=6.8)
ax.set_ylabel("plain JS, MERFISH", fontsize=6.8)
ax.set_title("(a) Blur control", fontsize=8, loc="left"); ax.invert_xaxis()
ax.legend(fontsize=5.6, frameon=False, loc="lower left"); clean(ax)

# (b) spike-in sensitivity of the within-type test
s = pd.read_csv(R / "extra_tests" / "sensitivity_summary.csv")
ax = axes[1]
ax.axhspan(-0.01, 0.01, color=C["pos"], alpha=0.12, lw=0); ax.axhline(0, color="#999", lw=0.6)
for ds, mk, lab in DS:
    d = s[s.dataset == ds.lower()]
    sv = M[(M.dataset == ds) & (M.method == "scVI")].within_js.iloc[0]
    ax.plot((d.alpha * 100).replace(0, 0.5), d.within - sv, marker=mk, ms=3, lw=0.9, color="#444", label=lab.split()[0])
ax.set_xscale("log"); ax.set_xticks([0.5, 1, 2, 5, 10, 20, 50]); ax.set_xticklabels(["0", "1", "2", "5", "10", "20", "50"])
ax.set_xlabel("neighbour signal added to PCA (%)", fontsize=6.8)
ax.set_ylabel("PCA + signal, within-type JS minus scVI", fontsize=6.5)
ax.set_title("(b) Sensitivity (spike-in)", fontsize=8, loc="left")
ax.legend(fontsize=5.6, frameon=False, loc="lower left"); clean(ax)

# (c) paired equivalence with scVI
e1 = pd.read_csv(R / "extra_tests" / "equivalence.csv").rename(columns={"verdict_vs_margin": "verdict"})
e2 = pd.read_csv(R / "new_models" / "equivalence.csv")
e = pd.concat([e1[["dataset", "method", "diff", "lo", "hi"]], e2[["dataset", "method", "diff", "lo", "hi"]]])
e = e[~e.method.str.contains("PCA_plus|same-type|same_type")]
e = e[~((e.dataset == "cosmx") & e.method.str.startswith("scGPT"))]           # superseded embedding
e = pd.concat([e, pd.read_csv(R / "new_models" / "scgpt_cosmx_v2" / "equivalence_cosmx_scgpt_v2.csv")[["dataset", "method", "diff", "lo", "hi"]]])
e["method"] = e.method.replace({"PCA-HVG": "PCA", "BANKSY-0.8": "BANKSY"})
rows = ["PCA", "Nicheformer", "UCE", "CellPLM", "Geneformer", "scGPT", "scGPT-spatial", "Novae", "STAGATE", "GraphST", "BANKSY"]
ax = axes[2]
ax.axvspan(-0.01, 0.01, color=C["pos"], alpha=0.12, lw=0); ax.axvline(0, color="#999", lw=0.6)
for i, m in enumerate(rows):
    for ds, mk, _ in DS:
        r = e[(e.dataset == ds.lower()) & (e.method == m)]
        if not len(r):
            continue
        r = r.iloc[0]; y = i + OFF[ds] * 0.9
        ax.plot([r.lo, r.hi], [y, y], color=C[GROUP[m]], lw=1.2)
        ax.scatter(r["diff"], y, marker=mk, s=9, color=C[GROUP[m]], zorder=3)
ax.set_yticks(range(len(rows))); ax.set_yticklabels(rows, fontsize=6.2)
for t, m in zip(ax.get_yticklabels(), rows):
    t.set_color(C[GROUP[m]])
ax.set_ylim(len(rows) - 0.5, -0.5)
ax.set_xticks([-0.05, -0.025, 0, 0.025, 0.05]); ax.set_xticklabels(["-.05", "-.025", "0", ".025", ".05"])
ax.set_xlabel("within-type JS minus scVI (paired)", fontsize=6.8)
ax.set_title("(c) Equivalence with scVI", fontsize=8, loc="left"); clean(ax)
fig.tight_layout(w_pad=0.8)
fig.savefig(FIG / "fig_checks.pdf", bbox_inches="tight"); fig.savefig(FIG / "fig_checks.png", dpi=200, bbox_inches="tight")
print("written", sorted(p.name for p in FIG.iterdir()))
