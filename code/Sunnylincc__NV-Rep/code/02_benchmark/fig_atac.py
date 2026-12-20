import os as _os; WORK = _os.environ.get("NVREP_WORK", _os.path.dirname(_os.path.abspath(__file__))); UPLOADS = _os.environ.get("NVREP_UPLOADS", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data"))  # configurable paths, see README
"""Figure in the layout of Jiang et al. 2026 (ATACompass, Cell Reports Methods), Figure 2.
A, accuracy at each fixed K (genes per cell) with the K chosen by nested cross-validation marked; B, per-class accuracy of NV-Rep (boxplot, one dot per class);
C, method comparison per task, baselines in a graded single hue and NV-Rep highlighted; D, radar of all tasks and metrics;
E, UMAP of test cells in each representation, coloured by true labels, with KNN accuracy in the corner. Usage: python fig_atac.py"""
import glob, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
F = UPLOADS + "/NV-Rep-baseline/_fonts"
for f in ["arial.ttf", "arialbd.ttf"]: font_manager.fontManager.addfont(f"{F}/{f}")
plt.rcParams.update({"font.family": "Arial", "font.size": 14, "axes.spines.top": False, "axes.spines.right": False,
                     "text.color": "black", "axes.labelcolor": "black", "xtick.color": "black", "ytick.color": "black", "axes.edgecolor": "#333333"})
BASE = ["GenePT", "scGPT", "scFoundation", "scVI"]                     # weakest to strongest
RAMP = dict(zip(BASE, ["#DCE8EF", "#B4CFDB", "#86B1C4", "#5B8FAD"]))   # graded single hue for baselines
NV = "#A895D3"; COL = {**RAMP, "NV-Rep": NV}; METHODS = BASE + ["NV-Rep"]
SUB = {"22_M5": "C22_M5", "28_FmidiOFF": "C28_FmidiOFF", "33_M1": "C33_M1", "35_Novel": "C35_Novel", "36_Novel": "C36_Novel", "43_AlphaONS": "C43_AlphaONS",
       "alpha_FF": "α FF MN", "alpha_FR": "α FR MN", "alpha_SF": "α SF MN", "gamma": "γ MN", "alpha": "α MN"}
SUBCOL = {"22_M5": "#4C6C9A", "28_FmidiOFF": "#D88C9A", "33_M1": "#A7C4A3", "35_Novel": "#B9A7D6", "36_Novel": "#6BA7B7", "43_AlphaONS": "#C9A86A",
          "alpha_FF": "#D88C9A", "alpha_FR": "#6BA7B7", "alpha_SF": "#A7C4A3", "gamma": "#4C6C9A", "alpha": "#C9A86A"}
TASKS = [("binary", "α MN vs. γ MN"), ("4class", "MN, 4 classes"), ("subtype", "RGC, 6 subtypes"), ("susceptibility_LOSO", "RGC vulnerability\n(held-out subtype)")]
D = pd.read_csv("res_fm_plus_nvrep_allmetrics.csv")
D = D[((D.variant == "alone") & D.base.isin(BASE)) | ((D.base == "NV-Rep input") & (D.variant == "+ NV-Rep"))].copy()
D["method"] = D.base.replace({"NV-Rep input": "NV-Rep"})
LAB = {}
def lab(ax, s, *a): LAB[s.lower()] = ax   # panel letters are placed at the end, aligned on a common left edge
def strip(ax, t):  # grey title strip as in the reference figure
    ax.set_title(t, fontsize=15, pad=6)

fig = plt.figure(figsize=(17, 21))
gs = fig.add_gridspec(4, 1, height_ratios=[1, 1.05, 1.35, 1.55], hspace=0.5)

# ---------- A: ablation of genes per cell
gA = gs[0].subgridspec(1, 4, wspace=0.35)
AB = pd.concat([pd.read_csv(f) for f in ["ablate_k_MN.csv", "ablate_k_RGC.csv"]])
LO = pd.read_csv("ablate_k_RGC_LOSO.csv") if glob.glob("ablate_k_RGC_LOSO.csv") else None
NK = pd.concat([pd.read_csv(f"nested_metrics_{m}.csv") for m in ["MN", "RGC", "LOSO"]])
NK = NK[(NK.variant == "+ NV-Rep") & NK.task.isin(["binary", "4class", "subtype", "susceptibility_LOSO_split"])].replace({"susceptibility_LOSO_split": "LOSO"})
NKs = {t: g.K_selected.astype(int).value_counts().to_dict() for t, g in NK.groupby("task")}
specs = [("binary", "α MN vs. γ MN"), ("4class", "MN, 4 classes"), ("subtype", "RGC, 6 subtypes"), ("LOSO", "RGC vulnerability")]
for k, (t, tl) in enumerate(specs):
    ax = fig.add_subplot(gA[k])
    g = (LO if t == "LOSO" else AB[AB.task == t]).groupby("K").Accuracy.mean() * 100 if (t != "LOSO" or LO is not None) else None
    if g is None: ax.axis("off"); continue
    Ks = list(g.index); x = np.arange(len(Ks))
    sel = NKs.get(t, {}); ch = [sel.get(K, 0) for K in Ks]; tot = sum(ch)
    ax.bar(x, g.values, .68, color=[NV if c else "#E7E0F3" for c in ch], edgecolor=[NV] * len(Ks), lw=.8, zorder=2)
    for xi, v in zip(x, g.values): ax.text(xi, v + .25, f"{v:.1f}", ha="center", va="bottom", fontsize=12)
    lo, hi = g.min(), g.max(); ylo = max(0, lo - (hi - lo) * .6 - 1); ax.set_ylim(ylo, hi + (hi - lo) * .25 + 1)
    ax.set_xticks(x, Ks, rotation=45); ax.set_xlabel("Genes per cell (K)"); strip(ax, tl)
    if k == 0: ax.set_ylabel("NV-Rep accuracy (%)")
    if k == 0: lab(ax, "A")
    ROWA = ROWA + [ax] if "ROWA" in dir() else [ax]

# ---------- B: per-class accuracy of NV-Rep; C: method comparison
gBC = gs[1].subgridspec(1, 5, wspace=0.4, width_ratios=[2.1, 1, 1, 1, 1])
P = pd.concat([pd.read_csv(f) for f in sorted(glob.glob("supp/*_pred.csv")) if "LOSO" not in f])
gB = gBC[0].subgridspec(1, 3, wspace=0.12); BB = []
EDGE = {"GenePT": "#7FA3B6", "scGPT": "#6E97AB", "scFoundation": "#4F7F96", "scVI": "#3A6782", "NV-Rep": "#6B57A5"}
for j, (ds, t, tl) in enumerate([("MN", "binary", "α MN vs.\nγ MN"), ("MN", "4class", "MN,\n4 classes"), ("RGC", "subtype", "RGC,\n6 subtypes")]):
    axB = fig.add_subplot(gB[j], sharey=BB[0] if BB else None); BB.append(axB)
    for i, m in enumerate(METHODS):
        s = P[(P.dataset == ds) & (P.task == t) & (P.method == m)]
        rec = s.assign(ok=s.y_true == s.y_pred).groupby("y_true").ok.mean()
        bp = axB.boxplot([rec.values], positions=[i], widths=.7, patch_artist=True, showfliers=False, whis=(0, 100),
                         medianprops=dict(color=EDGE[m], lw=1.6), whiskerprops=dict(color=EDGE[m]), capprops=dict(color=EDGE[m]))
        bp["boxes"][0].set_facecolor(COL[m]); bp["boxes"][0].set_edgecolor(EDGE[m])
        xs = i + np.random.default_rng(10 * j + i).uniform(-.16, .16, len(rec))
        axB.scatter(xs, rec.values, s=28, c=[SUBCOL.get(c, "#555555") for c in rec.index], edgecolor="white", lw=.6, zorder=3)
    axB.set_xticks(range(5), METHODS, rotation=55, ha="right", rotation_mode="anchor", fontsize=11); axB.set_xlim(-.6, 4.6)
    axB.tick_params(axis="x", length=0); axB.yaxis.grid(True, color="#ededed", lw=.6, zorder=0); strip(axB, tl)
    if j: plt.setp(axB.get_yticklabels(), visible=False)
    else: axB.set_ylabel("Accuracy per cell type"); axB.set_ylim(0, 1.05); lab(axB, "B", -0.3)
for k, (t, tl) in enumerate(TASKS):
    ax = fig.add_subplot(gBC[k + 1]); s = D[D.task == t]; RC = RC + [ax] if "RC" in dir() else [ax]
    v = [s[s.method == m].Accuracy.mean() for m in METHODS]; e = [s[s.method == m].Accuracy.std(ddof=1) for m in METHODS]
    ax.bar(range(5), v, .8, color=[COL[m] for m in METHODS], yerr=e, error_kw=dict(elinewidth=.8, capsize=2, ecolor="#333333"), zorder=2)
    for xi, (vi, ei) in enumerate(zip(v, e)): ax.text(xi, vi + ei + .02, f"{vi:.2f}", ha="center", fontsize=10.5)
    if t == "susceptibility_LOSO":
        rb = pd.read_csv("random_baseline_LOSO.csv").Accuracy.mean(); ax.axhline(rb, color="black", ls="--", lw=1)
        ax.text(4.4, rb + .02, "random", ha="right", fontsize=11)
    ax.set_ylim(0, 1.08); ax.set_xticks([]); strip(ax, tl); ax.yaxis.grid(True, color="#ededed", lw=.6, zorder=0)
    if k == 0: ax.set_ylabel("Accuracy"); lab(ax, "C", -0.42)
LEGC = fig.legend(handles=[Patch(color=COL[m], label=m) for m in METHODS], title="Methods", frameon=False, ncol=5, loc="center",
           bbox_to_anchor=(.62, .548), fontsize=13.5, title_fontsize=13.5)

# ---------- D: radar
gDE = gs[2].subgridspec(1, 2, wspace=0.25, width_ratios=[1, 1.35])
axD = fig.add_subplot(gDE[0], projection="polar")
AX = [(t, m) for t, _ in TASKS for m in ["Accuracy", "Macro_F1", "AUROC"]]
names = {"binary": "α/γ MN", "4class": "MN 4-class", "subtype": "RGC subtypes", "susceptibility_LOSO": "RGC vulnerability"}
ang = np.linspace(0, 2 * np.pi, len(AX), endpoint=False).tolist(); ang += ang[:1]
for m in METHODS:
    vals = [D[(D.task == t) & (D.method == mt)][m2].mean() if False else D[(D.task == t) & (D.method == m)][mt].mean() for t, mt in AX]
    vals += vals[:1]
    axD.plot(ang, vals, color=COL[m], lw=2.4 if m == "NV-Rep" else 1.6, marker="o", ms=4.5, zorder=3 if m == "NV-Rep" else 2)
    if m == "NV-Rep": axD.fill(ang, vals, color=NV, alpha=.12)
axD.set_xticks(ang[:-1], [f"{names[t]}\n{mt.replace('_', ' ')}" for t, mt in AX], fontsize=10.5)
axD.set_ylim(0, 1); axD.set_yticks([.25, .5, .75, 1], ["0.25", "0.5", "0.75", "1"], fontsize=10, color="#666666")
axD.spines["polar"].set_color("#bbbbbb"); axD.grid(color="#dddddd")
lab(axD, "D", -0.22, 1.12)
axE0 = fig.add_subplot(gDE[1]); axE0.axis("off")
order = ["NV-Rep", "scVI", "scFoundation", "scGPT", "GenePT"]
axE0.text(0, .82, "Summary", fontsize=15.5, fontweight="bold", transform=axE0.transAxes)
rows = []
for m in order:
    r = [m] + [f"{D[(D.task == t) & (D.method == m)].Accuracy.mean():.3f}" for t, _ in TASKS]; rows.append(r)
tb = axE0.table(cellText=rows, colLabels=["Method", "α/γ MN", "MN 4-class", "RGC\nsubtypes", "RGC\nvulnerability"], loc="upper left", cellLoc="center",
                bbox=[0, .2, 1, .56])
tb.auto_set_font_size(False); tb.set_fontsize(12)
for (r, c), cell in tb.get_celld().items():
    cell.set_edgecolor("#cccccc")
    if r == 0: cell.set_facecolor("#E6E6E6"); cell.set_text_props(fontweight="bold"); cell.set_height(cell.get_height() * 1.7)
    elif rows[r - 1][0] == "NV-Rep": cell.set_facecolor("#EEE9F7"); cell.set_text_props(fontweight="bold")
axE0.text(0, .13, "Accuracy, mean of five seeds. Leak-free splits; NV-Rep's module and its K see training cells only.", fontsize=12.5, transform=axE0.transAxes)

# ---------- E: UMAP grid
gE = gs[3].subgridspec(2, 5, wspace=0.12, hspace=0.32)
for r, ds in enumerate(["RGC", "MN"]):
    U = pd.read_csv(f"umap_{ds}.csv")   # test cells of the seed-42 split, coloured by their true labels in every panel
    for k, m in enumerate(METHODS):   # same order as panel c
        ax = fig.add_subplot(gE[r, k]); s = U[U.method == m]
        ax.scatter(s.x, s.y, s=7 if ds == "MN" else 14, c=[SUBCOL[c] for c in s.true], lw=0, alpha=.9)
        ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel("UMAP_1", fontsize=12); ax.set_ylabel("UMAP_2", fontsize=12)
        for sp_ in ["top", "right"]: ax.spines[sp_].set_visible(True)
        ax.set_title(m, fontsize=14, fontweight="bold", loc="left")
        ax.text(1, 1.02, f"Acc: {(s.true == s.pred).mean():.3f}", transform=ax.transAxes, ha="right", va="bottom", fontsize=12)
        if k == 0:
            ax.text(-0.22, .5, ds, transform=ax.transAxes, rotation=90, ha="center", va="center", fontsize=16.5, fontweight="bold")
            if r == 0: lab(ax, "E", -0.35, 1.15)
        if k == 4:
            cls = sorted(U.true.unique())
            ax.legend(handles=[Line2D([], [], marker="o", ls="", color=SUBCOL[c], ms=8, label=SUB[c]) for c in cls], frameon=False, loc="center left",
                      bbox_to_anchor=(1.03, .5), fontsize=12.5, title="RGC subtype" if ds == "RGC" else "MN type", title_fontsize=12.5)
# ---------- panel letters: lower case, one common left edge for a, b, d, e; c aligned with b
fig.canvas.draw(); R = fig.canvas.get_renderer(); inv = fig.transFigure.inverted()
def tb(ax): return inv.transform_bbox(ax.get_tightbbox(R))
xL = min(tb(LAB[k]).x0 for k in "abde")
top = {"a": max(tb(a).y1 for a in ROWA), "b": max(tb(LAB["b"]).y1, tb(LAB["c"]).y1), "d": tb(LAB["d"]).y1, "e": tb(LAB["e"]).y1}
top["c"] = top["b"]
for k in "abcde":
    x = tb(LAB[k]).x0 if k == "c" else xL
    fig.text(x, top[k] + .004, k, fontsize=22.5, fontweight="bold", ha="left", va="bottom")
fig.text(xL + .022, top["a"] + .004, "NV-Rep: number of genes per cell (K)",
         fontsize=14, fontweight="bold", ha="left", va="bottom")
fig.savefig("slidefigs/fig2_atac_style.png", dpi=220, bbox_inches="tight", facecolor="white"); fig.savefig("slidefigs/fig2_atac_style.pdf", bbox_inches="tight")
print("ok")

# ---------- single panels for slides (no panel letters)
for _t in fig.texts:
    if len(_t.get_text()) == 1: _t.set_visible(False)
from matplotlib.transforms import Bbox
def save_panel(arts, name, pad=.02):
    fig.canvas.draw(); R = fig.canvas.get_renderer()
    bb = Bbox.union([a.get_tightbbox(R) if hasattr(a, "get_tightbbox") else a.get_window_extent(R) for a in arts])
    bb = Bbox.from_extents(*(np.array(bb.extents) / fig.dpi)).padded(pad)
    fig.savefig(f"slidefigs/panel_{name}.png", dpi=220, bbox_inches=bb, facecolor="white")
save_panel(RC + [LEGC], "fig1c_methods")
save_panel(ROWA, "fig1_k")
save_panel([axD], "fig1d_radar")
print("panels")
