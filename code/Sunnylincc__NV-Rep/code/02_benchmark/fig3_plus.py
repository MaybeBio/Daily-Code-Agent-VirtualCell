import os as _os; WORK = _os.environ.get("NVREP_WORK", _os.path.dirname(_os.path.abspath(__file__))); UPLOADS = _os.environ.get("NVREP_UPLOADS", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data"))  # configurable paths, see README
"""Fig. 3 in the layout of Fig. 2 (ATACompass style): the NV-Rep module added to existing representations.
a, accuracy of each base model alone and with the NV-Rep module, NV-Rep as reference; b, change after adding
the module (percentage points) for accuracy, macro F1 and AUROC; c, UMAP of test cells before and after the module. Usage: python fig3_plus.py   reads res_fm_plus_nvrep_allmetrics.csv, umap_plus_{RGC,MN}.csv"""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
F = UPLOADS + "/NV-Rep-baseline/_fonts"
for f in ["arial.ttf", "arialbd.ttf"]: font_manager.fontManager.addfont(f"{F}/{f}")
plt.rcParams.update({"font.family": "Arial", "font.size": 14, "axes.spines.top": False, "axes.spines.right": False,
                     "text.color": "black", "axes.labelcolor": "black", "xtick.color": "black", "ytick.color": "black", "axes.edgecolor": "#333333"})
BASE = ["GenePT", "scGPT", "scFoundation", "scVI"]
RAMP = dict(zip(BASE, ["#DCE8EF", "#B4CFDB", "#86B1C4", "#5B8FAD"]))   # as in Fig. 2
NV = "#A895D3"; PLUS = "#D3C8EC"; NVL = "#EEE9F7"
SUB = {"22_M5": "C22_M5", "28_FmidiOFF": "C28_FmidiOFF", "33_M1": "C33_M1", "35_Novel": "C35_Novel", "36_Novel": "C36_Novel", "43_AlphaONS": "C43_AlphaONS",
       "alpha_FF": "α FF MN", "alpha_FR": "α FR MN", "alpha_SF": "α SF MN", "gamma": "γ MN"}
SUBCOL = {"22_M5": "#4C6C9A", "28_FmidiOFF": "#D88C9A", "33_M1": "#A7C4A3", "35_Novel": "#B9A7D6", "36_Novel": "#6BA7B7", "43_AlphaONS": "#C9A86A",
          "alpha_FF": "#D88C9A", "alpha_FR": "#6BA7B7", "alpha_SF": "#A7C4A3", "gamma": "#4C6C9A"}
TASKS = [("binary", "α MN vs. γ MN"), ("4class", "MN, 4 classes"), ("subtype", "RGC, 6 subtypes"), ("susceptibility_LOSO", "RGC vulnerability\n(held-out subtype)")]
D = pd.read_csv("res_fm_plus_nvrep_allmetrics.csv")
def v(base, variant, task, m="Accuracy"): return D[(D.base == base) & (D.variant == variant) & (D.task == task)][m].dropna().values
def strip(ax, t): ax.set_title(t, fontsize=15, pad=6)
LAB = {}

fig = plt.figure(figsize=(16, 23))
gs0 = fig.add_gridspec(5, 1, height_ratios=[1.0, 0.2, 0.62, 2.5, 0.72], hspace=0.26); gs = [gs0[0], gs0[2], gs0[3], gs0[4]]
axL = fig.add_subplot(gs0[1]); axL.axis("off")

# ---------- a: accuracy alone vs + module, NV-Rep reference
gA = gs[0].subgridspec(1, 4, wspace=0.22); RA = []
for k, (t, tl) in enumerate(TASKS):
    ax = fig.add_subplot(gA[k]); RA.append(ax); w = .38
    for i, b in enumerate(BASE):
        a0, a1 = v(b, "alone", t), v(b, "+ NV-Rep", t)
        for off, x, fc in ((-w / 2, a0, RAMP[b]), (w / 2, a1, PLUS)):
            ax.bar(i + off, x.mean(), w - .04, color=fc, edgecolor="#8A7BB8" if fc == PLUS else "none", lw=.6, zorder=2,
                   yerr=x.std(ddof=1), error_kw=dict(elinewidth=.7, capsize=1.6, ecolor="#333333"))
        d = (a1.mean() - a0.mean()) * 100; top = max(a0.mean() + a0.std(ddof=1), a1.mean() + a1.std(ddof=1))
        ax.text(i, top + .025, "0" if round(d) == 0 else f"{d:+.0f}", ha="center", fontsize=11, fontweight="bold" if abs(d) >= 5 else "normal",
                color="black" if d >= -.5 else "#b00020")
    nv = v("NV-Rep input", "+ NV-Rep", t)
    ax.bar(4, nv.mean(), .6, color=NV, zorder=2, yerr=nv.std(ddof=1), error_kw=dict(elinewidth=.7, capsize=1.6, ecolor="#333333"))
    if t == "susceptibility_LOSO":
        rb = pd.read_csv("random_baseline_LOSO.csv").Accuracy.mean(); ax.axhline(rb, color="black", ls="--", lw=1, zorder=1)
    ax.set_xticks(range(5), BASE + ["NV-Rep"], rotation=45, ha="right", fontsize=12.5); ax.set_ylim(0, 1.1)
    ax.yaxis.grid(True, color="#ededed", lw=.6, zorder=0); strip(ax, tl)
    if k == 0: ax.set_ylabel("Accuracy"); LAB["a"] = ax
LEG_A = [Patch(color="#9FBFD0", label="Model alone"), Patch(facecolor=PLUS, edgecolor="#8A7BB8", label="Model + NV-Rep module"),
         Patch(color=NV, label="NV-Rep"), Line2D([], [], color="black", ls="--", lw=1, label="Random embedding")]

axL.legend(handles=LEG_A, frameon=False, ncol=4, loc="lower center", bbox_to_anchor=(.5, -.35), fontsize=13.5)

# ---------- b: change after adding the module, three metrics
axB = fig.add_subplot(gs[1]); LAB["b"] = axB
MET = [("Accuracy", "Acc."), ("Macro_F1", "Macro F1"), ("AUROC", "AUROC")]
M = np.array([[(v(b, "+ NV-Rep", t, m).mean() - v(b, "alone", t, m).mean()) * 100 for t, _ in TASKS for m, _ in MET] for b in BASE])
cm = LinearSegmentedColormap.from_list("d", ["#C46A7A", "#FFFFFF", "#7E68B8"])
axB.imshow(M, cmap=cm, norm=TwoSlopeNorm(vmin=-12, vcenter=0, vmax=50), aspect="auto")
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        axB.text(j, i, f"{M[i, j]:+.0f}" if round(M[i, j]) else "0", ha="center", va="center", fontsize=13.5, color="white" if M[i, j] > 30 else "black")
axB.set_xticks(range(12), [l for _ in TASKS for _, l in MET], fontsize=13)
axB.set_yticks(range(4), BASE, fontsize=13.5); axB.tick_params(length=0)
for sp_ in axB.spines.values(): sp_.set_visible(False)
for k, (_, tl) in enumerate(TASKS):
    axB.text(3 * k + 1, -.7, tl.replace("\n", " "), ha="center", va="bottom", fontsize=15)
sm = matplotlib.cm.ScalarMappable(TwoSlopeNorm(vmin=-12, vcenter=0, vmax=50), cm)
cb = fig.colorbar(sm, ax=axB, fraction=.02, pad=.012, aspect=10); cb.set_label("Change after adding\nthe module (percentage points)", fontsize=12.5); cb.outline.set_visible(False)

# ---------- c: UMAP before and after the module (NV-Rep itself is shown in Fig. 2e)
gD = gs[2].subgridspec(4, 4, wspace=0.12, hspace=0.36)
ORDER = BASE
for r, (ds, variant) in enumerate([("RGC", "alone"), ("RGC", "+ NV-Rep module"), ("MN", "alone"), ("MN", "+ NV-Rep module")]):
    U = pd.read_csv(f"umap_plus_{ds}.csv")
    for k, m in enumerate(ORDER):
        ax = fig.add_subplot(gD[r, k]); s = U[(U.method == m) & (U.variant == variant)]
        ax.scatter(s.x, s.y, s=6 if ds == "MN" else 12, c=[SUBCOL[c] for c in s.true], lw=0, alpha=.9)
        ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel("UMAP_1", fontsize=11); ax.set_ylabel("UMAP_2", fontsize=11)
        for sp_ in ["top", "right"]: ax.spines[sp_].set_visible(True)
        title = m if variant == "alone" else f"{m} + module"
        ax.set_title(title, fontsize=13.5 if len(title) < 18 else 11.5, fontweight="bold", loc="left")
        ax.text(1, 1.02, f"Acc: {(s.true == s.pred).mean():.3f}", transform=ax.transAxes, ha="right", va="bottom", fontsize=11)
        if k == 0:
            ax.text(-0.2, .5, f"{ds}\n{'alone' if variant == 'alone' else '+ module'}", transform=ax.transAxes, rotation=90, ha="center", va="center",
                    fontsize=15, fontweight="bold")
            if r == 0: LAB["c"] = ax
        if k == 3 and variant == "alone":
            cls = sorted(U.true.unique())
            ax.legend(handles=[Line2D([], [], marker="o", ls="", color=SUBCOL[c], ms=8, label=SUB[c]) for c in cls], frameon=False, loc="center left",
                      bbox_to_anchor=(1.04, -.12), fontsize=12.5, title="RGC subtype" if ds == "RGC" else "MN type", title_fontsize=12.5)

# ---------- d: compute cost (time to build each representation)
TT = pd.concat([pd.read_csv("res_timing.csv"), pd.read_csv("res_timing_nested.csv")])
tget = lambda ds, m: float(TT[(TT.dataset == ds) & (TT.method == m)].seconds.iloc[0])
gD2 = gs[3].subgridspec(1, 2, wspace=0.45); RD = []
ORD = BASE + ["NV-Rep"]; CC = {**RAMP, "NV-Rep": NV}
for k, (ds, tl) in enumerate([("RGC", "RGC, 575 cells"), ("MN", "MN, 3,308 cells")]):
    ax = fig.add_subplot(gD2[k]); RD.append(ax)
    sec = {"NV-Rep": tget(ds, "NV-Rep, final model at chosen K"), "GenePT": tget(ds, "GenePT"), "scVI": tget(ds, "scVI"), "scGPT": tget(ds, "scGPT"),
           "scFoundation": {"RGC": 7 * 60 + 52, "MN": 55 * 60 + 2}[ds]}
    yy = np.arange(len(ORD))[::-1]
    ax.barh(yy, [sec[m] for m in ORD], color=[CC[m] for m in ORD], edgecolor="#7F8FA0", lw=.6, height=.62, zorder=2)
    for yi, m in zip(yy, ORD):
        tt = sec[m]; lb = f"{tt:.1f} s" if tt < 60 else f"{tt / 60:.1f} min"
        ax.text(tt * 1.18, yi, f"{lb} ({'T4 GPU' if m == 'scFoundation' else 'CPU'})", va="center", fontsize=12.5)
    ax.set_xscale("log"); ax.set_xlim(.5, 3e5); ax.set_xticks([1, 10, 100, 1e3, 1e4]); ax.set_yticks(yy, ORD, fontsize=13)
    ax.set_xlabel("Time to build the representation (s, log scale)"); strip(ax, tl)
    ax.xaxis.grid(True, color="#ececec", lw=.6, zorder=0); ax.tick_params(axis="y", length=0)
    if k == 0: LAB["d"] = ax

# ---------- panel letters, lower case, common left edge
fig.canvas.draw(); R = fig.canvas.get_renderer(); inv = fig.transFigure.inverted()
def tb(ax): return inv.transform_bbox(ax.get_tightbbox(R))
xL = min(tb(LAB[k]).x0 for k in "abcd")
top = {"a": max(tb(a).y1 for a in RA), "b": tb(LAB["b"]).y1, "c": tb(LAB["c"]).y1, "d": max(tb(a).y1 for a in RD)}
for k in "abcd":
    fig.text(xL, top[k] + .004, k, fontsize=22.5, fontweight="bold", ha="left", va="bottom")
fig.savefig("slidefigs/fig3_plus_atac_style.png", dpi=220, bbox_inches="tight", facecolor="white"); fig.savefig("slidefigs/fig3_plus_atac_style.pdf", bbox_inches="tight")
pd.DataFrame(M, index=BASE, columns=[f"{t}|{m}" for t, _ in TASKS for m, _ in MET]).round(2).to_csv("fig3b_change_pp.csv")
print("ok")

from matplotlib.transforms import Bbox
for _t in fig.texts:
    if len(_t.get_text()) == 1: _t.set_visible(False)
fig.canvas.draw(); R = fig.canvas.get_renderer()
bb = Bbox.union([axB.get_tightbbox(R), cb.ax.get_tightbbox(R)]); bb = Bbox.from_extents(*(np.array(bb.extents) / fig.dpi)).padded(.02)
fig.savefig("slidefigs/panel_ed1b_heatmap.png", dpi=220, bbox_inches=bb, facecolor="white"); print("panel")
bb = Bbox.union([a.get_tightbbox(R) for a in RD]); bb = Bbox.from_extents(*(np.array(bb.extents) / fig.dpi)).padded(.02)
fig.savefig("slidefigs/panel_ed1d_compute.png", dpi=220, bbox_inches=bb, facecolor="white"); print("panel d")
