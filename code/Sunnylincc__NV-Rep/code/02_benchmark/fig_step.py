import os as _os; WORK = _os.environ.get("NVREP_WORK", _os.path.dirname(_os.path.abspath(__file__))); UPLOADS = _os.environ.get("NVREP_UPLOADS", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data"))  # configurable paths, see README
"""Step-by-step figures. Step 1: four methods on their own. Step 2: base methods + NV-Rep module.
Usage: python fig_step.py 1|2"""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Patch
F = UPLOADS + "/NV-Rep-baseline/_fonts"
for f in ["arial.ttf", "arialbd.ttf"]: font_manager.fontManager.addfont(f"{F}/{f}")
plt.rcParams.update({"font.family": "Arial", "font.size": 13, "axes.spines.top": False, "axes.spines.right": False,
                     "text.color": "black", "axes.labelcolor": "black", "xtick.color": "black", "ytick.color": "black"})
step = sys.argv[1]
D = pd.read_csv("res_fm_plus_nvrep_allmetrics.csv")
def pick(base, variant, label):
    s = D[(D.base == base) & (D.variant == variant)].copy(); s["method"] = label; return s
if step == "1":
    M = [("scVI", "alone", "scVI"), ("scGPT", "alone", "scGPT"), ("scFoundation", "alone", "scFoundation"), ("GenePT", "alone", "GenePT"), ("NV-Rep input", "+ NV-Rep", "NV-Rep")]
    hatch = {}
else:
    M = [("scVI", "+ NV-Rep", "scVI + NV-Rep"), ("scGPT", "+ NV-Rep", "scGPT + NV-Rep"), ("scFoundation", "+ NV-Rep", "scFoundation + NV-Rep"), ("GenePT", "+ NV-Rep", "GenePT + NV-Rep"), ("NV-Rep input", "+ NV-Rep", "NV-Rep")]
    hatch = {}
COL = {"scVI": "#1baf7a", "scGPT": "#5a3d99", "scFoundation": "#c8742b", "GenePT": "#7a7a7a", "NV-Rep": "#2a78d6"}
col = lambda lab: COL[lab.split(" +")[0]]
X = pd.concat([pick(*m) for m in M]); labels = [m[2] for m in M]
MET = ["Accuracy", "Balanced_acc", "Macro_F1", "Weighted_F1", "Kappa", "AUROC"]
MLAB = ["Accuracy", "Balanced\naccuracy", "Macro F1", "Weighted F1", "Cohen's\nkappa", "AUROC"]
T = [("binary", "MN α vs. γ"), ("4class", "MN 4-class"), ("subtype", "RGC 6 subtypes"), ("susceptibility_LOSO", "RGC vulnerability, held-out subtype")]
fig, axs = plt.subplots(2, 2, figsize=(15, 9.5), gridspec_kw={"hspace": 0.42, "wspace": 0.15}); axs = axs.ravel()
w = 0.16
for ax, (t, tl) in zip(axs, T):
    s = X[X.task == t]
    for i, m in enumerate(MET):
        for j, lab in enumerate(labels):
            v = s[s.method == lab][m].dropna().values
            if len(v) == 0: continue
            x = i + (j - (len(labels) - 1) / 2) * w
            ax.bar(x, v.mean(), w * .92, color=col(lab), zorder=2)
            ax.errorbar(x, v.mean(), yerr=v.std(ddof=1), fmt="none", ecolor="black", elinewidth=.9, capsize=2, zorder=3)
            ax.scatter(np.full(len(v), x) + np.random.default_rng(i * 10 + j).uniform(-w * .25, w * .25, len(v)), v, s=6, color="black", alpha=.5, lw=0, zorder=4)
    ax.set_xticks(range(len(MET)), MLAB, fontsize=11.5); ax.set_ylim(-0.7 if t == "susceptibility_LOSO" else 0, 1.05); ax.set_title(tl, fontsize=14.5)
    ax.yaxis.grid(True, color="#e6e6e6", lw=.6, zorder=0)
    if t == "susceptibility_LOSO":
        ax.axhline(0, color="black", lw=.8, zorder=1)
        RB = pd.read_csv("random_baseline_LOSO.csv")[MET].mean()
        for i, m in enumerate(MET): ax.hlines(RB[m], i - .45, i + .45, color="#d62728", ls="--", lw=1.4, zorder=5)
        ax.text(5.55, -0.66, "Red dashed line, random embedding (100 repeats)", ha="right", fontsize=10, color="#d62728")
for k in (0, 2): axs[k].set_ylabel("Score")
for ax, l in zip(axs, "abcd"): ax.text(-0.08, 1.07, l, transform=ax.transAxes, fontsize=18, fontweight="bold")
fig.legend(handles=[Patch(color=col(l), label=l) for l in labels], frameon=False, ncol=len(labels), loc="lower center", bbox_to_anchor=(.5, -.03), fontsize=13)
name = "step1_methods_alone" if step == "1" else "step2_with_nvrep"
fig.savefig(f"slidefigs/{name}.png", dpi=220, bbox_inches="tight", facecolor="white"); fig.savefig(f"slidefigs/{name}.pdf", bbox_inches="tight")
t = X.groupby(["task", "method"])[MET].mean().round(3); print(t.to_string())
