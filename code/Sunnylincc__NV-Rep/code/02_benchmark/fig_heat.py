import os as _os; WORK = _os.environ.get("NVREP_WORK", _os.path.dirname(_os.path.abspath(__file__))); UPLOADS = _os.environ.get("NVREP_UPLOADS", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data"))  # configurable paths, see README
"""Delta heatmap (+ NV-Rep minus alone) for the three cell-type tasks, five models, seven metrics.
Paired by seed; * marks a 95% t-interval (n = 5 splits) that excludes zero."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import TwoSlopeNorm, LinearSegmentedColormap
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from scipy import stats
F = UPLOADS + "/NV-Rep-baseline/_fonts"
for f in ["arial.ttf", "arialbd.ttf"]: font_manager.fontManager.addfont(f"{F}/{f}")
plt.rcParams.update({"font.family": "Arial", "font.size": 13, "text.color": "black", "xtick.color": "black", "ytick.color": "black"})
D = pd.read_csv("res_fm_plus_nvrep_allmetrics.csv")
MODELS = [("scVI", "scVI"), ("scGPT", "scGPT"), ("scFoundation", "scFoundation"), ("GenePT", "GenePT"), ("NV-Rep input", "NV-Rep input\n(stage 1)")]
MET = ["Accuracy", "Balanced_acc", "Macro_F1", "Weighted_F1", "Kappa", "AUROC", "AUPRC"]
MLAB = ["Accuracy", "Balanced accuracy", "Macro F1", "Weighted F1", "Cohen's kappa", "AUROC", "AUPRC"]
T = [("binary", "α MN vs. γ MN"), ("4class", "MN 4-class"), ("subtype", "RGC 6 subtypes")]
COL = {"scVI": "#A7C4A3", "scGPT": "#B9A7D6", "scFoundation": "#6BA7B7", "GenePT": "#D88C9A", "NV-Rep": "#4C6C9A"}
VMAX = 0.4
def cell_color(lab, v):
    c = np.array(matplotlib.colors.to_rgb(COL.get(lab, COL["NV-Rep"]))); f = np.clip(v / VMAX, 0, 1) ** .8
    return tuple((1 - f) + f * c) if v >= 0 else (0.93, 0.93, 0.93)
fig, axs = plt.subplots(1, 3, figsize=(20, 5.4), gridspec_kw={"wspace": 0.06})
rows = []
for ax, (t, tl) in zip(axs, T):
    M = np.zeros((len(MODELS), len(MET))); S = np.zeros_like(M, bool)
    for i, (b, lab) in enumerate(MODELS):
        for j, m in enumerate(MET):
            A = D[(D.base == b) & (D.task == t)].pivot_table(index="seed", columns="variant", values=m)
            d = (A["+ NV-Rep"] - A["alone"]).values; mu = d.mean(); h = stats.t.ppf(.975, len(d) - 1) * d.std(ddof=1) / np.sqrt(len(d))
            M[i, j] = mu; S[i, j] = (mu - h > 0) or (mu + h < 0)
            rows.append(dict(task=t, model=lab.split("\n")[0], metric=m, mean_delta=round(mu, 4), ci95_low=round(mu - h, 4), ci95_high=round(mu + h, 4), ci_excludes_0=S[i, j]))
    img = np.array([[cell_color(MODELS[i][1].split("\n")[0], M[i, j]) for j in range(M.shape[1])] for i in range(M.shape[0])])
    ax.imshow(img, aspect="auto", interpolation="nearest")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M[i, j]; txt = "0.00" if abs(v) < .005 else f"{v:+.2f}"
            ax.text(j, i, txt + ("*" if S[i, j] else ""), ha="center", va="center", fontsize=12.5,
                    color="black")
    ax.set_xticks(range(len(MET)), MLAB, rotation=35, ha="right", rotation_mode="anchor", fontsize=12)
    ax.set_yticks(range(len(MODELS)), [l for _, l in MODELS] if ax is axs[0] else [""] * len(MODELS), fontsize=12.5)
    ax.set_xticks(np.arange(-.5, len(MET)), minor=True); ax.set_yticks(np.arange(-.5, len(MODELS)), minor=True)
    ax.tick_params(which="both", length=0)
    for s in ax.spines.values(): s.set_visible(False)
    ax.set_title(tl, fontsize=15, pad=10)
for ax, l in zip(axs, "abc"): ax.text(-0.04 if l != "a" else -0.3, 1.08, l, transform=ax.transAxes, fontsize=18, fontweight="bold")
gm = LinearSegmentedColormap.from_list("g", ["white", "#444444"])
cb = fig.colorbar(ScalarMappable(Normalize(0, VMAX), gm), ax=axs, fraction=.018, pad=.015, ticks=[0, .1, .2, .3, .4])
cb.set_label("Change with the NV-Rep module\n(shade within each model's colour)", fontsize=12.5); cb.outline.set_visible(False)
fig.text(.5, -.17, "Mean change (+ NV-Rep minus alone) over five paired splits.  * 95% CI excludes zero.  Grey cells, change below zero.", ha="center", fontsize=12.5)
fig.savefig("slidefigs/abc_6_delta_heatmap.png", dpi=220, bbox_inches="tight", facecolor="white"); fig.savefig("slidefigs/abc_6_delta_heatmap.pdf", bbox_inches="tight")
pd.DataFrame(rows).to_csv("paired_delta_abc_allmetrics.csv", index=False)
