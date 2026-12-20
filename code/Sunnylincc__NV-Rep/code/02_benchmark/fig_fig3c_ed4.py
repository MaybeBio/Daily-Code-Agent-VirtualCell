import os as _os; WORK = _os.environ.get("NVREP_WORK", _os.path.dirname(_os.path.abspath(__file__))); UPLOADS = _os.environ.get("NVREP_UPLOADS", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data"))  # configurable paths, see README
"""Fig. 3c, NV-Rep stage 1 alone vs. full NV-Rep (stage 1 + module), both at the K chosen by nested cross-validation.
ED Fig. 4, inner cross-validation accuracy for every candidate K in each outer split, with the K chosen in that split marked.
Usage: python fig_fig3c_ed4.py   reads res_fm_plus_nvrep_allmetrics.csv, nested_metrics_*.csv, nested_inner_*.csv"""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
F = UPLOADS + "/NV-Rep-baseline/_fonts"
for f in ["arial.ttf", "arialbd.ttf"]: font_manager.fontManager.addfont(f"{F}/{f}")
plt.rcParams.update({"font.family": "Arial", "font.size": 12, "axes.spines.top": False, "axes.spines.right": False,
                     "text.color": "black", "axes.labelcolor": "black", "xtick.color": "black", "ytick.color": "black", "axes.edgecolor": "#444444"})
NAVY = "#4C6C9A"; PURPLE = "#A895D3"
def tint(h, f=.62):
    c = np.array([int(h[i:i + 2], 16) for i in (1, 3, 5)]) / 255; return tuple(c + (1 - c) * f)
T = [("binary", "MN, α MN vs. γ MN"), ("4class", "MN, 4 classes"), ("subtype", "RGC, 6 subtypes"), ("susceptibility_LOSO", "RGC vulnerability,\nheld-out subtype")]
MET = ["Accuracy", "Macro_F1", "AUROC"]; MS = ["Acc.", "Macro\nF1", "AUROC"]

# ---------- Fig. 3c
D = pd.read_csv("res_fm_plus_nvrep_allmetrics.csv"); D = D[D.base == "NV-Rep input"]
fig, axs = plt.subplots(1, 4, figsize=(17, 3.6), sharey=True, gridspec_kw={"wspace": 0.08})
w = .36; rows = []
for ax, (t, tl) in zip(axs, T):
    for i, m in enumerate(MET):
        a0 = D[(D.task == t) & (D.variant == "alone")].sort_values("seed")[m].values
        a1 = D[(D.task == t) & (D.variant == "+ NV-Rep")].sort_values("seed")[m].values
        for off, v, fc in ((-w / 2, a0, tint(NAVY)), (w / 2, a1, NAVY)):
            ax.bar(i + off, v.mean(), w - .03, color=fc, zorder=2)
            ax.errorbar(i + off, v.mean(), yerr=v.std(ddof=1), fmt="none", ecolor="#222222", elinewidth=.8, capsize=1.8, zorder=3)
        d = (a1.mean() - a0.mean()) * 100
        ax.text(i, max(a0.mean() + a0.std(ddof=1), a1.mean() + a1.std(ddof=1)) + .03, "0" if round(d) == 0 else f"{d:+.0f}", ha="center", fontsize=10.5,
                fontweight="bold" if abs(d) >= 5 else "normal", color="black" if d >= -0.5 else "#b00020")
        rows.append(dict(task=t, metric=m, stage1=round(a0.mean(), 4), full=round(a1.mean(), 4), change_pp=round(d, 1)))
    ax.set_xticks(range(3), MS, fontsize=11); ax.set_ylim(0, 1.12); ax.set_yticks([0, .2, .4, .6, .8, 1.0])
    ax.yaxis.grid(True, color="#ececec", lw=.6, zorder=0); ax.tick_params(axis="x", length=0); ax.set_title(tl, fontsize=13)
axs[0].set_ylabel("Score (mean ± SD, 5 seeds)")
fig.legend(handles=[Patch(color=tint(NAVY), label="NV-Rep stage 1 alone"), Patch(color=NAVY, label="NV-Rep (stage 1 + module)")],
           frameon=False, ncol=2, loc="lower center", bbox_to_anchor=(.5, -.12), fontsize=12)
fig.savefig("slidefigs/fig3c_nvrep_stage1_vs_full.png", dpi=220, bbox_inches="tight", facecolor="white"); fig.savefig("slidefigs/fig3c_nvrep_stage1_vs_full.pdf", bbox_inches="tight")
pd.DataFrame(rows).to_csv("fig3c_nvrep_stage1_vs_full.csv", index=False); print("fig3c")

# ---------- ED Fig. 4
I = pd.concat([pd.read_csv(f"nested_inner_{m}.csv") for m in ["MN", "RGC", "LOSO"]])
N = pd.concat([pd.read_csv(f"nested_metrics_{m}.csv") for m in ["MN", "RGC", "LOSO"]])
N = N[(N.variant == "+ NV-Rep") & N.task.isin(["binary", "4class", "subtype", "susceptibility_LOSO_split"])].replace({"susceptibility_LOSO_split": "susceptibility_LOSO"})
KS = [5, 10, 20, 50, 100, 200]; x = np.arange(len(KS))
fig, axs = plt.subplots(1, 4, figsize=(17, 3.9), gridspec_kw={"wspace": 0.28})
for ax, (t, tl) in zip(axs, T):
    s = I[I.task == t]; key = ["seed", "held_out"] if t == "susceptibility_LOSO" else ["seed"]
    for g, gg in s.groupby(key, dropna=False):
        gg = gg.set_index("K").reindex(KS); ax.plot(x, gg.inner_accuracy * 100, color=tint(PURPLE, .45), lw=.9, zorder=2)
        sel = N[(N.task == t) & (N.seed == (g[0] if isinstance(g, tuple) else g))]
        if t == "susceptibility_LOSO": sel = sel[sel.split == g[1]]
        k = int(sel.K_selected.iloc[0]); ax.scatter(KS.index(k), gg.inner_accuracy[k] * 100, s=22, color=PURPLE, edgecolor="white", lw=.5, zorder=4)
    mu = s.groupby("K").inner_accuracy.mean().reindex(KS) * 100
    ax.plot(x, mu, color="#3D2F6B", lw=2.2, marker="o", ms=4, zorder=3)
    ax.set_xticks(x, KS); ax.set_xlabel("Genes per cell (K)"); ax.set_title(tl, fontsize=13)
    ax.yaxis.grid(True, color="#ececec", lw=.6, zorder=0)
axs[0].set_ylabel("Inner cross-validation accuracy (%)")
fig.legend(handles=[Line2D([], [], color=tint(PURPLE, .45), lw=1.2, label="One outer split"), Line2D([], [], color="#3D2F6B", lw=2.2, marker="o", ms=4, label="Mean over outer splits"),
                    Line2D([], [], ls="", marker="o", color=PURPLE, ms=6, label="K chosen in that split")], frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(.5, -.14), fontsize=12)
fig.canvas.draw(); R = fig.canvas.get_renderer(); inv = fig.transFigure.inverted()
y = max(inv.transform_bbox(a.get_tightbbox(R)).y1 for a in axs)
for a, l in zip(axs, "abcd"): fig.text(inv.transform_bbox(a.get_tightbbox(R)).x0, y + .01, l, fontsize=18, fontweight="bold", ha="left", va="bottom")
fig.savefig("slidefigs/ed_fig4_nested_k.png", dpi=220, bbox_inches="tight", facecolor="white"); fig.savefig("slidefigs/ed_fig4_nested_k.pdf", bbox_inches="tight")
print("ed4")
