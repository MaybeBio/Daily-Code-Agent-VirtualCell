import os as _os; WORK = _os.environ.get("NVREP_WORK", _os.path.dirname(_os.path.abspath(__file__))); UPLOADS = _os.environ.get("NVREP_UPLOADS", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data"))  # configurable paths, see README
"""Three figures for the three cell-type tasks (MN binary, MN 4-class, RGC 6 subtypes).
1: five methods alone; 2: four base models + NV-Rep module, plus NV-Rep; 3: alone vs + NV-Rep dumbbells.
Usage: python fig_abc.py 1|2|3"""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
F = UPLOADS + "/NV-Rep-baseline/_fonts"
for f in ["arial.ttf", "arialbd.ttf"]: font_manager.fontManager.addfont(f"{F}/{f}")
plt.rcParams.update({"font.family": "Arial", "font.size": 13, "axes.spines.top": False, "axes.spines.right": False,
                     "text.color": "black", "axes.labelcolor": "black", "xtick.color": "black", "ytick.color": "black",
                     "axes.edgecolor": "#444444"})
step = sys.argv[1]
D = pd.read_csv("res_fm_plus_nvrep_allmetrics.csv")
BASES = ["scVI", "scGPT", "scFoundation", "GenePT"]
COL = {"scVI": "#A7C4A3", "scGPT": "#B9A7D6", "scFoundation": "#6BA7B7", "GenePT": "#D88C9A", "NV-Rep": "#4C6C9A"}
MET = ["Accuracy", "Balanced_acc", "Macro_F1", "Weighted_F1", "Kappa", "AUROC"]
MLAB = ["Accuracy", "Balanced\naccuracy", "Macro\nF1", "Weighted\nF1", "Cohen's\nkappa", "AUROC"]
MSHORT = ["Accuracy", "Balanced acc.", "Macro F1", "Weighted F1", "Cohen's kappa", "AUROC"]
T = [("binary", "MN, α MN vs. γ MN"), ("4class", "MN, 4 classes"), ("subtype", "RGC, 6 subtypes")]
def vals(base, variant, task, m):
    return D[(D.base == base) & (D.variant == variant) & (D.task == task)][m].dropna().values
NV = ("NV-Rep input", "+ NV-Rep")

if step in ("1", "2"):
    SIX = len(sys.argv) > 2 and sys.argv[2] == "six"; FOUR = len(sys.argv) > 2 and sys.argv[2] == "four"
    if FOUR: T = T + [("susceptibility_LOSO", "RGC vulnerability,\nheld-out subtype")]
    if not SIX: MET = ["Accuracy", "Macro_F1", "AUROC"]; MLAB = ["Accuracy", "Macro F1", "AUROC"]
    variant = "alone" if step == "1" else "+ NV-Rep"
    M = [(b, variant, b if step == "1" else f"{b} + NV-Rep", COL[b]) for b in BASES] + [(*NV, "NV-Rep", COL["NV-Rep"])]
    fig, axs = plt.subplots(1, len(T), figsize=(19, 5.6) if SIX else (19.5, 5.2) if FOUR else (15, 5.2), sharey=True, gridspec_kw={"wspace": 0.06})
    w = 0.16
    for ax, (t, tl) in zip(axs, T):
        for i, m in enumerate(MET):
            for j, (b, v, lab, c) in enumerate(M):
                x = vals(b, v, t, m); xc = i + (j - 2) * w
                ax.bar(xc, x.mean(), w - 0.025, color=c, zorder=2)
                ax.errorbar(xc, x.mean(), yerr=x.std(ddof=1), fmt="none", ecolor="#222222", elinewidth=.8, capsize=1.8, zorder=3)
        ax.set_xticks(range(len(MET)), MLAB, fontsize=11.5 if SIX else 12.5); ax.set_ylim(0, 1.02); ax.set_xlim(-.55, len(MET) - .45)
        ax.set_title(tl, fontsize=15, pad=8)
        if t == "susceptibility_LOSO":
            RB = pd.read_csv("random_baseline_LOSO.csv")[MET].mean()
            for i, m in enumerate(MET): ax.hlines(RB[m], i - .45, i + .45, color="black", ls="--", lw=1.3, zorder=5)
            ax.text(len(MET) - .5, .995, "Dashed line, random embedding", ha="right", va="top", fontsize=11, color="black"); ax.yaxis.grid(True, color="#e8e8e8", lw=.6, zorder=0); ax.tick_params(axis="x", length=0)
    axs[0].set_ylabel("Score (mean ± SD, 5 seeds)")
    for ax, l in zip(axs, "abcd"): ax.text(-0.06, 1.06, l, transform=ax.transAxes, fontsize=18, fontweight="bold")
    fig.legend(handles=[Patch(color=c, label=lab) for _, _, lab, c in M], frameon=False, ncol=5, loc="lower center",
               bbox_to_anchor=(.5, -.1), fontsize=13)
    name = ("abc_1_methods_alone" if step == "1" else "abc_2_with_nvrep") + ("_six" if SIX else "_four" if FOUR else "")
elif step == "3":
    MET = ["Accuracy", "Macro_F1", "AUROC"]; MSHORT = ["Accuracy", "Macro F1", "AUROC"]
    fig, axs = plt.subplots(3, 3, figsize=(13, 8.6), sharey=True, gridspec_kw={"hspace": 0.55, "wspace": 0.12})
    for r, (t, tl) in enumerate(T):
        for k, m in enumerate(MET):
            ax = axs[r, k]
            nv = vals(*NV, t, m).mean()
            ax.axvline(nv, color=COL["NV-Rep"], ls="--", lw=1.6, zorder=1)
            lo = []
            for j, b in enumerate(BASES):
                a0, a1 = vals(b, "alone", t, m).mean(), vals(b, "+ NV-Rep", t, m).mean(); y = len(BASES) - 1 - j
                ax.annotate("", xy=(a1, y), xytext=(a0, y), arrowprops=dict(arrowstyle="-|>", color="#888888", lw=1.4, shrinkA=5, shrinkB=5, mutation_scale=11), zorder=2)
                ax.scatter(a0, y, s=70, facecolor="white", edgecolor=COL[b], lw=2, zorder=3)
                ax.scatter(a1, y, s=70, color=COL[b], edgecolor="white", lw=1, zorder=4)
                lo += [a0, a1]
            lo = min(lo + [nv]); hi = max([nv] + [vals(b, "+ NV-Rep", t, m).mean() for b in BASES] + [vals(b, "alone", t, m).mean() for b in BASES])
            pad = max(.04, (hi - lo) * .12); ax.set_xlim(lo - pad, min(1.015, hi + pad))
            ax.set_ylim(-.6, len(BASES) - .4); ax.set_yticks(range(len(BASES)), BASES[::-1], fontsize=11.5)
            ax.xaxis.grid(True, color="#ececec", lw=.6, zorder=0); ax.tick_params(axis="x", labelsize=10)
            ax.locator_params(axis="x", nbins=4)
            if r == 0: ax.set_title(MSHORT[k], fontsize=13.5, pad=8)
        axs[r, 0].text(-0.5, 0.5, tl, transform=axs[r, 0].transAxes, rotation=90, va="center", ha="center", fontsize=14, fontweight="bold")
    h = [Line2D([], [], marker="o", ls="", mfc="white", mec="#555555", mew=2, ms=9, label="Base model alone"),
         Line2D([], [], marker="o", ls="", color="#555555", ms=9, label="Base model + NV-Rep module"),
         Line2D([], [], color=COL["NV-Rep"], ls="--", lw=1.6, label="NV-Rep (original pipeline)")]
    fig.legend(handles=h, frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(.5, -.03), fontsize=13)
    name = "abc_3_alone_vs_nvrep"
elif step == "5":
    from scipy import stats
    MET = ["Accuracy", "Macro_F1", "AUROC"]; MSHORT = ["Accuracy", "Macro F1", "AUROC"]
    MODELS = [("scVI", "scVI"), ("scGPT", "scGPT"), ("scFoundation", "scFoundation"), ("GenePT", "GenePT"), ("NV-Rep input", "NV-Rep")]
    YL = ["scVI", "scGPT", "scFoundation", "GenePT", "NV-Rep\n(stage 1 → full)"]
    fig, axs = plt.subplots(3, 3, figsize=(14, 10), sharex="col", gridspec_kw={"hspace": 0.28, "wspace": 0.1})
    rows = []
    for r, (t, tl) in enumerate(T):
        for k, m in enumerate(MET):
            ax = axs[r, k]; ax.axvline(0, color="#444444", lw=1, zorder=1)
            for j, (b, lab) in enumerate(MODELS):
                y = len(MODELS) - 1 - j
                A = D[(D.base == b) & (D.task == t)].pivot_table(index="seed", columns="variant", values=m)
                d = (A["+ NV-Rep"] - A["alone"]).values; mu = d.mean(); se = d.std(ddof=1) / np.sqrt(len(d))
                h = stats.t.ppf(.975, len(d) - 1) * se
                ax.scatter(d, y + np.random.default_rng(j + 10 * k).uniform(-.12, .12, len(d)), s=16, color=COL[lab], alpha=.55, lw=0, zorder=2)
                ax.plot([mu - h, mu + h], [y, y], color="black", lw=1.6, zorder=3)
                ax.scatter(mu, y, s=70, marker="D", color=COL[lab], edgecolor="black", lw=.9, zorder=4)
                rows.append(dict(task=t, metric=m, model=lab, n_seeds=len(d), mean_delta=mu, ci95_low=mu - h, ci95_high=mu + h))
            ax.set_yticks(range(len(MODELS)), YL[::-1] if k == 0 else [""] * len(MODELS), fontsize=11.5)
            ax.set_ylim(-.6, len(MODELS) - .4); ax.xaxis.grid(True, color="#ececec", lw=.6, zorder=0); ax.tick_params(axis="y", length=0)
            if r == 0: ax.set_title(MSHORT[k], fontsize=14.5, pad=8)
            if r == 2: ax.set_xlabel("Change after adding NV-Rep module\n(+ NV-Rep minus alone, same split)", fontsize=11.5)
        axs[r, 0].text(-0.42, 0.5, tl, transform=axs[r, 0].transAxes, rotation=90, va="center", ha="center", fontsize=14, fontweight="bold")
    h = [Line2D([], [], marker="o", ls="", color="#777777", alpha=.6, ms=6, label="One seed (paired split)"),
         Line2D([], [], marker="D", ls="-", color="black", mfc="#777777", ms=8, lw=1.6, label="Mean and 95% CI (t, n = 5)")]
    fig.legend(handles=h, frameon=False, ncol=2, loc="lower center", bbox_to_anchor=(.5, -.02), fontsize=13)
    pd.DataFrame(rows).round(4).to_csv("paired_delta_abc.csv", index=False)
    name = "abc_5_paired_delta"
elif step == "4ref":
    # each base model alone, the same model + NV-Rep module, and full NV-Rep as a fixed reference bar in every panel
    MET = ["Accuracy", "Macro_F1", "AUROC"]; MS = ["Acc.", "Macro\nF1", "AUROC"]
    if len(sys.argv) > 2 and sys.argv[2] == "four": T = T + [("susceptibility_LOSO", "RGC vulnerability,\nheld-out subtype")]
    def tint(h, f=.62):
        c = np.array([int(h[i:i + 2], 16) for i in (1, 3, 5)]) / 255; return tuple(c + (1 - c) * f)
    fig, axs = plt.subplots(len(T), 4, figsize=(17, 3.2 * len(T)), sharey=True, gridspec_kw={"hspace": 0.34, "wspace": 0.08})
    w = .26; NVC = COL["NV-Rep"]
    for r, (t, tl) in enumerate(T):
        lo = -.65 if t == "susceptibility_LOSO" else 0
        for k, b in enumerate(BASES):
            ax = axs[r, k]; c = COL[b]
            for i, m in enumerate(MET):
                a0, a1, an = vals(b, "alone", t, m), vals(b, "+ NV-Rep", t, m), vals(*NV, t, m)
                for off, v, fc in ((-w, a0, tint(c)), (0, a1, c), (w, an, NVC)):
                    ax.bar(i + off, v.mean(), w - .03, color=fc, zorder=2)
                    ax.errorbar(i + off, v.mean(), yerr=v.std(ddof=1), fmt="none", ecolor="#222222", elinewidth=.8, capsize=1.6, zorder=3)
                d = a1.mean() - a0.mean(); d = 0.0 if abs(d) < .005 else d
                ax.text(i - w / 2, max(a0.mean() + a0.std(), a1.mean() + a1.std(), 0) + .03, "0" if round(d * 100) == 0 else f"{d * 100:+.0f}", ha="center", fontsize=10,
                        fontweight="bold" if abs(d) >= .05 else "normal", color="black" if d >= 0 else "#b00020")
            ax.set_xticks(range(3), MS, fontsize=11); ax.set_yticks([0, .2, .4, .6, .8, 1.0])
            ax.yaxis.grid(True, color="#ececec", lw=.6, zorder=0); ax.tick_params(axis="x", length=0); ax.axhline(0, color="#444444", lw=.8)
            if r == 0: ax.set_title(b, fontsize=14, pad=8, color="black")
        axs[r, 0].set_ylabel(tl, fontsize=13, fontweight="bold")
    for ax in axs.ravel(): ax.set_ylim(0, 1.12)
    h = [Patch(color=tint("#555555"), label="Model alone"), Patch(color="#555555", label="Model + NV-Rep module"), Patch(color=NVC, label="NV-Rep"),
         Line2D([], [], ls="", label="Number above bars, change after adding the NV-Rep module (percentage points)")]
    fig.legend(handles=h, frameon=False, ncol=4, loc="lower center", bbox_to_anchor=(.5, -.03 if len(T) == 3 else .0), fontsize=12.5)
    name = "abc_4ref_models_with_nvrep" + ("_four" if len(T) == 4 else "")
else:
    MET = ["Accuracy", "Macro_F1", "AUROC"]; MS = ["Acc.", "Macro\nF1", "AUROC"]
    MODELS = [("scVI", "scVI"), ("scGPT", "scGPT"), ("scFoundation", "scFoundation"), ("GenePT", "GenePT"), ("NV-Rep input", "NV-Rep")]
    def tint(h, f=.62):
        c = np.array([int(h[i:i + 2], 16) for i in (1, 3, 5)]) / 255; return tuple(c + (1 - c) * f)
    fig, axs = plt.subplots(3, 5, figsize=(19, 9.6), sharey=True, gridspec_kw={"hspace": 0.32, "wspace": 0.08})
    w = .36
    for r, (t, tl) in enumerate(T):
        for k, (b, lab) in enumerate(MODELS):
            ax = axs[r, k]; c = COL[lab]
            for i, m in enumerate(MET):
                a0, a1 = vals(b, "alone", t, m), vals(b, "+ NV-Rep", t, m)
                for off, v, fc in ((-w / 2, a0, tint(c)), (w / 2, a1, c)):
                    ax.bar(i + off, v.mean(), w - .03, color=fc, zorder=2)
                    ax.errorbar(i + off, v.mean(), yerr=v.std(ddof=1), fmt="none", ecolor="#222222", elinewidth=.8, capsize=1.8, zorder=3)
                d = a1.mean() - a0.mean(); d = 0.0 if abs(d) < .005 else d
                ax.text(i, max(a0.mean() + a0.std(), a1.mean() + a1.std()) + .03, "0" if round(d * 100) == 0 else f"{d * 100:+.0f}", ha="center", fontsize=10.5,
                        fontweight="bold" if abs(d) >= .05 else "normal", color="black" if d >= 0 else "#b00020")
            ax.set_xticks(range(3), MS, fontsize=11); ax.set_ylim(0, 1.12); ax.set_yticks([0, .2, .4, .6, .8, 1.0])
            ax.yaxis.grid(True, color="#ececec", lw=.6, zorder=0); ax.tick_params(axis="x", length=0)
            if r == 0: ax.set_title(lab if lab != "NV-Rep" else "NV-Rep input\n(stage 1)", fontsize=14, pad=8, color="black")
        axs[r, 0].set_ylabel(tl, fontsize=13.5, fontweight="bold")
    h = [Patch(color=tint("#555555"), label="Model alone"), Patch(color="#555555", label="Model + NV-Rep module"),
         Line2D([], [], ls="", label="Number above bars, change after adding NV-Rep (percentage points)")]
    fig.legend(handles=h, frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(.5, -.02), fontsize=13)
    name = "abc_4_each_model_plus_nvrep"
fig.savefig(f"slidefigs/{name}.png", dpi=220, bbox_inches="tight", facecolor="white"); fig.savefig(f"slidefigs/{name}.pdf", bbox_inches="tight")
print(name)
