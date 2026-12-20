import os as _os; WORK = _os.environ.get("NVREP_WORK", _os.path.dirname(_os.path.abspath(__file__))); UPLOADS = _os.environ.get("NVREP_UPLOADS", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data"))  # configurable paths, see README
"""All metrics for each representation alone and + NV-Rep: delta heatmap and full table."""
import numpy as np, pandas as pd, matplotlib, glob
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import TwoSlopeNorm
F = UPLOADS + "/NV-Rep-baseline/_fonts"
for f in ["arial.ttf", "arialbd.ttf"]: font_manager.fontManager.addfont(f"{F}/{f}")
plt.rcParams.update({"font.family": "Arial", "font.size": 12, "text.color": "black", "axes.labelcolor": "black", "xtick.color": "black", "ytick.color": "black"})
D = pd.concat([pd.read_csv(f) for f in sorted(glob.glob("fmplus2/*_*.csv") + glob.glob("fmplus2_scFoundation/*_*.csv"))])
D = D.drop_duplicates(subset=[c for c in ["dataset", "task", "base", "variant", "seed", "split"] if c in D.columns])  # same run can sit in both folders
D = D[D.task != "susceptibility_LOSO"].replace({"susceptibility_LOSO_pooled": "susceptibility_LOSO"}); D.to_csv("res_fm_plus_nvrep_allmetrics.csv", index=False)
MET = ["Accuracy", "Balanced_acc", "Macro_F1", "Weighted_F1", "Kappa", "AUROC", "AUPRC"]
MLAB = ["Accuracy", "Balanced\naccuracy", "Macro F1", "Weighted\nF1", "Cohen's\nkappa", "AUROC", "AUPRC"]
B = [b for b in ["scVI", "scGPT", "scFoundation", "GenePT", "NV-Rep input"] if b in D.base.unique()]
T = [("binary", "MN α vs. γ"), ("4class", "MN 4-class"), ("subtype", "RGC 6 subtypes"), ("susceptibility_LOSO", "RGC vulnerability, held-out subtype")]
mean = D.groupby(["task", "base", "variant"])[MET].mean(); sd = D.groupby(["task", "base", "variant"])[MET].std()
# full table
rows = []
for t, tl in T:
    for b in B:
        for v in ["alone", "+ NV-Rep"]:
            r = {"Task": tl, "Representation": b, "Variant": v}
            for m in MET:
                mu, s = mean.loc[(t, b, v), m], sd.loc[(t, b, v), m]
                r[m.replace("_", " ")] = "" if pd.isna(mu) else f"{mu:.3f} ± {s:.3f}"
            rows.append(r)
pd.DataFrame(rows).to_csv("table_fm_plus_nvrep_allmetrics.csv", index=False)
# delta heatmap
fig, axs = plt.subplots(2, 2, figsize=(14, 10), gridspec_kw={"hspace": 0.55, "wspace": 0.3}); axs = axs.ravel()
norm = TwoSlopeNorm(vmin=-0.1, vcenter=0, vmax=0.4)
for ax, (t, tl) in zip(axs, T):
    A = np.array([[mean.loc[(t, b, "alone"), m] for m in MET] for b in B]); P = np.array([[mean.loc[(t, b, "+ NV-Rep"), m] for m in MET] for b in B])
    Dl = P - A; im = ax.imshow(np.nan_to_num(Dl), cmap="RdBu_r", norm=norm, aspect="auto")
    for i in range(len(B)):
        for j in range(len(MET)):
            if np.isnan(Dl[i, j]): ax.text(j, i, "n/a", ha="center", va="center", fontsize=10, color="#777777"); continue
            ax.text(j, i, f"{Dl[i,j]:+.2f}", ha="center", va="center", fontsize=12.5,
                    color="white" if abs(Dl[i, j]) > 0.25 else "black")
    ax.set_xticks(range(len(MET)), [m.replace("\n", " ") for m in MLAB], fontsize=11.5, rotation=35, ha="right", rotation_mode="anchor"); ax.set_yticks(range(len(B)), [b if b != "NV-Rep input" else "NV-Rep input\n(= NV-Rep)" for b in B], fontsize=11.5)
    ax.set_title(tl, fontsize=14); ax.tick_params(length=0)
    for s_ in ax.spines.values(): s_.set_visible(False)
for ax, l in zip(axs, "abcd"): ax.text(-0.2, 1.08, l, transform=ax.transAxes, fontsize=18, fontweight="bold")
cb = fig.colorbar(im, ax=axs, shrink=0.6, pad=0.02); cb.set_label("Change with the NV-Rep module (+ NV-Rep minus alone)")
fig.savefig("slidefigs/fm_plus_nvrep_metrics.png", dpi=220, bbox_inches="tight", facecolor="white"); fig.savefig("slidefigs/fm_plus_nvrep_metrics.pdf", bbox_inches="tight")
pd.set_option("display.width", 250); print(pd.DataFrame(rows).to_string())
