import os as _os; WORK = _os.environ.get("NVREP_WORK", _os.path.dirname(_os.path.abspath(__file__))); UPLOADS = _os.environ.get("NVREP_UPLOADS", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data"))  # configurable paths, see README
"""Supplementary figures. Usage: python fig_supp.py <name>
names: full, perclass, loso, supervised, compute"""
import sys, glob, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
F = f"{UPLOADS}/NV-Rep-baseline/_fonts" if "UPLOADS" in dir() else UPLOADS + "/NV-Rep-baseline/_fonts"
for f in ["arial.ttf", "arialbd.ttf"]: font_manager.fontManager.addfont(f"{F}/{f}")
plt.rcParams.update({"font.family": "Arial", "font.size": 13, "axes.spines.top": False, "axes.spines.right": False,
                     "text.color": "black", "axes.labelcolor": "black", "xtick.color": "black", "ytick.color": "black", "axes.edgecolor": "#444444"})
COL = {"scVI": "#A7C4A3", "scGPT": "#B9A7D6", "scFoundation": "#6BA7B7", "GenePT": "#D88C9A", "NV-Rep": "#4C6C9A",
       "scANVI": "#BDBDBD", "CellTypist": "#8A8A8A"}
MAIN = ["scVI", "scGPT", "scFoundation", "GenePT", "NV-Rep"]; SUPREF = ["scANVI", "CellTypist"]
T3 = [("MN", "binary", "MN, α MN vs. γ MN"), ("MN", "4class", "MN, 4 classes"), ("RGC", "subtype", "RGC, 6 subtypes")]
name = sys.argv[1]
def save(fig, fn):
    fig.savefig(f"slidefigs/{fn}.png", dpi=220, bbox_inches="tight", facecolor="white"); fig.savefig(f"slidefigs/{fn}.pdf", bbox_inches="tight"); print(fn)
def letters(axs, x=-0.12):
    for ax, l in zip(np.ravel(axs), "abcdefgh"): ax.text(x, 1.08, l, transform=ax.transAxes, fontsize=18, fontweight="bold")

# ---------- main-five helpers
D5 = None
def main5():
    D = pd.read_csv("res_fm_plus_nvrep_allmetrics.csv")
    D = D[((D.variant == "alone") & D.base.isin(["scVI", "scGPT", "scFoundation", "GenePT"])) | ((D.base == "NV-Rep input") & (D.variant == "+ NV-Rep"))].copy()
    D["method"] = D.base.replace({"NV-Rep input": "NV-Rep"}); return D

if name == "full":
    D = main5(); RB = pd.read_csv("random_baseline_LOSO.csv")
    MET = ["Accuracy", "Balanced_acc", "Macro_F1", "Weighted_F1", "Kappa", "AUROC", "AUPRC"]
    MLAB = ["Accuracy", "Balanced\naccuracy", "Macro\nF1", "Weighted\nF1", "Cohen's\nkappa", "AUROC", "AUPRC"]
    T4 = [("binary", "MN, α MN vs. γ MN"), ("4class", "MN, 4 classes"), ("subtype", "RGC, 6 subtypes"), ("susceptibility_LOSO", "RGC vulnerability, held-out subtype")]
    fig, axs = plt.subplots(2, 2, figsize=(17, 10), gridspec_kw={"hspace": 0.35, "wspace": 0.1}); axs = axs.ravel(); w = .16
    rows = []
    for ax, (t, tl) in zip(axs, T4):
        for i, m in enumerate(MET):
            for j, mm in enumerate(MAIN):
                v = D[(D.task == t) & (D.method == mm)][m].dropna().values
                x = i + (j - 2) * w; ax.bar(x, v.mean(), w - .025, color=COL[mm], zorder=2)
                ax.errorbar(x, v.mean(), yerr=v.std(ddof=1), fmt="none", ecolor="#222222", elinewidth=.8, capsize=1.6, zorder=3)
                rows.append(dict(task=tl, metric=m, method=mm, mean=v.mean(), sd=v.std(ddof=1), n_seeds=len(v)))
            if t == "susceptibility_LOSO" and m in RB:
                ax.hlines(RB[m].mean(), i - .45, i + .45, color="black", ls="--", lw=1.2, zorder=5)
        ax.set_xticks(range(len(MET)), MLAB, fontsize=11); ax.set_title(tl, fontsize=14.5)
        ax.set_ylim(-.65 if t == "susceptibility_LOSO" else 0, 1.02); ax.yaxis.grid(True, color="#ececec", lw=.6, zorder=0)
        ax.axhline(0, color="#444444", lw=.8); ax.tick_params(axis="x", length=0)
        if t == "susceptibility_LOSO": ax.text(6.5, .98, "Dashed line, random embedding", ha="right", va="top", fontsize=10.5)
    for k in (0, 2): axs[k].set_ylabel("Score (mean ± SD, 5 seeds)")
    letters(axs, -.07)
    fig.legend(handles=[Patch(color=COL[m], label=m) for m in MAIN], frameon=False, ncol=5, loc="lower center", bbox_to_anchor=(.5, .0), fontsize=13)
    save(fig, "supp_full_metrics")
    R = pd.DataFrame(rows); R["mean ± SD"] = R.apply(lambda r: f"{r['mean']:.3f} ± {r['sd']:.3f}", axis=1)
    W = R.pivot_table(index=["task", "metric"], columns="method", values="mean ± SD", aggfunc="first", sort=False)[MAIN]
    with pd.ExcelWriter("Table_S1_full_metrics.xlsx") as xw:
        W.to_excel(xw, sheet_name="mean_sd"); R.round(4).to_excel(xw, sheet_name="long", index=False)
    print("Table_S1_full_metrics.xlsx")

if name == "loso":
    L = pd.read_csv("res_loso_splits.csv")   # merge_nested.py; NV-Rep with K chosen by nested validation
    L = L[(L.task == "susceptibility_LOSO") & (((L.variant == "alone") & L.base.isin(["scVI", "scGPT", "scFoundation", "GenePT"])) | ((L.base == "NV-Rep input") & (L.variant == "+ NV-Rep")))].copy()
    L["method"] = L.base.replace({"NV-Rep input": "NV-Rep"})
    M = L.groupby(["split", "method"]).Accuracy.mean().unstack()[MAIN]
    info = L.groupby("split").agg(lab=("true_label", "first"), n=("n_test", "first"))
    order = info.sort_values(["lab", "split"]).index; M = M.loc[order]; info = info.loc[order]
    from matplotlib.colors import LinearSegmentedColormap
    cm = LinearSegmentedColormap.from_list("nv", ["#FFFFFF", COL["NV-Rep"]])
    fig, ax = plt.subplots(figsize=(9.5, 5.6))
    ax.imshow(M.values, cmap=cm, vmin=0, vmax=1, aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M.values[i, j]; ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=13, color="white" if v > .7 else "black")
    ax.set_xticks(range(len(MAIN)), MAIN, fontsize=13); ax.xaxis.tick_top()
    ax.set_yticks(range(len(order)), [f"C{s}  ({info.lab[s].lower()}, n = {int(info.n[s])})" for s in order], fontsize=12.5)
    for s in ax.spines.values(): s.set_visible(False)
    ax.tick_params(length=0)
    sm = matplotlib.cm.ScalarMappable(matplotlib.colors.Normalize(0, 1), cm); cb = fig.colorbar(sm, ax=ax, fraction=.04, pad=.02)
    cb.set_label("Fraction of cells whose vulnerability is called correctly", fontsize=11.5); cb.outline.set_visible(False)
    fig.text(.5, .02, "Each subtype is held out in turn; mean of five seeds.", ha="center", fontsize=11.5)
    save(fig, "supp_loso_per_subtype"); M.round(3).to_csv("supp_loso_per_subtype.csv")

if name == "perclass":
    from sklearn.metrics import f1_score
    from matplotlib.colors import LinearSegmentedColormap
    P = pd.concat([pd.read_csv(f) for f in sorted(glob.glob("supp/*_pred.csv")) if "LOSO" not in f])
    cm = LinearSegmentedColormap.from_list("nv", ["#FFFFFF", COL["NV-Rep"]])
    PAN = [("RGC", "subtype", "RGC, 6 subtypes"), ("MN", "4class", "MN, 4 classes")]
    fig, axs = plt.subplots(1, 2, figsize=(17, 5.4), gridspec_kw={"wspace": 0.42, "width_ratios": [1, 1]})
    out = []
    for ax, (ds, t, tl) in zip(axs, PAN):
        s = P[(P.dataset == ds) & (P.task == t)]; cls = sorted(s.y_true.unique())
        M = np.zeros((len(cls), len(MAIN)))
        for j, m in enumerate(MAIN):
            f1 = [f1_score(g.y_true, g.y_pred, labels=cls, average=None) for _, g in s[s.method == m].groupby("seed")]
            M[:, j] = np.mean(f1, 0)
            for c, v in zip(cls, np.mean(f1, 0)): out.append(dict(dataset=ds, task=t, cls=c, method=m, F1=round(v, 4), n_seeds=len(f1)))
        ax.imshow(M, cmap=cm, vmin=0, vmax=1, aspect="auto")
        for i in range(M.shape[0]):
            for j in range(M.shape[1]):
                ax.text(j, i, f"{M[i, j]:.2f}", ha="center", va="center", fontsize=12.5, color="white" if M[i, j] > .7 else "black")
        n = s[s.method == MAIN[0]].groupby("y_true").size() / s.seed.nunique()
        ax.set_xticks(range(len(MAIN)), MAIN, fontsize=12.5); ax.xaxis.tick_top()
        NM = {"alpha_FF": "α FF MN", "alpha_FR": "α FR MN", "alpha_SF": "α SF MN", "gamma": "γ MN"}
        ax.set_yticks(range(len(cls)), [f"{NM.get(c, 'C' + c)}  (n = {int(n[c])})" for c in cls], fontsize=12.5)
        ax.set_title(tl, fontsize=15, pad=34); ax.tick_params(length=0)
        for sp_ in ax.spines.values(): sp_.set_visible(False)
    letters(axs, -.45)
    sm = matplotlib.cm.ScalarMappable(matplotlib.colors.Normalize(0, 1), cm); cb = fig.colorbar(sm, ax=axs, fraction=.02, pad=.02)
    cb.set_label("Per-class F1 (mean of five seeds)", fontsize=12); cb.outline.set_visible(False)
    fig.text(.45, -.02, "n, test cells per class in each split.", ha="center", fontsize=11.5)
    save(fig, "supp_per_class_f1"); pd.DataFrame(out).to_csv("supp_per_class_f1.csv", index=False)

if name == "compute":
    T = pd.concat([pd.read_csv("res_timing.csv"), pd.read_csv("res_timing_nested.csv")])
    get = lambda ds, m: float(T[(T.dataset == ds) & (T.method == m)].seconds.iloc[0])
    rows = []
    for ds, n in [("RGC", 575), ("MN", 3308)]:
        rows += [("NV-Rep", ds, n, get(ds, "NV-Rep, final model at chosen K"), "CPU"), ("GenePT", ds, n, get(ds, "GenePT"), "CPU"), ("scVI", ds, n, get(ds, "scVI"), "CPU"),
                 ("scGPT", ds, n, get(ds, "scGPT"), "CPU"), ("scFoundation", ds, n, {"RGC": 7 * 60 + 52, "MN": 55 * 60 + 2}[ds], "T4 GPU")]
    R = pd.DataFrame(rows, columns=["method", "dataset", "n_cells", "seconds", "hardware"])
    PAR = {"NV-Rep": 853120, "scVI": float(pd.read_csv("res_model_params.csv").set_index("method").parameters["scVI"]),
           "scGPT": 51330049, "scFoundation": 1.0e8, "GenePT": 0}
    order = ["NV-Rep", "GenePT", "scVI", "scGPT", "scFoundation"]
    COL = {"GenePT": "#DCE8EF", "scGPT": "#B4CFDB", "scFoundation": "#86B1C4", "scVI": "#5B8FAD", "NV-Rep": "#A895D3"}   # palette of the main figures
    fig, axs = plt.subplots(1, 2, figsize=(14, 5.2), gridspec_kw={"wspace": 0.62})
    for ax, ds, tl in [(axs[0], "RGC", "RGC, 575 cells"), (axs[1], "MN", "MN, 3,308 cells")]:
        s = R[R.dataset == ds].set_index("method").loc[order]
        y = np.arange(len(order))[::-1]
        ax.barh(y, s.seconds, color=[COL[m] for m in order], edgecolor="#7F8FA0", lw=.6, height=.62, zorder=2)
        for yi, (m, r) in zip(y, s.iterrows()):
            t = r.seconds; lab = f"{t:.1f} s" if t < 60 else f"{t / 60:.1f} min"
            ax.text(t * 1.15, yi, f"{lab}  ({r.hardware})", va="center", fontsize=12)
        ax.set_xscale("log"); ax.set_xlim(.5, 2e5); ax.set_yticks(y, order, fontsize=13); ax.set_xticks([1, 10, 100, 1e3, 1e4])
        ax.set_xlabel("Time to build the representation (s, log scale)"); ax.set_title(tl, fontsize=15)
        ax.xaxis.grid(True, color="#ececec", lw=.6, zorder=0); ax.tick_params(axis="y", length=0)
    letters(axs, -.3)
    save(fig, "supp_compute"); R.to_csv("supp_compute.csv", index=False)
