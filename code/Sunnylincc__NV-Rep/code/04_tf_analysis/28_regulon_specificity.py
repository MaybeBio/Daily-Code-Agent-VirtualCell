"""Step 28. Regulon specificity and regulon modules, from the pySCENIC output already produced.

Two analyses, both standard in the regulon literature and neither needing new data.

1. Regulon specificity score (RSS)
   For each regulon and each RGC type, how concentrated is that regulon's activity in that type.
   The score is built from the Jensen-Shannon divergence between the regulon's activity
   distribution over cells and an indicator distribution that is flat inside one type and zero
   outside it, as introduced by Suo et al. and used by pySCENIC. A regulon active everywhere
   scores low for every type; one confined to a type scores high for that type.

   This answers the question the project started from. Do the susceptible types C28 and C36 have
   regulons of their own, or do they run the same regulons as everyone else at different levels?

2. Regulon modules
   Regulon activity is averaged per type, correlated between regulons across the 43 types, and
   clustered. Each module then gets one score per type, and that score is correlated with 2-week
   survival. This is the module logic of Jacobi et al. 2022 applied to regulons rather than genes,
   so a module is named by the transcription factors that define it and can be perturbed.

   Each module is also compared with random regulon sets of the same size, because a module of
   twenty regulons will correlate with something.

Inputs
    data/scenic/auc_mtx.csv                 cells by regulons, from step 6b
    data/processed/cell_labels_all_timepoints.csv

Outputs (results/28_regulon_specificity/)
    rss_matrix.csv              regulon by type specificity score
    rss_top_per_type.csv        the most specific regulons of every type
    regulon_modules.csv         module membership and the survival correlation of each module
    module_scores.csv           one score per type per module
    r1_rss_<type>               the classic RSS rank plot for a type
    r2_regulon_heatmap          regulon activity across types, ordered by survival
    r3_modules                  module correlation with survival

Usage
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 28_regulon_specificity.py
    python 28_regulon_specificity.py --types 28_FmidiOFF 36_Novel 33_M1 43_AlphaONS --top 8
"""
import _paths as _P  # shared folders, see _paths.py
import argparse
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager
from matplotlib.colors import LogNorm
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform
from scipy.stats import spearmanr

try:                                    # labels are repositioned so they do not overlap
    from adjustText import adjust_text
except ImportError:                     # pip install adjustText
    adjust_text = None

ap = argparse.ArgumentParser()
ap.add_argument("--root", default=str(_P.ROOT))
ap.add_argument("--types", nargs="+",
                default=["28_FmidiOFF", "36_Novel", "33_M1", "43_AlphaONS"])
ap.add_argument("--top", type=int, default=6, help="regulons labelled on each RSS plot")
ap.add_argument("--modules", type=int, default=6, help="number of regulon modules")
ap.add_argument("--random-sets", type=int, default=1000)
ap.add_argument("--min-cells", type=int, default=20)
A = ap.parse_args()

ROOT = Path(A.root)
PROC = ROOT / "data" / "processed"
SCENIC = ROOT / "data" / "scenic"
OUT = ROOT / "results" / "28_regulon_specificity"
OUT.mkdir(parents=True, exist_ok=True)
RED, BLUE, GREY, INK = "#C62828", "#1F5FA8", "#9E9E9E", "#222222"


def require_arial():
    have = {f.name for f in font_manager.fontManager.ttflist}
    if "Arial" not in have:
        for fn in ("arial.ttf", "arialbd.ttf", "ariali.ttf", "arialbi.ttf"):
            p = _P.FONT_DIR / fn
            if p.exists():
                font_manager.fontManager.addfont(str(p))
        have = {f.name for f in font_manager.fontManager.ttflist}
    if "Arial" not in have:
        raise RuntimeError("Arial font not found. Figures must use Arial; install Arial and re-run.")


require_arial()
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial"], "font.weight": "bold",
                     "axes.labelweight": "bold", "axes.titleweight": "bold", "pdf.fonttype": 42,
                     "ps.fonttype": 42})


def save(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"{stem}.{ext}", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    fonts = set(re.findall(rb"/BaseFont\s*/(?:[A-Z]{6}\+)?([A-Za-z0-9\-,]+)",
                           (OUT / f"{stem}.pdf").read_bytes()))
    bad = [f.decode() for f in fonts if not f.startswith(b"Arial")]
    if bad:
        raise RuntimeError(f"{stem}.pdf contains non-Arial fonts: {bad}")
    print(f"    saved {stem}")


# ---------------------------------------------------------------- 1. inputs
auc_file = SCENIC / "auc_mtx.csv"
if not auc_file.exists():
    raise SystemExit(f"{auc_file} not found. Run 06a and 06b first, they write the AUCell matrix.")
print("[1] reading the AUCell matrix")
auc = pd.read_csv(auc_file, index_col=0)
auc.columns = [c.replace("(+)", "").strip() for c in auc.columns]
lab = pd.read_csv(PROC / "cell_labels_all_timepoints.csv")
lab = lab[lab["type"].notna() & (lab["type"] != "Unassigned")]
cell2type = lab.set_index("cell")["type"]
auc = auc[auc.index.isin(cell2type.index)]
ty = cell2type.reindex(auc.index)
keep = ty.value_counts()
keep = keep[keep >= A.min_cells].index
auc = auc[ty.isin(keep)]
ty = ty.reindex(auc.index)
print(f"    {auc.shape[0]:,} cells, {auc.shape[1]} regulons, {ty.nunique()} types")

cnt = pd.crosstab(lab["type"], lab["timepoint"])
share = cnt / cnt.sum(0)
surv = (share["2w"] / share["control"])[cnt["control"] >= 20]
y = np.log2(surv.clip(lower=0.02))
types = [t for t in ty.unique() if t in y.index]
print(f"    survival known for {len(types)} of them")


# ---------------------------------------------------------------- 2. RSS
def jsd(p, q):
    """Jensen-Shannon divergence between two probability vectors."""
    m = 0.5 * (p + q)

    def kl(a, b):
        mask = a > 0
        return float(np.sum(a[mask] * np.log2(a[mask] / b[mask])))

    return 0.5 * kl(p, m) + 0.5 * kl(q, m)


print("[2] regulon specificity score, one value per regulon and type")
X = auc.to_numpy(float)
X = np.clip(X, 0, None)
col_sum = X.sum(0)
P = X / np.where(col_sum > 0, col_sum, 1.0)              # one distribution per regulon
rss = pd.DataFrame(index=auc.columns, columns=types, dtype=float)
tyv = ty.to_numpy()
for t in types:
    q = (tyv == t).astype(float)
    q = q / q.sum()
    rss[t] = [1.0 - np.sqrt(max(jsd(P[:, j], q), 0.0)) for j in range(P.shape[1])]
rss.index.name = "regulon"
rss.round(4).to_csv(OUT / "rss_matrix.csv")

rows = []
for t in types:
    s = rss[t].sort_values(ascending=False)
    for rank, (r, v) in enumerate(s.head(10).items(), 1):
        rows.append({"type": t, "rank": rank, "regulon": r, "rss": v})
pd.DataFrame(rows).round(4).to_csv(OUT / "rss_top_per_type.csv", index=False)
for t in A.types:
    if t in rss.columns:
        s = rss[t].sort_values(ascending=False)
        print(f"    {t:14s} {', '.join(f'{r} {v:.3f}' for r, v in s.head(5).items())}")

# How specific is specific. The spread of RSS within a type says whether any regulon stands out.
spread = pd.DataFrame({"type": types,
                       "rss_max": [rss[t].max() for t in types],
                       "rss_median": [rss[t].median() for t in types]})
spread["gap_top_to_median"] = spread.rss_max - spread.rss_median
print(f"    the gap between the most specific regulon and the median is "
      f"{spread.gap_top_to_median.min():.3f} to {spread.gap_top_to_median.max():.3f} across types")

# ---------------------------------------------------------------- 3. modules
print(f"[3] regulon modules, {A.modules} of them")
mean_act = auc.groupby(tyv).mean().reindex(types)
z = (mean_act - mean_act.mean(0)) / (mean_act.std(0) + 1e-9)
C = np.corrcoef(z.T.to_numpy())
C = np.nan_to_num(C)
d = np.clip(1 - C, 0, 2)
np.fill_diagonal(d, 0.0)
link = linkage(squareform(d, checks=False), method="average")
mod = fcluster(link, A.modules, criterion="maxclust")
modules = pd.DataFrame({"regulon": mean_act.columns, "module": mod})

yv = y.reindex(types).to_numpy()
rng = np.random.default_rng(0)
mrows, srows = [], []
for m in sorted(set(mod)):
    members = list(modules.loc[modules.module == m, "regulon"])
    score = z[members].mean(1)
    r = spearmanr(score.to_numpy(), yv)
    null = []
    for _ in range(A.random_sets):
        gg = rng.choice(mean_act.columns, size=len(members), replace=False)
        null.append(spearmanr(z[list(gg)].mean(1).to_numpy(), yv).statistic)
    null = np.array(null)
    pv = (1 + int((np.abs(null) >= abs(r.statistic)).sum())) / (1 + len(null))
    mrows.append({"module": m, "n_regulons": len(members), "rho_vs_survival": r.statistic,
                  "p": r.pvalue, "p_vs_random": pv, "regulons": " ".join(members)})
    for t in types:
        srows.append({"type": t, "module": m, "score": float(score[t]),
                      "log2_survival": float(y[t])})
    print(f"    module {m}: {len(members):3d} regulons, rho {r.statistic:+.2f}, P {r.pvalue:.3f}, "
          f"vs random {pv:.3f}")
mm = pd.DataFrame(mrows)
modules.merge(mm[["module", "rho_vs_survival", "p", "p_vs_random"]], on="module") \
    .round(4).to_csv(OUT / "regulon_modules.csv", index=False)
pd.DataFrame(srows).round(4).to_csv(OUT / "module_scores.csv", index=False)

# ---------------------------------------------------------------- 4. figures
for t in A.types:
    if t not in rss.columns:
        continue
    s = rss[t].sort_values(ascending=False)
    fig, ax = plt.subplots(figsize=(4.0, 3.6))
    ax.scatter(range(len(s)), s.to_numpy(), s=12, color=GREY, edgecolor="none")
    top = s.head(A.top)
    ax.scatter(range(len(top)), top.to_numpy(), s=26, color=RED, edgecolor=INK, lw=0.5, zorder=3)
    texts = [ax.text(i, v, r, fontsize=8, color=RED) for i, (r, v) in enumerate(top.items())]
    if adjust_text is not None and texts:
        adjust_text(texts, ax=ax, expand=(1.2, 1.6), only_move={"text": "xy"},
                    arrowprops=dict(arrowstyle="-", color=GREY, lw=0.5))
    ax.set_xlabel("regulons, ranked", fontsize=9)
    ax.set_ylabel("regulon specificity score", fontsize=9)
    ax.set_title(f"{t}", fontsize=11)
    ax.tick_params(labelsize=8)
    ax.set_xlim(-2, len(s) * 1.35)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    save(fig, f"r1_rss_{t}")

order = list(y.reindex(types).sort_values().index)
M = z.reindex(order).T
lim = float(np.nanpercentile(np.abs(M.to_numpy()), 98)) or 1.0
fig = plt.figure(figsize=(10.0, 0.16 * M.shape[0] + 2.4))
gs = fig.add_gridspec(2, 1, height_ratios=[0.30, 0.16 * M.shape[0]], hspace=0.08)
axb = fig.add_subplot(gs[0])
sn = LogNorm(vmin=max(surv.min(), 0.02), vmax=surv.max())
axb.imshow(surv.reindex(order).clip(lower=sn.vmin).values[None, :], aspect="auto", cmap="Greys",
           norm=sn)
axb.set_yticks([0], ["Survival"], fontsize=7)
axb.set_xticks([])
for sp in axb.spines.values():
    sp.set_visible(False)
ax = fig.add_subplot(gs[1])
im = ax.imshow(M.to_numpy(), aspect="auto", cmap="RdBu_r", vmin=-lim, vmax=lim)
ax.set_yticks(range(M.shape[0]), M.index, fontsize=5.5)
ax.set_xticks(range(len(order)), ["C" + s.split("_")[0] for s in order], rotation=90, fontsize=5.5)
for lb, t in zip(ax.get_xticklabels(), order):
    if t in ("28_FmidiOFF", "36_Novel"):
        lb.set_color(RED)
    elif t in ("33_M1", "43_AlphaONS"):
        lb.set_color(BLUE)
ax.set_xlabel("RGC types, ordered by 2-week survival", fontsize=8)
cb = fig.colorbar(im, ax=ax, fraction=0.012, pad=0.01)
cb.set_label("regulon activity, z across types", fontsize=7)
cb.ax.tick_params(labelsize=6)
fig.suptitle("Regulon activity across RGC types", fontsize=11, y=0.995)
save(fig, "r2_regulon_heatmap")

fig, ax = plt.subplots(figsize=(4.6, 0.42 * len(mm) + 1.4))
mm2 = mm.sort_values("rho_vs_survival")
cols = [RED if v < 0 else BLUE for v in mm2.rho_vs_survival]
ax.barh(range(len(mm2)), mm2.rho_vs_survival, color=cols, edgecolor=INK, lw=0.5, height=0.65)
for i, r in enumerate(mm2.itertuples()):
    if r.p_vs_random < 0.05:
        ax.text(r.rho_vs_survival + (0.02 if r.rho_vs_survival >= 0 else -0.02), i, "*",
                fontsize=12, va="center", ha="left" if r.rho_vs_survival >= 0 else "right")
ax.set_yticks(range(len(mm2)), [f"module {r.module}\n({r.n_regulons} regulons)"
                                for r in mm2.itertuples()], fontsize=8)
ax.axvline(0, color=INK, lw=0.8)
ax.margins(x=0.15)
ax.set_xlabel("Spearman rho against 2-week survival", fontsize=9)
ax.set_title("Regulon modules and survival", fontsize=10)
ax.tick_params(axis="x", labelsize=8)
for sp in ("top", "right", "left"):
    ax.spines[sp].set_visible(False)
fig.text(0.02, -0.03, "* beyond random regulon sets of the same size (P < 0.05)", fontsize=7.5,
         color=GREY)
save(fig, "r3_modules")

print(f"\n[4] done. {OUT}")
print("    rss_top_per_type.csv says whether C28 and C36 have regulons of their own.")
print("    regulon_modules.csv says which groups of regulons track survival.")
