"""Step 29. Correlation plots across all 43 RGC types, for whichever factors you name.

Why this is worth drawing
  A ranking says a factor is near the top. A correlation plot says whether that ranking rests on a
  gradient across the whole atlas or on a few types at the ends. Factors that come out of a
  score computed on four types raise the question of whether they behave monotonically across all 43,
  which is the one to answer before they go any further.

Two panels per factor
  baseline    the level in uninjured cells of each type, against survival
  induction   the log2 change early after crush, against survival

  Each panel has one point per RGC type, a least squares line, Spearman rho with its P value, and
  C28, C36, C33 and C43 marked. The least squares line is drawn for the eye; the statistic quoted
  is the rank correlation, which does not assume a straight line.

  A percentile against all genes is printed on each panel, so a rho can be read against what any
  gene in this dataset reaches rather than in isolation.

Outputs (results/29_corplot/)
    corplot_values.csv       the plotted values for every factor and type
    corplot_stats.csv        rho, P and the all-gene percentile for every factor
    p1_corplot_<direction>   the panels, baseline and induction separately

Usage
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 29_corplot_43types.py --genes Atf3 Sox11 Pax6
    python 29_corplot_43types.py --genes Atf3 Sox11 Pax6 --cols 3 --direction induction
"""
import _paths as _P  # shared folders, see _paths.py
import argparse
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager
from scipy.stats import spearmanr

ap = argparse.ArgumentParser()
ap.add_argument("--root", default=str(_P.ROOT))
ap.add_argument("--genes", nargs="+", default=["Atf3", "Sox11", "Pax6"])
ap.add_argument("--direction", default="both", choices=["both", "baseline", "induction"])
ap.add_argument("--cols", type=int, default=4)
ap.add_argument("--min-cells", type=int, default=8)
A = ap.parse_args()

ROOT = Path(A.root)
PROC = ROOT / "data" / "processed"
OUT = ROOT / "results" / "29_corplot"
OUT.mkdir(parents=True, exist_ok=True)
EARLY = ["12h", "1d", "2d"]
EPS = 0.05
RED, BLUE, GREY, INK = "#C62828", "#1F5FA8", "#9E9E9E", "#222222"
MARK = {"28_FmidiOFF": ("C28", RED), "36_Novel": ("C36", RED),
        "33_M1": ("C33", BLUE), "43_AlphaONS": ("C43", BLUE)}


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


# ---------------------------------------------------------------- 1. data
print("[1] reading the pseudobulk written by step 17")
mean_df = pd.read_csv(PROC / "pseudobulk_mean.csv.gz", index_col=0, header=[0, 1])
mean_df.columns = pd.MultiIndex.from_tuples([(str(a), str(b)) for a, b in mean_df.columns])
ncell = pd.read_csv(PROC / "pseudobulk_n_cells.csv", index_col=[0, 1]).iloc[:, 0]
lab = pd.read_csv(PROC / "cell_labels_all_timepoints.csv")
lab = lab[lab["type"].notna() & (lab["type"] != "Unassigned")]
cnt = pd.crosstab(lab["type"], lab["timepoint"])
share = cnt / cnt.sum(0)
surv = (share["2w"] / share["control"])[cnt["control"] >= 20]
y = np.log2(surv.clip(lower=0.02))
have_early = [t for t in EARLY if t in set(mean_df.columns.get_level_values(1))]
types = [t for t in y.index if (t, "control") in mean_df.columns]
use = [t for t in types if ncell.get((t, "control"), 0) >= A.min_cells
       and sum(ncell.get((t, p), 0) for p in have_early) >= A.min_cells]
yv = y.reindex(use).to_numpy()
ctrl = mean_df.loc[:, [(t, "control") for t in use]]
ctrl.columns = use
early = sum(mean_df.loc[:, [(t, p) for t in use]].set_axis(use, axis=1) for p in have_early) \
    / len(have_early)
ind = np.log2((early + EPS) / (ctrl + EPS))
print(f"    {len(use)} types, {mean_df.shape[0]:,} genes")

genes = [g for g in A.genes if g in mean_df.index]
missing = [g for g in A.genes if g not in mean_df.index]
if missing:
    print(f"    [!] not found and skipped: {', '.join(missing)}")
if not genes:
    raise SystemExit("none of the requested factors is in the data")


def fast_spearman(M, yy):
    R = pd.DataFrame(M).rank(axis=1).to_numpy()
    ry = pd.Series(yy).rank().to_numpy()
    R = R - R.mean(1, keepdims=True)
    ry = ry - ry.mean()
    den = np.sqrt((R ** 2).sum(1) * (ry ** 2).sum())
    with np.errstate(divide="ignore", invalid="ignore"):
        return (R @ ry) / np.where(den > 0, den, np.nan)


# The whole-genome distribution, so a rho can be placed rather than quoted alone.
print("[2] all-gene background for both directions")
bg = {"baseline": fast_spearman(ctrl.to_numpy(float), yv),
      "induction": fast_spearman(np.nan_to_num(ind.to_numpy(float)), yv)}
bg = {k: v[np.isfinite(v)] for k, v in bg.items()}

# ---------------------------------------------------------------- 2. the panels
rows, stats = [], []
DIRS = ["baseline", "induction"] if A.direction == "both" else [A.direction]
for d in DIRS:
    src = ctrl if d == "baseline" else ind
    n = len(genes)
    ncol = min(A.cols, n)
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(2.95 * ncol + 0.5, 2.95 * nrow + 0.8),
                             squeeze=False)
    for k, g in enumerate(genes):
        ax = axes[k // ncol][k % ncol]
        xv = src.loc[g].to_numpy(float)
        ok = np.isfinite(xv) & np.isfinite(yv)
        r = spearmanr(xv[ok], yv[ok])
        pct = float(100 * (np.abs(bg[d]) < abs(r.statistic)).mean())
        ax.scatter(xv, yv, s=26, color=GREY, edgecolor=INK, lw=0.5, zorder=3)
        if ok.sum() >= 3 and np.ptp(xv[ok]) > 0:
            b1, b0 = np.polyfit(xv[ok], yv[ok], 1)
            xs = np.linspace(np.min(xv[ok]), np.max(xv[ok]), 50)
            ax.plot(xs, b0 + b1 * xs, color=INK, lw=1.0, ls="--", zorder=2)
        for t, (lbl, c) in MARK.items():
            if t in use:
                i = use.index(t)
                ax.scatter([xv[i]], [yv[i]], s=46, color=c, edgecolor=INK, lw=0.6, zorder=4)
                ax.annotate(lbl, (xv[i], yv[i]), fontsize=7.5, color=c,
                            textcoords="offset points", xytext=(5, 3))
        ax.set_title(f"{g}   rho {r.statistic:+.2f}, P {r.pvalue:.3g}", fontsize=9.5, pad=16)
        # Above the axes, where nothing can sit on top of a point.
        ax.text(0.0, 1.015, f"stronger than {pct:.0f}% of all genes", transform=ax.transAxes,
                fontsize=7.5, color=GREY)
        ax.set_xlabel(("uninjured level" if d == "baseline" else "induction (log2)") + f" of {g}",
                      fontsize=8.5)
        if k % ncol == 0:
            ax.set_ylabel("survival (log2, 2 wk / control)", fontsize=8.5)
        ax.tick_params(labelsize=7.5)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        stats.append({"gene": g, "direction": d, "rho": r.statistic, "p": r.pvalue,
                      "percentile_vs_all_genes": pct, "n_types": int(ok.sum())})
        for t, v in zip(use, xv):
            rows.append({"gene": g, "direction": d, "type": t, "value": v,
                         "log2_survival": float(y[t])})
        print(f"    {d:9s} {g:8s} rho {r.statistic:+.3f}, P {r.pvalue:.4f}, "
              f"stronger than {pct:.0f}% of all genes")
    for k in range(n, nrow * ncol):
        axes[k // ncol][k % ncol].axis("off")
    fig.suptitle(f"{'Uninjured level' if d == 'baseline' else 'Injury induction'} against survival, "
                 f"all {len(use)} RGC types", fontsize=12, y=1.0)
    fig.tight_layout()
    save(fig, f"p1_corplot_{d}")

pd.DataFrame(rows).round(4).to_csv(OUT / "corplot_values.csv", index=False)
pd.DataFrame(stats).round(4).to_csv(OUT / "corplot_stats.csv", index=False)
print(f"\n[3] done. {OUT}")
print("    a factor is carried by the whole atlas only if the points follow a gradient. Check")
print("    that the four marked types are not the only thing holding the correlation up.")
