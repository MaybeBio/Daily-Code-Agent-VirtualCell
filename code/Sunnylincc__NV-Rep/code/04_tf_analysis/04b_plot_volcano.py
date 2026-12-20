"""Step 4b. Re-draw the TF figures from the step 4 results table (no recomputation).

Figure 1  A_volcano_top10.(png|pdf)
    Volcano plot, the 10 strongest TFs on each side labelled.
    Note: this plot is a single V-shaped curve by construction. Both axes come from
    the same Spearman rho (n = 43 types is fixed, so FDR is a one-to-one function
    of |rho|). It shows significance, but carries no second piece of information.

Figure 2  A2_two_evidence_scatter.(png|pdf)   (labels: candidates first, then strongest others)
    x = across-type correlation with survival (43 types, depth-adjusted)
    y = activity difference, susceptible minus resilient Fig. 6 types (C28, C36 vs C33, C43)
    Two independent lines of evidence, so points spread out. TFs in the lower-left
    and upper-right quadrants agree on both; the 10 strongest on each side are labelled.

Point colours (both figures)
    dark red / dark blue   candidate TFs (FDR < 0.10, same direction in all 4 Fig. 6 types,
                           TF expressed in >= 5% of cells)
    light red / light blue FDR < 0.10 but not a candidate
    grey                   not significant

Usage (PowerShell):
    conda activate nvrep
    python -m pip install adjustText      # first time only
    cd NV-Rep/04_tf_analysis
    python 04b_plot_volcano.py                          # step 4 results
    python 04b_plot_volcano.py results\\05_rgc_regulons   # step 5 results
"""
import _paths as _P  # shared folders, see _paths.py
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from adjustText import adjust_text
from matplotlib import font_manager
from matplotlib.lines import Line2D

ROOT = _P.ROOT
import sys
RES_DIR = ROOT / (sys.argv[1] if len(sys.argv) > 1 else r"results\04_tf_activity")   # e.g. results\05_rgc_regulons
FDR = 0.10
N_LABEL = 10               # labels per side
N_TYPES = 43

RED, BLUE = "#C62828", "#1F5FA8"
LRED, LBLUE, GREY = "#EFA3A3", "#9DBFE6", "#C8C8C8"


# ---------------------------------------------------------------- Arial only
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
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial"],
                     "font.weight": "bold", "axes.labelweight": "bold", "axes.titleweight": "bold",
                     "pdf.fonttype": 42, "ps.fonttype": 42})


def save(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(RES_DIR / f"{stem}.{ext}", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    fonts = set(re.findall(rb"/BaseFont\s*/(?:[A-Z]{6}\+)?([A-Za-z0-9\-,]+)",
                           (RES_DIR / f"{stem}.pdf").read_bytes()))
    bad = [f.decode() for f in fonts if not f.startswith(b"Arial")]
    if bad:
        raise RuntimeError(f"{stem}.pdf contains non-Arial fonts: {bad}")
    print(f"saved {stem} (fonts: {', '.join(sorted(f.decode() for f in fonts))})")


# ---------------------------------------------------------------- data
res = pd.read_csv(RES_DIR / "tf_activity_vs_survival.csv", index_col=0)
if "n_types" in res.columns:
    N_TYPES = int(res["n_types"].iloc[0])
TYPE_NOTE = "Fig. 6 types excluded, " if "n_types" in res.columns else ""
rho = res["rho_surv_depthadj"]
nlf = -np.log10(res["fdr_surv_depthadj"].clip(lower=1e-10))
sig = res["fdr_surv_depthadj"] < FDR
cand = res["candidate"].astype(bool)
neg = rho < 0
cat = pd.Series(np.select([cand & neg, cand & ~neg, sig & neg, sig & ~neg],
                          ["cs", "cr", "ss", "sr"], "ns"), index=res.index)
color = cat.map({"cs": RED, "cr": BLUE, "ss": LRED, "sr": LBLUE, "ns": GREY})
size = cat.map({"cs": 24, "cr": 24, "ss": 14, "sr": 14, "ns": 7})
layer = cat.map({"ns": 0, "ss": 1, "sr": 1, "cs": 2, "cr": 2}).to_numpy()

# labels per side: candidate TFs first (strongest first), then fill up to N_LABEL
# with the strongest significant non-candidates
def pick(side_mask, ascending):
    c = rho[side_mask & cand].sort_values(ascending=ascending).index
    o = rho[side_mask & ~cand & sig].sort_values(ascending=ascending).index
    return c[:N_LABEL].append(o[:max(0, N_LABEL - len(c))])


top_sus = pick(neg, True)
top_res = pick(~neg, False)
to_label = top_sus.append(top_res)


def draw_points(ax, x, y):
    o = np.argsort(layer, kind="stable")
    ax.scatter(x.iloc[o], y.iloc[o], s=size.iloc[o], c=color.iloc[o],
               edgecolors="white", linewidths=0.3, zorder=2)


def draw_labels(ax, x, y):
    texts = []
    for i, tf in enumerate(to_label):
        c = cand[tf]
        dx = (x.max() - x.min()) * 0.012 * ((i % 3) - 1)      # spread tied points
        dy = (y.max() - y.min()) * 0.02 * (((i // 3) % 3) - 1)
        texts.append(ax.text(x[tf] + dx, y[tf] + dy, tf, fontsize=7 if c else 6.3,
                             fontweight="bold" if c else "normal",
                             color=(RED if neg[tf] else BLUE) if c else "#333333", zorder=3))
    adjust_text(texts, x=x[to_label].to_numpy(), y=y[to_label].to_numpy(), ax=ax,
                expand=(1.3, 1.6), force_text=(0.8, 1.0), force_static=(0.3, 0.5),
                force_pull=(0.01, 0.01), time_lim=20, max_move=None,
                arrowprops=dict(arrowstyle="-", color="#888888", lw=0.4))


def legend(ax, y_anchor):
    def dot(c, ms, lab):
        return Line2D([], [], marker="o", ls="", ms=ms, mfc=c, mec="white", label=lab)
    n = cat.value_counts()
    h = [dot(RED, 5, f"Candidate, susceptibility (n = {n.get('cs', 0)})"),
         dot(BLUE, 5, f"Candidate, resilience (n = {n.get('cr', 0)})"),
         dot(LRED, 4, f"FDR < {FDR}, not candidate (n = {n.get('ss', 0)})"),
         dot(LBLUE, 4, f"FDR < {FDR}, not candidate (n = {n.get('sr', 0)})"),
         dot(GREY, 3, f"Not significant (n = {n.get('ns', 0)})")]
    ax.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, y_anchor), ncol=2, frameon=False,
              fontsize=7, handletextpad=0.3, columnspacing=1.5)


X_MEASURE = res["x_measure"].iloc[0] if "x_measure" in res.columns else "Spearman rho, TF activity vs survival"
Y_MEASURE = res["y_measure"].iloc[0] if "y_measure" in res.columns else "TF activity, susceptible minus resilient\n(C28, C36 vs C33, C43)"
TITLE = res["plot_title"].iloc[0] if "plot_title" in res.columns else "TF activity predicts RGC type survival"
xlab = f"{X_MEASURE}\n({N_TYPES} RGC types, {TYPE_NOTE}depth-adjusted)"
lim = max(abs(rho.min()), abs(rho.max())) + 0.12

# ---------------------------------------------------------------- figure 1: volcano
fig, ax = plt.subplots(figsize=(6.4, 5.6))
draw_points(ax, rho, nlf)
ax.axhline(-np.log10(FDR), color="#555555", lw=0.7, ls="--", zorder=1)
ax.axvline(0, color="#999999", lw=0.5, zorder=1)
ax.set_xlim(-lim, lim)
ax.set_ylim(0, nlf.max() * 1.1 + 0.1)
draw_labels(ax, rho, nlf)
ax.set_xlabel(xlab, fontsize=9)
ax.set_ylabel("-log10 FDR", fontsize=9)
ax.set_title(TITLE, fontsize=11, pad=18)
ax.text(0.0, 1.01, "Susceptibility TFs", color=RED, transform=ax.transAxes, va="bottom", fontsize=8.5)
ax.text(1.0, 1.01, "Resilience TFs", color=BLUE, transform=ax.transAxes, va="bottom", ha="right", fontsize=8.5)
ax.spines[["top", "right"]].set_visible(False)
ax.tick_params(labelsize=8)
legend(ax, -0.12)
save(fig, "A_volcano_top10")

# ---------------------------------------------------------------- figure 2: two lines of evidence
if "sus_minus_res" in res.columns:
    d = res["sus_minus_res"]
    fig, ax = plt.subplots(figsize=(6.4, 5.6))
    dl = max(abs(d.min()), abs(d.max())) * 1.12
    ax.axhspan(0, dl, xmin=0, xmax=0.5, color=RED, alpha=0.05, zorder=0)
    ax.axhspan(-dl, 0, xmin=0.5, xmax=1, color=BLUE, alpha=0.05, zorder=0)
    ax.axhline(0, color="#999999", lw=0.5, zorder=1)
    ax.axvline(0, color="#999999", lw=0.5, zorder=1)
    draw_points(ax, rho, d)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-dl, dl)
    draw_labels(ax, rho, d)
    ax.set_xlabel(xlab, fontsize=9)
    ax.set_ylabel(Y_MEASURE, fontsize=9)
    ax.set_title("Two lines of evidence", fontsize=11, pad=18)
    ax.text(0.01, 0.99, "Susceptibility TFs", color=RED, transform=ax.transAxes, va="top", fontsize=8.5)
    ax.text(0.99, 0.01, "Resilience TFs", color=BLUE, transform=ax.transAxes, va="bottom", ha="right", fontsize=8.5)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=8)
    legend(ax, -0.14)
    save(fig, "A2_two_evidence_scatter")

print("\nLabelled susceptibility side:", ", ".join(top_sus))
print("Labelled resilience side:    ", ", ".join(top_res))
