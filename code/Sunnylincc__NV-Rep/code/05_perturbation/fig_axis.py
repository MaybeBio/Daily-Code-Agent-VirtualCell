"""Extended Data figure, RGCs ordered along the susceptible-to-resilient axis.
Stacked heatmaps sharing one cell ordering, in the style of a pseudoprogression panel.
Reads cell_axis.csv, cell_axis_genes.csv, cell_axis_gene_r.csv. Writes EDFig_axis.png/.pdf"""
import os, re, numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import FancyArrowPatch
import sys as _sys, os as _os; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from candidates import CFG, FOCUS   # gene names, see candidates.py
HERE = os.path.dirname(os.path.abspath(__file__))
FONTS = os.environ.get("NVREP_FONTS", os.path.join(os.path.dirname(os.path.abspath(__file__)), "_fonts"))
for f in ["arial.ttf", "arialbd.ttf"]:
    if os.path.exists(os.path.join(FONTS, f)): fm.fontManager.addfont(os.path.join(FONTS, f))
mpl.rcParams.update({"text.color": "black", "axes.labelcolor": "black", "xtick.color": "black", "ytick.color": "black",
                     "font.family": "Arial", "pdf.fonttype": 42, "svg.fonttype": "none", "font.size": 7, "axes.titlesize": 8, "axes.labelsize": 8,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.linewidth": 0.6, "axes.edgecolor": "#333333",
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.unicode_minus": True})
NV, NVD, GREY, BLUE, BLUED = "#D6604D", "#B2182B", "#6B6B6E", "#2166AC", "#17457F"
MINUS = "−"
SUBCOL = {"28_FmidiOFF": "#B2182B", "35_Novel": "#D6604D", "36_Novel": "#F4A582",
          "43_AlphaONS": "#92C5DE", "33_M1": "#4393C3", "22_M5": "#2166AC"}
SUBLAB = {"28_FmidiOFF": "C28", "35_Novel": "C35", "36_Novel": "C36",
          "43_AlphaONS": "C43", "33_M1": "C33", "22_M5": "C22"}

D = pd.read_csv(os.path.join(HERE, "cell_axis.csv"))
GEN = pd.read_csv(os.path.join(HERE, "cell_axis_genes.csv"))
R = pd.read_csv(os.path.join(HERE, "cell_axis_gene_r.csv"), index_col=0).iloc[:, 0]
N = len(D); WIN = 25
def smooth(v):
    v = np.asarray(v, float); k = np.ones(WIN) / WIN
    return np.convolve(np.pad(v, WIN // 2, mode="edge"), k, mode="same")[WIN // 2:WIN // 2 + len(v)]
def zrow(v): v = np.asarray(v, float); return (v - v.mean()) / (v.std() + 1e-9)
def block(mat): return np.vstack([smooth(zrow(m)) for m in mat])

ANN = re.compile(r"^(GM[0-9]|MSTRG|[0-9A-Z]*RIK$)")
ok = [g for g in GEN.columns if not ANN.match(g)]
sus_g = sorted([g for g in ok if R[g] < 0], key=lambda g: R[g])[:6]
res_g = sorted([g for g in ok if R[g] > 0], key=lambda g: R[g])[-6:]
cap = lambda g: g.capitalize()

W, H = 7.2, 4.6
fig = plt.figure(figsize=(W, H))
def A_(x, y, w, h): return fig.add_axes([x / W, y / H, w / W, h / H])
def letter(x, y, s, sub=None):
    fig.text(x / W, y / H, s, fontsize=12, fontweight="bold", color="black", va="bottom")
    if sub: fig.text((x + 0.32) / W, (y + 0.03) / H, sub, fontsize=7.5, color="black", va="bottom")
cm = plt.get_cmap("RdBu_r")
X0, WID = 1.9, 4.1

def hm(y, h, mat, labs, group, gcol, xo=0.105):
    ax = A_(X0, y, WID, h)
    im = ax.imshow(mat, cmap=cm, vmin=-2, vmax=2, aspect="auto", interpolation="nearest")
    ax.set_xticks([]); ax.set_yticks(range(len(labs))); ax.set_yticklabels(labs, fontsize=6.6)
    for s in ax.spines.values(): s.set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.annotate("", xy=(-xo, 1.0), xytext=(-xo, 0.0), xycoords="axes fraction",
                arrowprops=dict(arrowstyle="-", lw=1.6, color=gcol), annotation_clip=False)
    ax.text(-xo - 0.02, 0.5, group, transform=ax.transAxes, ha="right", va="center", fontsize=7.2)
    return ax, im

# top, ordering arrow and subtype strip
ax = A_(X0, 3.93, WID, 0.1); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
ax.add_patch(FancyArrowPatch((0.02, 0.4), (0.98, 0.4), arrowstyle="-|>", mutation_scale=9, lw=0.9, color="#333333"))
ax.text(0.0, 0.95, "Susceptible-like", ha="left", va="bottom", fontsize=7)
ax.text(1.0, 0.95, "Resilient-like", ha="right", va="bottom", fontsize=7)
ax.text(0.5, 0.95, "575 RGCs ordered by position on the axis", ha="center", va="bottom", fontsize=7)

ax = A_(X0, 3.68, WID, 0.17)
cols = [SUBCOL[s] for s in D.subtype]
ax.imshow([[mpl.colors.to_rgb(c) for c in cols]], aspect="auto", interpolation="nearest")
ax.set_xticks([]); ax.set_yticks([])
for s in ax.spines.values(): s.set_visible(False)
ax.text(-0.012, 0.5, "Subtype", transform=ax.transAxes, ha="right", va="center", fontsize=6.6)
bounds = []; start = 0; prev = D.subtype.iloc[0]
for i, s_ in enumerate(D.subtype):
    if s_ != prev: bounds.append((prev, start, i)); start = i; prev = s_
bounds.append((prev, start, len(D)))
lax = A_(X0, 0.12, WID, 0.14); lax.set_xlim(0, 1); lax.set_ylim(0, 1); lax.axis("off")
order = ["28_FmidiOFF", "35_Novel", "36_Novel", "43_AlphaONS", "33_M1", "22_M5"]
for k, t in enumerate(order):
    x = 0.04 + k * 0.165
    lax.add_patch(mpl.patches.Rectangle((x, 0.3), 0.028, 0.5, fc=SUBCOL[t], ec="none"))
    lax.text(x + 0.038, 0.55, SUBLAB[t], va="center", fontsize=6.6)

# a, genes that vary along the axis
labs = [cap(g) for g in sus_g] + [cap(g) for g in res_g]
mat = block([GEN[g].values for g in sus_g + res_g])
ax1, im = hm(1.88, 1.62, mat, labs, "Axis-correlated\ngenes", "#333333")
letter(0.02, 4.22, "a", "The axis orders RGC subtypes and the genes that separate them")

# b, candidate genes
cg = [g for g in [g.upper() for g in CFG["candidates"]] if g in D.columns]
ax2, _ = hm(1.02, 0.78, block([D[g].values for g in cg]), [cap(g) for g in cg], "Candidate\ngenes", NVD)

# c, perturbation classes
ax3, _ = hm(0.45, 0.30, block([D.vulnerability.values, D.resilience.values]),
            ["Vulnerability", "Resilience"], "Perturbation\nclasses", BLUED, xo=0.145)

cax = A_(6.15, 2.1, 0.08, 1.0)
cb = fig.colorbar(im, cax=cax, ticks=[-2, 0, 2]); cb.set_ticklabels([f"{MINUS}2", "0", "2"])
cb.outline.set_linewidth(0.5); cb.set_label("Moving average (z)", fontsize=7, labelpad=3)

out = os.path.join(HERE, "EDFig_axis"); fig.savefig(out + ".pdf", dpi=600); fig.savefig(out + ".png", dpi=300); fig.savefig(out + ".svg")
print("ok", sus_g, res_g)
