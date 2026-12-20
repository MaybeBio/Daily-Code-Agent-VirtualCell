# -*- coding: utf-8 -*-
r"""
make_fig_ko50.py  ->  nvrep_ko_50seeds.png

Four panels on the candidate knockdown predictions after raising the number of
trained NV-Rep modules from five to fifty, and after controlling for how many genes
co-vary with each target.

"""
import os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from matplotlib import font_manager
import sys as _sys, os as _os; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from candidates import CFG, FOCUS   # gene names, see candidates.py

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "nvrep_ko_50seeds.png")
for fam in ("Arial", "DejaVu Sans"):
    try:
        font_manager.findfont(fam, fallback_to_default=False)
        plt.rcParams["font.family"] = fam; print("font resolves to:", fam); break
    except Exception:
        continue
plt.rcParams.update({"font.size": 9, "axes.linewidth": 0.9,
                     "xtick.direction": "out", "ytick.direction": "out"})
RED, BLUE, INK, GREY = "#B4202A", "#2B5F8E", "#000000", "#888888"

old = pd.read_csv(os.path.join(HERE, "cand_ko_oe.csv"))
new = pd.read_csv(os.path.join(HERE, "cand_ko_oe_50seeds.csv"))
con = pd.read_csv(os.path.join(HERE, "connectivity_check.csv"))
ko_o = old[old["mode"] == "KO"].set_index("gene")
ko_n = new[new["mode"] == "KO"].set_index("gene")
ko_c = con[con["mode"] == "KO"].set_index("gene")
# ordered by the strength that survives every control
ORDER = [g.capitalize() for g in CFG["display_order"]]
KEY = {g: g.upper() for g in ORDER}

fig = plt.figure(figsize=(7.2, 5.2))
def L(ax, s, dx=-0.18, dy=1.04):
    ax.text(dx, dy, s, transform=ax.transAxes, fontweight="bold", fontsize=11,
            ha="left", va="bottom")

# ---- a  seed agreement, five modules against fifty ----------------------
axa = fig.add_axes([0.085, 0.600, 0.345, 0.285])
p5 = [100*ko_o.loc[KEY[g], "seeds_pos"]/5 for g in ORDER]
p50 = [100*ko_n.loc[KEY[g], "seeds_pos"]/50 for g in ORDER]
x = np.arange(len(ORDER))
axa.bar(x-0.19, p5, width=0.36, color=BLUE)
axa.bar(x+0.19, p50, width=0.36, color=RED)
axa.axhline(50, color=GREY, lw=1.0, ls="--", zorder=1)
axa.set_xticks(x); axa.set_xticklabels(ORDER, rotation=45, ha="right", fontsize=8,
                                       fontstyle="italic")
axa.set_ylim(0, 108); axa.set_ylabel("Modules predicting a\nprotective shift (%)", fontsize=8.5)
axa.tick_params(axis="y", labelsize=8)
axa.spines[["top", "right"]].set_visible(False)
axa.set_title("Agreement across trained modules", fontsize=9.5, loc="left", pad=20)
axa.legend(handles=[Patch(facecolor=BLUE, label="5 modules"),
                    Patch(facecolor=RED, label="50 modules"),
                    Line2D([0], [0], color=GREY, lw=1.0, ls="--", label="Chance")],
           loc="lower left", bbox_to_anchor=(-0.02, 1.005), ncol=3, frameon=False,
           fontsize=7.5, handlelength=1.1, columnspacing=0.9)
L(axa, "a", dx=-0.20)

# ---- b  predicted shift at fifty modules --------------------------------
axb = fig.add_axes([0.620, 0.600, 0.330, 0.285])
sh = [ko_n.loc[KEY[g], "shift"] for g in ORDER]
y = np.arange(len(ORDER))[::-1]
axb.barh(y, sh, height=0.66, color=[RED if v > 0 else BLUE for v in sh])
axb.axvline(0, color=INK, lw=0.9)
axb.set_xscale("symlog", linthresh=1e-3)
axb.set_yticks(y); axb.set_yticklabels(ORDER, fontsize=8, fontstyle="italic")
axb.set_xlabel("Predicted shift towards the\nresilient state", fontsize=8.5)
axb.tick_params(axis="x", labelsize=7.5)
axb.spines[["top", "right"]].set_visible(False)
axb.set_title("Size of the predicted effect", fontsize=9.5, loc="left", pad=6)
L(axb, "b", dx=-0.34)

# ---- c  specificity, before and after the connectivity control ----------
axc = fig.add_axes([0.085, 0.105, 0.345, 0.285])
b4 = [ko_c.loc[KEY[g], "null_pct_shift"] for g in ORDER]
af = [ko_c.loc[KEY[g], "null_pct_after_partners"] for g in ORDER]
axc.bar(x-0.19, b4, width=0.36, color=RED)
axc.bar(x+0.19, af, width=0.36, color=BLUE)
axc.axhline(0.05, color=GREY, lw=1.0, ls="--", zorder=1)
axc.set_xticks(x); axc.set_xticklabels(ORDER, rotation=45, ha="right", fontsize=8,
                                       fontstyle="italic")
axc.set_ylim(0, 0.78)
axc.set_ylabel("Matched null genes shifting\nat least as far (fraction)", fontsize=8.5)
axc.tick_params(axis="y", labelsize=8)
axc.spines[["top", "right"]].set_visible(False)
axc.set_title("Specificity against matched genes", fontsize=9.5, loc="left", pad=20)
axc.legend(handles=[Patch(facecolor=RED, label="As measured"),
                    Patch(facecolor=BLUE, label="Partner count removed"),
                    Line2D([0], [0], color=GREY, lw=1.0, ls="--", label="0.05")],
           loc="lower left", bbox_to_anchor=(-0.02, 1.005), ncol=3, frameon=False,
           fontsize=7.5, handlelength=1.1, columnspacing=0.9)
L(axc, "c", dx=-0.20)

# ---- d  how connected each candidate is ---------------------------------
axd = fig.add_axes([0.620, 0.105, 0.330, 0.285])
cand = [ko_c.loc[KEY[g], "partners"] for g in ORDER]
nmed = [ko_c.loc[KEY[g], "null_partners_median"] for g in ORDER]
nmax = [ko_c.loc[KEY[g], "null_partners_max"] for g in ORDER]
axd.bar(x-0.19, cand, width=0.36, color=RED)
axd.bar(x+0.19, nmed, width=0.36, color=BLUE)
axd.plot(x+0.19, nmax, marker="_", ls="none", ms=9, mew=1.4, color=INK)
axd.set_yscale("log")
axd.set_xticks(x); axd.set_xticklabels(ORDER, rotation=45, ha="right", fontsize=8,
                                       fontstyle="italic")
axd.set_ylabel("Genes co-varying with\nthe target", fontsize=8.5)
axd.tick_params(axis="y", labelsize=8)
axd.spines[["top", "right"]].set_visible(False)
axd.set_title("Connectivity of each target", fontsize=9.5, loc="left", pad=20)
axd.legend(handles=[Patch(facecolor=RED, label="Candidate"),
                    Patch(facecolor=BLUE, label="Null median"),
                    Line2D([0], [0], color=INK, marker="_", ls="none", ms=9, mew=1.4,
                           label="Null maximum")],
           loc="lower left", bbox_to_anchor=(-0.02, 1.005), ncol=3, frameon=False,
           fontsize=7.5, handlelength=1.0, columnspacing=0.7)
L(axd, "d", dx=-0.34)

# Methods: nvrep_ko_50seeds.png
# 1. Each NV-Rep module is trained from a different random seed on all 575 cells;
#    the candidate is set to zero in the 192 cells of the two susceptible subtypes
#    and the change is propagated to genes co-varying with it at |r| of 0.2 or more.
# 2. The readout is movement of the perturbed cells along the axis from the
#    susceptible to the resilient centroid, in units of the distance between them,
#    so a positive value is movement towards the resilient state.
# 3. Panel a gives the per cent of trained modules whose readout is positive, with
#    the original five modules beside the fifty used here.
# 4. Panel b gives the mean readout over fifty modules on a symmetric log scale,
#    linear within one thousandth of zero.
# 5. Panels c and d compare each candidate with 100 genes drawn to match it on mean
#    expression and detection in the target cells. Panel c gives the fraction of
#    those genes shifting at least as far, as measured and after removing the trend
#    of shift on partner count fitted on those same genes. Panel d gives the partner
#    count of the candidate beside the median and maximum among its matched genes.
fig.savefig(OUT, dpi=400, bbox_inches="tight")
plt.close(fig)
print("wrote", os.path.basename(OUT))
for g in ORDER:
    print(f"  {g:9s} shift {ko_n.loc[KEY[g],'shift']:+.5f}  seeds {ko_n.loc[KEY[g],'seeds_pos']:>2}/50  "
          f"null {ko_c.loc[KEY[g],'null_pct_shift']:.3f} -> {ko_c.loc[KEY[g],'null_pct_after_partners']:.3f}  "
          f"partners {ko_c.loc[KEY[g],'partners']}")
