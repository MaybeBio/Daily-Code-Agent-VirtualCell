"""Extended Data figure, survival validation in an independent atlas (Tran et al. 2019, control retina).
a, association of every gene with survival, the focus gene marked; b, the co-expression program of the focus gene against matched random gene sets.
Reads tran_type_scores.csv, tran_gene_rho.csv, tran_survival_stats.csv, tran_null.csv. Writes EDFig_survival.png/.pdf"""
import os, numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
import sys as _sys, os as _os; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from candidates import CFG, FOCUS   # gene names, see candidates.py
HERE = os.path.dirname(os.path.abspath(__file__))
FONTS = os.environ.get("NVREP_FONTS", os.path.join(os.path.dirname(os.path.abspath(__file__)), "_fonts"))
for f in ["arial.ttf", "arialbd.ttf"]:
    if os.path.exists(os.path.join(FONTS, f)): fm.fontManager.addfont(os.path.join(FONTS, f))
mpl.rcParams.update({"text.color": "black", "axes.labelcolor": "black", "xtick.color": "black", "ytick.color": "black",
                     "font.family": "Arial", "pdf.fonttype": 42, "svg.fonttype": "none", "font.size": 7, "axes.titlesize": 8, "axes.labelsize": 8,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.linewidth": 0.6, "axes.edgecolor": "#333333",
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                     "axes.spines.top": False, "axes.spines.right": False})
NV, NVD, GREY, BLUE, BLUED = "#D6604D", "#B2182B", "#6B6B6E", "#2166AC", "#17457F"
T = pd.read_csv(os.path.join(HERE, "tran_type_scores.csv")); G = pd.read_csv(os.path.join(HERE, "tran_gene_rho.csv"))
ST = pd.read_csv(os.path.join(HERE, "tran_survival_stats.csv")); N = pd.read_csv(os.path.join(HERE, "tran_null.csv"))

W, H = 4.8, 2.6
fig = plt.figure(figsize=(W, H))
def A_(x, y, w, h): return fig.add_axes([x / W, y / H, w / W, h / H])
def letter(x, y, s): fig.text(x / W, y / H, s, fontsize=12, fontweight="bold", color="black", va="bottom")

# B, survival association of every gene
ax = A_(0.6, 0.5, 1.75, 1.8)
ax.hist(G.rho_all, bins=60, color="#D9D9D9", edgecolor="#9A9A9A", lw=0.3)
c = G[G.gene == FOCUS].rho_all.iloc[0]
ax.axvline(c, color=NVD, lw=1.0)
ax.set_xlabel("Spearman ρ with survival"); ax.set_ylabel("Genes")
ax.set_xlim(-0.8, 0.8)
letter(0.02, 2.33, "a")

# C, program against matched random gene sets
ax = A_(2.95, 0.5, 1.75, 1.8)
ax.hist(N.rho_all, bins=30, color="#D9D9D9", edgecolor="#9A9A9A", lw=0.3)
r = ST[(ST.score == "program") & (ST.types == "all types")].rho.iloc[0]
ax.axvline(r, color=NVD, lw=1.0)
ax.set_xlabel("Spearman ρ with survival"); ax.set_ylabel("Random gene sets")
letter(2.4, 2.33, "b")

out = os.path.join(HERE, "EDFig_survival"); fig.savefig(out + ".pdf", dpi=600); fig.savefig(out + ".png", dpi=300); fig.savefig(out + ".svg")
