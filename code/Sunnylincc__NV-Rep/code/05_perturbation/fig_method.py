"""Extended Data figure, what the axis and the perturbation readout rest on.
a, unsupervised directions of the representation against the labelled axis;
b, the measured shift against three properties of the gene that could confound it;
b, variance of the measured shift explained by those properties and by a closed-form first-order
   expansion of the embedding; c, agreement of the first-order expansion within deciles of mean
   expression; d, the two gene regulatory networks used for the transcription factor knockout
   give unrelated results.
Reads decompose.csv, oracle_ko_promoter_null.csv, oracle_ko_collectri_null.csv.
Writes EDFig_method.png/.pdf/.svg"""
import os, numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from scipy.stats import spearmanr
from sklearn.linear_model import LinearRegression
import sys as _sys, os as _os; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from candidates import CFG, FOCUS   # gene names, see candidates.py
HERE = os.path.dirname(os.path.abspath(__file__))
FONTS = os.environ.get("NVREP_FONTS", os.path.join(os.path.dirname(os.path.abspath(__file__)), "_fonts"))
for f in ["arial.ttf", "arialbd.ttf"]:
    if os.path.exists(os.path.join(FONTS, f)): fm.fontManager.addfont(os.path.join(FONTS, f))
mpl.rcParams.update({"text.color": "black", "axes.labelcolor": "black", "xtick.color": "black", "ytick.color": "black",
                     "font.family": "Arial", "pdf.fonttype": 42, "svg.fonttype": "none", "font.size": 7,
                     "axes.titlesize": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.linewidth": 0.6, "axes.edgecolor": "#333333", "xtick.major.width": 0.6,
                     "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.unicode_minus": True})
NV, NVD, GREY, BLUE, BLUED, LGREY = "#D6604D", "#B2182B", "#6B6B6E", "#2166AC", "#17457F", "#E4E4E4"
MINUS = "−"
AX = pd.read_csv(os.path.join(HERE, "axis_unsup.csv"))
NULL_Q95 = 0.175
S = pd.read_csv(os.path.join(HERE, "decompose.csv"))
S["dec10"] = pd.qcut(S.mean_expr.rank(method="first"), 10, labels=False)
A = pd.read_csv(os.path.join(HERE, "oracle_ko_promoter_null.csv")).set_index("gene")
B = pd.read_csv(os.path.join(HERE, "oracle_ko_collectri_null.csv")).set_index("gene")

W, H = 7.2, 4.7
fig = plt.figure(figsize=(W, H))
def A_(x, y, w, h): return fig.add_axes([x / W, y / H, w / W, h / H])
def letter(x, y, s, sub=None):
    fig.text(x / W, y / H, s, fontsize=12, fontweight="bold", color="black", va="bottom")
    if sub: fig.text((x + 0.30) / W, (y + 0.03) / H, sub, fontsize=7.5, color="black", va="bottom")

# a, unsupervised directions against the labelled axis
ax = A_(0.60, 2.95, 1.55, 1.15)
order = ["centroid PC1", "centroid PC3", "cell PC1", "centroid PC2"]
lab = ["Centroid PC1", "Centroid PC3", "Cell PC1", "Centroid PC2"]
m = AX.groupby("direction").cosine.mean(); e = AX.groupby("direction").cosine.std()
ax.axhspan(0, NULL_Q95, color=LGREY, lw=0, zorder=1)
ax.bar(np.arange(4), m[order].values, yerr=e[order].values, width=0.6, capsize=2,
       color=["#BDBDBD", "#BDBDBD", NVD, NVD], ecolor="#333333", error_kw=dict(lw=0.7), lw=0, zorder=3)
ax.set_xticks(np.arange(4)); ax.set_xticklabels(lab, rotation=45, ha="right", rotation_mode="anchor", fontsize=6.6)
ax.set_ylabel("Alignment with the\nlabelled axis (cosine)"); ax.set_ylim(0, 1.08)
ax.set_yticks([0, 0.5, 1.0])
letter(0.02, 4.25, "a", "The axis is recovered without labels")

# b, Spearman of the measured shift with properties of the gene
ax = A_(3.05, 2.95, 1.35, 1.15)
items = [("mean_expr", "Mean expression"), ("detection", "Detection rate"), ("n_module", "Module size"),
         ("pred_propagated", "First-order\nprediction")]
v = [spearmanr(S[c], S["shift"])[0] for c, _ in items]
y = np.arange(len(items))[::-1]
ax.barh(y, v, height=0.6, color=[BLUE if t > 0 else NVD for t in v], lw=0)
ax.set_yticks(y); ax.set_yticklabels([l for _, l in items], fontsize=6.6)
ax.axvline(0, color="#333333", lw=0.6)
ax.set_xlabel("Spearman \u03c1 with the shift"); ax.set_xlim(-0.3, 0.45)
ax.set_xticks([-0.2, 0, 0.2, 0.4]); ax.set_xticklabels([f"{MINUS}0.2", "0", "0.2", "0.4"])
letter(2.45, 4.25, "b", "Ranking is independent of\nexpression level")

# c, rank-model variance explained
ax = A_(5.45, 2.95, 1.35, 1.15)
R = S[["mean_expr", "detection", "n_module", "pred_propagated"]].rank(); yy = S["shift"].rank()
sets = [(["mean_expr"], "Expression"), (["mean_expr", "detection"], "+ detection"),
        (["mean_expr", "detection", "n_module"], "+ module size"),
        (["mean_expr", "detection", "n_module", "pred_propagated"], "+ first-order")]
r2 = [LinearRegression().fit(R[c], yy).score(R[c], yy) for c, _ in sets]
ax.bar(np.arange(len(sets)), r2, width=0.6, color=["#BDBDBD"] * 3 + [NVD], lw=0)
ax.set_xticks(np.arange(len(sets))); ax.set_xticklabels([l for _, l in sets], rotation=45, ha="right",
                                                        rotation_mode="anchor", fontsize=6.6)
ax.set_ylabel("Variance explained (R\u00b2)"); ax.set_ylim(0, 0.20)
letter(4.85, 4.25, "c", "A closed form accounts for\npart of the readout")

# d, agreement within expression deciles
ax = A_(0.60, 0.60, 1.55, 1.15)
rr = [spearmanr(x.pred_propagated, x["shift"])[0] for _, x in S.groupby("dec10")]
ax.plot(np.arange(1, 11), rr, "-o", ms=3.5, color=NVD, lw=1.0)
ax.axhline(0, color=GREY, lw=0.6, ls="--")
ax.set_xlabel("Decile of mean expression"); ax.set_ylabel("Spearman \u03c1 with the\nclosed-form prediction")
ax.set_xticks([1, 4, 7, 10]); ax.set_ylim(-0.05, 0.85)
letter(0.02, 1.90, "d", "The closed form explains more at\nhigher expression")

# e, the two base networks disagree
ax = A_(3.05, 0.60, 1.35, 1.15)
both = A.index.intersection(B.index)
ax.scatter(A.loc[both, "shift"], B.loc[both, "shift"], s=9, color="#BDBDBD", edgecolor="#8A8A8A", lw=0.3)
for g, c in zip([g.upper() for g in CFG["network_labelled"]], [NVD, BLUED]):
    if g in both:
        ax.scatter(A.loc[g, "shift"], B.loc[g, "shift"], s=22, color=c, edgecolor="white", lw=0.5, zorder=3)
        ax.annotate(g.capitalize(), (A.loc[g, "shift"], B.loc[g, "shift"]), xytext=(5, -2),
                    textcoords="offset points", fontsize=6.6, fontstyle="italic")
ax.axhline(0, color=GREY, lw=0.5, ls="--"); ax.axvline(0, color=GREY, lw=0.5, ls="--")
rho = spearmanr(A.loc[both, "shift"], B.loc[both, "shift"])[0]
ax.set_xlabel("Promoter network, shift"); ax.set_ylabel("CollecTRI network,\nshift")
ax.text(0.03, 0.97, f"\u03c1 = {rho:.2f}, n = {len(both)}", transform=ax.transAxes, ha="left", va="top", fontsize=6.6)
letter(2.45, 1.90, "e", "Two prior networks give\nunrelated knockouts")

out = os.path.join(HERE, "EDFig_method")
fig.savefig(out + ".pdf", dpi=600); fig.savefig(out + ".png", dpi=300); fig.savefig(out + ".svg")
print("ok")
