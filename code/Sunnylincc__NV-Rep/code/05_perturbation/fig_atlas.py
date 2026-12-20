"""Extended Data figure, perturbation atlas. Reads atlas_genes.csv, atlas_regulon.csv, atlas_literature.csv, tran_gene_rho.csv.
Writes EDFig_atlas.png/.pdf"""
import os, numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from scipy.stats import spearmanr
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
D = pd.read_csv(os.path.join(HERE, "atlas_genes.csv"), index_col=0)
R = pd.read_csv(os.path.join(HERE, "atlas_regulon.csv"))
LIT = pd.read_csv(os.path.join(HERE, "atlas_literature.csv"))
TR = pd.read_csv(os.path.join(HERE, "tran_gene_rho.csv")).set_index("gene")
D["rho_h"] = TR.rho_held.reindex(D.index)
VUL, RES = D["class"] == "vulnerability driver", D["class"] == "resilience driver"

W, H = 7.2, 7.0
fig = plt.figure(figsize=(W, H))
def A_(x, y, w, h): return fig.add_axes([x / W, y / H, w / W, h / H])
def letter(x, y, s): fig.text(x / W, y / H, s, fontsize=12, fontweight="bold", color="black", va="bottom")
def sym(ax, which="both"):
    for a in (["x", "y"] if which == "both" else [which]):
        getattr(ax, f"set_{a}scale")("symlog", linthresh=3)
        t = [-10, -3, 0, 3, 10, 30]; getattr(ax, f"set_{a}ticks")(t)
        getattr(ax, f"set_{a}ticklabels")([f"{v}".replace("-", "−") for v in t])

# A, knockout against overexpression in susceptible cells
ax = A_(0.6, 4.95, 2.5, 1.85)
o = D[~(VUL | RES)].dropna(subset=["z_oe_sus"])
ax.scatter(o.z_ko_sus, o.z_oe_sus, s=2, color="#C8C8C8", lw=0, rasterized=True)
ax.scatter(D[RES].z_ko_sus, D[RES].z_oe_sus, s=4, color=BLUE, lw=0, rasterized=True)
ax.scatter(D[VUL].z_ko_sus, D[VUL].z_oe_sus, s=7, color=NVD, lw=0, rasterized=True)
sym(ax); ax.set_xlim(-18, 28); ax.set_ylim(-12, 45)
for v in [-3, 3]: ax.axvline(v, color=GREY, lw=0.4, ls=":"); ax.axhline(v, color=GREY, lw=0.4, ls=":")
ax.set_xlabel("Knockout in susceptible cells (z)"); ax.set_ylabel("Overexpression in susceptible cells (z)")
ax.scatter([], [], s=8, color=BLUE, label=f"Resilience-linked ({RES.sum()})")
ax.scatter([], [], s=8, color=NVD, label=f"Vulnerability-linked ({VUL.sum()})")
ax.legend(frameon=False, loc="upper right", handletextpad=0.2, borderaxespad=0.1, fontsize=7)
letter(0.02, 6.85, "a")

# B, knockout in susceptible against knockout in resilient cells
ax = A_(4.15, 4.95, 2.5, 1.85)
ax.scatter(D.z_ko_sus, D.z_ko_res, s=2, color="#C8C8C8", lw=0, rasterized=True)
ax.scatter(D[RES].z_ko_sus, D[RES].z_ko_res, s=4, color=BLUE, lw=0, rasterized=True)
ax.scatter(D[VUL].z_ko_sus, D[VUL].z_ko_res, s=7, color=NVD, lw=0, rasterized=True)
sym(ax); ax.set_xlim(-18, 28); ax.set_ylim(-18, 14)
ax.set_xlabel("Knockout in susceptible cells (z)"); ax.set_ylabel("Knockout in resilient cells (z)")
letter(3.55, 6.85, "b")

# C, concordance between susceptible subtypes
ax = A_(0.75, 2.75, 1.5, 1.5)
S = ["28", "35", "36"]; M = np.ones((3, 3))
for i in range(3):
    for j in range(3):
        if i != j: M[i, j] = spearmanr(D["z_ko_sus_" + S[i]], D["z_ko_sus_" + S[j]], nan_policy="omit")[0]
cm = mpl.colors.LinearSegmentedColormap.from_list("p", ["#FFFFFF", "#F4A582", NVD])
im = ax.imshow(M, cmap=cm, vmin=0, vmax=0.4)
for i in range(3):
    for j in range(3):
        ax.text(j, i, "1" if i == j else f"{M[i, j]:.2f}", ha="center", va="center", color="black", fontsize=7)
lab = ["C28", "C35", "C36"]
ax.set_xticks(range(3)); ax.set_xticklabels(lab); ax.set_yticks(range(3)); ax.set_yticklabels(lab)
for s in ax.spines.values(): s.set_visible(True)
cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, ticks=[0, 0.2, 0.4]); cb.set_label("Spearman ρ"); cb.outline.set_linewidth(0.5)
letter(0.02, 4.35, "c")

# D, regulon ranking
ax = A_(3.35, 2.75, 3.6, 1.5)
Rs = R.sort_values("z", ascending=False).reset_index(drop=True)
col = np.where(Rs.z >= 3, BLUE, np.where(Rs.z <= -3, NVD, "#C8C8C8"))
ax.scatter(np.arange(len(Rs)), Rs.z, s=5, c=col, lw=0)
ax.axhline(3, color=GREY, lw=0.4, ls=":"); ax.axhline(-3, color=GREY, lw=0.4, ls=":"); ax.axhline(0, color=GREY, lw=0.4)
ax.set_xlim(-12, len(Rs) + 12); ax.set_ylim(-6, 9)
ax.set_xlabel("Transcription factor regulons, ranked"); ax.set_ylabel("Regulon knockdown (z)")
ax.set_yticks([-5, -3, 0, 3, 5, 8]); ax.set_yticklabels(["\u22125", "\u22123", "0", "3", "5", "8"])
for k, (i, r) in enumerate(Rs.head(7).iterrows()):
    ax.annotate(r.tf, (i, r.z), xytext=(28, 8.2 - 0.95 * k), fontsize=6.5, ha="left", va="center", fontstyle="italic",
                arrowprops=dict(arrowstyle="-", lw=0.4, color=GREY, shrinkA=1, shrinkB=1.5))
for k, (i, r) in enumerate(Rs.tail(4).iterrows()):
    ax.annotate(r.tf, (i, r.z), xytext=(282, -2.3 - 0.95 * k), fontsize=6.5, ha="right", va="center", fontstyle="italic",
                arrowprops=dict(arrowstyle="-", lw=0.4, color=GREY, shrinkA=1, shrinkB=1.5))
letter(2.8, 4.35, "d")

# E, survival association of atlas classes in the independent atlas (held-out types)
ax = A_(0.6, 0.5, 2.5, 1.65)
grp = [D[~(VUL | RES)].rho_h.dropna(), D[RES].rho_h.dropna(), D[VUL].rho_h.dropna()]
bp = ax.boxplot(grp, widths=0.55, showfliers=False, patch_artist=True, medianprops=dict(color="black", lw=0.8),
                whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6))
for p_, c in zip(bp["boxes"], ["#E0E0E0", BLUE, NV]): p_.set_facecolor(c); p_.set_linewidth(0.6)
ax.axhline(0, color=GREY, lw=0.4, ls="--")
ax.set_xticks([1, 2, 3]); ax.set_xticklabels(["Other", "Resilience-\nlinked", "Vulnerability-\nlinked"])
ax.set_ylabel("Spearman ρ with survival")
letter(0.02, 2.25, "e")

# F, literature-annotated transcription factors
ax = A_(4.15, 0.5, 2.8, 1.65)
L = LIT.dropna(subset=["gene_z"]).copy(); L["x"] = np.where(L.direction == "pro_death", 0, 1)
def spread(y, gap=0.6):
    y = np.array(y, float); o = np.argsort(y); z = y[o].copy()
    for _ in range(50):
        for q in range(1, len(z)):
            if z[q] - z[q - 1] < gap: m = (z[q] + z[q - 1]) / 2; z[q - 1] = m - gap / 2; z[q] = m + gap / 2
    out = np.empty_like(y); out[o] = z; return out
for d, x0, c in [("pro_death", 0, NVD), ("protective", 1, BLUE)]:
    s_ = L[L.direction == d]
    ax.scatter(np.full(len(s_), x0), s_.gene_z, s=12, color=c, edgecolor="white", lw=0.3, zorder=3)
    ly = spread(s_.gene_z.values)
    for (_, r), yy in zip(s_.iterrows(), ly):
        ax.annotate(r.TF, (x0, r.gene_z), xytext=(x0 + 0.22, yy), fontsize=6.5, fontstyle="italic", ha="left", va="center",
                    arrowprops=dict(arrowstyle="-", lw=0.4, color=GREY, shrinkA=0.5, shrinkB=2))
ax.axhline(0, color=GREY, lw=0.4, ls="--")
ax.set_xlim(-0.4, 1.75); ax.set_xticks([0, 1]); ax.set_xticklabels(["Reported pro-death", "Reported protective"])
ax.set_ylabel("Knockout in susceptible cells (z)"); ax.set_ylim(-6.8, 3)
ax.set_yticks([-6, -4, -2, 0, 2]); ax.set_yticklabels(["−6", "−4", "−2", "0", "2"])
letter(3.55, 2.25, "f")

out = os.path.join(HERE, "EDFig_atlas"); fig.savefig(out + ".pdf", dpi=600); fig.savefig(out + ".png", dpi=300); fig.savefig(out + ".svg")
