"""Shared matplotlib style for all paper figures (vector PDF, fonts embedded as TrueType).
NeurIPS text width is 5.5 in; figures are drawn at final size so fonts are 6-8 pt in print."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

TEXTWIDTH = 5.5
INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"
# method colours (fixed across all figures)
COL = {"diffmeans": "#257de0", "pca": "#f47230", "ica": "#00b894", "sae": "#d99400", "probe": "#e24d8b",
       "random": "#8a8a8a", "measured": "#1f1f1f"}
MODEL_COL = {"scGPT": "#6a4ce2", "Geneformer": "#008a17", "TranscriptFormer": "#ec4647", "UCE": "#257de0"}
MODEL_MK = {"scGPT": "o", "Geneformer": "s", "TranscriptFormer": "^", "UCE": "D"}
DIV = LinearSegmentedColormap.from_list("div", ["#257de0", "#f4f4f4", "#f47230"])
SEQ = LinearSegmentedColormap.from_list("seq", ["#f4f8fe", "#84b9f3", "#257de0", "#0e3d7e"])
NICE = {"diffmeans": "Diff-of-means", "probe": "Logistic probe", "pca:top1": "PCA top-1", "ica:top1": "ICA top-1",
        "sae:top1": "SAE top-1", "pca:combo10": "PCA top-10", "ica:combo10": "ICA top-10", "sae:combo10": "SAE top-10",
        "random": "Random", "sae:top1pos": "SAE top-1 (active in target)", "sae:clamp1": "SAE clamp-1",
        "sae:clamp10": "SAE clamp-10", "sae:clamp50": "SAE clamp-50"}

plt.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "DejaVu Sans", "font.size": 6,
    "axes.titlesize": 6.5, "axes.labelsize": 6, "xtick.labelsize": 5.5, "ytick.labelsize": 5.5, "legend.fontsize": 5.3,
    "axes.edgecolor": MUTED, "axes.labelcolor": INK, "text.color": INK, "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.linewidth": 0.6, "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.45,
    "axes.axisbelow": True, "legend.frameon": False, "lines.linewidth": 1.1, "lines.markersize": 3.0,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.02, "figure.dpi": 200, "axes.titlelocation": "left",
    "axes.titlepad": 3, "legend.handlelength": 1.6, "legend.columnspacing": 1.0, "legend.handletextpad": 0.5,
})


def fam(method):
    return method.split(":")[0]


def panel(ax, letter, dx=-0.02, dy=1.02, **kw):
    """Bold panel letter (A, B, C ...) at the top-left corner of an axes, outside the plot area."""
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=8.5, fontweight="bold", va="bottom", ha="right",
            color=INK, **kw)


def save(fig, path):
    fig.savefig(path)  # vector PDF
    fig.savefig(path.replace(".pdf", ".png"), dpi=220)  # preview only (not shipped)
    plt.close(fig)
