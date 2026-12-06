"""Draw an accurate, publication-ready CC-VAE/scVI architecture figure."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import numpy as np

OUT = Path(r"C:\Users\Red\ZCodeProject\GPB\一返\figures")
OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({
    "font.family": "Arial", "font.size": 8.5, "axes.linewidth": 0.7,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
})
COL = {
    "ink": "#17202A", "muted": "#5C6670", "blue": "#EAF2F8",
    "blue_edge": "#5B84A2", "green": "#EDF5EF", "green_edge": "#62956F",
    "gold": "#FBF5E7", "gold_edge": "#A58B45", "gray": "#F4F5F6",
    "gray_edge": "#7B838A", "white": "#FFFFFF",
}
fig = plt.figure(figsize=(7.25, 4.25))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 100); ax.set_ylim(0, 60); ax.axis("off")


def box(x, y, w, h, title, lines, face, edge, title_size=9):
    patch = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.45,rounding_size=1.1",
                           linewidth=0.9, edgecolor=edge, facecolor=face)
    ax.add_patch(patch)
    ax.text(x + w / 2, y + h - 3.2, title, ha="center", va="top",
            fontsize=title_size, fontweight="bold", color=COL["ink"])
    for j, line in enumerate(lines):
        ax.text(x + w / 2, y + h - 7.2 - 4.0 * j, line, ha="center", va="top",
                fontsize=7.5, color=COL["ink"])
    return patch


def arrow(x1, y1, x2, y2, color=COL["gray_edge"]):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>",
                                 mutation_scale=11, linewidth=1.0, color=color))


def panel_label(x, y, label):
    ax.text(x, y, label, fontsize=12, fontweight="bold", color=COL["ink"], va="top")


panel_label(1, 59, "a")
box(3, 33, 19, 21, "Observed input", [
    "Raw count matrix $X$", "cells × genes", "sample covariate $b_i$",
    "library size $\\ell_i=\\sum_g x_{ig}$",
], COL["gray"], COL["gray_edge"])
panel_label(25, 59, "b")
box(27, 33, 20, 21, "Encoder $q_\\phi(z|x)$", [
    "$\\log(1+x)$ only", "2 fully connected layers", "128 hidden units; dropout 0.1",
    "$\\mu_\\phi(x),\\ \\sigma_\\phi(x)$",
], COL["blue"], COL["blue_edge"])

panel_label(50, 59, "c")
box(52, 33, 19, 21, "Latent state", [
    "$z_i=\\mu_\\phi+\\sigma_\\phi\\odot\\epsilon$", "$\\epsilon\\sim\\mathcal{N}(0,I)$",
    "$z_i\\in\\mathbb{R}^{20}$", "$z_i\\sim\\mathcal{N}(0,I)$ prior",
], COL["gold"], COL["gold_edge"])
panel_label(74, 59, "d")
box(76, 33, 21, 21, "Conditional decoder", [
    "$p_\\eta(x|z,b,\\ell)$", "2 layers; 128 hidden units", "$[z_i,b_i]$ + observed $\\ell_i$",
    "ZINB: $\\mu_{ig},\\theta_g,\\pi_{ig}$",
], COL["green"], COL["green_edge"])
arrow(22, 43.5, 27, 43.5); arrow(47, 43.5, 52, 43.5); arrow(71, 43.5, 76, 43.5)
# Covariate bypass to decoder
arrow(12.5, 33, 12.5, 27)
arrow(12.5, 27, 86.5, 27)
arrow(86.5, 27, 86.5, 33)
ax.text(49.5, 29.5, "sample-level batch enters reconstruction, not the encoder",
        ha="center", va="top", fontsize=7.8, color=COL["muted"])

panel_label(1, 24, "e")
box(3, 2.5, 43, 20, "Training objective", [
    "$\\mathcal{L}=\\mathbb{E}_{q_\\phi(z|x)}[\\log p_\\eta(x|z,b,\\ell)]$",
    "$-\\,D_{KL}(q_\\phi(z|x)\\,\\|\\,\\mathcal{N}(0,I))$",
    "Adam; mini-batch 128; early stopping on validation ELBO",
], COL["gray"], COL["gray_edge"], title_size=8.8)

panel_label(50, 24, "f")
box(52, 2.5, 45, 20, "Outputs and relation to scVI", [
    "Integrated latent $z$: kNN, Leiden, UMAP", "Optional denoised expression for marker analysis",
    "CC-VAE = configured scvi.model.SCVI", "No new neural architecture is claimed",
], COL["blue"], COL["blue_edge"], title_size=8.8)
arrow(86.5, 33, 86.5, 20)

fig.savefig(OUT / "Figure1.pdf", bbox_inches="tight", pad_inches=0.04)
fig.savefig(OUT / "Figure1.png", dpi=600, bbox_inches="tight", pad_inches=0.04)
fig.savefig(OUT / "Figure1.svg", bbox_inches="tight", pad_inches=0.04)
plt.close(fig)
print(OUT / "Figure1.pdf")
