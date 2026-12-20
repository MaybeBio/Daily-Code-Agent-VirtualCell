#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Clean academic IEEE J-BHI figures matching the exact visual style of
manuscript/overleaf_final/figs/fig1_main.pdf and fig4_donor_scaling.pdf:
  - Pure white background, no pastel shading bands, no rounded callout boxes,
    no baked-in footnotes, no bold suptitles.
  - Regular-weight left-aligned 'A  ...', 'B  ...', 'C  ...' titles,
    sentence-case axis labels, DejaVu Sans, restrained muted palette
    (PCA50+LR forest green, Geneformer-V2 rust, TF-Sapiens steel blue,
    scGPT muted magenta, UCE slate gray).

Outputs (600 DPI PDF + PNG) written strictly to:
  new_plan/out_paperA_unified_stats/figs/
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.colors import TwoSlopeNorm

ROOT = r"C:\Users\aaa\Documents\deepseek-harness\default-workspace"
STAT_DIR = os.path.join(ROOT, "new_plan", "out_paperA_unified_stats")
FIG_DIR = os.path.join(STAT_DIR, "figs")
os.makedirs(FIG_DIR, exist_ok=True)

# Match existing manuscript fig1_main.pdf & fig4_donor_scaling.pdf typography
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "font.size": 7.5,
    "axes.titlesize": 8.2,
    "axes.titleweight": "normal",
    "axes.labelsize": 7.5,
    "xtick.labelsize": 7.0,
    "ytick.labelsize": 7.0,
    "legend.fontsize": 6.3,
    "axes.linewidth": 0.75,
    "xtick.major.width": 0.75,
    "ytick.major.width": 0.75,
    "xtick.major.size": 3.0,
    "ytick.major.size": 3.0,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

df_grid = pd.read_csv(os.path.join(STAT_DIR, "table_2d_grid_unified_stats.csv"))
df_ft = pd.read_csv(os.path.join(STAT_DIR, "supp_table_ft_corners_summary.csv"))

donors = [6, 15, 40, 100]
ks = ["8", "32", "128", "all"]
k_labels = ["8", "32", "128", "all"]


def get_matrix(model_name, col):
    sub = df_grid[df_grid["model"] == model_name]
    mat = np.full((len(donors), len(ks)), np.nan)
    for i, d in enumerate(donors):
        for j, k in enumerate(ks):
            r = sub[(sub["n_donor"] == d) & (sub["cells_per_class"].astype(str) == k)]
            if len(r) == 1:
                mat[i, j] = float(r[col].iloc[0])
    return mat


# ==============================================================================
# MAIN FIGURE: 3-panel IEEE J-BHI double-column (7.16 x 2.85 in, compact & clean)
# ==============================================================================
fig = plt.figure(figsize=(7.16, 2.85), dpi=600)

gs_left = gridspec.GridSpec(
    1, 3,
    width_ratios=[1.0, 1.0, 0.07],
    wspace=0.14,
    left=0.088, right=0.492, top=0.88, bottom=0.175,
)
gs_right = gridspec.GridSpec(
    1, 1,
    left=0.662, right=0.988, top=0.88, bottom=0.175,
)

axA = fig.add_subplot(gs_left[0, 0])
axB = fig.add_subplot(gs_left[0, 1])
cax = fig.add_subplot(gs_left[0, 2])
axC = fig.add_subplot(gs_right[0, 0])

norm = TwoSlopeNorm(vmin=-0.09, vcenter=0.0, vmax=0.09)
cmap = plt.cm.RdBu


def draw_heatmap(ax, model_name, title, show_ylabel=True):
    mat = get_matrix(model_name, "delta_pooled_f1_mean")
    pmat = get_matrix(model_name, "f1_holm_within_model")
    im = ax.imshow(mat, cmap=cmap, norm=norm, aspect="auto")

    ax.set_xticks(range(len(ks)))
    ax.set_xticklabels(k_labels)
    ax.set_yticks(range(len(donors)))
    ax.set_yticklabels([f"$n$={d}" for d in donors] if show_ylabel else [])
    ax.set_xlabel("cells / class / donor ($k$)", labelpad=4)
    if show_ylabel:
        ax.set_ylabel("training donors", labelpad=4)
    ax.set_title(title, loc="left", pad=7, fontsize=7.6)

    # Subtle cell dividers
    ax.set_xticks(np.arange(-0.5, len(ks), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(donors), 1), minor=True)
    ax.grid(which="minor", color="white", linestyle="-", linewidth=0.9)
    ax.tick_params(which="minor", bottom=False, left=False)

    for i in range(len(donors)):
        for j in range(len(ks)):
            val = mat[i, j]
            pv = pmat[i, j]
            star = "*" if (np.isfinite(pv) and pv < 0.05) else ""
            txt = f"{val:+.3f}{star}"
            color = "white" if abs(val) >= 0.055 else "#111111"
            ax.text(j, i, txt, ha="center", va="center", fontsize=5.4, color=color)
    return im


imA = draw_heatmap(axA, "TF_Sapiens", "A  TF-Sapiens ($\\Delta$F1)", show_ylabel=True)
imB = draw_heatmap(axB, "Geneformer_V2", "B  Geneformer V2 ($\\Delta$F1)", show_ylabel=False)

cbar = fig.colorbar(imA, cax=cax)
cbar.set_label("$\\Delta$ macro-F1", fontsize=7.0, labelpad=3)
cbar.ax.tick_params(labelsize=6.4)
cbar.set_ticks([-0.08, -0.04, 0.0, 0.04, 0.08])

# Panel C: Pure-white classic matplotlib curves matching fig4_donor_scaling.pdf
x_pos = np.arange(len(donors))
axC.grid(True, color="#EAEAEA", linestyle="-", linewidth=0.55, zorder=0)

sub_tf = df_grid[(df_grid["model"] == "TF_Sapiens") & (df_grid["cells_per_class"] == "all")].set_index("n_donor").loc[donors]
axC.errorbar(
    x_pos, sub_tf["cls_pooled_f1_mean"], yerr=sub_tf["cls_pooled_f1_sd"],
    color="#2E8457", marker="o", markersize=4.3, linewidth=1.6, capsize=2.0,
    label="PCA50+LR", zorder=5,
)

# Fine-tuned Geneformer-V2 at k=all (N=6 and N=100), matching fig4_donor_scaling.pdf rust + triangle
ft_all = df_ft[df_ft["k"] == "all"].set_index("n_donor")
axC.errorbar(
    [0, 3],
    [float(ft_all.loc[6, "pooled_f1_mean"]), float(ft_all.loc[100, "pooled_f1_mean"])],
    yerr=[float(ft_all.loc[6, "pooled_f1_sd"]), float(ft_all.loc[100, "pooled_f1_sd"])],
    color="#B85222", marker="^", markersize=4.8, linestyle="--", linewidth=1.45, capsize=2.0,
    label="Geneformer V2-FT", zorder=6,
)

# 5 Frozen FMs at k=all using muted academic colors from fig1_main.pdf
fm_styles = [
    ("TF_Sapiens",    "TF-Sapiens",    "#2B6CB0", "s", "-",  1.35, 3.8),
    ("Geneformer_V2", "Geneformer V2", "#D97724", "^", ":",  1.15, 3.6),
    ("scGPT_whole",   "scGPT whole",   "#B03A7C", "v", "-",  1.05, 3.5),
    ("scGPT_CP",      "scGPT CP",      "#8B5E83", "d", ":",  0.95, 3.2),
    ("UCE",           "UCE 33L",       "#5F6B7A", "x", "-.", 1.05, 3.8),
]
for mkey, mlab, col, mk, ls, lw, ms in fm_styles:
    sub = df_grid[(df_grid["model"] == mkey) & (df_grid["cells_per_class"] == "all")].set_index("n_donor").loc[donors]
    axC.errorbar(
        x_pos, sub["fm_pooled_f1_mean"], yerr=sub["fm_pooled_f1_sd"],
        color=col, marker=mk, linestyle=ls, linewidth=lw, markersize=ms, capsize=1.6,
        label=mlab, zorder=4,
    )

# Single restrained plain-text delta callout (identical style to existing fig4_donor_scaling.pdf!)
axC.annotate(
    "+0.0237",
    xy=(2.97, 0.7766), xytext=(2.20, 0.792),
    fontsize=6.6, color="#111111", ha="center", va="center",
    arrowprops=dict(arrowstyle="->", color="#111111", lw=0.8, shrinkA=1, shrinkB=3),
)

axC.set_xticks(x_pos)
axC.set_xticklabels([f"$n$={d}" for d in donors])
axC.set_xlim(-0.25, 3.25)
axC.set_ylim(0.415, 0.818)
axC.set_xlabel("training donors (at $k$ = all)", labelpad=4)
axC.set_ylabel("OOF macro-F1", labelpad=4)
axC.set_title("C  Donor-count scaling ($k$ = all)", loc="left", pad=7, fontsize=7.6)
axC.spines["top"].set_visible(False)
axC.spines["right"].set_visible(False)

# Clean unboxed legend tucked cleanly into open lower-right area below all curves
axC.legend(
    loc="lower right", ncol=2, frameon=False,
    columnspacing=0.65, handletextpad=0.35, handlelength=1.4,
    labelspacing=0.22, fontsize=6.2, borderaxespad=0.3,
)

out_main_pdf = os.path.join(FIG_DIR, "fig4_three_regime_crossover.pdf")
out_main_png = os.path.join(FIG_DIR, "fig4_three_regime_crossover.png")
fig.savefig(out_main_pdf, dpi=600)
fig.savefig(out_main_png, dpi=600)
plt.close(fig)
print(f"[saved] {out_main_pdf}")
print(f"[saved] {out_main_png}")


# ==============================================================================
# SUPPLEMENTARY FIGURE: All 5 Frozen FMs 4x4 Delta-F1 Heatmaps (7.16 x 2.05 in)
# Clean academic style without baked-in bold suptitle (caption goes in LaTeX).
# ==============================================================================
fig2 = plt.figure(figsize=(7.16, 2.05), dpi=600)
gs2 = gridspec.GridSpec(
    1, 6,
    width_ratios=[1, 1, 1, 1, 1, 0.085],
    wspace=0.14,
    left=0.092, right=0.915, top=0.86, bottom=0.21,
)
norm2 = TwoSlopeNorm(vmin=-0.20, vcenter=0.0, vmax=0.08)
all5 = [
    ("TF_Sapiens", "A  TF-Sapiens"),
    ("Geneformer_V2", "B  Geneformer V2"),
    ("scGPT_whole", "C  scGPT whole"),
    ("scGPT_CP", "D  scGPT CP"),
    ("UCE", "E  UCE 33L"),
]
im_last = None
for idx, (mkey, mlab) in enumerate(all5):
    ax = fig2.add_subplot(gs2[0, idx])
    mat = get_matrix(mkey, "delta_pooled_f1_mean")
    pmat = get_matrix(mkey, "f1_holm_within_model")
    im_last = ax.imshow(mat, cmap=cmap, norm=norm2, aspect="auto")
    ax.set_xticks(range(len(ks)))
    ax.set_xticklabels(k_labels, fontsize=6.5)
    ax.set_yticks(range(len(donors)))
    ax.set_yticklabels([f"$n$={d}" for d in donors] if idx == 0 else [], fontsize=6.5)
    ax.set_title(mlab, loc="left", fontsize=7.2, pad=5)
    if idx == 0:
        ax.set_ylabel("training donors", fontsize=7.0)
    if idx == 2:
        ax.set_xlabel("cells / class / donor ($k$)", fontsize=7.0, labelpad=4)
    ax.set_xticks(np.arange(-0.5, len(ks), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(donors), 1), minor=True)
    ax.grid(which="minor", color="white", linestyle="-", linewidth=0.8)
    ax.tick_params(which="minor", bottom=False, left=False)
    for i in range(len(donors)):
        for j in range(len(ks)):
            val = mat[i, j]
            star = "*" if (np.isfinite(pmat[i, j]) and pmat[i, j] < 0.05) else ""
            col = "white" if (val <= -0.115 or val >= 0.045) else "#111111"
            ax.text(j, i, f"{val:+.3f}{star}", ha="center", va="center", fontsize=4.6, color=col)

cax2 = fig2.add_subplot(gs2[0, 5])
cb2 = fig2.colorbar(im_last, cax=cax2)
cb2.set_label("$\\Delta$ macro-F1", fontsize=6.8, labelpad=3)
cb2.ax.tick_params(labelsize=6.2)

out_sup_pdf = os.path.join(FIG_DIR, "supp_fig_2d_all5_models.pdf")
out_sup_png = os.path.join(FIG_DIR, "supp_fig_2d_all5_models.png")
fig2.savefig(out_sup_pdf, dpi=600)
fig2.savefig(out_sup_png, dpi=600)
plt.close(fig2)
print(f"[saved] {out_sup_pdf}")
print(f"[saved] {out_sup_png}")
