#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Redraw Fig. 1 (Main Cohort, 11 methods) and Fig. 3 (External Validation, 11 methods)
strictly anchored to the unified 11-method statistics in:
  - new_plan/out_paperA_unified_stats/table1_gse163973_unified.csv
  - new_plan/out_paperA_unified_stats/table2_gse195452_unified.csv
  - paperA_results_extracted/project/new_plan/out_paperA_main/*/fold_metrics.csv
  - bioinfo/geo/gf_out/stats_ci.json, cloud_stats.json, bioinfo/fig3_data_v3.json

Matches the exact minimalist academic style of original fig1_main.pdf & fig3_external.pdf
(DejaVu Sans, pure white background, no AI/infographic boxes, consistent color coding).
Writes outputs strictly to new_plan/out_paperA_unified_stats/figs/.
"""

import json
import os
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = r"C:\Users\aaa\Documents\deepseek-harness\default-workspace"
STAT_DIR = os.path.join(ROOT, "new_plan", "out_paperA_unified_stats")
FIG_DIR = os.path.join(STAT_DIR, "figs")
EXT_MAIN = os.path.join(ROOT, "paperA_results_extracted", "project", "new_plan", "out_paperA_main")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "font.size": 8.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

t1 = pd.read_csv(os.path.join(STAT_DIR, "table1_gse163973_unified.csv")).set_index("method")
t2 = pd.read_csv(os.path.join(STAT_DIR, "table2_gse195452_unified.csv")).set_index("method")
S = json.load(open(os.path.join(ROOT, "bioinfo", "geo", "gf_out", "stats_ci.json")))
C = json.load(open(os.path.join(ROOT, "bioinfo", "geo", "gf_out", "cloud_stats.json")))
D3 = json.load(open(os.path.join(ROOT, "bioinfo", "fig3_data_v3.json")))

FOLD_KEYS_163 = ["KF1", "KF2", "KF3", "NF1", "NF2", "NF3"]


def parse_ci(ci_str):
    if not isinstance(ci_str, str) or ci_str == "n.a.":
        return None
    m = re.findall(r"[-+]?\d*\.\d+", ci_str)
    return (float(m[0]), float(m[1])) if len(m) == 2 else None


def get_163_folds(method_key, autodl_tag=None):
    if autodl_tag:
        fm = pd.read_csv(os.path.join(EXT_MAIN, f"gse163973_{autodl_tag}", "fold_metrics.csv"))
        fm = fm.set_index("fold").loc[FOLD_KEYS_163]
        return fm["f1_macro"].to_numpy(dtype=float)
    d = C["methods"][method_key] if method_key in C["methods"] else S["8"]["methods"][method_key]
    return np.asarray(d["folds"], dtype=float)


# ==============================================================================
# FIGURE 1: 11-Method Main Cohort Benchmark (GSE163973, 6 donors)
# ==============================================================================
# Tuple: (short_key, t1_row_name, display_label, color, has_13, autodl_tag)
M1 = [
    ("MLP",          "HVG2000 + MLP (256)",               "MLP (256)",        "#2b6cb0", True,  None),
    ("PCA_LR",       "PCA50 + LR",                        "PCA50+LR",         "#2f855a", True,  None),
    ("CellTypist",   "CellTypist",                        "CellTypist",       "#6b46c1", True,  None),
    ("scVI_LR",      "scVI + LR",                         "scVI+LR",          "#dd6b20", False, None),
    ("TF_Sapiens",   "TranscriptFormer-Sapiens (frozen)", "TF-Sapiens",       "#0284c7", False, "TF_Sapiens"),
    ("Geneformer",   "Geneformer V2-104M (frozen)",       "Geneformer V2",    "#c05621", True,  "Geneformer_V2"),
    ("scGPT_whole",  "scGPT whole-human (frozen)",        "scGPT whole",      "#b83280", True,  "scGPT_whole"),
    ("UCE",          "UCE 33L (frozen)",                  "UCE 33L",          "#5f6b7a", False, "UCE"),
    ("scGPT_CP",     "scGPT continual-pt (frozen)",       "scGPT CP",         "#97266d", True,  "scGPT_CP"),
    ("Geneformer_FT","Geneformer V2 (top-layer FT)",      "Geneformer V2-FT", "#2b6cb0", False, None),
    ("scGPT_FT",     "scGPT whole (top-layer FT)",        "scGPT whole-FT",   "#b83280", False, None),
]

fig = plt.figure(figsize=(13.6, 3.7), dpi=300)

# --- Panel A: 8-subtype & 13-subtype OOF macro-F1 ---
ax1 = fig.add_subplot(1, 3, 1)
x = np.arange(len(M1))
w = 0.38
for i, (sk, t1n, lab, col, has13, atag) in enumerate(M1):
    row = t1.loc[t1n]
    o8 = float(row["oof_f1_8"])
    ci8 = parse_ci(row["cell_f1_ci95"])
    ax1.bar(i - w / 2, o8, w, color=col)
    if ci8 is not None:
        ax1.errorbar(i - w / 2, o8, yerr=[[o8 - ci8[0]], [ci8[1] - o8]], fmt="none", ecolor="k", capsize=1.6, lw=0.7)
    if has13 and sk in S["13"]["methods"]:
        d13 = S["13"]["methods"][sk]
        o13, lo13, hi13 = float(d13["oof"]), float(d13["ci_lo"]), float(d13["ci_hi"])
        ax1.bar(i + w / 2, o13, w, color=col, alpha=0.55, hatch="//")
        ax1.errorbar(i + w / 2, o13, yerr=[[o13 - lo13], [hi13 - o13]], fmt="none", ecolor="k", capsize=1.6, lw=0.7)
    else:
        ax1.text(i + w / 2, 0.510, "n.a.", ha="center", va="bottom", fontsize=4.8, color="0.45")

# Family separators: Traditional | Deep gen | Frozen FMs | FT FMs
ax1.axvline(2.5, color="0.85", lw=0.8)
ax1.axvline(3.5, color="0.85", lw=0.8)
ax1.axvline(8.5, color="0.85", lw=0.8)
ax1.set_xticks(x)
ax1.set_xticklabels([m[2] for m in M1], rotation=42, ha="right", fontsize=6.4)
ax1.set_ylabel("OOF macro-F1")
ax1.set_ylim(0.50, 0.84)
ax1.set_title("A  Overall sub-state classification", fontsize=9.0, loc="left")
ax1.legend(
    handles=[
        Line2D([0], [0], color="0.35", lw=6, label="8-subtype"),
        Line2D([0], [0], color="0.35", lw=6, alpha=0.55, label="13-subtype"),
    ],
    fontsize=6.0, frameon=False, loc="upper right",
)

# --- Panel B: Per-fold (donor) variance ---
ax2 = fig.add_subplot(1, 3, 2)
rng = np.random.default_rng(0)
for i, (sk, t1n, lab, col, has13, atag) in enumerate(M1):
    folds = get_163_folds(sk, atag)
    for val, fn in zip(folds, FOLD_KEYS_163):
        isk = fn.startswith("KF")
        ax2.scatter(
            i + rng.normal(0, 0.05), val, s=20,
            facecolor=col if isk else "none", edgecolor=col, linewidth=0.9,
            marker="o" if isk else "^", zorder=3,
        )
    ax2.hlines(np.mean(folds), i - 0.28, i + 0.28, color="k", lw=1.1, zorder=4)

ax2.set_xticks(x)
ax2.set_xticklabels([m[2] for m in M1], rotation=42, ha="right", fontsize=6.4)
ax2.set_ylabel("per-fold macro-F1")
ax2.set_ylim(0.48, 0.84)
ax2.set_title("B  Donor variance dominates", fontsize=9.0, loc="left")
ax2.text(
    0.03, 0.97, "fold range ≈ 0.18\nmean method gap ≈ 0.03",
    transform=ax2.transAxes, va="top", fontsize=6.0, color="0.25",
)
ax2.legend(
    handles=[
        Line2D([0], [0], marker="o", color="none", markerfacecolor="0.3", markeredgecolor="0.3", label="KF"),
        Line2D([0], [0], marker="^", color="none", markerfacecolor="none", markeredgecolor="0.3", label="NF"),
    ],
    fontsize=6.0, frameon=False, loc="lower right",
)

# --- Panel C: Cost vs Accuracy (real measured wall times; TF-Sapiens 1770s, UCE 866s on AutoDL 4090D) ---
ax3 = fig.add_subplot(1, 3, 3)
TIME = {
    "MLP": 61.2, "PCA_LR": 10.4, "CellTypist": 15.2, "scVI_LR": 707.0,
    "TF_Sapiens": 1770.0, "Geneformer": 2762.0, "scGPT_whole": 133.0,
    "UCE": 866.0, "scGPT_CP": 129.0, "Geneformer_FT": 6273.0, "scGPT_FT": 2191.0,
}
MEM = {
    "MLP": 0, "PCA_LR": 0, "CellTypist": 0, "scVI_LR": 68,
    "TF_Sapiens": None, "Geneformer": 1401, "scGPT_whole": 1297,
    "UCE": None, "scGPT_CP": 1297, "Geneformer_FT": 5154, "scGPT_FT": 2554,
}
maxm = max(v for v in MEM.values() if v is not None)
OFF = {
    "MLP": (6, 4, "left"),
    "PCA_LR": (6, 10, "left"),
    "CellTypist": (6, -15, "left"),
    "scVI_LR": (-7, 8, "right"),
    "TF_Sapiens": (-7, 6, "right"),
    "Geneformer": (7, -11, "left"),
    "scGPT_whole": (6, 4, "left"),
    "UCE": (7, -4, "left"),
    "scGPT_CP": (6, -12, "left"),
    "Geneformer_FT": (-4, 15, "center"),
    "scGPT_FT": (-8, -14, "right"),
}
for sk, t1n, lab, col, _, _ in M1:
    o8 = float(t1.loc[t1n, "oof_f1_8"])
    mem_val = MEM[sk]
    if mem_val is None:
        # Hollow triangle for cloud RTX 4090D runs where peak VRAM was not logged (no fabricated VRAM!)
        ax3.scatter(TIME[sk], o8, s=62, facecolor="white", edgecolor=col, linewidth=1.25, marker="^", zorder=4)
    else:
        sz = 35 + 225 * np.sqrt(mem_val / maxm)
        shape = {
            "PCA_LR": "o", "MLP": "o", "CellTypist": "o",
            "Geneformer": "s", "scGPT_whole": "s", "scGPT_CP": "s",
            "scVI_LR": "^", "Geneformer_FT": "^", "scGPT_FT": "^",
        }[sk]
        ax3.scatter(TIME[sk], o8, s=sz, color=col, alpha=0.85, edgecolor="k", linewidth=0.5, marker=shape, zorder=3)
    dx, dy, ha = OFF[sk]
    ax3.annotate(lab, (TIME[sk], o8), xytext=(dx, dy), textcoords="offset points", fontsize=5.6, ha=ha)

ax3.set_xscale("log")
ax3.set_xlim(4, 2.5e4)
ax3.set_ylim(0.55, 0.79)
ax3.set_xlabel("full-run wall time (s, log)")
ax3.set_ylabel("8-subtype OOF macro-F1")
ax3.set_title("C  Cost vs accuracy", fontsize=9.0, loc="left")

h_mem = [
    Line2D([0], [0], marker="o", color="none", markerfacecolor="0.7", markeredgecolor="0.3", markersize=s, label=l)
    for s, l in [(4.8, "CPU only"), (7.6, "1.3 GB"), (9.6, "2.6 GB"), (11.5, "5.2 GB")]
]
h_hw = [
    Line2D([0], [0], marker="o", color="none", markerfacecolor="0.75", markeredgecolor="0.3", markersize=5, label="CPU"),
    Line2D([0], [0], marker="s", color="none", markerfacecolor="0.75", markeredgecolor="0.3", markersize=5, label="local RTX 5060"),
    Line2D([0], [0], marker="^", color="none", markerfacecolor="0.75", markeredgecolor="0.3", markersize=5, label="cloud RTX 4090D"),
    Line2D([0], [0], marker="^", color="none", markerfacecolor="white", markeredgecolor="0.3", markeredgewidth=1.0, markersize=5, label="4090D (VRAM n.r.)"),
]
leg1 = ax3.legend(handles=h_mem, fontsize=5.2, frameon=False, loc="lower right", title="bubble = peak VRAM", title_fontsize=5.3)
ax3.add_artist(leg1)
ax3.legend(handles=h_hw, fontsize=5.0, frameon=False, loc="lower left", title="hardware", title_fontsize=5.2)

plt.tight_layout()
f1_pdf = os.path.join(FIG_DIR, "fig1_main_11methods.pdf")
f1_png = os.path.join(FIG_DIR, "fig1_main_11methods.png")
fig.savefig(f1_pdf, bbox_inches="tight", dpi=600)
fig.savefig(f1_png, bbox_inches="tight", dpi=300)
plt.close(fig)
print(f"[saved] {f1_pdf}")


# ==============================================================================
# FIGURE 3: 11-Method External Validation (GSE163973 vs GSE195452)
# ==============================================================================
# Tuple: (d3_key, t1_name, t2_name, display_label, color)
M3 = [
    ("PCA_LR",      "PCA50 + LR",                        "PCA50 + LR",                                  "PCA50+LR",         "#2f855a"),
    ("MLP",         "HVG2000 + MLP (256)",               "HVG2000 + MLP (256)",                         "MLP (256)",        "#2b6cb0"),
    ("CellTypist",  "CellTypist",                        "CellTypist",                                  "CellTypist",       "#6b46c1"),
    ("scVI_LR",     "scVI + LR",                         "scVI + LR",                                   "scVI+LR",          "#dd6b20"),
    ("TF_Sapiens",  "TranscriptFormer-Sapiens (frozen)", "TranscriptFormer-Sapiens (frozen)",           "TF-Sapiens",       "#0284c7"),
    ("Geneformer",  "Geneformer V2-104M (frozen)",       "Geneformer V2-104M (frozen)",                 "Geneformer V2",    "#c05621"),
    ("GF_FT",       "Geneformer V2 (top-layer FT)",      "Geneformer V2 (top-layer FT, 90% donors)",    "Geneformer V2-FT", "#3182ce"),
    ("scGPT_whole", "scGPT whole-human (frozen)",        "scGPT whole-human (frozen)",                  "scGPT whole",      "#b83280"),
    ("scGPT_FT",    "scGPT whole (top-layer FT)",        "scGPT whole-human (top-layer FT, 90% donors)","scGPT whole-FT",   "#e53e3e"),
    ("UCE",         "UCE 33L (frozen)",                  "UCE 33L (frozen)",                            "UCE 33L",          "#5f6b7a"),
    ("scGPT_CP",    "scGPT continual-pt (frozen)",       "scGPT continual-pt (frozen)",                 "scGPT CP",         "#97266d"),
]

fig3 = plt.figure(figsize=(14.6, 3.8), dpi=300)
x3 = np.arange(len(M3))
w3 = 0.38

# --- Panel A: OOF macro-F1 (6 donors vs 141 donors, unified 11 methods) ---
axA = fig3.add_subplot(1, 3, 1)
for i, (_, n1, n2, lab, col) in enumerate(M3):
    v1 = float(t1.loc[n1, "oof_f1_8"])
    v2 = float(t2.loc[n2, "oof_f1"])
    ci1 = parse_ci(t1.loc[n1, "cell_f1_ci95"])
    ci2 = parse_ci(t2.loc[n2, "cell_f1_ci95"])
    axA.bar(i - w3 / 2, v1, w3, color=col, label="GSE163973 (6 donors)" if i == 0 else None)
    if ci1 is not None:
        axA.errorbar(i - w3 / 2, v1, yerr=[[v1 - ci1[0]], [ci1[1] - v1]], fmt="none", ecolor="k", capsize=1.6, lw=0.75)
    axA.bar(i + w3 / 2, v2, w3, color=col, alpha=0.55, hatch="//", label="GSE195452 (141 donors)" if i == 0 else None)
    if ci2 is not None:
        axA.errorbar(i + w3 / 2, v2, yerr=[[v2 - ci2[0]], [ci2[1] - v2]], fmt="none", ecolor="k", capsize=1.6, lw=0.75)

axA.set_xticks(x3)
axA.set_xticklabels([m[3] for m in M3], rotation=42, ha="right", fontsize=6.3)
axA.set_ylabel("OOF macro-F1")
axA.set_ylim(0.55, 0.825)
axA.set_title("A  Donor scale flips the fine-tuning verdict", fontsize=9.0, loc="left")
axA.legend(fontsize=5.8, frameon=False, loc="upper left")

# --- Panel B: Between-fold SD (6 folds vs 5 folds, unified 11 methods) ---
axB = fig3.add_subplot(1, 3, 2)
sd_m = [float(t1.loc[n1, "donor_f1_sd"]) for _, n1, _, _, _ in M3]
sd_e = [float(t2.loc[n2, "fold5_f1_sd"]) for _, _, n2, _, _ in M3]
cols3 = [m[4] for m in M3]
axB.bar(x3 - w3 / 2, sd_m, w3, color=cols3, label="6 donors (6 folds)")
axB.bar(x3 + w3 / 2, sd_e, w3, color=cols3, alpha=0.55, hatch="//", label="141 donors (5 folds)")
axB.set_xticks(x3)
axB.set_xticklabels([m[3] for m in M3], rotation=42, ha="right", fontsize=6.3)
axB.set_ylabel("between-fold SD of macro-F1")
axB.set_title("B  More donors, less fold variance", fontsize=9.0, loc="left")
axB.legend(fontsize=5.8, frameon=False, loc="upper right")

# --- Panel C: GSE195452 per-subtype F1 (9 models with exported cell-level OOF) ---
axC = fig3.add_subplot(1, 3, 3)
M3_OOF = [m for m in M3 if m[0] in D3["per_class"]]
cls_names = D3["classes"]
Z = np.array([[D3["per_class"][m[0]][c] for m in M3_OOF] for c in cls_names])
im = axC.imshow(Z, aspect="auto", cmap="RdYlBu", vmin=0.3, vmax=1.0)
axC.set_xticks(range(len(M3_OOF)))
axC.set_xticklabels([m[3] for m in M3_OOF], rotation=52, ha="right", fontsize=5.8)
axC.set_yticks(range(len(cls_names)))
axC.set_yticklabels([c.replace("Fibro_", "") for c in cls_names], fontsize=6.0)
for i in range(len(cls_names)):
    for j in range(len(M3_OOF)):
        axC.text(j, i, f"{Z[i, j]:.2f}", ha="center", va="center", fontsize=4.5, color="k")
axC.set_title("C  GSE195452 per-subtype F1 (cell OOF)", fontsize=9.0, loc="left")
cb = fig3.colorbar(im, ax=axC, fraction=0.035, pad=0.02)
cb.ax.tick_params(labelsize=5.6)

plt.tight_layout()
f3_pdf = os.path.join(FIG_DIR, "fig3_external_11methods.pdf")
f3_png = os.path.join(FIG_DIR, "fig3_external_11methods.png")
fig3.savefig(f3_pdf, bbox_inches="tight", dpi=600)
fig3.savefig(f3_png, bbox_inches="tight", dpi=300)
plt.close(fig3)
print(f"[saved] {f3_pdf}")
