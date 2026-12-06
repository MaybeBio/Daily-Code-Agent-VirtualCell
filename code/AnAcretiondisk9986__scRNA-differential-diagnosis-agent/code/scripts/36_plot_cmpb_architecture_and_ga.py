# ==============================================================================
# 36_plot_cmpb_architecture_and_ga.py
# Programmatically generates two publication-grade Elsevier CMPB figures (300 dpi):
#   1) benchmark_v2/cmpb_figures/Fig1_architecture_workflow.png (14.0 x 8.2 in)
#   2) benchmark_v2/cmpb_figures/Graphical_Abstract_CMPB.png    (2656 x 1062 px, 2.5:1)
# Pure vector-style matplotlib geometry, colorblind-safe Nature/Elsevier palette.
# Revised for CMPB Major Revision: honest framing, accurate Panel A/Stage 2 wording,
# and reconciled empirical callouts.
# ==============================================================================

import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle, Polygon
from PIL import Image

OUT_DIR = r"d:\探索\benchmark_v2\cmpb_figures"
os.makedirs(OUT_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "axes.unicode_minus": False,
    "figure.facecolor": "#FFFFFF",
    "savefig.facecolor": "#FFFFFF",
})

# Colorblind-safe Nature / Elsevier palette harmonized with Figs 2-4
PAL = {
    "ink":          "#0F172A",
    "ink_mid":      "#334155",
    "ink_muted":    "#64748B",
    "panel_bg":     "#F8FAFC",
    "panel_edge":   "#CBD5E1",
    "white":        "#FFFFFF",

    # Crimson / Alert (Doublet hallucinations, conflict abstention)
    "red_dark":     "#991B1B",
    "red_main":     "#C0392B",
    "red_edge":     "#DC2626",
    "red_bg":       "#FEF2F2",
    "red_chip":     "#FEE2E2",

    # Amber / Warning (Override bias, No-lineage artifact abstention)
    "amb_dark":     "#92400E",
    "amb_main":     "#C2410C",
    "amb_edge":     "#D97706",
    "amb_bg":       "#FFFBEB",
    "amb_chip":     "#FEF3C7",

    # Emerald / Guardrail (matching #1B7837 in Figs 2-4)
    "grn_dark":     "#14532D",
    "grn_main":     "#1B7837",
    "grn_edge":     "#1B7837",
    "grn_bg":       "#ECFDF5",
    "grn_chip":     "#D1FAE5",

    # Cobalt / Stage 2 Active Agent (matching Okabe-Ito #0072B2)
    "blu_dark":     "#1E3A8A",
    "blu_main":     "#0072B2",
    "blu_edge":     "#1D4ED8",
    "blu_bg":       "#EFF6FF",
    "blu_chip":     "#DBEAFE",

    # Purple / Exploratory Tool #5 (matching #6A3D9A in Figs 2-4)
    "pur_dark":     "#4C1D95",
    "pur_main":     "#6A3D9A",
    "pur_edge":     "#7C3AED",
    "pur_bg":       "#F5F3FF",
    "pur_chip":     "#EDE9FE",

    # Slate / Upstream QC & Clustering
    "slt_dark":     "#1E293B",
    "slt_main":     "#475569",
    "slt_edge":     "#94A3B8",
    "slt_bg":       "#F1F5F9",
}


def rbox(ax, x, y, w, h, fc="#FFFFFF", ec="#CBD5E1", lw=1.0, r=0.08, ls="-", zorder=2, alpha=1.0):
    """Draw a crisp rounded rectangle with zero padding distortion."""
    p = FancyBboxPatch(
        (x, y), w, h,
        boxstyle=f"round,pad=0,rounding_size={r}",
        facecolor=fc, edgecolor=ec, linewidth=lw, linestyle=ls,
        zorder=zorder, alpha=alpha
    )
    ax.add_patch(p)
    return p


def header_box(ax, x, y, w, h, hdr_h, fc="#FFFFFF", ec="#CBD5E1", hdr_fc="#1E293B",
               hdr_text="", hdr_tc="#FFFFFF", hdr_fs=8.5, lw=1.1, r=0.07, zorder=2):
    """Draw a card with a solid top header band."""
    rbox(ax, x, y, w, h, fc=fc, ec=ec, lw=lw, r=r, zorder=zorder)
    rbox(ax, x, y + h - hdr_h, w, hdr_h, fc=hdr_fc, ec=ec, lw=lw * 0.8, r=r, zorder=zorder + 1)
    ax.add_patch(Rectangle(
        (x + 0.012, y + h - hdr_h), w - 0.024, hdr_h * 0.48,
        facecolor=hdr_fc, edgecolor="none", zorder=zorder + 1.5
    ))
    if hdr_text:
        ax.text(
            x + w / 2.0, y + h - hdr_h / 2.0, hdr_text,
            ha="center", va="center", fontsize=hdr_fs, fontweight="bold",
            color=hdr_tc, zorder=zorder + 2
        )


def arrow(ax, x1, y1, x2, y2, color="#475569", lw=1.5, ms=12, ls="-", rad=0.0, zorder=5):
    """Draw a sharp publication-grade directional arrow."""
    a = FancyArrowPatch(
        (x1, y1), (x2, y2),
        arrowstyle="-|>,head_length=5.5,head_width=3.2",
        connectionstyle=f"arc3,rad={rad}",
        color=color, linewidth=lw, linestyle=ls,
        mutation_scale=ms / 10.0, zorder=zorder,
        shrinkA=0, shrinkB=0
    )
    ax.add_patch(a)
    return a


def elbow_arrow(ax, pts, color="#475569", lw=1.5, ms=12, zorder=5):
    """Draw a multi-segment orthogonal polyline ending in a crisp arrowhead."""
    xs = [p[0] for p in pts[:-1]]
    ys = [p[1] for p in pts[:-1]]
    ax.plot(xs, ys, color=color, linewidth=lw, solid_capstyle="round", solid_joinstyle="round", zorder=zorder)
    arrow(ax, pts[-2][0], pts[-2][1], pts[-1][0], pts[-1][1], color=color, lw=lw, ms=ms, zorder=zorder)


def panel_badge(ax, x, y, letter, title, accent="#1E293B", fs=10.2):
    """Draw a clean panel letter pill + bold title."""
    rbox(ax, x, y - 0.125, 0.27, 0.25, fc=accent, ec="none", r=0.05, zorder=4)
    ax.text(x + 0.135, y, letter, ha="center", va="center",
            fontsize=9.8, fontweight="bold", color="#FFFFFF", zorder=5)
    ax.text(x + 0.36, y, title, ha="left", va="center",
            fontsize=fs, fontweight="bold", color=PAL["ink"], zorder=5)


def pill(ax, x, y, w, h, text, fc="#DBEAFE", ec="#1D4ED8", tc="#1E3A8A", fs=7.2, bold=True, zorder=5):
    rbox(ax, x, y, w, h, fc=fc, ec=ec, lw=0.75, r=0.055, zorder=zorder)
    ax.text(x + w / 2.0, y + h / 2.0, text, ha="center", va="center",
            fontsize=fs, fontweight="bold" if bold else "normal", color=tc, zorder=zorder + 1)


# ==============================================================================
# FIGURE 1: Architecture & End-to-End Workflow (14.0 x 8.2 in, 300 dpi)
# ==============================================================================
def build_fig1():
    W, H = 14.0, 8.2
    fig = plt.figure(figsize=(W, H), dpi=300)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(0, H)
    ax.axis("off")

    # Main title banner (CMPB revised title)
    ax.text(
        0.25, 7.93,
        "Deterministic Cluster-Level Abstention Layer (v2.2 Frozen) for LLM-Based scRNA-seq Annotation",
        ha="left", va="center", fontsize=11.6, fontweight="bold", color=PAL["ink"]
    )
    ax.text(
        13.75, 7.93,
        "Failure-Mode Diagnosis  •  Frozen Symbolic Gate  •  Droplet-QC Integration",
        ha="right", va="center", fontsize=8.1, color=PAL["ink_muted"]
    )
    ax.plot([0.25, 13.75], [7.73, 7.73], color="#E2E8F0", lw=1.0)

    # --------------------------------------------------------------------------
    # PANEL A (Top): Structural Failure Modes (y = 5.66 .. 7.62)
    # --------------------------------------------------------------------------
    rbox(ax, 0.25, 5.66, 13.50, 1.96, fc=PAL["panel_bg"], ec=PAL["panel_edge"], lw=1.0, r=0.10, zorder=1)
    panel_badge(ax, 0.40, 7.41, "A",
                "Structural Failure Modes of Passive & Advisory LLM Annotation",
                accent=PAL["red_main"], fs=10.2)

    # Left Sub-card: Passive LLM / Static Consensus
    rbox(ax, 0.40, 5.79, 6.22, 1.40, fc="#FFFFFF", ec="#FECACA", lw=1.0, r=0.08, zorder=2)
    ax.text(0.56, 7.03, "1. Passive LLM / Static Consensus",
            ha="left", va="center", fontsize=8.8, fontweight="bold", color=PAL["red_dark"], zorder=3)
    ax.text(6.46, 7.03, "Single-shot prompt; no active verification",
            ha="right", va="center", fontsize=7.5, style="italic", color=PAL["ink_muted"], zorder=3)

    # Mini-flow A1 -> A2 -> A3
    rbox(ax, 0.54, 5.93, 1.66, 0.92, fc=PAL["slt_bg"], ec=PAL["slt_edge"], lw=0.9, r=0.06, zorder=3)
    ax.text(1.37, 6.60, "Top-20 Marker Table", ha="center", va="center", fontsize=8.0, fontweight="bold", color=PAL["ink"], zorder=4)
    ax.text(1.37, 6.24, "Static DE gene list only;\nno genome or negative\nmarker inspection", ha="center", va="center", fontsize=7.1, color=PAL["ink_mid"], linespacing=1.22, zorder=4)

    arrow(ax, 2.21, 6.39, 2.47, 6.39, color=PAL["red_main"], lw=1.5)

    rbox(ax, 2.49, 5.93, 1.80, 0.92, fc=PAL["red_bg"], ec="#FCA5A5", lw=0.9, r=0.06, zorder=3)
    ax.text(3.39, 6.60, "Closed-World Bias", ha="center", va="center", fontsize=8.0, fontweight="bold", color=PAL["red_dark"], zorder=4)
    ax.text(3.39, 6.24, "Abstention permitted,\nbut rarely triggered\nunder doublets", ha="center", va="center", fontsize=7.1, color=PAL["ink_mid"], linespacing=1.22, zorder=4)

    arrow(ax, 4.30, 6.39, 4.56, 6.39, color=PAL["red_main"], lw=1.5)

    rbox(ax, 4.58, 5.93, 1.90, 0.92, fc=PAL["red_chip"], ec=PAL["red_edge"], lw=1.2, r=0.06, zorder=3)
    ax.text(5.53, 6.59, "81.8% – 90.9%", ha="center", va="center", fontsize=10.5, fontweight="bold", color=PAL["red_dark"], zorder=4)
    ax.text(5.53, 6.20, "Doublet Hallucination\n(all 6 LLM backbones\n& static consensus)", ha="center", va="center", fontsize=7.1, fontweight="bold", color=PAL["red_main"], linespacing=1.18, zorder=4)

    # Right Sub-card: Advisory Agent (Arm 3)
    rbox(ax, 6.82, 5.79, 6.78, 1.40, fc="#FFFFFF", ec="#FDE68A", lw=1.0, r=0.08, zorder=2)
    ax.text(6.98, 7.03, "2. Advisory Agent (Arm 3 — Soft-Prompted Panel Alerts)",
            ha="left", va="center", fontsize=8.8, fontweight="bold", color=PAL["amb_dark"], zorder=3)
    ax.text(13.44, 7.03, "Model retains free-text override authority",
            ha="right", va="center", fontsize=7.5, style="italic", color=PAL["ink_muted"], zorder=3)

    # Mini-flow A4 -> A5 -> A6
    rbox(ax, 6.96, 5.93, 2.48, 0.92, fc=PAL["amb_bg"], ec="#FCD34D", lw=0.9, r=0.06, zorder=3)
    ax.text(8.20, 6.67, "Observed Trace Patterns", ha="center", va="center", fontsize=7.9, fontweight="bold", color=PAL["amb_dark"], zorder=4)
    ax.text(7.06, 6.39, "• Absent Reference Feature", ha="left", va="center", fontsize=7.0, fontweight="bold", color=PAL["ink"], zorder=4)
    ax.text(7.18, 6.23, "(e.g., TRAC absent in PBMC 3k features)", ha="left", va="center", fontsize=6.75, color=PAL["ink_mid"], zorder=4)
    ax.text(7.06, 6.04, "• High Background (CD3D pct_out = 52%)", ha="left", va="center", fontsize=6.9, fontweight="bold", color=PAL["ink"], zorder=4)

    arrow(ax, 9.45, 6.39, 9.69, 6.39, color=PAL["amb_main"], lw=1.5)

    rbox(ax, 9.71, 5.93, 1.58, 0.92, fc=PAL["amb_bg"], ec="#F59E0B", lw=0.9, r=0.06, zorder=3)
    ax.text(10.50, 6.60, "Advisory Override", ha="center", va="center", fontsize=7.9, fontweight="bold", color=PAL["amb_dark"], zorder=4)
    ax.text(10.50, 6.24, "LLM rationalizes away\ntool conflict alerts to\nforce a single label", ha="center", va="center", fontsize=6.95, color=PAL["ink_mid"], linespacing=1.22, zorder=4)

    arrow(ax, 11.30, 6.39, 11.56, 6.39, color=PAL["amb_main"], lw=1.5)

    rbox(ax, 11.58, 5.93, 1.88, 0.92, fc=PAL["amb_chip"], ec=PAL["amb_main"], lw=1.2, r=0.06, zorder=3)
    ax.text(12.52, 6.63, "Tool-Alert Override Bias", ha="center", va="center", fontsize=7.7, fontweight="bold", color=PAL["amb_dark"], zorder=4)
    ax.text(12.52, 6.36, "Fast LLMs: up to 63.6%", ha="center", va="center", fontsize=8.0, fontweight="bold", color=PAL["red_dark"], zorder=4)
    ax.text(12.52, 6.10, "Flagship Opus: 22.7%", ha="center", va="center", fontsize=8.0, fontweight="bold", color=PAL["amb_main"], zorder=4)

    # --------------------------------------------------------------------------
    # PANEL B (Center / Main): Deterministic Abstention Layer (y = 1.80 .. 5.50)
    # --------------------------------------------------------------------------
    rbox(ax, 0.25, 1.80, 13.50, 3.70, fc=PAL["panel_bg"], ec=PAL["grn_edge"], lw=1.25, r=0.10, zorder=1)
    panel_badge(ax, 0.40, 5.29, "B",
                "Proposed Deterministic Cluster-Level Abstention Layer (v2.2 Frozen)",
                accent=PAL["grn_main"], fs=10.3)
    ax.text(13.58, 5.29, "Deterministic Control Flow  •  Zero Hand-Curated Marker Lists  •  Pre-LLM Short-Circuit",
            ha="right", va="center", fontsize=7.9, fontweight="bold", color=PAL["grn_dark"], zorder=4)

    # --- Column 1: Stage 0 (Automated Knowledge Mining) ---
    header_box(ax, 0.40, 1.96, 2.94, 3.12, hdr_h=0.33,
               fc="#FFFFFF", ec=PAL["grn_edge"], hdr_fc=PAL["grn_dark"],
               hdr_text="STAGE 0: Automated Knowledge Mining", hdr_fs=8.1, lw=1.1, r=0.07, zorder=2)

    rbox(ax, 0.54, 3.92, 2.66, 0.72, fc=PAL["slt_bg"], ec=PAL["slt_edge"], lw=0.85, r=0.06, zorder=3)
    ax.text(1.87, 4.45, "CellMarker 2.0 + PanglaoDB", ha="center", va="center", fontsize=8.2, fontweight="bold", color=PAL["ink"], zorder=4)
    ax.text(1.87, 4.14, "Unified SQLite Knowledge Base\n(Zero hand-curated marker-gene lists)", ha="center", va="center", fontsize=7.1, color=PAL["ink_mid"], linespacing=1.22, zorder=4)

    arrow(ax, 1.87, 3.91, 1.87, 3.70, color=PAL["grn_main"], lw=1.4)

    rbox(ax, 0.54, 2.94, 2.66, 0.74, fc=PAL["grn_bg"], ec="#86EFAC", lw=0.9, r=0.06, zorder=3)
    ax.text(1.87, 3.51, "Automated Exclusivity Filter", ha="center", va="center", fontsize=8.0, fontweight="bold", color=PAL["grn_dark"], zorder=4)
    ax.text(1.87, 3.20, "u_glob ≤ 0.10  •  ≥ 3× cross-lineage\nexclusivity  •  Top K = 10 / compartment", ha="center", va="center", fontsize=7.1, color=PAL["ink"], linespacing=1.25, zorder=4)

    arrow(ax, 1.87, 2.93, 1.87, 2.72, color=PAL["grn_main"], lw=1.4)

    rbox(ax, 0.54, 2.08, 2.66, 0.62, fc=PAL["grn_chip"], ec=PAL["grn_edge"], lw=1.0, r=0.06, zorder=3)
    ax.text(1.87, 2.52, "Tissue-Adaptive Exclusive Panels", ha="center", va="center", fontsize=7.9, fontweight="bold", color=PAL["grn_dark"], zorder=4)
    ax.text(1.87, 2.25, "Blood  •  Pancreas  •  Held-Out Liver", ha="center", va="center", fontsize=7.4, fontweight="bold", color=PAL["grn_main"], zorder=4)

    arrow(ax, 3.35, 3.52, 3.68, 3.52, color=PAL["grn_main"], lw=1.9, ms=13)

    # --- Column 2: Stage 1 (Deterministic Symbolic Gate) ---
    header_box(ax, 3.70, 1.96, 3.04, 3.12, hdr_h=0.33,
               fc="#FFFFFF", ec=PAL["grn_edge"], hdr_fc=PAL["grn_main"],
               hdr_text="STAGE 1: Deterministic Symbolic Gate", hdr_fs=8.1, lw=1.2, r=0.07, zorder=2)

    rbox(ax, 3.84, 4.00, 2.76, 0.66, fc=PAL["grn_bg"], ec="#86EFAC", lw=0.9, r=0.06, zorder=3)
    ax.text(5.22, 4.49, "screen_lineage_panel", ha="center", va="center", fontsize=8.3, fontweight="bold", color=PAL["grn_dark"], zorder=4)
    ax.text(5.22, 4.21, "Tests cluster expression against all\nexclusive compartments (diff_pct ≥ 0.25)", ha="center", va="center", fontsize=7.0, color=PAL["ink_mid"], linespacing=1.22, zorder=4)

    arrow(ax, 5.22, 3.99, 5.22, 3.81, color=PAL["grn_main"], lw=1.35)

    rbox(ax, 3.84, 3.14, 2.76, 0.66, fc=PAL["blu_bg"], ec="#93C5FD", lw=0.9, r=0.06, zorder=3)
    ax.text(5.22, 3.63, "NOT_IN_DATASET_GENOME Tag", ha="center", va="center", fontsize=8.0, fontweight="bold", color=PAL["blu_dark"], zorder=4)
    ax.text(5.22, 3.35, "Separates reference-genome absence\n(hg19/GRCh38) from biological non-expression", ha="center", va="center", fontsize=6.9, color=PAL["ink_mid"], linespacing=1.22, zorder=4)

    arrow(ax, 5.22, 3.13, 5.22, 2.93, color=PAL["grn_main"], lw=1.35)

    rbox(ax, 3.84, 2.08, 2.76, 0.84, fc="#F0FDF4", ec=PAL["grn_dark"], lw=1.35, r=0.07, zorder=3)
    ax.text(5.22, 2.72, "Active Exclusive Compartments", ha="center", va="center", fontsize=8.1, fontweight="bold", color=PAL["grn_dark"], zorder=4)
    ax.text(5.22, 2.45, "Deterministic Hard Routing", ha="center", va="center", fontsize=7.6, fontweight="bold", color=PAL["grn_main"], zorder=4)
    ax.text(5.22, 2.22, "(Programmatic gate; LLM bypassed on alerts)", ha="center", va="center", fontsize=6.8, style="italic", color=PAL["ink_mid"], zorder=4)

    # --- 3-Way Zero-Crossing Orthogonal Branching Arrows (x = 6.74 -> 7.40) ---
    elbow_arrow(ax, [(6.74, 2.74), (6.92, 2.74), (6.92, 4.53), (7.40, 4.53)], color=PAL["red_main"], lw=1.7)
    rbox(ax, 6.89, 4.405, 0.38, 0.25, fc=PAL["red_chip"], ec=PAL["red_edge"], lw=0.9, r=0.05, zorder=6)
    ax.text(7.08, 4.53, "≥ 2", ha="center", va="center", fontsize=7.9, fontweight="bold", color=PAL["red_dark"], zorder=7)

    elbow_arrow(ax, [(6.74, 2.55), (7.08, 2.55), (7.08, 3.45), (7.40, 3.45)], color=PAL["amb_main"], lw=1.7)
    rbox(ax, 6.89, 3.325, 0.38, 0.25, fc=PAL["amb_chip"], ec=PAL["amb_edge"], lw=0.9, r=0.05, zorder=6)
    ax.text(7.08, 3.45, "= 0", ha="center", va="center", fontsize=7.9, fontweight="bold", color=PAL["amb_dark"], zorder=7)

    arrow(ax, 6.74, 2.36, 7.40, 2.36, color=PAL["blu_main"], lw=1.9)
    rbox(ax, 6.89, 2.235, 0.38, 0.25, fc=PAL["blu_chip"], ec=PAL["blu_edge"], lw=0.9, r=0.05, zorder=6)
    ax.text(7.08, 2.36, "= 1", ha="center", va="center", fontsize=7.9, fontweight="bold", color=PAL["blu_dark"], zorder=7)

    # --- Column 3 Top Lane (y = 3.98 .. 5.08): Doublet Conflict + Exploratory Tool #5 ---
    rbox(ax, 7.42, 3.98, 2.46, 1.10, fc=PAL["red_bg"], ec=PAL["red_edge"], lw=1.15, r=0.07, zorder=2)
    ax.text(8.65, 4.90, "doublet_conflict_alert", ha="center", va="center", fontsize=8.1, fontweight="bold", color=PAL["red_dark"], zorder=3)
    ax.text(8.65, 4.65, "Programmatic Safe Abstention", ha="center", va="center", fontsize=7.5, fontweight="bold", color=PAL["ink"], zorder=3)
    pill(ax, 7.59, 4.30, 2.12, 0.24, "AMBIGUOUS_DOUBLET", fc=PAL["red_chip"], ec=PAL["red_edge"], tc=PAL["red_dark"], fs=7.4, zorder=4)
    ax.text(8.65, 4.13, "Short-circuited before LLM (0/22)", ha="center", va="center", fontsize=6.9, style="italic", color=PAL["red_main"], zorder=3)

    arrow(ax, 9.89, 4.53, 10.15, 4.53, color=PAL["pur_main"], lw=1.6, ls="--")

    rbox(ax, 10.17, 3.98, 3.43, 1.10, fc=PAL["pur_bg"], ec=PAL["pur_edge"], lw=1.1, ls="--", r=0.07, zorder=2)
    ax.text(11.885, 4.91, "Exploratory Tool #5 (Manual Review Triage)", ha="center", va="center", fontsize=8.0, fontweight="bold", color=PAL["pur_dark"], zorder=3)
    ax.text(10.29, 4.63, "• amb_cond_max ≥ 0.40:", ha="left", va="center", fontsize=7.0, fontweight="bold", color=PAL["ink"], zorder=3)
    ax.text(11.76, 4.63, "FLAG_PHYSICAL_DOUBLET", ha="left", va="center", fontsize=6.9, fontweight="bold", color=PAL["red_dark"], zorder=3)
    ax.text(10.29, 4.39, "• amb_cond_max < 0.40:", ha="left", va="center", fontsize=7.0, fontweight="bold", color=PAL["ink"], zorder=3)
    ax.text(11.76, 4.39, "FLAG_UNDERCLUSTER_MIXTURE", ha="left", va="center", fontsize=6.75, fontweight="bold", color=PAL["blu_dark"], zorder=3)
    ax.text(11.885, 4.14, "Advisory triage indicator only — not for automated cluster deletion", ha="center", va="center", fontsize=6.8, style="italic", color=PAL["pur_main"], zorder=3)

    # --- Column 3 Middle Lane (y = 3.06 .. 3.84): No Lineage Alert ---
    rbox(ax, 7.42, 3.06, 6.18, 0.78, fc=PAL["amb_bg"], ec=PAL["amb_edge"], lw=1.1, r=0.07, zorder=2)
    ax.text(7.58, 3.60, "no_specific_lineage_alert  →  Programmatic Safe Abstention", ha="left", va="center", fontsize=7.95, fontweight="bold", color=PAL["amb_dark"], zorder=3)
    pill(ax, 11.42, 3.47, 2.02, 0.25, "UNKNOWN_OR_ARTIFACT", fc=PAL["amb_chip"], ec=PAL["amb_edge"], tc=PAL["amb_dark"], fs=7.3, zorder=4)
    ax.text(7.58, 3.27, "Deterministically intercepts low-complexity, MT-high, and lineage-absent / HTO-neg high-UMI clusters before LLM call",
            ha="left", va="center", fontsize=7.0, color=PAL["ink_mid"], zorder=3)

    # --- Column 3 Bottom Lane (y = 1.96 .. 2.94): Stage 2 Sandboxed LLM + Predicted Output ---
    header_box(ax, 7.42, 1.96, 4.28, 0.98, hdr_h=0.29,
               fc=PAL["blu_bg"], ec=PAL["blu_edge"], hdr_fc=PAL["blu_main"],
               hdr_text="STAGE 2: Sandboxed Active Differential Diagnosis", hdr_fs=8.0, lw=1.15, r=0.07, zorder=2)
    ax.text(9.56, 2.49, "Pi Agent (--no-builtin-tools) querying 4 read-only SQLite tools:",
            ha="center", va="center", fontsize=7.25, fontweight="bold", color=PAL["blu_dark"], zorder=3)

    pill(ax, 7.54, 2.08, 0.84, 0.25, "search_db", fc="#FFFFFF", ec=PAL["blu_edge"], tc=PAL["blu_dark"], fs=7.0, zorder=4)
    pill(ax, 8.44, 2.08, 0.88, 0.25, "query_expr", fc="#FFFFFF", ec=PAL["blu_edge"], tc=PAL["blu_dark"], fs=7.0, zorder=4)
    pill(ax, 9.38, 2.08, 0.82, 0.25, "top_genes", fc="#FFFFFF", ec=PAL["blu_edge"], tc=PAL["blu_dark"], fs=7.0, zorder=4)
    pill(ax, 10.26, 2.08, 1.32, 0.25, "screen_lineage_panel", fc="#FFFFFF", ec=PAL["blu_edge"], tc=PAL["blu_dark"], fs=6.85, zorder=4)

    arrow(ax, 11.71, 2.45, 11.98, 2.45, color=PAL["grn_main"], lw=1.8, ms=13)

    # Final Output Pill (Revised: Predicted Subtype Label)
    rbox(ax, 12.00, 1.96, 1.60, 0.98, fc=PAL["grn_main"], ec=PAL["grn_dark"], lw=1.2, r=0.08, zorder=3)
    ax.text(12.80, 2.63, "Predicted", ha="center", va="center", fontsize=9.0, fontweight="bold", color="#FFFFFF", zorder=4)
    ax.text(12.80, 2.41, "Subtype Label", ha="center", va="center", fontsize=9.0, fontweight="bold", color="#FFFFFF", zorder=4)
    ax.text(12.80, 2.15, "Clean & Dropout\nClusters", ha="center", va="center", fontsize=6.9, color="#D1FAE5", linespacing=1.15, zorder=4)

    # --------------------------------------------------------------------------
    # PANEL C (Bottom Strip): Complementary Workflow Integration (y = 0.20 .. 1.64)
    # --------------------------------------------------------------------------
    rbox(ax, 0.25, 0.20, 13.50, 1.44, fc=PAL["panel_bg"], ec=PAL["panel_edge"], lw=1.0, r=0.10, zorder=1)
    panel_badge(ax, 0.40, 1.44, "C",
                "Complementary Workflow Integration with Upstream Droplet QC",
                accent=PAL["slt_dark"], fs=10.1)

    rbox(ax, 0.40, 0.32, 2.86, 0.94, fc="#FFFFFF", ec=PAL["slt_edge"], lw=1.0, r=0.07, zorder=2)
    ax.text(1.83, 1.07, "1. Upstream Droplet QC", ha="center", va="center", fontsize=8.4, fontweight="bold", color=PAL["slt_dark"], zorder=3)
    ax.text(1.83, 0.81, "scDblFinder  /  scds  /  SoupX", ha="center", va="center", fontsize=7.6, fontweight="bold", color=PAL["blu_main"], zorder=3)
    ax.text(1.83, 0.52, "Cell-level doublet scoring &\nambient RNA decontamination", ha="center", va="center", fontsize=7.1, color=PAL["ink_mid"], linespacing=1.2, zorder=3)

    arrow(ax, 3.27, 0.79, 3.53, 0.79, color=PAL["slt_main"], lw=1.6)

    rbox(ax, 3.55, 0.32, 1.58, 0.94, fc="#FFFFFF", ec=PAL["slt_edge"], lw=1.0, r=0.07, zorder=2)
    ax.text(4.34, 1.05, "2. Clustering", ha="center", va="center", fontsize=8.4, fontweight="bold", color=PAL["slt_dark"], zorder=3)
    ax.text(4.34, 0.66, "Unsupervised\ngraph clustering\n(e.g., Seurat / Leiden)", ha="center", va="center", fontsize=7.1, color=PAL["ink_mid"], linespacing=1.22, zorder=3)

    arrow(ax, 5.14, 0.79, 5.40, 0.79, color=PAL["grn_main"], lw=1.7)

    rbox(ax, 5.42, 0.32, 5.66, 0.94, fc=PAL["grn_bg"], ec=PAL["grn_edge"], lw=1.35, r=0.07, zorder=2)
    ax.text(8.25, 1.09, "3. Deterministic Cluster-Level Abstention Layer (v2.2 Frozen)", ha="center", va="center", fontsize=8.5, fontweight="bold", color=PAL["grn_dark"], zorder=3)
    ax.text(5.58, 0.81, "• Screens cluster-level lineage conflicts, lineage-absent / HTO-neg high-UMI & mixed clusters",
            ha="left", va="center", fontsize=7.15, color=PAL["ink"], zorder=3)
    ax.text(5.58, 0.55, "• Short-circuits alerts before LLM call (0/22 overrides) while cutting latency 33–39% & tokens 37–44%",
            ha="left", va="center", fontsize=7.15, fontweight="bold", color=PAL["grn_main"], zorder=3)

    arrow(ax, 11.09, 0.79, 11.35, 0.79, color=PAL["pur_main"], lw=1.6)

    rbox(ax, 11.37, 0.32, 2.23, 0.94, fc=PAL["pur_bg"], ec=PAL["pur_edge"], lw=1.0, r=0.07, zorder=2)
    ax.text(12.485, 1.07, "4. Review & Biology", ha="center", va="center", fontsize=8.4, fontweight="bold", color=PAL["pur_dark"], zorder=3)
    ax.text(12.485, 0.66, "Human manual review via\nTool #5 on flagged clusters &\ndownstream biological analysis", ha="center", va="center", fontsize=7.0, color=PAL["ink_mid"], linespacing=1.22, zorder=3)

    out_path = os.path.join(OUT_DIR, "Fig1_architecture_workflow.png")
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    return out_path


# ==============================================================================
# GRAPHICAL ABSTRACT: Elsevier CMPB (exact 2656 x 1062 px at 300 dpi, 2.5:1)
# ==============================================================================
def build_graphical_abstract():
    px_w, px_h, dpi = 2656, 1062, 300
    fig = plt.figure(figsize=(px_w / dpi, px_h / dpi), dpi=dpi)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 10.0)
    ax.set_ylim(0, 4.0)
    ax.axis("off")

    # Clean top title ribbon (matched to revised CMPB title)
    ax.add_patch(Rectangle((0, 3.60), 10.0, 0.40, facecolor="#0F172A", edgecolor="none", zorder=1))
    ax.text(
        5.0, 3.80,
        "Deterministic Cluster-Level Abstention Layer (v2.2 Frozen) for LLM-Based scRNA-seq Annotation",
        ha="center", va="center", fontsize=9.8, fontweight="bold", color="#FFFFFF", zorder=2
    )

    col_y, col_h, hdr_h = 0.14, 3.34, 0.38

    # ==========================================================================
    # COLUMN 1: PROBLEM (x = 0.16 .. 3.04, w = 2.88)
    # ==========================================================================
    header_box(ax, 0.16, col_y, 2.88, col_h, hdr_h=hdr_h,
               fc=PAL["red_bg"], ec="#FCA5A5", hdr_fc=PAL["red_main"],
               hdr_text="1. PROBLEM: LLM FAILURE MODES", hdr_fs=8.5, lw=1.2, r=0.08, zorder=2)

    # Problem Card 1: Passive LLMs
    rbox(ax, 0.28, 1.72, 2.64, 1.24, fc="#FFFFFF", ec="#FECACA", lw=0.95, r=0.07, zorder=3)
    ax.text(0.40, 2.77, "Passive LLMs & Static Consensus", ha="left", va="center", fontsize=8.0, fontweight="bold", color=PAL["ink"], zorder=4)
    ax.text(0.40, 2.43, "82–91%", ha="left", va="center", fontsize=14.0, fontweight="bold", color=PAL["red_dark"], zorder=4)
    ax.text(1.48, 2.44, "Doublet\nHallucinations", ha="left", va="center", fontsize=7.6, fontweight="bold", color=PAL["red_main"], linespacing=1.15, zorder=4)
    rbox(ax, 0.40, 2.07, 2.40, 0.15, fc="#FEE2E2", ec="none", r=0.04, zorder=4)
    rbox(ax, 0.40, 2.07, 2.40 * 0.865, 0.15, fc=PAL["red_main"], ec="none", r=0.04, zorder=5)
    ax.text(0.40, 1.88, "Abstention permitted, rarely triggered on Top-20", ha="left", va="center", fontsize=6.55, color=PAL["ink_muted"], zorder=4)

    # Problem Card 2: Advisory Agents
    rbox(ax, 0.28, 0.28, 2.64, 1.32, fc="#FFFFFF", ec="#FDE68A", lw=0.95, r=0.07, zorder=3)
    ax.text(0.40, 1.42, "Advisory Agents (Arm 3 Soft Alerts)", ha="left", va="center", fontsize=8.0, fontweight="bold", color=PAL["ink"], zorder=4)
    ax.text(0.40, 1.15, "Tool-Alert Override Bias", ha="left", va="center", fontsize=7.7, fontweight="bold", color=PAL["amb_dark"], zorder=4)

    ax.text(0.40, 0.91, "Fast", ha="left", va="center", fontsize=7.0, fontweight="bold", color=PAL["ink_mid"], zorder=4)
    rbox(ax, 0.93, 0.84, 1.15, 0.14, fc="#FEF3C7", ec="none", r=0.04, zorder=4)
    rbox(ax, 0.93, 0.84, 1.15 * 0.636, 0.14, fc=PAL["amb_main"], ec="none", r=0.04, zorder=5)
    ax.text(2.14, 0.91, "up to 64%", ha="left", va="center", fontsize=7.1, fontweight="bold", color=PAL["red_dark"], zorder=4)

    ax.text(0.40, 0.65, "Flagship", ha="left", va="center", fontsize=7.0, fontweight="bold", color=PAL["ink_mid"], zorder=4)
    rbox(ax, 0.93, 0.58, 1.15, 0.14, fc="#FEF3C7", ec="none", r=0.04, zorder=4)
    rbox(ax, 0.93, 0.58, 1.15 * 0.227, 0.14, fc=PAL["amb_edge"], ec="none", r=0.04, zorder=5)
    ax.text(2.14, 0.65, "23% (Opus)", ha="left", va="center", fontsize=7.05, fontweight="bold", color=PAL["amb_dark"], zorder=4)

    ax.text(0.40, 0.41, "Overrides on 5–14 / 22 simulated doublets", ha="left", va="center", fontsize=6.65, color=PAL["ink_muted"], zorder=4)

    chev1 = Polygon([(3.11, 1.98), (3.24, 1.98), (3.35, 1.81), (3.24, 1.64), (3.11, 1.64), (3.22, 1.81)],
                    closed=True, facecolor=PAL["grn_main"], edgecolor="none", zorder=5)
    ax.add_patch(chev1)

    # ==========================================================================
    # COLUMN 2: DETERMINISTIC ABSTENTION LAYER (x = 3.42 .. 6.58, w = 3.16)
    # ==========================================================================
    header_box(ax, 3.42, col_y, 3.16, col_h, hdr_h=hdr_h,
               fc=PAL["grn_bg"], ec=PAL["grn_edge"], hdr_fc=PAL["grn_main"],
               hdr_text="2. DETERMINISTIC ABSTENTION LAYER", hdr_fs=8.2, lw=1.3, r=0.08, zorder=2)

    rbox(ax, 3.55, 2.30, 2.90, 0.68, fc="#FFFFFF", ec="#86EFAC", lw=1.0, r=0.07, zorder=3)
    pill(ax, 3.63, 2.71, 0.68, 0.20, "STAGE 0", fc=PAL["grn_dark"], ec="none", tc="#FFFFFF", fs=6.4, zorder=4)
    ax.text(4.38, 2.81, "Automated DB Exclusivity Mining", ha="left", va="center", fontsize=7.6, fontweight="bold", color=PAL["grn_dark"], zorder=4)
    ax.text(5.00, 2.49, "CellMarker 2.0 + PanglaoDB (≥3× excl., K=10)\nZero hand-curated marker lists", ha="center", va="center", fontsize=6.75, color=PAL["ink_mid"], linespacing=1.22, zorder=4)

    arrow(ax, 5.00, 2.29, 5.00, 2.13, color=PAL["grn_main"], lw=1.6, ms=11)

    rbox(ax, 3.55, 1.18, 2.90, 0.93, fc="#FFFFFF", ec=PAL["grn_edge"], lw=1.2, r=0.07, zorder=3)
    pill(ax, 3.63, 1.84, 0.68, 0.20, "STAGE 1", fc=PAL["grn_main"], ec="none", tc="#FFFFFF", fs=6.4, zorder=4)
    ax.text(4.38, 1.94, "Deterministic Gate + Tool #5", ha="left", va="center", fontsize=7.6, fontweight="bold", color=PAL["grn_dark"], zorder=4)
    rbox(ax, 3.64, 1.50, 2.72, 0.26, fc=PAL["red_bg"], ec="#FCA5A5", lw=0.75, r=0.05, zorder=4)
    ax.text(5.00, 1.63, "≥2 lineages → Safe Abstain + Tool #5 Review", ha="center", va="center", fontsize=6.7, fontweight="bold", color=PAL["red_dark"], zorder=5)
    rbox(ax, 3.64, 1.24, 2.72, 0.22, fc=PAL["amb_bg"], ec="#FCD34D", lw=0.75, r=0.05, zorder=4)
    ax.text(5.00, 1.35, "0 lineages → Safe Abstain (Artifact / Non-Target)", ha="center", va="center", fontsize=6.55, fontweight="bold", color=PAL["amb_dark"], zorder=5)

    arrow(ax, 5.00, 1.17, 5.00, 0.99, color=PAL["blu_main"], lw=1.6, ms=11)
    rbox(ax, 5.10, 1.01, 0.92, 0.16, fc=PAL["blu_chip"], ec="none", r=0.04, zorder=5)
    ax.text(5.56, 1.09, "1 lineage pass", ha="center", va="center", fontsize=6.2, fontweight="bold", color=PAL["blu_dark"], zorder=6)

    rbox(ax, 3.55, 0.28, 2.90, 0.69, fc=PAL["blu_bg"], ec=PAL["blu_edge"], lw=1.1, r=0.07, zorder=3)
    pill(ax, 3.63, 0.70, 0.68, 0.20, "STAGE 2", fc=PAL["blu_main"], ec="none", tc="#FFFFFF", fs=6.4, zorder=4)
    ax.text(4.38, 0.80, "Sandboxed LLM Diagnosis", ha="left", va="center", fontsize=7.6, fontweight="bold", color=PAL["blu_dark"], zorder=4)
    ax.text(5.00, 0.47, "4 Read-Only SQLite Tools (Pi Agent)\n→ Predicted Subtype Annotation", ha="center", va="center", fontsize=6.8, color=PAL["ink"], linespacing=1.22, zorder=4)

    chev2 = Polygon([(6.65, 1.98), (6.78, 1.98), (6.89, 1.81), (6.78, 1.64), (6.65, 1.64), (6.76, 1.81)],
                    closed=True, facecolor=PAL["blu_main"], edgecolor="none", zorder=5)
    ax.add_patch(chev2)

    # ==========================================================================
    # COLUMN 3: EMPIRICAL IMPACT (x = 6.96 .. 9.84, w = 2.88)
    # ==========================================================================
    header_box(ax, 6.96, col_y, 2.88, col_h, hdr_h=hdr_h,
               fc=PAL["blu_bg"], ec="#93C5FD", hdr_fc=PAL["blu_main"],
               hdr_text="3. EMPIRICAL EVALUATION", hdr_fs=8.5, lw=1.2, r=0.08, zorder=2)

    tiles = [
        (2.38, PAL["grn_main"], PAL["grn_dark"], "0 / 22 Pre-LLM Bypass",
         "Short-circuited alerts enforce zero\noverride across all 6 LLM endpoints"),
        (1.68, PAL["blu_main"], PAL["blu_dark"], "2 / 6 Endpoints FDR-Sig.",
         "Fixed Arm 3 mean: 0.945 vs 0.950\nscDblFinder(0.50) (all q = 1.000)"),
        (0.98, "#0F766E", "#115E59", "33–44% Lower Compute",
         "33–39% faster latency & 37–44%\nfewer tokens vs Advisory Arm 3"),
        (0.28, PAL["pur_main"], PAL["pur_dark"], "28,814 Wet-Lab PBMCs",
         "3/3 ≥50% dbl; 13/30 (4,463 profiles)\nvs 5/30 (599) for scDblFinder(0.30)"),
    ]

    for ty, accent, title_col, kpi, sub in tiles:
        rbox(ax, 7.08, ty, 2.64, 0.60, fc="#FFFFFF", ec="#CBD5E1", lw=0.85, r=0.06, zorder=3)
        rbox(ax, 7.08, ty, 0.09, 0.60, fc=accent, ec="none", r=0.03, zorder=4)
        ax.text(7.26, ty + 0.43, kpi, ha="left", va="center", fontsize=8.4, fontweight="bold", color=title_col, zorder=4)
        ax.text(7.26, ty + 0.17, sub, ha="left", va="center", fontsize=6.45, color=PAL["ink_mid"], linespacing=1.18, zorder=4)

    out_path = os.path.join(OUT_DIR, "Graphical_Abstract_CMPB.png")
    fig.savefig(out_path, dpi=dpi)
    plt.close(fig)
    return out_path


if __name__ == "__main__":
    p1 = build_fig1()
    p2 = build_graphical_abstract()
    for p in (p1, p2):
        with Image.open(p) as im:
            print(f"Saved: {p} | size={im.size} | dpi={im.info.get('dpi')}")
