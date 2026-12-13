#!/usr/bin/env python3
"""Render Main Figure 1 (multi-cohort study design & zero-masked architecture) and Main Figure 2 (primary osteosarcoma A15-B5 installation & anti-circularity controls)."""
from __future__ import annotations

import json
from pathlib import Path
import sys

from matplotlib.patches import Circle, Ellipse, FancyBboxPatch, PathPatch, Polygon, Rectangle
from matplotlib.path import Path as MplPath
from matplotlib.transforms import blended_transform_factory
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import squareform
from scipy.stats import linregress

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from figures.style_bone_figures import (
    ASSET_DIR,
    BONE_ROOT,
    COHORT_NAMES,
    COLORS,
    DARK_COLORS,
    DATA_DIR,
    DIV_CMAP,
    MM_TO_IN,
    MY_PALETTE,
    PATIENT_ORDER,
    SOURCES,
    STATE_COLORS,
    WIDTH_MM,
    X_PLUMB_L,
    add_frameless_colorbar,
    add_panel_letter,
    add_top_cohort_brackets,
    configure_rc,
    draw_block_diagonal_boxes,
    draw_ref_line,
    draw_sig_bracket,
    export_and_audit,
    make_ax,
    plot_dendrogram_clean,
    short_patient,
    smooth_kde_curve,
    tint,
)


def repel_1d(targets: np.ndarray, min_gap: float, lo: float, hi: float) -> np.ndarray:
    y = np.asarray(targets, dtype=float).copy()
    for _ in range(90):
        for i in range(1, len(y)):
            if y[i] - y[i - 1] < min_gap:
                mid = 0.5 * (y[i] + y[i - 1])
                y[i - 1] = mid - 0.5 * min_gap
                y[i] = mid + 0.5 * min_gap
        y[0] = max(lo, y[0])
        y[-1] = min(hi, y[-1])
    return y


def find_contiguous_module_blocks(labels: list[str], min_len: int = 3) -> list[tuple[float, float, float, float]]:
    blocks = []
    start = 0
    for i in range(1, len(labels) + 1):
        if i == len(labels) or labels[i] != labels[start]:
            run_len = i - start
            if run_len >= min_len:
                blocks.append((start - 0.5, start - 0.5, float(run_len), float(run_len)))
            start = i
    return blocks


def build_fig1() -> dict:
    configure_rc()
    Y_TRIM = 12.0
    W_MM = WIDTH_MM  # 183.0 mm
    H_MM = 164.0 - Y_TRIM  # 152.0 mm

    def inset_axes_mm(fig, x_mm: float, y_mm: float, w_mm: float, h_mm: float):
        return fig.add_axes([x_mm / W_MM, (y_mm - Y_TRIM) / H_MM, w_mm / W_MM, h_mm / H_MM])

    def add_round_box(ax, x, y, w, h, fc="#FFFFFF", ec="#BCC6D0", lw=0.65, r=1.4, ls="-", zorder=2):
        patch = FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}",
                               facecolor=fc, edgecolor=ec, linewidth=lw, linestyle=ls, zorder=zorder)
        ax.add_patch(patch)
        return patch

    def add_arrow(ax, x0, y0, x1, y1, color="#333333", lw=0.75, head_len=1.45, head_w=1.15, zorder=4):
        dx, dy = float(x1 - x0), float(y1 - y0)
        dist = float(np.hypot(dx, dy))
        ux, uy = dx / dist, dy / dist
        px, py = -uy, ux
        bx, by = x1 - ux * head_len, y1 - uy * head_len
        ax.plot([x0, bx], [y0, by], color=color, lw=lw, solid_capstyle="butt", zorder=zorder)
        ax.add_patch(Polygon([(x1, y1), (bx + px * head_w / 2.0, by + py * head_w / 2.0), (bx - px * head_w / 2.0, by - py * head_w / 2.0)],
                             closed=True, facecolor=color, edgecolor="none", zorder=zorder + 1))

    def draw_bone_icon(ax, x_left=4.2, y_bottom=136.4, target_h=17.2):
        scale = target_h / (252.0 - 72.0)
        def tf(px, py):
            return (x_left + (px - 67.0) * scale, y_bottom + (252.0 - py) * scale)
        femur_verts = [
            tf(79, 97), tf(67, 85), tf(79, 74), tf(87, 84), tf(95, 72), tf(112, 82), tf(102, 99),
            tf(100, 156), tf(112, 168), tf(109, 182), tf(99, 186), tf(90, 192), tf(81, 185),
            tf(71, 178), tf(67, 166), tf(80, 156), tf(79, 97),
        ]
        femur_codes = [
            MplPath.MOVETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4,
            MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4, MplPath.LINETO,
            MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE3, MplPath.CURVE3,
            MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4, MplPath.CLOSEPOLY,
        ]
        tibia_verts = [
            tf(79, 191), tf(67, 198), tf(73, 213), tf(77, 224), tf(84, 244),
            tf(90, 252), tf(95, 241), tf(101, 216), tf(109, 199), tf(103, 191), tf(93, 190),
            tf(86, 187), tf(79, 191), tf(79, 191),
        ]
        tibia_codes = [
            MplPath.MOVETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4, MplPath.LINETO,
            MplPath.CURVE3, MplPath.CURVE3, MplPath.LINETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4,
            MplPath.CURVE3, MplPath.CURVE3, MplPath.CLOSEPOLY,
        ]
        gx, gy = tf(90, 182)
        ax.add_patch(Ellipse((gx, gy), width=3.8, height=3.8, facecolor="#F5C6B8", edgecolor="none", alpha=0.35, zorder=2))
        ax.add_patch(PathPatch(MplPath(femur_verts, femur_codes), facecolor="#FFF2E3", edgecolor="#D68E53", lw=0.8, joinstyle="round", zorder=3))
        ax.add_patch(PathPatch(MplPath(tibia_verts, tibia_codes), facecolor="#FFF6EB", edgecolor="#D68E53", lw=0.8, joinstyle="round", zorder=3))
        tx, ty = tf(90, 174)
        ax.add_patch(Ellipse((tx, ty), width=2.4, height=2.2, facecolor="#C9424A", edgecolor="none", alpha=0.32, zorder=4))

    def draw_cell_icon(ax, cx, cy, r_mm=1.55, color="#6A95A0", zorder=4):
        for ang in np.linspace(0, 2 * np.pi, 8, endpoint=False):
            ax.add_patch(Ellipse((cx + r_mm * 0.72 * np.cos(ang), cy + r_mm * 0.72 * np.sin(ang)),
                                 width=r_mm * 0.95, height=r_mm * 0.72, angle=np.degrees(ang),
                                 facecolor=color, edgecolor=color, lw=0.2, alpha=0.28, zorder=zorder))
        ax.add_patch(Circle((cx, cy), radius=r_mm * 0.78, facecolor=color, edgecolor="none", alpha=0.72, zorder=zorder + 1))
        ax.add_patch(Circle((cx - r_mm * 0.08, cy + r_mm * 0.06), radius=r_mm * 0.36, facecolor="#FFFFFF", edgecolor="none", alpha=0.75, zorder=zorder + 2))
        ax.add_patch(Circle((cx - r_mm * 0.08, cy + r_mm * 0.06), radius=r_mm * 0.22, facecolor=color, edgecolor="none", alpha=0.88, zorder=zorder + 3))

    fig = plt.figure(figsize=(W_MM * MM_TO_IN, H_MM * MM_TO_IN), dpi=300)
    ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
    ax.set_xlim(0.0, W_MM); ax.set_ylim(Y_TRIM, 164.0)
    ax.axis("off")

    for y_div in [123.6, 83.2, 33.0]:
        ax.plot([2.0, 181.0], [y_div, y_div], color="#D2D9E0", lw=0.60, zorder=1)

    # PANEL a: Multi-modal primary osteosarcoma & cross-cancer bone-metastasis registry
    ax.text(2.0, 158.2, "a", fontsize=8.5, fontweight="bold", color="#000000", ha="left", va="baseline")
    ax.text(6.2, 158.2, "Multi-modal human bone osteosarcoma and cross-cancer bone-metastasis registry", fontsize=7.2, color="#000000", ha="left", va="baseline")

    draw_bone_icon(ax, x_left=3.8, y_bottom=136.4, target_h=17.0)
    ax.text(7.8, 133.2, "Mineralized", fontsize=5.5, color="#000000", ha="center", va="baseline")
    ax.text(7.8, 130.6, "bone niche", fontsize=5.5, color="#000000", ha="center", va="baseline")

    # Card 1: Primary OS scRNA (21 tumors: 14 naive + 7 post-chemo)
    add_round_box(ax, 16.0, 129.5, 42.5, 25.2, fc="#FFFFFF", ec="#B8C2CC", lw=0.68, r=1.4)
    ax.text(37.25, 151.3, "Primary bone OS scRNA", fontsize=6.4, color="#000000", ha="center", va="baseline")
    for name, grp_txt, col, ry in [
        ("Naive (3 cohorts)", "14 OS", COLORS["GSE162454"], 146.5),
        ("GSE152048 chemo", "7 OS", COLORS["GSE152048"], 142.2),
        ("Paired Mono–TAM", "9 pairs", COLORS["NCC"], 137.9),
    ]:
        ax.add_patch(Rectangle((17.8, ry - 0.6), 1.5, 2.9, facecolor=col, edgecolor="none", zorder=3))
        ax.text(20.2, ry, name, fontsize=5.7, color="#000000", ha="left", va="baseline")
        ax.text(56.7, ry, grp_txt, fontsize=5.6, color="#000000", ha="right", va="baseline")
    ax.plot([17.8, 56.7], [135.2, 135.2], color="#DFE4EA", lw=0.55, zorder=3)
    ax.text(37.25, 131.6, "21 OS · 184,910 TME cells", fontsize=5.7, color="#000000", ha="center", va="baseline")

    # Card 2: Spatial bone Visium
    add_round_box(ax, 60.2, 129.5, 34.5, 25.2, fc="#FFFFFF", ec="#B8C2CC", lw=0.68, r=1.4)
    ax.text(77.45, 151.3, "Spatial bone Visium", fontsize=6.4, color="#000000", ha="center", va="baseline")
    ax.add_patch(Rectangle((62.0, 145.9), 1.5, 2.9, facecolor="#C9424A", edgecolor="none", zorder=3))
    ax.text(64.4, 146.5, "GSE293065", fontsize=5.8, color="#000000", ha="left", va="baseline")
    ax.text(92.9, 146.5, "9 sections", fontsize=5.6, color="#000000", ha="right", va="baseline")
    ax.text(77.45, 141.6, "PT1–PT9 primary bone", fontsize=5.5, color="#000000", ha="center", va="baseline")
    ax.plot([62.0, 92.9], [138.2, 138.2], color="#DFE4EA", lw=0.55, zorder=3)
    ax.text(77.45, 134.8, "9,660 in-tissue spots", fontsize=5.6, color="#000000", ha="center", va="baseline")
    ax.text(77.45, 131.5, "CTSK+ resorption fronts", fontsize=5.4, color="#000000", ha="center", va="baseline")

    # Card 3: Clinical OS survival cohorts
    add_round_box(ax, 96.4, 129.5, 36.5, 25.2, fc="#FFFFFF", ec="#B8C2CC", lw=0.68, r=1.4)
    ax.text(114.65, 151.3, "Clinical survival", fontsize=6.4, color="#000000", ha="center", va="baseline")
    ax.add_patch(Circle((99.0, 147.4), radius=0.9, facecolor="#2B5C8F", edgecolor="none", zorder=3))
    ax.text(100.8, 146.5, "TARGET-OS", fontsize=5.7, color="#000000", ha="left", va="baseline")
    ax.text(131.0, 146.5, "n = 84", fontsize=5.6, color="#000000", ha="right", va="baseline")
    ax.add_patch(Circle((99.0, 142.9), radius=0.9, facecolor="#1F8A70", edgecolor="none", zorder=3))
    ax.text(100.8, 142.0, "GSE21257", fontsize=5.7, color="#000000", ha="left", va="baseline")
    ax.text(131.0, 142.0, "n = 53", fontsize=5.6, color="#000000", ha="right", va="baseline")
    ax.plot([98.4, 131.0], [138.2, 138.2], color="#DFE4EA", lw=0.55, zorder=3)
    ax.text(114.65, 134.8, "137 OS patients", fontsize=5.6, color="#000000", ha="center", va="baseline")
    ax.text(114.65, 131.5, "OS & M0 metastasis", fontsize=5.4, color="#000000", ha="center", va="baseline")

    # Card 4: Cross-cancer Adult Bone Metastases
    add_round_box(ax, 134.6, 129.5, 46.4, 25.2, fc="#FDF8F8", ec="#C82423", lw=0.72, r=1.4)
    ax.text(157.8, 151.3, "Adult bone metastases", fontsize=6.4, color="#000000", ha="center", va="baseline")
    ax.add_patch(Rectangle((136.4, 145.9), 1.5, 2.9, facecolor=MY_PALETTE["red"], edgecolor="none", zorder=3))
    ax.text(138.8, 146.5, "GSE266330", fontsize=5.7, color="#000000", ha="left", va="baseline")
    ax.text(179.2, 146.5, "14 Met + 5 BM", fontsize=5.5, color="#000000", ha="right", va="baseline")
    ax.add_patch(Rectangle((136.4, 141.4), 1.5, 2.9, facecolor=MY_PALETTE["purple"], edgecolor="none", zorder=3))
    ax.text(138.8, 142.0, "GSE202813", fontsize=5.7, color="#000000", ha="left", va="baseline")
    ax.text(179.2, 142.0, "6 RCC Met", fontsize=5.5, color="#000000", ha="right", va="baseline")
    ax.plot([136.4, 179.2], [138.2, 138.2], color="#E6D5D5", lw=0.55, zorder=3)
    ax.text(157.8, 134.8, "20 Breast/Lung/Renal Met", fontsize=5.6, color="#000000", ha="center", va="baseline")
    ax.text(157.8, 131.5, "3,742 TAMs · zero-shot test", fontsize=5.4, color="#000000", ha="center", va="baseline")

    bus_y = 126.3
    for bx in [37.25, 77.45, 114.65, 157.8]:
        ax.plot([bx, bx], [129.5, bus_y], color="#4A5568", lw=0.75, zorder=3)
    ax.plot([37.25, 157.8], [bus_y, bus_y], color="#4A5568", lw=0.75, zorder=3)
    add_arrow(ax, 92.0, bus_y, 92.0, 124.0, color="#4A5568", lw=0.75, head_len=1.35, head_w=1.10)

    # PANEL b: Dual-branch state mapping & 26-gene zero-masked 3,072D orthogonal probing
    ax.text(2.0, 118.4, "b", fontsize=8.5, fontweight="bold", color="#000000", ha="left", va="baseline")
    ax.text(6.2, 118.4, "Dual-branch macrophage state mapping and 26-gene zero-masked scFoundation orthogonal probing", fontsize=7.2, color="#000000", ha="left", va="baseline")

    ax.text(15.0, 112.8, "Bone-tumor", fontsize=6.1, color="#000000", ha="center", va="baseline")
    ax.text(15.0, 110.2, "macrophages", fontsize=6.1, color="#000000", ha="center", va="baseline")

    ax_u1 = inset_axes_mm(fig, 5.8, 88.6, 18.4, 19.0)
    rng_u = np.random.default_rng(42)
    for cx0, cy0, col in [(-1.2, 1.3, STATE_COLORS["C0"]), (0.9, 1.1, STATE_COLORS["C1"]), (1.3, -0.7, STATE_COLORS["C2"]), (-0.3, 0.0, STATE_COLORS["C3"]), (-1.1, -1.2, STATE_COLORS["C4"])]:
        pts = rng_u.normal(loc=(cx0, cy0), scale=0.72, size=(24, 2))
        ax_u1.scatter(pts[:, 0], pts[:, 1], s=3.2, color=col, edgecolors="none", alpha=0.82)
    ax_u1.set_xlim(-3.2, 3.2); ax_u1.set_ylim(-3.2, 3.2); ax_u1.set_xticks([]); ax_u1.set_yticks([])
    ax_u1.spines["top"].set_visible(False); ax_u1.spines["right"].set_visible(False)
    ax_u1.set_xlabel("UMAP1", fontsize=5.6, color="#000000", labelpad=1.6)
    ax_u1.set_ylabel("UMAP2", fontsize=5.6, color="#000000", labelpad=1.6)

    ax.plot([24.6, 27.2], [98.2, 98.2], color="#333333", lw=0.72)
    ax.plot([27.2, 27.2], [91.2, 106.4], color="#333333", lw=0.72)
    add_arrow(ax, 27.2, 106.4, 30.4, 106.4, color="#333333", lw=0.72)
    add_arrow(ax, 27.2, 91.2, 30.4, 91.2, color="#333333", lw=0.72)

    # Branch E
    add_round_box(ax, 30.6, 100.4, 72.5, 13.0, fc="#FFFFFF", ec=COLORS["GSE162454"], lw=0.72, r=1.4)
    ax.add_patch(Rectangle((30.6, 101.4), 1.2, 11.0, facecolor=COLORS["GSE162454"], edgecolor="none", zorder=3))
    ax.text(33.4, 110.2, "Expression branch (E) & classical baselines", fontsize=6.3, color=COLORS["GSE162454"], ha="left", va="baseline")
    mini_vals = np.array([[0.8, 0.2, -0.6, 0.4, -0.8], [-0.5, 0.7, 0.1, -0.7, 0.6], [0.3, -0.8, 0.9, 0.1, -0.3]])
    for r_i in range(3):
        for c_i in range(5):
            ax.add_patch(Rectangle((33.4 + c_i * 1.38, 106.4 - r_i * 1.82), 1.28, 1.70, facecolor=DIV_CMAP((mini_vals[r_i, c_i] + 1.0) / 2.0), edgecolor="#FFFFFF", lw=0.35, zorder=3))
    ax.text(42.0, 106.0, "Native-total logCP10k", fontsize=5.6, color="#000000", ha="left", va="baseline")
    ax.text(42.0, 102.9, "2,000 HVGs / SVD30", fontsize=5.6, color="#000000", ha="left", va="baseline")
    add_arrow(ax, 63.8, 104.8, 66.4, 104.8, color="#4A5568", lw=0.68, head_len=1.2, head_w=0.95)
    ax.text(72.0, 106.0, "PCA30", fontsize=5.6, color="#000000", ha="center", va="baseline")
    ax.text(72.0, 102.9, "+ scaling", fontsize=5.6, color="#000000", ha="center", va="baseline")
    add_arrow(ax, 77.6, 104.8, 80.2, 104.8, color="#4A5568", lw=0.68, head_len=1.2, head_w=0.95)
    ax.text(87.2, 106.0, "Multinomial", fontsize=5.6, color="#000000", ha="center", va="baseline")
    ax.text(87.2, 102.9, "logistic reg.", fontsize=5.6, color="#000000", ha="center", va="baseline")
    add_arrow(ax, 94.2, 104.8, 96.8, 104.8, color="#4A5568", lw=0.68, head_len=1.2, head_w=0.95)
    ax.text(99.8, 105.6, r"$p_{\mathrm{E}}$", fontsize=6.4, color=COLORS["GSE162454"], ha="center", va="baseline")
    ax.text(99.8, 102.6, "prob.", fontsize=5.2, color="#000000", ha="center", va="baseline")

    # Branch S
    add_round_box(ax, 30.6, 85.2, 72.5, 13.0, fc="#FFFFFF", ec="#C9424A", lw=0.72, r=1.4)
    ax.add_patch(Rectangle((30.6, 86.2), 1.2, 11.0, facecolor="#C9424A", edgecolor="none", zorder=3))
    ax.text(33.4, 95.0, "scFoundation branch (S): 20/26/86-gene zero-masked", fontsize=6.2, color="#C9424A", ha="left", va="baseline")
    for e_i, (ec_c, e_h) in enumerate(zip(["#6A95A0", "#8FB2BA", "#C4D3D6"], [5.1, 4.1, 5.1])):
        add_round_box(ax, 33.6 + e_i * 2.2, 89.6 - e_h / 2.0, 1.40, e_h, fc=ec_c, ec="#4A5568", lw=0.35, r=0.4, zorder=3)
    ax.text(42.0, 90.8, "Zero-mask A15+B5+MHCII6", fontsize=5.5, color="#000000", ha="left", va="baseline")
    ax.text(42.0, 87.7, "Frozen 3,072D t4 encoder", fontsize=5.5, color="#000000", ha="left", va="baseline")
    add_arrow(ax, 66.2, 89.7, 68.6, 89.7, color="#4A5568", lw=0.68, head_len=1.2, head_w=0.95)
    ax.text(73.8, 90.8, "LOPO Ridge", fontsize=5.6, color="#000000", ha="center", va="baseline")
    ax.text(73.8, 87.7, "& Δe KO", fontsize=5.6, color="#000000", ha="center", va="baseline")
    add_arrow(ax, 79.2, 89.7, 81.6, 89.7, color="#4A5568", lw=0.68, head_len=1.2, head_w=0.95)
    ax.text(87.8, 90.8, "State & axis", fontsize=5.6, color="#000000", ha="center", va="baseline")
    ax.text(87.8, 87.7, "decoders", fontsize=5.6, color="#000000", ha="center", va="baseline")
    add_arrow(ax, 94.2, 89.7, 96.8, 89.7, color="#4A5568", lw=0.68, head_len=1.2, head_w=0.95)
    ax.text(99.8, 90.4, r"$p_{\mathrm{S}}$", fontsize=6.4, color="#C9424A", ha="center", va="baseline")
    ax.text(99.8, 87.4, "prob.", fontsize=5.2, color="#000000", ha="center", va="baseline")

    ax.plot([103.3, 105.5], [106.4, 106.4], color="#333333", lw=0.72)
    ax.plot([103.3, 105.5], [91.2, 91.2], color="#333333", lw=0.72)
    ax.plot([105.5, 105.5], [91.2, 106.4], color="#333333", lw=0.72)
    add_arrow(ax, 105.5, 98.8, 108.3, 98.8, color="#333333", lw=0.72)

    add_round_box(ax, 108.5, 85.4, 34.5, 27.4, fc="#FFFFFF", ec="#B8C2CC", lw=0.68, r=1.4)
    ax.text(125.75, 109.4, "Probability fusion", fontsize=6.4, color=COLORS["GSE162454"], ha="center", va="baseline")
    ax.text(125.75, 104.2, r"$p_{\mathrm{fusion}} = \alpha p_{\mathrm{E}} + (1-\alpha)p_{\mathrm{S}}$", fontsize=6.0, color="#000000", ha="center", va="baseline")
    ax.plot([110.4, 141.1], [99.8, 99.8], color="#DFE4EA", lw=0.60, zorder=3)
    ax.text(110.5, 96.4, "3,072D latent geometry", fontsize=6.1, color="#000000", ha="left", va="baseline")
    ax.text(110.5, 92.8, "• Mask-20: 90.3° | Mask-26: 91.2°", fontsize=5.3, color="#000000", ha="left", va="baseline")
    ax.text(110.5, 89.6, "• Probe-free Δe KO: 94.0°", fontsize=5.3, color="#000000", ha="left", va="baseline")
    ax.text(110.5, 86.5, "• Beats PCA/SVD under dropout", fontsize=5.3, color="#000000", ha="left", va="baseline")

    add_arrow(ax, 143.3, 98.8, 146.4, 98.8, color="#333333", lw=0.75)
    ax.text(157.5, 111.2, "Fusion-mapped states", fontsize=6.2, color="#000000", ha="center", va="baseline")
    ax_u2 = inset_axes_mm(fig, 149.2, 88.6, 16.0, 19.0)
    rng_u2 = np.random.default_rng(77)
    for cx0, cy0, col in [(-1.6, 1.6, STATE_COLORS["C0"]), (1.4, 1.5, STATE_COLORS["C1"]), (1.6, -1.3, STATE_COLORS["C2"]), (-0.1, 0.1, STATE_COLORS["C3"]), (-1.5, -1.5, STATE_COLORS["C4"])]:
        pts = rng_u2.normal(loc=(cx0, cy0), scale=0.40, size=(20, 2))
        ax_u2.scatter(pts[:, 0], pts[:, 1], s=3.2, color=col, edgecolors="none", alpha=0.88)
    unass = np.array([[-2.4, 0.2], [2.4, 0.2], [0.2, 2.5], [0.3, -2.5], [-0.8, 2.3], [2.1, 2.2], [-2.2, -2.3]])
    ax_u2.scatter(unass[:, 0], unass[:, 1], s=3.2, color=STATE_COLORS["Unassigned"], edgecolors="#777777", linewidths=0.2, alpha=0.95)
    ax_u2.set_xlim(-3.0, 3.0); ax_u2.set_ylim(-3.0, 3.0); ax_u2.set_xticks([]); ax_u2.set_yticks([])
    ax_u2.spines["top"].set_visible(False); ax_u2.spines["right"].set_visible(False)
    ax_u2.set_xlabel("UMAP1", fontsize=5.6, color="#000000", labelpad=1.6)
    ax_u2.set_ylabel("UMAP2", fontsize=5.6, color="#000000", labelpad=1.6)

    for i_s, st in enumerate(["C0", "C1", "C2", "C3", "C4", "Unassigned"]):
        ly = 105.0 - i_s * 3.15
        ax.add_patch(Circle((167.2, ly + 0.9), radius=0.88, facecolor=STATE_COLORS[st], edgecolor="none", zorder=4))
        ax.text(168.7, ly, st, fontsize=5.5, color="#000000", ha="left", va="baseline")

    # PANEL c: Multi-scale validation & cross-cancer generalization
    ax.text(2.0, 78.2, "c", fontsize=8.5, fontweight="bold", color="#000000", ha="left", va="baseline")
    ax.text(6.2, 78.2, "Multi-scale dissection and cross-cancer bone-metastasis generalization", fontsize=7.2, color="#000000", ha="left", va="baseline")

    for x_sep in [46.5, 92.0, 137.5]:
        ax.plot([x_sep, x_sep], [34.4, 75.0], color="#DDE3EA", lw=0.60, zorder=1)

    def draw_c_header(cx_badge, cy_badge, num_str, title_str, subtitle_str):
        ax.add_patch(Circle((cx_badge, cy_badge), radius=1.9, facecolor="#6A95A0", edgecolor="none", zorder=4))
        ax.text(cx_badge, cy_badge - 0.78, num_str, fontsize=6.2, color="#FFFFFF", ha="center", va="baseline", zorder=5)
        ax.text(cx_badge + 2.7, cy_badge - 0.78, title_str, fontsize=6.2, color="#000000", ha="left", va="baseline", zorder=5)
        ax.text(cx_badge + 2.7, cy_badge - 3.45, subtitle_str, fontsize=5.3, color="#000000", ha="left", va="baseline", zorder=5)

    draw_c_header(4.0, 72.5, "1", "Osteolytic core (Axis 1)", "(21/21 OS & 20/20 Bone Met)")
    draw_cell_icon(ax, 5.0, 63.8, r_mm=1.55, color="#7B52AB")
    ax.text(8.1, 64.3, "A15", fontsize=6.1, color="#000000", ha="left", va="baseline")
    ax.text(8.1, 61.9, "15 genes", fontsize=5.3, color="#000000", ha="left", va="baseline")
    for k in range(7):
        ax.add_patch(Rectangle((8.1 + k * 1.38, 59.8), 1.12, 1.12, facecolor=COLORS["GSE299023"], alpha=0.45 + 0.08 * k, edgecolor="none"))
    draw_cell_icon(ax, 24.8, 63.8, r_mm=1.55, color="#C9424A")
    ax.text(27.9, 64.3, "B5", fontsize=6.1, color="#000000", ha="left", va="baseline")
    ax.text(27.9, 61.9, "5 genes", fontsize=5.3, color="#000000", ha="left", va="baseline")
    for k in range(5):
        ax.add_patch(Rectangle((27.9 + k * 1.38, 59.8), 1.12, 1.12, facecolor="#C9424A", alpha=0.45 + 0.11 * k, edgecolor="none"))
    ax_c1 = inset_axes_mm(fig, 6.8, 38.8, 15.2, 15.2)
    rng_sc = np.random.default_rng(7)
    xs = rng_sc.uniform(0.15, 0.85, 38)
    ys = 0.68 * xs + 0.14 + rng_sc.normal(0.0, 0.10, 38)
    ax_c1.scatter(xs, ys, s=3.4, color="#6A95A0", edgecolors="none", alpha=0.82)
    ax_c1.plot([0.1, 0.9], [0.68 * 0.1 + 0.14, 0.68 * 0.9 + 0.14], color="#C9424A", lw=1.2)
    ax_c1.set_xlim(0.0, 1.0); ax_c1.set_ylim(0.0, 1.0); ax_c1.set_xticks([]); ax_c1.set_yticks([])
    ax_c1.spines["top"].set_visible(False); ax_c1.spines["right"].set_visible(False)
    ax_c1.set_xlabel("A15 score", fontsize=5.5, color="#000000", labelpad=1.6)
    ax_c1.set_ylabel("B5 score", fontsize=5.5, color="#000000", labelpad=1.6)
    for bi, btxt in enumerate(["• Mono→TAM Δρ=+0.52", "• LXRα/PPARγ/V-ATPase", "• 41/41 bone tumors > null", "• Mask-26 LOPO ρ=0.82"]):
        ax.text(23.8, 52.8 - bi * 4.0, btxt, fontsize=5.2, color="#000000", ha="left", va="baseline")

    draw_c_header(48.8, 72.5, "2", "Spatial resorption niche", "(9 Visium bone sections)")
    cx_h, cy_h, step_h = 59.8, 57.2, 2.35
    dy_h = step_h * np.sqrt(3.0) / 2.0
    for q_row in range(-3, 4):
        n_in_row = 7 - abs(q_row)
        y_sp = cy_h + q_row * dy_h
        for j_col in range(n_in_row):
            x_sp = cx_h + (j_col - (n_in_row - 1) / 2.0) * step_h
            dist_front = (x_sp - (cx_h - 3.6)) ** 2 + (y_sp - (cy_h + 1.5)) ** 2
            sp_col = "#C9424A" if dist_front < 14.0 else ("#D97724" if dist_front < 34.0 else ("#8FB2BA" if x_sp < cx_h + 2.5 else "#E5E7EB"))
            ax.add_patch(Circle((x_sp, y_sp), radius=0.88, facecolor=sp_col, edgecolor="#555555", lw=0.30, zorder=3))
    for vcol, vlbl, vy in [("#C9424A", "CTSK/A15/B5 front", 62.0), ("#D97724", "B5+ transition", 58.2), ("#8FB2BA", "Adjacent TAMs", 54.4), ("#E5E7EB", "Osteoid matrix", 50.6)]:
        ax.add_patch(Circle((72.2, vy + 0.9), radius=0.82, facecolor=vcol, edgecolor="#555555", lw=0.30, zorder=3))
        ax.text(73.8, vy, vlbl, fontsize=5.1, color="#000000", ha="left", va="baseline")
    for bi, btxt in enumerate(["• Raw A15–B5: 9/9+ (P = 0.0039)", "• | UMI, C1Q3: 8/9+ (P = 0.0078)", "• Resorption front enriched (8/9+)"]):
        ax.text(48.5, 44.2 - bi * 4.2, btxt, fontsize=5.3, color="#000000", ha="left", va="baseline")

    draw_c_header(94.4, 72.5, "3", "Dual-axis TME gating", "(OS & adult bone metastases)")
    ax_c3 = inset_axes_mm(fig, 111.0, 42.0, 17.5, 22.8)
    gate_mat = np.array([[0.80, 0.76, 0.74], [0.74, -0.58, -0.78], [0.72, -0.45, -0.82], [-0.55, 0.84, -0.15], [0.68, -0.52, -0.88]])
    for r_i in range(5):
        for c_i in range(3):
            ax_c3.add_patch(Rectangle((c_i - 0.5, r_i - 0.5), 1.0, 1.0, facecolor=DIV_CMAP((gate_mat[r_i, c_i] + 1.0) / 2.0), edgecolor="#FFFFFF", lw=0.65, zorder=2))
    ax_c3.set_xlim(-0.5, 2.5); ax_c3.set_ylim(4.5, -0.5)
    ax_c3.set_xticks([0, 1, 2]); ax_c3.set_xticklabels(["Cpl", "Dec", "Chemo"], fontsize=5.5, color="#000000")
    ax_c3.set_yticks(range(5)); ax_c3.set_yticklabels(["A15–B5", "MHC-II", "STAT1/CXCL9", "Hypoxia/VEGFA", "CD8+ T"], fontsize=5.3, color="#000000")
    ax_c3.tick_params(length=0, pad=1.8)
    for sp in ax_c3.spines.values():
        sp.set_visible(False)
    ax_cb = inset_axes_mm(fig, 130.0, 44.0, 1.6, 18.8)
    for g_i, g_val in enumerate(np.linspace(-1.0, 1.0, 80)):
        ax_cb.add_patch(Rectangle((0.0, -1.0 + g_i * (2.0 / 80)), 1.0, (2.0 / 80) * 1.03, facecolor=DIV_CMAP((g_val + 1.0) / 2.0), edgecolor="none", zorder=2))
    ax_cb.set_xlim(0.0, 1.0); ax_cb.set_ylim(-1.0, 1.0); ax_cb.set_xticks([]); ax_cb.yaxis.tick_right()
    ax_cb.set_yticks([-1.0, 0.0, 1.0]); ax_cb.set_yticklabels(["Low", "0", "High"], fontsize=5.2, color="#000000")
    ax_cb.tick_params(length=1.5, width=0.5, pad=1.2)
    for sp in ax_cb.spines.values():
        sp.set_linewidth(0.45); sp.set_edgecolor("#444444")
    ax.text(114.5, 35.4, "Hypoxia represses MHC-II (39/41−)", fontsize=5.2, color="#000000", ha="center", va="baseline")

    draw_c_header(139.8, 72.5, "4", "Clinical & cross-cancer", "(n = 137 OS & 20 Bone Met)")
    ax_c4 = inset_axes_mm(fig, 148.5, 46.8, 29.5, 18.2)
    t_steps = [0.0, 1.2, 2.5, 4.0, 6.2, 8.5, 10.0]
    ax_c4.step(t_steps, [1.0, 0.96, 0.89, 0.85, 0.82, 0.82, 0.82], where="post", color="#C9424A", lw=1.35, label="Coupled")
    ax_c4.step(t_steps, [1.0, 0.85, 0.67, 0.56, 0.50, 0.48, 0.48], where="post", color="#D97724", lw=1.15, ls="--", label="Decoupled")
    ax_c4.set_xlim(0, 10.2); ax_c4.set_ylim(0.2, 1.05)
    ax_c4.set_xticks([0, 5, 10]); ax_c4.set_xticklabels(["0", "5", "10"], fontsize=5.2)
    ax_c4.set_yticks([0.4, 0.7, 1.0]); ax_c4.set_yticklabels(["0.4", "0.7", "1.0"], fontsize=5.2)
    ax_c4.spines["top"].set_visible(False); ax_c4.spines["right"].set_visible(False)
    ax_c4.set_xlabel("Years", fontsize=5.4, labelpad=1.0); ax_c4.set_ylabel("OS prob.", fontsize=5.4, labelpad=1.2)
    ax_c4.legend(frameon=False, loc="lower left", fontsize=4.9, handlelength=1.2, borderpad=0.05)
    ax.text(160.0, 37.6, "Meta OS HR = 0.37 (P = 0.0037)", fontsize=5.3, color="#000000", ha="center", va="baseline")
    ax.text(160.0, 34.6, "Breast/Lung/Renal Met transfer", fontsize=5.2, color="#000000", ha="center", va="baseline")

    # PANEL d: Orthogonal bone-niche dual-axis gating architecture
    ax.text(2.0, 28.4, "d", fontsize=8.5, fontweight="bold", color="#000000", ha="left", va="baseline")
    ax.text(6.2, 28.4, "Conserved bone-niche dual-axis orthogonal gating across primary osteosarcoma and solid-tumor bone metastases", fontsize=7.0, color="#000000", ha="left", va="baseline")

    add_round_box(ax, 3.0, 15.8, 36.5, 8.4, fc="#FDF5EE", ec="#D97724", lw=0.72, r=1.2)
    ax.text(21.25, 21.0, "Mineralized bone niche", fontsize=5.9, color="#000000", ha="center", va="baseline")
    ax.text(21.25, 17.6, "OS & Breast/Lung/Renal Met", fontsize=5.2, color="#000000", ha="center", va="baseline")
    add_arrow(ax, 39.8, 20.0, 43.0, 20.0, color="#333333", lw=0.72, head_len=1.2, head_w=0.95)

    add_round_box(ax, 43.2, 15.8, 40.0, 8.4, fc="#FCECEC", ec="#C9424A", lw=0.72, r=1.2)
    ax.text(63.2, 21.0, "Axis 1: Conserved core", fontsize=5.9, color="#000000", ha="center", va="baseline")
    ax.text(63.2, 17.6, "A15–B5 (41/41+ · LXRα/PPARγ)", fontsize=5.2, color="#000000", ha="center", va="baseline")

    ax.plot([83.5, 93.5], [20.0, 20.0], color="#333333", lw=0.72, ls="--")
    ax.text(88.5, 21.4, "~90°", fontsize=5.5, color="#000000", ha="center", va="baseline")
    ax.text(88.5, 17.3, "orthogonal", fontsize=4.8, color="#000000", ha="center", va="baseline")

    add_round_box(ax, 93.8, 15.8, 45.0, 8.4, fc="#EEF3F9", ec="#2B5C8F", lw=0.72, r=1.2)
    ax.text(116.3, 21.0, "Axis 2: Conditional MHC-II gate", fontsize=5.9, color="#000000", ha="center", va="baseline")
    ax.text(116.3, 17.6, "IFN-γ/STAT1 vs Hypoxia & Chemo", fontsize=5.2, color="#000000", ha="center", va="baseline")
    add_arrow(ax, 139.1, 20.0, 142.3, 20.0, color="#333333", lw=0.72, head_len=1.2, head_w=0.95)

    add_round_box(ax, 142.5, 15.8, 38.2, 8.4, fc="#ECF6F3", ec="#1F8A70", lw=0.72, r=1.2)
    ax.text(161.6, 21.0, "Clinical recoupling", fontsize=5.9, color="#000000", ha="center", va="baseline")
    ax.text(161.6, 17.6, "Superior OS & M0 MFS (n = 137)", fontsize=5.2, color="#000000", ha="center", va="baseline")

    info = export_and_audit(fig, "fig1_study_framework")
    assert info["embedded_raster_images"] == 0, f"Expected 0 raster images in Fig 1, got {info['embedded_raster_images']}"
    return info


def build_fig2() -> dict:
    configure_rc()
    sum_views = BONE_ROOT / "primary_osteosarcoma/summary_views"
    lin_ab = pd.read_csv(sum_views / "specificity/lineage_panels_ab_all_primary_pairs.tsv", sep="\t")
    bg_a = pd.read_csv(sum_views / "specificity/background_panel_a_all_21_patients.tsv", sep="\t", na_values="NA")
    bg_b = pd.read_csv(sum_views / "specificity/background_panel_b_all_views.tsv", sep="\t", na_values="NA")
    pe = pd.read_csv(BONE_ROOT / "primary_osteosarcoma/robustness_outputs/patient_effects_and_conditional_precision.tsv", sep="\t", na_values="NA")
    imm = pd.read_csv(sum_views / "immune/panel_a_all_patient_views.tsv", sep="\t", na_values="NA")
    c26_df = pd.read_csv(DATA_DIR / "fig2_gene26_coexpression_all21.tsv", sep="\t", index_col=0)
    null_draws = pd.read_csv(DATA_DIR / "fig2_matched_null_kde_draws.tsv.gz", sep="\t")

    W, H = WIDTH_MM, 162.0
    fig = plt.figure(figsize=(W * MM_TO_IN, H * MM_TO_IN), dpi=300)

    add_panel_letter(fig, W, H, X_PLUMB_L, 160.2, "a")
    ax_a_img = make_ax(fig, W, H, 9.5, 144.2, 44.0, 13.0, mode="off")
    icon_path = ASSET_DIR / "monocyte_to_bone_tam_microicon.png"
    if icon_path.is_file():
        micro_img = np.asarray(Image.open(icon_path))
        ax_a_img.imshow(micro_img, aspect="equal")
    ax_a_img.annotate(
        "", xy=(0.66, 0.50), xytext=(0.35, 0.50),
        xycoords="axes fraction", textcoords="axes fraction",
        arrowprops=dict(arrowstyle="-|>,head_width=0.22,head_length=0.35", lw=0.60, color="#000000"),
    )
    ax_a_img.text(0.18, -0.02, "Monocyte", transform=ax_a_img.transAxes, ha="center", va="top", fontsize=5.6, color="#000000")
    ax_a_img.text(0.50, 0.64, "Bone niche", transform=ax_a_img.transAxes, ha="center", va="bottom", fontsize=5.4, color="#000000")
    ax_a_img.text(0.80, -0.02, "Osteolytic TAM", transform=ax_a_img.transAxes, ha="center", va="top", fontsize=5.6, color="#000000")

    ax_a = make_ax(fig, W, H, 13.0, 105.5, 42.0, 34.0, mode="open_l")
    draw_ref_line(ax_a, 0.0, "h")

    sub_mm = lin_ab[lin_ab["comparison"] == "macrophage_minus_monocyte"]
    x_mono, x_tam = 0.0, 1.05
    for _, r in sub_mm.iterrows():
        col = COLORS.get(r["resource_id"], MY_PALETTE["blue"])
        ax_a.plot([x_mono, x_tam], [r["other_raw_Spearman"], r["macrophage_raw_Spearman"]], color=col, lw=0.65, alpha=0.72, zorder=2)
        ax_a.scatter([x_mono, x_tam], [r["other_raw_Spearman"], r["macrophage_raw_Spearman"]], s=14, facecolor=col, edgecolor="none", zorder=3)
    ax_a.hlines(sub_mm["other_raw_Spearman"].median(), x_mono - 0.24, x_mono + 0.24, color="#000000", lw=1.30, zorder=4)
    ax_a.hlines(sub_mm["macrophage_raw_Spearman"].median(), x_tam - 0.24, x_tam + 0.24, color="#000000", lw=1.30, zorder=4)
    draw_sig_bracket(ax_a, x_mono, x_tam, 0.84, "Δρ = +0.52 (9/9+)\n" + r"$\mathit{P}$" + " = 0.0039", tick_drop=0.04, text_pad=0.02, fontsize=5.2)
    ax_a.text(0.5 * (x_mono + x_tam), -0.23, r"$\mathit{n}$" + f" = {len(sub_mm)} pairs", ha="center", va="bottom", fontsize=5.1, color="#000000")

    ax_a.axvline(1.68, color="#E1E5EA", lw=0.48, linestyle=(0, (2.2, 1.8)), zorder=1)
    sub_oc = lin_ab[lin_ab["comparison"] == "macrophage_minus_OC_like"]
    x_oc = 2.30
    oc_vals = sub_oc["other_raw_Spearman"].to_numpy(dtype=float)
    yg_oc = np.linspace(0.05, 0.82, 100)
    dens_oc = smooth_kde_curve(oc_vals, yg_oc, bw=0.38) * 0.34
    ax_a.fill_betweenx(yg_oc, x_oc, x_oc + dens_oc, facecolor=MY_PALETTE["ochre"], alpha=0.26, edgecolor="none", zorder=2)
    rng_oc = np.random.default_rng(11)
    for _, r in sub_oc.iterrows():
        col = COLORS.get(r["resource_id"], MY_PALETTE["ochre"])
        ax_a.scatter([x_oc + rng_oc.uniform(-0.07, 0.07)], [r["other_raw_Spearman"]], s=14, facecolor=col, edgecolor="none", zorder=3)
    ax_a.hlines(np.median(oc_vals), x_oc - 0.22, x_oc + 0.22, color="#000000", lw=1.30, zorder=4)
    ax_a.text(x_oc + 0.04, 0.86, "9/9 > 0\nmed. 0.42", ha="center", va="bottom", fontsize=5.1, color="#000000")
    ax_a.text(x_oc + 0.04, -0.23, r"$\mathit{n}$" + " = 9", ha="center", va="bottom", fontsize=5.1, color="#000000")

    ax_a.set_xticks([x_mono, x_tam, x_oc])
    ax_a.set_xticklabels(["Mono", "Bone\nTAM", "OC\nref."], fontsize=5.6)
    ax_a.set_yticks([-0.2, 0.4, 0.8])
    ax_a.set_xlim(-0.42, 2.82)
    ax_a.set_ylim(-0.27, 1.08)
    ax_a.set_ylabel("Within-patient A15–B5 ρ")

    # Panel b: Stacked Joyplot / Ridge KDE (21,000 Matched Draws vs Observed OS)
    add_panel_letter(fig, W, H, 59.5, 160.2, "b")
    ax_b = make_ax(fig, W, H, 68.0, 105.5, 43.5, 49.0, mode="open_l")
    ax_b.spines["left"].set_visible(False)
    ax_b.tick_params(axis="y", length=0, pad=1.8)

    bg_b_el = bg_b[(bg_b["family"] == "replace_A15_keep_B5") & (bg_b["eligible_ge50"] == True)].copy()
    view_specs = [
        ("primary", "raw_Spearman", "Raw\n(" + r"$\mathit{n}$" + "=21)", 2.0),
        ("primary", "depth_MT_partial_rank", "UMI + MT\n(" + r"$\mathit{n}$" + "=21)", 1.0),
        ("strict_QC", "depth_MT_partial_rank", "Strict QC\n(" + r"$\mathit{n}$" + "=20)", 0.0),
    ]
    grid_b = np.linspace(-0.35, 0.92, 260)
    draw_ref_line(ax_b, 0.0, "v")
    for vw, mt, vlbl, y_base in view_specs:
        nd = null_draws[(null_draws["view"] == vw) & (null_draws["metric"] == mt)]["control_correlation"].to_numpy()
        obs = bg_b_el[(bg_b_el["view"] == vw) & (bg_b_el["metric"] == mt)]["observed"].to_numpy()
        d_null = smooth_kde_curve(nd, grid_b, bw=0.22) * 0.68
        d_obs = smooth_kde_curve(obs, grid_b, bw=0.35) * 0.68
        ax_b.hlines(y_base, -0.34, 0.90, color="#D8DCE0", lw=0.45, zorder=1)
        ax_b.fill_between(grid_b, y_base, y_base + d_null, facecolor=MY_PALETTE["blue"], alpha=0.26, edgecolor="none", zorder=2)
        ax_b.plot(grid_b, y_base + d_null, color=MY_PALETTE["blue"], lw=0.72, zorder=3)
        ax_b.fill_between(grid_b, y_base, y_base + d_obs, facecolor=MY_PALETTE["red"], alpha=0.34, edgecolor="none", zorder=3)
        ax_b.plot(grid_b, y_base + d_obs, color=MY_PALETTE["red"], lw=0.85, zorder=4)
        m_null, m_obs = float(np.median(nd)), float(np.median(obs))
        ax_b.vlines(m_null, y_base, y_base + 0.68, color=MY_PALETTE["blue"], lw=0.62, linestyle=(0, (2, 1.5)), zorder=5)
        ax_b.vlines(m_obs, y_base, y_base + 0.68, color=MY_PALETTE["red"], lw=0.85, zorder=5)
        ax_b.text(0.90, y_base + 0.56, f"Δ=+{m_obs - m_null:.2f}", ha="right", va="center", fontsize=5.5, color="#000000")

    ax_b.set_yticks([0.28, 1.28, 2.28])
    ax_b.set_yticklabels([v[2] for v in view_specs], fontsize=5.6)
    ax_b.set_xticks([-0.3, 0.0, 0.4, 0.8])
    ax_b.set_xlim(-0.35, 0.92); ax_b.set_ylim(-0.05, 2.95)
    ax_b.set_xlabel("Spearman ρ (matched null vs observed)")
    leg_b = [
        Rectangle((0, 0), 1, 1, facecolor=tint(MY_PALETTE["blue"], 0.55), edgecolor="none", label="1,000 matched sets"),
        Rectangle((0, 0), 1, 1, facecolor=tint(MY_PALETTE["red"], 0.45), edgecolor="none", label="Observed OS"),
    ]
    ax_b.legend(handles=leg_b, loc="upper left", bbox_to_anchor=(-0.04, 1.07), ncol=2, fontsize=5.4, handlelength=0.8, columnspacing=0.45)

    # Panel c: Exact 1:1 Square 26x26 Biclustered Matrix
    add_panel_letter(fig, W, H, 116.5, 160.2, "c")
    genes26 = c26_df.index.tolist()
    C26 = c26_df.to_numpy(dtype=float)
    dist26 = np.clip(1.0 - C26, 0.0, 2.0); np.fill_diagonal(dist26, 0.0)
    Z26 = linkage(squareform(dist26, checks=False), method="average")
    order26 = leaves_list(Z26)
    C_ord = C26[np.ix_(order26, order26)]
    g_ord = [genes26[i] for i in order26]

    a15_set = set(genes26[:15]); b5_set = set(genes26[15:20])
    mod_col_map = {g: (MY_PALETTE["blue"] if g in a15_set else (MY_PALETTE["red"] if g in b5_set else MY_PALETTE["green"])) for g in genes26}
    axis_grp = ["AB" if (g in a15_set or g in b5_set) else "MHC" for g in g_ord]
    diag_blocks = find_contiguous_module_blocks(axis_grp, min_len=5)

    ax_c_dend = make_ax(fig, W, H, 124.0, 152.0, 41.0, 5.8, mode="off")
    plot_dendrogram_clean(ax_c_dend, Z26, orientation="top", lw=0.45)
    ax_c_top = make_ax(fig, W, H, 124.0, 150.0, 41.0, 1.5, mode="off")
    for idx_g, g in enumerate(g_ord):
        ax_c_top.add_patch(Rectangle((idx_g, 0), 1.0, 1.0, facecolor=mod_col_map[g], edgecolor="none"))
    ax_c_top.set_xlim(0, 26); ax_c_top.set_ylim(0, 1)

    ax_c_left = make_ax(fig, W, H, 122.0, 108.5, 1.5, 41.0, mode="off")
    for idx_g, g in enumerate(g_ord):
        ax_c_left.add_patch(Rectangle((0, idx_g), 1.0, 1.0, facecolor=mod_col_map[g], edgecolor="none"))
    ax_c_left.set_xlim(0, 1); ax_c_left.set_ylim(26, 0)

    ax_c = make_ax(fig, W, H, 124.0, 108.5, 41.0, 41.0, mode="off")
    ax_c.imshow(C_ord, cmap=DIV_CMAP, vmin=-0.6, vmax=0.8, aspect="auto", interpolation="nearest")
    draw_block_diagonal_boxes(ax_c, diag_blocks, lw=0.72, color="#000000")

    key_genes = ["CTSD", "CD68", "CTSB", "APOE", "SPP1", "GPNMB", "HLA-DRA", "CD74", "CIITA"]
    ky_idx = sorted([(g_ord.index(g), g) for g in key_genes if g in g_ord], key=lambda t: t[0])
    rep_ys = repel_1d(np.array([t[0] for t in ky_idx], dtype=float), min_gap=2.45, lo=0.5, hi=25.0)
    btrans_c = blended_transform_factory(ax_c.transAxes, ax_c.transData)
    for (orig_y, gname), ry in zip(ky_idx, rep_ys):
        ax_c.plot([1.010, 1.048, 1.068], [orig_y, ry, ry], transform=btrans_c, color="#000000", lw=0.45, clip_on=False)
        ax_c.text(1.078, ry, gname, transform=btrans_c, ha="left", va="center", fontsize=5.2, style="italic", color="#000000", clip_on=False)

    mod_leg = [
        Rectangle((0, 0), 1, 1, facecolor=MY_PALETTE["blue"], edgecolor="none", label="A15"),
        Rectangle((0, 0), 1, 1, facecolor=MY_PALETTE["red"], edgecolor="none", label="B5"),
        Rectangle((0, 0), 1, 1, facecolor=MY_PALETTE["green"], edgecolor="none", label="MHCII6"),
    ]
    ax_c.legend(handles=mod_leg, loc="upper left", bbox_to_anchor=(-0.05, -0.03), ncol=3, fontsize=5.4, handlelength=0.7, columnspacing=0.42, borderpad=0.0)
    add_frameless_colorbar(fig, W, H, 150.0, 104.2, 15.0, 1.7, title="", cmap=DIV_CMAP, vmin=-0.6, vmax=0.8, ticks=[-0.6, 0.0, 0.8], tick_labels=["−0.6", "0", "0.8"], horizontal=True)

    # Panel d: Ordered 21-Tumor Waterfall + Aligned A15-B5 Conservation Tracks
    add_panel_letter(fig, W, H, X_PLUMB_L, 96.8, "d")
    pe_pri = pe[(pe["view"] == "primary") & (pe["metric"] == "depth_MT_partial_rank")].set_index("patient_key")
    pe_str = pe[(pe["view"] == "strict_QC") & (pe["metric"] == "depth_MT_partial_rank")].set_index("patient_key")
    im_pri = imm[imm["view"] == "primary"].set_index("patient_key")

    wf_df = pd.DataFrame([{
        "patient_key": pk, "short": short_patient(pk), "resource_id": im_pri.loc[pk, "resource_id"],
        "mh_adj": float(im_pri.loc[pk, "depth_MT_partial_rank"]),
        "ab_adj": float(pe_pri.loc[pk, "correlation"]),
        "ab_str": float(pe_str.loc[pk, "correlation"]) if (pk in pe_str.index and bool(pe_str.loc[pk, "eligible"])) else np.nan,
    } for pk in PATIENT_ORDER]).sort_values("mh_adj", ascending=False).reset_index(drop=True)

    ax_d_top = make_ax(fig, W, H, 21.5, 92.2, 92.0, 2.0, mode="off")
    for j, r in wf_df.iterrows():
        ax_d_top.add_patch(Rectangle((j - 0.42, 0), 0.84, 1.0, facecolor=COLORS[r["resource_id"]], edgecolor="none"))
    ax_d_top.set_xlim(-0.6, 20.6); ax_d_top.set_ylim(0, 1)
    ax_d_top.text(-0.8, 0.5, "Cohort", ha="right", va="center", fontsize=5.6, color="#000000")

    ax_d = make_ax(fig, W, H, 21.5, 62.5, 92.0, 28.6, mode="open_l")
    ax_d.spines["bottom"].set_visible(False); ax_d.set_xticks([])
    ax_d.axhline(0.0, color="#000000", lw=0.50, zorder=3)
    for j, r in wf_df.iterrows():
        val = r["mh_adj"]
        ax_d.bar(j, val, width=0.72, facecolor=(MY_PALETTE["red"] if val >= 0 else MY_PALETTE["blue"]), edgecolor="none", zorder=2)
    ax_d.set_xlim(-0.6, 20.6); ax_d.set_ylim(-0.42, 0.26); ax_d.set_yticks([-0.3, 0.0, 0.2])
    ax_d.set_ylabel("B5–MHCII6\npartial ρ")
    ax_d.text(0.2, 0.21, "Coupled (Axis 2 ON)", fontsize=5.5, color="#000000", ha="left", va="center")
    ax_d.text(0.2, -0.35, "Decoupled (all 7 post-chemo < 0)", fontsize=5.5, color="#000000", ha="left", va="center")

    ax_d_bot = make_ax(fig, W, H, 21.5, 52.8, 92.0, 8.6, mode="frameless")
    for j, r in wf_df.iterrows():
        for ri, v in enumerate([r["ab_adj"], r["ab_str"]]):
            fc = "#ECEFF2" if not np.isfinite(v) else DIV_CMAP((v + 1.0) / 2.0)
            ax_d_bot.add_patch(Rectangle((j - 0.48, ri - 0.48), 0.96, 0.96, facecolor=fc, edgecolor="#FFFFFF", lw=0.45))
    ax_d_bot.set_xlim(-0.6, 20.6); ax_d_bot.set_ylim(1.5, -0.5)
    ax_d_bot.set_yticks([0, 1]); ax_d_bot.set_yticklabels(["A15–B5 (adj.)", "A15–B5 (strict)"], fontsize=5.5)
    ax_d_bot.set_xticks(range(21)); ax_d_bot.set_xticklabels(wf_df["short"].tolist(), fontsize=5.3, rotation=45, ha="right")
    ax_d_bot.tick_params(axis="y", length=0, pad=1.8); ax_d_bot.tick_params(axis="x", length=1.4, width=0.50, pad=1.0)

    # Panel e: 1:1 Square Disjoint B4-MHCII3 Concordance
    add_panel_letter(fig, W, H, 120.5, 96.8, "e")
    ax_e = make_ax(fig, W, H, 132.5, 52.8, 37.0, 37.0, mode="closed_box")
    ax_e_top = make_ax(fig, W, H, 132.5, 90.6, 37.0, 7.2, mode="off")
    ax_e_rt = make_ax(fig, W, H, 170.3, 52.8, 7.2, 37.0, mode="off")
    draw_ref_line(ax_e, 0.0, "h"); draw_ref_line(ax_e, 0.0, "v")
    ax_e.plot([-0.44, 0.25], [-0.44, 0.25], color=MY_PALETTE["light_grey"], lw=0.48, linestyle=(0, (2.2, 1.8)), zorder=1)
    x_e = im_pri["depth_MT_partial_rank"].to_numpy(dtype=float)
    y_e = im_pri["direct_marker_removed_depth_MT_partial_rank"].to_numpy(dtype=float)
    lr = linregress(x_e, y_e)
    xg = np.linspace(-0.44, 0.25, 100); yg = lr.intercept + lr.slope * xg
    resid_sd = np.sqrt(np.sum((y_e - (lr.intercept + lr.slope * x_e)) ** 2) / (len(x_e) - 2))
    se_line = resid_sd * np.sqrt(1.0 / len(x_e) + ((xg - x_e.mean()) ** 2) / np.sum((x_e - x_e.mean()) ** 2))
    ax_e.fill_between(xg, yg - 1.96 * se_line, yg + 1.96 * se_line, facecolor=MY_PALETTE["grey"], alpha=0.18, edgecolor="none", zorder=1)
    ax_e.plot(xg, yg, color="#000000", lw=0.75, zorder=2)
    for src in SOURCES:
        sub = im_pri[im_pri["resource_id"] == src]
        ax_e.scatter(sub["depth_MT_partial_rank"], sub["direct_marker_removed_depth_MT_partial_rank"], s=18, facecolor=COLORS[src], edgecolor="none", label=COHORT_NAMES[src], zorder=4)
    g_m = np.linspace(-0.44, 0.25, 160)
    dx_e = smooth_kde_curve(x_e, g_m, bw=0.35); dy_e = smooth_kde_curve(y_e, g_m, bw=0.35)
    ax_e_top.fill_between(g_m, 0, dx_e, facecolor=MY_PALETTE["blue"], alpha=0.22, edgecolor="none"); ax_e_top.plot(g_m, dx_e, color=MY_PALETTE["blue"], lw=0.65)
    ax_e_rt.fill_betweenx(g_m, 0, dy_e, facecolor=MY_PALETTE["red"], alpha=0.22, edgecolor="none"); ax_e_rt.plot(dy_e, g_m, color=MY_PALETTE["red"], lw=0.65)
    ax_e_top.set_xlim(-0.44, 0.25); ax_e_top.set_ylim(0, 1.08); ax_e_rt.set_ylim(-0.44, 0.25); ax_e_rt.set_xlim(0, 1.08)
    ax_e.text(0.04, 0.95, f"r = {lr.rvalue:.2f}\n" + r"$\mathit{P}$" + f" = {lr.pvalue:.1e}", transform=ax_e.transAxes, ha="left", va="top", fontsize=5.4, color="#000000")
    ax_e.set_xlim(-0.44, 0.25); ax_e.set_ylim(-0.44, 0.25)
    ax_e.set_xticks([-0.4, -0.2, 0.0, 0.2]); ax_e.set_yticks([-0.4, -0.2, 0.0, 0.2])
    ax_e.set_xlabel("B5–MHCII6 partial ρ"); ax_e.set_ylabel("Disjoint B4–MHCII3 partial ρ")
    ax_e.legend(frameon=False, loc="lower right", fontsize=5.1, handletextpad=0.12, borderpad=0.05)

    # Panel f: Nested Concentric Dual-Condition Bars + Matched Null 5-95% Band
    add_panel_letter(fig, W, H, X_PLUMB_L, 42.5, "f")
    ax_f = make_ax(fig, W, H, 14.5, 9.5, 164.0, 27.5, mode="open_l")
    bg_p = bg_a[bg_a["view"] == "primary"].set_index("patient_key").loc[PATIENT_ORDER].reset_index()
    xs_all = [i + (0.65 if i >= 6 else 0.0) + (0.65 if i >= 10 else 0.0) + (0.85 if i >= 14 else 0.0) for i in range(21)]
    ax_f.fill_between(xs_all, bg_p["control_q05"].to_numpy(float), bg_p["control_q95"].to_numpy(float), facecolor=MY_PALETTE["null_band"], edgecolor="none", zorder=1)
    ax_f.plot(xs_all, bg_p["control_median"].to_numpy(float), color=MY_PALETTE["grey"], lw=0.55, linestyle=(0, (2.4, 1.8)), zorder=2)
    ax_f.axhline(0.0, color="#000000", lw=0.50, zorder=2)
    for xp, (_, r) in zip(xs_all, bg_p.iterrows()):
        pk = r["patient_key"]; src = r["resource_id"]
        ax_f.bar(xp, float(r["observed"]), width=0.66, facecolor=tint(COLORS[src], 0.35), edgecolor="none", zorder=3)
        ax_f.bar(xp, float(pe_pri.loc[pk, "correlation"]), width=0.34, facecolor=DARK_COLORS[src], edgecolor="none", zorder=4)
    ax_f.set_xticks(xs_all)
    ax_f.set_xticklabels([short_patient(p) for p in PATIENT_ORDER], fontsize=5.5, rotation=40, ha="right")
    ax_f.set_yticks([-0.4, 0.0, 0.4, 0.8]); ax_f.set_xlim(-0.8, xs_all[-1] + 0.8); ax_f.set_ylim(-0.42, 0.90)
    ax_f.set_ylabel("A15–B5 ρ")
    leg_f = [
        Rectangle((0, 0), 1, 1, facecolor=tint(MY_PALETTE["blue"], 0.35), edgecolor="none", label="Outer: Raw ρ (21/21+)"),
        Rectangle((0, 0), 1, 1, facecolor=MY_PALETTE["blue_dark"], edgecolor="none", label="Inner: UMI+MT adj. ρ (21/21+)"),
        Rectangle((0, 0), 1, 1, facecolor=MY_PALETTE["null_band"], edgecolor="none", label="1,000-set matched null (5th–95th%)"),
    ]
    ax_f.legend(handles=leg_f, frameon=False, loc="lower right", ncol=3, fontsize=5.2, handlelength=0.8, columnspacing=0.60)
    add_top_cohort_brackets(ax_f, [(xs_all[0], xs_all[5], "GSE162454"), (xs_all[6], xs_all[9], "GSE299023"), (xs_all[10], xs_all[13], "NCC"), (xs_all[14], xs_all[20], "GSE152048 (post-chemo)")], y_bracket=1.04, y_text=1.09, fontsize=5.7)

    return export_and_audit(fig, "fig2_dual_axis_discovery")


if __name__ == "__main__":
    r1 = build_fig1()
    r2 = build_fig2()
    print(json.dumps({"fig1": r1, "fig2": r2}, indent=2))
