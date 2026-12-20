#!/usr/bin/env python3
"""Suite 3 CellGemma vs EPPT multi-colour heatmap (rows = methods, columns = metrics).

Strictly isolated plotting script for the CellGemma vs EPPT D-SPIN benchmark (n = 33 folds).
Each Suite 3 metric column uses its own distinct single-hue sequential colormap where higher
values map to more intense colour saturation, with mean ± SD printed inside each square cell
and Holm-adjusted paired significance vs. EPPT annotated directly on comparator cells.

Outputs (300-dpi PNG + vector PDF):
  ``model_output/baseline_comparison/lodo_sota_comparison/cellgemma_dspin/plots_by_suite/suite3/suite3_cellgemma_heatmap.{png,pdf}``

Usage::

    .venv/bin/python scripts/graph_gen/plot_cellgemma_suite3_heatmap.py
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib.colors as mcolors
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parents[1]
sys.path.insert(0, str(SCRIPT_DIR))

from paper_style import save_fig  # noqa: E402

DEFAULT_CG_DIR = (
    ROOT / "model_output/baseline_comparison/lodo_sota_comparison/cellgemma_dspin"
)
DEFAULT_MACRO_CSV = DEFAULT_CG_DIR / "cellgemma_vs_eppt_3suite_macro_mean_sd.csv"
DEFAULT_SIG_CSV = DEFAULT_CG_DIR / "cellgemma_vs_eppt_3suite_significance_tests.csv"
DEFAULT_OUT_DIR = DEFAULT_CG_DIR / "plots_by_suite" / "suite3"

# Row order: (method_key, display_label, colour, marker, logo_markersize_pt)
# Exact colours & markers matching the manuscript legend
METHODS = [
    ("eppt", "EPPT", "#440154", "o", 15.0),
    ("cellgemma_dspin_fit", "CellGemma (D-SPIN fit)", "#c0392b", "H", 16.0),
    ("cellgemma_tahoe", "CellGemma (Tahoe)", "#2e8b57", "X", 15.5),
    ("mean_shift_expr", "Mean Shift", "#8c564b", "^", 16.0),
    ("no_change", "No Change", "#482878", "s", 14.5),
]

# Curated 3-group colour palettes (Delta Correlation, Expression R², DE Recovery)
PALETTES = {
    # Cobalt Blue + Fresh Emerald + Royal Violet (classic Blues + Greens + Purples triad)
    "editorial_violet": {
        "Delta Correlation": ("#f0f6fc", "#4f8fd6", "#164882"),
        "Expression R²": ("#edf8f3", "#3bb085", "#11664c"),
        "DE Recovery": ("#f3f0fa", "#8464c6", "#4a2585"),
    },
    # Cobalt Blue + Fresh Emerald + Clean Cool Slate
    "editorial_slate": {
        "Delta Correlation": ("#f0f6fc", "#4f8fd6", "#164882"),
        "Expression R²": ("#edf8f3", "#3bb085", "#11664c"),
        "DE Recovery": ("#f3f5f8", "#7b8a9c", "#2d3b4a"),
    },
    # Cobalt Blue + Fresh Emerald + Warm Honey Gold
    "editorial_gold": {
        "Delta Correlation": ("#f0f6fc", "#4f8fd6", "#164882"),
        "Expression R²": ("#edf8f3", "#3bb085", "#11664c"),
        "DE Recovery": ("#fef9ea", "#e5a93c", "#9c6206"),
    },
    # Cobalt Blue + Fresh Emerald + Aqua Cyan-Teal
    "editorial_cyan": {
        "Delta Correlation": ("#f0f6fc", "#4f8fd6", "#164882"),
        "Expression R²": ("#edf8f3", "#3bb085", "#11664c"),
        "DE Recovery": ("#ecfafb", "#2fb4c4", "#0b6475"),
    },
    # Crisp Nature/Cell trio: Cobalt Blue + Fresh Emerald + Refined Rose-Coral
    "editorial": {
        "Delta Correlation": ("#f0f6fc", "#4f8fd6", "#164882"),
        "Expression R²": ("#edf8f3", "#3bb085", "#11664c"),
        "DE Recovery": ("#fdf0f2", "#de5d76", "#961b39"),
    },
    # Viridis-anchored 3-group ramps matching paper_style.py
    "viridis": {
        "Delta Correlation": ("#f2effa", "#6558a6", "#440154"),
        "Expression R²": ("#ecf5f8", "#31829e", "#1d4e6b"),
        "DE Recovery": ("#edf8f1", "#35b779", "#156e47"),
    },
    # Classic ColorBrewer sequential ramps: Blues + Greens + Purples
    "colorbrewer": {
        "Delta Correlation": ("#eff3ff", "#6baed6", "#08519c"),
        "Expression R²": ("#edf8e9", "#74c476", "#006d2c"),
        "DE Recovery": ("#f2f0f7", "#9e9ac8", "#54278f"),
    },
    # Cool harmonious trio: Indigo + Cerulean + Seafoam Green
    "cool": {
        "Delta Correlation": ("#f1effa", "#6e63d6", "#2e247d"),
        "Expression R²": ("#ebf6fc", "#3598d4", "#0e5182"),
        "DE Recovery": ("#ecf9f2", "#34bd7e", "#0e6942"),
    },
    # Soft muted Nord editorial: Slate Blue + Sage + Dusty Rose
    "muted": {
        "Delta Correlation": ("#f1f5f9", "#5e81ac", "#2b4669"),
        "Expression R²": ("#f1f7f4", "#6ba388", "#2b5e48"),
        "DE Recovery": ("#faf0f2", "#bf616a", "#782b35"),
    },
}
DEFAULT_PALETTE = "editorial_gold"

# Column specs: (metric_key, display_label, group_label, vmin, vmax)
# All 9 Suite 3 metrics are conventionally on [0, 1] (higher is better).
METRICS = [
    ("pearson_delta_all", "Pearson Δ", "Delta Correlation", 0.0, 1.0),
    ("deg20_wilcox_delta_pearson", "DEG20\nPearson Δ", "Delta Correlation", 0.0, 1.0),
    ("deg100_wilcox_delta_pearson", "DEG100\nPearson Δ", "Delta Correlation", 0.0, 1.0),
    ("de_spearman_lfc", "Spearman\n(DE LFC)", "Delta Correlation", 0.0, 1.0),
    ("deg20_wilcox_expr_r2", "DEG20\nExpr R²", "Expression R²", 0.0, 1.0),
    ("deg100_wilcox_expr_r2", "DEG100\nExpr R²", "Expression R²", 0.0, 1.0),
    ("overlap_at_100", "Overlap\n@ 100", "DE Recovery", 0.0, 1.0),
    ("de_pr_auc", "DE\nPR-AUC", "DE Recovery", 0.0, 1.0),
    ("de_roc_auc", "DE\nROC-AUC", "DE Recovery", 0.0, 1.0),
]


def _stars(p: float) -> str:
    if not np.isfinite(p) or p >= 0.05:
        return ""
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    return "*"


def _make_cmap(colors_hex: tuple[str, str, str]) -> mcolors.LinearSegmentedColormap:
    return mcolors.LinearSegmentedColormap.from_list(
        "col_cmap", list(colors_hex), N=256
    )


def _rel_luminance(rgb: tuple[float, float, float]) -> float:
    """WCAG 2.1 linearized relative luminance in [0, 1]."""
    def _lin(c: float) -> float:
        return c / 12.92 if c <= 0.03928 else ((c + 0.055) / 1.055) ** 2.4
    r, g, b = rgb[:3]
    return 0.2126 * _lin(r) + 0.7152 * _lin(g) + 0.0722 * _lin(b)


def _text_color_for_rgb(rgb: tuple[float, float, float]) -> str:
    """Pick crisp black or white foreground text using WCAG relative luminance."""
    return "#ffffff" if _rel_luminance(rgb) < 0.29 else "#111111"


def _muted_text_color_for_rgb(rgb: tuple[float, float, float]) -> str:
    return "#ececec" if _rel_luminance(rgb) < 0.29 else "#3a3a3a"


def plot_suite3_heatmap(
    macro: pd.DataFrame,
    sig_lookup: dict,
    out_dir: Path,
    palette_name: str = DEFAULT_PALETTE,
    stem: str = "suite3_cellgemma_heatmap",
):
    out_dir.mkdir(parents=True, exist_ok=True)
    group_palettes = PALETTES[palette_name]
    n_rows = len(METHODS)
    n_cols = len(METRICS)

    # Wide, thin rectangular cells (~0.96 in wide x ~0.35 in tall) with marker logos on left
    fig, ax = plt.subplots(figsize=(9.2, 2.95), dpi=300)

    # Draw coloured rectangular cells (one sequential [0, 1] colour ramp per metric group)
    for col_idx, (m_key, _, group_lbl, vmin, vmax) in enumerate(METRICS):
        cmap = _make_cmap(group_palettes[group_lbl])
        span = vmax - vmin

        for row_idx, (meth_key, _, _, _, _) in enumerate(METHODS):
            y_bot = (n_rows - 1) - row_idx
            mean_v = pd.to_numeric(macro.loc[meth_key, f"{m_key}_mean"], errors="coerce")
            sd_v = pd.to_numeric(macro.loc[meth_key, f"{m_key}_sd"], errors="coerce")

            if not np.isfinite(mean_v):
                face_rgb = (0.945, 0.945, 0.945)
                rect = mpatches.Rectangle(
                    (col_idx, y_bot),
                    1.0,
                    1.0,
                    facecolor=face_rgb,
                    edgecolor="white",
                    linewidth=0.55,
                    zorder=2,
                )
                ax.add_patch(rect)
                ax.text(
                    col_idx + 0.5,
                    y_bot + 0.5,
                    "—",
                    ha="center",
                    va="center",
                    fontsize=8.0,
                    color="#888888",
                    fontweight="normal",
                    zorder=4,
                )
                continue

            # Direct linear mapping on fixed [vmin, vmax] = [0.0, 1.0]
            t = 0.0 if span <= 1e-12 else float(np.clip((float(mean_v) - vmin) / span, 0.0, 1.0))
            face_rgb = cmap(t)
            fg = _text_color_for_rgb(face_rgb)

            rect = mpatches.Rectangle(
                (col_idx, y_bot),
                1.0,
                1.0,
                facecolor=face_rgb,
                edgecolor="white",
                linewidth=0.55,
                zorder=2,
            )
            ax.add_patch(rect)

            # Show stars ONLY when EPPT is significantly better (higher) than this comparator
            sig_badge = ""
            if meth_key != "eppt":
                rec = sig_lookup.get((m_key, meth_key))
                if rec is not None and pd.notna(rec.get("p_value_holm", np.nan)):
                    diff = float(rec.get("mean_difference_ref_minus_comp", np.nan))
                    if np.isfinite(diff) and diff > 0:
                        sig_badge = _stars(float(rec["p_value_holm"]))

            val_str = (
                f"{float(mean_v):.3f} ± {float(sd_v):.3f}"
                if np.isfinite(sd_v)
                else f"{float(mean_v):.3f}"
            )

            # Single-line mean ± SD (+ crisp stars below when significant)
            if sig_badge:
                ax.text(
                    col_idx + 0.5,
                    y_bot + 0.64,
                    val_str,
                    ha="center",
                    va="center",
                    fontsize=7.0,
                    fontweight="normal",
                    color=fg,
                    zorder=4,
                )
                ax.text(
                    col_idx + 0.5,
                    y_bot + 0.22,
                    sig_badge,
                    ha="center",
                    va="center",
                    fontsize=8.8,
                    fontfamily="Arial",
                    fontweight="normal",
                    color=fg,
                    zorder=5,
                )
            else:
                ax.text(
                    col_idx + 0.5,
                    y_bot + 0.50,
                    val_str,
                    ha="center",
                    va="center",
                    fontsize=7.0,
                    fontweight="normal",
                    color=fg,
                    zorder=4,
                )

    # Fine black outer border around the main 5x9 grid
    ax.add_patch(
        mpatches.Rectangle(
            (0.0, 0.0),
            float(n_cols),
            float(n_rows),
            facecolor="none",
            edgecolor="black",
            linewidth=0.6,
            zorder=6,
        )
    )

    # Top group brackets + one clean [0, 1] colour ramp bar underneath each group
    groups = []
    start = 0
    for i in range(1, n_cols + 1):
        if i == n_cols or METRICS[i][2] != METRICS[start][2]:
            groups.append((METRICS[start][2], start, i))
            start = i

    for g_label, g_start, g_end in groups:
        bx0 = g_start + 0.06
        bx1 = g_end - 0.06
        by = n_rows + 1.15
        ax.plot([bx0, bx1], [by, by], color="#222222", linewidth=0.8, clip_on=False)
        ax.plot([bx0, bx0], [by - 0.14, by], color="#222222", linewidth=0.8, clip_on=False)
        ax.plot([bx1, bx1], [by - 0.14, by], color="#222222", linewidth=0.8, clip_on=False)
        ax.text(
            0.5 * (g_start + g_end),
            by + 0.16,
            g_label,
            ha="center",
            va="bottom",
            fontsize=8.0,
            fontweight="bold",
            color="#222222",
            clip_on=False,
        )

        # Single sleek [0, 1] colourbar centered under this group
        g_cmap = _make_cmap(group_palettes[g_label])
        ramp_y = -0.56
        ramp_h = 0.26
        ramp_w = min(1.65, (g_end - g_start) - 0.24)
        ramp_x0 = 0.5 * (g_start + g_end) - 0.5 * ramp_w
        grad = np.linspace(0.0, 1.0, 128).reshape(1, -1)
        ax.imshow(
            grad,
            aspect="auto",
            cmap=g_cmap,
            vmin=0.0,
            vmax=1.0,
            extent=(ramp_x0, ramp_x0 + ramp_w, ramp_y, ramp_y + ramp_h),
            zorder=3,
        )
        ax.add_patch(
            mpatches.Rectangle(
                (ramp_x0, ramp_y),
                ramp_w,
                ramp_h,
                facecolor="none",
                edgecolor="#333333",
                linewidth=0.5,
                zorder=4,
            )
        )
        for frac, tick_lbl in ((0.0, "0.0"), (0.5, "0.5"), (1.0, "1.0")):
            tx = ramp_x0 + frac * ramp_w
            ha = "left" if frac == 0.0 else ("right" if frac == 1.0 else "center")
            ax.text(
                tx,
                ramp_y - 0.12,
                tick_lbl,
                ha=ha,
                va="top",
                fontsize=6.2,
                color="#444444",
                clip_on=False,
            )

    # Column metric labels above top row (regular weight, not bold)
    for col_idx, (_, col_lbl, _, _, _) in enumerate(METRICS):
        ax.text(
            col_idx + 0.5,
            n_rows + 0.16,
            col_lbl,
            ha="center",
            va="bottom",
            fontsize=7.0,
            fontweight="normal",
            color="#111111",
            clip_on=False,
        )

    # Row method logos on left (15-16 pt markers matching the shared manuscript legend)
    for row_idx, (_, _, colour, marker, ms) in enumerate(METHODS):
        y_center = (n_rows - 1) - row_idx + 0.5
        ax.plot(
            -0.27,
            y_center,
            marker=marker,
            markersize=ms,
            markerfacecolor=colour,
            markeredgecolor="white",
            markeredgewidth=0.7,
            linestyle="none",
            clip_on=False,
            zorder=6,
        )

    ax.set_xlim(-0.02, n_cols + 0.02)
    ax.set_ylim(-1.05, n_rows + 1.80)
    ax.set_aspect("auto")
    ax.axis("off")

    fig.suptitle(
        "Suite 3: CellGemma / cell-eval Metrics (D-SPIN LODO, n = 33)",
        fontsize=10.2,
        fontweight="bold",
        x=0.525,
        y=0.97,
    )
    fig.subplots_adjust(left=0.06, right=0.99, top=0.89, bottom=0.04)
    save_fig(fig, out_dir, stem)


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--macro-csv", type=Path, default=DEFAULT_MACRO_CSV)
    parser.add_argument("--sig-csv", type=Path, default=DEFAULT_SIG_CSV)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--palette", choices=sorted(PALETTES), default=DEFAULT_PALETTE)
    parser.add_argument("--stem", default="suite3_cellgemma_heatmap")
    return parser.parse_args()


def main():
    args = parse_args()
    macro = pd.read_csv(args.macro_csv).set_index("method")
    sig_df = pd.read_csv(args.sig_csv)
    sig_lookup = {
        (str(r["metric"]), str(r["comparison_method"])): r.to_dict()
        for _, r in sig_df.iterrows()
    }
    plot_suite3_heatmap(
        macro, sig_lookup, args.output_dir, palette_name=args.palette, stem=args.stem
    )


if __name__ == "__main__":
    main()
