#!/usr/bin/env python3
"""Generate compact, publication-grade graph sets for each of the 3 D-SPIN evaluation suites.

Strictly isolated plotting script for the CellGemma vs EPPT D-SPIN benchmark (n = 33 folds).
Matches the manuscript styling of ``scripts/graph_gen/paper_style.py`` and
``scripts/graph_gen/plot_lodo_sota_comparison.py`` (bold labels, black spines,
white-edged scatter markers with black ± sample SD error bars, boxed top legend,
faint 25/50/75% dashed horizontal gridlines, 300-dpi PNG + vector PDF), designed
to be visibly crisp and compact.

Outputs under ``model_output/baseline_comparison/lodo_sota_comparison/cellgemma_dspin/plots_by_suite/``:
  - ``suite1/``:
      * ``suite1_sota_2k_hvg_compact`` (1x3: Huber, Pearson r, Spearman rho on 2,000 non-floor HVGs)
  - ``suite2/``:
      * ``suite2_eppt_changed_compact`` (1x3: Huber, Pearson r, Spearman rho; Full 21.1k vs PC 14.5k)
      * ``suite2_eppt_changed_21k_only`` (1x3: Full 21.1k |LFC|>1 only, ultra-compact)
  - ``suite3/``:
      * ``suite3_cellgemma_core_1x4`` (1x4 headline: Pearson Δ, DE Spearman LFC, Overlap@100, PR-AUC)
      * ``suite3_cellgemma_deg_1x4`` (1x4 DEGs: DEG20 R², DEG20 Pearson Δ, DEG100 R², DEG100 Pearson Δ)
      * ``suite3_cellgemma_all_3x3`` (3x3 complete overview of all 9 Suite 3 metrics)

Usage::

    .venv/bin/python scripts/graph_gen/plot_cellgemma_3suites_compact.py
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parents[1]
sys.path.insert(0, str(SCRIPT_DIR))

from paper_style import add_ref_gridlines, save_fig, style_axes  # noqa: E402

DEFAULT_CG_DIR = (
    ROOT / "model_output/baseline_comparison/lodo_sota_comparison/cellgemma_dspin"
)
DEFAULT_MACRO_CSV = DEFAULT_CG_DIR / "cellgemma_vs_eppt_3suite_macro_mean_sd.csv"
DEFAULT_SIG_CSV = DEFAULT_CG_DIR / "cellgemma_vs_eppt_3suite_significance_tests.csv"
DEFAULT_OUT_DIR = DEFAULT_CG_DIR / "plots_by_suite"

# Unique colours & markers harmonized with paper_style.py and plot_lodo_sota_with_cellgemma.py
# (deliberately avoids scBalFlow #d9822b and chemCPA #1b9aaa to prevent cross-figure collision)
METHODS = [
    ("eppt", "EPPT", "#440154", "o", 110),
    ("cellgemma_dspin_fit", "CellGemma (D-SPIN fit)", "#c0392b", "H", 115),
    ("cellgemma_tahoe", "CellGemma (Tahoe)", "#2e8b57", "X", 110),
    ("mean_shift_expr", "Mean Shift (Prior)", "#8c564b", "^", 110),
    ("context_mean", "Context Mean", "#3e4989", "D", 95),
    ("no_change", "No Change", "#482878", "s", 100),
]

LOWER_IS_BETTER = {
    "eppt_changed_huber",
    "eppt_pc_changed_huber",
    "huber",
}
CORR_METRICS = {
    "eppt_changed_pearson",
    "eppt_changed_spearman",
    "eppt_pc_changed_pearson",
    "eppt_pc_changed_spearman",
    "pearson",
    "spearman",
    "pearson_delta_all",
    "deg20_wilcox_delta_pearson",
    "deg100_wilcox_delta_pearson",
    "de_spearman_lfc",
}


def _stars(p: float) -> str:
    if not np.isfinite(p) or p >= 0.05:
        return ""
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    return "*"


def _legend_handles(methods_subset) -> list[Line2D]:
    return [
        Line2D(
            [0],
            [0],
            marker=marker,
            color="w",
            markerfacecolor=colour,
            markeredgecolor="white",
            markeredgewidth=0.6,
            markersize=8.4 if marker == "D" else 9.0,
            label=label,
        )
        for _, label, colour, marker, _ in methods_subset
    ]


def _get_sig_result(
    sig_lookup: dict[tuple[str, str], dict],
    metric: str,
    method_key: str,
) -> tuple[str, bool]:
    """Return (stars, eppt_better) for comparator vs EPPT (Holm-adjusted)."""
    if method_key == "eppt":
        return "", True
    rec = sig_lookup.get((metric, method_key))
    if rec is None:
        return "", True
    p_holm = rec.get("p_value_holm", np.nan)
    if not pd.notna(p_holm):
        return "", True
    stars = _stars(float(p_holm))
    if not stars:
        return "", True
    diff = float(rec.get("mean_difference_ref_minus_comp", np.nan))
    eppt_better = (diff < 0) if metric in LOWER_IS_BETTER else (diff > 0)
    return stars, eppt_better


def _place_stacked_stars(
    ax,
    stacks: list[tuple[float, float, list[tuple[str, str]]]],
    y_lo_lim: float,
    y_hi_raw: float,
    ax_height_pt: float,
    star_fontsize: float = 12.0,
    gap_pt: float = 5.5,
    pitch_pt: float = 9.5,
    top_margin_pt: float = 6.0,
):
    """Expand ylim just enough for stacked 12-pt Arial stars and render them."""
    base_span = max(y_hi_raw - y_lo_lim, 0.05)
    y_top_lim = y_hi_raw + 0.08 * base_span

    for _, base_y, entries in stacks:
        if not entries:
            continue
        needed_pt = gap_pt + len(entries) * pitch_pt + top_margin_pt
        frac = min(needed_pt / max(ax_height_pt, 40.0), 0.65)
        req_top = y_lo_lim + (base_y - y_lo_lim) / (1.0 - frac)
        if req_top > y_top_lim:
            y_top_lim = req_top

    ax.set_ylim(y_lo_lim, y_top_lim)
    data_per_pt = (y_top_lim - y_lo_lim) / max(ax_height_pt, 40.0)

    for xp, base_y, entries in stacks:
        if not entries:
            continue
        # Order top-to-bottom matching legend order (left-to-right in METHODS)
        n_e = len(entries)
        for idx, (st, colour) in enumerate(entries):
            row_from_bottom = (n_e - 1) - idx
            y_pos = base_y + (gap_pt + (row_from_bottom + 0.5) * pitch_pt) * data_per_pt
            ax.text(
                xp,
                y_pos,
                st,
                ha="center",
                va="center",
                fontsize=star_fontsize,
                fontfamily="Arial",
                color=colour,
                zorder=5,
            )


def _draw_single_group_panel(
    ax,
    macro: pd.DataFrame,
    sig_lookup: dict,
    metric: str,
    title: str,
    ylabel: str,
    methods_subset,
    y_floor_zero: bool = True,
    add_zero_line: bool = False,
    clamp_ymin: float | None = None,
    show_stars: bool = True,
    ax_height_pt: float = 217.0,
):
    """Draw one single-dataset panel styled to match plot_lodo_sota_comparison.py."""
    active = []
    for entry in methods_subset:
        m_key = entry[0]
        if m_key not in macro.index:
            continue
        if metric in CORR_METRICS and m_key == "no_change":
            continue
        mean_v = pd.to_numeric(macro.loc[m_key, f"{metric}_mean"], errors="coerce")
        if not np.isfinite(mean_v):
            continue
        sd_v = pd.to_numeric(macro.loc[m_key, f"{metric}_sd"], errors="coerce")
        sd_v = float(sd_v) if np.isfinite(sd_v) else 0.0
        active.append((entry, float(mean_v), sd_v))

    xs = np.arange(len(active), dtype=float)
    lows, highs = [], []
    eppt_pos = None
    eppt_colour = "#440154"
    eppt_stars: list[tuple[str, str]] = []
    comp_stacks: list[tuple[float, float, list[tuple[str, str]]]] = []

    for x, ((m_key, _, colour, marker, size), mean_v, sd_v) in zip(xs, active):
        ax.scatter(
            x,
            mean_v,
            s=size,
            marker=marker,
            c=colour,
            edgecolors="white",
            linewidths=0.6,
            alpha=0.95,
            zorder=3,
        )
        ax.errorbar(
            x,
            mean_v,
            yerr=sd_v,
            fmt="none",
            ecolor="#000000",
            elinewidth=1.0,
            capsize=2.5,
            zorder=4,
        )
        lows.append(mean_v - sd_v)
        highs.append(mean_v + sd_v)
        if m_key == "eppt":
            eppt_pos = (x, mean_v + sd_v)
            eppt_colour = colour
        elif show_stars:
            st, eppt_better = _get_sig_result(sig_lookup, metric, m_key)
            if st:
                if eppt_better:
                    eppt_stars.append((st, colour))
                else:
                    comp_stacks.append((x, mean_v + sd_v, [(st, eppt_colour)]))

    y_min_raw = min(lows) if lows else 0.0
    y_max_raw = max(highs) if highs else 1.0
    if y_floor_zero:
        y_lo = 0.0 if y_min_raw >= 0 else y_min_raw
    else:
        y_lo = y_min_raw
    if clamp_ymin is not None:
        y_lo = max(clamp_ymin, y_lo)

    span = max(y_max_raw - y_lo, 0.05)
    if y_floor_zero and y_lo == 0.0:
        # Give a tiny bottom breathing room if any point sits right at 0.0 (e.g. No Change Overlap@100)
        bot_pad = 0.05 * span if any(abs(m) < 1e-9 for _, m, _ in active) else 0.0
    else:
        bot_pad = 0.08 * span
    y_lo_lim = y_lo - bot_pad

    stacks: list[tuple[float, float, list[tuple[str, str]]]] = []
    if show_stars and eppt_pos is not None and eppt_stars:
        stacks.append((eppt_pos[0], eppt_pos[1], eppt_stars))
    if show_stars:
        stacks.extend(comp_stacks)

    if stacks:
        _place_stacked_stars(ax, stacks, y_lo_lim, y_max_raw, ax_height_pt=ax_height_pt)
    else:
        ax.set_ylim(y_lo_lim, y_max_raw + 0.08 * span)

    if add_zero_line and ax.get_ylim()[0] < 0 < ax.get_ylim()[1]:
        ax.axhline(0.0, color="#666666", linestyle=":", linewidth=0.8, alpha=0.65, zorder=1)

    ax.set_xticks([])
    ax.set_xlim(-0.65, len(active) - 0.35)
    ax.set_title(title, fontsize=10.0, fontweight="bold", pad=8)
    ax.set_ylabel(ylabel, fontsize=9.0, fontweight="bold")
    style_axes(ax)
    ax.tick_params(axis="x", which="both", bottom=False, labelbottom=False)
    add_ref_gridlines(ax)


def _draw_two_group_panel(
    ax,
    macro: pd.DataFrame,
    sig_lookup: dict,
    metric_pairs: list[tuple[str, str]],
    title: str,
    ylabel: str,
    methods_subset,
    jitter: float = 0.115,
    show_stars: bool = True,
    ax_height_pt: float = 217.0,
):
    """Draw a 2-group panel (e.g., Full 21.1k vs PC 14.5k), matching SOTA layout."""
    x_positions = np.arange(len(metric_pairs), dtype=float)
    lows, highs = [], []
    stacks: list[tuple[float, float, list[tuple[str, str]]]] = []

    for g_idx, (metric, _) in enumerate(metric_pairs):
        active = []
        for entry in methods_subset:
            m_key = entry[0]
            if m_key not in macro.index:
                continue
            if metric in CORR_METRICS and m_key == "no_change":
                continue
            mean_v = pd.to_numeric(macro.loc[m_key, f"{metric}_mean"], errors="coerce")
            if not np.isfinite(mean_v):
                continue
            sd_v = pd.to_numeric(macro.loc[m_key, f"{metric}_sd"], errors="coerce")
            sd_v = float(sd_v) if np.isfinite(sd_v) else 0.0
            active.append((entry, float(mean_v), sd_v))

        n_a = len(active)
        offsets = np.linspace(-jitter * (n_a - 1) / 2, jitter * (n_a - 1) / 2, n_a) if n_a > 1 else [0.0]
        eppt_pos = None
        eppt_colour = "#440154"
        eppt_stars: list[tuple[str, str]] = []
        comp_stacks: list[tuple[float, float, list[tuple[str, str]]]] = []

        for off, ((m_key, _, colour, marker, size), mean_v, sd_v) in zip(offsets, active):
            xp = x_positions[g_idx] + off
            ax.scatter(
                xp,
                mean_v,
                s=size,
                marker=marker,
                c=colour,
                edgecolors="white",
                linewidths=0.6,
                alpha=0.95,
                zorder=3,
            )
            ax.errorbar(
                xp,
                mean_v,
                yerr=sd_v,
                fmt="none",
                ecolor="#000000",
                elinewidth=1.0,
                capsize=2.5,
                zorder=4,
            )
            lows.append(mean_v - sd_v)
            highs.append(mean_v + sd_v)
            if m_key == "eppt":
                eppt_pos = (xp, mean_v + sd_v)
                eppt_colour = colour
            elif show_stars:
                st, eppt_better = _get_sig_result(sig_lookup, metric, m_key)
                if st:
                    if eppt_better:
                        eppt_stars.append((st, colour))
                    else:
                        comp_stacks.append((xp, mean_v + sd_v, [(st, eppt_colour)]))

        if show_stars and eppt_pos is not None and eppt_stars:
            stacks.append((eppt_pos[0], eppt_pos[1], eppt_stars))
        if show_stars:
            stacks.extend(comp_stacks)

    y_lo_raw = min(lows) if lows else 0.0
    y_hi = max(highs) if highs else 1.0
    span_raw = max(y_hi - min(0.0, y_lo_raw), 0.05)
    y_lo_lim = (y_lo_raw - 0.08 * span_raw) if y_lo_raw < 0.0 else 0.0
    if y_lo_lim < 0.0:
        ax.axhline(0.0, color="#666666", linestyle=":", linewidth=0.8, alpha=0.65, zorder=1)
    if stacks:
        _place_stacked_stars(ax, stacks, y_lo_lim, y_hi, ax_height_pt=ax_height_pt)
    else:
        ax.set_ylim(y_lo_lim, y_hi + 0.08 * span_raw)

    ax.set_xticks(x_positions)
    ax.set_xticklabels([lbl for _, lbl in metric_pairs], fontsize=8.5, fontweight="bold")
    ax.set_xlim(-0.55, len(metric_pairs) - 0.45)
    ax.set_title(title, fontsize=10.0, fontweight="bold", pad=8)
    ax.set_ylabel(ylabel, fontsize=9.0, fontweight="bold")
    style_axes(ax)
    add_ref_gridlines(ax)


def _save_exact_fig(fig, output_dir: Path, stem: str):
    """Save exact figsize canvas as 300-dpi PNG and vector PDF (no tight-crop jitter)."""
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / f"{stem}.png", dpi=300)
    fig.savefig(out / f"{stem}.pdf")
    plt.close(fig)
    print(f"  Saved {out / f'{stem}.png'}")


def plot_suite1(macro: pd.DataFrame, sig_lookup: dict, out_dir: Path):
    s1_dir = out_dir / "suite1"
    s1_dir.mkdir(parents=True, exist_ok=True)
    footnote = (
        "D-SPIN LODO (n = 33 folds, 2,000 non-floor fold-train HVGs, mean ± SD). Coloured stars above a method denote "
        "Holm-adj. significance vs. matching-colour comparator (* p<0.05, ** p<0.01, *** p<0.001)."
    )

    # Exact 14.0 x 4.8 in / 4200 x 1440 px matching SOTA+CellGemma
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.8), dpi=300)
    panels = [
        ("huber", "Huber Loss (↓)", "Huber Loss (mean ± SD)"),
        ("pearson", "Pearson r (↑)", "Pearson r (mean ± SD)"),
        ("spearman", "Spearman ρ (↑)", "Spearman ρ (mean ± SD)"),
    ]
    for ax, (m_key, title, ylabel) in zip(axes, panels):
        _draw_single_group_panel(ax, macro, sig_lookup, m_key, title, ylabel, METHODS, y_floor_zero=True)

    fig.suptitle(
        "Suite 1: SOTA 2,000 Non-Floor HVGs (D-SPIN, n = 33)",
        fontsize=11.5,
        fontweight="bold",
        y=0.965,
    )
    fig.legend(
        handles=_legend_handles(METHODS),
        loc="upper center",
        bbox_to_anchor=(0.52, 0.91),
        fontsize=8.0,
        framealpha=0.95,
        edgecolor="black",
        ncol=len(METHODS),
        columnspacing=0.95,
        handletextpad=0.35,
    )
    fig.text(0.52, 0.022, footnote, ha="center", fontsize=7.8, style="italic", color="#333333")
    fig.subplots_adjust(left=0.06, right=0.985, top=0.77, bottom=0.14, wspace=0.28)
    _save_exact_fig(fig, s1_dir, "suite1_sota_2k_hvg_compact")


def plot_suite2(macro: pd.DataFrame, sig_lookup: dict, out_dir: Path):
    s2_dir = out_dir / "suite2"
    s2_dir.mkdir(parents=True, exist_ok=True)
    footnote = (
        "D-SPIN LODO (n = 33 folds, mean ± SD). Coloured stars above a method denote Holm-adj. "
        "significance vs. matching-colour comparator (* p<0.05, ** p<0.01, *** p<0.001)."
    )

    # 2a) 1x3 Full 21.1k vs PC 14.5k (exact 14.0 x 4.8 in / 4200 x 1440 px matching SOTA+CellGemma)
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.8), dpi=300)
    specs = [
        ([("eppt_changed_huber", "All 21.1k"), ("eppt_pc_changed_huber", "PC 14.5k")], "Huber Loss (↓)", "Huber Loss (mean ± SD)"),
        ([("eppt_changed_pearson", "All 21.1k"), ("eppt_pc_changed_pearson", "PC 14.5k")], "Pearson r (↑)", "Pearson r (mean ± SD)"),
        ([("eppt_changed_spearman", "All 21.1k"), ("eppt_pc_changed_spearman", "PC 14.5k")], "Spearman ρ (↑)", "Spearman ρ (mean ± SD)"),
    ]
    for ax, (mpairs, title, ylabel) in zip(axes, specs):
        _draw_two_group_panel(ax, macro, sig_lookup, mpairs, title, ylabel, METHODS)

    fig.suptitle(
        "Suite 2: EPPT Full-Gene Changed Tail (|true LFC| > 1)",
        fontsize=11.5,
        fontweight="bold",
        y=0.965,
    )
    fig.legend(
        handles=_legend_handles(METHODS),
        loc="upper center",
        bbox_to_anchor=(0.52, 0.91),
        fontsize=8.0,
        framealpha=0.95,
        edgecolor="black",
        ncol=len(METHODS),
        columnspacing=0.95,
        handletextpad=0.35,
    )
    fig.text(0.52, 0.022, footnote, ha="center", fontsize=7.8, style="italic", color="#333333")
    fig.subplots_adjust(left=0.06, right=0.985, top=0.77, bottom=0.14, wspace=0.28)
    _save_exact_fig(fig, s2_dir, "suite2_eppt_changed_compact")

    # 2b) 1x3 Full 21.1k |LFC| > 1 only (exact 14.0 x 4.8 in / 4200 x 1440 px)
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.8), dpi=300)
    panels_21k = [
        ("eppt_changed_huber", "Huber Loss (↓)", "Huber Loss (mean ± SD)"),
        ("eppt_changed_pearson", "Pearson r (↑)", "Pearson r (mean ± SD)"),
        ("eppt_changed_spearman", "Spearman ρ (↑)", "Spearman ρ (mean ± SD)"),
    ]
    for ax, (m_key, title, ylabel) in zip(axes, panels_21k):
        _draw_single_group_panel(ax, macro, sig_lookup, m_key, title, ylabel, METHODS, y_floor_zero=True)

    fig.suptitle(
        "Suite 2: EPPT Full-Gene Changed Tail (21,145 Genes, |LFC| > 1)",
        fontsize=11.5,
        fontweight="bold",
        y=0.965,
    )
    fig.legend(
        handles=_legend_handles(METHODS),
        loc="upper center",
        bbox_to_anchor=(0.52, 0.91),
        fontsize=8.0,
        framealpha=0.95,
        edgecolor="black",
        ncol=len(METHODS),
        columnspacing=0.95,
        handletextpad=0.35,
    )
    fig.text(0.52, 0.022, footnote, ha="center", fontsize=7.8, style="italic", color="#333333")
    fig.subplots_adjust(left=0.06, right=0.985, top=0.77, bottom=0.14, wspace=0.28)
    _save_exact_fig(fig, s2_dir, "suite2_eppt_changed_21k_only")


def plot_suite3(macro: pd.DataFrame, sig_lookup: dict, out_dir: Path):
    s3_dir = out_dir / "suite3"
    s3_dir.mkdir(parents=True, exist_ok=True)
    # Exclude context_mean (N/A in Suite 3) from Suite 3 legend
    s3_methods = [m for m in METHODS if m[0] != "context_mean"]
    footnote_core = (
        "D-SPIN LODO (n = 33 folds, 14.5k PC genes, raw log1p shifts, mean ± SD). Coloured stars above a method denote "
        "Holm-adj. significance vs. matching-colour comparator (* p<0.05, ** p<0.01, *** p<0.001)."
    )
    footnote = footnote_core

    # 3a) 1x4 Headline Strip (exact 14.0 x 4.8 in / 4200 x 1440 px)
    fig, axes = plt.subplots(1, 4, figsize=(14.0, 4.8), dpi=300)
    core_panels = [
        ("pearson_delta_all", "Pearson Δ (14.5k) ↑", "Pearson Δ", False, True, None),
        ("de_spearman_lfc", "DE Spearman LFC ↑", "Spearman ρ", False, True, None),
        ("overlap_at_100", "Overlap @ 100 ↑", "Overlap Fraction", True, False, None),
        ("de_pr_auc", "DE PR-AUC ↑", "PR-AUC", True, False, None),
    ]
    for ax, (m_key, title, ylabel, y0, zline, cmin) in zip(axes, core_panels):
        _draw_single_group_panel(
            ax, macro, sig_lookup, m_key, title, ylabel, s3_methods,
            y_floor_zero=y0, add_zero_line=zline, clamp_ymin=cmin
        )

    fig.suptitle(
        "Suite 3: CellGemma / cell-eval Core Metrics (14.5k PC, D-SPIN n = 33)",
        fontsize=11.5,
        fontweight="bold",
        y=0.965,
    )
    fig.legend(
        handles=_legend_handles(s3_methods),
        loc="upper center",
        bbox_to_anchor=(0.52, 0.91),
        fontsize=8.0,
        framealpha=0.95,
        edgecolor="black",
        ncol=len(s3_methods),
        columnspacing=1.0,
        handletextpad=0.35,
    )
    fig.text(0.52, 0.022, footnote_core, ha="center", fontsize=7.8, style="italic", color="#333333")
    fig.subplots_adjust(left=0.06, right=0.985, top=0.77, bottom=0.14, wspace=0.30)
    _save_exact_fig(fig, s3_dir, "suite3_cellgemma_core_1x4")

    # 3b) 1x4 Wilcoxon DEG20 / DEG100 Strip (exact 14.0 x 4.8 in / 4200 x 1440 px)
    fig, axes = plt.subplots(1, 4, figsize=(14.0, 4.8), dpi=300)
    deg_panels = [
        ("deg20_wilcox_expr_r2", "DEG20 Expr R² ↑", "R²", False, True, -0.5),
        ("deg20_wilcox_delta_pearson", "DEG20 Pearson Δ ↑", "Pearson Δ", False, True, None),
        ("deg100_wilcox_expr_r2", "DEG100 Expr R² ↑", "R²", False, False, 0.65),
        ("deg100_wilcox_delta_pearson", "DEG100 Pearson Δ ↑", "Pearson Δ", False, True, None),
    ]
    for ax, (m_key, title, ylabel, y0, zline, cmin) in zip(axes, deg_panels):
        _draw_single_group_panel(
            ax, macro, sig_lookup, m_key, title, ylabel, s3_methods,
            y_floor_zero=y0, add_zero_line=zline, clamp_ymin=cmin
        )

    fig.suptitle(
        "Suite 3: CellGemma / cell-eval Wilcoxon DEG20 & DEG100 (D-SPIN n = 33)",
        fontsize=11.5,
        fontweight="bold",
        y=0.965,
    )
    fig.legend(
        handles=_legend_handles(s3_methods),
        loc="upper center",
        bbox_to_anchor=(0.52, 0.91),
        fontsize=8.0,
        framealpha=0.95,
        edgecolor="black",
        ncol=len(s3_methods),
        columnspacing=1.0,
        handletextpad=0.35,
    )
    fig.text(0.52, 0.022, footnote, ha="center", fontsize=7.8, style="italic", color="#333333")
    fig.subplots_adjust(left=0.06, right=0.985, top=0.77, bottom=0.14, wspace=0.30)
    _save_exact_fig(fig, s3_dir, "suite3_cellgemma_deg_1x4")

    # 3c) Complete 3x3 Overview of All 9 Suite 3 Metrics (exact 14.0 x 11.2 in / 4200 x 3360 px)
    fig, axes = plt.subplots(3, 3, figsize=(14.0, 11.2), dpi=300)
    all9 = [
        ("pearson_delta_all", "Pearson Δ (14.5k) ↑", "Pearson Δ", False, True, None),
        ("deg20_wilcox_delta_pearson", "DEG20 Pearson Δ ↑", "Pearson Δ", False, True, None),
        ("deg100_wilcox_delta_pearson", "DEG100 Pearson Δ ↑", "Pearson Δ", False, True, None),
        ("de_spearman_lfc", "DE Spearman LFC ↑", "Spearman ρ", False, True, None),
        ("deg20_wilcox_expr_r2", "DEG20 Expr R² ↑", "R²", False, True, -0.5),
        ("deg100_wilcox_expr_r2", "DEG100 Expr R² ↑", "R²", False, False, 0.65),
        ("overlap_at_100", "Overlap @ 100 ↑", "Overlap Fraction", True, False, None),
        ("de_pr_auc", "DE PR-AUC ↑", "PR-AUC", True, False, None),
        ("de_roc_auc", "DE ROC-AUC ↑", "ROC-AUC", False, False, 0.45),
    ]
    for ax, (m_key, title, ylabel, y0, zline, cmin) in zip(axes.flat, all9):
        _draw_single_group_panel(
            ax, macro, sig_lookup, m_key, title, ylabel, s3_methods,
            y_floor_zero=y0, add_zero_line=zline, clamp_ymin=cmin, ax_height_pt=184.0
        )

    fig.suptitle(
        "Suite 3: Complete CellGemma / cell-eval Suite (14.5k PC, D-SPIN n = 33)",
        fontsize=12.0,
        fontweight="bold",
        y=0.978,
    )
    fig.legend(
        handles=_legend_handles(s3_methods),
        loc="upper center",
        bbox_to_anchor=(0.52, 0.948),
        fontsize=8.2,
        framealpha=0.95,
        edgecolor="black",
        ncol=len(s3_methods),
        columnspacing=1.0,
        handletextpad=0.35,
    )
    fig.text(0.52, 0.015, footnote, ha="center", fontsize=8.0, style="italic", color="#333333")
    fig.subplots_adjust(left=0.06, right=0.985, top=0.89, bottom=0.06, wspace=0.28, hspace=0.32)
    _save_exact_fig(fig, s3_dir, "suite3_cellgemma_all_3x3")


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--macro-csv", type=Path, default=DEFAULT_MACRO_CSV)
    parser.add_argument("--sig-csv", type=Path, default=DEFAULT_SIG_CSV)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUT_DIR)
    return parser.parse_args()


def main():
    args = parse_args()
    macro = pd.read_csv(args.macro_csv).set_index("method")
    sig_df = pd.read_csv(args.sig_csv)
    sig_lookup = {
        (str(r["metric"]), str(r["comparison_method"])): r.to_dict()
        for _, r in sig_df.iterrows()
    }

    plot_suite1(macro, sig_lookup, args.output_dir)
    plot_suite2(macro, sig_lookup, args.output_dir)
    plot_suite3(macro, sig_lookup, args.output_dir)
    print(f"\nAll compact per-suite figures saved under {args.output_dir}")


if __name__ == "__main__":
    main()
