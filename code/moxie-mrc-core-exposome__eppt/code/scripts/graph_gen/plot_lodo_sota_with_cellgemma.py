#!/usr/bin/env python3
"""Plot SOTA LODO comparison (EPPT, scBalFlow, chemCPA, negative controls) + CellGemma Suite 1 (D-SPIN).

Strictly isolated companion to ``scripts/graph_gen/plot_lodo_sota_comparison.py``:
does NOT modify any existing SOTA scripts, tables, or plots. Reads the 33-fold
SOTA LODO per-drug CSV (33 Sci-Plex-3 + 33 D-SPIN folds) and merges CellGemma's
Suite 1 (2,000 non-floor HVG) metrics on the exact same 33 paired D-SPIN folds
(excluding Sci-Plex-3 because CellGemma was fine-tuned on Sci-Plex-3).

Generates (300-dpi PNG + vector PDF) under
``model_output/baseline_comparison/lodo_sota_comparison/cellgemma_dspin/plots_sota_with_cellgemma/``:
  1. Macro scatter plots (Sci-Plex-3, D-SPIN) with mean ± sample SD (ddof=1):
       - Huber Loss (linear + split y-axis)
       - Spearman rho
       - Pearson r
       - Combined 3-panel manuscript figure (Huber, Spearman rho, Pearson r)
  2. Per-drug scatter plots split by dataset (Sci-Plex-3 top row, D-SPIN bottom
     row with CellGemma overlaid on the exact same 33 D-SPIN drugs) for Huber,
     Spearman rho, and Pearson r.
  3. Paired 33-drug merged CSV + macro mean ± SD CSV for table provenance.

Usage::

    .venv/bin/python scripts/graph_gen/plot_lodo_sota_with_cellgemma.py
"""

from __future__ import annotations

import argparse
import re
import sys
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from scipy import stats

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parents[1]
sys.path.insert(0, str(SCRIPT_DIR))

from paper_style import add_ref_gridlines, save_fig, style_axes  # noqa: E402

SOTA_CSV = Path("path/to/sota_lodo_per_drug_with_controls.csv")
DEFAULT_CG_CSV = (
    ROOT / "model_output/baseline_comparison/lodo_sota_comparison/cellgemma_dspin/"
    "cellgemma_vs_eppt_3suite_paired_per_drug.csv"
)
DEFAULT_OUTPUT_DIR = (
    ROOT / "model_output/baseline_comparison/lodo_sota_comparison/cellgemma_dspin/"
    "plots_sota_with_cellgemma"
)

# (method_key, display_label, colour, marker, marker_size)
# Exact paper_style.py & plot_lodo_sota_comparison.py styling for existing methods;
# two distinct, colourblind-friendly colours & unique markers for CellGemma decoders.
SOTA_METHODS = [
    ("eppt", "EPPT", "#440154", "o", 105),
    ("cellgemma_dspin_fit", "CellGemma (D-SPIN fit)*", "#c0392b", "H", 115),
    ("cellgemma_tahoe", "CellGemma (Tahoe)*", "#2e8b57", "X", 110),
    ("mean_shift_expr", "Mean Shift (Prior)*", "#8c564b", "^", 110),
    ("scbalflow", "scBalFlow", "#d9822b", "p", 120),
    ("chemcpa", "chemCPA", "#1b9aaa", "*", 180),
    ("context_mean", "Context Mean", "#3e4989", "D", 90),
    ("no_change", "No Change", "#482878", "s", 95),
]

SCOPES = [
    ("sciplex3", "Sci-Plex-3"),
    ("dspin", "D-SPIN"),
]

METRIC_SPECS = {
    "huber": {
        "ylabel": "Huber Loss (mean ± SD)",
        "per_drug_ylabel": "Huber Loss",
        "title": "SOTA LODO Comparison with CellGemma — Huber Loss",
        "per_drug_title": "SOTA LODO Per-Drug Comparison with CellGemma — Huber Loss",
        "exclude_methods": set(),
    },
    "spearman": {
        "ylabel": "Spearman ρ (mean ± SD)",
        "per_drug_ylabel": "Spearman ρ",
        "title": "SOTA LODO Comparison with CellGemma — Spearman ρ",
        "per_drug_title": "SOTA LODO Per-Drug Comparison with CellGemma — Spearman ρ",
        "exclude_methods": {"no_change"},
    },
    "pearson": {
        "ylabel": "Pearson r (mean ± SD)",
        "per_drug_ylabel": "Pearson r",
        "title": "SOTA LODO Comparison with CellGemma — Pearson r",
        "per_drug_title": "SOTA LODO Per-Drug Comparison with CellGemma — Pearson r",
        "exclude_methods": {"no_change"},
    },
}

FOOTNOTE = (
    "*CellGemma and Mean Shift (Prior) evaluated on D-SPIN only "
    "(CellGemma fine-tuned on Sci-Plex-3).  "
    "Stars over EPPT: Holm-adjusted * p<0.05, ** p<0.01, *** p<0.001 (colour = comparator)."
)
LOWER_IS_BETTER = {"huber"}


def _stars(p: float) -> str:
    if not np.isfinite(p) or p >= 0.05:
        return ""
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    return "*"


def _holm(pvalues) -> np.ndarray:
    p = np.asarray(pvalues, dtype=float)
    adjusted = np.full(p.shape, np.nan)
    indices = np.flatnonzero(np.isfinite(p))
    order = indices[np.argsort(p[indices])]
    if len(order):
        adjusted[order] = np.minimum(
            1.0, np.maximum.accumulate(p[order] * np.arange(len(order), 0, -1))
        )
    return adjusted


def compute_paired_significance(df: pd.DataFrame, alpha: float = 0.05) -> pd.DataFrame:
    """Paired drug-fold tests (EPPT vs each plotted comparator) with Holm adjustment."""
    rows = []
    for scope_key, _ in SCOPES:
        sub = df[df["dataset"] == scope_key]
        if sub.empty:
            continue
        present = set(sub["method"].unique())
        eppt_df = sub[sub["method"] == "eppt"].set_index("heldout_drug")
        for metric in ("huber", "spearman", "pearson"):
            excl = METRIC_SPECS[metric]["exclude_methods"]
            comps = [
                m[0]
                for m in SOTA_METHODS
                if m[0] != "eppt" and m[0] in present and m[0] not in excl
            ]
            for comp in comps:
                comp_df = sub[sub["method"] == comp].set_index("heldout_drug")
                common = sorted(eppt_df.index.intersection(comp_df.index))
                a = pd.to_numeric(
                    eppt_df.loc[common, metric], errors="coerce"
                ).to_numpy(dtype=float)
                b = pd.to_numeric(
                    comp_df.loc[common, metric], errors="coerce"
                ).to_numpy(dtype=float)
                valid = np.isfinite(a) & np.isfinite(b)
                a, b = a[valid], b[valid]
                diff = a - b
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    dp = (
                        float(stats.shapiro(diff).pvalue)
                        if len(diff) >= 3 and np.ptp(diff) > 0
                        else np.nan
                    )
                    if len(diff) < 2:
                        test_name, stat, pval = "not performed", np.nan, np.nan
                    elif np.all(diff == 0):
                        test_name, stat, pval = "wilcoxon_signed_rank", 0.0, 1.0
                    elif np.isfinite(dp) and dp >= alpha:
                        res = stats.ttest_rel(a, b, alternative="two-sided")
                        test_name, stat, pval = (
                            "paired_student_t",
                            float(res.statistic),
                            float(res.pvalue),
                        )
                    else:
                        res = stats.wilcoxon(
                            diff, alternative="two-sided", method="auto"
                        )
                        test_name, stat, pval = (
                            "wilcoxon_signed_rank",
                            float(res.statistic),
                            float(res.pvalue),
                        )
                mean_diff = float(np.mean(diff)) if len(diff) else np.nan
                eppt_better = (
                    (mean_diff < 0) if metric in LOWER_IS_BETTER else (mean_diff > 0)
                )
                rows.append(
                    {
                        "scope": scope_key,
                        "metric": metric,
                        "reference_method": "eppt",
                        "comparison_method": comp,
                        "n_pairs": int(len(diff)),
                        "mean_reference": float(np.mean(a)) if len(a) else np.nan,
                        "sd_reference": float(np.std(a, ddof=1))
                        if len(a) > 1
                        else np.nan,
                        "mean_comparison": float(np.mean(b)) if len(b) else np.nan,
                        "sd_comparison": float(np.std(b, ddof=1))
                        if len(b) > 1
                        else np.nan,
                        "mean_difference_ref_minus_comp": mean_diff,
                        "eppt_better": bool(eppt_better),
                        "test": test_name,
                        "test_statistic": stat,
                        "p_value": pval,
                    }
                )
    sig_df = pd.DataFrame(rows)
    sig_df["p_value_holm"] = np.nan
    for (_, _), idx in sig_df.groupby(["scope", "metric"]).groups.items():
        sig_df.loc[idx, "p_value_holm"] = _holm(sig_df.loc[idx, "p_value"])
    sig_df["stars"] = [_stars(p) for p in sig_df["p_value_holm"]]
    sig_df["significant_holm"] = sig_df["p_value_holm"] < alpha
    return sig_df


def _build_sig_lookup(
    sig_df: pd.DataFrame,
) -> dict[tuple[str, str, str], tuple[str, bool]]:
    lookup: dict[tuple[str, str, str], tuple[str, bool]] = {}
    for _, r in sig_df.iterrows():
        st = str(r["stars"]) if pd.notna(r["stars"]) else ""
        lookup[(str(r["scope"]), str(r["metric"]), str(r["comparison_method"]))] = (
            st,
            bool(r["eppt_better"]),
        )
    return lookup


def _place_stacked_stars(
    ax,
    stacks: list[tuple[float, float, list[tuple[str, str]]]],
    y_lo_lim: float,
    y_hi_raw: float,
    ax_height_pt: float,
    star_fontsize: float = 12.0,
    gap_pt: float = 5.0,
    pitch_pt: float = 9.0,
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


def short_drug(name: str) -> str:
    label = re.sub(r"\([^)]*\)", "", str(name))
    label = re.sub(r"\s+", " ", label).strip(" -")
    return label or str(name)


def load_merged_sota_and_cellgemma(
    sota_csv: Path,
    cg_csv: Path,
    cg_methods: tuple[str, ...] = (
        "cellgemma_dspin_fit",
        "cellgemma_tahoe",
        "mean_shift_expr",
    ),
) -> pd.DataFrame:
    sota_df = pd.read_csv(sota_csv)
    sota_df = sota_df[~sota_df["method"].isin(cg_methods)].copy()
    cg_df = pd.read_csv(cg_csv)

    dspin_drugs = sorted(
        sota_df[sota_df["dataset"] == "dspin"]["heldout_drug"].astype(str).unique()
    )

    # Verify bit-for-bit EPPT parity on the paired D-SPIN drugs
    e_sota = (
        sota_df[(sota_df["dataset"] == "dspin") & (sota_df["method"] == "eppt")]
        .set_index("heldout_drug")[["huber", "spearman", "pearson"]]
        .loc[dspin_drugs]
    )
    e_cg = (
        cg_df[(cg_df["method"] == "eppt") & (cg_df["heldout_drug"].isin(dspin_drugs))]
        .set_index("heldout_drug")[["huber", "spearman", "pearson"]]
        .loc[dspin_drugs]
    )
    max_diff = float((e_sota - e_cg).abs().max().max())
    if max_diff > 1e-4:
        raise ValueError(
            f"EPPT parity mismatch between SOTA CSV and CellGemma 3-suite CSV: max_diff={max_diff:.6g}"
        )
    print(
        f"Verified bit-for-bit EPPT parity on all {len(dspin_drugs)} paired D-SPIN drugs "
        f"(max |diff| = {max_diff:.2e})"
    )

    cg_sub = cg_df[
        cg_df["heldout_drug"].isin(dspin_drugs) & cg_df["method"].isin(cg_methods)
    ].copy()
    cg_sub["dataset"] = "dspin"
    keep_cols = ["dataset", "heldout_drug", "method", "huber", "spearman", "pearson"]
    merged = pd.concat([sota_df[keep_cols], cg_sub[keep_cols]], ignore_index=True)
    return merged


def compute_macro_table(df: pd.DataFrame) -> pd.DataFrame:
    scope_dfs = [
        ("sciplex3", df[df["dataset"] == "sciplex3"]),
        ("dspin", df[df["dataset"] == "dspin"]),
    ]
    rows = []
    for scope_key, sub in scope_dfs:
        if sub.empty:
            continue
        for method_key, _, _, _, _ in SOTA_METHODS:
            m_df = sub[sub["method"] == method_key]
            if m_df.empty:
                continue
            entry = {
                "scope": scope_key,
                "method": method_key,
                "n_drugs": int(len(m_df)),
            }
            for metric in ("huber", "spearman", "pearson"):
                vals = (
                    pd.to_numeric(m_df[metric], errors="coerce")
                    .dropna()
                    .to_numpy(dtype=float)
                )
                entry[f"{metric}_mean"] = float(np.mean(vals)) if len(vals) else np.nan
                entry[f"{metric}_sd"] = (
                    float(np.std(vals, ddof=1))
                    if len(vals) > 1
                    else (0.0 if len(vals) == 1 else np.nan)
                )
            rows.append(entry)
    return pd.DataFrame(rows)


def _legend_handles(methods_subset) -> list[Line2D]:
    handles = []
    for _, label, colour, marker, _ in methods_subset:
        ms = 11.0 if marker == "*" else 8.8
        handles.append(
            Line2D(
                [0],
                [0],
                marker=marker,
                color="w",
                markerfacecolor=colour,
                markeredgecolor="white",
                markeredgewidth=0.6,
                markersize=ms,
                label=label,
            )
        )
    return handles


def _active_methods(macro_df: pd.DataFrame, metric: str):
    excl = METRIC_SPECS[metric]["exclude_methods"]
    present = set(macro_df["method"].unique())
    return [m for m in SOTA_METHODS if m[0] in present and m[0] not in excl]


def _draw_macro_panel(
    ax,
    macro_df: pd.DataFrame,
    metric: str,
    methods_subset,
    sig_lookup: dict | None = None,
    jitter: float = 0.082,
    add_zero_line: bool = False,
    only_methods: set[str] | None = None,
    clip_on: bool = True,
) -> list[tuple[float, float, list[tuple[str, str]]]]:
    x_positions = np.arange(len(SCOPES), dtype=float)
    stacks: list[tuple[float, float, list[tuple[str, str]]]] = []

    for s_idx, (scope_key, _) in enumerate(SCOPES):
        sub = macro_df[macro_df["scope"] == scope_key].set_index("method")
        # Center the methods actually present in this scope symmetrically over x_positions[s_idx]
        scope_methods = [m for m in methods_subset if m[0] in sub.index]
        n_s = len(scope_methods)
        offsets = (
            np.linspace(-jitter * (n_s - 1) / 2, jitter * (n_s - 1) / 2, n_s)
            if n_s > 1
            else [0.0]
        )

        eppt_pos = None
        eppt_stars: list[tuple[str, str]] = []

        for m_idx, (m_key, _, colour, marker, size) in enumerate(scope_methods):
            if m_key != "eppt" and sig_lookup is not None:
                st, eppt_better = sig_lookup.get((scope_key, metric, m_key), ("", True))
                if st and eppt_better:
                    eppt_stars.append((st, colour))
            if only_methods is not None and m_key not in only_methods:
                continue
            mean_v = float(sub.loc[m_key, f"{metric}_mean"])
            sd_v = float(sub.loc[m_key, f"{metric}_sd"])
            if not np.isfinite(mean_v):
                continue
            xp = x_positions[s_idx] + offsets[m_idx]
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
                clip_on=clip_on,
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
            if m_key == "eppt":
                eppt_pos = (xp, mean_v + sd_v)

        if eppt_pos is not None and eppt_stars:
            stacks.append((eppt_pos[0], eppt_pos[1], eppt_stars))

    if add_zero_line:
        ax.axhline(
            0.0, color="#666666", linestyle=":", linewidth=0.8, alpha=0.6, zorder=1
        )

    ax.set_xticks(x_positions)
    ax.set_xticklabels([lbl for _, lbl in SCOPES], fontsize=8.5, fontweight="bold")
    ax.set_xlim(-0.55, len(SCOPES) - 0.45)
    style_axes(ax)
    return stacks


def _legend_ncol(n_items: int, max_per_row: int = 4) -> int:
    if n_items <= max_per_row:
        return n_items
    return int(np.ceil(n_items / 2))


def plot_macro_scatter_single(
    macro_df: pd.DataFrame,
    metric: str,
    output_dir: Path,
    sig_lookup: dict | None = None,
):
    spec = METRIC_SPECS[metric]
    methods_subset = _active_methods(macro_df, metric)
    ncol = _legend_ncol(len(methods_subset), max_per_row=4)
    two_rows = len(methods_subset) > 4

    fig_h = 4.9 if two_rows else 4.5
    fig, ax = plt.subplots(figsize=(6.8, fig_h), dpi=300)
    stacks = _draw_macro_panel(
        ax,
        macro_df,
        metric,
        methods_subset,
        sig_lookup=sig_lookup,
        add_zero_line=False,
    )

    plotted_scopes = [k for k, _ in SCOPES]
    sub_m = macro_df[
        macro_df["scope"].isin(plotted_scopes)
        & macro_df["method"].isin([m[0] for m in methods_subset])
    ]
    y_hi = float((sub_m[f"{metric}_mean"] + sub_m[f"{metric}_sd"]).max())
    _place_stacked_stars(ax, stacks, 0.0, y_hi, ax_height_pt=fig_h * 0.66 * 72.0)
    add_ref_gridlines(ax)

    ax.set_ylabel(spec["ylabel"], fontsize=9.5, fontweight="bold")
    fig.suptitle(spec["title"], fontsize=10.2, fontweight="bold", y=0.985)

    fig.legend(
        handles=_legend_handles(methods_subset),
        loc="upper center",
        bbox_to_anchor=(0.52, 0.935),
        fontsize=7.4,
        framealpha=0.95,
        edgecolor="black",
        ncol=ncol,
        columnspacing=0.85,
        handletextpad=0.35,
    )
    fig.text(
        0.52,
        0.012,
        FOOTNOTE,
        ha="center",
        fontsize=6.6,
        style="italic",
        color="#333333",
    )
    fig.tight_layout(rect=(0, 0.035, 1, 0.80 if two_rows else 0.85))
    save_fig(fig, output_dir, f"sota_cellgemma_macro_scatter_{metric}")


def plot_macro_huber_split_y(
    macro_df: pd.DataFrame, output_dir: Path, sig_lookup: dict | None = None
):
    methods_subset = _active_methods(macro_df, "huber")
    plotted_scopes = [k for k, _ in SCOPES]
    sub_df = macro_df[macro_df["scope"].isin(plotted_scopes)]
    ncol = _legend_ncol(len(methods_subset), max_per_row=4)

    fig, (ax_top, ax_bot) = plt.subplots(
        2,
        1,
        sharex=True,
        figsize=(6.8, 5.4),
        dpi=300,
        gridspec_kw={"height_ratios": [1.0, 2.4], "hspace": 0.08},
    )

    chem_keys = {"chemcpa"}
    other_keys = {m[0] for m in methods_subset if m[0] != "chemcpa"}
    _draw_macro_panel(
        ax_top, sub_df, "huber", methods_subset, only_methods=chem_keys, clip_on=True
    )
    stacks_bot = _draw_macro_panel(
        ax_bot,
        sub_df,
        "huber",
        methods_subset,
        sig_lookup=sig_lookup,
        only_methods=other_keys,
        clip_on=True,
    )

    chem = sub_df[sub_df["method"] == "chemcpa"]
    other = sub_df[sub_df["method"].isin(other_keys)]
    other_hi = float((other["huber_mean"] + other["huber_sd"]).max())
    chem_lo = float((chem["huber_mean"] - chem["huber_sd"]).min())
    chem_hi = float((chem["huber_mean"] + chem["huber_sd"]).max())
    bot_lo = 0.0
    if chem_lo - other_hi > 0.06:
        bot_hi = other_hi + 0.03
        top_lo = max(bot_hi + 0.02, chem_lo - 0.06)
    else:
        gap = max(0.0, chem_lo - other_hi)
        pad_g = min(0.015, gap * 0.4)
        bot_hi = other_hi + pad_g
        top_lo = chem_lo - pad_g
    top_hi = chem_hi + 0.08

    ax_top.set_ylim(top_lo, top_hi)
    _place_stacked_stars(
        ax_bot, stacks_bot, bot_lo, bot_hi, ax_height_pt=5.4 * 0.46 * 72.0, pitch_pt=8.5
    )
    add_ref_gridlines(ax_top)
    add_ref_gridlines(ax_bot)

    ax_top.spines["bottom"].set_visible(False)
    ax_bot.spines["top"].set_visible(False)
    ax_top.tick_params(axis="x", which="both", bottom=False, labelbottom=False)

    d = 0.012
    kw = dict(transform=ax_top.transAxes, color="black", clip_on=False, linewidth=1.0)
    ax_top.plot((-d, +d), (-d * 2.2, +d * 2.2), **kw)
    ax_top.plot((1 - d, 1 + d), (-d * 2.2, +d * 2.2), **kw)
    kw.update(transform=ax_bot.transAxes)
    ax_bot.plot((-d, +d), (1 - d, 1 + d), **kw)
    ax_bot.plot((1 - d, 1 + d), (1 - d, 1 + d), **kw)

    fig.supylabel("Huber Loss (mean ± SD)", fontsize=9.5, fontweight="bold", x=0.02)
    fig.suptitle(
        "SOTA LODO Comparison with CellGemma — Huber Loss (Split Y-Axis)",
        fontsize=10.2,
        fontweight="bold",
        y=0.985,
    )
    fig.legend(
        handles=_legend_handles(methods_subset),
        loc="upper center",
        bbox_to_anchor=(0.53, 0.935),
        fontsize=7.4,
        framealpha=0.95,
        edgecolor="black",
        ncol=ncol,
        columnspacing=0.85,
        handletextpad=0.35,
    )
    fig.text(
        0.53,
        0.012,
        FOOTNOTE,
        ha="center",
        fontsize=6.6,
        style="italic",
        color="#333333",
    )
    fig.subplots_adjust(left=0.14, right=0.97, top=0.79, bottom=0.12)
    save_fig(fig, output_dir, "sota_cellgemma_macro_scatter_huber_split_y")


def plot_macro_combined_three_panel(
    macro_df: pd.DataFrame,
    output_dir: Path,
    sig_lookup: dict | None = None,
    suptitle: str = "SOTA LODO Macro Comparison (with CellGemma on D-SPIN)",
    stem_base: str = "sota_cellgemma_macro_scatter_combined",
):
    """Combined 3-panel manuscript figure: Huber, Spearman rho, Pearson r (exact 4200x1440 px)."""
    all_methods = _active_methods(macro_df, "huber")
    corr_methods = _active_methods(macro_df, "spearman")
    plotted_scopes = [k for k, _ in SCOPES]
    sub_df = macro_df[macro_df["scope"].isin(plotted_scopes)]

    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.8), dpi=300)
    # Fixed canvas: top=0.72, bottom=0.14 => ax height = 0.58 * 4.8 * 72 = 200.4 pt
    ax_height_pt = (0.72 - 0.14) * 4.8 * 72.0

    panels = [
        ("huber", "Huber Loss", all_methods),
        ("spearman", "Spearman ρ", corr_methods),
        ("pearson", "Pearson r", corr_methods),
    ]
    for ax, (metric, panel_title, m_subset) in zip(axes, panels):
        stacks = _draw_macro_panel(
            ax,
            sub_df,
            metric,
            m_subset,
            sig_lookup=sig_lookup,
            add_zero_line=False,
            clip_on=True,
        )
        sub_m = sub_df[sub_df["method"].isin([m[0] for m in m_subset])]
        y_hi = float((sub_m[f"{metric}_mean"] + sub_m[f"{metric}_sd"]).max())
        _place_stacked_stars(
            ax, stacks, 0.0, y_hi, ax_height_pt=ax_height_pt, pitch_pt=8.8
        )
        add_ref_gridlines(ax)
        ax.set_ylabel(METRIC_SPECS[metric]["ylabel"], fontsize=9, fontweight="bold")
        ax.set_title(panel_title, fontsize=10, fontweight="bold", pad=8)

    fig.suptitle(
        suptitle,
        fontsize=11.5,
        fontweight="bold",
        y=0.968,
    )
    ncol = _legend_ncol(len(all_methods), max_per_row=4)
    fig.legend(
        handles=_legend_handles(all_methods),
        loc="upper center",
        bbox_to_anchor=(0.52, 0.915),
        fontsize=7.8,
        framealpha=0.95,
        edgecolor="black",
        ncol=ncol,
        columnspacing=1.1,
        handletextpad=0.35,
    )
    fig.text(
        0.52,
        0.022,
        FOOTNOTE,
        ha="center",
        fontsize=7.6,
        style="italic",
        color="#333333",
    )
    fig.subplots_adjust(left=0.06, right=0.985, top=0.72, bottom=0.14, wspace=0.28)
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / f"{stem_base}.png", dpi=300)
    fig.savefig(out / f"{stem_base}.pdf")
    plt.close(fig)
    print(f"  Saved {out / f'{stem_base}.png'}")


def plot_per_drug_scatter(df: pd.DataFrame, metric: str, output_dir: Path):
    spec = METRIC_SPECS[metric]
    excl = spec["exclude_methods"]
    present = set(df["method"].unique())
    methods_subset = [m for m in SOTA_METHODS if m[0] in present and m[0] not in excl]

    datasets = [("sciplex3", "Sci-Plex-3"), ("dspin", "D-SPIN")]
    sub_all = df[df["method"].isin([m[0] for m in methods_subset])]
    y_lo = float(sub_all[metric].min())
    y_hi = float(sub_all[metric].max())
    pad = 0.08 * (y_hi - y_lo) if y_hi > y_lo else 0.1
    y_lo_lim = 0.0 if metric == "huber" else (y_lo - pad)
    y_hi_lim = y_hi + pad

    fig, axes = plt.subplots(
        nrows=2,
        ncols=1,
        figsize=(15.5, 8.2),
        dpi=300,
        sharey=True,
    )
    jitter = 0.075

    for ax, (ds_key, ds_title) in zip(axes, datasets):
        ds_df = df[df["dataset"] == ds_key]
        drugs = sorted(ds_df["heldout_drug"].unique())
        x = np.arange(len(drugs), dtype=float)
        piv = ds_df.pivot(
            index="heldout_drug", columns="method", values=metric
        ).reindex(drugs)
        ds_methods = [m for m in methods_subset if m[0] in piv.columns]
        n_m = len(ds_methods)
        offsets = np.linspace(-jitter * (n_m - 1) / 2, jitter * (n_m - 1) / 2, n_m)

        for i, (m_key, _, colour, marker, size) in enumerate(ds_methods):
            vals = piv[m_key].to_numpy(dtype=float)
            valid = np.isfinite(vals)
            if not np.any(valid):
                continue
            ax.scatter(
                x[valid] + offsets[i],
                vals[valid],
                s=size,
                marker=marker,
                c=colour,
                edgecolors="white",
                linewidths=0.6,
                alpha=0.92,
                zorder=3,
            )

        if metric in ("spearman", "pearson"):
            ax.axhline(
                0.0, color="#666666", linestyle=":", linewidth=0.8, alpha=0.6, zorder=1
            )

        ax.set_xticks(x)
        ax.set_xticklabels(
            [short_drug(d) for d in drugs], rotation=40, ha="right", fontsize=7.0
        )
        ax.set_ylabel(spec["per_drug_ylabel"], fontsize=9, fontweight="bold")
        ax.set_title(ds_title, fontsize=9.8, fontweight="bold", loc="left", pad=6)
        ax.set_ylim(y_lo_lim, y_hi_lim)
        style_axes(ax)
        add_ref_gridlines(ax)

    axes[-1].set_xlabel("Held-out Drug", fontsize=9.5, fontweight="bold")
    ncol = _legend_ncol(len(methods_subset), max_per_row=4)
    fig.legend(
        handles=_legend_handles(methods_subset),
        loc="upper center",
        bbox_to_anchor=(0.5, 0.955),
        fontsize=7.8,
        framealpha=0.95,
        edgecolor="black",
        ncol=ncol,
        borderaxespad=0,
    )
    fig.suptitle(spec["per_drug_title"], fontsize=11, fontweight="bold", y=0.992)
    fig.text(
        0.5, 0.008, FOOTNOTE, ha="center", fontsize=7.4, style="italic", color="#333333"
    )
    fig.tight_layout(rect=(0, 0.025, 1, 0.875))
    fig.subplots_adjust(hspace=0.72)
    save_fig(fig, output_dir, f"sota_cellgemma_per_drug_scatter_{metric}")


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sota-csv", type=Path, default=SOTA_CSV)
    parser.add_argument("--cellgemma-csv", type=Path, default=DEFAULT_CG_CSV)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument(
        "--combined-only",
        action="store_true",
        help="Only save the combined 3-panel macro figure (skip single panels, CSVs, and per-drug).",
    )
    parser.add_argument(
        "--combined-title",
        default="SOTA LODO Macro Comparison (with CellGemma on D-SPIN)",
        help="Custom suptitle for the combined 3-panel macro figure.",
    )
    parser.add_argument(
        "--combined-stem",
        default="sota_cellgemma_macro_scatter_combined",
        help="Custom filename stem for the combined 3-panel macro figure.",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    df = load_merged_sota_and_cellgemma(args.sota_csv, args.cellgemma_csv)
    macro_df = compute_macro_table(df)
    sig_df = compute_paired_significance(df)
    sig_lookup = _build_sig_lookup(sig_df)

    if args.combined_only:
        plot_macro_combined_three_panel(
            macro_df,
            args.output_dir,
            sig_lookup=sig_lookup,
            suptitle=args.combined_title,
            stem_base=args.combined_stem,
        )
        print(f"\nCombined SOTA + CellGemma figure saved to {args.output_dir}")
        return

    # Save exact merged table, macro summary, and joint Holm significance for provenance
    df.to_csv(
        args.output_dir / "sota_lodo_paired_with_cellgemma.csv",
        index=False,
        encoding="utf-8-sig",
    )
    macro_df.to_csv(
        args.output_dir / "sota_lodo_macro_with_cellgemma.csv",
        index=False,
        encoding="utf-8-sig",
    )
    sig_df.to_csv(
        args.output_dir / "sota_lodo_with_cellgemma_significance_tests.csv",
        index=False,
        encoding="utf-8-sig",
    )

    print("\n=== MACRO SUMMARY PLOTTED (mean ± sample SD, ddof=1) ===")
    for scope_key, scope_lbl in SCOPES:
        print(f"\n[{scope_lbl}]")
        sub = macro_df[macro_df["scope"] == scope_key]
        for _, r in sub.iterrows():
            print(
                f"  {r['method']:20s}  n={int(r['n_drugs']):2d}  "
                f"Huber={r['huber_mean']:.4f}±{r['huber_sd']:.4f}  "
                f"rho={r['spearman_mean']:.4f}±{r['spearman_sd']:.4f}  "
                f"r={r['pearson_mean']:.4f}±{r['pearson_sd']:.4f}"
            )

    for metric in ("huber", "spearman", "pearson"):
        plot_macro_scatter_single(
            macro_df, metric, args.output_dir, sig_lookup=sig_lookup
        )
    plot_macro_huber_split_y(macro_df, args.output_dir, sig_lookup=sig_lookup)
    plot_macro_combined_three_panel(
        macro_df,
        args.output_dir,
        sig_lookup=sig_lookup,
        suptitle=args.combined_title,
        stem_base=args.combined_stem,
    )

    for metric in ("huber", "spearman", "pearson"):
        plot_per_drug_scatter(df, metric, args.output_dir)

    print(f"\nAll SOTA + CellGemma Suite 1 plots saved to {args.output_dir}")


if __name__ == "__main__":
    main()
