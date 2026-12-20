#!/usr/bin/env python3
"""Plot SOTA LODO comparison (EPPT vs scBalFlow, chemCPA, and negative controls).

Matches the manuscript styling of ``scripts/graph_gen/plot_lodo_per_drug.py``
and ``scripts/graph_gen/paper_style.py`` (bold labels, black spines, white-edged
scatter markers with black ± SD error bars, boxed top legend, 300-dpi PNG + PDF).

Visual encoding:
  - EPPT, Context Mean, No Change reuse their exact ``paper_style.py`` colours
    and markers (``o``, ``D``, ``s``).
  - scBalFlow and chemCPA use complementary, viridis-harmonious colours not
    used anywhere in ``paper_style.py`` (``#d9822b`` warm ochre-amber and
    ``#1b9aaa`` deep cyan-teal) and unique markers (``p`` pentagon, ``*``
    5-point star).

Generates:
  1. Macro scatter plots (Overall, Sci-Plex-3, D-SPIN) with mean ± sample SD
     error bars across held-out drug folds for:
       - Huber Loss (both standard linear y-axis and broken y-axis so low-error
         methods remain legible alongside chemCPA)
       - Spearman rho
       - Pearson r
       - Combined 3-panel manuscript figure
  2. Per-drug scatter plots split by dataset (Sci-Plex-3 top row, D-SPIN bottom
     row, matching ``plot_lodo_per_drug.py``) for Huber Loss, Spearman rho, and
     Pearson r.

Usage::

    .venv/bin/python scripts/graph_gen/plot_lodo_sota_comparison.py
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parents[1]
sys.path.insert(0, str(SCRIPT_DIR))

from paper_style import add_ref_gridlines, save_fig, style_axes  # noqa: E402

DEFAULT_SOTA_DIR = (
    ROOT / "model_output/baseline_comparison/lodo_sota_comparison"
)
DEFAULT_PER_DRUG_CSV = DEFAULT_SOTA_DIR / "sota_lodo_per_drug_with_controls.csv"
DEFAULT_OUTPUT_DIR = DEFAULT_SOTA_DIR / "plots"

# (method_key, display_label, colour, marker, marker_size)
# Exact paper_style.py colours/markers for EPPT, Context Mean, No Change;
# unique complementary colours & unique markers for scBalFlow and chemCPA.
SOTA_METHODS = [
    ("eppt", "EPPT", "#440154", "o", 110),
    ("scbalflow", "scBalFlow", "#d9822b", "p", 125),
    ("chemcpa", "chemCPA", "#1b9aaa", "*", 185),
    ("context_mean", "Context Mean", "#3e4989", "D", 95),
    ("no_change", "No Change", "#482878", "s", 100),
]

SCOPES = [
    ("sciplex3", "Sci-Plex-3"),
    ("dspin", "D-SPIN"),
]

METRIC_SPECS = {
    "huber": {
        "ylabel": "Huber Loss (mean ± SD)",
        "per_drug_ylabel": "Huber Loss",
        "title": "SOTA LODO Comparison — Huber Loss",
        "per_drug_title": "SOTA LODO Per-Drug Comparison — Huber Loss",
        "exclude_methods": set(),
    },
    "spearman": {
        "ylabel": "Spearman ρ (mean ± SD)",
        "per_drug_ylabel": "Spearman ρ",
        "title": "SOTA LODO Comparison — Spearman ρ",
        "per_drug_title": "SOTA LODO Per-Drug Comparison — Spearman ρ",
        "exclude_methods": {"no_change"},
    },
    "pearson": {
        "ylabel": "Pearson r (mean ± SD)",
        "per_drug_ylabel": "Pearson r",
        "title": "SOTA LODO Comparison — Pearson r",
        "per_drug_title": "SOTA LODO Per-Drug Comparison — Pearson r",
        "exclude_methods": {"no_change"},
    },
}


def short_drug(name: str) -> str:
    """Drop parenthetical drug synonyms, matching plot_lodo_per_drug.py."""
    label = re.sub(r"\([^)]*\)", "", str(name))
    label = re.sub(r"\s+", " ", label).strip(" -")
    return label or str(name)


def compute_macro_table(df: pd.DataFrame) -> pd.DataFrame:
    """Compute macro mean and sample SD (ddof=1) across held-out drug folds."""
    scope_dfs = [
        ("all_drugs", df),
        ("sciplex3", df[df["dataset"] == "sciplex3"]),
        ("dspin", df[df["dataset"] == "dspin"]),
    ]
    rows = []
    for scope_key, sub in scope_dfs:
        if sub.empty:
            continue
        n_total = sub[["dataset", "heldout_drug"]].drop_duplicates().shape[0]
        for method_key, _, _, _, _ in SOTA_METHODS:
            m_df = sub[sub["method"] == method_key]
            if m_df.empty:
                continue
            # Keep Overall strictly to methods present across both datasets
            if scope_key == "all_drugs" and len(m_df) < n_total:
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
        ms = 11.5 if marker == "*" else 9.0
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
    jitter: float = 0.12,
    add_zero_line: bool = False,
    only_methods: set[str] | None = None,
    clip_on: bool = True,
):
    n_m = len(methods_subset)
    offsets = np.linspace(-jitter * (n_m - 1) / 2, jitter * (n_m - 1) / 2, n_m)
    x_positions = np.arange(len(SCOPES), dtype=float)

    for s_idx, (scope_key, _) in enumerate(SCOPES):
        sub = macro_df[macro_df["scope"] == scope_key].set_index("method")
        for m_idx, (m_key, _, colour, marker, size) in enumerate(methods_subset):
            if only_methods is not None and m_key not in only_methods:
                continue
            if m_key not in sub.index:
                continue
            mean_v = float(sub.loc[m_key, f"{metric}_mean"])
            sd_v = float(sub.loc[m_key, f"{metric}_sd"])
            if not np.isfinite(mean_v):
                continue
            xp = x_positions[s_idx] + offsets[m_idx]
            ax.errorbar(
                xp,
                mean_v,
                yerr=sd_v,
                fmt="none",
                ecolor="#000000",
                elinewidth=1.0,
                capsize=2.5,
                zorder=3,
            )
            ax.scatter(
                xp,
                mean_v,
                s=size,
                marker=marker,
                c=colour,
                edgecolors="white",
                linewidths=0.6,
                alpha=0.95,
                zorder=4,
                clip_on=clip_on,
            )

    if add_zero_line:
        ax.axhline(0.0, color="#666666", linestyle=":", linewidth=0.8, alpha=0.6, zorder=1)

    ax.set_xticks(x_positions)
    ax.set_xticklabels([lbl for _, lbl in SCOPES], fontsize=8.5, fontweight="bold")
    ax.set_xlim(-0.55, len(SCOPES) - 0.45)
    style_axes(ax)


def plot_macro_scatter_single(macro_df: pd.DataFrame, metric: str, output_dir: Path):
    """Single-metric macro scatter plot (Overall, Sci-Plex-3, D-SPIN)."""
    spec = METRIC_SPECS[metric]
    methods_subset = _active_methods(macro_df, metric)

    fig, ax = plt.subplots(figsize=(5.8, 4.4), dpi=300)
    _draw_macro_panel(
        ax,
        macro_df,
        metric,
        methods_subset,
        add_zero_line=False,
    )

    # Fit y-limits starting cleanly at 0.0 (restricted to plotted scopes)
    plotted_scopes = [k for k, _ in SCOPES]
    sub_m = macro_df[
        macro_df["scope"].isin(plotted_scopes)
        & macro_df["method"].isin([m[0] for m in methods_subset])
    ]
    y_hi = float((sub_m[f"{metric}_mean"] + sub_m[f"{metric}_sd"]).max())
    pad = 0.08 * y_hi if y_hi > 0 else 0.1
    ax.set_ylim(0.0, y_hi + pad)
    add_ref_gridlines(ax)

    ax.set_ylabel(spec["ylabel"], fontsize=9.5, fontweight="bold")
    fig.suptitle(spec["title"], fontsize=10.5, fontweight="bold", y=0.985)

    fig.legend(
        handles=_legend_handles(methods_subset),
        loc="upper center",
        bbox_to_anchor=(0.52, 0.925),
        fontsize=7.8,
        framealpha=0.95,
        edgecolor="black",
        ncol=len(methods_subset),
        columnspacing=0.9,
        handletextpad=0.35,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.84))
    save_fig(fig, output_dir, f"sota_lodo_macro_scatter_{metric}")


def plot_macro_huber_split_y(macro_df: pd.DataFrame, output_dir: Path):
    """Huber macro scatter with a clean broken y-axis so low-error methods stay legible."""
    methods_subset = _active_methods(macro_df, "huber")
    plotted_scopes = [k for k, _ in SCOPES]
    sub_df = macro_df[macro_df["scope"].isin(plotted_scopes)]

    fig, (ax_top, ax_bot) = plt.subplots(
        2,
        1,
        sharex=True,
        figsize=(5.8, 4.8),
        dpi=300,
        gridspec_kw={"height_ratios": [1.0, 2.2], "hspace": 0.08},
    )

    chem_keys = {"chemcpa"}
    other_keys = {m[0] for m in methods_subset if m[0] != "chemcpa"}
    _draw_macro_panel(ax_top, sub_df, "huber", methods_subset, only_methods=chem_keys, clip_on=True)
    _draw_macro_panel(ax_bot, sub_df, "huber", methods_subset, only_methods=other_keys, clip_on=True)

    # Top axis frames chemCPA; bottom axis frames EPPT, context_mean, no_change, scBalFlow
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
    ax_bot.set_ylim(bot_lo, bot_hi)
    add_ref_gridlines(ax_top)
    add_ref_gridlines(ax_bot)

    ax_top.spines["bottom"].set_visible(False)
    ax_bot.spines["top"].set_visible(False)
    ax_top.tick_params(axis="x", which="both", bottom=False, labelbottom=False)

    # Diagonal axis-break marks
    d = 0.012
    kw = dict(transform=ax_top.transAxes, color="black", clip_on=False, linewidth=1.0)
    ax_top.plot((-d, +d), (-d * 2.2, +d * 2.2), **kw)
    ax_top.plot((1 - d, 1 + d), (-d * 2.2, +d * 2.2), **kw)
    kw.update(transform=ax_bot.transAxes)
    ax_bot.plot((-d, +d), (1 - d, 1 + d), **kw)
    ax_bot.plot((1 - d, 1 + d), (1 - d, 1 + d), **kw)

    fig.supylabel("Huber Loss (mean ± SD)", fontsize=9.5, fontweight="bold", x=0.02)
    fig.suptitle(
        "SOTA LODO Comparison — Huber Loss (Split Y-Axis)",
        fontsize=10.5,
        fontweight="bold",
        y=0.99,
    )
    fig.legend(
        handles=_legend_handles(methods_subset),
        loc="upper center",
        bbox_to_anchor=(0.53, 0.935),
        fontsize=8.0,
        framealpha=0.95,
        edgecolor="black",
        ncol=len(methods_subset),
        columnspacing=1.0,
        handletextpad=0.4,
    )
    fig.subplots_adjust(left=0.14, right=0.97, top=0.83, bottom=0.11)
    save_fig(fig, output_dir, "sota_lodo_macro_scatter_huber_split_y")


def plot_macro_combined_three_panel(macro_df: pd.DataFrame, output_dir: Path):
    """Combined 3-panel manuscript figure: Huber, Spearman rho, Pearson r (continuous y-axes)."""
    all_methods = _active_methods(macro_df, "huber")
    corr_methods = _active_methods(macro_df, "spearman")
    plotted_scopes = [k for k, _ in SCOPES]
    sub_df = macro_df[macro_df["scope"].isin(plotted_scopes)]

    fig, axes = plt.subplots(1, 3, figsize=(13.4, 4.4), dpi=300)

    panels = [
        ("huber", "Huber Loss", all_methods),
        ("spearman", "Spearman ρ", corr_methods),
        ("pearson", "Pearson r", corr_methods),
    ]
    for ax, (metric, panel_title, m_subset) in zip(axes, panels):
        _draw_macro_panel(ax, sub_df, metric, m_subset, add_zero_line=False, clip_on=True)
        sub_m = sub_df[sub_df["method"].isin([m[0] for m in m_subset])]
        y_hi = float((sub_m[f"{metric}_mean"] + sub_m[f"{metric}_sd"]).max())
        pad = 0.08 * y_hi if y_hi > 0 else 0.1
        ax.set_ylim(0.0, y_hi + pad)
        add_ref_gridlines(ax)
        ax.set_ylabel(METRIC_SPECS[metric]["ylabel"], fontsize=9, fontweight="bold")
        ax.set_title(panel_title, fontsize=10, fontweight="bold", pad=8)

    fig.suptitle(
        "SOTA LODO Macro Comparison",
        fontsize=11.5,
        fontweight="bold",
        y=0.975,
    )
    fig.legend(
        handles=_legend_handles(all_methods),
        loc="upper center",
        bbox_to_anchor=(0.52, 0.915),
        fontsize=8.2,
        framealpha=0.95,
        edgecolor="black",
        ncol=len(all_methods),
        columnspacing=1.1,
        handletextpad=0.4,
    )
    fig.subplots_adjust(left=0.065, right=0.985, top=0.79, bottom=0.12, wspace=0.28)
    save_fig(fig, output_dir, "sota_lodo_macro_scatter_combined")


def plot_per_drug_scatter(df: pd.DataFrame, metric: str, output_dir: Path):
    """Per-drug scatter split by dataset (2 rows: Sci-Plex-3 top, D-SPIN bottom),
    mirroring plot_lodo_per_drug.py's per-drug scatter layout."""
    spec = METRIC_SPECS[metric]
    excl = spec["exclude_methods"]
    present = set(df["method"].unique())
    methods_subset = [m for m in SOTA_METHODS if m[0] in present and m[0] not in excl]
    n_m = len(methods_subset)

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
        figsize=(11.5, 7.4),
        dpi=300,
        sharey=True,
    )
    jitter = 0.11
    offsets = np.linspace(-jitter * (n_m - 1) / 2, jitter * (n_m - 1) / 2, n_m)

    for ax, (ds_key, ds_title) in zip(axes, datasets):
        ds_df = df[df["dataset"] == ds_key]
        drugs = sorted(ds_df["heldout_drug"].unique())
        x = np.arange(len(drugs), dtype=float)
        piv = ds_df.pivot(index="heldout_drug", columns="method", values=metric).reindex(drugs)

        for i, (m_key, _, colour, marker, size) in enumerate(methods_subset):
            if m_key not in piv.columns:
                continue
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
            ax.axhline(0.0, color="#666666", linestyle=":", linewidth=0.8, alpha=0.6, zorder=1)

        ax.set_xticks(x)
        ax.set_xticklabels(
            [short_drug(d) for d in drugs], rotation=35, ha="right", fontsize=8
        )
        ax.set_ylabel(spec["per_drug_ylabel"], fontsize=9, fontweight="bold")
        ax.set_title(ds_title, fontsize=9.8, fontweight="bold", loc="left", pad=6)
        ax.set_ylim(y_lo_lim, y_hi_lim)
        style_axes(ax)
        add_ref_gridlines(ax)

    axes[-1].set_xlabel("Held-out Drug", fontsize=9.5, fontweight="bold")
    fig.legend(
        handles=_legend_handles(methods_subset),
        loc="upper center",
        bbox_to_anchor=(0.5, 0.955),
        fontsize=8,
        framealpha=0.95,
        edgecolor="black",
        ncol=len(methods_subset),
        borderaxespad=0,
    )
    fig.suptitle(spec["per_drug_title"], fontsize=11, fontweight="bold", y=0.995)
    fig.tight_layout(rect=(0, 0, 1, 0.90))
    fig.subplots_adjust(hspace=0.68)
    save_fig(fig, output_dir, f"sota_lodo_per_drug_scatter_{metric}")


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path, default=DEFAULT_PER_DRUG_CSV)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main():
    args = parse_args()
    df = pd.read_csv(args.csv)
    macro_df = compute_macro_table(df)
    print(f"Loaded {len(df)} rows across {df['heldout_drug'].nunique()} drugs from {args.csv}")

    for metric in ("huber", "spearman", "pearson"):
        plot_macro_scatter_single(macro_df, metric, args.output_dir)
    plot_macro_huber_split_y(macro_df, args.output_dir)
    plot_macro_combined_three_panel(macro_df, args.output_dir)

    for metric in ("huber", "spearman", "pearson"):
        plot_per_drug_scatter(df, metric, args.output_dir)

    print(f"\nAll SOTA LODO scatter plots saved to {args.output_dir}")


if __name__ == "__main__":
    main()
