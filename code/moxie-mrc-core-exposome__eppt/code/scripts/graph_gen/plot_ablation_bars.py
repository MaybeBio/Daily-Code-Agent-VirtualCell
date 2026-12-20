"""Plot ablation study bars.

Two input schemas are supported.

**1. Ablation summary** (``ablation_summary.json``) — one record per ablation
variant with metric mean/std, written by
``scripts/attention_analysis/analyse_attention.py`` or by a baseline/ablation
evaluation script::

        {
            "full":         {"huber": {"mean": ..., "std": ...}},
            "no_attention": {"huber": {...}},
            "no_change":    {"huber": {...}}
        }

One bar chart per available metric (Huber, Pearson r, DEG Pearson r, DEG F1).
MSE is intentionally excluded; metrics missing from the file are skipped.
Because the schema matches ``metric_summary.json`` written by
``compare_baselines.py``, that file can also be passed here.

**2. LODO per-fold ablation** (``ablation_lodo_results.json``) — a list with
one record per held-out drug from the LODO cross-attention ablation::

        [{"held_out_drug": ..., "n_heldout_cells": ...,
          "mse_normal": ..., "mse_ablated": ..., "delta_mse": ...,
          "huber_normal": ..., "huber_ablated": ..., "delta_huber": ...,
          "baseline_zero_mse": ..., "baseline_mean_mse": ...}, ...]

One figure **per LODO fold** (held-out drug) with normal vs. ablated bars for
each metric — Huber and MSE by default. MSE panels also show the zero and
train-mean baselines as reference lines, and each panel is annotated with the
ablation delta. A per-fold summary table is printed. The output directory
defaults to ``model_output/graphs/lodo`` for this schema.

A **macro average** figure is also produced: one Huber bar chart of the
unweighted mean across all folds (error bars = std across folds) for normal
vs. ablated, saved as ``ablation_lodo_macro_huber``.

Usage::

    python scripts/graph_gen/plot_ablation_bars.py

    # or with custom path:
    python scripts/graph_gen/plot_ablation_bars.py \
        --json /path/to/ablation_summary.json \
        --output-dir scripts/graph_gen/ablation_plots

    # LODO per-fold ablation results (one graph per held-out drug):
    python scripts/graph_gen/plot_ablation_bars.py \
        --json /path/to/ablation_lodo_results.json
"""

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from paper_style import (
    METRIC_LABELS,
    add_ref_gridlines,
    default_graph_output_dir,
    resolve_variants,
    save_fig,
    style_axes,
)

DEFAULT_METRICS = ("huber", "pearson", "deg_pearson", "deg_f1")
# LODO per-fold records carry paired *_normal / *_ablated values for these
LODO_METRICS = ("huber", "mse")
LODO_VARIANTS = [
    ("normal", "Normal", "#440154"),
    ("ablated", "Attention ablated", "#3e4989"),
]


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--json",
        default=None,
        help=(
            "Path to ablation_summary.json or ablation_lodo_results.json "
            "(auto-detected if omitted)"
        ),
    )
    parser.add_argument(
        "--output-dir",
        default=None,
        help=(
            "Directory for saved plots "
            "(default: model_output/graphs/loso for summary files, "
            "model_output/graphs/lodo for LODO per-fold files)"
        ),
    )
    parser.add_argument(
        "--metrics",
        default=None,
        help=(
            "Comma-separated metric keys to plot (missing ones are skipped). "
            f"Defaults to {','.join(DEFAULT_METRICS)} for summary files and "
            f"{','.join(LODO_METRICS)} for LODO per-fold files"
        ),
    )
    return parser.parse_args()


def load_summary(json_path):
    with open(json_path) as f:
        raw = json.load(f)
    if isinstance(raw, list):
        return raw
    for variant, metrics in raw.items():
        for metric, stats in metrics.items():
            if "mean" not in stats or "std" not in stats:
                raise ValueError(
                    f"{json_path}: {variant}/{metric} must have 'mean' and 'std'"
                )
    return raw


def plot_ablation_bars(summary, variants, metrics, output_dir):
    """One bar chart per metric, bars = ablation variants."""
    ncols = 3
    nrows = int(np.ceil(len(metrics) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(4.0 * ncols, 3.4 * nrows), dpi=300)
    axes = np.atleast_1d(axes).ravel()

    x = np.arange(len(variants))
    labels = [label for _, label, _ in variants]
    colours = [colour for _, _, colour in variants]

    for ax, metric in zip(axes, metrics):
        means = [summary[key][metric]["mean"] for key, _, _ in variants]
        stds = [summary[key][metric]["std"] for key, _, _ in variants]

        ax.bar(
            x,
            means,
            width=0.6,
            yerr=stds,
            color=colours,
            edgecolor="white",
            linewidth=0.5,
            capsize=3,
            error_kw={"elinewidth": 1, "ecolor": "#000000"},
        )
        ax.set_xticks(x)
        ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=8)
        ax.set_ylabel(
            f"{METRIC_LABELS[metric]} (mean ± std)", fontsize=9, fontweight="bold"
        )
        ax.set_title(METRIC_LABELS[metric], fontsize=10, fontweight="bold")
        if metric == "deg_f1":
            ax.set_ylim(0.0, 1.05)
        else:
            add_ref_gridlines(ax)
        style_axes(ax)

    # Hide unused panels
    for ax in axes[len(metrics) :]:
        ax.set_visible(False)

    plt.tight_layout()
    save_fig(fig, output_dir, "ablation_bars")


def lodo_stem(record, index):
    """Filesystem-safe output stem for one LODO fold."""
    drug = record.get("held_out_drug") or f"fold_{index:02d}"
    safe = drug.replace("/", "_").replace(" ", "_")[:40]
    return f"ablation_lodo_{index:02d}_{safe}"


def plot_lodo_folds(records, metrics, output_dir):
    """One figure per LODO fold: bars = normal vs. attention-ablated."""
    for index, record in enumerate(records):
        drug = record.get("held_out_drug", f"fold {index}")
        n_cells = record.get("n_heldout_cells")

        ncols = min(3, len(metrics))
        nrows = int(np.ceil(len(metrics) / ncols))
        fig, axes = plt.subplots(
            nrows, ncols, figsize=(4.0 * ncols, 3.4 * nrows), dpi=300
        )
        axes = np.atleast_1d(axes).ravel()

        x = np.arange(len(LODO_VARIANTS))
        labels = [label for _, label, _ in LODO_VARIANTS]
        colours = [colour for _, _, colour in LODO_VARIANTS]

        for ax, metric in zip(axes, metrics):
            values = [record[f"{metric}_{key}"] for key, _, _ in LODO_VARIANTS]

            ax.bar(
                x,
                values,
                width=0.6,
                color=colours,
                edgecolor="white",
                linewidth=0.5,
            )
            ax.set_xticks(x)
            ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=8)
            ax.set_ylabel(METRIC_LABELS[metric], fontsize=9, fontweight="bold")
            ax.set_title(METRIC_LABELS[metric], fontsize=10, fontweight="bold")

            if metric == "mse":
                for key, style in (
                    ("baseline_zero_mse", ":"),
                    ("baseline_mean_mse", "--"),
                ):
                    if record.get(key) is not None:
                        ax.axhline(
                            record[key],
                            color="gray",
                            linestyle=style,
                            linewidth=1,
                            alpha=0.7,
                        )
                ax.set_ylim(0.0, max(ax.get_ylim()[1], record["mse_ablated"]) * 1.1)
            else:
                add_ref_gridlines(ax)

            # Annotate the ablation delta (ablated − normal) if reported
            delta = record.get(f"delta_{metric}")
            if delta is not None:
                ax.text(
                    0.5,
                    0.97,
                    f"Δ = {delta:+.4f}",
                    transform=ax.transAxes,
                    ha="center",
                    va="top",
                    fontsize=8,
                    bbox={"facecolor": "white", "edgecolor": "gray", "alpha": 0.8},
                )
            style_axes(ax)

        for ax in axes[len(metrics) :]:
            ax.set_visible(False)

        title = f"LODO ablation — held out: {drug}"
        if n_cells is not None:
            title += f" (n = {n_cells} cells)"
        fig.suptitle(title, fontsize=11, fontweight="bold", y=1.02)

        plt.tight_layout()
        save_fig(fig, output_dir, lodo_stem(record, index))


def plot_lodo_macro(records, output_dir):
    """One macro-averaged Huber figure: bars = normal vs. ablated.

    Each fold (held-out drug) contributes equally — plain unweighted mean
    across records, with error bars showing the std across folds.
    """
    metric = "huber"
    keys = [key for key, _, _ in LODO_VARIANTS]
    if not all(f"{metric}_{key}" in record for record in records for key in keys):
        print(f"  Skipping macro plot: {metric}_normal/{metric}_ablated missing")
        return

    means = [float(np.mean([r[f"{metric}_{key}"] for r in records])) for key in keys]
    stds = [float(np.std([r[f"{metric}_{key}"] for r in records])) for key in keys]
    delta = means[1] - means[0]

    fig, ax = plt.subplots(figsize=(4.0, 3.4), dpi=300)
    x = np.arange(len(LODO_VARIANTS))
    ax.bar(
        x,
        means,
        width=0.6,
        yerr=stds,
        color=[colour for _, _, colour in LODO_VARIANTS],
        edgecolor="white",
        linewidth=0.5,
        capsize=3,
        error_kw={"elinewidth": 1, "ecolor": "#000000"},
    )
    ax.set_xticks(x)
    ax.set_xticklabels(
        [label for _, label, _ in LODO_VARIANTS], rotation=45, ha="right", fontsize=8
    )
    ax.set_ylabel(
        f"{METRIC_LABELS[metric]} (mean ± std)", fontsize=9, fontweight="bold"
    )
    ax.set_title(
        f"{METRIC_LABELS[metric]} — macro average ({len(records)} folds)",
        fontsize=10,
        fontweight="bold",
    )
    ax.text(
        0.5,
        0.97,
        f"Δ = {delta:+.4f}",
        transform=ax.transAxes,
        ha="center",
        va="top",
        fontsize=8,
        bbox={"facecolor": "white", "edgecolor": "gray", "alpha": 0.8},
    )
    add_ref_gridlines(ax)
    style_axes(ax)

    plt.tight_layout()
    save_fig(fig, output_dir, f"ablation_lodo_macro_{metric}")
    print(
        f"  Macro {METRIC_LABELS[metric]}: "
        f"normal={means[0]:.4f}±{stds[0]:.4f}  "
        f"ablated={means[1]:.4f}±{stds[1]:.4f}  Δ={delta:+.4f}"
    )


def main():
    args = parse_args()

    # Auto-detect JSON path
    if args.json is None:
        candidates = [
            Path("model_output/ablation_comparison/ablation_summary.json"),
            Path("scripts/graph_gen/ablation_summary.json"),
            Path("attention_analysis/ablation_summary.json"),
            Path(__file__).resolve().parents[2]
            / "attention_analysis"
            / "ablation_summary.json",
            Path(__file__).resolve().parents[4]
            / "attention_analysis"
            / "ablation_summary.json",
        ]
        for candidate in candidates:
            if candidate.exists():
                args.json = str(candidate)
                break
        if args.json is None:
            raise FileNotFoundError(
                "Could not find ablation_summary.json. Pass --json explicitly."
            )

    print(f"Reading: {args.json}")
    summary = load_summary(args.json)

    if isinstance(summary, list):
        # ── LODO per-fold schema: one figure per held-out drug ──────────
        records = summary
        if not records:
            raise ValueError(f"{args.json}: empty record list")
        for index, record in enumerate(records):
            for metric in LODO_METRICS:
                for key in ("normal", "ablated"):
                    field = f"{metric}_{key}"
                    if field not in record:
                        raise ValueError(
                            f"{args.json}: record {index} is missing '{field}'"
                        )

        requested = [
            m.strip()
            for m in (args.metrics or ",".join(LODO_METRICS)).split(",")
            if m.strip()
        ]
        metrics = [
            m
            for m in requested
            if all(
                f"{m}_{key}" in record
                for record in records
                for key in ("normal", "ablated")
            )
        ]
        skipped = [m for m in requested if m not in metrics]
        if skipped:
            print(f"  Skipping missing metrics: {', '.join(skipped)}")
        if not metrics:
            raise ValueError(f"No requested metrics found in {args.json}")

        output_dir = args.output_dir or str(default_graph_output_dir("lodo"))

        # Print per-fold summary table
        print(
            f"\n{'Drug':<32}{'n cells':>8} "
            + " ".join(f"{METRIC_LABELS[m]:>22s}" for m in metrics)
        )
        print("─" * (42 + 22 * len(metrics)))
        for record in records:
            cells = " ".join(
                f"{record[f'{m}_normal']:.4f} → {record[f'{m}_ablated']:.4f}".rjust(22)
                for m in metrics
            )
            print(
                f"{record['held_out_drug']:<32}"
                f"{record.get('n_heldout_cells', 0):>8d} {cells}"
            )
        deltas = [
            r.get("delta_huber") for r in records if r.get("delta_huber") is not None
        ]
        if deltas:
            helped = sum(1 for d in deltas if d > 0)
            print(
                f"\nAttention helps (Δ > 0) in {helped}/{len(deltas)} folds; "
                f"mean ΔHuber = {np.mean(deltas):+.4f}"
            )

        print(f"\nGenerating {len(records)} per-fold plots...")
        plot_lodo_folds(records, metrics, output_dir)
        print("Generating macro average plot...")
        plot_lodo_macro(records, output_dir)
        print("Done.")
        return

    # ── Summary schema: one figure with bars = ablation variants ────────
    variants = resolve_variants(summary.keys())

    requested = [
        m.strip()
        for m in (args.metrics or ",".join(DEFAULT_METRICS)).split(",")
        if m.strip()
    ]
    if "mse" in requested:
        print("  Skipping MSE: MSE plots are disabled")
        requested = [metric for metric in requested if metric != "mse"]
    metrics = [m for m in requested if all(m in summary[k] for k, _, _ in variants)]
    skipped = [m for m in requested if m not in metrics]
    if skipped:
        print(f"  Skipping missing metrics: {', '.join(skipped)}")
    if not metrics:
        raise ValueError(f"No requested metrics found in {args.json}")
    output_dir = args.output_dir or str(default_graph_output_dir("loso"))

    # Print summary table
    print(f"\n{'Variant':<18} " + " ".join(f"{METRIC_LABELS[m]:>22s}" for m in metrics))
    print("─" * (20 + 22 * len(metrics)))
    for key, label, _ in variants:
        cells = " ".join(
            f"{summary[key][m]['mean']:.4f}±{summary[key][m]['std']:.4f}".rjust(22)
            for m in metrics
        )
        print(f"{label:<18} {cells}")

    print("\nGenerating plots...")
    plot_ablation_bars(summary, variants, metrics, output_dir)
    print("Done.")


if __name__ == "__main__":
    main()
