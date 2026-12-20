"""Confusion-matrix figures (PNG + PDF) for the 3-class gene metrics.

Reads the confusion tables written by
``scripts/model_result_comparison/changed_metrics/3_class_metrics.py``:

* ``confusion_matrix_summary.csv`` -- (method, true_class, pred_class) rows with
  ``count_mean`` / ``count_std`` across the held-out drugs
* ``confusion_matrices.csv`` -- per (method, drug) integer counts (for
  ``--per-drug`` and the drug count in the caption)

and renders the fixed-order ``["up", "down", "none"]`` 3x3 matrices with the
``paper_style`` manuscript look.  Rows are the true class, columns the
predicted class.  Cell colour and the large % number are the row-normalised
fraction of the true class; the small text is the gene count (mean ± std
across drugs on the summary figure, exact count per drug on --per-drug).

Outputs (PNG 300 dpi + vector PDF, via ``paper_style.save_fig``)
---------------------------------------------------------------
    confusion_matrix_summary.{png,pdf}    grid of one matrix per method
    per_drug/{drug}__{method}.{png,pdf}   one per pair, with --per-drug

Usage
-----
    python scripts/graph_gen/plot_confusion_matrices.py

    python scripts/graph_gen/plot_confusion_matrices.py \
        --metrics-dir model_output/baseline_comparison/gene_class_metrics \
        --out-dir model_output/baseline_comparison/gene_class_metrics \
        --per-drug

"""

import argparse
import os
import sys

import matplotlib

matplotlib.use("Agg")  # headless-safe; figures are written, never shown
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
from paper_style import resolve_methods, save_fig, style_axes  # noqa: E402

LABELS: list[str] = ["up", "down", "none"]
DEFAULT_METRICS_DIR = "model_output/baseline_comparison/gene_class_metrics"


def load_summary(path: str) -> pd.DataFrame:
    """Load confusion_matrix_summary.csv, validating the expected schema."""
    df = pd.read_csv(path)
    needed = {"method", "true_class", "pred_class", "count_mean", "count_std"}
    missing = needed - set(df.columns)
    if missing:
        raise ValueError(f"{path}: missing columns {sorted(missing)}")
    return df


def summary_matrix(df: pd.DataFrame, method: str, value_col: str) -> pd.DataFrame:
    """3x3 matrix for one method (rows true, cols predicted), fixed label order."""
    sub = df[df["method"] == method]
    mat = sub.pivot(index="true_class", columns="pred_class", values=value_col)
    return mat.reindex(index=LABELS, columns=LABELS).fillna(0.0)


def drug_matrix(df: pd.DataFrame, method: str, drug: str) -> pd.DataFrame:
    """3x3 integer count matrix for one (method, drug) pair."""
    sub = df[(df["method"] == method) & (df["drug"] == drug)]
    mat = sub.pivot(index="true_class", columns="pred_class", values="count")
    return mat.reindex(index=LABELS, columns=LABELS).fillna(0.0)


def row_fractions(counts: pd.DataFrame) -> np.ndarray:
    """Row-normalised counts: fraction of each true class predicted as each class."""
    values = counts.to_numpy(dtype=float)
    totals = values.sum(axis=1, keepdims=True)
    return np.divide(values, totals, out=np.zeros_like(values), where=totals > 0)


def plot_matrix(
    ax, counts: pd.DataFrame, std: pd.DataFrame | None = None, title: str | None = None
):
    """Draw one 3x3 confusion heatmap on ``ax``; returns the image for colourbars."""
    frac = row_fractions(counts)
    values = counts.to_numpy(dtype=float)
    stds = std.to_numpy(dtype=float) if std is not None else None
    im = ax.imshow(frac, cmap="Blues", vmin=0.0, vmax=1.0)
    for i in range(len(LABELS)):
        for j in range(len(LABELS)):
            colour = "white" if frac[i, j] > 0.5 else "black"
            ax.text(
                j,
                i - 0.14,
                f"{100.0 * frac[i, j]:.1f}%",
                ha="center",
                va="center",
                fontsize=10,
                fontweight="bold",
                color=colour,
            )
            small = (
                f"{values[i, j]:.0f} ± {stds[i, j]:.0f}"
                if stds is not None
                else f"{values[i, j]:.0f}"
            )
            ax.text(
                j,
                i + 0.25,
                small,
                ha="center",
                va="center",
                fontsize=6.5,
                color=colour,
            )
    ax.set_xticks(range(len(LABELS)))
    ax.set_xticklabels(LABELS)
    ax.set_yticks(range(len(LABELS)))
    ax.set_yticklabels(LABELS)
    ax.set_xlabel("Predicted class")
    ax.set_ylabel("True class")
    if title:
        ax.set_title(title, fontsize=10, fontweight="bold")
    style_axes(ax)
    return im


def summary_figure(summary: pd.DataFrame, conf_long: pd.DataFrame) -> Figure:
    """Grid of per-method confusion matrices from the across-drug summary."""
    methods = resolve_methods(sorted(summary["method"].unique()))
    ncols = 3
    nrows = (len(methods) + ncols - 1) // ncols
    fig, axes = plt.subplots(
        nrows, ncols, figsize=(4.2 * ncols, 4.0 * nrows), dpi=300, squeeze=False
    )
    for ax in axes.ravel():
        ax.axis("off")
    im = None
    for ax, (key, label, _colour) in zip(axes.ravel(), methods):
        ax.axis("on")
        im = plot_matrix(
            ax,
            summary_matrix(summary, key, "count_mean"),
            std=summary_matrix(summary, key, "count_std"),
            title=label,
        )
    n_drugs = int(conf_long["drug"].nunique())
    fig.suptitle(
        "3-class gene classification (up / down / none) — confusion matrices",
        fontsize=12,
        fontweight="bold",
    )
    # Manual layout: tight_layout cannot manage the colourbar axes.
    fig.subplots_adjust(
        left=0.055, right=0.90, top=0.895, bottom=0.15, wspace=0.32, hspace=0.45
    )
    if im is not None:
        cbar = fig.colorbar(im, ax=axes.ravel().tolist(), shrink=0.85, pad=0.02)
        cbar.set_label("fraction of true class (row-normalised)", fontsize=8)
    return fig


def per_drug_figure(counts: pd.DataFrame, method_label: str, drug: str) -> Figure:
    """Single confusion heatmap for one (method, drug) pair."""
    fig, ax = plt.subplots(figsize=(4.4, 3.8), dpi=300)
    im = plot_matrix(ax, counts, title=f"{drug} — {method_label}")
    fig.subplots_adjust(left=0.13, right=0.87, top=0.90, bottom=0.13)
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("fraction of true class (row-normalised)", fontsize=8)
    return fig


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description=(
            "PNG/PDF confusion-matrix figures for the 3-class (up/down/none) "
            "gene metrics written by 3_class_metrics.py."
        )
    )
    parser.add_argument(
        "--metrics-dir",
        default=DEFAULT_METRICS_DIR,
        help=f"Directory holding the confusion CSVs (default: {DEFAULT_METRICS_DIR})",
    )
    parser.add_argument(
        "--out-dir",
        default=None,
        help="Where to write the figures (default: same as --metrics-dir)",
    )
    parser.add_argument(
        "--per-drug",
        action="store_true",
        help="Also write one figure per (method, drug) pair under per_drug/ "
        "(many files; off by default)",
    )
    args = parser.parse_args(argv)
    out_dir = args.out_dir or args.metrics_dir

    summary_path = os.path.join(args.metrics_dir, "confusion_matrix_summary.csv")
    long_path = os.path.join(args.metrics_dir, "confusion_matrices.csv")
    summary = load_summary(summary_path)
    conf_long = pd.read_csv(long_path)

    fig = summary_figure(summary, conf_long)
    save_fig(fig, out_dir, "confusion_matrix_summary")

    if args.per_drug:
        per_drug_dir = os.path.join(out_dir, "per_drug")
        for key, label, _colour in resolve_methods(
            sorted(conf_long["method"].unique())
        ):
            drugs = sorted(conf_long.loc[conf_long["method"] == key, "drug"].unique())
            for drug in drugs:
                fig = per_drug_figure(drug_matrix(conf_long, key, drug), label, drug)
                save_fig(fig, per_drug_dir, f"{drug}__{key}")


if __name__ == "__main__":
    main()
