"""Bar chart of per-method changed-gene Huber (mean ± std over folds).

Reads the perturbation-level scoreboard (``lodo_scoreboard.csv``: one row per
method with ``changed_huber`` and ``changed_huber_std``) and plots one bar per
method with the fold-level std as error bars.

Usage::

    python scripts/graph_gen/plot_changed_huber.py
    python scripts/graph_gen/plot_changed_huber.py \\
        --csv /path/to/lodo_scoreboard.csv --output-dir /path/to/graphs
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from paper_style import default_graph_output_dir

V5_LODO_DIR = "path/to/model_outputs"

METHODS = [
    ("eppt", "EPPT", "#440154"),
    ("no_change", "No Change", "#482878"),
    ("context_mean", "Context Mean", "#3e4989"),
    ("scgpt_knn", "scGPT → kNN", "#31688e"),
    ("pca_knn", "PCA → kNN", "#35b779"),
    ("string_gnn", "STRING GNN → kNN", "#fde725"),
    ("random_knn", "Random → kNN", "#90d743"),
]


def plot_changed_huber_bars(scoreboard, output_dir):
    """One bar per method: changed_huber mean with fold-level std error bars."""
    means = [scoreboard[p][0] for p, _, _ in METHODS]
    stds = [scoreboard[p][1] for p, _, _ in METHODS]
    colours = [c for _, _, c in METHODS]
    labels = [l for _, l, _ in METHODS]

    x = np.arange(len(METHODS))
    fig, ax = plt.subplots(figsize=(5.5, 3.5), dpi=300)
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
    ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=7)
    ax.set_ylabel("Pooled Huber Loss ± std", fontsize=9, fontweight="bold")
    ax.set_title(
        "Prediction error on changed genes (|log2FC| > 1)",
        fontsize=10,
        fontweight="bold",
    )
    ax.grid(False)
    ax.tick_params(axis="y", labelsize=8)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color("black")
        spine.set_linewidth(1)

    top = max(m + s for m, s in zip(means, stds))
    for i, (m, s) in enumerate(zip(means, stds)):
        ax.text(
            i,
            m + s + 0.03 * top,
            f"{m:.2f}±{s:.2f}",
            ha="center",
            fontsize=7,
            fontweight="bold",
        )
    ax.set_ylim(0, top * 1.15)

    plt.tight_layout()
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    plt.savefig(out / "lodo_changed_huber.png", dpi=300, bbox_inches="tight")
    plt.savefig(out / "lodo_changed_huber.pdf", bbox_inches="tight")
    plt.close()
    print("  Saved lodo_changed_huber.png")


def load_data(scoreboard_csv):
    """{method_key: (changed_huber, changed_huber_std)} from lodo_scoreboard.csv."""
    df = pd.read_csv(scoreboard_csv)
    required = {"method", "changed_huber", "changed_huber_std"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Missing columns in {scoreboard_csv}: {sorted(missing)}")
    rows = df.set_index("method")
    out = {}
    for prefix, _, _ in METHODS:
        if prefix not in rows.index:
            raise ValueError(f"Method {prefix!r} missing from {scoreboard_csv}")
        out[prefix] = (
            float(rows.loc[prefix, "changed_huber"]),
            float(rows.loc[prefix, "changed_huber_std"]),
        )
    return out


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--csv",
        default=f"{V5_LODO_DIR}/lodo_scoreboard.csv",
        help="Perturbation-level scoreboard CSV (one row per method)",
    )
    parser.add_argument(
        "--output-dir",
        default=str(default_graph_output_dir("lodo")),
        help="Directory for saved plots",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    print(f"Reading: {args.csv}")
    scoreboard = load_data(args.csv)
    print(f"  {len(scoreboard)} methods found")

    print("\nChanged-huber bar chart:")
    plot_changed_huber_bars(scoreboard, args.output_dir)
    print(f"\nAll plots saved to {args.output_dir}/")


if __name__ == "__main__":
    main()
