"""Plot LOSO (Leave One Sample Out) baseline comparison from baseline_summary.json.

Generates a scatter plot (matching the CellTypeAI manuscript style) and a
grouped bar chart comparing all methods on MSE and Huber loss.

Usage::

    python scripts/graph_gen/plot_loso_baselines.py

    # or with custom path:
    python scripts/graph_gen/plot_loso_baselines.py \
        --json /path/to/baseline_summary.json \
        --output-dir scripts/graph_gen
"""

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from paper_style import default_graph_output_dir

# ── Method ordering and display labels ──────────────────────────────────────
METHOD_KEYS = (
    "eppt",
    "no_change",
    "context_mean",
    "scGPT → kNN",
    "PCA → kNN",
    "STRING GNN → kNN",
    "Random → kNN",
)
METHOD_LABELS = [
    "EPPT",
    "No Change",
    "Context Mean",
    "scGPT → kNN",
    "PCA → kNN",
    "STRING GNN → kNN",
    "Random → kNN",
]
MARKERS = ["o", "s", "D", "^", "v", "X", "P"]
COLORS = ["#440154", "#482878", "#3e4989", "#31688e", "#35b779", "#fde725", "#90d743"]


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--json",
        default=None,
        help="Path to baseline_summary.json (auto-detected if omitted)",
    )
    parser.add_argument(
        "--output-dir",
        default=str(default_graph_output_dir("loso")),
        help="Directory for saved plots",
    )
    return parser.parse_args()


def load_summary(json_path):
    with open(json_path) as f:
        raw = json.load(f)

    data = {}
    for key in METHOD_KEYS:
        if key not in raw:
            raise KeyError(f"Expected method {key!r} in {json_path}")
        data[key] = raw[key]
    return data


def make_scatter_plot(summary, metric, output_dir):
    """Single-x scatter plot — one point per method, error bars = std."""
    n = len(METHOD_KEYS)
    means = [summary[k][metric]["mean"] for k in METHOD_KEYS]
    stds = [summary[k][metric]["std"] for k in METHOD_KEYS]

    fig, ax = plt.subplots(figsize=(5.0, 3.5), dpi=300)
    x = np.zeros(n)  # all at x=0, jittered by offsets

    jitter_width = 0.12
    offsets = np.linspace(-jitter_width * (n - 1) / 2, jitter_width * (n - 1) / 2, n)

    for i in range(n):
        ax.scatter(
            x[i] + offsets[i],
            means[i],
            s=120,
            marker=MARKERS[i],
            c=COLORS[i],
            zorder=3,
            edgecolors="white",
            linewidths=0.5,
            alpha=0.9,
        )
        ax.errorbar(
            x[i] + offsets[i],
            means[i],
            yerr=stds[i],
            fmt="none",
            ecolor="#000000",
            elinewidth=1,
            capsize=3,
            zorder=4,
        )

    legend_handles = [
        Line2D(
            [0],
            [0],
            marker=MARKERS[i],
            color="w",
            markerfacecolor=COLORS[i],
            markeredgecolor="white",
            markersize=10,
            label=METHOD_LABELS[i],
        )
        for i in range(n)
    ]
    # Legend outside the axes (right) so it never overlaps the points
    ax.legend(
        handles=legend_handles,
        loc="upper left",
        bbox_to_anchor=(1.02, 1.0),
        fontsize=8,
        framealpha=0.95,
        edgecolor="black",
        ncol=1,
        borderaxespad=0.0,
    )

    metric_label = "MSE" if metric == "mse" else "Huber Loss"
    ax.set_xticks([])
    ax.set_ylabel(f"{metric_label} (mean ± std)", fontsize=9, fontweight="bold")
    ax.set_xlabel("Method", fontsize=9, fontweight="bold")
    ax.set_title(f"LOSO Comparison — {metric_label}", fontsize=10, fontweight="bold")
    ax.grid(False)
    ax.tick_params(axis="both", which="major", length=4, width=1, labelsize=8)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color("black")
        spine.set_linewidth(1)

    y_max = max(m + s for m, s in zip(means, stds))
    for frac in (0.25, 0.5, 0.75):
        ax.axhline(
            y=y_max * frac, color="gray", linestyle="--", alpha=0.3, linewidth=0.5
        )

    plt.tight_layout()
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    plt.savefig(out / f"loso_scatter_{metric}.png", dpi=300, bbox_inches="tight")
    plt.savefig(out / f"loso_scatter_{metric}.pdf", bbox_inches="tight")
    plt.close()
    print(f"  Saved {out / f'loso_scatter_{metric}.png'}")


def make_bar_plot(summary, output_dir):
    """Grouped bar chart — MSE and Huber side-by-side for each method."""
    n = len(METHOD_KEYS)
    mse_means = [summary[k]["mse"]["mean"] for k in METHOD_KEYS]
    mse_stds = [summary[k]["mse"]["std"] for k in METHOD_KEYS]
    huber_means = [summary[k]["huber"]["mean"] for k in METHOD_KEYS]
    huber_stds = [summary[k]["huber"]["std"] for k in METHOD_KEYS]

    x = np.arange(n)
    width = 0.35

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.5), dpi=300)

    # MSE panel
    bars1 = ax1.bar(
        x,
        mse_means,
        width=0.6,
        yerr=mse_stds,
        color=COLORS,
        edgecolor="white",
        linewidth=0.5,
        capsize=3,
        error_kw={"elinewidth": 1, "ecolor": "#000000"},
    )
    ax1.set_xticks(x)
    ax1.set_xticklabels(METHOD_LABELS, rotation=45, ha="right", fontsize=8)
    ax1.set_ylabel("MSE (mean ± std)", fontsize=9, fontweight="bold")
    ax1.set_title("MSE", fontsize=10, fontweight="bold")
    ax1.grid(False)
    ax1.tick_params(axis="both", labelsize=8)
    for spine in ax1.spines.values():
        spine.set_visible(True)
        spine.set_color("black")
        spine.set_linewidth(1)

    # Huber panel
    bars2 = ax2.bar(
        x,
        huber_means,
        width=0.6,
        yerr=huber_stds,
        color=COLORS,
        edgecolor="white",
        linewidth=0.5,
        capsize=3,
        error_kw={"elinewidth": 1, "ecolor": "#000000"},
    )
    ax2.set_xticks(x)
    ax2.set_xticklabels(METHOD_LABELS, rotation=45, ha="right", fontsize=8)
    ax2.set_ylabel("Huber Loss (mean ± std)", fontsize=9, fontweight="bold")
    ax2.set_title("Huber Loss", fontsize=10, fontweight="bold")
    ax2.grid(False)
    ax2.tick_params(axis="both", labelsize=8)
    for spine in ax2.spines.values():
        spine.set_visible(True)
        spine.set_color("black")
        spine.set_linewidth(1)

    plt.tight_layout()
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    plt.savefig(out / "loso_bars_mse_huber.png", dpi=300, bbox_inches="tight")
    plt.savefig(out / "loso_bars_mse_huber.pdf", bbox_inches="tight")
    plt.close()
    print(f"  Saved {out / 'loso_bars_mse_huber.png'}")


def main():
    args = parse_args()

    # Auto-detect JSON path
    if args.json is None:
        candidates = [
            Path("model_output/baseline_comparison/baseline_summary.json"),
            Path("scripts/graph_gen/baseline_summary.json"),
        ]
        for c in candidates:
            if c.exists():
                args.json = str(c)
                break
        if args.json is None:
            raise FileNotFoundError(
                "Could not find baseline_summary.json. Pass --json explicitly."
            )

    output_dir = args.output_dir

    print(f"Reading: {args.json}")
    summary = load_summary(args.json)

    # Print summary table
    print(f"\n{'Method':<18} {'MSE (mean±std)':<22} {'Huber (mean±std)':<22}")
    print("─" * 62)
    for key, label in zip(METHOD_KEYS, METHOD_LABELS):
        m = summary[key]
        print(
            f"{label:<18} {m['mse']['mean']:.4f}±{m['mse']['std']:.4f}"
            f"        {m['huber']['mean']:.4f}±{m['huber']['std']:.4f}"
        )

    print("\nGenerating plots...")
    make_scatter_plot(summary, "mse", output_dir)
    make_scatter_plot(summary, "huber", output_dir)
    make_bar_plot(summary, output_dir)
    print("Done.")


if __name__ == "__main__":
    main()
