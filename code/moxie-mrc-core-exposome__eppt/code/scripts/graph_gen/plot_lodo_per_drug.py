"""Plot per-drug LODO baseline comparison from the LODO summary table.

Generates one Huber-loss bar chart per held-out drug, plus an overall Huber
scatter plot and mean-rank chart across all drugs.

Usage::

    python scripts/graph_gen/plot_lodo_per_drug.py

    # or with a custom CSV or Excel path:
    python scripts/graph_gen/plot_lodo_per_drug.py \
        --csv /path/to/lodo_baseline_summary.csv \\
        --output-dir scripts/graph_gen/lodo_plots
"""

import argparse
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from paper_style import default_graph_output_dir

# ── Method definitions ──────────────────────────────────────────────────────
# (column_prefix, display_label, colour)
METHODS = [
    ("eppt", "EPPT", "#440154"),
    ("no_change", "No Change", "#482878"),
    ("context_mean", "Context Mean", "#3e4989"),
    ("scgpt_knn", "scGPT → kNN", "#31688e"),
    ("pca_knn", "PCA → kNN", "#35b779"),
    ("string_gnn", "STRING GNN → kNN", "#fde725"),
    ("random_knn", "Random → kNN", "#90d743"),
]

MARKERS = ["o", "s", "D", "^", "v", "X", "P"]


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--csv",
        "--xlsx",
        dest="input_path",
        default="path/to/lodo_baseline_summary.csv",
        help="Path to the LODO baseline summary CSV or Excel file",
    )
    parser.add_argument(
        "--output-dir",
        default=str(default_graph_output_dir("lodo")),
        help="Directory for saved plots",
    )
    return parser.parse_args()


def load_data(input_path):
    if Path(input_path).suffix.lower() == ".csv":
        df = pd.read_csv(input_path)
    else:
        df = pd.read_excel(input_path)
    required = {"heldout_drug"}
    for prefix, _, _ in METHODS:
        for suffix in ("huber_mean", "huber_std"):
            required.add(f"{prefix}_{suffix}")
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Missing columns in {input_path}: {sorted(missing)}")
    return df.sort_values("heldout_drug").reset_index(drop=True)


def plot_per_drug_bars(df, output_dir):
    """One Huber-loss bar chart per held-out drug."""
    n_methods = len(METHODS)
    x = np.arange(n_methods)
    width = 0.6

    for _, row in df.iterrows():
        drug = row["heldout_drug"]
        safe = drug.replace("/", "_").replace(" ", "_")[:40]

        huber_means = [row[f"{p}_huber_mean"] for p, _, _ in METHODS]
        huber_stds = [row[f"{p}_huber_std"] for p, _, _ in METHODS]
        colours = [c for _, _, c in METHODS]
        labels = [l for _, l, _ in METHODS]

        fig, ax = plt.subplots(figsize=(5.5, 3.5), dpi=300)
        ax.bar(
            x,
            huber_means,
            width=width,
            yerr=huber_stds,
            color=colours,
            edgecolor="white",
            linewidth=0.5,
            capsize=3,
            error_kw={"elinewidth": 1, "ecolor": "#000000"},
        )
        ax.set_xticks(x)
        ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=7)
        ax.set_ylabel("Huber Loss", fontsize=9, fontweight="bold")
        ax.set_title("Huber Loss", fontsize=10, fontweight="bold")
        ax.grid(False)
        ax.tick_params(axis="y", labelsize=8)
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_color("black")
            spine.set_linewidth(1)

        fig.suptitle(f"LODO — Held-out: {drug}", fontsize=11, fontweight="bold", y=1.02)
        plt.tight_layout()
        out = Path(output_dir)
        out.mkdir(parents=True, exist_ok=True)
        plt.savefig(out / f"lodo_{safe}.png", dpi=300, bbox_inches="tight")
        plt.savefig(out / f"lodo_{safe}.pdf", bbox_inches="tight")
        plt.close()
        print(f"  {drug}")


def short_drug(name):
    """Tick label with parenthetical parts (incl. brackets) dropped, e.g.
    'Baricitinib (LY3009104, INCB028050)' -> 'Baricitinib'."""
    label = re.sub(r"\([^)]*\)", "", str(name))
    label = re.sub(r"\s+", " ", label).strip(" -")
    return label or str(name)


def plot_overall_scatter(df, output_dir):
    """Scatter across drugs — one series per method, as 3 lines of 11 drugs."""
    drugs = df["heldout_drug"].tolist()
    n_drugs = len(drugs)
    n_methods = len(METHODS)

    per_row = 11
    chunks = [drugs[i : i + per_row] for i in range(0, n_drugs, per_row)]
    n_rows = len(chunks)

    # Shared y-range fitted to the data — the old fixed 0.5–1.75 range left each
    # panel mostly empty and clipped the low-lying EPPT error bars.
    y_lo = min(
        (df[f"{p}_huber_mean"] - df[f"{p}_huber_std"]).min() for p, _, _ in METHODS
    )
    y_hi = max(
        (df[f"{p}_huber_mean"] + df[f"{p}_huber_std"]).max() for p, _, _ in METHODS
    )
    pad = 0.08 * (y_hi - y_lo)
    y_lo, y_hi = float(y_lo - pad), float(y_hi + pad)

    fig, axes = plt.subplots(
        nrows=n_rows,
        ncols=1,
        figsize=(max(11.5, per_row * 1.1), 3.4 * n_rows),
        dpi=300,
        sharey=True,
        squeeze=False,
    )
    axes = axes[:, 0]
    jitter = 0.11
    offsets = np.linspace(
        -jitter * (n_methods - 1) / 2, jitter * (n_methods - 1) / 2, n_methods
    )

    for r, chunk in enumerate(chunks):
        ax = axes[r]
        sub = df.iloc[r * per_row : r * per_row + len(chunk)]
        x = np.arange(len(chunk))

        for i, (prefix, label, colour) in enumerate(METHODS):
            means = sub[f"{prefix}_huber_mean"].to_numpy()
            stds = sub[f"{prefix}_huber_std"].to_numpy()
            ax.scatter(
                x + offsets[i],
                means,
                s=100,
                marker=MARKERS[i],
                c=colour,
                zorder=3,
                edgecolors="white",
                linewidths=0.5,
                alpha=0.9,
            )
            ax.errorbar(
                x + offsets[i],
                means,
                yerr=stds,
                fmt="none",
                ecolor="#000000",
                elinewidth=1,
                capsize=2,
                zorder=4,
            )

        ax.set_xticks(x)
        ax.set_xticklabels(
            [short_drug(d) for d in chunk], rotation=45, ha="right", fontsize=7
        )
        ax.set_ylabel("Huber Loss (mean ± std)", fontsize=9, fontweight="bold")
        if r == n_rows - 1:
            ax.set_xlabel("Held-out Drug", fontsize=9, fontweight="bold")
        ax.grid(False)
        ax.tick_params(axis="both", which="major", length=4, width=1, labelsize=8)
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_color("black")
            spine.set_linewidth(1)

        ax.set_ylim(y_lo, y_hi)
        for frac in (0.25, 0.5, 0.75):
            y_ref = y_hi * frac
            if y_lo < y_ref < y_hi:
                ax.axhline(
                    y=y_ref,
                    color="gray",
                    linestyle="--",
                    alpha=0.3,
                    linewidth=0.5,
                )

    legend_handles = [
        Line2D(
            [0],
            [0],
            marker=MARKERS[i],
            color="w",
            markerfacecolor=c,
            markeredgecolor="white",
            markersize=10,
            label=l,
        )
        for i, (_, l, c) in enumerate(METHODS)
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.975),
        fontsize=8,
        framealpha=0.95,
        edgecolor="black",
        ncol=n_methods,
        borderaxespad=0,
    )
    fig.suptitle(
        "LODO Per-Drug Comparison — Huber Loss",
        fontsize=11,
        fontweight="bold",
        y=1.02,
    )

    fig.tight_layout(rect=(0, 0, 1, 0.90))
    fig.subplots_adjust(hspace=0.7)
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    plt.savefig(out / "lodo_scatter_huber.png", dpi=300, bbox_inches="tight")
    plt.savefig(out / "lodo_scatter_huber.pdf", bbox_inches="tight")
    plt.close()
    print(f"  Saved lodo_scatter_huber.png ({n_rows} rows × {per_row} drugs)")


def plot_mean_rank(df, output_dir):
    """Horizontal bar chart of each method's mean rank across drugs."""
    prefixes = [p for p, _, _ in METHODS]
    labels = [l for _, l, _ in METHODS]
    colours = [c for _, _, c in METHODS]
    # Rank methods per drug (1 = lowest error = best)
    cols = [f"{p}_huber_mean" for p in prefixes]
    ranks = df[cols].rank(axis=1, method="average")
    mean_ranks = ranks.mean(axis=0).to_numpy()

    # Sort by rank (best first)
    order = np.argsort(mean_ranks)
    mean_ranks = mean_ranks[order]
    sorted_labels = [labels[i] for i in order]
    sorted_colours = [colours[i] for i in order]

    fig, ax = plt.subplots(figsize=(5.5, 3.5), dpi=300)
    y = np.arange(len(sorted_labels))
    ax.barh(
        y,
        mean_ranks,
        color=sorted_colours,
        edgecolor="white",
        linewidth=0.5,
        height=0.6,
    )
    ax.set_yticks(y)
    ax.set_yticklabels(sorted_labels, fontsize=9)
    ax.set_xlabel("Mean Rank", fontsize=9, fontweight="bold")
    ax.set_title(
        "LODO Mean Rank Across Drugs — Huber Loss", fontsize=10, fontweight="bold"
    )
    ax.invert_yaxis()
    ax.grid(False)
    ax.tick_params(axis="both", labelsize=8)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color("black")
        spine.set_linewidth(1)

    # Annotate bars
    for i, v in enumerate(mean_ranks):
        ax.text(v + 0.05, i, f"{v:.1f}", va="center", fontsize=8, fontweight="bold")

    plt.tight_layout()
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    plt.savefig(out / "lodo_mean_rank_huber.png", dpi=300, bbox_inches="tight")
    plt.savefig(out / "lodo_mean_rank_huber.pdf", bbox_inches="tight")
    plt.close()
    print("  Saved lodo_mean_rank_huber.png")


def main():
    args = parse_args()
    output_dir = args.output_dir

    print(f"Reading: {args.input_path}")
    df = load_data(args.input_path)
    print(f"  {len(df)} drugs found\n")

    print("Per-drug bar charts:")
    plot_per_drug_bars(df, output_dir)

    print("\nOverall Huber scatter plot:")
    plot_overall_scatter(df, output_dir)

    print("\nHuber mean-rank plot:")
    plot_mean_rank(df, output_dir)

    print(f"\nAll plots saved to {output_dir}/")


if __name__ == "__main__":
    main()
