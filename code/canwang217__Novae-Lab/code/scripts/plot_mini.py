#!/usr/bin/env python3
"""Plot all formal mini-model replicates without selecting favorable seeds."""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
COLORS = {"no_ot": "#8B959F", "full_ot": "#2A6798", "slide_ot": "#17806B"}
LABELS = {"no_ot": "No OT", "full_ot": "Full OT", "slide_ot": "Slide-aware OT (rho=0.25)"}


def draw(ax, frame, metric, ylabel, limits):
    for j, method in enumerate(COLORS):
        data = frame[frame.method == method]
        group = data.groupby("rare_fraction")[metric]
        mean, sd = group.mean(), group.std()
        x = mean.index.to_numpy() * 100
        ax.errorbar(x, mean, yerr=sd, marker="o", markersize=4, lw=1.8,
                    capsize=3, color=COLORS[method], label=LABELS[method], zorder=3)
        for rare, values in data.groupby("rare_fraction"):
            jitter = (values.seed.to_numpy() - 1) * .12 + (j - 1) * .2
            ax.scatter(rare*100 + jitter, values[metric], s=17, alpha=.55,
                       color=COLORS[method], edgecolors="none", zorder=4)
    ax.set_xticks([2, 5, 10])
    ax.set_xlim(1, 11)
    ax.set_ylim(limits)
    ax.set_ylabel(ylabel)
    ax.grid(axis="y", color="#E1E5E8", lw=.7)
    ax.spines[["top", "right"]].set_visible(False)
    for side in ["left", "bottom"]:
        ax.spines[side].set_color("#C1C8CE")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results/mini/formal"))
    args = parser.parse_args()
    folder = (ROOT / args.out).resolve() if not args.out.is_absolute() else args.out
    frame = pd.read_csv(folder / "metrics_long.csv")
    frame = frame[frame.phase == "final"]
    destination = folder / "figures"
    destination.mkdir(exist_ok=True)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "axes.titlesize": 12, "axes.labelsize": 10,
                         "figure.facecolor": "white", "savefig.facecolor": "white"})
    fig, axes = plt.subplots(2, 3, figsize=(12, 7.2))
    metrics = [("ari", "Adjusted Rand index", (-.06, 1.06)),
               ("rare_f1_oracle_mapping", "Rare-domain F1 (oracle matching)", (-.06, 1.06)),
               ("shared_domain_conditional_jsd", "Conditional JSD (lower is better)", (-.06, 1.06))]
    for row, readout in enumerate(["kmeans_readout", "prototype_readout"]):
        subset = frame[frame.readout == readout]
        for col, (metric, ylabel, limits) in enumerate(metrics):
            draw(axes[row, col], subset, metric, ylabel, limits)
            if row == 1:
                axes[row, col].set_xlabel("Rare domain in affected slide (%)")
        axes[row, 0].set_title("Embedding + K-means (K=4)" if row == 0 else "Learned prototype hierarchy (K=4)", loc="left", fontweight="bold", pad=14)
    fig.suptitle("Strong global clustering does not guarantee rare-domain recovery", x=.07, y=.99, ha="left", fontsize=16, fontweight="bold")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(.59, .94), ncol=3, frameon=False)
    fig.text(.07, .015, "Synthetic mechanism model only. 3 paired seeds; 1,728 cells/run; 20 epochs; no scGPT. Points: all seeds; lines: means; bars: sample SD.", fontsize=8.5, color="#596672")
    fig.subplots_adjust(left=.075, right=.98, top=.85, bottom=.11, hspace=.43, wspace=.32)
    for ext in ["png", "pdf"]:
        fig.savefig(destination / f"mini_readouts.{ext}", dpi=180)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.5))
    subset = frame[frame.readout == "kmeans_readout"]
    draw(axes[0], subset, "used_prototypes", "Number of used prototypes (of 16)", (0, 17))
    draw(axes[1], subset, "largest_prototype_fraction", "Largest prototype fraction", (-.03, 1.13))
    for ax in axes:
        ax.set_xlabel("Rare domain in affected slide (%)")
    fig.suptitle("Assignment balancing and prototype collapse", x=.075, ha="left", fontsize=16, fontweight="bold")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(.56, .91), ncol=3, frameon=False)
    fig.text(.075, .025, "All 27 fixed runs. Prototype collapse concerns the prediction head; K-means can still recover residual embedding structure.", fontsize=8.5, color="#596672")
    fig.subplots_adjust(left=.085, right=.98, top=.77, bottom=.18, wspace=.32)
    for ext in ["png", "pdf"]:
        fig.savefig(destination / f"mini_collapse.{ext}", dpi=180)
    plt.close(fig)
    print(destination)


if __name__ == "__main__":
    main()
