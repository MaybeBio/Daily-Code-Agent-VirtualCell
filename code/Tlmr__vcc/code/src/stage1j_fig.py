"""Figure for Stage 1: what was measured, what it can possibly be.

Reads the artifacts written by stage1j.py, stage1j_diag.py and
stage1j_reliability.py; draws nothing it did not read.

Run: python -m src.stage1j_fig --line K562_essential
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

REPORTS = Path("reports")
FIGS = REPORTS / "figs"
BLUE, ORANGE, GREEN, INK, MUTED, GRID = "#2a78d6", "#eb6834", "#2f9e6f", "#1a1a19", "#6b6a63", "#e6e5df"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--line", default="K562_essential")
    args = ap.parse_args()
    line = args.line
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    rel = pd.read_csv(REPORTS / f"stage1j_reliability_{line}.csv")
    relsum = json.load(open(REPORTS / f"stage1j_reliability_{line}.json"))
    gate = pd.read_csv(REPORTS / f"stage1j_{line}_unstratified_floor_summary.csv")
    syn = pd.read_csv(REPORTS / "stage1j_synthetic.csv")

    plt.rcParams.update({"font.size": 9, "axes.edgecolor": GRID, "axes.labelcolor": INK,
                         "xtick.color": MUTED, "ytick.color": MUTED,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 3.8), facecolor="#fcfcfb")
    for ax in axes:
        ax.set_facecolor("#fcfcfb"); ax.grid(True, color=GRID, linewidth=0.6); ax.set_axisbelow(True)

    ax = axes[0]
    bins = np.linspace(-0.3, 1.0, 50)
    ax.hist(rel.r_half, bins=bins, color=BLUE, alpha=0.8, label="all 8,562 genes")
    ax.hist(rel.r_half_top_genes.dropna(), bins=bins, histtype="step", color=ORANGE,
            linewidth=2, label="top 200 genes (selected on the other half)")
    ax.axvline(rel.r_half.median(), color=BLUE, linewidth=1, linestyle="--")
    ax.set_xlabel("correlation between two halves of the SAME perturbation")
    ax.set_ylabel("perturbations")
    ax.set_title(f"{line}: does a profile reproduce?", loc="left", color=INK)
    ax.legend(frameon=False, fontsize=7.5)

    ax = axes[1]
    best = gate.sort_values("pdisc").groupby("estimator", as_index=False).first()
    best = best.sort_values("pdisc", ascending=False)
    y = np.arange(len(best))
    ax.barh(y, best.pdisc, color=BLUE, height=0.6)
    ax.set_yticks(y); ax.set_yticklabels(best.estimator, fontsize=8)
    ax.axvline(0.5, color=MUTED, linewidth=1, linestyle="--")
    ax.axvline(relsum["pdisc_replicate_ceiling"], color=ORANGE, linewidth=2)
    ax.text(relsum["pdisc_replicate_ceiling"] + 0.01, len(best) - 0.4,
            "replicate ceiling", color=ORANGE, fontsize=7.5)
    ax.text(0.5 - 0.01, -0.45, "chance", color=MUTED, fontsize=7.5, ha="right")
    ax.set_xlim(0, 0.62)
    ax.set_xlabel("perturbation discrimination (0 = perfect, 0.5 = chance)")
    ax.set_title("held out: every estimator sits at chance", loc="left", color=INK)

    ax = axes[2]
    for est, c in (("dense", BLUE), ("support", ORANGE)):
        d = syn[syn.estimator == est].sort_values("coverage")
        for noise, ls in ((0.0, "-"), (0.2, "--")):
            dd = d[d.noise == noise]
            ax.plot(dd.coverage, dd.col_corr_test, ls, color=c, marker="o", markersize=4,
                    linewidth=1.6, label=f"{est}, noise {noise:g}")
    ax.set_xlabel("fraction of genes perturbed (synthetic system)")
    ax.set_ylabel("correlation on held-out perturbations")
    ax.set_xticks([0.5, 0.75, 1.0])
    ax.set_xticklabels(["0.5", "0.75", "1.0\n(in-sample)"])
    ax.set_title("synthetic: the estimator itself works", loc="left", color=INK)
    ax.legend(frameon=False, fontsize=7)
    fig.tight_layout()
    fig.savefig(FIGS / f"stage1j_{line}.png", dpi=150)
    print(f"wrote reports/figs/stage1j_{line}.png")


if __name__ == "__main__":
    main()
