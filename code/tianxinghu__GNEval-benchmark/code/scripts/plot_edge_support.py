#!/usr/bin/env python
"""Bar plot of mean per-regulator edge support rate per dataset."""
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MIN_REG = 10
METHODS = ["GenePT", "scGPT", "gene2vec", "scFoundation", "Geneformer"]
DENSITIES = [0.05, 0.10, 0.15]
DENS_COLORS = {0.05: "#a6cee3", 0.10: "#3182bd", 0.15: "#08306b"}


def main():
    d = pd.read_csv(os.path.join(HERE, "results", "edge_support_rate_summary.csv"))
    d = d[(d["n_regulators_testable"] >= MIN_REG) & (d["de_test"] == "sceptre")].copy()

    order = (d.groupby("dataset")["mean_edge_support_rate"]
               .mean().sort_values(ascending=False).index.tolist())
    n = len(order)
    ncol = 3
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.6 * ncol, 3.4 * nrow))
    axes = np.atleast_1d(axes).ravel()

    x = np.arange(len(METHODS))
    w = 0.26
    for ax, ds in zip(axes, order):
        sub = d[d.dataset == ds]
        nreg = int(sub["n_regulators_testable"].max())
        for k, td in enumerate(DENSITIES):
            vals = [sub[(sub.source == m) & (np.isclose(sub.target_density, td))]
                    ["mean_edge_support_rate"].mean() for m in METHODS]
            vals = [0 if pd.isna(v) else v for v in vals]
            ax.bar(x + (k - 1) * w, vals, w, label=f"{td:g}", color=DENS_COLORS[td])
        ax.set_title(f"{ds}  (n_reg={nreg})", fontsize=10)
        ax.set_xticks(x)
        ax.set_xticklabels(METHODS, rotation=40, ha="right", fontsize=8)
        ax.set_ylabel("mean edge support rate", fontsize=8)
        ax.grid(axis="y", alpha=0.3)
        ax.legend(fontsize=8, title="target density")

    for ax in axes[n:]:
        ax.axis("off")

    fig.suptitle("Mean per-regulator edge support rate — sceptre DE  "
                 "(n_regulators_testable ≥ 10)", fontsize=13, y=1.005)
    fig.tight_layout()
    out = os.path.join(HERE, "paper", "figures", "edge_support_rate_barplot.png")
    fig.savefig(out, dpi=150, bbox_inches="tight")
    print(f"datasets kept ({n}): {order}")
    print(f"saved -> {out}")


if __name__ == "__main__":
    main()
