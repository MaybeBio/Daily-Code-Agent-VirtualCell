#!/usr/bin/env python
"""Compute the three reported GO metrics (OR, AUROC, AUPRC) on the fixed universe."""
import argparse
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "scripts"))
import method_labels as M                                      # noqa: E402
import plot_go_boxplots as B

KEEP = [("go_or", "Fisher odds ratio", 1.0, "no enrichment (1.0)"),
        ("go_auroc", "GO AUROC", 0.5, "random (0.5)"),
        ("go_auprc", "GO AUPRC", None, None)]
DROPPED = ["go_fisher_p", "go_auroc_p", "go_precision_all_edges"]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--topk", action="store_true")
    args = ap.parse_args()
    B.TOPK = args.topk
    B.RESULTS = os.path.join(HERE, "results", "topk" if args.topk else "")
    B.SWEEP_COL = "top_k" if args.topk else "target_density"
    sweep, pre = B.SWEEP_COL, ("topk_" if args.topk else "")

    d = pd.read_csv(os.path.join(B.RESULTS, "fixed_universe_summary.csv"))
    d = d[~d["missing_run"].astype(bool)].copy()
    d["coverage"] = d["n_genes_covered"] / d["n_genes_universe"]

    keep_cols = ["dataset", "method", sweep, "lam", "go_or", "go_auroc", "go_auprc",
                 "go_or_methodspace", "go_overlap", "go_n_ref_pairs",
                 "n_genes_covered", "n_genes_universe", "coverage"]
    out = d[keep_cols].rename(columns={"go_or": "go_or_fixed_universe"})
    path = os.path.join(HERE, "results", f"{pre}go_selected_metrics.csv")
    out.to_csv(path, index=False)
    print(f"wrote {path}  ({len(out)} rows)")

    print(f"\n=== does the fixed universe reorder the methods? ({sweep} arm) ===")
    rs = []
    for _, g in d.groupby(["dataset", sweep]):
        g = g.dropna(subset=["go_or", "go_or_methodspace"])
        if len(g) >= 6:
            rs.append(spearmanr(g["go_or"], g["go_or_methodspace"]).correlation)
    rs = np.array([r for r in rs if r == r])
    print(f"  within-block Spearman(fixed OR, published OR): median {np.median(rs):+.3f}, "
          f"IQR [{np.percentile(rs, 25):+.3f}, {np.percentile(rs, 75):+.3f}], n={len(rs)}")

    pooled = d.groupby("method")[["go_or", "go_or_methodspace", "coverage"]].median().dropna()
    pooled["rank_fixed"] = pooled["go_or"].rank(ascending=False)
    pooled["rank_published"] = pooled["go_or_methodspace"].rank(ascending=False)
    pooled["move"] = pooled["rank_published"] - pooled["rank_fixed"]
    print(f"  pooled method ranking, Spearman = "
          f"{spearmanr(pooled.rank_fixed, pooled.rank_published).correlation:+.3f}")
    movers = pooled.reindex(pooled["move"].abs().sort_values(ascending=False).index).head(10)
    print("\n  biggest movers (positive = gains places under the fixed universe):")
    print(movers[["coverage", "go_or_methodspace", "go_or", "rank_published",
                  "rank_fixed", "move"]].round(3).to_string())

    # figure: one panel per kept metric, box over datasets per method
    methods = [m for m in B.METHODS_COEXP + [B.BASELINE_COEXP] if m in set(d.method)]
    fig, axes = plt.subplots(len(KEEP), 1, figsize=(max(8, .36 * len(methods)), 8.6),
                             sharex=True)
    for ax, (col, label, ref, ref_lab) in zip(axes, KEEP):
        wide = d.groupby(["dataset", "method"])[col].mean().unstack().reindex(columns=methods)
        ax.set_axisbelow(True)
        ax.yaxis.grid(True, color=B.GRID, lw=.7)
        if ref is not None:
            ax.axhline(ref, color=B.INK_MUTED, lw=1.0, ls=(0, (4, 3)), zorder=1)
        data = [wide[m].dropna().values for m in methods]
        bp = ax.boxplot(data, positions=range(len(methods)), widths=.6, showfliers=False,
                        patch_artist=True, medianprops=dict(lw=1.6), zorder=2)
        for i, m in enumerate(methods):
            c = B.colour_of(m)
            bp["boxes"][i].set(facecolor=c, alpha=.16, edgecolor=c, lw=1.2)
            bp["medians"][i].set_color(c)
        ax.set_ylabel(label, fontsize=9, color=B.INK)
        if ref_lab:
            ax.text(.995, .04, ref_lab, transform=ax.transAxes, ha="right",
                    fontsize=7, color=B.INK_MUTED)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.tick_params(labelsize=7.5, colors=B.INK_MUTED)
    axes[-1].set_xticks(range(len(methods)))
    axes[-1].set_xticklabels([B.DISPLAY.get(m, M.reading(m)) for m in methods],
                             rotation=45, ha="right", fontsize=7.5)
    arm = "top-K sweep" if args.topk else "density sweep"
    fig.suptitle(f"GO metrics kept · {arm}\nodds ratio on the fixed response "
                 f"universe; AUROC and AUPRC are universe-invariant",
                 fontsize=9.5, y=.998)
    fig.tight_layout(rect=(0, 0, 1, .955))
    png = os.path.join(HERE, "paper", "figures", f"{pre}go_selected_metrics.png")
    fig.savefig(png, dpi=200)
    plt.close(fig)
    print(f"\nwrote {png}")
    print(f"dropped from the report: {', '.join(DROPPED)}")


if __name__ == "__main__":
    main()
