#!/usr/bin/env python
"""Standard plots of a benchmark run.

Reads ``benchmark_metrics.csv`` and writes, for every metric and test set size,

  heatmap_<metric>_sub<size>.pdf   models by datasets, sorted by the mean over the datasets
  ranking_<metric>_sub<size>.pdf   mean rank of every model, with its rank in each dataset
  runs_<metric>_sub<size>.pdf      score of every run, best first
  list_effect_<metric>_sub<size>.pdf   score of every method without and with the list of
                                   candidate cell types, per dataset

and, from ``category_flows.csv`` beside the metrics if there is one,

  category_flows_sub<size>.pdf     per method, where the cells go from their prediction category
                                   without the list to that with it

With ``run_categories.csv`` beside the metrics, the last three plots group the methods by their
category.

    plot_results.py --input results/benchmark_metrics.csv --output results/plots
"""
import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mpatches  # noqa: E402
import matplotlib.path as mpath  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from util.categories import CATEGORIES, CATEGORY_STYLE  # noqa: E402
from util.runs import method_of, setting_of  # noqa: E402

METRICS = {
    "balanced_accuracy": "Balanced accuracy",
    "accuracy": "Accuracy",
    "macro_f1": "Macro F1",
    "lin_avg_similarity": "Lin similarity",
    "agreement_score": "Agreement score",
}
ROW_HEIGHT = 0.28  # inches per model
REFERENCE_LINE = dict(color="0.3", linestyle="--", linewidth=0.9)
BAR_COLOR = "0.78"  # bars of methods without a category


def heatmap(table, title, path):
    """Models by datasets, the models sorted by their mean."""
    table = table.loc[table.mean(axis=1).sort_values(ascending=False).index]
    fig, ax = plt.subplots(figsize=(2.5 + 1.1 * table.shape[1], 1.2 + ROW_HEIGHT * len(table)))
    image = ax.imshow(table.to_numpy(dtype=float), cmap="YlGnBu", vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(table.shape[1]), table.columns, rotation=30, ha="right")
    ax.set_yticks(range(len(table)), table.index)
    for row, values in enumerate(table.to_numpy(dtype=float)):
        for column, value in enumerate(values):
            if pd.notna(value):
                ax.text(column, row, f"{value:.2f}", ha="center", va="center", fontsize=7,
                        color="white" if value > 0.6 else "black")
    ax.set_title(title)
    fig.colorbar(image, ax=ax, fraction=0.04, pad=0.02)
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def ranking(table, title, path):
    """Mean rank of every model over the datasets (1 is best) and its rank in each dataset."""
    ranks = table.rank(ascending=False, method="min")
    order = ranks.mean(axis=1).sort_values().index
    ranks = ranks.loc[order]
    fig, ax = plt.subplots(figsize=(6, 1.2 + ROW_HEIGHT * len(ranks)))
    positions = range(len(ranks))
    ax.barh(positions, ranks.mean(axis=1), color="lightgrey")
    for dataset in ranks.columns:
        ax.scatter(ranks[dataset], positions, s=18, label=dataset, zorder=3)
    ax.set_yticks(positions, ranks.index)
    ax.invert_yaxis()
    ax.set_xlabel("Rank (1 is best)")
    ax.set_title(title)
    ax.legend(title="Dataset", fontsize=7, frameon=False, loc="lower right")
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def reference_lines(ax, table):
    """The mean score of every method without settings, such as a chance baseline, as a line."""
    for model, values in table[table.index.map(setting_of) == "baseline"].iterrows():
        ax.axhline(values.mean(), label=model, **REFERENCE_LINE)


def palette(names, qualitative):
    """A colour per name, from the ``qualitative`` colour map if it has enough colours."""
    colors = plt.get_cmap(qualitative).colors
    if len(names) > len(colors):
        colors = plt.get_cmap("turbo")(np.linspace(0, 1, len(names)))
    return dict(zip(names, colors))


def labelled(method, categories):
    """The method's name, with its category if it has one."""
    return f"{method} ({categories[method]})" if method in categories else method


def by_category(methods, categories):
    """The methods ordered by category, then by name."""
    return sorted(methods, key=lambda method: (categories.get(method, ""), method))


def run_scores(table, label, title, path, categories):
    """Mean score of every run over the datasets, best first, with a dot per dataset. Runs
    without the list are hatched, and the bars are coloured by category."""
    scores = table[table.index.map(setting_of) != "baseline"]
    if scores.empty:
        return
    scores = scores.loc[scores.mean(axis=1).sort_values(ascending=False).index]
    hatched = scores.index.map(setting_of) == "unconstrained"
    fig, ax = plt.subplots(figsize=(1.6 + 0.36 * len(scores), 3.8))
    x = np.arange(len(scores))
    category_colors = palette(sorted(set(categories.values())), "Set2")
    ax.bar(x, scores.mean(axis=1), zorder=2, linewidth=0.5,
           color=[category_colors.get(categories.get(method_of(m)), BAR_COLOR)
                  for m in scores.index],
           hatch=["///" if h else "" for h in hatched],
           edgecolor=["black" if h else "white" for h in hatched])
    offsets = np.linspace(-0.27, 0.27, scores.shape[1]) if scores.shape[1] > 1 else [0.0]
    for offset, dataset in zip(offsets, scores.columns):
        ax.scatter(x + offset, scores[dataset], s=9, color="0.2", zorder=3)
    reference_lines(ax, table)
    ax.set_xticks(x, scores.index.map(method_of), rotation=45, ha="right", rotation_mode="anchor")
    ax.set_xlim(-0.6, len(scores) - 0.4)
    ax.set_ylim(0, 1)
    ax.set_ylabel(label)
    ax.set_title(title)
    handles = [mpatches.Patch(facecolor=BAR_COLOR, edgecolor="black", hatch="///",
                              label="without list"),
               mpatches.Patch(facecolor=BAR_COLOR, edgecolor="white", label="with list"),
               *(mpatches.Patch(facecolor=color, label=name)
                 for name, color in category_colors.items())]
    ax.legend(handles=handles + ax.get_legend_handles_labels()[0], fontsize=7, frameon=False,
              loc="upper right")
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def list_effect(table, label, title, path, categories):
    """Per dataset, the score of every method that ran in both settings, without and with the
    list. The legend names each method's category."""
    settings = ["unconstrained", "constrained"]
    by_setting = table.groupby([table.index.map(method_of), table.index.map(setting_of)]).mean()
    methods = by_category([m for m in by_setting.index.levels[0]
                           if all((m, s) in by_setting.index for s in settings)], categories)
    if not methods:
        return
    colors = palette(methods, "tab20")
    fig, axes = plt.subplots(1, table.shape[1], sharey=True, squeeze=False,
                             figsize=(1.4 + 2.3 * table.shape[1], 3.6))
    for ax, dataset in zip(axes[0], table.columns):
        for method in methods:
            ax.plot([0, 1], by_setting.loc[method, dataset][settings], marker="o", markersize=4,
                    linewidth=1.1, color=colors[method], label=labelled(method, categories))
        reference_lines(ax, table[[dataset]])
        ax.set_xticks([0, 1], ["without list", "with list"])
        ax.set_xlim(-0.35, 1.35)
        ax.set_ylim(0, 1)
        ax.set_title(dataset, fontsize=9)
    axes[0, 0].set_ylabel(label)
    axes[0, -1].legend(fontsize=7, frameon=False, loc="upper left", bbox_to_anchor=(1.02, 1))
    fig.suptitle(title)
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def category_sankey(ax, matrix):
    """Two columns of nodes, the shares of cells per prediction category without the list (U, the
    rows of ``matrix``) and with it (C, its columns), joined by ribbons of the cells that move.
    Shares from 0.05 on are written beside their node."""
    gap, width = 0.015, 0.08
    left, right = matrix.sum(axis=1), matrix.sum(axis=0)

    def stack(weights):
        shown = [k for k in CATEGORIES if weights[k] > 1e-9]
        scale = 1.0 - gap * (len(shown) - 1)
        pos, top = {}, 1.0
        for k in shown:
            pos[k] = (top - weights[k] * scale, top)
            top -= weights[k] * scale + gap
        return pos, scale

    lpos, scale = stack(left)
    rpos, _ = stack(right)
    lcur = {k: b for k, (_a, b) in lpos.items()}
    rcur = {k: b for k, (_a, b) in rpos.items()}
    x0, x1 = width, 1.0 - width
    xm = (x0 + x1) / 2
    color = {k: c for k, (_label, c) in CATEGORY_STYLE.items()}
    for src in CATEGORIES:
        for tgt in CATEGORIES:
            h = matrix.loc[src, tgt] * scale
            if h <= 1e-9:
                continue
            ya, yb = lcur[src], rcur[tgt]
            lcur[src] -= h
            rcur[tgt] -= h
            verts = [(x0, ya), (xm, ya), (xm, yb), (x1, yb), (x1, yb - h),
                     (xm, yb - h), (xm, ya - h), (x0, ya - h), (x0, ya)]
            codes = ([mpath.Path.MOVETO] + [mpath.Path.CURVE4] * 3 + [mpath.Path.LINETO]
                     + [mpath.Path.CURVE4] * 3 + [mpath.Path.CLOSEPOLY])
            # The two lightest colours get an edge so that their ribbons stay visible.
            pale = src in ("broad", "none")
            ax.add_patch(mpatches.PathPatch(
                mpath.Path(verts, codes), facecolor=color[src], alpha=0.9 if pale else 0.6,
                edgecolor="0.55" if pale else "none", linewidth=0.3, zorder=2))
    for pos, weights, x, ha, dx in ((lpos, left, 0.0, "right", -0.03),
                                    (rpos, right, 1.0 - width, "left", width + 0.03)):
        for k, (a, b) in pos.items():
            ax.add_patch(mpatches.Rectangle((x, a), width, b - a, facecolor=color[k],
                                            edgecolor="0.3", linewidth=0.4, zorder=3))
            if weights[k] >= 0.05:
                ax.text(x + dx, (a + b) / 2, f"{weights[k]:.2f}", ha=ha, va="center", fontsize=9)
    for x, text in ((width / 2, "U"), (1.0 - width / 2, "C")):
        ax.text(x, 1.035, text, ha="center", va="bottom", fontsize=9, fontweight="bold")
    ax.set_xlim(-0.42, 1.42)
    ax.set_ylim(-0.01, 1.01)
    ax.axis("off")


def flow_diagrams(flows, title, path, categories, columns=5):
    """A ``category_sankey`` per method, of its flows averaged over the datasets."""
    shares = flows.groupby(["method", "without_list", "with_list"])["share"].mean()
    methods = by_category(shares.index.unique("method"), categories)
    columns = min(columns, len(methods))
    rows = -(-len(methods) // columns)
    fig, axes = plt.subplots(rows, columns, squeeze=False, gridspec_kw=dict(hspace=0.35),
                             figsize=(2.3 * columns, 0.9 + 2.9 * rows))
    for ax, method in zip(axes.flat, methods):
        category_sankey(ax, shares.loc[method].unstack().reindex(index=CATEGORIES,
                                                                 columns=CATEGORIES))
        ax.set_title(labelled(method, categories), fontsize=9, pad=22)
    for ax in axes.flat[len(methods):]:
        ax.axis("off")
    handles = [mpatches.Patch(facecolor=color, edgecolor="0.3", linewidth=0.4,
                              label=text.replace("\n", " "))
               for text, color in CATEGORY_STYLE.values()]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=8)
    fig.suptitle(f"{title}\nU: without the list, C: with the list", fontsize=10, y=1,
                 va="bottom")
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--input", required=True, help="benchmark_metrics.csv of aggregate.py")
    parser.add_argument("--output", required=True, help="folder for the plots")
    args = parser.parse_args()

    beside = Path(args.input).with_name
    metrics = pd.read_csv(args.input)
    categories = ({method_of(model): category for model, category
                   in pd.read_csv(beside("run_categories.csv"), dtype=str, keep_default_na=False)
                   .itertuples(index=False)}
                  if beside("run_categories.csv").exists() else {})
    out_dir = Path(args.output)
    out_dir.mkdir(parents=True, exist_ok=True)
    for size, runs in metrics.groupby("subset_size"):
        for metric, label in METRICS.items():
            if metric not in runs.columns or runs[metric].notna().sum() == 0:
                continue
            table = runs.pivot_table(index="model", columns="dataset", values=metric)
            title = f"{label}, {int(size):,} cells per test set"
            name = f"{metric}_sub{int(size)}.pdf"
            heatmap(table, title, out_dir / f"heatmap_{name}")
            ranking(table, title, out_dir / f"ranking_{name}")
            run_scores(table, label, title, out_dir / f"runs_{name}", categories)
            list_effect(table, label, title, out_dir / f"list_effect_{name}", categories)
    if beside("category_flows.csv").exists():
        for size, flows in pd.read_csv(beside("category_flows.csv")).groupby("subset_size"):
            flow_diagrams(flows, f"Prediction categories, {int(size):,} cells per test set",
                          out_dir / f"category_flows_sub{int(size)}.pdf", categories)
    print(f"plots written to {out_dir}")


if __name__ == "__main__":
    main()
