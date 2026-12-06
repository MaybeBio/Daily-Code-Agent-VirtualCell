"""Draw original-style Figure 2a-d from the new FC/organ ablation grid."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import pandas as pd

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled")
ROOT = BASE / "original_figure2_grid"
LABELS = {
    "full": "CC-VAE", "no_adv": "No adversarial module", "no_cross_adv": "No cross-branch",
    "no_cancer_adv": "No cancer invariance", "no_retention": "No retention",
    "no_struct": "No structure", "no_orth": "No orthogonality", "no_hierarchy": "No hierarchy",
    "no_residual": "No residual", "split_only": "Split only", "shuffle": "Shuffled IDs",
    "matched_scvi": "scVI",
}
ORDER = list(LABELS)


def load():
    rows = [json.loads(p.read_text()) for p in (ROOT / "runs").rglob("metrics.json")]
    frame = pd.DataFrame(rows)
    expected = 2 * 5 * 3 * len(ORDER)
    if len(frame) != expected:
        raise RuntimeError(f"Incomplete original Figure 2 grid: {len(frame)}/{expected}")
    frame["Method"] = frame["variant"].map(LABELS)
    frame["fc"] = frame["fc"].astype(float)
    frame["organs"] = frame["organs"].astype(int)
    frame.to_csv(ROOT / "original_figure2_metrics.csv", index=False)
    return frame


def ranking(frame):
    methods = [LABELS[x] for x in ORDER]
    avg = frame.groupby("Method")[["ARI", "Silhouette_Bio", "F1_DEG"]].mean().reindex(methods)
    ranks = avg.rank(ascending=False, method="min")
    ranks["Overall_Score"] = ranks[["ARI", "Silhouette_Bio", "F1_DEG"]].mean(axis=1)
    ranks["Overall"] = ranks["Overall_Score"].rank(ascending=True, method="min")
    combined = pd.concat([avg, ranks.add_suffix("_Rank")], axis=1)
    combined.to_csv(ROOT / "Ranking_Data.csv")
    return avg, ranks


def main():
    frame = load()
    avg, ranks = ranking(frame)
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
                         "font.size": 7, "axes.titlesize": 8, "axes.labelsize": 7,
                         "xtick.labelsize": 6, "ytick.labelsize": 6, "legend.fontsize": 6,
                         "pdf.fonttype": 42, "ps.fonttype": 42})
    sns.set_style("white")
    palette = sns.color_palette("husl", len(ORDER))
    palette[0] = (0.298, 0.447, 0.690)  # original CC-VAE blue
    palette[-1] = (0.580, 0.404, 0.741)  # original scVI purple
    color_map = {LABELS[v]: palette[i] for i, v in enumerate(ORDER)}
    fig = plt.figure(figsize=(16, 11))
    outer = fig.add_gridspec(2, 3, height_ratios=[1, 1.15], hspace=0.18, wspace=0.25,
                             top=0.84, bottom=0.08)
    metrics = [("ARI", "Average ARI", "a"), ("Silhouette_Bio", "Average ASW", "b"),
               ("F1_DEG", "Average F1 (Recall@50)", "c")]
    for col, (metric, ylabel, letter) in enumerate(metrics):
        sub = outer[0, col].subgridspec(1, 2, wspace=0.2)
        for j, organs in enumerate([3, 4]):
            ax = fig.add_subplot(sub[0, j])
            data = frame[frame.organs == organs]
            for variant in ORDER:
                method = LABELS[variant]
                part = data[data.variant == variant]
                grouped = part.groupby("fc")[metric].agg(["mean", "std"]).reindex([1.2, 1.3, 1.4, 1.5, 2.0])
                ax.errorbar(grouped.index, grouped["mean"], yerr=grouped["std"], marker="o", markersize=3,
                            linewidth=1.5 if variant in ["full", "matched_scvi"] else 0.7,
                            color=color_map[method], label=method, capsize=1.5, alpha=0.95)
            ax.set_title(f"{organs} Organs"); ax.set_xlabel("FC")
            if j == 0:
                ax.set_ylabel(ylabel)
            ax.spines[["top", "right"]].set_visible(False)
        fig.text(0.02 + col * 0.327, 0.86, letter, fontsize=14, fontweight="bold")
    handles, labels = fig.axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.98), ncol=6,
               frameon=False, columnspacing=1.2, handlelength=1.5)
    # Original-style ranking dotplot; best overall method is at the bottom, as in the source figure.
    ax = fig.add_subplot(outer[1, :])
    ordered = ranks.sort_values("Overall", ascending=True).index.tolist()
    display = []
    for method in ordered:
        for metric, label in [("ARI", "ARI"), ("Silhouette_Bio", "ASW"),
                              ("F1_DEG", "F1"), ("Overall", "Overall")]:
            rank = float(ranks.loc[method, metric])
            display.append({"Method": method, "Metric": label, "Rank": rank,
                            "Strength": len(ORDER) + 1 - rank})
    plot = pd.DataFrame(display)
    plot["Method"] = pd.Categorical(plot["Method"], categories=ordered, ordered=True)
    plot["Metric"] = pd.Categorical(plot["Metric"], categories=["ARI", "ASW", "F1", "Overall"], ordered=True)
    sns.scatterplot(data=plot, x="Metric", y="Method", size="Strength", hue="Strength",
                    palette="coolwarm", sizes=(70, 500), legend=False, edgecolor="black", linewidth=.4, ax=ax)
    for _, row in plot.iterrows():
        ax.text(row["Metric"], row["Method"], str(int(row["Rank"])), ha="center", va="center",
                fontsize=7, color="white" if row["Strength"] > len(ORDER) / 2 else "black")
    ax.invert_yaxis(); ax.set_xlabel(""); ax.set_ylabel(""); ax.grid(True, linestyle="--", alpha=.35)
    fig.text(0.02, 0.44, "d", fontsize=14, fontweight="bold")
    fig.savefig(ROOT / "Figure2_original_style_reproduction.png", dpi=350, bbox_inches="tight")
    fig.savefig(ROOT / "Figure2_original_style_reproduction.svg", bbox_inches="tight")
    fig.savefig(ROOT / "Figure2_original_style_reproduction.pdf", bbox_inches="tight")
    print("WROTE original-style Figure 2 with", len(frame), "metric rows")


if __name__ == "__main__":
    main()
