"""Plot original-style Figure 2 using medians only and at most four ablations."""
import json
from pathlib import Path

import fitz
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import pandas as pd

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled")
METHOD_LABELS = {"original_ccvae": "CC-VAE", "scvi_default": "scVI", "Uncorrected": "Uncorrected",
                 "Harmony": "Harmony", "BBKNN": "BBKNN", "full": "CC-VAE", "no_adv": "No adversarial",
                 "no_hierarchy": "No hierarchy", "no_residual": "No residual", "no_struct": "No structure"}
BASELINE_ORDER = ["Uncorrected", "Harmony", "BBKNN", "scvi_default", "original_ccvae"]
ABLATION_ORDER = ["no_struct", "no_residual", "no_hierarchy", "no_adv", "scvi_default", "full"]
ABLATION_VARIANTS = ["full", "no_adv", "no_hierarchy", "no_residual", "no_struct"]


def load_metrics(folder):
    rows = [json.loads(p.read_text()) for p in folder.rglob("metrics.json")]
    return pd.DataFrame(rows)


def median_rank(frame, variants, output):
    med = frame[frame.variant.isin(variants)].groupby(["variant", "fc", "organs"])[
        ["ARI", "Silhouette_Bio", "F1_DEG"]].median().reset_index()
    med.to_csv(output, index=False)
    overall = frame[frame.variant.isin(variants)].groupby("variant")[["ARI", "Silhouette_Bio", "F1_DEG"]].median()
    ranks = overall.rank(ascending=False, method="min")
    ranks["Overall_Score"] = ranks[["ARI", "Silhouette_Bio", "F1_DEG"]].mean(axis=1)
    ranks["Overall"] = ranks["Overall_Score"].rank(ascending=True, method="min")
    return med, ranks


def median_rank_by_organ(frame, variants):
    outputs = []
    for organs, group in frame[frame.variant.isin(variants)].groupby("organs"):
        overall = group.groupby("variant")[["ARI", "Silhouette_Bio", "F1_DEG"]].median()
        ranks = overall.rank(ascending=False, method="min")
        for metric in ["ARI", "Silhouette_Bio", "F1_DEG"]:
            ranks[f"{metric}_median"] = overall[metric]
        ranks["Overall_Score"] = ranks[["ARI", "Silhouette_Bio", "F1_DEG"]].mean(axis=1)
        ranks["Overall"] = ranks["Overall_Score"].rank(ascending=True, method="min")
        ranks.insert(0, "organs", organs)
        outputs.append(ranks.reset_index())
    return pd.concat(outputs, ignore_index=True)


def plot(frame, variants, ordered, output_stem, rank_output):
    med, ranks = median_rank(frame, variants, rank_output)
    median_rank_by_organ(frame, variants).to_csv(output_stem.parent / "ranking_medians_by_organ.csv", index=False)
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
                         "font.size": 7, "axes.titlesize": 8, "axes.labelsize": 7,
                         "xtick.labelsize": 6, "ytick.labelsize": 6, "legend.fontsize": 6,
                         "pdf.fonttype": 42, "ps.fonttype": 42})
    palette = sns.color_palette("deep", len(variants))
    colors = {v: palette[i] for i, v in enumerate(variants)}
    colors["full"] = (0.298, 0.447, 0.690)
    colors["original_ccvae"] = (0.298, 0.447, 0.690)
    colors["scvi_default"] = (0.580, 0.404, 0.741)
    colors["Uncorrected"] = (0.85, 0.65, 0.13)
    colors["Harmony"] = (0.22, 0.65, 0.29)
    colors["BBKNN"] = (0.80, 0.24, 0.24)
    fig = plt.figure(figsize=(20, 10))
    outer = fig.add_gridspec(2, 3, height_ratios=[1, 1.15], hspace=.2, wspace=.25, top=.84, bottom=.08)
    for col, (metric, ylabel, letter) in enumerate([("ARI", "Average ARI", "a"),
                                                   ("Silhouette_Bio", "Average ASW", "b"),
                                                   ("F1_DEG", "Average F1 (Recall@50)", "c")]):
        sub = outer[0, col].subgridspec(1, 3, wspace=.25)
        for j, organs in enumerate([2, 3, 4]):
            ax = fig.add_subplot(sub[0, j])
            for variant in ordered:
                part = med[med.variant == variant]
                for organ in [organs]:
                    z = part[part.organs == organ].set_index("fc").reindex([1.2, 1.3, 1.4, 1.5, 2.0])
                    ax.plot(z.index, z[metric], marker="o", markersize=3,
                            linewidth=1.5 if variant in ["full", "original_ccvae", "scvi_default"] else .9,
                            color=colors[variant], label=METHOD_LABELS[variant])
            ax.set_title(f"{organs} Organs"); ax.set_xlabel("FC")
            if j == 0:
                ax.set_ylabel(ylabel)
            ax.spines[["top", "right"]].set_visible(False)
        fig.text(.02 + col * .327, .86, letter, fontsize=14, fontweight="bold")
    handles, labels = fig.axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(.5, .98), ncol=len(ordered),
               frameon=False, handlelength=1.5, columnspacing=1.5)
    ax = fig.add_subplot(outer[1, :])
    ordered_methods = ranks.sort_values("Overall", ascending=True).index.tolist()
    records = []
    for method in ordered_methods:
        for metric, label in [("ARI", "ARI"), ("Silhouette_Bio", "ASW"), ("F1_DEG", "F1"), ("Overall", "Overall")]:
            rank = float(ranks.loc[method, metric])
            records.append({"Method": method, "Metric": label, "Rank": rank,
                            "Strength": len(variants) + 1 - rank})
    plot_data = pd.DataFrame(records)
    plot_data["Method"] = pd.Categorical(plot_data["Method"], categories=ordered_methods, ordered=True)
    plot_data["Metric"] = pd.Categorical(plot_data["Metric"], categories=["ARI", "ASW", "F1", "Overall"], ordered=True)
    sns.scatterplot(data=plot_data, x="Metric", y="Method", size="Strength", hue="Strength",
                    palette="coolwarm", sizes=(70, 500), legend=False, edgecolor="black", linewidth=.4, ax=ax)
    for _, row in plot_data.iterrows():
        ax.text(row.Metric, row.Method, str(int(row.Rank)), ha="center", va="center", fontsize=7,
                color="white" if row.Strength in [1, 2, len(variants) - 1, len(variants)] else "black")
    ax.invert_yaxis(); ax.set_xlabel(""); ax.set_ylabel("")
    ax.set_yticks(np.arange(len(ordered_methods)))
    ax.set_yticklabels([METHOD_LABELS[x] for x in ordered_methods])
    ax.grid(True, linestyle="--", alpha=.35)
    fig.text(.02, .44, "d", fontsize=14, fontweight="bold")
    for ext in ["png", "svg", "pdf"]:
        fig.savefig(output_stem.with_suffix("." + ext), dpi=350 if ext == "png" else None, bbox_inches="tight")
    plt.close(fig)
    pdf = fitz.open(output_stem.with_suffix(".pdf")); metadata = pdf.metadata
    metadata.update({"title": "Original-style Figure 2 median ablation comparison",
                     "author": "GPB-D-26-00334 authors", "subject": "Median ARI, ASW, DEG-F1 and rank-based Overall",
                     "creator": "Matplotlib"})
    pdf.set_metadata(metadata); pdf.save(output_stem.with_suffix(".tmp.pdf")); pdf.close()
    output_stem.with_suffix(".tmp.pdf").replace(output_stem.with_suffix(".pdf"))
    return med, ranks


def main():
    baseline = load_metrics(BASE / "original_figure2_baseline" / "runs")
    ablation = load_metrics(BASE / "original_figure2_ablation4" / "runs")
    scvi = baseline[baseline.variant == "scvi_default"]
    ablation = pd.concat([ablation, scvi], ignore_index=True)
    baseline.to_csv(BASE / "original_figure2_baseline" / "all_metrics.csv", index=False)
    ablation.to_csv(BASE / "original_figure2_ablation4" / "all_metrics.csv", index=False)
    if len(baseline) != 225 or len(ablation) != 450:
        raise RuntimeError(f"Incomplete runs: baseline={len(baseline)}/225, ablation+scVI={len(ablation)}/450")
    plot(baseline, BASELINE_ORDER, ["Uncorrected", "Harmony", "BBKNN", "scvi_default", "original_ccvae"],
         BASE / "original_figure2_baseline" / "Figure2_original_medians",
         BASE / "original_figure2_baseline" / "median_metrics.csv")
    plot(ablation, ABLATION_ORDER, ["no_struct", "no_residual", "no_hierarchy", "no_adv", "scvi_default", "full"],
         BASE / "original_figure2_ablation4" / "Figure2_ablation4_medians",
         BASE / "original_figure2_ablation4" / "median_metrics.csv")
    for folder in ["original_figure2_baseline", "original_figure2_ablation4"]:
        ranks = median_rank(load_metrics(BASE / folder / "runs") if folder.endswith("baseline") else ablation,
                            BASELINE_ORDER if folder.endswith("baseline") else ABLATION_ORDER,
                            BASE / folder / "median_metrics.csv")[1]
        ranks.to_csv(BASE / folder / "ranking_medians.csv")
    print("WROTE median-only original and four-ablation figures")


if __name__ == "__main__":
    main()
