"""Create median-only baseline/ablation Figure 2 and full scIB heatmap."""
import json
from pathlib import Path

import fitz
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import pandas as pd

from plot_original_figure2_medians import plot, METHOD_LABELS

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled")
METHOD_LABELS.update({"scgpt": "scGPT", "geneformer": "Geneformer", "seurat_v5": "Seurat v5",
                      "scANVI": "scANVI", "scPoli": "scPoli"})
BASELINE = ["original_ccvae", "scvi_default", "Uncorrected", "Harmony", "BBKNN"]
ABLATION = ["full", "no_adv", "no_hierarchy", "no_residual", "no_struct"]
EXTENDED = ABLATION + ["scvi_default", "scgpt", "geneformer", "seurat_v5", "scANVI", "scPoli"]
COMBINED_ORDER = ["Uncorrected", "Harmony", "BBKNN", "original_ccvae", "scvi_default",
                  "full", "no_adv", "no_hierarchy", "no_residual", "no_struct",
                  "seurat_v5", "scANVI", "scPoli", "scgpt", "geneformer"]


def load(folder):
    return pd.DataFrame([json.loads(p.read_text()) for p in (BASE / folder / "runs").rglob("metrics.json")])


def metadata_pdf(path):
    doc = fitz.open(path); m = doc.metadata
    m.update({"title": "Median original-style ablation and scIB evaluation",
              "author": "GPB-D-26-00334 authors", "subject": "Median metrics, no error intervals",
              "creator": "Matplotlib"})
    doc.set_metadata(m); doc.save(path.with_suffix(".tmp.pdf")); doc.close()
    path.with_suffix(".tmp.pdf").replace(path)


def main():
    baseline = load("original_figure2_baseline")
    ablation = load("original_figure2_ablation4")
    foundation = load("original_figure2_foundation")
    other = load("original_figure2_other_models")
    scvi = baseline[baseline.variant == "scvi_default"]
    extended = pd.concat([ablation, scvi, foundation, other], ignore_index=True)
    if len(baseline) != 225 or len(extended) != 495:
        raise RuntimeError(f"Incomplete metrics: baseline={len(baseline)}/225, extended={len(extended)}/495")
    baseline.to_csv(BASE / "original_figure2_baseline" / "all_metrics.csv", index=False)
    extended.to_csv(BASE / "original_figure2_ablation4" / "all_metrics.csv", index=False)
    _, baseline_ranks = plot(baseline, BASELINE, ["Uncorrected", "Harmony", "BBKNN", "scvi_default", "original_ccvae"],
         BASE / "original_figure2_baseline" / "Figure2_original_medians",
         BASE / "original_figure2_baseline" / "median_metrics.csv")
    baseline_ranks.to_csv(BASE / "original_figure2_baseline" / "ranking_medians.csv")
    _, ablation_ranks = plot(extended, EXTENDED, ["no_struct", "no_residual", "no_hierarchy", "no_adv", "scvi_default", "full",
                              "scgpt", "geneformer", "seurat_v5", "scANVI", "scPoli"],
         BASE / "original_figure2_ablation4" / "Figure2_ablation4_medians",
         BASE / "original_figure2_ablation4" / "median_metrics.csv")
    ablation_ranks.to_csv(BASE / "original_figure2_ablation4" / "ranking_medians.csv")
    metadata_pdf(BASE / "original_figure2_baseline" / "Figure2_original_medians.pdf")
    metadata_pdf(BASE / "original_figure2_ablation4" / "Figure2_ablation4_medians.pdf")
    metrics = ["scib_kBET", "scib_iLISI", "scib_cLISI", "scib_GraphConn", "scib_ASW_batch",
               "scib_ASW_label", "scib_Overall_bio", "scib_Overall_batch", "scib_Overall_score"]
    rows = []
    for folder, frame in [("original_figure2_baseline", baseline), ("original_figure2_ablation4", extended)]:
        summary = frame.groupby("variant")[metrics].median()
        summary.to_csv(BASE / folder / "scib_median_summary.csv")
        by_organ = frame.groupby(["organs", "variant"])[metrics].median().reset_index()
        by_organ.to_csv(BASE / folder / "scib_median_by_organ.csv", index=False)
        fig, ax = plt.subplots(figsize=(11, 6))
        sns.heatmap(summary, cmap="vlag", center=0.5, annot=True, fmt=".3f", linewidths=.5,
                    cbar_kws={"label": "Median score"}, ax=ax)
        ax.set_xlabel(""); ax.set_ylabel("")
        ax.set_xticklabels([x.replace("scib_", "") for x in metrics], rotation=35, ha="right")
        ax.set_yticklabels([METHOD_LABELS[x] for x in summary.index])
        fig.tight_layout()
        fig.savefig(BASE / folder / "scib_median_heatmap.png", dpi=350, bbox_inches="tight")
        fig.savefig(BASE / folder / "scib_median_heatmap.svg", bbox_inches="tight")
        fig.savefig(BASE / folder / "scib_median_heatmap.pdf", bbox_inches="tight")
        plt.close(fig)
        metadata_pdf(BASE / folder / "scib_median_heatmap.pdf")
    combined = pd.concat([baseline, extended[extended.variant != "scvi_default"]], ignore_index=True)
    if len(combined) != 675 or combined.variant.nunique() != 15:
        raise RuntimeError("Combined scIB grid must contain 675 rows and 15 methods")
    combined_dir = BASE / "original_figure2_all_models"
    combined_dir.mkdir(exist_ok=True)
    combined.to_csv(combined_dir / "all_metrics.csv", index=False)
    summary = combined.groupby("variant")[metrics].median().reindex(COMBINED_ORDER)
    summary.to_csv(combined_dir / "scib_median_summary.csv")
    by_organ = combined.groupby(["organs", "variant"])[metrics].median().reset_index()
    by_organ.to_csv(combined_dir / "scib_median_by_organ.csv", index=False)
    fig, ax = plt.subplots(figsize=(12, 7.5))
    sns.heatmap(summary, cmap="vlag", center=0.5, annot=True, fmt=".3f", linewidths=.5,
                cbar_kws={"label": "Median score"}, ax=ax)
    ax.set_title("All 15 methods | median scIB metrics across 2/3/4 organs")
    ax.set_xlabel(""); ax.set_ylabel("")
    ax.set_xticklabels([x.replace("scib_", "") for x in metrics], rotation=35, ha="right")
    combined_labels = {"original_ccvae": "Original CC-VAE", "full": "HD-CC-VAE (full)",
                       "scvi_default": "Default scVI"}
    ax.set_yticklabels([combined_labels.get(x, METHOD_LABELS[x]) for x in summary.index])
    fig.tight_layout()
    for ext in ["png", "svg", "pdf"]:
        fig.savefig(combined_dir / f"scib_median_heatmap.{ext}", dpi=350 if ext == "png" else None,
                    bbox_inches="tight")
    plt.close(fig)
    metadata_pdf(combined_dir / "scib_median_heatmap.pdf")
    print("WROTE combined 15-method scIB grid and heatmap")
    print("WROTE median baseline/ablation figures and full scIB heatmaps")


if __name__ == "__main__":
    main()
