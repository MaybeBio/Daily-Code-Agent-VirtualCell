"""Aggregate and plot the complete 18-model spatial benchmark."""
import json
from pathlib import Path

import fitz
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

from run_spatial_all_models import METHODS, MORAN_APPLICABLE

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled")
ROOT = BASE / "spatial" / "all_models_transductive"
LABELS = {"Uncorrected": "Uncorrected", "Harmony": "Harmony", "BBKNN": "BBKNN",
          "Scanorama": "Scanorama", "Seurat_v5": "Seurat v5", "original_ccvae": "Original CC-VAE",
          "scvi_default": "Default scVI", "scvi_matched": "Matched scVI", "scvi_tuned": "Tuned scVI",
          "full": "HD-CC-VAE", "no_adv": "No adversarial", "no_hierarchy": "No hierarchy",
          "no_residual": "No residual", "no_struct": "No structure", "scANVI": "scANVI",
          "scPoli": "scPoli", "scgpt": "scGPT", "geneformer": "Geneformer"}


def main():
    metrics, recalls, morans = [], [], []
    missing = []
    for method in METHODS:
        path = ROOT / "evaluation" / method / "metrics.csv"
        if not path.exists():
            missing.append(method)
            continue
        metrics.append(pd.read_csv(path))
        recalls.append(pd.read_csv(ROOT / "evaluation" / method / "class_recall.csv"))
        moran_path = ROOT / "evaluation" / method / "corrected_morans_i.csv"
        if method in MORAN_APPLICABLE:
            if not moran_path.exists():
                missing.append(method + ":Moran")
                continue
            morans.append(pd.read_csv(moran_path))
    if missing:
        raise RuntimeError(f"Incomplete spatial evaluations: {missing}")
    metrics = pd.concat(metrics, ignore_index=True)
    recalls = pd.concat(recalls, ignore_index=True)
    corrected = pd.concat(morans, ignore_index=True)
    corrected["corrected_BH_q"] = np.nan
    for (_, _), indices in corrected.groupby(["method", "program"]).groups.items():
        idx = list(indices)
        corrected.loc[idx, "corrected_BH_q"] = multipletests(
            corrected.loc[idx, "corrected_p"], method="fdr_bh")[1]
    reference = corrected[["target", "program", "genes_used", "raw_Morans_I", "raw_p"]].drop_duplicates()
    all_moran = []
    for method in METHODS:
        if method in MORAN_APPLICABLE:
            all_moran.append(corrected[corrected.method == method])
        else:
            part = metrics[metrics.method == method][["method", "target"]].merge(
                reference, on="target", how="left")
            part["corrected_Morans_I"] = np.nan; part["corrected_p"] = np.nan
            part["n_permutations"] = 199; part["corrected_applicable"] = False
            part["corrected_BH_q"] = np.nan
            all_moran.append(part)
    all_moran = pd.concat(all_moran, ignore_index=True, sort=False)
    all_moran["moran_status"] = np.where(all_moran.corrected_applicable,
                                         "computed", "not_applicable_no_residual_free_expression")
    run_rows = []
    for method in METHODS:
        run_dirs = sorted((ROOT / "embeddings" / method).iterdir()) if method == "scANVI" else [ROOT / "embeddings" / method]
        for run_dir in run_dirs:
            record = json.loads((run_dir / "run_metadata.json").read_text())
            record["run_directory"] = str(run_dir)
            record["config"] = json.dumps(record.get("config", {}))
            run_rows.append(record)
    pd.DataFrame(run_rows).to_csv(ROOT / "all_model_run_metadata.csv", index=False)
    metrics.to_csv(ROOT / "all_model_target_metrics.csv", index=False)
    recalls.to_csv(ROOT / "all_model_class_recall.csv", index=False)
    all_moran.to_csv(ROOT / "all_model_morans_i.csv", index=False)
    corrected.to_csv(ROOT / "applicable_corrected_morans_i.csv", index=False)

    metric_columns = ["cross_slide_balanced_accuracy", "target_ASW_label", "spatial_coherence",
                      "macro_class_recall", "target_only_recall"]
    summary = metrics.groupby("method")[metric_columns].mean().reindex(METHODS)
    summary["n_target_only_slides"] = metrics.groupby("method")["target_only_recall"].count()
    moran_summary = corrected.groupby("method").agg(
        corrected_Morans_I_mean=("corrected_Morans_I", "mean"),
        corrected_Morans_I_median=("corrected_Morans_I", "median"),
        n_BH_significant=("corrected_BH_q", lambda x: int((x <= .05).sum())))
    summary = summary.join(moran_summary)
    summary["Moran_applicable"] = [method in MORAN_APPLICABLE for method in summary.index]
    summary.insert(0, "method_label", [LABELS[x] for x in summary.index])
    summary.to_csv(ROOT / "method_summary.csv")
    ranks = summary[metric_columns + ["corrected_Morans_I_mean"]].rank(
        ascending=False, method="min", na_option="bottom")
    ranks.insert(0, "method_label", [LABELS[x] for x in ranks.index])
    ranks.to_csv(ROOT / "method_ranks.csv")

    fig = plt.figure(figsize=(17, 15))
    grid = fig.add_gridspec(3, 1, height_ratios=[1.35, .75, .8], hspace=.38)
    ax = fig.add_subplot(grid[0])
    plot_summary = summary[metric_columns + ["corrected_Morans_I_mean"]].copy()
    plot_summary.columns = ["BA", "ASW-label", "Coherence", "Macro recall",
                            "Target-only recall", "Corrected Moran I"]
    plot_summary.index = [LABELS[x] for x in plot_summary.index]
    sns.heatmap(plot_summary, cmap="vlag", center=.5, annot=True, fmt=".3f", linewidths=.4,
                mask=plot_summary.isna(), cbar_kws={"label": "Mean across target slides"}, ax=ax)
    ax.set_title("A  All-model spatial metric summary (transductive expression integration)")
    ax.set_xlabel(""); ax.set_ylabel("")
    ax = fig.add_subplot(grid[1])
    ba = metrics.pivot(index="target", columns="method", values="cross_slide_balanced_accuracy")[METHODS]
    ba.columns = [LABELS[x] for x in ba.columns]
    sns.heatmap(ba, cmap="vlag", center=.4, annot=True, fmt=".2f", linewidths=.4,
                cbar_kws={"label": "Balanced accuracy"}, ax=ax)
    ax.set_title("B  Cross-slide balanced accuracy by target")
    ax.set_xlabel(""); ax.set_ylabel("")
    plt.setp(ax.get_xticklabels(), rotation=40, ha="right")
    ax = fig.add_subplot(grid[2])
    mo = corrected.pivot(index="target", columns="method", values="corrected_Morans_I")
    mo = mo[[x for x in METHODS if x in MORAN_APPLICABLE]]
    mo.columns = [LABELS[x] for x in mo.columns]
    sns.heatmap(mo, cmap="vlag", center=.5, annot=True, fmt=".2f", linewidths=.4,
                cbar_kws={"label": "CAF-remodelling corrected Moran's I"}, ax=ax)
    ax.set_title("C  Corrected-expression spatial autocorrelation where applicable")
    ax.set_xlabel(""); ax.set_ylabel("")
    plt.setp(ax.get_xticklabels(), rotation=40, ha="right")
    fig.text(.01, .005, "scANVI: target labels hidden. Other models: target labels not used for integration. Models without compatible corrected-expression outputs have missing, rather than zero, Moran's I.", fontsize=8)
    stem = ROOT / "FigureS9_all_models_spatial"
    for ext in ["png", "svg", "pdf"]:
        fig.savefig(stem.with_suffix("." + ext), dpi=350 if ext == "png" else None, bbox_inches="tight")
    plt.close(fig)
    doc = fitz.open(stem.with_suffix(".pdf")); metadata = doc.metadata
    metadata.update({"title": "All-model spatial evaluation", "author": "GPB-D-26-00334 authors",
                     "subject": "18-model transductive spatial benchmark with target-label safeguards",
                     "creator": "Matplotlib"})
    doc.set_metadata(metadata); doc.save(ROOT / "FigureS9_all_models_spatial.tmp.pdf"); doc.close()
    (ROOT / "FigureS9_all_models_spatial.tmp.pdf").replace(stem.with_suffix(".pdf"))
    report = {"status": "pass", "methods": len(METHODS), "targets_per_method": 8,
              "metric_rows": len(metrics), "class_recall_rows": len(recalls),
              "moran_rows_including_not_applicable": len(all_moran),
              "corrected_moran_rows": len(corrected),
              "expected_metric_rows": 18 * 8, "moran_applicable_models": len(MORAN_APPLICABLE)}
    assert len(metrics) == 18 * 8 and len(all_moran) == 18 * 8
    assert len(corrected) == len(MORAN_APPLICABLE) * 8
    (ROOT / "validation.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
