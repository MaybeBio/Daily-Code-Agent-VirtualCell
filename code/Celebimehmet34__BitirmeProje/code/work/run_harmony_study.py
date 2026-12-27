"""Systematic Harmony batch-correction study across ALL cell representations.

For every representation (Raw Counts, Log1p+SVD, HVG+PCA, Autoencoder, scVI, and
all Foundation Models), applies Harmony batch integration in a standardized latent
space (direct if dim <= 64, else 50D PCA/SVD projection before Harmony, per Korsunsky
et al. 2019), then compares BEFORE vs AFTER Harmony on:
  1. Unsupervised scIB metrics (AvgBIO, ASW_batch, GraphConn, iLISI, AvgBatch, Overall scIB)
  2. Supervised LOGO classification (kNN-5, LogReg, SVM-RBF, MLP): Macro-F1, Accuracy, Macro OvR ROC-AUC

Note on methodology: Harmony aligns batches without using cell-type labels (unsupervised
transductive alignment across batches). Before-Harmony baselines are loaded directly from
`work/{tag}_comprehensive_results.json` when available to guarantee exact apples-to-apples
comparison with the main benchmark.
"""

import argparse
import json
import sys
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import anndata as ad
import harmonypy as hm
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.decomposition import PCA, TruncatedSVD
from sklearn.model_selection import LeaveOneGroupOut
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "work"))

from evaluate_benchmark import (  # noqa: E402
    evaluate_classification,
    evaluate_unsupervised_and_bio,
    fit_transform_autoencoder,
    normalize_log1p,
    parse_embedding_args,
    select_hvg_dense,
    set_all_seeds,
)

DATASET_TITLES = {
    "kang_2000": "Kang PBMC (2k, 8 donors)",
    "lung_2000": "Human Lung (2k, 12 donors)",
    "pancreas_2000": "Human Pancreas (2k, 9 tech)",
}


def apply_harmony(mat, batches: np.ndarray, batch_key: str, seed: int = 42, max_dim: int = 50) -> tuple[np.ndarray, str]:
    """Run Harmony on `mat`. Projects to `max_dim` via SVD/PCA if dim > 64."""
    if sparse.issparse(mat):
        n_comp = min(max_dim, mat.shape[0] - 1, mat.shape[1] - 1)
        proj = TruncatedSVD(n_components=n_comp, random_state=seed).fit_transform(mat).astype(np.float32)
        prep_note = f"SVD({n_comp}D)->Harmony"
    else:
        arr = np.asarray(mat, dtype=np.float32)
        if arr.shape[1] > 64:
            n_comp = min(max_dim, arr.shape[0] - 1, arr.shape[1])
            arr_s = StandardScaler().fit_transform(arr)
            proj = PCA(n_components=n_comp, random_state=seed).fit_transform(arr_s).astype(np.float32)
            prep_note = f"PCA({n_comp}D)->Harmony"
        else:
            proj = arr
            prep_note = f"Direct({arr.shape[1]}D)->Harmony"

    meta_df = pd.DataFrame({batch_key: batches})
    ho = hm.run_harmony(proj, meta_df, batch_key, random_state=seed)
    z_corr = ho.Z_corr.T if ho.Z_corr.shape[0] == proj.shape[1] else ho.Z_corr
    z_corr = np.asarray(z_corr, dtype=np.float32)
    if not np.isfinite(z_corr).all():
        raise ValueError("Non-finite values returned by Harmony.")
    return z_corr, prep_note


def run_dataset_harmony_study(
    input_path: Path,
    tag: str,
    label_key: str,
    batch_key: str,
    condition_key: str,
    emb_args: list[str],
    seed: int = 42,
    n_hvgs: int = 2000,
    ae_dim: int = 64,
    ae_epochs: int = 60,
):
    set_all_seeds(seed)
    adata = ad.read_h5ad(input_path)
    labels = adata.obs[label_key].astype(str).to_numpy()
    batches = adata.obs[batch_key].astype(str).to_numpy()
    condition = adata.obs[condition_key].astype(str).to_numpy() if condition_key in adata.obs else None
    folds = list(LeaveOneGroupOut().split(np.zeros(len(labels)), labels, batches))
    classifiers = ["kNN-5", "LogReg", "SVM-RBF", "MLP"]

    print(f"\n[Harmony Study] {tag}: {adata.n_obs} cells, {len(np.unique(labels))} classes, {len(folds)} batches", flush=True)

    # Load BEFORE-Harmony metrics from comprehensive results if present
    comp_path = ROOT / "work" / f"{tag}_comprehensive_results.json"
    before_sup = {}
    before_unsup = {}
    if comp_path.exists():
        comp_data = json.loads(comp_path.read_text(encoding="utf-8"))
        before_sup = comp_data.get("supervised_metrics", {})
        before_unsup = comp_data.get("unsupervised_and_bio_metrics", {})

    # Prepare base matrices for every representation
    raw_csr = adata.X.tocsr().astype(np.float32) if sparse.issparse(adata.X) else sparse.csr_matrix(adata.X, dtype=np.float32)
    log1p_csr = normalize_log1p(adata)
    all_idx = np.arange(adata.n_obs)
    full_hvg = select_hvg_dense(log1p_csr, all_idx, n_hvgs=n_hvgs)
    full_svd = TruncatedSVD(n_components=50, random_state=seed).fit_transform(log1p_csr)
    full_pca = PCA(n_components=50, random_state=seed).fit_transform(StandardScaler().fit_transform(full_hvg))
    full_ae, _ = fit_transform_autoencoder(full_hvg, all_idx, None, latent_dim=ae_dim, epochs=ae_epochs, seed=seed)

    base_matrices = {
        "Raw Counts": raw_csr,
        "Log1p + SVD (50D)": full_svd,
        "HVG + PCA (50D)": full_pca,
        f"Autoencoder ({ae_dim}D)": full_ae,
    }

    emb_paths = parse_embedding_args(emb_args, adata.n_obs, auto_kang=("kang" in tag.lower()))
    for name, path in emb_paths.items():
        embedded = ad.read_h5ad(path)
        if not embedded.obs_names.equals(adata.obs_names) or not np.isfinite(embedded.X).all():
            raise ValueError(f"Invalid embedding alignment/values: {name} ({path})")
        mat = np.asarray(embedded.X, dtype=np.float32)
        if name == "scBERT":
            # Use best scBERT variant if available, plus mean_all
            base_matrices["scBERT (mean all)"] = mat
            for key, display in (
                ("X_scbert_mean_detected", "scBERT (mean detected)"),
                ("X_scbert_max", "scBERT (max)"),
            ):
                if key in embedded.obsm:
                    base_matrices[display] = np.asarray(embedded.obsm[key], dtype=np.float32)
        else:
            base_matrices[name] = mat

    results_by_method = {}
    summary_rows = []

    for name, mat in base_matrices.items():
        t0 = time.perf_counter()
        z_harm, prep_note = apply_harmony(mat, batches, batch_key, seed=seed)
        harm_sec = round(time.perf_counter() - t0, 2)

        clf_metrics, _, _, eval_sec = evaluate_classification(
            f"{name} + Harmony", z_harm, labels, folds, classifiers, seed=seed
        )
        unsup_metrics = evaluate_unsupervised_and_bio(
            z_harm, labels, batches, condition=condition, seed=seed
        )

        # Before metrics (fallback to computing if not in JSON)
        if name in before_sup:
            b_clf = before_sup[name]["classifiers"]
        else:
            b_clf, _, _, _ = evaluate_classification(name, mat, labels, folds, classifiers, seed=seed)

        if name in before_unsup:
            b_unsup = before_unsup[name]
        else:
            b_unsup = evaluate_unsupervised_and_bio(mat, labels, batches, condition=condition, seed=seed)

        # Best classifier Macro-F1 and Macro-AUC before vs after
        best_f1_before = max(m["macro_f1"] for m in b_clf.values())
        best_f1_after = max(m["macro_f1"] for m in clf_metrics.values())
        best_auc_before = max(m["roc_auc_macro_ovr"] for m in b_clf.values() if m.get("roc_auc_macro_ovr") is not None)
        best_auc_after = max(m["roc_auc_macro_ovr"] for m in clf_metrics.values() if m.get("roc_auc_macro_ovr") is not None)

        lr_f1_before = b_clf["LogReg"]["macro_f1"]
        lr_f1_after = clf_metrics["LogReg"]["macro_f1"]
        knn_f1_before = b_clf["kNN-5"]["macro_f1"]
        knn_f1_after = clf_metrics["kNN-5"]["macro_f1"]

        results_by_method[name] = {
            "harmony_prep": prep_note,
            "harmony_seconds": harm_sec,
            "eval_seconds": eval_sec,
            "before_supervised": b_clf,
            "after_supervised": clf_metrics,
            "before_unsupervised": b_unsup,
            "after_unsupervised": unsup_metrics,
        }

        summary_rows.append({
            "method": name,
            "harmony_prep": prep_note,
            "best_macro_f1_before": round(best_f1_before, 4),
            "best_macro_f1_after": round(best_f1_after, 4),
            "delta_best_macro_f1": round(best_f1_after - best_f1_before, 4),
            "logreg_f1_before": round(lr_f1_before, 4),
            "logreg_f1_after": round(lr_f1_after, 4),
            "delta_logreg_f1": round(lr_f1_after - lr_f1_before, 4),
            "knn_f1_before": round(knn_f1_before, 4),
            "knn_f1_after": round(knn_f1_after, 4),
            "delta_knn_f1": round(knn_f1_after - knn_f1_before, 4),
            "best_auc_before": round(best_auc_before, 4),
            "best_auc_after": round(best_auc_after, 4),
            "delta_best_auc": round(best_auc_after - best_auc_before, 4),
            "avg_bio_before": b_unsup["avg_bio"],
            "avg_bio_after": unsup_metrics["avg_bio"],
            "delta_avg_bio": round(unsup_metrics["avg_bio"] - b_unsup["avg_bio"], 4),
            "avg_batch_before": b_unsup["avg_batch"],
            "avg_batch_after": unsup_metrics["avg_batch"],
            "delta_avg_batch": round(unsup_metrics["avg_batch"] - b_unsup["avg_batch"], 4),
            "overall_scib_before": b_unsup["overall_scib"],
            "overall_scib_after": unsup_metrics["overall_scib"],
            "delta_overall_scib": round(unsup_metrics["overall_scib"] - b_unsup["overall_scib"], 4),
            "ilisi_before": b_unsup["ilisi_norm"],
            "ilisi_after": unsup_metrics["ilisi_norm"],
            "delta_ilisi": round(unsup_metrics["ilisi_norm"] - b_unsup["ilisi_norm"], 4),
        })
        print(
            f"  {name:24s} | Best F1: {best_f1_before:.4f} -> {best_f1_after:.4f} ({best_f1_after - best_f1_before:+.4f}) "
            f"| scIB: {b_unsup['overall_scib']:.4f} -> {unsup_metrics['overall_scib']:.4f} ({unsup_metrics['overall_scib'] - b_unsup['overall_scib']:+.4f}) "
            f"| iLISI: {b_unsup['ilisi_norm']:.4f} -> {unsup_metrics['ilisi_norm']:.4f}",
            flush=True,
        )

    out_json = ROOT / "work" / f"{tag}_harmony_study.json"
    out_json.write_text(
        json.dumps(
            {
                "tag": tag,
                "input": str(input_path),
                "batch_key": batch_key,
                "label_key": label_key,
                "n_cells": int(adata.n_obs),
                "n_batches": int(len(np.unique(batches))),
                "methods": results_by_method,
            },
            indent=2,
            ensure_ascii=False,
        ),
        encoding="utf-8",
    )

    df = pd.DataFrame(summary_rows)
    out_csv = ROOT / "work" / f"{tag}_harmony_comparison.csv"
    df.to_csv(out_csv, index=False)
    print(f"Saved: {out_csv}", flush=True)
    return df


def plot_harmony_impact(tag: str, df: pd.DataFrame, out_dir: Path):
    """Plot Before vs After Harmony for Best Macro-F1, AvgBatch, and Overall scIB."""
    out_dir.mkdir(parents=True, exist_ok=True)
    # Keep best scBERT variant to avoid clutter
    scbert_rows = df[df["method"].str.startswith("scBERT")]
    if len(scbert_rows) > 1:
        best_scbert = scbert_rows.sort_values("best_macro_f1_after", ascending=False).iloc[0]["method"]
        plot_df = df[~df["method"].str.startswith("scBERT") | (df["method"] == best_scbert)].copy()
    else:
        plot_df = df.copy()

    plot_df = plot_df.sort_values("best_macro_f1_after", ascending=True)
    y = np.arange(len(plot_df))
    h = 0.36

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 5.6), sharey=True)
    panels = [
        ("best_macro_f1_before", "best_macro_f1_after", "Supervised Best Macro-F1", (0.4, 1.02)),
        ("avg_batch_before", "avg_batch_after", "Unsupervised AvgBatch (Integration)", (0.4, 1.02)),
        ("overall_scib_before", "overall_scib_after", "Unsupervised Overall scIB", (0.2, 0.85)),
    ]

    for ax, (col_b, col_a, title, xlim) in zip(axes, panels):
        ax.barh(y - h / 2, plot_df[col_b], height=h, color="#94a3b8", label="Before Harmony")
        ax.barh(y + h / 2, plot_df[col_a], height=h, color="#2563eb", label="After Harmony")
        for idx, (vb, va) in enumerate(zip(plot_df[col_b], plot_df[col_a])):
            delta = va - vb
            sign = "+" if delta >= 0 else ""
            color = "#059669" if delta > 0.005 else ("#dc2626" if delta < -0.005 else "#475569")
            ax.text(max(vb, va) + 0.008, idx, f"{sign}{delta:.3f}", va="center", fontsize=8.0, color=color, fontweight="bold")
        ax.set_title(title, fontsize=10.8, fontweight="bold")
        ax.set_xlim(xlim[0], min(1.08, max(xlim[1], plot_df[[col_b, col_a]].max().max() + 0.1)))
        ax.grid(True, axis="x", linestyle=":", alpha=0.5)

    axes[0].set_yticks(y)
    axes[0].set_yticklabels(plot_df["method"], fontsize=9.2)
    axes[0].legend(loc="lower right", fontsize=8.5, frameon=True)
    fig.suptitle(f"Harmony Batch Correction Impact Across All Representations — {DATASET_TITLES.get(tag, tag)}", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"{tag}_harmony_impact.{ext}", dpi=300)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--tag", required=True)
    parser.add_argument("--label-key", default="cell_type")
    parser.add_argument("--batch-key", default="batch")
    parser.add_argument("--condition-key", default="none")
    parser.add_argument("--emb", action="append", default=[])
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    df = run_dataset_harmony_study(
        input_path=Path(args.input),
        tag=args.tag,
        label_key=args.label_key,
        batch_key=args.batch_key,
        condition_key=args.condition_key,
        emb_args=args.emb,
        seed=args.seed,
    )
    plot_harmony_impact(args.tag, df, ROOT / "work" / "figures" / "harmony")


if __name__ == "__main__":
    main()
