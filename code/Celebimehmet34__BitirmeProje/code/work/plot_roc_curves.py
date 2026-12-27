"""Generate publication-quality multi-class OvR ROC curves from OOF probabilities.

Reads `work/{tag}_oof_probs.npz` produced by `evaluate_benchmark.py` and saves:
1. Per-dataset Macro-Average OvR ROC comparison across all representations (best classifier per method & LogReg).
2. Per-dataset 2x2 panel comparing all 4 classifiers (kNN-5, LogReg, SVM-RBF, MLP).
3. Per-dataset per-class OvR ROC curves for the top-performing representation.
4. Optional combined multi-dataset panel when multiple --tags are passed.
"""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from sklearn.metrics import auc, roc_curve

ROOT = Path(__file__).resolve().parents[1]

# Consistent color palette for benchmark methods
METHOD_COLORS = {
    "Raw Counts": "#1f2937",
    "Log1p + SVD (50D)": "#6b7280",
    "HVG + PCA (50D)": "#9ca3af",
    "Autoencoder (64D)": "#d97706",
    "scVI (30D)": "#b45309",
    "scGPT": "#2563eb",
    "Geneformer V2 104M": "#059669",
    "Geneformer V1 10M": "#10b981",
    "scFoundation": "#7c3aed",
    "CellPLM": "#ec4899",
    "GenePT": "#0891b2",
    "scBERT (mean detected)": "#dc2626",
    "scBERT (mean all)": "#ef4444",
    "scBERT (max)": "#f87171",
}

METHOD_STYLES = {
    "Raw Counts": "--",
    "Log1p + SVD (50D)": ":",
    "HVG + PCA (50D)": "-.",
    "Autoencoder (64D)": "-.",
    "scVI (30D)": "--",
}

DATASET_TITLES = {
    "kang_2000": "Kang PBMC (2,000 cells, 8 donors)",
    "lung_2000": "Human Lung (2,000 cells, 12 donors)",
    "pancreas_2000": "Human Pancreas (2,000 cells, 9 technologies)",
    "ts_liver_2000": "Tabula Sapiens Liver (2,000 cells, 3 batches)",
    "immune_human_2000": "scIB Human Immune (2,000 cells, 10 batches)",
    "pbmc68k_full": "PBMC 68k Full (65,877 cells, 11 classes)",
}


def compute_macro_ovr_roc(y_int: np.ndarray, probs: np.ndarray, n_classes: int):
    """Compute interpolated macro-average OvR ROC curve and per-class ROC curves."""
    fpr_grid = np.linspace(0.0, 1.0, 400)
    mean_tpr = np.zeros_like(fpr_grid)
    per_class_curves = {}
    valid_classes = 0

    for c in range(n_classes):
        y_bin = (y_int == c).astype(np.int32)
        if len(np.unique(y_bin)) < 2:
            continue
        fpr, tpr, _ = roc_curve(y_bin, probs[:, c])
        c_auc = float(auc(fpr, tpr))
        per_class_curves[c] = (fpr, tpr, c_auc)
        interp_tpr = np.interp(fpr_grid, fpr, tpr)
        interp_tpr[0] = 0.0
        mean_tpr += interp_tpr
        valid_classes += 1

    if valid_classes > 0:
        mean_tpr /= valid_classes
        mean_tpr[-1] = 1.0
        # Match sklearn roc_auc_score(..., multi_class="ovr", average="macro") exactly
        macro_auc = float(np.mean([v[2] for v in per_class_curves.values()]))
    else:
        macro_auc = float("nan")

    return fpr_grid, mean_tpr, macro_auc, per_class_curves


def load_oof_probs(npz_path: Path):
    data = np.load(npz_path, allow_pickle=False)
    labels = data["labels"].astype(str)
    classes = data["classes"].astype(str).tolist()
    class_to_idx = {c: i for i, c in enumerate(classes)}
    y_int = np.array([class_to_idx[l] for l in labels], dtype=np.int32)
    key_map = json.loads(str(data["key_map_json"][0]))

    probs = {}
    for method, clf_dict in key_map.items():
        probs[method] = {clf: data[k] for clf, k in clf_dict.items()}
    return y_int, classes, probs


def style_for_method(method: str, idx: int):
    fallback = plt.cm.tab20(idx % 20)
    color = METHOD_COLORS.get(method, fallback)
    ls = METHOD_STYLES.get(method, "-")
    lw = 2.2 if method in ("Raw Counts", "scGPT", "Geneformer V2 104M", "scFoundation", "scVI (30D)", "GenePT") else 1.5
    return color, ls, lw


def select_methods_for_clean_plot(methods: list[str], probs: dict, y_int: np.ndarray, n_classes: int, clf_name: str | None):
    """If multiple scBERT variants exist, keep only the best scBERT variant to avoid clutter."""
    scbert_variants = [m for m in methods if m.startswith("scBERT")]
    if len(scbert_variants) <= 1:
        return methods

    best_scbert = None
    best_auc = -1.0
    for m in scbert_variants:
        clfs = [clf_name] if clf_name else list(probs[m].keys())
        for c in clfs:
            _, _, m_auc, _ = compute_macro_ovr_roc(y_int, probs[m][c], n_classes)
            if m_auc > best_auc:
                best_auc = m_auc
                best_scbert = m

    return [m for m in methods if not m.startswith("scBERT") or m == best_scbert]


def plot_single_dataset(tag: str, out_dir: Path, primary_clf: str = "LogReg"):
    npz_path = ROOT / "work" / f"{tag}_oof_probs.npz"
    if not npz_path.exists():
        raise FileNotFoundError(f"Missing OOF probabilities file: {npz_path}")

    y_int, classes, probs = load_oof_probs(npz_path)
    n_classes = len(classes)
    title = DATASET_TITLES.get(tag, tag)
    methods_all = list(probs.keys())
    methods_clean = select_methods_for_clean_plot(methods_all, probs, y_int, n_classes, None)

    # 1. Best classifier per method Macro-Average ROC comparison
    fig, ax = plt.subplots(figsize=(7.5, 6.0))
    entries = []
    for m in methods_clean:
        best_c, best_curve = None, None
        best_auc = -1.0
        for clf_name, p_mat in probs[m].items():
            fpr_g, tpr_m, m_auc, _ = compute_macro_ovr_roc(y_int, p_mat, n_classes)
            if m_auc > best_auc:
                best_auc = m_auc
                best_c = clf_name
                best_curve = (fpr_g, tpr_m, m_auc)
        entries.append((best_auc, m, best_c, best_curve))

    entries.sort(key=lambda x: x[0], reverse=True)
    for idx, (m_auc, m, best_c, (fpr_g, tpr_m, _)) in enumerate(entries):
        color, ls, lw = style_for_method(m, idx)
        ax.plot(fpr_g, tpr_m, color=color, linestyle=ls, linewidth=lw, label=f"{m} [{best_c}] (AUC = {m_auc:.4f})")

    ax.plot([0, 1], [0, 1], color="#94a3b8", linestyle="--", linewidth=1.0, alpha=0.8, label="Random (AUC = 0.5000)")
    ax.set_xlim(-0.01, 1.01)
    ax.set_ylim(-0.01, 1.02)
    ax.set_xlabel("False Positive Rate (FPR)", fontsize=11)
    ax.set_ylabel("True Positive Rate (TPR)", fontsize=11)
    ax.set_title(f"Macro-Average OvR ROC Curves — {title}\n(Best Classifier per Representation)", fontsize=11.5, fontweight="bold")
    ax.grid(True, linestyle=":", alpha=0.5)
    ax.legend(loc="lower right", fontsize=8.3, frameon=True, framealpha=0.92)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"{tag}_roc_macro_best.{ext}", dpi=300)
    plt.close(fig)

    # 2. 2x2 Panel across all 4 classifiers
    classifiers = list(next(iter(probs.values())).keys())
    fig, axes = plt.subplots(2, 2, figsize=(13.0, 10.5), sharex=True, sharey=True)
    axes_flat = axes.ravel()
    for ax, clf_name in zip(axes_flat, classifiers):
        clf_entries = []
        for m in methods_clean:
            if clf_name not in probs[m]:
                continue
            fpr_g, tpr_m, m_auc, _ = compute_macro_ovr_roc(y_int, probs[m][clf_name], n_classes)
            clf_entries.append((m_auc, m, fpr_g, tpr_m))
        clf_entries.sort(key=lambda x: x[0], reverse=True)
        for idx, (m_auc, m, fpr_g, tpr_m) in enumerate(clf_entries):
            color, ls, lw = style_for_method(m, idx)
            ax.plot(fpr_g, tpr_m, color=color, linestyle=ls, linewidth=lw, label=f"{m} ({m_auc:.4f})")
        ax.plot([0, 1], [0, 1], color="#94a3b8", linestyle="--", linewidth=0.9, alpha=0.7)
        ax.set_title(f"Classifier: {clf_name}", fontsize=11, fontweight="bold")
        ax.grid(True, linestyle=":", alpha=0.5)
        ax.legend(loc="lower right", fontsize=7.6, frameon=True, framealpha=0.9)
    for ax in axes[1, :]:
        ax.set_xlabel("False Positive Rate (FPR)", fontsize=10.5)
    for ax in axes[:, 0]:
        ax.set_ylabel("True Positive Rate (TPR)", fontsize=10.5)
    fig.suptitle(f"Macro-Average OvR ROC Curves by Classifier — {title}", fontsize=13, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"{tag}_roc_by_classifier.{ext}", dpi=300)
    plt.close(fig)

    # 3. Per-class OvR ROC for top representation
    top_auc, top_method, top_clf, _ = entries[0]
    fpr_g, tpr_m, macro_auc, per_class = compute_macro_ovr_roc(y_int, probs[top_method][top_clf], n_classes)
    fig, ax = plt.subplots(figsize=(7.5, 6.0))
    cmap = plt.cm.tab10 if n_classes <= 10 else plt.cm.tab20
    class_items = sorted(per_class.items(), key=lambda kv: kv[1][2], reverse=True)
    for idx, (c_idx, (fpr_c, tpr_c, c_auc)) in enumerate(class_items):
        ax.plot(fpr_c, tpr_c, color=cmap(idx % cmap.N), linewidth=1.6, alpha=0.88, label=f"{classes[c_idx]} (AUC = {c_auc:.4f})")
    ax.plot(fpr_g, tpr_m, color="#111827", linestyle="--", linewidth=2.4, label=f"Macro-Average (AUC = {macro_auc:.4f})")
    ax.plot([0, 1], [0, 1], color="#94a3b8", linestyle=":", linewidth=1.0)
    ax.set_xlim(-0.01, 1.01)
    ax.set_ylim(-0.01, 1.02)
    ax.set_xlabel("False Positive Rate (FPR)", fontsize=11)
    ax.set_ylabel("True Positive Rate (TPR)", fontsize=11)
    ax.set_title(f"Per-Class OvR ROC — {title}\nTop Model: {top_method} + {top_clf}", fontsize=11.5, fontweight="bold")
    ax.grid(True, linestyle=":", alpha=0.5)
    ax.legend(loc="lower right", fontsize=8.2, frameon=True, framealpha=0.92)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"{tag}_roc_per_class_top.{ext}", dpi=300)
    plt.close(fig)

    return entries


def plot_combined_panel(tags: list[str], out_dir: Path):
    """Create a 1xN side-by-side Macro-Average OvR ROC summary figure for multiple datasets."""
    n = len(tags)
    fig, axes = plt.subplots(1, n, figsize=(6.2 * n, 5.4), sharey=True)
    if n == 1:
        axes = [axes]

    for ax, tag in zip(axes, tags):
        npz_path = ROOT / "work" / f"{tag}_oof_probs.npz"
        y_int, classes, probs = load_oof_probs(npz_path)
        n_classes = len(classes)
        methods_clean = select_methods_for_clean_plot(list(probs.keys()), probs, y_int, n_classes, None)

        entries = []
        for m in methods_clean:
            best_c, best_curve, best_auc = None, None, -1.0
            for clf_name, p_mat in probs[m].items():
                fpr_g, tpr_m, m_auc, _ = compute_macro_ovr_roc(y_int, p_mat, n_classes)
                if m_auc > best_auc:
                    best_auc = m_auc
                    best_c = clf_name
                    best_curve = (fpr_g, tpr_m)
            entries.append((best_auc, m, best_c, best_curve))
        entries.sort(key=lambda x: x[0], reverse=True)

        for idx, (m_auc, m, best_c, (fpr_g, tpr_m)) in enumerate(entries):
            color, ls, lw = style_for_method(m, idx)
            ax.plot(fpr_g, tpr_m, color=color, linestyle=ls, linewidth=lw, label=f"{m} ({m_auc:.4f})")

        ax.plot([0, 1], [0, 1], color="#94a3b8", linestyle="--", linewidth=0.9, alpha=0.8)
        ax.set_xlim(-0.01, 1.01)
        ax.set_ylim(-0.01, 1.02)
        ax.set_xlabel("False Positive Rate (FPR)", fontsize=10.5)
        ax.set_title(DATASET_TITLES.get(tag, tag), fontsize=10.8, fontweight="bold")
        ax.grid(True, linestyle=":", alpha=0.5)
        ax.legend(loc="lower right", fontsize=7.6, frameon=True, framealpha=0.92)

    axes[0].set_ylabel("True Positive Rate (TPR)", fontsize=10.5)
    fig.suptitle("Macro-Average OvR ROC Comparison Across Tissues (Best Classifier per Representation)", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"combined_roc_macro_comparison.{ext}", dpi=300)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--tags", nargs="+", default=["kang_2000", "lung_2000", "pancreas_2000"])
    parser.add_argument("--out-dir", default=str(ROOT / "work" / "figures" / "roc"))
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    for tag in args.tags:
        print(f"[ROC] Plotting {tag}...", flush=True)
        entries = plot_single_dataset(tag, out_dir)
        top_auc, top_m, top_c, _ = entries[0]
        raw_entry = [e for e in entries if e[1] == "Raw Counts"]
        raw_str = f" | Raw Counts [{raw_entry[0][2]}]: {raw_entry[0][0]:.4f}" if raw_entry else ""
        print(f"  Top: {top_m} [{top_c}] Macro-AUC = {top_auc:.4f}{raw_str}", flush=True)

    if len(args.tags) > 1:
        plot_combined_panel(args.tags, out_dir)
        print(f"Saved combined panel in {out_dir}", flush=True)

    print(f"All ROC figures saved to {out_dir}", flush=True)


if __name__ == "__main__":
    main()
