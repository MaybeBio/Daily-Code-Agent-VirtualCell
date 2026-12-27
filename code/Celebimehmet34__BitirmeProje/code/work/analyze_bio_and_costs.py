"""Compute biological confusion/marker-gene fidelity and build 3-tissue report."""

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [
    str(ROOT / "work" / "eval_deps"),
    str(ROOT / "work" / "gpu_deps"),
    str(ROOT / "work" / "pilot_deps"),
]

import anndata as ad
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import confusion_matrix
from sklearn.model_selection import LeaveOneGroupOut
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import LabelEncoder, StandardScaler

sys.path.insert(0, str(ROOT / "work"))
from evaluate_benchmark import normalize_log1p


def top_confusions_and_markers(tag: str, input_path: Path, batch_key: str, emb_path: Path, model_name: str):
    adata = ad.read_h5ad(input_path)
    emb = ad.read_h5ad(emb_path)
    labels = adata.obs["cell_type"].astype(str).to_numpy()
    batches = adata.obs[batch_key].astype(str).to_numpy()
    classes = sorted(np.unique(labels).tolist())

    le = LabelEncoder()
    y_int = le.fit_transform(labels)
    folds = list(LeaveOneGroupOut().split(np.zeros(len(labels)), labels, batches))
    x = np.asarray(emb.X, dtype=np.float32)
    preds = np.empty(len(labels), dtype=object)
    for tr, te in folds:
        clf = make_pipeline(StandardScaler(), LogisticRegression(max_iter=1500, C=1.0, random_state=42))
        clf.fit(x[tr], y_int[tr])
        preds[te] = le.inverse_transform(clf.predict(x[te]))

    cm = confusion_matrix(labels, preds, labels=classes)
    pairs = []
    for i, c_true in enumerate(classes):
        for j, c_pred in enumerate(classes):
            if i != j and cm[i, j] > 0:
                pairs.append((int(cm[i, j]), c_true, c_pred))
    pairs.sort(reverse=True)
    if not pairs:
        return {"model": model_name, "top_confusions": []}

    top_n, c_true, c_pred = pairs[0]
    # Compute top differential marker genes between c_true and c_pred using log1p expression
    log1p = normalize_log1p(adata).toarray()
    m_true = log1p[labels == c_true].mean(axis=0)
    m_pred = log1p[labels == c_pred].mean(axis=0)
    diff = m_true - m_pred
    top_true_idx = np.argsort(-diff)[:5]
    top_pred_idx = np.argsort(diff)[:5]

    mis_mask = (labels == c_true) & (preds == c_pred)
    cor_true_mask = (labels == c_true) & (preds == c_true)
    cor_pred_mask = (labels == c_pred) & (preds == c_pred)

    marker_profile = {}
    for g_idx in np.concatenate([top_true_idx[:3], top_pred_idx[:3]]):
        g_name = str(adata.var_names[g_idx])
        marker_profile[g_name] = {
            f"{c_true}_correct_mean": round(float(log1p[cor_true_mask, g_idx].mean()), 3),
            f"{c_true}_misclassified_as_{c_pred}_mean": round(float(log1p[mis_mask, g_idx].mean()), 3),
            f"{c_pred}_correct_mean": round(float(log1p[cor_pred_mask, g_idx].mean()), 3),
        }

    return {
        "model": model_name,
        "top_confusions": [{"count": c, "true": t, "pred": p} for c, t, p in pairs[:5]],
        "focus_pair": f"{c_true} -> {c_pred} ({top_n} cells)",
        "marker_gradient": marker_profile,
    }


def main():
    tissues = [
        ("kang_2000", ROOT / "data" / "kang_benchmark_2000.h5ad", "replicate", ROOT / "work" / "scfoundation_local_2000_embeddings.h5ad", "scFoundation"),
        ("pancreas_2000", ROOT / "data" / "pancreas_benchmark_2000.h5ad", "batch", ROOT / "work" / "scfoundation_local_pancreas_2000_embeddings.h5ad", "scFoundation"),
        ("lung_2000", ROOT / "data" / "lung_benchmark_2000.h5ad", "batch", ROOT / "work" / "scgpt_local_lung_2000_embeddings.h5ad", "scGPT"),
    ]
    bio_errors = {}
    for tag, dpath, bkey, epath, mname in tissues:
        bio_errors[tag] = top_confusions_and_markers(tag, dpath, bkey, epath, mname)

    out_path = ROOT / "work" / "biological_error_analysis.json"
    out_path.write_text(json.dumps(bio_errors, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(bio_errors, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
