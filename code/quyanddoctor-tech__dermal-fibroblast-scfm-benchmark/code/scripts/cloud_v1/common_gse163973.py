"""
Shared utilities for GSE163973 8-class 6-fold Leave-One-Donor-Out (LODO) cloud benchmark.

Strict zero-leakage protocol:
  - 8 stable fibroblast clusters: c0, c1, c2, c3, c4, c5, c6, c8 (11,915 cells)
  - 6 donor folds: KF1, KF2, KF3, NF1, NF2, NF3
  - Early stopping NEVER uses the held-out test donor; each fold uses one
    deterministic inner validation donor drawn from the 5 training donors
    (matched by disease group so train retains both KF and NF donors).
"""

from __future__ import annotations

import json
import os
import random
import time
from typing import Dict, List, Optional, Tuple

import anndata as ad
import numpy as np
import pandas as pd
from sklearn.metrics import accuracy_score, balanced_accuracy_score, f1_score

CLASSES_8: List[str] = ["c0", "c1", "c2", "c3", "c4", "c5", "c6", "c8"]
CLASS_TO_IDX: Dict[str, int] = {c: i for i, c in enumerate(CLASSES_8)}
IDX_TO_CLASS: Dict[int, str] = {i: c for i, c in enumerate(CLASSES_8)}

FOLDS_6: List[str] = ["KF1", "KF2", "KF3", "NF1", "NF2", "NF3"]

# Deterministic inner validation donor per outer test fold (strictly inside train donors)
VAL_DONOR_FOR_FOLD: Dict[str, str] = {
    "KF1": "KF2",
    "KF2": "KF3",
    "KF3": "KF1",
    "NF1": "NF2",
    "NF2": "NF3",
    "NF3": "NF1",
}


def set_seed(seed: int = 42) -> None:
    random.seed(seed)
    np.random.seed(seed)
    try:
        import torch

        torch.manual_seed(seed)
        if torch.cuda.is_available():
            torch.cuda.manual_seed_all(seed)
    except ImportError:
        pass


def reset_cuda_peak_mem() -> None:
    try:
        import torch

        if torch.cuda.is_available():
            torch.cuda.synchronize()
            torch.cuda.reset_peak_memory_stats()
    except ImportError:
        pass


def get_cuda_peak_mem_gb() -> float:
    try:
        import torch

        if torch.cuda.is_available():
            torch.cuda.synchronize()
            return round(torch.cuda.max_memory_allocated() / (1024 ** 3), 3)
    except ImportError:
        pass
    return 0.0


def load_gse163973_8class(
    h5ad_path: str,
    splits_json: Optional[str] = None,
) -> Tuple[ad.AnnData, Dict]:
    """
    Load fib.h5ad, subset to the frozen 8-class cohort (11,915 cells),
    preserve original 0-based row index (`orig_cell_idx`) for exact alignment
    with oof_8.csv, and validate against splits_gse163973_8class_6fold.json.
    """
    adata_full = ad.read_h5ad(h5ad_path)
    adata_full.obs["cluster"] = adata_full.obs["cluster"].astype(str)
    adata_full.obs["src"] = adata_full.obs["src"].astype(str)
    adata_full.obs["orig_cell_idx"] = np.arange(adata_full.n_obs, dtype=np.int64)

    keep_mask = adata_full.obs["cluster"].isin(CLASSES_8).to_numpy()
    adata = adata_full[keep_mask].copy()
    assert adata.n_obs == 11915, f"Expected 11,915 8-class cells, got {adata.n_obs}"

    if splits_json and os.path.exists(splits_json):
        with open(splits_json, "r", encoding="utf-8") as f:
            splits = json.load(f)
        # Strict integrity check against frozen JSON
        assert splits["classes"] == CLASSES_8, "Class list mismatch with frozen splits!"
        assert splits["n_cells"] == adata.n_obs, "Total cell count mismatch with frozen splits!"
        orig_idx_set = set(adata.obs["orig_cell_idx"].tolist())
        for fold in FOLDS_6:
            finfo = splits["folds"][fold]
            te_mask = adata.obs["src"].to_numpy() == fold
            te_orig = adata.obs.loc[te_mask, "orig_cell_idx"].tolist()
            assert te_orig == finfo["test_orig_cell_indices"], (
                f"Fold {fold} test cell indices do not match frozen splits JSON!"
            )
            assert set(te_orig).issubset(orig_idx_set)
    else:
        splits = build_splits_dict_from_adata(adata)

    return adata, splits


def build_splits_dict_from_adata(adata: ad.AnnData) -> Dict:
    """Construct the canonical frozen 8-class 6-fold LODO split dictionary."""
    folds = {}
    for fold in FOLDS_6:
        val_donor = VAL_DONOR_FOR_FOLD[fold]
        te_mask = adata.obs["src"].to_numpy() == fold
        val_mask = adata.obs["src"].to_numpy() == val_donor
        tr_all_mask = ~te_mask
        tr_inner_mask = (~te_mask) & (~val_mask)

        train_donors_all = [d for d in FOLDS_6 if d != fold]
        train_donors_inner = [d for d in FOLDS_6 if d not in (fold, val_donor)]

        folds[fold] = {
            "test_donor": fold,
            "val_donor": val_donor,
            "train_donors_all": train_donors_all,
            "train_donors_inner": train_donors_inner,
            "n_test": int(te_mask.sum()),
            "n_val": int(val_mask.sum()),
            "n_train_all": int(tr_all_mask.sum()),
            "n_train_inner": int(tr_inner_mask.sum()),
            "test_orig_cell_indices": adata.obs.loc[te_mask, "orig_cell_idx"].astype(int).tolist(),
            "test_subset_indices": np.where(te_mask)[0].astype(int).tolist(),
            "val_subset_indices": np.where(val_mask)[0].astype(int).tolist(),
            "train_inner_subset_indices": np.where(tr_inner_mask)[0].astype(int).tolist(),
            "train_all_subset_indices": np.where(tr_all_mask)[0].astype(int).tolist(),
        }
    return {
        "dataset": "GSE163973",
        "source_h5ad": "fib.h5ad",
        "task": "8-class_fibroblast_subtypes_6fold_LODO",
        "classes": CLASSES_8,
        "folds_order": FOLDS_6,
        "val_donor_map": VAL_DONOR_FOR_FOLD,
        "n_cells": int(adata.n_obs),
        "folds": folds,
    }


def compute_metrics(
    y_true_idx: np.ndarray,
    y_pred_idx: np.ndarray,
) -> Dict:
    labels = list(range(len(CLASSES_8)))
    per_cls = f1_score(y_true_idx, y_pred_idx, labels=labels, average=None, zero_division=0)
    return {
        "macro_f1": round(float(f1_score(y_true_idx, y_pred_idx, labels=labels, average="macro", zero_division=0)), 4),
        "weighted_f1": round(float(f1_score(y_true_idx, y_pred_idx, labels=labels, average="weighted", zero_division=0)), 4),
        "balanced_acc": round(float(balanced_accuracy_score(y_true_idx, y_pred_idx)), 4),
        "accuracy": round(float(accuracy_score(y_true_idx, y_pred_idx)), 4),
        "per_class_f1": {CLASSES_8[i]: round(float(per_cls[i]), 4) for i in labels},
    }


def compute_class_weights(y_train_idx: np.ndarray, n_classes: int = 8) -> np.ndarray:
    counts = np.bincount(y_train_idx, minlength=n_classes).astype(np.float64)
    counts = np.maximum(counts, 1.0)
    weights = len(y_train_idx) / (n_classes * counts)
    return weights.astype(np.float32)


def save_method_outputs(
    out_dir: str,
    method_tag: str,
    fold_rows: List[Dict],
    oof_rows: List[Dict],
    extra_meta: Dict,
) -> Tuple[str, str, str]:
    os.makedirs(out_dir, exist_ok=True)
    res_csv = os.path.join(out_dir, f"results_{method_tag}.csv")
    oof_csv = os.path.join(out_dir, f"oof_{method_tag}.csv")
    sum_json = os.path.join(out_dir, f"summary_{method_tag}.json")

    res_df = pd.DataFrame(fold_rows)
    res_df.to_csv(res_csv, index=False)

    oof_df = pd.DataFrame(oof_rows).sort_values("cell").reset_index(drop=True)
    oof_df.to_csv(oof_csv, index=False)

    # Global pooled OOF metrics across all 11,915 cells
    y_true_all = np.array([CLASS_TO_IDX[c] for c in oof_df["y_true"]], dtype=np.int64)
    y_pred_all = np.array([CLASS_TO_IDX[c] for c in oof_df["y_pred"]], dtype=np.int64)
    pooled_metrics = compute_metrics(y_true_all, y_pred_all)

    summary = {
        "method": method_tag,
        "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
        "n_folds": len(fold_rows),
        "n_cells_oof": int(len(oof_df)),
        "mean_fold_macro_f1": round(float(res_df["macro_f1"].mean()), 4),
        "std_fold_macro_f1": round(float(res_df["macro_f1"].std(ddof=1)), 4),
        "mean_fold_balanced_acc": round(float(res_df["balanced_acc"].mean()), 4),
        "mean_fold_accuracy": round(float(res_df["accuracy"].mean()), 4),
        "pooled_oof_metrics": pooled_metrics,
        "total_wall_seconds": round(float(res_df["fold_seconds"].sum()), 1),
        "max_peak_vram_gb": round(float(res_df["peak_vram_gb"].max()), 3),
        "per_fold": fold_rows,
        "config": extra_meta,
    }
    with open(sum_json, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)

    return res_csv, oof_csv, sum_json
