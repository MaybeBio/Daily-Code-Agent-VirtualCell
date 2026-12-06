"""Mandatory reviewer-proofing baselines (Ahlmann-Eltze Nat Methods 2025 & Systema)."""

from __future__ import annotations

from typing import Mapping, Sequence

import numpy as np
from sklearn.linear_model import Ridge

from cisprotect.evaluation.metrics import pearson_delta


def evaluate_mean_shift_baseline(
    genes: Sequence[str],
    mean_deltas: Mapping[str, float],
    true_deltas: Mapping[str, float],
) -> dict[str, float]:
    """Evaluate the dataset-wide population mean-shift baseline against observed kidney deltas."""
    ms_upper = {k.upper(): float(v) for k, v in mean_deltas.items()}
    true_upper = {k.upper(): float(v) for k, v in true_deltas.items()}
    shared = [g.upper() for g in genes if g.upper() in ms_upper and g.upper() in true_upper]
    pred = np.array([ms_upper[g] for g in shared], dtype=np.float64)
    true = np.array([true_upper[g] for g in shared], dtype=np.float64)
    nonzero = np.abs(true) > 1e-8
    dir_acc = float(np.mean(np.sign(pred[nonzero]) == np.sign(true[nonzero]))) if nonzero.sum() else float("nan")
    return {
        "baseline": "mean_shift_global",
        "n_genes": float(len(shared)),
        "pearson_delta": pearson_delta(pred, true),
        "directional_accuracy": dir_acc,
    }


def evaluate_ridge_baseline(
    ctrl_expr: np.ndarray,
    true_delta: np.ndarray,
    n_folds: int = 5,
    alpha: float = 10.0,
) -> dict[str, float]:
    """Cross-validated linear/ridge baseline predicting delta from baseline gene expression level.

    Tests how much of the perturbation shift is trivially explained by baseline expression magnitude
    (regression-to-the-mean / housekeeping scaling), a key failure mode noted by Systema (2025).
    """
    x = np.asarray(ctrl_expr, dtype=np.float64).reshape(-1, 1)
    y = np.asarray(true_delta, dtype=np.float64)
    n = len(y)
    preds = np.zeros_like(y)
    idx = np.arange(n)
    folds = np.array_split(idx, n_folds)
    for k in range(n_folds):
        val_idx = folds[k]
        train_idx = np.concatenate([folds[j] for j in range(n_folds) if j != k])
        reg = Ridge(alpha=alpha)
        reg.fit(x[train_idx], y[train_idx])
        preds[val_idx] = reg.predict(x[val_idx])

    nonzero = np.abs(y) > 1e-8
    dir_acc = float(np.mean(np.sign(preds[nonzero]) == np.sign(y[nonzero]))) if nonzero.sum() else float("nan")
    return {
        "baseline": "ridge_baseline_expr",
        "n_genes": float(n),
        "pearson_delta": pearson_delta(preds, y),
        "directional_accuracy": dir_acc,
    }
