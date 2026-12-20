"""Benchmark evaluation metrics (Pearson delta, top-K DEG R^2, directional match, Parse holdouts)."""
from __future__ import annotations

import math
from typing import Sequence

DETERMINISTIC_PARSE_UNSEEN_CELL_TYPES: frozenset[str] = frozenset(
    {"CD4 Naive", "CD4 Memory", "Treg"}
)
DETERMINISTIC_PARSE_UNSEEN_CYTOKINES: frozenset[str] = frozenset(
    {"IL-6", "IL6"}
)


def is_deterministic_parse_zero_shot(cell_type: str, cytokine_label: str) -> dict[str, bool]:
    """Identify Report §M.2.3 deterministic Parse PBMC holdouts free of SFT partition leakage."""
    unseen_cell = cell_type in DETERMINISTIC_PARSE_UNSEEN_CELL_TYPES
    unseen_cyt = cytokine_label in DETERMINISTIC_PARSE_UNSEEN_CYTOKINES
    return {
        "unseen_cell_type_cd4": unseen_cell,
        "unseen_perturbation_il6_anchor": unseen_cyt,
        "any_deterministic_zero_shot": unseen_cell or unseen_cyt,
    }


def pearson_delta(
    predicted_expr: Sequence[float],
    real_expr: Sequence[float],
    control_expr: Sequence[float],
) -> float:
    """Compute cell-eval Pearson delta r(y_pred - x_ctrl, y_real - x_ctrl) across all G genes."""
    n = len(control_expr)
    if len(predicted_expr) != n or len(real_expr) != n or n == 0:
        raise ValueError("Mismatched or empty expression vectors")
    d_pred = [float(predicted_expr[i]) - float(control_expr[i]) for i in range(n)]
    d_real = [float(real_expr[i]) - float(control_expr[i]) for i in range(n)]
    mean_p = sum(d_pred) / n
    mean_r = sum(d_real) / n
    num = 0.0
    den_p = 0.0
    den_r = 0.0
    for dp, dr in zip(d_pred, d_real):
        vp = dp - mean_p
        vr = dr - mean_r
        num += vp * vr
        den_p += vp * vp
        den_r += vr * vr
    if den_p <= 1e-15 or den_r <= 1e-15:
        return 0.0
    return num / math.sqrt(den_p * den_r)


def deg_r2_topk(
    predicted_expr: Sequence[float],
    real_expr: Sequence[float],
    control_expr: Sequence[float],
    *,
    k: int = 20,
) -> float:
    """Variance explained R^2 across top-K ground-truth |LFC| DEGs (§M.3.3.1)."""
    n = len(control_expr)
    if len(predicted_expr) != n or len(real_expr) != n or k <= 0:
        raise ValueError("Invalid inputs for deg_r2_topk")
    ranked_idxs = sorted(
        range(n),
        key=lambda i: abs(float(real_expr[i]) - float(control_expr[i])),
        reverse=True,
    )[: min(k, n)]
    y_true = [float(real_expr[i]) for i in ranked_idxs]
    y_hat = [float(predicted_expr[i]) for i in ranked_idxs]
    mean_true = sum(y_true) / len(y_true)
    ss_res = sum((yt - yh) ** 2 for yt, yh in zip(y_true, y_hat))
    ss_tot = sum((yt - mean_true) ** 2 for yt in y_true)
    if ss_tot <= 1e-15:
        return 0.0
    return 1.0 - (ss_res / ss_tot)


def directional_match_fraction(
    predicted_lfc: Sequence[float],
    real_lfc: Sequence[float],
    significant_indices: Sequence[int],
) -> float:
    if not significant_indices:
        return 0.0
    matches = 0
    for idx in significant_indices:
        p = float(predicted_lfc[idx])
        r = float(real_lfc[idx])
        if (p > 0 and r > 0) or (p < 0 and r < 0) or (p == 0 and r == 0):
            matches += 1
    return matches / len(significant_indices)
