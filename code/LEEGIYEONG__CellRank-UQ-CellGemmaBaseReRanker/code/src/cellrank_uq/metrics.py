"""Evaluation metrics for ranking, selective prediction (AURC/AUGRC), and developability."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def _descending_order(scores: np.ndarray) -> np.ndarray:
    """Deterministic descending sort indices (mergesort preserves original order on ties)."""
    return np.argsort(-np.asarray(scores, dtype=np.float64), kind="mergesort")


def ndcg_at_k(y_true: np.ndarray, y_score: np.ndarray, k: int = 10) -> float:
    """Compute Normalized Discounted Cumulative Gain at K."""
    yt = np.asarray(y_true, dtype=np.float64)
    ys = np.asarray(y_score, dtype=np.float64)
    if len(yt) == 0 or k <= 0:
        return 0.0
    k_eff = min(k, len(yt))

    rel = np.maximum(0.0, yt)
    if np.all(rel <= 0.0):
        if np.ptp(yt) <= 0.0:
            return 0.0
        rel = yt - np.min(yt)

    order = _descending_order(ys)[:k_eff]
    ideal_order = _descending_order(rel)[:k_eff]

    discounts = np.log2(np.arange(2, k_eff + 2, dtype=np.float64))
    dcg = float(np.sum(rel[order] / discounts))
    idcg = float(np.sum(rel[ideal_order] / discounts))
    return float(dcg / idcg) if idcg > 0.0 else 0.0


def hit_rate_at_k(is_hit: np.ndarray, y_score: np.ndarray, k: int = 10) -> float:
    """Compute fraction of true hits among top-K ranked candidates."""
    hits = np.asarray(is_hit, dtype=np.float64)
    ys = np.asarray(y_score, dtype=np.float64)
    if len(hits) == 0 or k <= 0:
        return 0.0
    k_eff = min(k, len(hits))
    order = _descending_order(ys)[:k_eff]
    return float(np.mean(hits[order]))


def spearman_rho(y_true: np.ndarray, y_score: np.ndarray) -> float:
    """Compute Spearman rank correlation, returning 0.0 for constant vectors."""
    yt = np.asarray(y_true, dtype=np.float64)
    ys = np.asarray(y_score, dtype=np.float64)
    if len(yt) < 2 or np.ptp(yt) <= 1e-12 or np.ptp(ys) <= 1e-12:
        return 0.0
    rho, _ = spearmanr(yt, ys)
    return 0.0 if np.isnan(rho) else float(rho)


def risk_coverage_curve(
    errors: np.ndarray, confidence: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Return ``(coverages, selective_risks)`` sorted by descending confidence."""
    err = np.asarray(errors, dtype=np.float64)
    conf = np.asarray(confidence, dtype=np.float64)
    n = len(err)
    if n == 0:
        return np.array([], dtype=np.float64), np.array([], dtype=np.float64)
    order = _descending_order(conf)
    counts = np.arange(1, n + 1, dtype=np.float64)
    coverages = counts / float(n)
    selective_risks = np.cumsum(err[order]) / counts
    return coverages, selective_risks


def compute_aurc(errors: np.ndarray, confidence: np.ndarray) -> float:
    """Area Under Risk-Coverage Curve (Geifman & El-Yaniv, 2018)."""
    _, risks = risk_coverage_curve(errors, confidence)
    return float(np.mean(risks)) if len(risks) else 0.0


def compute_augrc(errors: np.ndarray, confidence: np.ndarray) -> float:
    """Area Under Generalized Risk-Coverage Curve (Traub et al., NeurIPS 2024)."""
    cov, risks = risk_coverage_curve(errors, confidence)
    return float(np.mean(cov * risks)) if len(risks) else 0.0


def risk_at_coverage(
    errors: np.ndarray, confidence: np.ndarray, target_coverage: float = 0.70
) -> float:
    """Selective risk at ``target_coverage`` (e.g., 70% retained candidates)."""
    _, risks = risk_coverage_curve(errors, confidence)
    n = len(risks)
    if n == 0:
        return 0.0
    idx = max(0, min(n - 1, int(np.ceil(target_coverage * n)) - 1))
    return float(risks[idx])


def top_k_developability_metrics(
    df: pd.DataFrame, score_col: str, k: int = 10
) -> dict[str, float]:
    """Compute Top-K Mean QED, BRENK alert rate, and Murcko scaffold diversity."""
    if df.empty or k <= 0:
        return {
            "top10_mean_qed": 0.0,
            "top10_brenk_rate": 0.0,
            "top10_scaffold_diversity": 0.0,
        }
    order = _descending_order(df[score_col].to_numpy())[: min(k, len(df))]
    top_k = df.iloc[order]
    return {
        "top10_mean_qed": float(top_k["qed"].mean()),
        "top10_brenk_rate": float(top_k["brenk_alert"].astype(float).mean()),
        "top10_scaffold_diversity": float(
            top_k["murcko_scaffold"].nunique() / len(top_k)
        ),
    }
