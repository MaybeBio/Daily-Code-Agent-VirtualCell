"""Stage 1 rank-based and deconfounded residual evaluation metrics for CellGemma."""

from __future__ import annotations

from typing import Iterable, Mapping, Sequence

import numpy as np
from scipy import stats


def rank_list_to_signed_scores(
    up_genes: Sequence[str],
    down_genes: Sequence[str],
    decay: str = "reciprocal_log",
) -> dict[str, float]:
    """Convert Stage 1 ranked (+GENE / -GENE) lists into signed continuous priority scores.

    Earlier ranks carry higher magnitude, per CellGemma's official model card:
    'Ranks carry meaning: genes listed earlier are predicted to have larger residual changes.'
    """
    scores: dict[str, float] = {}

    def _weight(rank_idx: int, total: int) -> float:
        if decay == "reciprocal_log":
            return float(1.0 / np.log2(rank_idx + 2.0))
        if decay == "linear":
            return float((total - rank_idx) / max(total, 1))
        raise ValueError(f"Unsupported decay mode: {decay}")

    for idx, g in enumerate(up_genes):
        key = g.upper()
        scores[key] = scores.get(key, 0.0) + _weight(idx, len(up_genes))

    for idx, g in enumerate(down_genes):
        key = g.upper()
        scores[key] = scores.get(key, 0.0) - _weight(idx, len(down_genes))

    return scores


def signature_activity_score(
    gene_scores: Mapping[str, float],
    signature_genes: Iterable[str],
) -> float:
    """Mean signed residual priority score across a biological signature gene set."""
    sig = [g.upper() for g in signature_genes]
    if not sig:
        return 0.0
    vals = [float(gene_scores.get(g, 0.0)) for g in sig]
    return float(np.mean(vals))


def evaluate_stage1_against_ground_truth(
    up_genes: Sequence[str],
    down_genes: Sequence[str],
    true_deltas: Mapping[str, float],
    top_deg_k: int = 200,
    mean_shift_deltas: Mapping[str, float] | None = None,
) -> dict[str, float]:
    """Evaluate Stage 1 ranked residual predictions against empirical human kidney DEGs.

    Computes both raw and deconfounded (mean-shift subtracted) directional concordance,
    Spearman rank correlation on predicted genes, and top-K DEG recall/precision.
    """
    true_upper = {k.upper(): float(v) for k, v in true_deltas.items()}
    if mean_shift_deltas:
        ms_upper = {k.upper(): float(v) for k, v in mean_shift_deltas.items()}
        target_upper = {g: val - ms_upper.get(g, 0.0) for g, val in true_upper.items()}
    else:
        target_upper = true_upper

    pred_scores = rank_list_to_signed_scores(up_genes, down_genes)
    overlap_genes = [g for g in pred_scores if g in target_upper]

    if len(overlap_genes) < 5:
        return {
            "n_predicted_overlap": float(len(overlap_genes)),
            "spearman_r": float("nan"),
            "spearman_p": float("nan"),
            "pearson_r": float("nan"),
            "directional_accuracy": float("nan"),
            "top_k_up_recall": 0.0,
            "top_k_down_recall": 0.0,
        }

    pred_vec = np.array([pred_scores[g] for g in overlap_genes], dtype=np.float64)
    true_vec = np.array([target_upper[g] for g in overlap_genes], dtype=np.float64)

    sp_r, sp_p = stats.spearmanr(pred_vec, true_vec)
    pe_r, _ = stats.pearsonr(pred_vec, true_vec)

    nonzero_mask = np.abs(true_vec) > 1e-8
    if nonzero_mask.sum() > 0:
        dir_acc = float(np.mean(np.sign(pred_vec[nonzero_mask]) == np.sign(true_vec[nonzero_mask])))
    else:
        dir_acc = float("nan")

    # Top-K empirical up/down DEG recall
    sorted_true = sorted(target_upper.items(), key=lambda kv: kv[1], reverse=True)
    true_top_up = {g for g, v in sorted_true[:top_deg_k] if v > 0}
    true_top_down = {g for g, v in sorted_true[-top_deg_k:] if v < 0}

    pred_up_set = {g.upper() for g in up_genes}
    pred_down_set = {g.upper() for g in down_genes}

    up_recall = len(pred_up_set & true_top_up) / max(len(true_top_up), 1)
    down_recall = len(pred_down_set & true_top_down) / max(len(true_top_down), 1)

    return {
        "n_predicted_overlap": float(len(overlap_genes)),
        "spearman_r": float(sp_r) if np.isfinite(sp_r) else float("nan"),
        "spearman_p": float(sp_p) if np.isfinite(sp_p) else float("nan"),
        "pearson_r": float(pe_r) if np.isfinite(pe_r) else float("nan"),
        "directional_accuracy": dir_acc,
        "top_k_up_recall": float(up_recall),
        "top_k_down_recall": float(down_recall),
    }


def pearson_delta(pred_delta: np.ndarray, true_delta: np.ndarray) -> float:
    """Standard Pearson Delta correlation between predicted and observed expression changes."""
    p = np.asarray(pred_delta, dtype=np.float64)
    t = np.asarray(true_delta, dtype=np.float64)
    if p.size < 3 or np.std(p) < 1e-12 or np.std(t) < 1e-12:
        return float("nan")
    r, _ = stats.pearsonr(p, t)
    return float(r)
