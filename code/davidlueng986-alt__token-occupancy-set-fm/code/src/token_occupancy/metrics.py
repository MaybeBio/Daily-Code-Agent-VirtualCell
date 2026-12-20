"""Evaluation metrics, paired Wilcoxon signed-rank tests, and Benjamini-Hochberg FDR control."""
from __future__ import annotations

import numpy as np
from scipy.stats import pearsonr, spearmanr, wilcoxon
from sklearn.metrics import average_precision_score, roc_auc_score


def benjamini_hochberg(pvals: list[float] | np.ndarray) -> np.ndarray:
    """Compute Benjamini-Hochberg FDR-adjusted q-values."""
    p = np.asarray(pvals, dtype=np.float64)
    m = len(p)
    order = np.argsort(p)
    q = np.empty(m, dtype=np.float64)
    prev = 1.0
    for rank_rev, idx in enumerate(order[::-1]):
        rk = m - rank_rev
        prev = min(prev, p[idx] * m / rk)
        q[idx] = prev
    return q


def directional_deg_metrics(scores: np.ndarray, truth: np.ndarray, top_k: int = 100) -> tuple[float, float]:
    """Compute balanced directional AUROC and AUPRC on top-K up- and down-regulated items."""
    G = len(truth)
    up_i = np.argsort(truth)[-top_k:]
    dn_i = np.argsort(truth)[:top_k]
    yu = np.zeros(G, dtype=np.int32)
    yu[up_i] = 1
    yd = np.zeros(G, dtype=np.int32)
    yd[dn_i] = 1
    auc = 0.5 * (roc_auc_score(yu, scores) + roc_auc_score(yd, -scores))
    ap = 0.5 * (average_precision_score(yu, scores) + average_precision_score(yd, -scores))
    return float(auc), float(ap)


def eval_perturbation_predictions(
    pred_res: np.ndarray,
    prior_delta: np.ndarray,
    true_delta: np.ndarray,
    top_k: int = 100,
) -> dict[str, float]:
    """Evaluate genome-wide perturbation reconstruction metrics across N conditions."""
    true_res = true_delta - prior_delta
    pred_delta = prior_delta + pred_res
    keys = ["pearson_delta", "pearson_res", "rho_res", "auc_dir_total", "auc_dir_res", "pr_dir_res", "r2_20", "r2_100"]
    acc: dict[str, list[float]] = {k: [] for k in keys}
    for i in range(pred_res.shape[0]):
        td, tr, pd, pr = true_delta[i], true_res[i], pred_delta[i], pred_res[i]
        acc["pearson_delta"].append(float(pearsonr(pd, td).statistic) if np.std(pd) > 1e-12 else 0.0)
        acc["pearson_res"].append(float(pearsonr(pr, tr).statistic) if np.std(pr) > 1e-12 else 0.0)
        acc["rho_res"].append(float(spearmanr(pr, tr).statistic) if np.std(pr) > 1e-12 else 0.0)
        at, _ = directional_deg_metrics(pd, td, top_k=top_k)
        ar, ap = directional_deg_metrics(pr, tr, top_k=top_k)
        acc["auc_dir_total"].append(at)
        acc["auc_dir_res"].append(ar)
        acc["pr_dir_res"].append(ap)
        for k_sub, kname in [(20, "r2_20"), (100, "r2_100")]:
            idx = np.argsort(np.abs(td))[-k_sub:]
            r = pearsonr(pd[idx], td[idx]).statistic if np.std(pd[idx]) > 1e-12 else 0.0
            acc[kname].append(float(r**2))
    return {k: float(np.mean(v)) for k, v in acc.items()}


def paired_wilcoxon_suite(a_new: np.ndarray, a_base: np.ndarray, alternative: str = "greater") -> dict[str, float]:
    """Paired one- or two-sided Wilcoxon signed-rank test summary."""
    diff = np.asarray(a_new, dtype=np.float64) - np.asarray(a_base, dtype=np.float64)
    _, pval = wilcoxon(a_new, a_base, alternative=alternative)
    return {
        "n": int(len(diff)),
        "base_mean": float(np.mean(a_base)),
        "new_mean": float(np.mean(a_new)),
        "delta": float(np.mean(diff)),
        "wins": int(np.sum(diff > 0)),
        "win_rate": float(np.mean(diff > 0)),
        "p_raw": float(pval),
    }
