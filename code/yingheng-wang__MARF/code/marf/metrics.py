"""Standard expression accuracy and mechanistic spatial biology evaluation metrics."""

from __future__ import annotations

from operator import itemgetter
from typing import Any, Dict, List, Optional, Sequence
import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import pearsonr, spearmanr


def compute_expression_metrics(
    preds: np.ndarray,
    targets: np.ndarray,
    gene_names: Sequence[str],
) -> Dict[str, Any]:
    """Compute per-gene Pearson correlation, MSE, and R^2 summary statistics."""
    num_genes = targets.shape[1]
    l2_errors: List[float] = []
    r2_scores: List[float] = []
    pcc_values: List[float] = []
    per_gene: List[Dict[str, Any]] = []

    for g in range(num_genes):
        p = preds[:, g]
        y = targets[:, g]
        mse = float(np.mean((p - y) ** 2))
        ss_tot = float(np.sum((y - np.mean(y)) ** 2))
        ss_res = float(np.sum((y - p) ** 2))
        r2 = float(1.0 - ss_res / ss_tot) if ss_tot > 1e-12 else float("nan")

        if np.std(p) > 1e-12 and np.std(y) > 1e-12:
            r_val = float(pearsonr(y, p)[0])
        else:
            r_val = float("nan")

        l2_errors.append(mse)
        r2_scores.append(r2)
        pcc_values.append(r_val)
        per_gene.append({"gene": str(gene_names[g]), "pearson_corr": r_val})

    valid_pcc = [v for v in pcc_values if np.isfinite(v)]
    valid_r2 = [v for v in r2_scores if np.isfinite(v)]

    return {
        "n_spots": int(targets.shape[0]),
        "pearson_mean": float(np.mean(valid_pcc)) if valid_pcc else float("nan"),
        "pearson_std": float(np.std(valid_pcc)) if valid_pcc else float("nan"),
        "l2_error_q1": float(np.percentile(l2_errors, 25)),
        "l2_error_q2": float(np.median(l2_errors)),
        "l2_error_q3": float(np.percentile(l2_errors, 75)),
        "r2_score_q1": float(np.percentile(valid_r2, 25)) if valid_r2 else float("nan"),
        "r2_score_q2": float(np.median(valid_r2)) if valid_r2 else float("nan"),
        "r2_score_q3": float(np.percentile(valid_r2, 75)) if valid_r2 else float("nan"),
        "l2_errors": l2_errors,
        "r2_scores": r2_scores,
        "pearson_corrs": per_gene,
    }


def compute_morans_i(values: np.ndarray, neighbor_indices: np.ndarray) -> np.ndarray:
    """Compute per-gene Moran's I spatial autocorrelation over a fixed k-NN graph."""
    centered = values - values.mean(axis=0, keepdims=True)
    denom = np.sum(centered ** 2, axis=0)
    neighbor_mean = centered[neighbor_indices].mean(axis=1)
    numer = np.sum(centered * neighbor_mean, axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(denom > 1e-12, numer / denom, 0.0)


def _masked_mean_pcc(preds: np.ndarray, targets: np.ndarray, mask: np.ndarray) -> float:
    if int(mask.sum()) < 5:
        return float("nan")
    corrs = []
    for g in range(targets.shape[1]):
        yt = targets[mask, g]
        yp = preds[mask, g]
        if np.std(yt) > 1e-6 and np.std(yp) > 1e-6:
            corrs.append(float(pearsonr(yt, yp)[0]))
    return float(np.mean(corrs)) if corrs else float("nan")


def compute_mechanistic_metrics(
    preds: np.ndarray,
    targets: np.ndarray,
    coords: np.ndarray,
    visual: np.ndarray,
    std_preds: Optional[np.ndarray] = None,
    k: int = 8,
) -> Dict[str, float]:
    """Compute biological fidelity and boundary sharpness diagnostics on a slide.

    Metrics returned:
      - ``morans_i_mae``: MAE between predicted and ground-truth Moran's I across genes.
      - ``gene_coexp_corr``: Pearson correlation of upper-triangular G x G gene correlation matrices.
      - ``boundary_pcc``: Mean per-gene PCC on top-25% highest morphological gradient spots.
      - ``interior_pcc``: Mean per-gene PCC on the remaining 75% interior compartment spots.
      - ``uncertainty_err_spearman``: Spearman correlation between multi-sample std and RMSE.
    """
    num_spots, num_genes = targets.shape
    k_eff = min(k, max(1, num_spots - 1))
    tree = cKDTree(coords)
    _, raw_idx = tree.query(coords, k=k_eff + 1)
    nbr_idx = raw_idx[:, 1:] if raw_idx.ndim == 2 else raw_idx[:, None]

    mi_gt = compute_morans_i(targets, nbr_idx)
    mi_pr = compute_morans_i(preds, nbr_idx)
    morans_i_mae = float(np.mean(np.abs(mi_pr - mi_gt)))

    gt_corr = np.corrcoef(targets.T)
    pr_corr = np.corrcoef(preds.T)
    triu = np.triu_indices(num_genes, k=1)
    v_gt, v_pr = gt_corr[triu], pr_corr[triu]
    finite = np.isfinite(v_gt) & np.isfinite(v_pr)
    gene_coexp_corr = (
        float(pearsonr(v_gt[finite], v_pr[finite])[0]) if int(finite.sum()) > 2 else float("nan")
    )

    unit_vis = visual / (np.linalg.norm(visual, axis=-1, keepdims=True) + 1e-8)
    local_sim = np.sum(unit_vis[:, None, :] * unit_vis[nbr_idx], axis=-1).mean(axis=1)
    morph_gradient = 1.0 - local_sim
    boundary_mask = morph_gradient >= np.percentile(morph_gradient, 75)
    boundary_pcc = _masked_mean_pcc(preds, targets, boundary_mask)
    interior_pcc = _masked_mean_pcc(preds, targets, ~boundary_mask)

    unc_spearman = float("nan")
    if std_preds is not None and np.std(std_preds) > 1e-8:
        spot_rmse = np.sqrt(np.mean((preds - targets) ** 2, axis=1))
        spot_std = np.mean(std_preds, axis=1)
        if np.std(spot_std) > 1e-8 and np.std(spot_rmse) > 1e-8:
            unc_spearman = float(spearmanr(spot_std, spot_rmse)[0])

    return {
        "morans_i_mae": morans_i_mae,
        "gene_coexp_corr": gene_coexp_corr,
        "boundary_pcc": boundary_pcc,
        "interior_pcc": interior_pcc,
        "uncertainty_err_spearman": unc_spearman,
    }


def aggregate_kfold_metrics(fold_results: Sequence[Dict[str, Any]]) -> Dict[str, Any]:
    """Aggregate scalar, mechanistic, and per-gene Pearson metrics across K folds."""
    if not fold_results:
        raise ValueError("Cannot aggregate an empty list of fold results.")

    fold_pcc = [r["pearson_mean"] for r in fold_results if np.isfinite(r.get("pearson_mean", float("nan")))]
    summary: Dict[str, Any] = {
        "num_folds": len(fold_results),
        "pearson_mean": float(np.mean(fold_pcc)) if fold_pcc else float("nan"),
        "pearson_std": float(np.std(fold_pcc)) if fold_pcc else float("nan"),
    }

    scalar_keys = [
        "anchor_pearson_mean",
        "euler_1sample_pcc",
        "nfe1_pcc",
        "delta_ode_pcc",
        "best_val_pcc",
        "morans_i_mae",
        "gene_coexp_corr",
        "boundary_pcc",
        "interior_pcc",
        "uncertainty_err_spearman",
        "l2_error_q2",
        "r2_score_q2",
    ]
    for key in scalar_keys:
        vals = [r[key] for r in fold_results if key in r and np.isfinite(r[key])]
        if vals:
            summary[f"{key}_mean"] = float(np.mean(vals))
            summary[f"{key}_std"] = float(np.std(vals))

    # Per-gene mean/std across folds
    gene_buckets: Dict[str, List[float]] = {}
    for res in fold_results:
        for entry in res.get("pearson_corrs", []):
            gene_name = entry.get("gene", entry.get("name"))
            val = entry.get("pearson_corr", float("nan"))
            if gene_name is not None and np.isfinite(val):
                gene_buckets.setdefault(str(gene_name), []).append(float(val))

    per_gene_summary = [
        {"gene": g, "mean": float(np.mean(vals)), "std": float(np.std(vals))}
        for g, vals in gene_buckets.items()
    ]
    per_gene_summary.sort(key=itemgetter("mean"), reverse=True)
    summary["pearson_corrs"] = per_gene_summary
    return summary
