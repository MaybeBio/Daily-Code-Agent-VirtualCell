"""Step 3: Epistasis Residual SVD-Rank & Single-Cell Distributional Collapse (Wasserstein/EMD + Sarle Bimodality)."""

from __future__ import annotations

from typing import Any

import numpy as np
from scipy.stats import kurtosis, skew, wasserstein_distance

from .eval_harness import top_de_indices


def sarle_bimodality_coefficient(x: np.ndarray) -> float:
    """Compute Sarle's bimodality coefficient b = (g1^2 + 1) / (k + 3*(n-1)^2/((n-2)*(n-3))).
    Values > 5/9 (~0.5556) indicate a bimodal or multimodal distribution."""
    x = np.asarray(x, dtype=np.float64)
    n = x.size
    if n < 4 or np.std(x) < 1e-12:
        return 0.0
    g1 = float(skew(x, bias=False))
    k_excess = float(kurtosis(x, fisher=True, bias=False))
    denom = k_excess + 3.0 * ((n - 1.0) ** 2) / ((n - 2.0) * (n - 3.0))
    if denom <= 1e-12 or not np.isfinite(denom):
        return 0.0
    b = (g1 * g1 + 1.0) / denom
    return float(max(0.0, min(1.0, b))) if np.isfinite(b) else 0.0


def compute_residual_svd_spectrum(residual_matrix: np.ndarray) -> dict[str, Any]:
    """Compute SVD spectrum & effective ranks capturing 50% / 80% / 90% of residual variance."""
    if residual_matrix.size == 0 or residual_matrix.shape[0] < 2:
        return {"n_samples": int(residual_matrix.shape[0]), "rank_50": 0, "rank_80": 0, "rank_90": 0, "cum_energy": []}
    centered = residual_matrix - residual_matrix.mean(axis=0, keepdims=True)
    _, svals, _ = np.linalg.svd(centered, full_matrices=False)
    energy = svals ** 2
    tot = float(np.sum(energy))
    if tot <= 1e-15:
        return {"n_samples": int(residual_matrix.shape[0]), "rank_50": 0, "rank_80": 0, "rank_90": 0, "cum_energy": []}
    cum = np.cumsum(energy) / tot
    r50 = int(np.searchsorted(cum, 0.50) + 1)
    r80 = int(np.searchsorted(cum, 0.80) + 1)
    r90 = int(np.searchsorted(cum, 0.90) + 1)
    return {
        "n_samples": int(residual_matrix.shape[0]),
        "n_genes": int(residual_matrix.shape[1]),
        "rank_50": r50,
        "rank_80": r80,
        "rank_90": r90,
        "top10_singular_values": [round(float(x), 4) for x in svals[:10]],
        "cum_energy": [round(float(x), 5) for x in cum[: min(40, len(cum))]],
    }


def compute_distributional_collapse_audit(
    X_norm: np.ndarray,
    pert_labels: np.ndarray,
    target_perts: list[str],
    true_deltas: dict[str, np.ndarray],
    pred_deltas: dict[str, np.ndarray],
    gene_names: list[str],
    de_k: int = 20,
    bimodality_thresh: float = 5.0 / 9.0,
    ctrl_subsample: int = 2000,
    seed: int = 42,
) -> dict[str, Any]:
    """Quantify what scalar-mean decoding erases on single-cell distributions:
      - 1D Wasserstein-1 (EMD) of true perturbed cells vs control cells (top-20 DE genes)
      - 1D Wasserstein-1 (EMD) of true perturbed cells vs CellGemma's scalar-shifted control
        distribution max(0, X_ctrl + pred_delta)
      - Variance ratio (pert / ctrl), excess kurtosis, and Sarle's bimodality coefficient (> 5/9)
    """
    rng = np.random.default_rng(seed)
    ctrl_idx = np.where(pert_labels == "control")[0]
    if len(ctrl_idx) > ctrl_subsample:
        ctrl_idx = rng.choice(ctrl_idx, size=ctrl_subsample, replace=False)
    X_ctrl = X_norm[ctrl_idx]

    per_pert = []
    for p in target_perts:
        if p not in true_deltas or p not in pred_deltas:
            continue
        p_idx = np.where(pert_labels == p)[0]
        if len(p_idx) < 10:
            continue
        X_p = X_norm[p_idx]
        de_idx = top_de_indices(true_deltas[p], k=de_k)
        pd = pred_deltas[p]

        emd_vs_ctrl = []
        emd_vs_scalar_cg = []
        var_ratios = []
        kurt_list = []
        bimod_coefs = []
        bimod_genes = []

        for gi in de_idx:
            c_vals = X_ctrl[:, gi]
            p_vals = X_p[:, gi]
            shifted_ctrl = np.maximum(0.0, c_vals + float(pd[gi]))
            emd_vs_ctrl.append(float(wasserstein_distance(p_vals, c_vals)))
            emd_vs_scalar_cg.append(float(wasserstein_distance(p_vals, shifted_ctrl)))
            cv = float(np.var(c_vals))
            pv = float(np.var(p_vals))
            var_ratios.append(pv / max(cv, 1e-4))
            kurt_list.append(float(kurtosis(p_vals, fisher=True, bias=False)) if np.std(p_vals) > 1e-8 else 0.0)
            # Compute bimodality on expressing cells OR full cells (flag strong bimodality where std > 0.25)
            bc = sarle_bimodality_coefficient(p_vals) if np.std(p_vals) > 0.25 else 0.0
            bimod_coefs.append(bc)
            if bc > bimodality_thresh:
                bimod_genes.append((gene_names[gi], round(bc, 3)))

        per_pert.append({
            "perturbation": p,
            "n_cells": int(len(p_idx)),
            "mean_emd_vs_ctrl": round(float(np.mean(emd_vs_ctrl)), 4),
            "mean_emd_vs_scalar_cg": round(float(np.mean(emd_vs_scalar_cg)), 4),
            "median_var_ratio": round(float(np.median(var_ratios)), 4),
            "mean_excess_kurtosis": round(float(np.mean(kurt_list)), 4),
            "max_bimodality": round(float(np.max(bimod_coefs)), 4) if bimod_coefs else 0.0,
            "n_bimodal_de20": len(bimod_genes),
            "has_strong_bimodality": len(bimod_genes) >= 3,
            "top_bimodal_genes": sorted(bimod_genes, key=lambda x: -x[1])[:5],
        })

    n_strong = sum(1 for r in per_pert if r["has_strong_bimodality"])
    n_any = sum(1 for r in per_pert if r["n_bimodal_de20"] >= 1)
    return {
        "n_evaluated": len(per_pert),
        "mean_emd_vs_ctrl": round(float(np.mean([r["mean_emd_vs_ctrl"] for r in per_pert])), 4) if per_pert else 0.0,
        "mean_emd_vs_scalar_cg": round(float(np.mean([r["mean_emd_vs_scalar_cg"] for r in per_pert])), 4) if per_pert else 0.0,
        "median_var_ratio": round(float(np.median([r["median_var_ratio"] for r in per_pert])), 4) if per_pert else 1.0,
        "pct_strong_bimodal_ge3_de20": round(100.0 * n_strong / max(len(per_pert), 1), 1),
        "pct_any_bimodal_de20": round(100.0 * n_any / max(len(per_pert), 1), 1),
        "top_bimodal_perts": sorted(per_pert, key=lambda r: (-r["n_bimodal_de20"], -r["mean_emd_vs_scalar_cg"]))[:10],
        "per_pert": per_pert,
    }
