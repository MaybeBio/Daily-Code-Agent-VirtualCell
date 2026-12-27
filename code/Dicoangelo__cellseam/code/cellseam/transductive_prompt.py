"""CellSeam v2: Query-Conditioned Transductive I-Optimal Prompt Compiler (MP-IOpt).

Solves the limitation discovered in our v1 free-T4 Stack-Large-Aligned experiment:
unconditioned D-optimality (`select_mp_dopt`) maximizes source-pool volume uniformly,
which excels on heterogeneous multi-perturbation pools (Arc PIE RPE1) but can oversample
boundary outliers on homogeneous single-cell-type prompts (Kang 2018 CD4 T stim).

MP-IOpt solves Transductive / I-Optimal Experimental Design strictly from admissible
inputs `(X_source, X_query)` (zero target perturbation leakage):
    min_{|S|=m}  Tr(Q (Z_S^T Z_S + lambda I)^{-1} Q^T)
where `Z` are Marchenko-Pastur spike-denoised source coordinates and `Q` is the target
query covariance factor in the same MP-denoised basis. By Sherman-Morrison (Lean Thm 24),
adding source point `z_i` yields the exact closed-form trace variance reduction:
    Delta_I(i) = ||Q A^{-1} z_i||_2^2 / (1 + z_i^T A^{-1} z_i) >= 0,
computable in O(n * d^2) per step and updated in O(d^2) without matrix inversions.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from .spectral_curation import _erank_from_sv, _fast_gram_svd, _fast_mp_audit


def _project_mp_signal_basis(
    X_source: np.ndarray,
    X_query: np.ndarray | None = None,
    max_mp_dim: int = 24,
) -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    """Build MP-denoised shared feature coordinates `(Z_src, Q_factor)` with zero test-label use."""
    Xs = np.asarray(X_source, dtype=np.float64)
    mu_s = Xs.mean(axis=0, keepdims=True)
    Xsc = Xs - mu_s
    U_s, s_s = _fast_gram_svd(Xsc, center=False)
    mp = _fast_mp_audit(Xs, s_s)

    n_s = Xs.shape[0]
    d_sig = max(4, min(int(mp["n_spikes"]) + 2, max_mp_dim, len(s_s), n_s - 1))
    s_top = s_s[:d_sig]
    eigs = (s_top * s_top) / max(n_s - 1, 1)
    lam_plus = float(mp["lambda_plus"])
    shrink = np.sqrt(np.clip(1.0 - 0.5 * lam_plus / np.maximum(eigs, 1e-12), 0.15, 1.0))

    # Right singular vectors V_top: (d_sig, d_g)
    V_top = (U_s[:, :d_sig].T @ Xsc) / np.maximum(s_top[:, None], 1e-12)
    Z_src = (U_s[:, :d_sig] * (s_top * shrink)[None, :]).astype(np.float64)
    z_scale = float(np.sqrt(np.mean(np.sum(Z_src * Z_src, axis=1)))) + 1e-9
    Z_src = Z_src / z_scale

    if X_query is not None and len(X_query) > 0:
        Xq = np.asarray(X_query, dtype=np.float64)
        # Include both query centered variance AND source-to-query mean shift direction
        # so the selected prompt covers both the query manifold and its cross-context bridge.
        Xqc = Xq - Xq.mean(axis=0, keepdims=True)
        Z_q_var = ((Xqc @ V_top.T) * shrink[None, :]) / z_scale
        # Subspace covariance square-root factor M_q = Q^T Q = (1/n_q) Z_q_var^T Z_q_var + mean_bridge
        mu_shift = ((Xq.mean(axis=0, keepdims=True) - mu_s) @ V_top.T) * shrink[None, :] / z_scale
        M_q = (Z_q_var.T @ Z_q_var) / max(len(Xq), 1) + 0.5 * (mu_shift.T @ mu_shift)
        # Ensure strict SPD floor so every MP spike retains non-zero weight
        M_q = 0.85 * M_q + 0.15 * (np.trace(M_q) / max(d_sig, 1) + 1e-6) * np.eye(d_sig)
    else:
        M_q = (Z_src.T @ Z_src) / max(n_s, 1) + 1e-6 * np.eye(d_sig)

    # Symmetric square-root factor Q_fac such that Q_fac^T Q_fac = M_q
    w_q, U_q = np.linalg.eigh(0.5 * (M_q + M_q.T))
    w_q = np.maximum(w_q, 1e-12)
    Q_fac = (np.sqrt(w_q)[:, None] * U_q.T).astype(np.float64)  # (d_sig, d_sig)
    return Z_src, Q_fac, {"mp_audit": mp, "d_sig_used": d_sig}


def select_mp_iopt(
    X_source: np.ndarray,
    m: int,
    X_query: np.ndarray | None = None,
    *,
    ridge: float = 0.25,
    max_mp_dim: int = 24,
    herding_weight: float = 0.35,
    outlier_trim_quantile: float = 0.96,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Query-Conditioned Transductive I-Optimal + Mean-Bridge Prompt Compiler.

    Strictly zero target-perturbation leakage: depends ONLY on source prompt pool
    `X_source` and unperturbed target query features `X_query` (if provided).

    Objective at each greedy step combines:
      1. Exact Sherman-Morrison I-optimal trace variance reduction on `X_query`:
             Delta_I(i) = ||Q_fac A^{-1} z_i||_2^2 / (1 + z_i^T A^{-1} z_i)
         (Lean Theorem 24: strictly positive and monotonically reduces Tr(Q A^{-1} Q^T)).
      2. Kernel-Herding distribution fidelity (prevents boundary outlier collapse on
         homogeneous single-cell prompts like Kang 2018 CD4 T cells).
    """
    Xs = np.asarray(X_source, dtype=np.float64)
    n = Xs.shape[0]
    m = min(int(m), n)
    if m <= 0:
        return np.array([], dtype=np.int64), {
            "erank_retention": 0.0,
            "initial_iopt_trace": 0.0,
            "final_iopt_trace": 0.0,
            "trace_reduction_frac": 0.0,
        }
    if m >= n:
        return np.arange(n, dtype=np.int64), {
            "erank_retention": 1.0,
            "initial_iopt_trace": 0.0,
            "final_iopt_trace": 0.0,
            "trace_reduction_frac": 1.0,
        }

    Z, Q_fac, proj_meta = _project_mp_signal_basis(Xs, X_query=X_query, max_mp_dim=max_mp_dim)
    d_sig = Z.shape[1]

    # Soft outlier damping on extreme homogeneous-pool edge artifacts (> 96th percentile norm)
    norms = np.linalg.norm(Z, axis=1)
    cap = float(np.quantile(norms, outlier_trim_quantile)) + 1e-12
    damp = np.where(norms > cap, cap / np.maximum(norms, 1e-12), 1.0)
    Z_eff = Z * damp[:, None]

    # RBF kernel for distribution-preserving herding over Z_eff
    sq = np.sum(Z_eff * Z_eff, axis=1)
    d2 = np.maximum(sq[:, None] + sq[None, :] - 2.0 * (Z_eff @ Z_eff.T), 0.0)
    med_d2 = float(np.median(d2[np.triu_indices(n, k=1)])) if n > 1 else 1.0
    K = np.exp(-d2 / max(med_d2, 1e-6))

    # Query-affinity weights: weight herding toward source cells closest to the query manifold
    # when X_query is provided, while maintaining full-pool mean fidelity.
    if X_query is not None and len(X_query) > 0:
        # Target mean in Z_eff coordinates is 0 (centered), while high-relevance source cells
        # have strong alignment with Q_fac.
        q_align = np.linalg.norm(Z_eff @ Q_fac.T, axis=1)
        q_w = 0.70 + 0.30 * (q_align / (float(np.mean(q_align)) + 1e-12))
        q_w = q_w / float(np.sum(q_w))
    else:
        q_w = np.full(n, 1.0 / n, dtype=np.float64)
    target_kmean = K @ q_w

    A_inv = (1.0 / max(float(ridge), 1e-6)) * np.eye(d_sig, dtype=np.float64)
    initial_trace = float(np.sum((Q_fac @ A_inv) * Q_fac))
    cum_trace_red = 0.0

    selected: list[int] = []
    chosen = np.zeros(n, dtype=bool)
    sum_k_sel = np.zeros(n, dtype=np.float64)

    for step in range(m):
        # Exact vectorized Sherman-Morrison I-optimal variance reduction (Lean Thm 24):
        # AZ[i] = A^{-1} z_i, denom[i] = 1 + z_i^T A^{-1} z_i, num[i] = ||Q_fac A^{-1} z_i||_2^2
        AZ = Z_eff @ A_inv  # (n, d_sig)
        denom = 1.0 + np.sum(Z_eff * AZ, axis=1)
        QAZ = AZ @ Q_fac.T  # (n, d_sig)
        delta_iopt = np.sum(QAZ * QAZ, axis=1) / np.maximum(denom, 1e-12)

        # Kernel herding marginal MMD reduction (preserves source mean & avoids outlier bias)
        if step == 0:
            herd = target_kmean - 0.5 * np.diag(K)
        else:
            herd = target_kmean - sum_k_sel / float(step + 1)

        # Normalize both terms to unit scale on remaining candidates for balanced optimization
        avail = ~chosen
        di_std = float(np.std(delta_iopt[avail])) + 1e-12
        hd_std = float(np.std(herd[avail])) + 1e-12
        di_norm = (delta_iopt - float(np.mean(delta_iopt[avail]))) / di_std
        hd_norm = (herd - float(np.mean(herd[avail]))) / hd_std

        score = (1.0 - herding_weight) * di_norm + herding_weight * hd_norm
        score[chosen] = -np.inf
        best = int(np.argmax(score))

        selected.append(best)
        chosen[best] = True
        sum_k_sel += K[:, best]
        cum_trace_red += float(delta_iopt[best])

        # Exact rank-1 Sherman-Morrison inverse update
        v = A_inv @ Z_eff[best]
        d_best = 1.0 + float(Z_eff[best] @ v)
        A_inv = A_inv - np.outer(v, v) / max(d_best, 1e-12)

    final_trace = float(np.sum((Q_fac @ A_inv) * Q_fac))
    sel_idx = np.sort(np.asarray(selected, dtype=np.int64))
    _, s_sel = _fast_gram_svd(Xs[sel_idx], center=True)
    sel_erank = _erank_from_sv(s_sel, nominal=min(len(sel_idx), Xs.shape[1]))["erank"]
    full_erank = float(proj_meta["mp_audit"]["erank"])

    return sel_idx, {
        "mp_audit": proj_meta["mp_audit"],
        "d_sig_used": d_sig,
        "initial_iopt_trace": initial_trace,
        "final_iopt_trace": final_trace,
        "cum_iopt_trace_reduction": cum_trace_red,
        "trace_reduction_frac": float(
            (initial_trace - final_trace) / max(initial_trace, 1e-12)
        ),
        "selected_erank": float(sel_erank),
        "full_erank": full_erank,
        "erank_retention": float(sel_erank / max(full_erank, 1e-9)),
    }
