"""Metaventions BoundaryCore & Burstiness/LP4FM Epistemic/Spectral Sensors for CellSeam.

Provides:
  - Roy-Vetterli spectral effective rank (`eRank`) & SVD collapse tomography
  - Marchenko-Pastur random-matrix bulk edge (`lambda_+`) & spike count
  - Range-Nullspace Epistemic Energy Certificate (`EER`, `PFR`, hideability `rho(v)`)
  - Subspace principal angles (`C_spec`) & Procrustes readout alignment
  - RMS Spread Illusion detector (catching flat aggregate metrics hiding collapse)
  - Benjamini-Hochberg FDR + paired Wilcoxon signed-rank + bootstrap 95% CI
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from typing import Any

import numpy as np
from scipy import stats


def roy_vetterli_erank(X: np.ndarray, center: bool = True) -> dict[str, float]:
    """Compute Roy-Vetterli Shannon spectral effective rank of matrix X (n x d)."""
    X_arr = np.asarray(X, dtype=np.float64)
    if X_arr.ndim != 2 or min(X_arr.shape) == 0:
        return {"erank": 0.0, "nominal_dim": 0.0, "norm_rank": 0.0, "top1_energy": 0.0}
    if center:
        X_arr = X_arr - X_arr.mean(axis=0, keepdims=True)
    s = np.linalg.svd(X_arr, compute_uv=False)
    s = s[s > 1e-12]
    if len(s) == 0:
        return {
            "erank": 0.0,
            "nominal_dim": float(min(X_arr.shape)),
            "norm_rank": 0.0,
            "top1_energy": 0.0,
        }
    p = s / np.sum(s)
    entropy = -float(np.sum(p * np.log(np.clip(p, 1e-15, None))))
    erank = math.exp(entropy)
    energy = s * s
    top1_energy = float(energy[0] / np.sum(energy))
    nominal = float(min(X_arr.shape))
    return {
        "erank": float(erank),
        "nominal_dim": nominal,
        "norm_rank": float(erank / nominal) if nominal > 0 else 0.0,
        "top1_energy": top1_energy,
        "cond_number": float(s[0] / s[-1]) if s[-1] > 1e-12 else float("inf"),
    }


def marchenko_pastur_audit(X: np.ndarray, center: bool = True) -> dict[str, Any]:
    """Compute Marchenko-Pastur bulk edge, spike count, and noise-bulk energy ratio.

    Estimates bulk noise variance `sigma_sq` robustly via the median eigenvalue
    normalized by the theoretical MP median (Gavish & Donoho 2014 / BoundaryCore),
    avoiding spike-inflated variance estimates.
    """
    X_arr = np.asarray(X, dtype=np.float64)
    n, d = X_arr.shape
    if center:
        X_arr = X_arr - X_arr.mean(axis=0, keepdims=True)
    s = np.linalg.svd(X_arr, compute_uv=False)
    eigs = (s * s) / max(n - 1, 1)
    m = len(eigs)
    if m < 2:
        return {
            "n_samples": n,
            "n_features": d,
            "gamma": float(d / max(n, 1)),
            "sigma_sq_bulk": 0.0,
            "lambda_plus": 0.0,
            "n_spikes": 0,
            "mp_excursion_ratio": 0.0,
            "spike_energy_frac": 0.0,
            "erank": 0.0,
            "redundancy_ratio": 0.0,
        }

    # Aspect ratio gamma <= 1 in the smaller-dimension Gram spectrum
    p_eff = min(n, d)
    n_eff = max(n, d)
    gamma = p_eff / max(n_eff, 1)

    # Robust bulk variance estimate from lower-half median of nonzero spectrum
    # (for MP(gamma), median ~ 1 - gamma/3 roughly; rescale so bulk matches MP)
    scale_corr = max(1.0 - 0.35 * gamma, 0.25)
    med_eig = float(np.median(eigs))
    # Rescale eigenvalues to match standard (1/n_eff) normalization when d > n
    if d > n:
        # Nonzero eigenvalues of (1/(n-1)) X X^T equal (d/(n-1)) * eigenvalues of (1/d) X^T X
        # Use dual MP edge: lambda_+ = sigma^2 * (sqrt(d/n) + 1)^2
        ratio_dn = d / max(n - 1, 1)
        sigma_sq = float(med_eig / max(ratio_dn * scale_corr, 1e-12))
        lambda_plus = sigma_sq * (1.0 + math.sqrt(ratio_dn)) ** 2
    else:
        sigma_sq = float(med_eig / scale_corr)
        lambda_plus = sigma_sq * (1.0 + math.sqrt(d / max(n - 1, 1))) ** 2

    spikes = eigs > lambda_plus
    n_spikes = int(np.sum(spikes))
    total_energy = float(np.sum(eigs)) + 1e-15
    spike_energy = float(np.sum(eigs[spikes]))
    excursion = float(eigs[0] / max(lambda_plus, 1e-15))

    er = roy_vetterli_erank(X_arr, center=False)
    # Redundancy among samples: 1 - erank / min(n, d)
    redundancy_ratio = float(1.0 - er["norm_rank"])

    return {
        "n_samples": int(n),
        "n_features": int(d),
        "gamma": float(d / max(n, 1)),
        "sigma_sq_bulk": float(sigma_sq),
        "lambda_plus": float(lambda_plus),
        "lambda_1": float(eigs[0]),
        "n_spikes": n_spikes,
        "mp_excursion_ratio": excursion,
        "spike_energy_frac": float(spike_energy / total_energy),
        "erank": er["erank"],
        "norm_rank": er["norm_rank"],
        "redundancy_ratio": redundancy_ratio,
    }


def range_nullspace_certificate(
    basis_components: np.ndarray,
    delta_vectors: np.ndarray,
    quarantine_pfr_threshold: float = 0.45,
) -> dict[str, Any]:
    """Decompose perturbation vectors into `range(V)` (EER) vs `ker(V)` (PFR).

    Parameters
    ----------
    basis_components : (k, G) array
        Basis spanning the measurable/control subspace (need not be orthonormal;
        orthonormalized internally via QR/SVD).
    delta_vectors : (m, G) or (G,) array
        Perturbation shift vectors to audit.
    """
    B = np.asarray(basis_components, dtype=np.float64)
    Q, _ = np.linalg.qr(B.T, mode="reduced")  # (G, r) orthonormal columns

    D = np.asarray(delta_vectors, dtype=np.float64)
    single = D.ndim == 1
    if single:
        D = D[None, :]

    proj_coeffs = D @ Q  # (m, r)
    D_meas = proj_coeffs @ Q.T
    D_null = D - D_meas

    e_meas = np.sum(D_meas * D_meas, axis=1)
    e_null = np.sum(D_null * D_null, axis=1)
    e_tot = e_meas + e_null

    valid = e_tot > 1e-15
    eer = np.where(valid, e_meas / np.where(valid, e_tot, 1.0), 0.0)
    pfr = np.where(valid, e_null / np.where(valid, e_tot, 1.0), 1.0)
    # Hideability score rho(v) = ||P_meas v|| / ||v|| = sqrt(EER)
    rho = np.sqrt(np.clip(eer, 0.0, 1.0))

    mean_eer = float(np.mean(eer))
    mean_pfr = float(np.mean(pfr))
    max_pfr = float(np.max(pfr))
    conservation_err = float(np.max(np.abs((eer + pfr) - 1.0)))

    if mean_pfr >= quarantine_pfr_threshold:
        verdict = "QUARANTINE_NULLSPACE"
    elif mean_pfr >= 0.20:
        verdict = "WARN_PARTIAL_NULLSPACE"
    else:
        verdict = "ALLOW"

    return {
        "basis_rank": int(Q.shape[1]),
        "n_vectors": int(D.shape[0]),
        "mean_eer": mean_eer,
        "mean_pfr": mean_pfr,
        "max_pfr": max_pfr,
        "mean_hideability_rho": float(np.mean(rho)),
        "conservation_max_err": conservation_err,
        "per_vector_eer": eer.tolist() if D.shape[0] <= 200 else [],
        "per_vector_pfr": pfr.tolist() if D.shape[0] <= 200 else [],
        "verdict": verdict,
    }


def subspace_principal_angles(A: np.ndarray, B: np.ndarray, k: int | None = None) -> dict[str, Any]:
    """Compute subspace alignment C_spec = mean(cos^2(theta_i)) between top-k subspaces."""
    Ua, sa, _ = np.linalg.svd(np.asarray(A, dtype=np.float64), full_matrices=False)
    Ub, sb, _ = np.linalg.svd(np.asarray(B, dtype=np.float64), full_matrices=False)
    ra = int(np.sum(sa > 1e-10))
    rb = int(np.sum(sb > 1e-10))
    r = min(ra, rb, k) if k is not None else min(ra, rb)
    if r == 0:
        return {"c_spec": 0.0, "max_cos": 0.0, "min_angle_deg": 90.0, "mean_angle_deg": 90.0}
    Qa = Ua[:, :r]
    Qb = Ub[:, :r]
    cos_vals = np.clip(np.linalg.svd(Qa.T @ Qb, compute_uv=False), 0.0, 1.0)
    angles_deg = np.degrees(np.arccos(cos_vals))
    return {
        "rank_compared": int(r),
        "c_spec": float(np.mean(cos_vals * cos_vals)),
        "max_cos": float(np.max(cos_vals)),
        "min_angle_deg": float(np.min(angles_deg)),
        "mean_angle_deg": float(np.mean(angles_deg)),
    }


def rms_spread_illusion_audit(Y_true: np.ndarray, Y_pred: np.ndarray) -> dict[str, Any]:
    """Detect BoundaryCore RMS Spread Illusion & spectral collapse in predicted perturbations."""
    Yt = np.asarray(Y_true, dtype=np.float64)
    Yp = np.asarray(Y_pred, dtype=np.float64)
    er_true = roy_vetterli_erank(Yt, center=True)
    er_pred = roy_vetterli_erank(Yp, center=True)

    rms_true = float(np.sqrt(np.mean((Yt - Yt.mean(axis=0)) ** 2)))
    rms_pred = float(np.sqrt(np.mean((Yp - Yp.mean(axis=0)) ** 2)))
    rms_ratio = rms_pred / max(rms_true, 1e-12)

    centroid_shift = float(np.linalg.norm(Yp.mean(axis=0) - Yt.mean(axis=0)))
    true_centroid_norm = float(np.linalg.norm(Yt.mean(axis=0))) + 1e-12
    erank_ratio = er_pred["erank"] / max(er_true["erank"], 1e-12)

    # Illusion occurs when global RMS looks reasonable (within 25%) yet eRank collapses >30%
    # OR centroid shift dominates while global dispersion looks matched.
    illusion_detected = bool(
        (abs(rms_ratio - 1.0) < 0.25 and erank_ratio < 0.70)
        or (erank_ratio < 0.50)
    )
    return {
        "erank_true": er_true["erank"],
        "erank_pred": er_pred["erank"],
        "erank_retention_ratio": float(erank_ratio),
        "rms_ratio": float(rms_ratio),
        "centroid_shift_rel": float(centroid_shift / true_centroid_norm),
        "rms_spread_illusion_detected": illusion_detected,
    }


def benjamini_hochberg_fdr(p_values: Sequence[float], alpha: float = 0.05) -> dict[str, Any]:
    """Exact Benjamini-Hochberg step-up FDR adjustment."""
    p = np.asarray(p_values, dtype=np.float64)
    m = len(p)
    if m == 0:
        return {"q_values": [], "n_rejected": 0, "alpha": alpha}
    order = np.argsort(p)
    ranked_p = p[order]
    q_ranked = ranked_p * m / np.arange(1, m + 1)
    q_ranked = np.minimum.accumulate(q_ranked[::-1])[::-1]
    q_ranked = np.clip(q_ranked, 0.0, 1.0)
    q = np.empty(m, dtype=np.float64)
    q[order] = q_ranked
    return {
        "q_values": q.tolist(),
        "n_rejected": int(np.sum(q <= alpha)),
        "alpha": float(alpha),
    }


def paired_wilcoxon_report(
    arm_new: Sequence[float],
    arm_base: Sequence[float],
    n_boot: int = 2000,
    seed: int = 42,
) -> dict[str, float]:
    """Paired Wilcoxon signed-rank + bootstrap 95% CI + matched rank-biserial (LP4FM protocol)."""
    a = np.asarray(arm_new, dtype=np.float64)
    b = np.asarray(arm_base, dtype=np.float64)
    diff = a - b
    n = len(diff)
    if n == 0:
        return {
            "n": 0,
            "mean_new": 0.0,
            "mean_base": 0.0,
            "mean_delta": 0.0,
            "median_delta": 0.0,
            "ci95_low": 0.0,
            "ci95_high": 0.0,
            "wilcoxon_p": 1.0,
            "rank_biserial": 0.0,
            "win_rate": 0.0,
        }
    nz = diff[np.abs(diff) > 1e-12]
    if len(nz) >= 2:
        res = stats.wilcoxon(nz, zero_method="wilcox", alternative="two-sided")
        pval = float(res.pvalue)
        ranks = stats.rankdata(np.abs(nz))
        r_pos = float(np.sum(ranks[nz > 0]))
        r_neg = float(np.sum(ranks[nz < 0]))
        rank_biserial = (r_pos - r_neg) / max(r_pos + r_neg, 1e-12)
    else:
        pval = 1.0
        rank_biserial = 0.0

    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(n_boot, n))
    boot_means = diff[idx].mean(axis=1)
    ci_lo, ci_hi = np.percentile(boot_means, [2.5, 97.5])
    return {
        "n": int(n),
        "mean_new": float(np.mean(a)),
        "mean_base": float(np.mean(b)),
        "mean_delta": float(np.mean(diff)),
        "median_delta": float(np.median(diff)),
        "ci95_low": float(ci_lo),
        "ci95_high": float(ci_hi),
        "wilcoxon_p": pval,
        "rank_biserial": float(rank_biserial),
        "win_rate": float(np.mean(diff > 0)),
    }
