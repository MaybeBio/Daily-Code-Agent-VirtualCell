"""Two-Sided Zero-Label B1 Spectral, Sheaf Coboundary & Silent-Apathy Abstention Radar."""

from __future__ import annotations

from typing import Any

import numpy as np
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score


class B1AbstentionRadar:
    """Two-sided unsupervised B1 defect radar (zero test labels!):
      Side 1 — Out-of-Manifold Hallucination Defect:
        1. Out-of-Manifold Spectral Defect D_O: ||(I - U_r U_r^T) Delta_CG||_2 / (||Delta_CG||_2 + eps)
        2. Normalized Sheaf Coboundary Disagreement: E_sheaf(S_hat) / (mean(||S_hat||_2^2) + eps)
        3. Subspace / Prior-Anchor Tension D_Q: angular + anchor + Mahalanobis tension in U_r
      Side 2 — Silent-Apathy / Response-Collapse Defect:
        Detects perturbations where frozen CellGemma collapses toward a flat/near-zero response
        relative to train-calibrated response energy (global L2 norm + top-20 tail norm) or
        relative to seen-single anchor energy — catching flat silent failures like BCL2L11_BAK1
        & TGFBR2_ETS2 alongside high-energy OOD failures like MAP2K3_MAP2K6.
    """

    def __init__(
        self,
        svd_basis: np.ndarray,
        train_latent_mean: np.ndarray,
        train_latent_cov_inv: np.ndarray,
        train_deltas_latent: np.ndarray,
        apathy_weight: float = 1.0,
    ) -> None:
        self.U_r = svd_basis.astype(np.float32)
        self.z_mu = train_latent_mean.astype(np.float32)
        self.z_cov_inv = train_latent_cov_inv.astype(np.float32)
        norms = np.linalg.norm(train_deltas_latent, axis=1, keepdims=True) + 1e-8
        self.train_unit = (train_deltas_latent / norms).astype(np.float32)
        self.apathy_weight = float(apathy_weight)
        self.train_med_cg_norm: float = 1.0
        self.train_med_top20_norm: float = 1.0
        self.stats_: dict[str, tuple[float, float]] = {}

    @staticmethod
    def _top20_norm(mat: np.ndarray) -> np.ndarray:
        k = min(20, mat.shape[1])
        part = np.partition(np.abs(mat), mat.shape[1] - k, axis=1)[:, -k:]
        return np.linalg.norm(part, axis=1)

    def compute_raw_components(
        self,
        delta_cg: np.ndarray,
        sheaf_energy: np.ndarray,
        stalk_energy: np.ndarray,
        anchor_delta: np.ndarray | None = None,
    ) -> dict[str, np.ndarray]:
        eps = 1e-6
        z_cg = delta_cg @ self.U_r
        proj = z_cg @ self.U_r.T
        orth = delta_cg - proj
        cg_norm = np.linalg.norm(delta_cg, axis=1) + eps
        top20_norm = self._top20_norm(delta_cg) + eps

        # Side 1: Out-of-Manifold Hallucination channels
        d_o = np.linalg.norm(orth, axis=1) / cg_norm
        norm_sheaf = sheaf_energy / (stalk_energy + eps)

        z_norm = np.linalg.norm(z_cg, axis=1, keepdims=True) + eps
        z_unit = z_cg / z_norm
        max_cos = np.max(z_unit @ self.train_unit.T, axis=1)
        angular_tension = 1.0 - np.clip(max_cos, -1.0, 1.0)

        diff = z_cg - self.z_mu[None, :]
        maha = np.sqrt(np.maximum(0.0, np.sum((diff @ self.z_cov_inv) * diff, axis=1)))

        if anchor_delta is not None:
            z_anc = anchor_delta @ self.U_r
            a_norm_z = np.linalg.norm(z_anc, axis=1) + eps
            cos_anc = np.sum(z_cg * z_anc, axis=1) / (z_norm[:, 0] * a_norm_z)
            anchor_tension = 1.0 - np.clip(cos_anc, -1.0, 1.0)
            anc_full_norm = np.linalg.norm(anchor_delta, axis=1) + eps
            apathy_vs_anchor = np.maximum(0.0, np.log((anc_full_norm + eps) / (cg_norm + eps)))
        else:
            anchor_tension = angular_tension
            apathy_vs_anchor = np.zeros_like(cg_norm)

        d_q = 0.5 * angular_tension + 0.3 * anchor_tension + 0.2 * (maha / (np.median(maha) + eps))

        # Side 2: Silent-Apathy / Flat-Response Collapse channel (strictly unsupervised!)
        # High positive value whenever CellGemma's response magnitude collapses far below train median
        # OR far below expected seen-anchor energy.
        apathy_global = -np.log((cg_norm + eps) / (self.train_med_cg_norm + eps))
        apathy_top20 = -np.log((top20_norm + eps) / (self.train_med_top20_norm + eps))
        apathy_raw = 0.45 * apathy_global + 0.35 * apathy_top20 + 0.20 * apathy_vs_anchor

        return {
            "d_o_spectral": d_o.astype(np.float32),
            "sheaf_coboundary": norm_sheaf.astype(np.float32),
            "d_q_tension": d_q.astype(np.float32),
            "apathy_collapse": apathy_raw.astype(np.float32),
            "cg_norm": cg_norm.astype(np.float32),
        }

    def fit_calibration(
        self,
        train_delta_cg: np.ndarray,
        train_sheaf_energy: np.ndarray,
        train_stalk_energy: np.ndarray,
        train_anchor_delta: np.ndarray | None = None,
    ) -> None:
        """Fit all scale medians and z-score normalization statistics strictly on train ONLY."""
        cg_norms = np.linalg.norm(train_delta_cg, axis=1) + 1e-6
        t20_norms = self._top20_norm(train_delta_cg) + 1e-6
        self.train_med_cg_norm = float(np.median(cg_norms))
        self.train_med_top20_norm = float(np.median(t20_norms))

        comps = self.compute_raw_components(train_delta_cg, train_sheaf_energy, train_stalk_energy, train_anchor_delta)
        self.stats_ = {}
        for k, v in comps.items():
            mu = float(np.mean(v))
            sd = float(max(np.std(v), 1e-6))
            self.stats_[k] = (mu, sd)

    def score(
        self,
        delta_cg: np.ndarray,
        sheaf_energy: np.ndarray,
        stalk_energy: np.ndarray,
        anchor_delta: np.ndarray | None = None,
    ) -> tuple[np.ndarray, dict[str, np.ndarray]]:
        comps = self.compute_raw_components(delta_cg, sheaf_energy, stalk_energy, anchor_delta)
        z = {}
        for k, v in comps.items():
            mu, sd = self.stats_.get(k, (float(np.mean(v)), float(max(np.std(v), 1e-6))))
            z[k] = (v - mu) / sd

        # Two-sided max-defect fusion: flags BOTH high-energy OOD hallucinations AND flat silent-apathy collapses!
        z_ood = 0.45 * z["d_o_spectral"] + 0.25 * z["sheaf_coboundary"] + 0.30 * z["d_q_tension"]
        z_apathy = self.apathy_weight * z["apathy_collapse"]
        defect = np.maximum(z_ood, z_apathy)
        comps["z_ood"] = z_ood.astype(np.float32)
        comps["z_apathy"] = z_apathy.astype(np.float32)
        return defect.astype(np.float32), comps


def evaluate_b1_abstention(
    pert_names: list[str],
    cg_pearsons: np.ndarray,
    defect_scores: np.ndarray,
    named_targets: list[str],
    fail_thresh: float = 0.35,
) -> dict[str, Any]:
    """Evaluate zero-label B1 abstention AUROC, Spearman rho, risk-coverage curve, and named silent failures."""
    n = len(pert_names)
    cg_pearsons = np.asarray(cg_pearsons, dtype=np.float64)
    defect_scores = np.asarray(defect_scores, dtype=np.float64)

    rho, pval = spearmanr(defect_scores, -cg_pearsons)
    y_fail_35 = (cg_pearsons < fail_thresh).astype(np.int32)
    auroc_35 = float(roc_auc_score(y_fail_35, defect_scores)) if 0 < y_fail_35.sum() < n else None

    q20 = float(np.quantile(cg_pearsons, 0.20))
    y_bot20 = (cg_pearsons <= q20).astype(np.int32)
    auroc_bot20 = float(roc_auc_score(y_bot20, defect_scores)) if 0 < y_bot20.sum() < n else None

    order_low_risk = np.argsort(defect_scores)
    mean_all = float(np.mean(cg_pearsons))
    rc_curve = []
    for abstain_pct in (0, 10, 20, 30):
        keep = max(1, int(round(n * (1.0 - abstain_pct / 100.0))))
        kept_idx = order_low_risk[:keep]
        rc_curve.append({
            "abstain_pct": abstain_pct,
            "coverage": round(float(keep / n), 3),
            "mean_cg_pearson": round(float(np.mean(cg_pearsons[kept_idx])), 4),
            "lift_vs_full": round(float(np.mean(cg_pearsons[kept_idx]) - mean_all), 4),
        })

    ranks = np.argsort(np.argsort(defect_scores))
    p2i = {p: i for i, p in enumerate(pert_names)}
    named_audit = []
    flagged_top20 = 0
    for name in named_targets:
        if name in p2i:
            i = p2i[name]
            pct_rank = round(float(100.0 * (ranks[i] + 1) / n), 1)
            in_top20 = bool(pct_rank >= 80.0)
            if in_top20:
                flagged_top20 += 1
            named_audit.append({
                "perturbation": name,
                "cg_pearson_all": round(float(cg_pearsons[i]), 4),
                "b1_defect": round(float(defect_scores[i]), 3),
                "b1_percentile": pct_rank,
                "flagged_top20pct": in_top20,
            })

    return {
        "n_test_doubles": n,
        "spearman_rho_vs_neg_pearson": round(float(rho), 4) if np.isfinite(rho) else 0.0,
        "spearman_pval": round(float(pval), 5) if np.isfinite(pval) else 1.0,
        "auroc_pearson_lt_035": round(auroc_35, 4) if auroc_35 is not None else None,
        "n_failures_lt_035": int(y_fail_35.sum()),
        "auroc_bottom20pct": round(auroc_bot20, 4) if auroc_bot20 is not None else None,
        "risk_coverage": rc_curve,
        "named_top5_flagged_in_top20pct": flagged_top20,
        "named_top5_audit": named_audit,
    }
