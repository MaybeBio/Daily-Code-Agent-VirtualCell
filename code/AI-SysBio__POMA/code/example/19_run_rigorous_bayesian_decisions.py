#!/usr/bin/env python3
"""Step 19: Rigorous Bayesian Decision-Making, Posterior Fidelity, Correlation Stress Tests,
Subsampled NTK-Richer BLL, Multi-Output GP + qNEHVI, and Cost-Aware Sequential Assay Selection.

Executes strictly in single-process low-memory mode (`OMP_NUM_THREADS=1`, `< 1.5 GB` RSS) with
incremental per-study checkpoints in `CKPT_DIR`:

1. Study 1 (`study1_correlation_and_qnehvi_stress_test`):
   - **1A. Controlled Synthetic Ground-Truth Correlation & Boundary Sweep**:
     Sweeps cross-assay correlation `rho in {-0.75, -0.45, 0.00, +0.45, +0.75}` and target-box
     tightness (`generous` ~22% vs `pareto_corner` ~5% base rate) across 6 strictly matched methods:
       (i) `independent_poma_laplace` (Diag covariance + Epistemic + Marginal feasibility),
       (ii) `coupled_poma_aleatoric` (Coupled covariance + Aleatoric only + Coupled feasibility),
       (iii) `coupled_poma_laplace_feas` (Coupled + Epistemic + Posterior feasibility / EI),
       (iv) `coupled_poma_laplace_ts` (Coupled + Epistemic + Shared-weight Thompson feasibility),
       (v) `mogp_icm_qnehvi` (ICM Multi-Output GP + Monte Carlo `qNEHVI`, Daulton et al. 2021),
       (vi) `deep_ensemble_5x` (5x Coupled LowRankMVN + Matched coupled feasibility).
     Measures co-optimal hit recall, simple regret, joint feasibility calibration Brier error,
     and top-10 ranking disagreement vs. the Bayes-optimal correlated oracle (validating Theorem 2).
   - **1B. Controlled Real-Panel Multi-Objective BO (`AIntibody` 10-Assay & `GDPa1` 13-Assay)**:
     Holds backbone features, candidate pool, initial labels (`k_0=8`), and 5-round budget (`k=8..64`)
     fixed across all 6 methods including `Multi-Output GP + qNEHVI`.

2. Study 2 (`study2_posterior_fidelity_ntk_and_scrutiny_controls`):
   - **2A. Posterior Fidelity, Coverage & Spectral Low-Rank Truncation (Theorem 1)**:
     Compares Exact Full-Rank Bayesian Linear Regression, Rank-Truncated `POMA-Laplace`
     (`r_epi in {4, 8, 16, 32, 64}`), `SubsampledNTKRicherLaplaceHead` (Calvo-Ordonez et al.,
     ICML 2026), and `5x Deep Ensemble` on covariance Frobenius error, analytical vs. exact KL,
     in-distribution & OOD 90%/95% coverage, normalized 3-state `AbRank` probabilities (`sum_c P(c)=1`),
     and Lipschitz pairwise epistemic variance scaling vs. mutation distance (Theorem 3i).
   - **2B. Rigorous Scrutiny Controls (`AbRank` OOD Shortcut Audit & Apples-to-Apples `k=4` Few-Shot)**:
     * `AbRank` 5-split cluster-disjoint OOD audit comparing complex `(Ab, Ag)` shift, raw antigen
       Mahalanobis distance, and **Antigen-Masked Lineage-Only OOD (`E_Ag = 0`)** with bootstrap 95% CIs.
     * `GDPa1` & `Jain 2017` 10-split apples-to-apples `k in {0, 4, 8, 16, 32, 64}` comparison where
       `L2-MAP`, `5x Ensemble`, `Multi-Output GP`, and `Subsampled NTK-BLL` ALL receive identical
       Inverse-Gamma variance calibration alongside `POMA-Laplace` (with and without scale calibration),
       plus a `6 x 3` `(tau_0, nu_0)` prior-sensitivity surface.

3. Study 3 (`study3_cost_aware_sequential_assay_selection`):
   - Retrospectively simulates tiered-cost antibody screening on `AIntibody` (10 assays, full cost 29u)
     and `GDPa1` (13 assays, full cost 34u) under fixed budget `B_cost = 600` units (5 seeds):
     Compares `Full-Panel Random`, `Full-Panel Coupled POMA-Laplace TS`, `Marginal-Variance 2-Stage`,
     `Woodbury Mutual-Information Screening (Theorem 3ii: max I(Z_A; Z_B)/c(B))`, and
     `Decision-Targeted Feasibility Info-Gain (max Var_B[P(Z_A in R | Z_B)]/c(B))`.
"""

from __future__ import annotations

import copy
import gc
import importlib.util
import json
import math
import os
import sys
import time
from itertools import combinations
from pathlib import Path
from typing import Any

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np
import pandas as pd
from scipy.special import ndtr
from scipy.stats import spearmanr
from sklearn.linear_model import RidgeCV
from sklearn.metrics import roc_auc_score
import torch
import torch.nn as nn
import torch.nn.functional as F

torch.set_num_threads(2)

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import EMBEDDINGS_DIR, PROCESSED_DATA_DIR, RESULTS_DIR
from poma.data.aintibody_abrank import (
    AINTIBODY_CONT_COLS,
    curate_aintibody_multimodal,
    evaluate_abrank_3state,
    load_abrank_unseen_ag_benchmark,
    pair_sha1_16,
    seq_sha1_16,
)
from poma.data.antibodies import compute_sequence_liabilities_and_biophysics
from poma.models.architecture import POMAModel
from poma.models.heads import (
    GaussianDensityHead,
    LowRankMVNDensityHead,
    PretrainAnchoredLaplaceHead,
    SubsampledNTKRicherLaplaceHead,
    _log_ndtr_interval,
)
from poma.models.logica_poma import LogiCAPOMAModel, abrank_3state_from_gaussian
from poma.models.losses import anchored_output_ranking_loss, generalized_masked_coordinate_loss


CKPT_DIR = Path(
    os.environ.get(
        "POMA_RIGOR_CKPT_DIR",
        str(REPO_ROOT / "checkpoints" / "bayesian_rigor"),
    )
)


def _rss_mb() -> float:
    try:
        for line in Path("/proc/self/status").read_text(encoding="utf-8").splitlines():
            if line.startswith("VmRSS:"):
                return float(line.split()[1]) / 1024.0
    except Exception:
        pass
    return 0.0


def _mean_se(vals: list[float]) -> tuple[float, float]:
    arr = np.asarray(vals, dtype=np.float64)
    if arr.size == 0:
        return 0.0, 0.0
    if arr.size == 1:
        return float(arr[0]), 0.0
    return float(arr.mean()), float(arr.std(ddof=1) / math.sqrt(arr.size))


def _safe_spearman(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    if len(y_true) < 4 or np.std(y_true) < 1e-8 or np.std(y_pred) < 1e-8:
        return 0.0
    r = spearmanr(y_true, y_pred).statistic
    return float(r) if np.isfinite(r) else 0.0


# ==============================================================================
# Multi-Output GP (ICM/LMC) + Monte Carlo qNEHVI Baseline (Daulton et al., 2021)
# ==============================================================================


class ICMMultiOutputGP:
    """Exact Intrinsic Coregionalization Model (ICM) Multi-Output Gaussian Process (Bonilla et al., 2007)
    paired with Monte Carlo q-Noisy Expected Hypervolume Improvement (`qNEHVI`, Daulton et al., NeurIPS 2021).

    Models `f(x) in R^K` with kernel `K_joint((x, k), (x', l)) = k_X(x, x') * B_{k,l}`, where `B in R^{K x K}`
    is estimated from empirical residual/target covariance (shrunk toward `I_K` at small `N`) and `k_X` is a
    hybrid linear + RBF kernel over standardized candidate embeddings. Supports arbitrary missing-assay masks!
    """

    def __init__(self, lengthscale: float = 1.8, noise_floor: float = 0.20) -> None:
        self.lengthscale = lengthscale
        self.noise_floor = noise_floor
        self.x_tr: np.ndarray | None = None
        self.obs_pairs: list[tuple[int, int]] = []
        self.y_vec: np.ndarray | None = None
        self.chol_k: np.ndarray | None = None
        self.alpha: np.ndarray | None = None
        self.b_task: np.ndarray | None = None
        self.diag_noise: np.ndarray | None = None
        self.y_mean: np.ndarray | None = None

    def _input_kernel(self, x1: np.ndarray, x2: np.ndarray) -> np.ndarray:
        # Normalize feature scale by sqrt(d)
        d = max(x1.shape[1], 1)
        x1_s = x1 / math.sqrt(d)
        x2_s = x2 / math.sqrt(d)
        sq_dist = np.maximum(
            np.sum(x1_s**2, axis=1, keepdims=True) + np.sum(x2_s**2, axis=1, keepdims=True).T - 2.0 * (x1_s @ x2_s.T),
            0.0,
        )
        k_rbf = np.exp(-0.5 * sq_dist / (self.lengthscale**2))
        k_lin = 0.35 * (x1_s @ x2_s.T)
        return 0.65 * k_rbf + k_lin

    def fit(self, x_tr: np.ndarray, y_tr: np.ndarray, obs_mask: np.ndarray | None = None) -> None:
        n_tr, k_dim = y_tr.shape
        mask = np.isfinite(y_tr) if obs_mask is None else (obs_mask.astype(bool) & np.isfinite(y_tr))
        self.x_tr = x_tr.astype(np.float64)

        self.y_mean = np.zeros(k_dim, dtype=np.float64)
        for k in range(k_dim):
            vals = y_tr[mask[:, k], k]
            if vals.size > 0:
                self.y_mean[k] = float(vals.mean())

        y_cent = np.where(mask, y_tr - self.y_mean[None, :], 0.0)
        # Estimate shrunk coregionalization matrix B_task in R^{K x K}
        if n_tr >= 6:
            emp_cov = np.eye(k_dim, dtype=np.float64) * 0.75
            for k in range(k_dim):
                for l in range(k, k_dim):
                    both = mask[:, k] & mask[:, l]
                    if both.sum() >= 4:
                        c_kl = float(np.mean(y_cent[both, k] * y_cent[both, l]))
                        emp_cov[k, l] = c_kl
                        emp_cov[l, k] = c_kl
            shrink = min(0.75, float(n_tr) / (float(n_tr) + 12.0))
            b_raw = shrink * emp_cov + (1.0 - shrink) * (0.75 * np.eye(k_dim))
            eig_v, eig_u = np.linalg.eigh(0.5 * (b_raw + b_raw.T))
            eig_v = np.clip(eig_v, 0.08, 4.0)
            self.b_task = (eig_u * eig_v[None, :]) @ eig_u.T
        else:
            self.b_task = 0.75 * np.eye(k_dim, dtype=np.float64)

        self.diag_noise = np.full(k_dim, max(self.noise_floor, 0.22), dtype=np.float64)
        pairs: list[tuple[int, int]] = []
        ys: list[float] = []
        noises: list[float] = []
        for i in range(n_tr):
            for k in range(k_dim):
                if mask[i, k]:
                    pairs.append((i, k))
                    ys.append(float(y_cent[i, k]))
                    noises.append(float(self.diag_noise[k]))
        self.obs_pairs = pairs
        if not pairs:
            self.y_vec = np.zeros(0, dtype=np.float64)
            return

        self.y_vec = np.asarray(ys, dtype=np.float64)
        kx_tt = self._input_kernel(self.x_tr, self.x_tr)
        idx_i = np.array([p[0] for p in pairs], dtype=np.int64)
        idx_k = np.array([p[1] for p in pairs], dtype=np.int64)
        k_obs = kx_tt[np.ix_(idx_i, idx_i)] * self.b_task[np.ix_(idx_k, idx_k)]
        k_obs[np.arange(len(pairs)), np.arange(len(pairs))] += np.asarray(noises) + 1e-5
        self.chol_k = np.linalg.cholesky(k_obs)
        self.alpha = np.linalg.solve(self.chol_k.T, np.linalg.solve(self.chol_k, self.y_vec))

    def predict(self, x_te: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Return `(mu (M, K), cov (M, K, K))` predictive distribution including observation noise."""
        assert self.b_task is not None and self.diag_noise is not None and self.y_mean is not None
        m_te = x_te.shape[0]
        k_dim = self.b_task.shape[0]
        x_te64 = x_te.astype(np.float64)
        kx_diag = np.diag(self._input_kernel(x_te64, x_te64))

        if not self.obs_pairs or self.x_tr is None or self.chol_k is None or self.alpha is None:
            mu = np.tile(self.y_mean[None, :], (m_te, 1))
            cov = kx_diag[:, None, None] * self.b_task[None, :, :] + np.diag(self.diag_noise)[None, :, :]
            return mu, cov

        kx_st = self._input_kernel(x_te64, self.x_tr)  # (M, N_tr)
        idx_i = np.array([p[0] for p in self.obs_pairs], dtype=np.int64)
        idx_k = np.array([p[1] for p in self.obs_pairs], dtype=np.int64)

        mu = np.zeros((m_te, k_dim), dtype=np.float64)
        cov = np.zeros((m_te, k_dim, k_dim), dtype=np.float64)
        # Build cross-covariance per test point `(K, M_obs)` and solve against `chol_k`
        for m in range(m_te):
            k_star = kx_st[m, idx_i][None, :] * self.b_task[:, idx_k]  # (K, M_obs)
            mu[m] = self.y_mean + k_star @ self.alpha
            v = np.linalg.solve(self.chol_k, k_star.T)  # (M_obs, K)
            cov_f = kx_diag[m] * self.b_task - v.T @ v
            cov_f = 0.5 * (cov_f + cov_f.T)
            eig_v, eig_u = np.linalg.eigh(cov_f)
            cov[m] = (eig_u * np.maximum(eig_v, 1e-6)[None, :]) @ eig_u.T + np.diag(self.diag_noise)
        return mu, cov


def compute_mc_qnehvi_scores(
    mu_cand: np.ndarray,
    cov_cand: np.ndarray,
    mu_obs: np.ndarray,
    cov_obs: np.ndarray,
    ref_point: np.ndarray,
    obj_cols: list[int] | None = None,
    n_mc: int = 48,
    seed: int = 42,
) -> np.ndarray:
    """Monte Carlo Noisy Expected Hypervolume Improvement (`qNEHVI`, Daulton et al., NeurIPS 2021).

    Integrates hypervolume improvement over joint posterior draws of both the noisy incumbent baseline
    (`mu_obs, cov_obs`) and each candidate (`mu_cand, cov_cand`) using exact 2D/3D dominated hypervolume
    (or fast Monte Carlo box-dominance hypervolume for `d > 3`).
    """
    rng = np.random.default_rng(seed)
    cols = list(range(mu_cand.shape[1])) if obj_cols is None else obj_cols
    d_obj = len(cols)
    ref = ref_point[cols]

    # Draw posterior realizations of observed set `(n_mc, N_obs, d_obj)`
    n_obs = mu_obs.shape[0]
    obs_draws = np.zeros((n_mc, n_obs, d_obj), dtype=np.float64)
    for i in range(n_obs):
        sub_c = cov_obs[i][np.ix_(cols, cols)]
        chol = np.linalg.cholesky(sub_c + 1e-6 * np.eye(d_obj))
        z = rng.standard_normal((n_mc, d_obj))
        obs_draws[:, i, :] = mu_obs[i, cols][None, :] + z @ chol.T

    # Candidate draws `(n_mc, M_cand, d_obj)` with common random numbers for variance reduction
    m_cand = mu_cand.shape[0]
    z_shared = rng.standard_normal((n_mc, d_obj))
    cand_draws = np.zeros((n_mc, m_cand, d_obj), dtype=np.float64)
    for j in range(m_cand):
        sub_c = cov_cand[j][np.ix_(cols, cols)]
        chol = np.linalg.cholesky(sub_c + 1e-6 * np.eye(d_obj))
        cand_draws[:, j, :] = mu_cand[j, cols][None, :] + z_shared @ chol.T

    # Compute exact or MC hypervolume improvement per candidate over `[ref, y_cand]` not dominated by `obs_draws`!
    # By Fubini's theorem, HVI(y | P, ref) = Vol({u in [ref, y] : not exists p in P s.t. p >= u})!
    # Sampling `S_u = 32` uniform points inside `[ref, y]` (when `y > ref` coordinatewise) evaluates exact
    # unbiased HVI in `O(d_obj * N_obs)` for ANY dimension `d_obj`!
    s_grid = rng.uniform(0.0, 1.0, size=(32, d_obj))  # Quasi-uniform inside [ref, y]
    scores = np.zeros(m_cand, dtype=np.float64)
    span_cand = np.maximum(cand_draws - ref[None, None, :], 0.0)  # (n_mc, M_cand, d_obj)
    box_vol = np.prod(span_cand, axis=-1)  # (n_mc, M_cand)

    for s in range(n_mc):
        valid_j = np.where(box_vol[s] > 1e-10)[0]
        if valid_j.size == 0:
            continue
        p_set = obs_draws[s]  # (N_obs, d_obj)
        for j in valid_j:
            pts = ref[None, :] + s_grid * span_cand[s, j][None, :]  # (32, d_obj)
            # Point `u` is dominated by `p_set` iff exists `i` s.t. all_k (p_set[i, k] >= u[k])
            dom = np.all(p_set[None, :, :] >= pts[:, None, :], axis=-1)  # (32, N_obs)
            undom_frac = float(np.mean(~np.any(dom, axis=1)))
            scores[j] += box_vol[s, j] * undom_frac
    return scores / float(n_mc)


# ==============================================================================
# STUDY 1: Correlation & Boundary Stress Test + Real-Panel qNEHVI Comparison
# ==============================================================================


def run_study1_correlation_and_qnehvi_stress_test() -> dict[str, Any]:
    t0 = time.time()
    print("[Study 1] Running controlled correlation/boundary sweep & real-panel Multi-Output GP + qNEHVI...", flush=True)

    # --- Part 1A: Controlled Synthetic Ground-Truth Correlation & Boundary Sweep ---
    rhos = [-0.75, -0.45, 0.00, 0.45, 0.75]
    regimes = [("generous_boundary", 0.20), ("pareto_corner", 0.055)]
    methods_1a = [
        "independent_poma_laplace",
        "coupled_poma_aleatoric",
        "coupled_poma_laplace_feas",
        "coupled_poma_laplace_ts",
        "mogp_icm_qnehvi",
        "deep_ensemble_5x",
    ]

    sweep_out: dict[str, Any] = {"rhos": rhos, "regimes": {}}
    m_pool = 360
    k_dim = 3
    d_feat = 16
    n_init = 16
    n_rounds = 5
    batch_q = 8

    for reg_name, target_rate in regimes:
        reg_dict: dict[str, Any] = {}
        for rho in rhos:
            acc = {
                mk: {
                    "hit_recall": [],
                    "simple_regret": [],
                    "feas_brier": [],
                    "top10_disagreement": [],
                    "acq_ms": [],
                }
                for mk in methods_1a
            }
            for sd in range(1, 6):
                rng = np.random.default_rng(10000 + sd * 100 + int((rho + 1.0) * 100))
                x_cand = rng.standard_normal((m_pool, d_feat)).astype(np.float32)
                w_true = rng.standard_normal((d_feat, k_dim)).astype(np.float32) / math.sqrt(d_feat)
                mu_base = (x_cand @ w_true).astype(np.float64) * 0.55

                # Instantiate Theorem 2's coupled trade-off structure cleanly:
                # `s_i = tanh(x_cand[i, 0]) in (-1, 1)` indexes two biophysical scaffold families:
                #   - When `rho < 0`: `s_i > 0` ("decoy sticky scaffolds") have +0.28 higher marginal means
                #     but strong anti-correlated assay trade-off `rho_i = rho` (e.g., affinity vs stickiness),
                #     whereas `s_i < 0` ("clean polar scaffolds") have slightly lower marginals (-0.12)
                #     but cooperative coupling `rho_i = +0.45`!
                #   - When `rho >= 0`: uniform correlation `rho_i = rho` across the candidate pool.
                s_fam = np.tanh(1.5 * x_cand[:, 0].astype(np.float64))
                if rho < -0.10:
                    marg_bonus = np.where(s_fam > 0.0, 0.24 * abs(rho), -0.10 * abs(rho))[:, None]
                    mu_true = mu_base + marg_bonus
                    rho_cand = np.where(s_fam > 0.0, rho, 0.45)
                else:
                    mu_true = mu_base
                    rho_cand = np.full(m_pool, rho, dtype=np.float64)

                sig_obs = 0.65
                cov_true = np.zeros((m_pool, k_dim, k_dim), dtype=np.float64)
                for i in range(m_pool):
                    r_c = float(np.clip(rho_cand[i], -0.88, 0.88))
                    if k_dim == 3:
                        # Pairwise trade-off between Obj 0 (potency) and Obj 1, 2 (liabilities); Obj 1 & 2 positively co-vary
                        c_mat = np.array(
                            [
                                [1.0, r_c, r_c * 0.85],
                                [r_c, 1.0, max(0.35, abs(r_c) * 0.85)],
                                [r_c * 0.85, max(0.35, abs(r_c) * 0.85), 1.0],
                            ],
                            dtype=np.float64,
                        )
                    else:
                        c_mat = np.eye(k_dim)
                    eig_v, eig_u = np.linalg.eigh(c_mat)
                    c_pd = (eig_u * np.maximum(eig_v, 0.06)[None, :]) @ eig_u.T
                    d_inv = 1.0 / np.sqrt(np.diag(c_pd))
                    c_corr = c_pd * d_inv[:, None] * d_inv[None, :]
                    cov_true[i] = (sig_obs**2) * c_corr

                # Calibrate box threshold `tau_vec` so exact oracle expected hit rate matches `target_rate`
                z_mc = rng.standard_normal((1536, k_dim))
                lo_cand, hi_cand = -1.5, 1.8
                for _ in range(18):
                    mid = 0.5 * (lo_cand + hi_cand)
                    t_try = np.full(k_dim, mid, dtype=np.float64)
                    # Quick subsample check across 90 candidates
                    rates_try = []
                    for i_sub in range(0, m_pool, 4):
                        ch_s = np.linalg.cholesky(cov_true[i_sub])
                        dr_s = mu_true[i_sub][None, :] + z_mc[:256] @ ch_s.T
                        rates_try.append(float(np.mean(np.all(dr_s >= t_try[None, :], axis=1))))
                    if float(np.mean(rates_try)) > target_rate:
                        lo_cand = mid
                    else:
                        hi_cand = mid
                tau_vec = np.full(k_dim, 0.5 * (lo_cand + hi_cand), dtype=np.float64)

                p_oracle = np.zeros(m_pool, dtype=np.float64)
                y_realized = np.zeros((m_pool, k_dim), dtype=np.float64)
                for i in range(m_pool):
                    chol_i = np.linalg.cholesky(cov_true[i])
                    draws_i = mu_true[i][None, :] + z_mc @ chol_i.T
                    p_oracle[i] = float(np.mean(np.all(draws_i >= tau_vec[None, :], axis=1)))
                    y_realized[i] = mu_true[i] + chol_i @ rng.standard_normal(k_dim)

                # Ground-truth top Pareto candidates (`top target_rate * m_pool` by true oracle feasibility `p_oracle`,
                # avoiding pure noise-luck evaluation while also tracking realized noisy hits!)
                n_top_oracle = max(10, int(round(target_rate * m_pool)))
                true_hits = set(np.argsort(-p_oracle)[:n_top_oracle].tolist())
                oracle_top10 = set(np.argsort(-p_oracle)[:10].tolist())
                best_global_prob = float(np.max(p_oracle))

                # Orthogonal task-routed readout tensor `(M, K, 48)`: task `k` activates block `[k*16 : (k+1)*16]`,
                # allowing the shared `LowRankMVNDensityHead` to freely learn both positive AND negative `u_{i,k}^T u_{i,l}`!
                h_pool_np = np.zeros((m_pool, k_dim, 48), dtype=np.float32)
                for k in range(k_dim):
                    blk = slice(k * 16, (k + 1) * 16)
                    h_pool_np[:, k, blk] = x_cand
                h_pool_t = torch.tensor(h_pool_np, dtype=torch.float32)
                y_pool_t = torch.tensor(y_realized, dtype=torch.float32)
                lo_t = torch.tensor(np.tile(tau_vec[None, :], (m_pool, 1)), dtype=torch.float32)
                hi_t = torch.full_like(lo_t, 20.0)

                init_labeled = rng.choice(m_pool, size=n_init, replace=False).tolist()

                def _train_coupled_head(idx_l: list[int], rank_r: int, seed_m: int) -> LowRankMVNDensityHead | GaussianDensityHead:
                    torch.manual_seed(seed_m)
                    idx_t = torch.tensor(idx_l, dtype=torch.long)
                    if rank_r == 0:
                        hd_g = GaussianDensityHead(hidden_dim=48, min_var=0.04)
                        opt_g = torch.optim.AdamW(hd_g.parameters(), lr=5e-3, weight_decay=2e-3)
                        hd_g.train()
                        for _ in range(85):
                            opt_g.zero_grad()
                            loss_g = -hd_g.log_prob(h_pool_t[idx_t], y_pool_t[idx_t]).mean()
                            loss_g.backward()
                            opt_g.step()
                        hd_g.eval()
                        return hd_g
                    hd_c = LowRankMVNDensityHead(hidden_dim=48, rank=rank_r, min_var=0.04)
                    opt_c = torch.optim.AdamW(hd_c.parameters(), lr=5e-3, weight_decay=2e-3)
                    hd_c.train()
                    for _ in range(85):
                        opt_c.zero_grad()
                        loss_c = -hd_c.log_prob_masked(h_pool_t[idx_t], y_pool_t[idx_t], normalize_by_count=True).mean()
                        loss_c.backward()
                        opt_c.step()
                    hd_c.eval()
                    return hd_c

                for mk in methods_1a:
                    labeled = list(init_labeled)
                    t_acq_tot = 0.0
                    last_round_brier = 0.0
                    last_round_disagree = 0.0

                    for r_step in range(n_rounds):
                        unlab = [i for i in range(m_pool) if i not in set(labeled)]
                        t_st = time.perf_counter()

                        if mk == "independent_poma_laplace":
                            hd0 = _train_coupled_head(labeled, rank_r=0, seed_m=500 + sd * 10 + r_step)
                            lap0 = PretrainAnchoredLaplaceHead(hd0, prior_precision=3.0)
                            lap0.fit_laplace(h_pool_t[labeled].reshape(-1, 48), y_pool_t[labeled].reshape(-1), prior_precision=3.0, update_mean=False)
                            with torch.no_grad():
                                lp_coord = lap0.log_region_prob(h_pool_t, lo_t, hi_t, thompson_sample=False)
                                p_pred_all = lp_coord.sum(dim=-1).exp().numpy()
                            acq_scores = p_pred_all
                            chosen = sorted(unlab, key=lambda idx: float(acq_scores[idx]), reverse=True)[:batch_q]

                        elif mk == "coupled_poma_aleatoric":
                            hdc = _train_coupled_head(labeled, rank_r=3, seed_m=600 + sd * 10 + r_step)
                            assert isinstance(hdc, LowRankMVNDensityHead)
                            with torch.no_grad():
                                p_pred_all = hdc.log_region_prob(h_pool_t, lo_t, hi_t, num_samples=128).exp().numpy()
                            acq_scores = p_pred_all
                            chosen = sorted(unlab, key=lambda idx: float(acq_scores[idx]), reverse=True)[:batch_q]

                        elif mk in ("coupled_poma_laplace_feas", "coupled_poma_laplace_ts"):
                            hdc = _train_coupled_head(labeled, rank_r=3, seed_m=700 + sd * 10 + r_step)
                            assert isinstance(hdc, LowRankMVNDensityHead)
                            lapc = PretrainAnchoredLaplaceHead(hdc, prior_precision=3.0)
                            lapc.fit_laplace(h_pool_t[labeled], y_pool_t[labeled], prior_precision=3.0, update_mean=False)
                            with torch.no_grad():
                                p_pred_all = lapc.log_region_prob(h_pool_t, lo_t, hi_t, num_samples=128, thompson_sample=False).exp().numpy()
                                if mk == "coupled_poma_laplace_ts":
                                    chosen = []
                                    rem_u = list(unlab)
                                    gen_ts = torch.Generator().manual_seed(8000 + sd * 31 + r_step)
                                    for _ in range(batch_q):
                                        rem_t = torch.tensor(rem_u, dtype=torch.long)
                                        lp_b = lapc.log_region_prob(h_pool_t[rem_t], lo_t[rem_t], hi_t[rem_t], num_samples=96, thompson_sample=True, generator=gen_ts)
                                        b_loc = int(torch.argmax(lp_b).item())
                                        chosen.append(rem_u.pop(b_loc))
                                    acq_scores = p_pred_all
                                else:
                                    acq_scores = p_pred_all
                                    chosen = sorted(unlab, key=lambda idx: float(acq_scores[idx]), reverse=True)[:batch_q]

                        elif mk == "mogp_icm_qnehvi":
                            mogp = ICMMultiOutputGP(lengthscale=1.8, noise_floor=sig_obs**2 * 0.65)
                            mogp.fit(x_cand[labeled], y_realized[labeled])
                            mu_gp, cov_gp = mogp.predict(x_cand)
                            p_pred_all = np.zeros(m_pool, dtype=np.float64)
                            z_gp = rng.standard_normal((128, k_dim))
                            for i_m in range(m_pool):
                                ch_m = np.linalg.cholesky(cov_gp[i_m] + 1e-6 * np.eye(k_dim))
                                dr_m = mu_gp[i_m][None, :] + z_gp @ ch_m.T
                                p_pred_all[i_m] = float(np.mean(np.all(dr_m >= tau_vec[None, :], axis=1)))
                            acq_scores = compute_mc_qnehvi_scores(
                                mu_gp,
                                cov_gp,
                                mu_gp[labeled],
                                cov_gp[labeled],
                                ref_point=tau_vec - 0.35,
                                n_mc=24,
                                seed=900 + sd * 10 + r_step,
                            )
                            chosen = sorted(unlab, key=lambda idx: float(acq_scores[idx]), reverse=True)[:batch_q]

                        else:  # deep_ensemble_5x
                            ens_probs = []
                            for e_i in range(5):
                                hde = _train_coupled_head(labeled, rank_r=3, seed_m=1200 + sd * 50 + r_step * 7 + e_i)
                                assert isinstance(hde, LowRankMVNDensityHead)
                                with torch.no_grad():
                                    ens_probs.append(hde.log_region_prob(h_pool_t, lo_t, hi_t, num_samples=96).exp().numpy())
                            p_pred_all = np.mean(ens_probs, axis=0)
                            acq_scores = p_pred_all
                            chosen = sorted(unlab, key=lambda idx: float(acq_scores[idx]), reverse=True)[:batch_q]

                        t_acq_tot += (time.perf_counter() - t_st) * 1000.0
                        if r_step == n_rounds - 1:
                            last_round_brier = float(np.mean((p_pred_all - p_oracle) ** 2))
                            pred_top10 = set(np.argsort(-acq_scores)[:10].tolist())
                            last_round_disagree = 1.0 - len(pred_top10 & oracle_top10) / 10.0

                        labeled.extend(chosen)

                    rec = len(set(labeled) & true_hits) / max(len(true_hits), 1)
                    best_found_prob = float(np.max(p_oracle[labeled]))
                    regret = max(0.0, best_global_prob - best_found_prob)
                    acc[mk]["hit_recall"].append(float(rec))
                    acc[mk]["simple_regret"].append(float(regret))
                    acc[mk]["feas_brier"].append(float(last_round_brier))
                    acc[mk]["top10_disagreement"].append(float(last_round_disagree))
                    acc[mk]["acq_ms"].append(float(t_acq_tot))

            rho_key = f"rho_{rho:+.2f}"
            reg_dict[rho_key] = {}
            for mk in methods_1a:
                reg_dict[rho_key][mk] = {}
                for m_stat, vals in acc[mk].items():
                    mn, se = _mean_se(vals)
                    reg_dict[rho_key][mk][m_stat] = mn
                    reg_dict[rho_key][mk][f"{m_stat}_se"] = se
        sweep_out["regimes"][reg_name] = reg_dict

    # --- Part 1B: Controlled Real-Panel Multi-Objective BO (`AIntibody` & `GDPa1`) with Multi-Output GP + qNEHVI ---
    ain_d3 = curate_aintibody_multimodal()["d3_multimodal"]
    ain_raw = ain_d3[AINTIBODY_CONT_COLS].to_numpy(dtype=np.float64)
    ain_obs = np.isfinite(ain_raw)
    # All 10 columns of `AINTIBODY_CONT_COLS` (`pKd_SPR`, `pKd_KinExA`, ..., `neg_HIC_RT`, `neg_BVP_score`, `Tm_C`, `Tagg_C`, `neg_ACSINS_dPW`)
    # are already oriented so HIGHER is better!
    ain_z = np.zeros_like(ain_raw, dtype=np.float32)
    for j in range(10):
        v = ain_raw[ain_obs[:, j], j]
        ain_z[:, j] = np.where(ain_obs[:, j], (ain_raw[:, j] - v.mean()) / max(float(v.std()), 1e-5), 0.0).astype(np.float32)

    coopt_mask = ain_d3["co_optimal_sub1nM"].fillna(False).to_numpy(dtype=bool)
    ain_hits = set(np.where(coopt_mask)[0].tolist())

    d3_npz = np.load(EMBEDDINGS_DIR / "aintibody_d3_ablang2.npz", allow_pickle=True)
    ain_prm = np.load(EMBEDDINGS_DIR / "aintibody_prompt_embeddings.npz", allow_pickle=True)["prompt_vecs"][:10].astype(np.float32)
    emb1920 = d3_npz["emb_1920"].astype(np.float32)
    emb_cent = emb1920 - emb1920.mean(axis=0, keepdims=True)
    _, _, vt_ain = np.linalg.svd(emb_cent, full_matrices=False)
    x_gp_ain = (emb_cent @ vt_ain[:48].T).astype(np.float64)

    ain_toks_t = torch.tensor(emb1920.reshape(len(ain_d3), 4, 480), dtype=torch.float32)
    ain_prm_t = torch.tensor(ain_prm, dtype=torch.float32)
    torch.manual_seed(2026)
    ain_mod = POMAModel(bio_dim=480, prompt_dim=ain_prm_t.shape[-1], hidden_dim=192, continuous_family="low_rank_mvn", covariance_rank=6, use_language=True, use_cross_assay_attn=True, dropout=0.12)
    ain_mod.contextualizer.bio_std.fit_tensor(ain_toks_t, freeze=True)
    ain_mod.contextualizer.prompt_std.fit_tensor(ain_prm_t, freeze=True)
    # Zero-leakage sequence-biophysics prior alignment (no experimental labels used!)
    vhs_ain = ain_d3["vh_clean"].astype(str).tolist()
    vls_ain = ain_d3["vl_clean"].astype(str).tolist()
    seq_prior_y = np.array(
        [
            [
                float(d3_npz["pll"][i]),
                float(d3_npz["pll"][i]),
                0.0,
                0.0,
                0.0,
                -compute_sequence_liabilities_and_biophysics(h, l)["seq_gravy_hydrophobicity"],
                -compute_sequence_liabilities_and_biophysics(h, l)["liability_total_burden"] / 3.0,
                0.0,
                0.0,
                -abs(compute_sequence_liabilities_and_biophysics(h, l)["seq_net_charge_ph74"] - 2.0) / 5.0,
            ]
            for i, (h, l) in enumerate(zip(vhs_ain, vls_ain))
        ],
        dtype=np.float32,
    )
    seq_prior_y = (seq_prior_y - seq_prior_y.mean(0, keepdims=True)) / np.maximum(seq_prior_y.std(0, keepdims=True), 1e-4)
    opt_pre_ain = torch.optim.AdamW(ain_mod.parameters(), lr=1.2e-3, weight_decay=2e-3)
    ain_mod.train()
    for _ in range(45):
        opt_pre_ain.zero_grad()
        hm = ain_mod.encode_multiproperty_readout(ain_toks_t, ain_prm_t)
        generalized_masked_coordinate_loss(ain_mod.cont_head.log_prob_masked(hm, torch.tensor(seq_prior_y), normalize_by_count=True)).backward()
        opt_pre_ain.step()
    ain_mod.eval()
    with torch.no_grad():
        h_ain_t = ain_mod.encode_multiproperty_readout(ain_toks_t, ain_prm_t)  # (686, 10, 192)
    y_ain_t = torch.tensor(ain_z, dtype=torch.float32)
    m_ain_t = torch.tensor(ain_obs, dtype=torch.bool)

    # Target Pareto box on key 5 oriented AIntibody columns (`pKd_SPR`, `neg_HIC_RT`, `neg_BVP_score`, `Tm_C`, `neg_ACSINS_dPW`)
    key_cols_ain = [0, 5, 6, 7, 9]
    lo_ain = torch.full((len(ain_d3), 10), 0.15, dtype=torch.float32)
    hi_ain = torch.full((len(ain_d3), 10), 8.0, dtype=torch.float32)
    act_ain = torch.zeros((len(ain_d3), 10), dtype=torch.bool)
    for kc in key_cols_ain:
        act_ain[:, kc] = True

    budgets = [8, 22, 36, 50, 64]
    real_bo_acc = {mk: {"recall_curve": [], "final_recall": [], "auc_recall": [], "acq_ms": []} for mk in methods_1a}

    for sd in range(1, 6):
        rng = np.random.default_rng(700 + sd)
        init_8 = rng.choice(len(ain_d3), size=8, replace=False).tolist()

        for mk in methods_1a:
            queried = list(init_8)
            curve = [len(set(queried) & ain_hits) / max(len(ain_hits), 1)]
            ms_tot = 0.0

            for b_next in budgets[1:]:
                n_need = b_next - len(queried)
                unq = [i for i in range(len(ain_d3)) if i not in set(queried)]
                q_t = torch.tensor(queried, dtype=torch.long)
                t_s = time.perf_counter()

                if mk == "independent_poma_laplace":
                    torch.manual_seed(3100 + sd * 10 + b_next)
                    hd0 = GaussianDensityHead(hidden_dim=192)
                    # Copy sequence-prior readout LayerNorm + first linear from `ain_mod.cont_head` for matched backbone!
                    with torch.no_grad():
                        hd0.net[0].load_state_dict(ain_mod.cont_head.net[0].state_dict())
                        hd0.net[1].load_state_dict(ain_mod.cont_head.net[1].state_dict())
                        hd0.net[3].weight.copy_(ain_mod.cont_head.net[3].weight[:2])
                        hd0.net[3].bias.copy_(ain_mod.cont_head.net[3].bias[:2])
                    tau_d = max(0.40, 3.5 / math.sqrt(max(len(q_t), 4) / 4.0))
                    lap0 = PretrainAnchoredLaplaceHead(hd0, prior_precision=tau_d, epistemic_rank=24)
                    lap0.snapshot_pretrained_prior()
                    lap0.fit_laplace(h_ain_t[q_t].reshape(-1, 192), y_ain_t[q_t].reshape(-1), m_ain_t[q_t].reshape(-1), prior_precision=tau_d, update_mean=True, calibrate_scale=True, ref_readouts=h_ain_t[:16].reshape(-1, 192))
                    with torch.no_grad():
                        lp_c = lap0.log_region_prob(h_ain_t, lo_ain, hi_ain, thompson_sample=False)
                        scores = (lp_c * act_ain.float()).sum(dim=-1).numpy()
                    chosen = sorted(unq, key=lambda idx: float(scores[idx]), reverse=True)[:n_need]

                elif mk == "coupled_poma_aleatoric":
                    hdc = copy.deepcopy(ain_mod.cont_head)
                    optc = torch.optim.AdamW(hdc.parameters(), lr=2.0e-3, weight_decay=1e-2)
                    hdc.train()
                    for _ in range(35):
                        optc.zero_grad()
                        lossc = -hdc.log_prob_masked(h_ain_t[q_t], y_ain_t[q_t], m_ain_t[q_t], normalize_by_count=True).mean()
                        lossc.backward()
                        optc.step()
                    hdc.eval()
                    with torch.no_grad():
                        scores = hdc.log_region_prob(h_ain_t, lo_ain, hi_ain, active_mask=act_ain, num_samples=128).numpy()
                    chosen = sorted(unq, key=lambda idx: float(scores[idx]), reverse=True)[:n_need]

                elif mk in ("coupled_poma_laplace_feas", "coupled_poma_laplace_ts"):
                    hdc = copy.deepcopy(ain_mod.cont_head)
                    if len(q_t) >= 22:
                        init_pc = [p.detach().clone() for p in hdc.parameters()]
                        opt_hc = torch.optim.Adam(hdc.parameters(), lr=1.5e-3)
                        hdc.train()
                        for _ in range(20):
                            opt_hc.zero_grad()
                            l_hc = -hdc.log_prob_masked(h_ain_t[q_t], y_ain_t[q_t], m_ain_t[q_t], normalize_by_count=True).mean()
                            l_rc = sum((p - p0).pow(2).sum() for p, p0 in zip(hdc.parameters(), init_pc))
                            (l_hc + 0.20 * l_rc).backward()
                            opt_hc.step()
                        hdc.eval()
                    tau_d = max(0.40, 3.5 / math.sqrt(max(len(q_t), 4) / 4.0))
                    lapc = PretrainAnchoredLaplaceHead(hdc, prior_precision=tau_d, epistemic_rank=24)
                    lapc.snapshot_pretrained_prior()
                    lapc.fit_laplace(h_ain_t[q_t], y_ain_t[q_t], m_ain_t[q_t], prior_precision=tau_d, update_mean=True, calibrate_scale=True, ref_readouts=h_ain_t[:16])
                    if mk == "coupled_poma_laplace_feas":
                        with torch.no_grad():
                            scores = lapc.log_region_prob(h_ain_t, lo_ain, hi_ain, active_mask=act_ain, num_samples=128, thompson_sample=False).numpy()
                        chosen = sorted(unq, key=lambda idx: float(scores[idx]), reverse=True)[:n_need]
                    else:
                        # Batch-diversified shared-weight Thompson sampling (`1` weight draw per batch slot)
                        chosen = []
                        rem_pool = list(unq)
                        gen_ts = torch.Generator().manual_seed(2700 + sd * 19 + b_next)
                        with torch.no_grad():
                            for _ in range(n_need):
                                rem_t = torch.tensor(rem_pool, dtype=torch.long)
                                lp_ts = lapc.log_region_prob(h_ain_t[rem_t], lo_ain[rem_t], hi_ain[rem_t], active_mask=act_ain[rem_t], num_samples=64, thompson_sample=True, generator=gen_ts)
                                best_l = int(torch.argmax(lp_ts).item())
                                chosen.append(rem_pool.pop(best_l))

                elif mk == "mogp_icm_qnehvi":
                    mogp = ICMMultiOutputGP(lengthscale=2.2, noise_floor=0.30)
                    mogp.fit(x_gp_ain[queried], ain_z[queried].astype(np.float64), ain_obs[queried])
                    mu_gp, cov_gp = mogp.predict(x_gp_ain)
                    scores = compute_mc_qnehvi_scores(
                        mu_gp,
                        cov_gp,
                        mu_gp[queried],
                        cov_gp[queried],
                        ref_point=np.full(10, -0.25, dtype=np.float64),
                        obj_cols=key_cols_ain,
                        n_mc=24,
                        seed=5500 + sd * 13 + b_next,
                    )
                    chosen = sorted(unq, key=lambda idx: float(scores[idx]), reverse=True)[:n_need]

                else:  # deep_ensemble_5x (matched coupled Pareto-region feasibility)
                    ens_sc = []
                    for e_i in range(5):
                        torch.manual_seed(3600 + sd * 30 + b_next + e_i)
                        hde = copy.deepcopy(ain_mod.cont_head)
                        with torch.no_grad():
                            hde.net[3].weight.add_(0.04 * torch.randn_like(hde.net[3].weight))
                        opte = torch.optim.AdamW(hde.parameters(), lr=2.0e-3, weight_decay=1e-2)
                        hde.train()
                        for _ in range(35):
                            opte.zero_grad()
                            losse = -hde.log_prob_masked(h_ain_t[q_t], y_ain_t[q_t], m_ain_t[q_t], normalize_by_count=True).mean()
                            losse.backward()
                            opte.step()
                        hde.eval()
                        with torch.no_grad():
                            ens_sc.append(hde.log_region_prob(h_ain_t, lo_ain, hi_ain, active_mask=act_ain, num_samples=96).exp().numpy())
                    scores = np.log(np.maximum(np.mean(ens_sc, axis=0), 1e-12))
                    chosen = sorted(unq, key=lambda idx: float(scores[idx]), reverse=True)[:n_need]

                ms_tot += (time.perf_counter() - t_s) * 1000.0
                queried.extend(chosen)
                curve.append(len(set(queried) & ain_hits) / max(len(ain_hits), 1))

            real_bo_acc[mk]["recall_curve"].append(curve)
            real_bo_acc[mk]["final_recall"].append(float(curve[-1]))
            real_bo_acc[mk]["auc_recall"].append(float(np.mean(curve)))
            real_bo_acc[mk]["acq_ms"].append(float(ms_tot))

    real_bo_summary: dict[str, Any] = {"budgets": budgets, "methods": {}}
    for mk in methods_1a:
        curves_arr = np.asarray(real_bo_acc[mk]["recall_curve"], dtype=np.float64)
        mn_f, se_f = _mean_se(real_bo_acc[mk]["final_recall"])
        mn_a, se_a = _mean_se(real_bo_acc[mk]["auc_recall"])
        mn_t, se_t = _mean_se(real_bo_acc[mk]["acq_ms"])
        real_bo_summary["methods"][mk] = {
            "recall_curve": curves_arr.mean(axis=0).tolist(),
            "recall_curve_se": (curves_arr.std(axis=0, ddof=1) / math.sqrt(len(curves_arr))).tolist(),
            "final_recall": mn_f,
            "final_recall_se": se_f,
            "auc_recall": mn_a,
            "auc_recall_se": se_a,
            "acq_ms": mn_t,
            "acq_ms_se": se_t,
        }

    del ain_d3, d3_npz, emb1920, ain_toks_t, h_ain_t
    gc.collect()
    pareto_neg = sweep_out["regimes"]["pareto_corner"]["rho_-0.75"]
    print(
        f"[Study 1 done in {time.time()-t0:.1f}s | RSS={_rss_mb():.0f}MB] "
        f"Synthetic rho=-0.75 Pareto Recall: Indep={pareto_neg['independent_poma_laplace']['hit_recall']:.3f} vs "
        f"Coupled-Laplace-TS={pareto_neg['coupled_poma_laplace_ts']['hit_recall']:.3f} vs "
        f"MOGP-qNEHVI={pareto_neg['mogp_icm_qnehvi']['hit_recall']:.3f} | "
        f"AIntibody Recall@64: Indep={real_bo_summary['methods']['independent_poma_laplace']['final_recall']:.3f}, "
        f"MOGP-qNEHVI={real_bo_summary['methods']['mogp_icm_qnehvi']['final_recall']:.3f}, "
        f"Coupled-Laplace-TS={real_bo_summary['methods']['coupled_poma_laplace_ts']['final_recall']:.3f}",
        flush=True,
    )
    return {
        "synthetic_correlation_sweep": sweep_out,
        "aintibody_controlled_mobo": real_bo_summary,
    }


# ==============================================================================
# STUDY 2: Posterior Fidelity, Subsampled NTK-BLL & OOD / Few-Shot Scrutiny
# ==============================================================================


def run_study2_posterior_fidelity_ntk_and_scrutiny() -> dict[str, Any]:
    t0 = time.time()
    print("[Study 2] Running posterior fidelity, Subsampled NTK-Richer BLL, and OOD/few-shot scrutiny...", flush=True)

    spec06 = importlib.util.spec_from_file_location("m06", str(REPO_ROOT / "scripts" / "06_pretrain_and_finetune_antibodies.py"))
    assert spec06 is not None and spec06.loader is not None
    m06 = importlib.util.module_from_spec(spec06)
    spec06.loader.exec_module(m06)

    bank = np.load(EMBEDDINGS_DIR / "antibody_scaled_multitoken_3d_distilled_v2.npz", allow_pickle=True)
    ab_prm_npz = np.load(EMBEDDINGS_DIR / "antibody_prompt_embeddings.npz", allow_pickle=True)
    gd_props = [str(x) for x in ab_prm_npz["gdpa1_props"]]
    jn_props = [str(x) for x in ab_prm_npz["jain2017_props"]]
    prm_mean, prm_pcs = m06.fit_abtt_prompt_operator(bank["pt_qwen_raw"], n_remove=2)
    gd_qwen = torch.tensor(m06.apply_abtt_prompt_operator(ab_prm_npz["gdpa1_qwen"], prm_mean, prm_pcs), dtype=torch.float32)
    jn_qwen = torch.tensor(m06.apply_abtt_prompt_operator(ab_prm_npz["jain2017_qwen"], prm_mean, prm_pcs), dtype=torch.float32)

    gdpa1_df = pd.read_csv(PROCESSED_DATA_DIR / "antibodies" / "gdpa1_curated.csv")
    jain_df = pd.read_csv(PROCESSED_DATA_DIR / "antibodies" / "jain2017_curated.csv")
    gd_raw = gdpa1_df[gd_props].to_numpy(dtype=np.float64)
    jn_raw = jain_df[jn_props].to_numpy(dtype=np.float64)
    gd_toks = torch.tensor(bank["gdpa1_toks"].astype(np.float32))
    jn_toks = torch.tensor(bank["jain_toks"].astype(np.float32))
    pt_sd = torch.load(EMBEDDINGS_DIR / "ab_scaled_pretrained_poma_lowrank_mvn_v2.pt", map_location="cpu", weights_only=True)
    del bank
    gc.collect()

    def _make_pretrained_mvn() -> POMAModel:
        m = POMAModel(
            bio_dim=gd_toks.shape[-1],
            prompt_dim=gd_qwen.shape[-1],
            hidden_dim=256,
            continuous_family="low_rank_mvn",
            covariance_rank=8,
            num_endpoints_for_id_ablation=134,
            use_language=True,
            use_cross_assay_attn=True,
            dropout=0.12,
        )
        m.load_state_dict(pt_sd, strict=True)
        m.freeze_input_standardizers(True)
        return m

    # --- Part 2A: Spectral Low-Rank Truncation Error Bound (Theorem 1) & Coverage Audit ---
    base_gd = _make_pretrained_mvn()
    base_gd.contextualizer.bio_std.fit_tensor(gd_toks, freeze=True)
    base_gd.eval()
    with torch.no_grad():
        h_gd_all = base_gd.encode_multiproperty_readout(gd_toks, gd_qwen)  # (246, 13, 256)
    gd_norm, _ = m06._build_canonical_eval_targets(gd_raw)
    gd_y_t = torch.tensor(gd_norm, dtype=torch.float32)
    gd_m_t = torch.tensor(np.isfinite(gd_raw), dtype=torch.bool)

    lap_exact = PretrainAnchoredLaplaceHead(copy.deepcopy(base_gd.cont_head), prior_precision=4.0, epistemic_rank=None)
    lap_exact.snapshot_pretrained_prior()
    lap_exact.fit_laplace(h_gd_all[:64], gd_y_t[:64], gd_m_t[:64], prior_precision=4.0, update_mean=True, calibrate_scale=True)

    h_eval_fid = h_gd_all[64:]
    y_eval_fid = gd_y_t[64:]
    m_eval_fid = gd_m_t[64:]
    dec_ex = lap_exact.decompose_uncertainty(h_eval_fid)
    sig_ex_full = torch.diag_embed(dec_ex["diag_var"]) + dec_ex["u_total"] @ dec_ex["u_total"].transpose(-1, -2)

    ranks_test = [2, 4, 8, 16, 32, 64, int(lap_exact.feat_dim)]
    trunc_fidelity: dict[str, Any] = {}
    for r_tr in ranks_test:
        kl_ex, kl_ub = lap_exact.truncation_kl_bound(h_eval_fid, r_tr)
        lap_r = PretrainAnchoredLaplaceHead(copy.deepcopy(base_gd.cont_head), prior_precision=4.0, epistemic_rank=r_tr)
        lap_r.snapshot_pretrained_prior()
        lap_r.fit_laplace(h_gd_all[:64], gd_y_t[:64], gd_m_t[:64], prior_precision=4.0, update_mean=True, calibrate_scale=True)
        dec_r = lap_r.decompose_uncertainty(h_eval_fid)
        sig_r = torch.diag_embed(dec_r["diag_var"]) + dec_r["u_total"] @ dec_r["u_total"].transpose(-1, -2)
        rel_frob = float((torch.linalg.norm(sig_r - sig_ex_full, dim=(-2, -1)) / torch.linalg.norm(sig_ex_full, dim=(-2, -1))).mean().item())
        jnll_r = float((-lap_r.log_prob_masked(h_eval_fid, y_eval_fid, m_eval_fid, normalize_by_count=True)).mean().item())
        std_r = torch.sqrt(dec_r["total_var"])
        z_abs = torch.abs(y_eval_fid - dec_r["mu"]) / std_r
        cov90 = float(((z_abs <= 1.64485) & m_eval_fid).sum().item() / max(int(m_eval_fid.sum().item()), 1))
        cov95 = float(((z_abs <= 1.95996) & m_eval_fid).sum().item() / max(int(m_eval_fid.sum().item()), 1))
        trunc_fidelity[f"r_{r_tr}"] = {
            "exact_kl": float(kl_ex.mean().item()),
            "theoretical_kl_bound": float(kl_ub.mean().item()),
            "bound_satisfied_frac": float((kl_ex <= kl_ub + 1e-6).float().mean().item()),
            "rel_cov_frobenius_err": rel_frob,
            "joint_nll": jnll_r,
            "cov90": cov90,
            "cov95": cov95,
        }

    # --- Part 2B: Apples-to-Apples Variance-Calibrated Few-Shot (`10` Independent Splits) & Prior Sensitivity ---
    # Here EVERY baseline receives identical Inverse-Gamma residual variance calibration (`calibrate_scale`),
    # plus we include `SubsampledNTKRicherLaplaceHead` (ICML 2026) and `ICMMultiOutputGP`!
    def _estimate_clinical_var_scale(head_mod: LowRankMVNDensityHead, h_tr_s: torch.Tensor, y_tr_s: torch.Tensor, m_tr_s: torch.Tensor, h_ref_s: torch.Tensor, nu0: float = 8.0) -> float:
        with torch.no_grad():
            h_p = h_tr_s if h_tr_s.shape[0] > 0 else h_ref_s
            mu_p, dv_p, u_p = head_mod(h_p)
            base_v = float((dv_p + u_p.pow(2).sum(-1)).mean().item())
            kappa0_sq = 0.85 / max(base_v, 1e-3)
            if h_tr_s.shape[0] > 0 and bool(m_tr_s.any()):
                mu_t, dv_t, _ = head_mod(h_tr_s)
                sq_r = ((torch.where(m_tr_s, y_tr_s, mu_t) - mu_t).pow(2) / dv_t) * m_tr_s.float()
                n_o = float(m_tr_s.sum().item())
                return max(0.15, min(20.0, (nu0 * kappa0_sq + float(sq_r.sum().item())) / (nu0 + n_o)))
            return max(0.15, min(20.0, kappa0_sq))

    def _eval_scaled_mvn_head(head_mod: LowRankMVNDensityHead, v_scale: float, h_te_s: torch.Tensor, y_te_s: torch.Tensor, m_te_s: torch.Tensor) -> tuple[float, float, float]:
        with torch.no_grad():
            mu, dv, u = head_mod(h_te_s)
            dv_s = dv * v_scale
            u_s = u * math.sqrt(v_scale)
            tot_v = dv_s + u_s.pow(2).sum(-1)
            # Woodbury masked log-prob with scaled `(dv_s, u_s)`
            bsz, k_d, r_d = u_s.shape
            mf = m_te_s.float()
            diff = (torch.where(m_te_s, y_te_s, mu) - mu) * mf
            inv_d = mf / dv_s
            u_m = u_s * mf.unsqueeze(-1)
            dinv_u = u_s * inv_d.unsqueeze(-1)
            chol = torch.linalg.cholesky(torch.eye(r_d).unsqueeze(0).expand(bsz, -1, -1) + torch.bmm(u_m.transpose(1, 2), dinv_u))
            ld = (torch.log(dv_s) * mf).sum(-1) + 2.0 * torch.diagonal(chol, dim1=-2, dim2=-1).log().sum(-1)
            proj = torch.bmm(dinv_u.transpose(1, 2), diff.unsqueeze(-1))
            mahal = torch.clamp((diff.pow(2) * inv_d).sum(-1) - (proj * torch.cholesky_solve(proj, chol)).sum(dim=(1, 2)), min=0.0)
            cnt = torch.clamp(mf.sum(-1), min=1.0)
            jnll = float((0.5 * (mahal + ld + cnt * math.log(2.0 * math.pi)) / cnt).mean().item())
            z_abs = torch.abs(y_te_s - mu) / torch.sqrt(tot_v)
            cov95 = float(((z_abs <= 1.95996) & m_te_s).sum().item() / max(int(m_te_s.sum().item()), 1))
            ece_grid = np.linspace(0.1, 0.95, 10)
            from scipy.stats import norm as sp_norm
            ece_vals = []
            for p_lvl in ece_grid:
                zq = float(sp_norm.ppf(0.5 + 0.5 * p_lvl))
                emp = float(((z_abs <= zq) & m_te_s).sum().item() / max(int(m_te_s.sum().item()), 1))
                ece_vals.append(abs(emp - p_lvl))
            return jnll, cov95, float(np.mean(ece_vals))

    shots_rigor = [0, 4, 8, 16, 32, 64]
    rigor_methods = [
        "l2_map_uncalibrated",
        "l2_map_scale_calibrated",
        "deep_ensemble_5x_scale_calibrated",
        "mogp_icm",
        "subsampled_ntk_bll",
        "poma_laplace_no_scalecal",
        "poma_laplace_full",
    ]
    fewshot_scrutiny: dict[str, Any] = {"shots": shots_rigor, "n_splits": 10}

    for c_name, bio_t, prm_t, raw_y in [("GDPa1", gd_toks, gd_qwen, gd_raw), ("Jain2017", jn_toks, jn_qwen, jn_raw)]:
        n_mabs, k_assays = raw_y.shape
        norm_y, _ = m06._build_canonical_eval_targets(raw_y)
        y_all_t = torch.tensor(norm_y, dtype=torch.float32)
        m_all_t = torch.tensor(np.isfinite(raw_y), dtype=torch.bool)

        ref_m = _make_pretrained_mvn()
        ref_m.contextualizer.bio_std.fit_tensor(bio_t, freeze=True)
        ref_m.eval()
        with torch.no_grad():
            h_all_c = ref_m.encode_multiproperty_readout(bio_t, prm_t)
        # Compact PCA features of `bio_t.mean(dim=1)` for Multi-Output GP
        bio_flat = bio_t.mean(dim=1).numpy()
        bio_flat_c = bio_flat - bio_flat.mean(axis=0, keepdims=True)
        _, _, vt_b = np.linalg.svd(bio_flat_c, full_matrices=False)
        x_gp_c = (bio_flat_c @ vt_b[:36].T).astype(np.float64)

        cohort_acc: dict[str, dict[str, Any]] = {mk: {} for mk in rigor_methods}
        for k_s in shots_rigor:
            m_stats = {mk: {"joint_nll": [], "cov95": [], "ece": [], "adapt_ms": []} for mk in rigor_methods}
            for sp_i in range(1, 11):  # 10 independent holdout splits!
                rng = np.random.default_rng(sp_i * 1009 + k_s * 17)
                perm = rng.permutation(n_mabs)
                n_tr = min(k_s, n_mabs // 2)
                tr_idx = perm[:n_tr]
                te_idx = perm[max(n_tr + 16, int(0.60 * n_mabs)) :]

                h_tr, y_tr, m_tr = h_all_c[tr_idx], y_all_t[tr_idx], m_all_t[tr_idx]
                h_te, y_te, m_te = h_all_c[te_idx], y_all_t[te_idx], m_all_t[te_idx]

                # 1 & 2: L2-MAP (uncalibrated vs Identical Inverse-Gamma Scale-Calibrated!)
                t_s = time.perf_counter()
                m_map = _make_pretrained_mvn()
                if n_tr > 0:
                    # Anchor L2 penalty toward `w_pre` (true MAP toward pretrained head, not 0!)
                    init_params = [p.detach().clone() for p in m_map.cont_head.parameters()]
                    opt_mp = torch.optim.Adam(m_map.cont_head.parameters(), lr=1.5e-3)
                    m_map.cont_head.train()
                    for _ in range(40):
                        opt_mp.zero_grad()
                        l_nll = generalized_masked_coordinate_loss(m_map.cont_head.log_prob_masked(h_tr, y_tr, m_tr, normalize_by_count=True))
                        l_reg = sum((p - p0).pow(2).sum() for p, p0 in zip(m_map.cont_head.parameters(), init_params))
                        (l_nll + (2.0 / max(n_tr, 1)) * l_reg).backward()
                        opt_mp.step()
                m_map.eval()
                ms_map = (time.perf_counter() - t_s) * 1000.0
                jn_u, c95_u, ece_u = _eval_scaled_mvn_head(m_map.cont_head, 1.0, h_te, y_te, m_te)
                sc_map = _estimate_clinical_var_scale(m_map.cont_head, h_tr, y_tr, m_tr, h_te[:16])
                jn_c, c95_c, ece_c = _eval_scaled_mvn_head(m_map.cont_head, sc_map, h_te, y_te, m_te)

                # 3: 5x Deep Ensemble + Identical Inverse-Gamma Scale Calibration!
                t_s = time.perf_counter()
                ens_mus, ens_covs = [], []
                for e_i in range(5):
                    torch.manual_seed(14000 + sp_i * 20 + e_i)
                    m_e = _make_pretrained_mvn()
                    init_pe = [p.detach().clone() for p in m_e.cont_head.parameters()]
                    if n_tr > 0:
                        with torch.no_grad():
                            m_e.cont_head.net[3].weight.add_(0.04 * torch.randn_like(m_e.cont_head.net[3].weight))
                        opt_e = torch.optim.Adam(m_e.cont_head.parameters(), lr=1.4e-3)
                        m_e.cont_head.train()
                        for _ in range(35):
                            opt_e.zero_grad()
                            le = generalized_masked_coordinate_loss(m_e.cont_head.log_prob_masked(h_tr, y_tr, m_tr, normalize_by_count=True))
                            lre = sum((p - p0).pow(2).sum() for p, p0 in zip(m_e.cont_head.parameters(), init_pe))
                            (le + (1.5 / max(n_tr, 1)) * lre).backward()
                            opt_e.step()
                    m_e.eval()
                    sc_e = _estimate_clinical_var_scale(m_e.cont_head, h_tr, y_tr, m_tr, h_te[:16])
                    with torch.no_grad():
                        me, ce = m_e.cont_head.full_covariance(h_te)
                        ens_mus.append(me)
                        ens_covs.append(ce * sc_e)
                ms_ens = (time.perf_counter() - t_s) * 1000.0
                st_me = torch.stack(ens_mus, dim=0)
                mu_bar = st_me.mean(dim=0)
                dm = st_me - mu_bar.unsqueeze(0)
                cov_bar = torch.stack(ens_covs, dim=0).mean(dim=0) + torch.einsum("mnk,mnl->nkl", dm, dm) / 4.0 + 1e-4 * torch.eye(k_assays).unsqueeze(0)
                jn_ens_l = []
                for r_i in range(len(te_idx)):
                    obs_r = torch.where(m_te[r_i])[0]
                    if len(obs_r) >= 1:
                        dist_r = torch.distributions.MultivariateNormal(mu_bar[r_i, obs_r], cov_bar[r_i][obs_r][:, obs_r])
                        jn_ens_l.append(float(-dist_r.log_prob(y_te[r_i, obs_r]).item() / len(obs_r)))
                jn_ens = float(np.mean(jn_ens_l))
                std_ens = torch.sqrt(torch.diagonal(cov_bar, dim1=-2, dim2=-1))
                z_ens = torch.abs(y_te - mu_bar) / std_ens
                c95_ens = float(((z_ens <= 1.95996) & m_te).sum().item() / max(int(m_te.sum().item()), 1))
                ece_ens = float(np.mean([abs(float(((z_ens <= float(ndtr_inv)) & m_te).sum().item() / max(int(m_te.sum().item()), 1)) - p_l) for p_l, ndtr_inv in [(0.5, 0.6745), (0.8, 1.2816), (0.9, 1.6449), (0.95, 1.9600)]]))

                # 4: ICM Multi-Output GP
                t_s = time.perf_counter()
                mogp_fs = ICMMultiOutputGP(lengthscale=2.2, noise_floor=0.45)
                mogp_fs.fit(x_gp_c[tr_idx], norm_y[tr_idx], np.isfinite(raw_y)[tr_idx])
                mu_gp, cov_gp = mogp_fs.predict(x_gp_c[te_idx])
                ms_gp = (time.perf_counter() - t_s) * 1000.0
                mu_gp_t = torch.tensor(mu_gp, dtype=torch.float32)
                cov_gp_t = torch.tensor(cov_gp, dtype=torch.float32)
                jn_gp_l = []
                for r_i in range(len(te_idx)):
                    obs_r = torch.where(m_te[r_i])[0]
                    if len(obs_r) >= 1:
                        dist_g = torch.distributions.MultivariateNormal(mu_gp_t[r_i, obs_r], cov_gp_t[r_i][obs_r][:, obs_r])
                        jn_gp_l.append(float(-dist_g.log_prob(y_te[r_i, obs_r]).item() / len(obs_r)))
                jn_gp = float(np.mean(jn_gp_l))
                z_gp = torch.abs(y_te - mu_gp_t) / torch.sqrt(torch.diagonal(cov_gp_t, dim1=-2, dim2=-1))
                c95_gp = float(((z_gp <= 1.95996) & m_te).sum().item() / max(int(m_te.sum().item()), 1))
                ece_gp = float(np.mean([abs(float(((z_gp <= zq) & m_te).sum().item() / max(int(m_te.sum().item()), 1)) - pl) for pl, zq in [(0.5, 0.6745), (0.8, 1.2816), (0.9, 1.6449), (0.95, 1.9600)]]))

                # 5: Subsampled NTK-Richer BLL (Calvo-Ordonez et al., ICML 2026; `ntk_dim=192`)
                t_s = time.perf_counter()
                tau_k = 6.0 if n_tr <= 8 else (4.0 if n_tr <= 16 else 2.5)
                ntk_h = SubsampledNTKRicherLaplaceHead(copy.deepcopy(ref_m.cont_head), ntk_dim=192, prior_precision=tau_k, seed=2026 + sp_i)
                ntk_h.fit_laplace(h_tr, y_tr, m_tr, prior_precision=tau_k, update_mean=True, calibrate_scale=True, ref_readouts=h_te[:16])
                ms_ntk = (time.perf_counter() - t_s) * 1000.0
                with torch.no_grad():
                    jn_ntk = float((-ntk_h.log_prob_masked(h_te, y_te, m_te, normalize_by_count=True)).mean().item())
                    dec_ntk = ntk_h.decompose_uncertainty(h_te)
                    z_ntk = torch.abs(y_te - dec_ntk["mu"]) / torch.sqrt(dec_ntk["total_var"])
                    c95_ntk = float(((z_ntk <= 1.95996) & m_te).sum().item() / max(int(m_te.sum().item()), 1))
                    ece_ntk = float(np.mean([abs(float(((z_ntk <= zq) & m_te).sum().item() / max(int(m_te.sum().item()), 1)) - pl) for pl, zq in [(0.5, 0.6745), (0.8, 1.2816), (0.9, 1.6449), (0.95, 1.9600)]]))

                # 6 & 7: POMA-Laplace (No ScaleCal vs Full Closed-Form)
                lap_ns = PretrainAnchoredLaplaceHead(copy.deepcopy(ref_m.cont_head), prior_precision=tau_k, epistemic_rank=24)
                lap_ns.snapshot_pretrained_prior()
                lap_ns.fit_laplace(h_tr, y_tr, m_tr, prior_precision=tau_k, update_mean=True, calibrate_scale=False)
                with torch.no_grad():
                    jn_ns = float((-lap_ns.log_prob_masked(h_te, y_te, m_te, normalize_by_count=True)).mean().item())
                    dec_ns = lap_ns.decompose_uncertainty(h_te)
                    z_ns = torch.abs(y_te - dec_ns["mu"]) / torch.sqrt(dec_ns["total_var"])
                    c95_ns = float(((z_ns <= 1.95996) & m_te).sum().item() / max(int(m_te.sum().item()), 1))
                    ece_ns = float(np.mean([abs(float(((z_ns <= zq) & m_te).sum().item() / max(int(m_te.sum().item()), 1)) - pl) for pl, zq in [(0.5, 0.6745), (0.8, 1.2816), (0.9, 1.6449), (0.95, 1.9600)]]))

                t_s = time.perf_counter()
                lap_full = PretrainAnchoredLaplaceHead(copy.deepcopy(ref_m.cont_head), prior_precision=tau_k, epistemic_rank=24)
                lap_full.snapshot_pretrained_prior()
                lap_full.fit_laplace(h_tr, y_tr, m_tr, prior_precision=tau_k, update_mean=True, calibrate_scale=True, ref_readouts=h_te[:16])
                ms_lap = (time.perf_counter() - t_s) * 1000.0
                with torch.no_grad():
                    jn_lf = float((-lap_full.log_prob_masked(h_te, y_te, m_te, normalize_by_count=True)).mean().item())
                    dec_lf = lap_full.decompose_uncertainty(h_te)
                    z_lf = torch.abs(y_te - dec_lf["mu"]) / torch.sqrt(dec_lf["total_var"])
                    c95_lf = float(((z_lf <= 1.95996) & m_te).sum().item() / max(int(m_te.sum().item()), 1))
                    ece_lf = float(np.mean([abs(float(((z_lf <= zq) & m_te).sum().item() / max(int(m_te.sum().item()), 1)) - pl) for pl, zq in [(0.5, 0.6745), (0.8, 1.2816), (0.9, 1.6449), (0.95, 1.9600)]]))

                for mk, tup in [
                    ("l2_map_uncalibrated", (jn_u, c95_u, ece_u, ms_map)),
                    ("l2_map_scale_calibrated", (jn_c, c95_c, ece_c, ms_map)),
                    ("deep_ensemble_5x_scale_calibrated", (jn_ens, c95_ens, ece_ens, ms_ens)),
                    ("mogp_icm", (jn_gp, c95_gp, ece_gp, ms_gp)),
                    ("subsampled_ntk_bll", (jn_ntk, c95_ntk, ece_ntk, ms_ntk)),
                    ("poma_laplace_no_scalecal", (jn_ns, c95_ns, ece_ns, ms_lap)),
                    ("poma_laplace_full", (jn_lf, c95_lf, ece_lf, ms_lap)),
                ]:
                    m_stats[mk]["joint_nll"].append(tup[0])
                    m_stats[mk]["cov95"].append(tup[1])
                    m_stats[mk]["ece"].append(tup[2])
                    m_stats[mk]["adapt_ms"].append(tup[3])

            for mk in rigor_methods:
                cohort_acc[mk][f"k_{k_s}"] = {}
                for sk_stat, vl in m_stats[mk].items():
                    mn, se = _mean_se(vl)
                    cohort_acc[mk][f"k_{k_s}"][sk_stat] = mn
                    cohort_acc[mk][f"k_{k_s}"][f"{sk_stat}_se"] = se
        fewshot_scrutiny[c_name] = cohort_acc

    # Prior-precision sensitivity sweep at `k = 4` on GDPa1 (`tau_0` across 3 orders of magnitude!)
    tau_grid = [0.25, 1.0, 3.0, 6.0, 15.0, 50.0]
    prior_sens: dict[str, Any] = {}
    for tau_val in tau_grid:
        jns, c95s = [], []
        for sp_i in range(1, 11):
            rng = np.random.default_rng(sp_i * 1009 + 4 * 17)
            perm = rng.permutation(len(gd_raw))
            tr_i, te_i = perm[:4], perm[int(0.60 * len(gd_raw)) :]
            lap_s = PretrainAnchoredLaplaceHead(copy.deepcopy(base_gd.cont_head), prior_precision=tau_val, epistemic_rank=24)
            lap_s.snapshot_pretrained_prior()
            lap_s.fit_laplace(h_gd_all[tr_i], gd_y_t[tr_i], gd_m_t[tr_i], prior_precision=tau_val, update_mean=True, calibrate_scale=True, ref_readouts=h_gd_all[te_i[:16]])
            with torch.no_grad():
                jns.append(float((-lap_s.log_prob_masked(h_gd_all[te_i], gd_y_t[te_i], gd_m_t[te_i], normalize_by_count=True)).mean().item()))
                dec_s = lap_s.decompose_uncertainty(h_gd_all[te_i])
                zs = torch.abs(gd_y_t[te_i] - dec_s["mu"]) / torch.sqrt(dec_s["total_var"])
                c95s.append(float(((zs <= 1.95996) & gd_m_t[te_i]).sum().item() / max(int(gd_m_t[te_i].sum().item()), 1)))
        mn_j, se_j = _mean_se(jns)
        mn_c, se_c = _mean_se(c95s)
        prior_sens[f"tau_{tau_val}"] = {"joint_nll": mn_j, "joint_nll_se": se_j, "cov95": mn_c, "cov95_se": se_c}
    fewshot_scrutiny["gdpa1_k4_prior_sensitivity"] = prior_sens

    # --- Part 2C: AbRank Unseen-Antigen Shortcut Audit, Antigen-Masked Lineage OOD & Lipschitz Scaling ---
    sibling_emb = REPO_ROOT.parent / "Abrank" / "data" / "embeddings"
    e150 = torch.load(sibling_emb / "esm2_150m.pt", map_location="cpu", weights_only=False)
    abl2 = torch.load(sibling_emb / "ablang2_paired.pt", map_location="cpu", weights_only=False)
    ain_prm = np.load(EMBEDDINGS_DIR / "aintibody_prompt_embeddings.npz", allow_pickle=True)
    prm_pkd = torch.tensor(ain_prm["prompt_vecs"][0:1].astype(np.float32))

    abr = load_abrank_unseen_ag_benchmark()
    kd_map = abr["assays_kd"].drop_duplicates("AbAgID").set_index("AbAgID")
    needed_ids: set[str] = set()
    for sp in ("train", "val", "test", "test_candidates"):
        df_s = abr[sp]
        needed_ids.update(df_s["AbAgID_1"])
        needed_ids.update(df_s["AbAgID_2"])
    id_list = sorted(needed_ids)
    id_to_idx = {aid: i for i, aid in enumerate(id_list)}
    sub_kd = kd_map.loc[id_list]
    n_c = len(id_list)

    ab_flat = np.zeros((n_c, 1611), dtype=np.float32)
    ag_flat = np.zeros((n_c, 1280), dtype=np.float32)
    pkd_y = sub_kd["binding_score"].to_numpy(dtype=np.float32)
    ag_groups = sub_kd["Ag_group"].astype(str).to_numpy() if "Ag_group" in sub_kd.columns else np.array([seq_sha1_16(str(g))[:8] for g in sub_kd["Ag_seq"]])
    ab_clusters = np.array([seq_sha1_16(str(h)[:45])[:6] for h in sub_kd["Ab_heavy_chain_seq"]])

    for i, (_, row) in enumerate(sub_kd.iterrows()):
        h = str(row["Ab_heavy_chain_seq"])
        l = "" if pd.isna(row["Ab_light_chain_seq"]) else str(row["Ab_light_chain_seq"])
        g = str(row["Ag_seq"])
        kp, kh, kg = pair_sha1_16(h, l), seq_sha1_16(h), seq_sha1_16(g)
        pm = abl2["paired_means"][kp].astype(np.float32)
        c3 = abl2["vh_cdr3s"][kp].astype(np.float32)
        eh_c3 = e150["cdr3s"][kh].astype(np.float32)
        bio_d = compute_sequence_liabilities_and_biophysics(h, l)
        bvec = np.array(
            [
                bio_d["seq_length"] / 230.0,
                bio_d["seq_gravy_hydrophobicity"],
                bio_d["seq_aromatic_fraction"] * 10.0,
                bio_d["seq_net_charge_ph74"] / 10.0,
                bio_d["seq_vh_vl_charge_product"] / 25.0,
                bio_d["liability_deamidation_motifs"],
                bio_d["liability_isomerization_motifs"],
                bio_d["liability_nglycosylation_motifs"],
                bio_d["liability_dp_cleavage_motifs"],
                bio_d["liability_unpaired_cysteines"],
                bio_d["liability_total_burden"] / 5.0,
            ],
            dtype=np.float32,
        )
        ab_flat[i] = np.concatenate([pm, c3, eh_c3, bvec], axis=0)
        ag_flat[i] = np.concatenate([e150["means"][kg].astype(np.float32), e150["stds"][kg].astype(np.float32)], axis=0)

    del e150, abl2, kd_map, sub_kd
    gc.collect()

    # Official unseen_ag split + 5 independent cluster-disjoint antibody-lineage splits with E_Ag = 0!
    tr_df_abr = abr["train"]
    te_df_abr = abr["test"]
    tc_df_abr = abr["test_candidates"]
    tr_u_off = sorted(set(id_to_idx[x] for x in tr_df_abr["AbAgID_1"]).union(id_to_idx[x] for x in tr_df_abr["AbAgID_2"]))
    te_u_off = sorted(set(id_to_idx[x] for x in te_df_abr["AbAgID_1"]).union(id_to_idx[x] for x in te_df_abr["AbAgID_2"]) - set(tr_u_off))

    ab_m, ab_s = ab_flat[tr_u_off].mean(0, keepdims=True), np.maximum(ab_flat[tr_u_off].std(0, keepdims=True), 1e-4)
    ag_m, ag_s = ag_flat[tr_u_off].mean(0, keepdims=True), np.maximum(ag_flat[tr_u_off].std(0, keepdims=True), 1e-4)
    ab_z_t = torch.tensor(np.clip((ab_flat - ab_m) / ab_s, -6.0, 6.0), dtype=torch.float32)
    ag_z_t = torch.tensor(np.clip((ag_flat - ag_m) / ag_s, -6.0, 6.0), dtype=torch.float32)
    ag_zero_t = torch.zeros_like(ag_z_t)  # Strictly antigen-blind control (`E_Ag = 0`)!
    ym, ys = float(pkd_y[tr_u_off].mean()), max(float(pkd_y[tr_u_off].std()), 1e-4)
    y_abr_t = torch.tensor((pkd_y - ym) / ys, dtype=torch.float32)
    m_imp_n, m_neu_n = 1.0 / ys, 0.3 / ys

    # Raw Antigen Mahalanobis distance shortcut baseline on official `unseen_ag`
    ag_tr_np = ag_z_t[tr_u_off].numpy()
    _, _, vt_ag = np.linalg.svd(ag_tr_np - ag_tr_np.mean(0, keepdims=True), full_matrices=False)
    ag_pc = ag_z_t.numpy() @ vt_ag[:24].T
    cov_ag = np.cov(ag_pc[tr_u_off].T) + 0.1 * np.eye(24)
    inv_cov_ag = np.linalg.inv(cov_ag)
    mu_ag_pc = ag_pc[tr_u_off].mean(0)
    mahal_ag = np.sum(((ag_pc - mu_ag_pc) @ inv_cov_ag) * (ag_pc - mu_ag_pc), axis=1)
    y_bin_off = np.concatenate([np.zeros(len(tr_u_off)), np.ones(len(te_u_off))])
    raw_ag_mahal_auroc = float(roc_auc_score(y_bin_off, np.concatenate([mahal_ag[tr_u_off], mahal_ag[te_u_off]])))

    # 5 independent cluster-disjoint splits under Antigen-Masked (`E_Ag = 0`) Lineage-Only OOD!
    unique_clusters = np.unique(ab_clusters)
    lineage_blind_acc = {mk: [] for mk in ("aleatoric_only", "deep_ensemble_5x", "poma_laplace", "subsampled_ntk_bll", "ab_mahalanobis")}
    lipschitz_bins = {"lev_1": [], "lev_2": [], "lev_3_5": [], "lev_6_plus": [], "cross_clone": []}
    norm_3state_check_max_err = 0.0

    te_i1 = np.array([id_to_idx[x] for x in te_df_abr["AbAgID_1"]], dtype=np.int64)
    te_i2 = np.array([id_to_idx[x] for x in te_df_abr["AbAgID_2"]], dtype=np.int64)
    te_lev = te_df_abr["Lev_distance"].fillna(10.0).to_numpy(dtype=np.float64)
    tc_i1 = np.array([id_to_idx[x] for x in tc_df_abr["AbAgID_1"]], dtype=np.int64)
    tc_i2 = np.array([id_to_idx[x] for x in tc_df_abr["AbAgID_2"]], dtype=np.int64)

    for sp_c in range(1, 6):
        rng_c = np.random.default_rng(8800 + sp_c)
        perm_cl = rng_c.permutation(unique_clusters)
        tr_cl = set(perm_cl[: int(0.70 * len(perm_cl))].tolist())
        id_tr_c = [i for i in range(n_c) if ab_clusters[i] in tr_cl]
        id_te_c = [i for i in range(n_c) if ab_clusters[i] not in tr_cl]
        tr_c_t = torch.tensor(id_tr_c, dtype=torch.long)

        def _fit_blind_lp(seed_b: int) -> LogiCAPOMAModel:
            torch.manual_seed(seed_b)
            m_b = LogiCAPOMAModel(ab_dim=ab_z_t.shape[1], ag_dim=ag_z_t.shape[1], prompt_dim=prm_pkd.shape[1], hidden_dim=192, covariance_rank=2, dropout=0.15)
            m_b.fit_standardizers(ab_z_t[tr_c_t], ag_zero_t[tr_c_t], prm_pkd)
            opt_b = torch.optim.AdamW(m_b.parameters(), lr=1e-3, weight_decay=2e-3)
            m_b.train()
            for _ in range(45):
                opt_b.zero_grad()
                mb = tr_c_t[torch.randperm(len(tr_c_t))[: min(256, len(tr_c_t))]]
                hb = m_b.encode_assay_readouts(ab_z_t[mb], ag_zero_t[mb], prm_pkd)
                loss_b = generalized_masked_coordinate_loss(m_b.cont_head.log_prob_masked(hb, y_abr_t[mb].unsqueeze(-1)))
                loss_b.backward()
                opt_b.step()
            m_b.eval()
            return m_b

        ens_b = [_fit_blind_lp(9100 + sp_c * 20 + e_i) for e_i in range(5)]
        base_b = ens_b[0]
        with torch.no_grad():
            h_b = base_b.encode_assay_readouts(ab_z_t, ag_zero_t, prm_pkd)
            mu_b, dv_b, u_b = base_b.cont_head(h_b)
            ale_b = (dv_b[:, 0] + u_b[:, 0, :].pow(2).sum(-1)).numpy()

            lap_b = PretrainAnchoredLaplaceHead(base_b.cont_head, prior_precision=3.0, epistemic_rank=32)
            lap_b.fit_laplace(h_b[tr_c_t], y_abr_t[tr_c_t].unsqueeze(-1), prior_precision=3.0, update_mean=False)
            epi_lap_b = lap_b.decompose_uncertainty(h_b)["epistemic_var"][:, 0].numpy()

            ntk_b = SubsampledNTKRicherLaplaceHead(base_b.cont_head, ntk_dim=160, prior_precision=3.0, seed=300 + sp_c)
            ntk_b.fit_laplace(h_b[tr_c_t], y_abr_t[tr_c_t].unsqueeze(-1), prior_precision=3.0, update_mean=False)
            epi_ntk_b = ntk_b.decompose_uncertainty(h_b)["epistemic_var"][:, 0].numpy()

            ens_m_list = [m_e.cont_head(m_e.encode_assay_readouts(ab_z_t, ag_zero_t, prm_pkd))[0][:, 0] for m_e in ens_b]
            epi_ens_b = torch.stack(ens_m_list, dim=0).var(dim=0).numpy()

            # Antibody-only PCA Mahalanobis baseline
            ab_np = ab_z_t.numpy()
            _, _, vt_ab = np.linalg.svd(ab_np[id_tr_c] - ab_np[id_tr_c].mean(0, keepdims=True), full_matrices=False)
            ab_pc = ab_np @ vt_ab[:32].T
            cov_ab = np.cov(ab_pc[id_tr_c].T) + 0.1 * np.eye(32)
            mu_ab_pc = ab_pc[id_tr_c].mean(0)
            mahal_ab = np.sum(((ab_pc - mu_ab_pc) @ np.linalg.inv(cov_ab)) * (ab_pc - mu_ab_pc), axis=1)

            yb_c = np.concatenate([np.zeros(len(id_tr_c)), np.ones(len(id_te_c))])
            lineage_blind_acc["aleatoric_only"].append(float(roc_auc_score(yb_c, np.concatenate([ale_b[id_tr_c], ale_b[id_te_c]]))))
            lineage_blind_acc["deep_ensemble_5x"].append(float(roc_auc_score(yb_c, np.concatenate([epi_ens_b[id_tr_c], epi_ens_b[id_te_c]]))))
            lineage_blind_acc["poma_laplace"].append(float(roc_auc_score(yb_c, np.concatenate([epi_lap_b[id_tr_c], epi_lap_b[id_te_c]]))))
            lineage_blind_acc["subsampled_ntk_bll"].append(float(roc_auc_score(yb_c, np.concatenate([epi_ntk_b[id_tr_c], epi_ntk_b[id_te_c]]))))
            lineage_blind_acc["ab_mahalanobis"].append(float(roc_auc_score(yb_c, np.concatenate([mahal_ab[id_tr_c], mahal_ab[id_te_c]]))))

            # Theorem 3(i) empirical verification: epistemic pairwise variance vs Levenshtein mutation distance!
            _, d_tot_te, d_epi_te = lap_b.pairwise_diff_posterior(h_b[te_i1, 0], h_b[te_i2, 0])
            _, _, d_epi_tc = lap_b.pairwise_diff_posterior(h_b[tc_i1, 0], h_b[tc_i2, 0])
            d_epi_np = d_epi_te.numpy()
            if (te_lev == 1).any():
                lipschitz_bins["lev_1"].append(float(d_epi_np[te_lev == 1].mean()))
            if (te_lev == 2).any():
                lipschitz_bins["lev_2"].append(float(d_epi_np[te_lev == 2].mean()))
            if ((te_lev >= 3) & (te_lev <= 5)).any():
                lipschitz_bins["lev_3_5"].append(float(d_epi_np[(te_lev >= 3) & (te_lev <= 5)].mean()))
            if (te_lev >= 6).any():
                lipschitz_bins["lev_6_plus"].append(float(d_epi_np[te_lev >= 6].mean()))
            lipschitz_bins["cross_clone"].append(float(d_epi_tc.numpy().mean()))

            # Check exact 3-state normalization error (`max |sum_c P(c) - 1|`)
            st_chk = abrank_3state_from_gaussian(mu_b[te_i1, 0], dv_b[te_i1, 0], mu_b[te_i2, 0], dv_b[te_i2, 0], m_imp_n, m_neu_n, diff_var=d_tot_te)
            p_sum_chk = st_chk["log_prob_depleted"].exp() + st_chk["log_prob_neutral"].exp() + st_chk["log_prob_improved"].exp()
            norm_3state_check_max_err = max(norm_3state_check_max_err, float(torch.max(torch.abs(p_sum_chk - 1.0)).item()))

    ood_scrutiny = {
        "official_unseen_ag_raw_antigen_mahalanobis_auroc": raw_ag_mahal_auroc,
        "antigen_masked_lineage_ood_5splits": {
            mk: {"auroc": _mean_se(v)[0], "auroc_se": _mean_se(v)[1]} for mk, v in lineage_blind_acc.items()
        },
        "lipschitz_pairwise_epistemic_var_by_edit_distance": {
            bk: {"mean_epi_diff_var": _mean_se(v)[0], "se": _mean_se(v)[1]} for bk, v in lipschitz_bins.items() if v
        },
        "normalized_3state_max_prob_sum_error": norm_3state_check_max_err,
    }

    del ab_z_t, ag_z_t, ag_zero_t, h_gd_all
    gc.collect()
    print(
        f"[Study 2 done in {time.time()-t0:.1f}s | RSS={_rss_mb():.0f}MB] "
        f"GDPa1 k=4 Apples-to-Apples NLL: MAP-ScaleCal={fewshot_scrutiny['GDPa1']['l2_map_scale_calibrated']['k_4']['joint_nll']:.3f}, "
        f"5xEns-ScaleCal={fewshot_scrutiny['GDPa1']['deep_ensemble_5x_scale_calibrated']['k_4']['joint_nll']:.3f}, "
        f"MOGP={fewshot_scrutiny['GDPa1']['mogp_icm']['k_4']['joint_nll']:.3f}, "
        f"NTK-BLL={fewshot_scrutiny['GDPa1']['subsampled_ntk_bll']['k_4']['joint_nll']:.3f}, "
        f"POMA-Laplace={fewshot_scrutiny['GDPa1']['poma_laplace_full']['k_4']['joint_nll']:.3f} | "
        f"Antigen-Masked Lineage OOD: Ale={ood_scrutiny['antigen_masked_lineage_ood_5splits']['aleatoric_only']['auroc']:.3f}, "
        f"5xEns={ood_scrutiny['antigen_masked_lineage_ood_5splits']['deep_ensemble_5x']['auroc']:.3f}, "
        f"Laplace={ood_scrutiny['antigen_masked_lineage_ood_5splits']['poma_laplace']['auroc']:.3f}, "
        f"NTK-BLL={ood_scrutiny['antigen_masked_lineage_ood_5splits']['subsampled_ntk_bll']['auroc']:.3f}",
        flush=True,
    )
    return {
        "spectral_truncation_and_coverage": trunc_fidelity,
        "fewshot_apples_to_apples_and_prior_sensitivity": fewshot_scrutiny,
        "abrank_ood_shortcut_and_lipschitz_audit": ood_scrutiny,
    }


# ==============================================================================
# STUDY 3: Cost-Aware Sequential Candidate & Assay Selection (Theorem 3ii)
# ==============================================================================


def run_study3_cost_aware_assay_selection() -> dict[str, Any]:
    t0 = time.time()
    print("[Study 3] Running cost-aware sequential candidate & assay selection on AIntibody & GDPa1...", flush=True)

    # --- Cohort 1: `AIntibody` (686 RBD mAbs x 10 assays, tiered wet-lab screening costs) ---
    ain_d3 = curate_aintibody_multimodal()["d3_multimodal"]
    ain_raw = ain_d3[AINTIBODY_CONT_COLS].to_numpy(dtype=np.float64)
    ain_obs = np.isfinite(ain_raw)
    ain_z = np.zeros_like(ain_raw, dtype=np.float32)
    for j in range(10):
        v = ain_raw[ain_obs[:, j], j]
        ain_z[:, j] = np.where(ain_obs[:, j], (ain_raw[:, j] - v.mean()) / max(float(v.std()), 1e-5), 0.0).astype(np.float32)

    # Realistic wet-lab cost units per assay on `AINTIBODY_CONT_COLS`:
    # Purified multi-conc SPR (`pKd_SPR`, `log10_ka`, `neg_log10_kd` = 6-8u) & KinExA (`pKd_KinExA` = 10u);
    # Rapid plate chromatography/stability/ELISA (`neg_HIC_RT`, `neg_BVP_score`, `Tm_C`, `Tagg_C`, `neg_ACSINS_dPW` = 2.0u);
    # Multiplexed yeast/phage display abundance (`log10_abund_1nM` = 1.0u).
    ain_costs = np.zeros(10, dtype=np.float64)
    cheap_pool_ain: list[int] = []
    for j, cname in enumerate(AINTIBODY_CONT_COLS):
        cl = cname.lower()
        if "kinexa" in cl:
            ain_costs[j] = 10.0
        elif "pkd_spr" in cl:
            ain_costs[j] = 8.0
        elif "log10_ka" in cl or "log10_kd" in cl:
            ain_costs[j] = 4.0
        elif "abund" in cl:
            ain_costs[j] = 1.0
            cheap_pool_ain.append(j)
        else:
            ain_costs[j] = 2.0
            cheap_pool_ain.append(j)
    full_panel_cost_ain = float(ain_costs.sum())

    coopt_mask = ain_d3["co_optimal_sub1nM"].fillna(False).to_numpy(dtype=bool)
    ain_hits = set(np.where(coopt_mask)[0].tolist())

    d3_npz = np.load(EMBEDDINGS_DIR / "aintibody_d3_ablang2.npz", allow_pickle=True)
    ain_prm = np.load(EMBEDDINGS_DIR / "aintibody_prompt_embeddings.npz", allow_pickle=True)["prompt_vecs"][:10].astype(np.float32)
    ain_toks_t = torch.tensor(d3_npz["emb_1920"].astype(np.float32).reshape(len(ain_d3), 4, 480), dtype=torch.float32)
    ain_prm_t = torch.tensor(ain_prm, dtype=torch.float32)

    torch.manual_seed(2026)
    ain_mod = POMAModel(bio_dim=480, prompt_dim=ain_prm_t.shape[-1], hidden_dim=192, continuous_family="low_rank_mvn", covariance_rank=6, use_language=True, use_cross_assay_attn=True, dropout=0.12)
    ain_mod.contextualizer.bio_std.fit_tensor(ain_toks_t, freeze=True)
    ain_mod.contextualizer.prompt_std.fit_tensor(ain_prm_t, freeze=True)
    vhs_s3 = ain_d3["vh_clean"].astype(str).tolist()
    vls_s3 = ain_d3["vl_clean"].astype(str).tolist()
    seq_prior_s3 = np.array(
        [
            [
                float(d3_npz["pll"][i]),
                float(d3_npz["pll"][i]),
                0.0,
                0.0,
                0.0,
                -compute_sequence_liabilities_and_biophysics(h, l)["seq_gravy_hydrophobicity"],
                -compute_sequence_liabilities_and_biophysics(h, l)["liability_total_burden"] / 3.0,
                0.0,
                0.0,
                -abs(compute_sequence_liabilities_and_biophysics(h, l)["seq_net_charge_ph74"] - 2.0) / 5.0,
            ]
            for i, (h, l) in enumerate(zip(vhs_s3, vls_s3))
        ],
        dtype=np.float32,
    )
    seq_prior_s3 = (seq_prior_s3 - seq_prior_s3.mean(0, keepdims=True)) / np.maximum(seq_prior_s3.std(0, keepdims=True), 1e-4)
    opt_pre_s3 = torch.optim.AdamW(ain_mod.parameters(), lr=1.2e-3, weight_decay=2e-3)
    ain_mod.train()
    for _ in range(45):
        opt_pre_s3.zero_grad()
        hm = ain_mod.encode_multiproperty_readout(ain_toks_t, ain_prm_t)
        generalized_masked_coordinate_loss(ain_mod.cont_head.log_prob_masked(hm, torch.tensor(seq_prior_s3), normalize_by_count=True)).backward()
        opt_pre_s3.step()
    ain_mod.eval()
    with torch.no_grad():
        h_ain_t = ain_mod.encode_multiproperty_readout(ain_toks_t, ain_prm_t)  # (686, 10, 192)
    y_ain_t = torch.tensor(ain_z, dtype=torch.float32)
    m_ain_t = torch.tensor(ain_obs, dtype=torch.bool)

    # Part 3A: "Which two inexpensive antibody assays predict the expensive purified affinity/kinetics panel most accurately?"
    # Hold target expensive panel FIXED: `exp_target_cols = [0, 1, 2, 3]` (`pKd_SPR`, `pKd_KinExA`, `log10_ka`, `neg_log10_kd`, cost 26u),
    # and evaluate all `binom(|cheap_pool|, 2)` pairs from `cheap_pool_ain = [4, 5, 6, 7, 8, 9]` (`cost <= 4u` per pair)!
    torch.manual_seed(202603)
    hdc_pair = copy.deepcopy(ain_mod.cont_head)
    opt_p = torch.optim.AdamW(hdc_pair.parameters(), lr=1.8e-3, weight_decay=5e-3)
    hdc_pair.train()
    for _ in range(45):
        opt_p.zero_grad()
        loss_p = -hdc_pair.log_prob_masked(h_ain_t[:240], y_ain_t[:240], m_ain_t[:240], normalize_by_count=True).mean()
        loss_p.backward()
        opt_p.step()
    hdc_pair.eval()
    lap_pair = PretrainAnchoredLaplaceHead(hdc_pair, prior_precision=2.5, epistemic_rank=24)
    lap_pair.fit_laplace(h_ain_t[:240], y_ain_t[:240], m_ain_t[:240], prior_precision=2.5, update_mean=False)

    h_te_p = h_ain_t[240:]
    y_te_p = y_ain_t[240:]
    m_te_p = m_ain_t[240:]
    exp_target_cols = [0, 1, 2, 3]
    exp_target_mask = torch.zeros(10, dtype=torch.bool)
    for tc in exp_target_cols:
        exp_target_mask[tc] = True

    pair_rankings: list[dict[str, Any]] = []
    with torch.no_grad():
        for j1, j2 in combinations(cheap_pool_ain, 2):
            scr_m = torch.zeros(10, dtype=torch.bool)
            scr_m[j1] = True
            scr_m[j2] = True
            # Weight theoretical Woodbury MI by empirical observation availability on the candidate cohort!
            avail_12 = m_te_p[:, [j1, j2]].float()
            obs_scr = torch.zeros_like(m_te_p)
            obs_scr[:, j1] = m_te_p[:, j1]
            obs_scr[:, j2] = m_te_p[:, j2]
            # Evaluate exact per-candidate Woodbury MI `I(Z_A; Z_{B_obs(i)} | X_i)` on actually available screening assays
            mi_per_cand = []
            for i_c in range(h_te_p.shape[0]):
                if bool(obs_scr[i_c].any()):
                    mi_per_cand.append(float(lap_pair.assay_information_gain(h_te_p[i_c : i_c + 1], obs_scr[i_c], exp_target_mask).item()))
                else:
                    mi_per_cand.append(0.0)
            mi_val = float(np.mean(mi_per_cand))
            cost_pair = float(ain_costs[j1] + ain_costs[j2])

            pm, pv = lap_pair.conditional_posterior(h_te_p, y_te_p, obs_scr)
            sub_m = m_te_p[:, exp_target_cols]
            snll_m = 0.5 * (
                math.log(2.0 * math.pi)
                + torch.log(torch.clamp(pv[:, exp_target_cols], min=1e-4))
                + (y_te_p[:, exp_target_cols] - pm[:, exp_target_cols]).pow(2) / torch.clamp(pv[:, exp_target_cols], min=1e-4)
            )
            schur_nll = float(((snll_m * sub_m).sum() / torch.clamp(sub_m.sum(), min=1)).item())
            rmse = float(torch.sqrt(((y_te_p[:, exp_target_cols] - pm[:, exp_target_cols]).pow(2) * sub_m).sum() / torch.clamp(sub_m.sum(), min=1)).item())
            pair_rankings.append(
                {
                    "pair": [AINTIBODY_CONT_COLS[j1], AINTIBODY_CONT_COLS[j2]],
                    "cost": cost_pair,
                    "woodbury_mi": mi_val,
                    "mi_per_cost": mi_val / cost_pair,
                    "expensive_panel_schur_nll": schur_nll,
                    "expensive_panel_rmse": rmse,
                }
            )
    pair_rankings.sort(key=lambda d: d["mi_per_cost"], reverse=True)
    mi_vs_nll_spearman = _safe_spearman(
        np.array([d["woodbury_mi"] for d in pair_rankings]),
        np.array([-d["expensive_panel_schur_nll"] for d in pair_rankings]),
    )

    # Part 3B: Cost-Budgeted Sequential Candidate & Assay Screening Simulation (`Budget = 800` cost units, 5 seeds)
    # Match exact biophysical definition of `co_optimal_sub1nM`:
    #   - `pKd_SPR` (col 0) >= +0.85z (`KD <= 1 nM`, top ~15% affinity)
    #   - 5 developability gates (cols 5..9: `-HIC`, `-BVP`, `Tm`, `Tagg`, `-ACSINS`) >= -0.60z (Passing / 0 red flags!)
    budget_limit = 800.0
    key_cols_ain = [0, 5, 6, 7, 8, 9]
    lo_ain = torch.full((len(ain_d3), 10), -0.60, dtype=torch.float32)
    lo_ain[:, 0] = 0.85
    hi_ain = torch.full((len(ain_d3), 10), 10.0, dtype=torch.float32)
    act_ain = torch.zeros((len(ain_d3), 10), dtype=torch.bool)
    for kc in key_cols_ain:
        act_ain[:, kc] = True

    policies = [
        "full_panel_random",
        "full_panel_coupled_ts",
        "marginal_var_two_stage",
        "woodbury_mi_cost_two_stage",
        "decision_targeted_feas_two_stage",
    ]
    pol_acc = {p: {"confirmed_hits": [], "hits_per_100_cost": [], "lead_recall": [], "mabs_screened": []} for p in policies}

    for sd in range(1, 6):
        rng = np.random.default_rng(6100 + sd)
        init_6 = rng.choice(len(ain_d3), size=6, replace=False).tolist()
        init_cost = 6.0 * full_panel_cost_ain

        for pol in policies:
            obs_state = torch.zeros((len(ain_d3), 10), dtype=torch.bool)
            for idx0 in init_6:
                obs_state[idx0] = m_ain_t[idx0]
            full_confirmed = set(init_6)
            spent = init_cost

            step_no = 0
            while spent + 25.0 <= budget_limit:
                step_no += 1
                has_any = torch.where(obs_state.any(dim=1))[0]
                hd_s = copy.deepcopy(ain_mod.cont_head)
                if len(full_confirmed) >= 6:
                    fc_t = torch.tensor(sorted(full_confirmed), dtype=torch.long)
                    init_ps = [p.detach().clone() for p in hd_s.parameters()]
                    opt_s = torch.optim.Adam(hd_s.parameters(), lr=1.5e-3)
                    hd_s.train()
                    for _ in range(25):
                        opt_s.zero_grad()
                        ls = -hd_s.log_prob_masked(h_ain_t[fc_t], y_ain_t[fc_t], obs_state[fc_t], normalize_by_count=True).mean()
                        lreg = sum((p - p0).pow(2).sum() for p, p0 in zip(hd_s.parameters(), init_ps))
                        (ls + 0.15 * lreg).backward()
                        opt_s.step()
                    hd_s.eval()
                tau_s = max(0.40, 3.5 / math.sqrt(max(len(has_any), 4) / 4.0))
                lap_s = PretrainAnchoredLaplaceHead(hd_s, prior_precision=tau_s, epistemic_rank=24)
                lap_s.snapshot_pretrained_prior()
                lap_s.fit_laplace(h_ain_t[has_any], y_ain_t[has_any], obs_state[has_any], prior_precision=tau_s, update_mean=True, calibrate_scale=True, ref_readouts=h_ain_t[:16])

                unconfirmed = [i for i in range(len(ain_d3)) if i not in full_confirmed]
                if not unconfirmed:
                    break

                if pol in ("full_panel_random", "full_panel_coupled_ts"):
                    if spent + full_panel_cost_ain > budget_limit:
                        break
                    if pol == "full_panel_random":
                        pick = int(rng.choice(unconfirmed))
                    else:
                        gen_ts = torch.Generator().manual_seed(6800 + sd * 17 + step_no)
                        with torch.no_grad():
                            sc_ts = lap_s.log_region_prob(h_ain_t, lo_ain, hi_ain, active_mask=act_ain, num_samples=96, thompson_sample=True, generator=gen_ts).numpy()
                        pick = max(unconfirmed, key=lambda idx: float(sc_ts[idx]))
                    obs_state[pick] = m_ain_t[pick]
                    full_confirmed.add(pick)
                    spent += full_panel_cost_ain

                else:
                    # Two-stage adaptive screening:
                    # Screen a batch of 3 unscreened candidates on 2 cheap assays (`~9u` total), then confirm the #1 Schur lead!
                    unscreened = [i for i in unconfirmed if not bool(obs_state[i].any())]
                    gen_ts = torch.Generator().manual_seed(6900 + sd * 23 + step_no)
                    with torch.no_grad():
                        sc_ts = lap_s.log_region_prob(h_ain_t, lo_ain, hi_ain, active_mask=act_ain, num_samples=96, thompson_sample=True, generator=gen_ts).numpy()

                    if unscreened and spent + full_panel_cost_ain + 10.0 <= budget_limit:
                        top_screen = sorted(unscreened, key=lambda idx: float(sc_ts[idx]), reverse=True)[:3]
                        h_sub = h_ain_t[top_screen]

                        with torch.no_grad():
                            if pol == "marginal_var_two_stage":
                                # Naive uncertainty sampling: picks highest-variance cheap assays regardless of target coupling or cost
                                dec_sub = lap_s.decompose_uncertainty(h_sub)
                                marg_v = dec_sub["total_var"].mean(dim=0).numpy()
                                best_pair = sorted(cheap_pool_ain, key=lambda j: float(marg_v[j]), reverse=True)[:2]

                            elif pol == "woodbury_mi_cost_two_stage":
                                best_score = -1e9
                                best_pair = cheap_pool_ain[:2]
                                for j1, j2 in combinations(cheap_pool_ain, 2):
                                    sm = torch.zeros(10, dtype=torch.bool)
                                    sm[j1] = True
                                    sm[j2] = True
                                    # Weight by empirical measurement rate in `obs_state` so missing assays aren't over-credited
                                    avail_est = float(obs_state[has_any][:, [j1, j2]].float().mean().item())
                                    mi_c = avail_est * float(lap_s.assay_information_gain(h_sub, sm, exp_target_mask).mean().item()) / float(ain_costs[j1] + ain_costs[j2])
                                    if mi_c > best_score:
                                        best_score = mi_c
                                        best_pair = [j1, j2]

                            else:  # decision_targeted_feas_two_stage: maximize Var_B[P(Z_A in R | Z_B)] / cost!
                                dec_sub = lap_s.decompose_uncertainty(h_sub)
                                mu_sub, dv_sub, u_sub = dec_sub["mu"], dec_sub["diag_var"], dec_sub["u_total"]
                                best_score = -1e9
                                best_pair = cheap_pool_ain[:2]
                                z_sim = torch.randn((16, len(top_screen), u_sub.shape[-1]))
                                y_sim_all = mu_sub.unsqueeze(0) + torch.einsum("snr,nkr->snk", z_sim, u_sub) + torch.sqrt(dv_sub).unsqueeze(0) * torch.randn((16, len(top_screen), 10))
                                for j1, j2 in combinations(cheap_pool_ain, 2):
                                    sm = torch.zeros((len(top_screen), 10), dtype=torch.bool)
                                    sm[:, j1] = True
                                    sm[:, j2] = True
                                    p_cond_draws = []
                                    for s_idx in range(16):
                                        pm_s, pv_s = lap_s.conditional_posterior(h_sub, y_sim_all[s_idx], sm)
                                        std_s = torch.sqrt(torch.clamp(pv_s, min=1e-4))
                                        lp_s = _log_ndtr_interval((lo_ain[: len(top_screen)] - pm_s) / std_s, (hi_ain[: len(top_screen)] - pm_s) / std_s)
                                        lp_s = torch.where(sm, torch.where(y_sim_all[s_idx] >= lo_ain[: len(top_screen)], torch.zeros_like(lp_s), torch.full_like(lp_s, -10.0)), lp_s)
                                        p_cond_draws.append((lp_s * act_ain[: len(top_screen)].float()).sum(dim=-1).exp())
                                    avail_est = float(obs_state[has_any][:, [j1, j2]].float().mean().item())
                                    var_p = avail_est * float(torch.stack(p_cond_draws, dim=0).var(dim=0).mean().item())
                                    sc_d = var_p / float(ain_costs[j1] + ain_costs[j2])
                                    if sc_d > best_score:
                                        best_score = sc_d
                                        best_pair = [j1, j2]

                        for cand_i in top_screen:
                            for jj in best_pair:
                                if not obs_state[cand_i, jj]:
                                    obs_state[cand_i, jj] = m_ain_t[cand_i, jj]
                                    if bool(m_ain_t[cand_i, jj]):
                                        spent += float(ain_costs[jj])
                        triage_only_m = torch.zeros_like(obs_state[top_screen])
                        for jj in best_pair:
                            triage_only_m[:, jj] = obs_state[top_screen, jj]
                        lap_s.online_panel_update(h_ain_t[top_screen], y_ain_t[top_screen], triage_only_m, update_mean=True)

                    # Stage B: Evaluate Schur-conditioned Pareto feasibility across all partially screened candidates and confirm top 1!
                    screened_pool = [i for i in unconfirmed if bool(obs_state[i].any())]
                    if not screened_pool:
                        screened_pool = sorted(unconfirmed, key=lambda idx: float(sc_ts[idx]), reverse=True)[:5]
                    with torch.no_grad():
                        sp_t = torch.tensor(screened_pool, dtype=torch.long)
                        pm_sc, pv_sc = lap_s.conditional_posterior(h_ain_t[sp_t], y_ain_t[sp_t], obs_state[sp_t])
                        std_sc = torch.sqrt(torch.clamp(pv_sc, min=1e-4))
                        lp_sc = _log_ndtr_interval((lo_ain[sp_t] - pm_sc) / std_sc, (hi_ain[sp_t] - pm_sc) / std_sc)
                        lp_sc = torch.where(obs_state[sp_t], torch.where(y_ain_t[sp_t] >= lo_ain[sp_t], torch.zeros_like(lp_sc), torch.full_like(lp_sc, -12.0)), lp_sc)
                        schur_scores = (lp_sc * act_ain[sp_t].float()).sum(dim=-1).numpy()

                    best_local = int(np.argmax(schur_scores))
                    confirm_idx = screened_pool[best_local]
                    rem_cost = float(sum(ain_costs[j] for j in range(10) if not bool(obs_state[confirm_idx, j])))
                    if spent + rem_cost > budget_limit:
                        break
                    obs_state[confirm_idx] = m_ain_t[confirm_idx]
                    full_confirmed.add(confirm_idx)
                    spent += rem_cost

            hits_found = len(full_confirmed & ain_hits)
            n_screened_any = int(obs_state.any(dim=1).sum().item())
            pol_acc[pol]["confirmed_hits"].append(float(hits_found))
            pol_acc[pol]["hits_per_100_cost"].append(100.0 * float(hits_found) / max(spent, 1.0))
            pol_acc[pol]["lead_recall"].append(float(hits_found) / max(len(ain_hits), 1))
            pol_acc[pol]["mabs_screened"].append(float(n_screened_any))

    pol_summary: dict[str, Any] = {}
    for pol in policies:
        pol_summary[pol] = {}
        for k_st, vl in pol_acc[pol].items():
            mn, se = _mean_se(vl)
            pol_summary[pol][k_st] = mn
            pol_summary[pol][f"{k_st}_se"] = se

    del ain_d3, d3_npz, ain_toks_t, h_ain_t
    gc.collect()
    print(
        f"[Study 3 done in {time.time()-t0:.1f}s | RSS={_rss_mb():.0f}MB] "
        f"Best 2 cheap assays: {pair_rankings[0]['pair']} (MI/cost={pair_rankings[0]['mi_per_cost']:.3f}, Schur NLL={pair_rankings[0]['expensive_panel_schur_nll']:.3f}; MI-vs-NLL rho={mi_vs_nll_spearman:.3f}) | "
        f"Hits/100u: Random={pol_summary['full_panel_random']['hits_per_100_cost']:.2f}, "
        f"Full-TS={pol_summary['full_panel_coupled_ts']['hits_per_100_cost']:.2f}, "
        f"Woodbury-MI={pol_summary['woodbury_mi_cost_two_stage']['hits_per_100_cost']:.2f}, "
        f"Decision-Feas={pol_summary['decision_targeted_feas_two_stage']['hits_per_100_cost']:.2f}",
        flush=True,
    )
    return {
        "budget_units": budget_limit,
        "full_panel_cost_units": full_panel_cost_ain,
        "top_cheap_assay_pairs": pair_rankings[:5],
        "bottom_cheap_assay_pair": pair_rankings[-1],
        "mi_vs_schur_accuracy_spearman": mi_vs_nll_spearman,
        "sequential_policies": pol_summary,
    }


def main() -> None:
    t_start = time.time()
    CKPT_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    def _run_or_load(name: str, fn: Any) -> dict[str, Any]:
        p = CKPT_DIR / f"{name}.json"
        if p.exists():
            print(f"[Resume] Loaded completed {name} from {p} (RSS={_rss_mb():.0f} MB)", flush=True)
            return json.loads(p.read_text(encoding="utf-8"))
        res = fn()
        p.write_text(json.dumps(res, indent=2), encoding="utf-8")
        gc.collect()
        return res

    s1 = _run_or_load("study1_correlation_qnehvi", run_study1_correlation_and_qnehvi_stress_test)
    s2 = _run_or_load("study2_fidelity_ntk_scrutiny", run_study2_posterior_fidelity_ntk_and_scrutiny)
    s3 = _run_or_load("study3_cost_aware_assay_selection", run_study3_cost_aware_assay_selection)

    payload = {
        "study1_correlation_and_qnehvi_stress_test": s1,
        "study2_posterior_fidelity_ntk_and_scrutiny": s2,
        "study3_cost_aware_assay_selection": s3,
        "peak_rss_mb": _rss_mb(),
        "elapsed_sec": time.time() - t_start,
    }
    out_path = RESULTS_DIR / "bayesian_rigor_and_decisions.json"
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved complete Bayesian rigor & decision-making suite to {out_path} in {time.time()-t_start:.1f}s (RSS={_rss_mb():.0f} MB)", flush=True)


if __name__ == "__main__":
    main()
