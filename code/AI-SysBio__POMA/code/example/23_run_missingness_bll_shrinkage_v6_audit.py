#!/usr/bin/env python3
"""Targeted ICML / arXiv Strengthening Suite (Experiments A, B, C, D + V47 Certificates).

Directly addresses the four highest-priority remaining scientific questions:
  - Exp A: Stress-testing Bayesian experimental discovery under realistic missingness
           (Complete, MCAR, MAR-Expensive, MAR-CheapGate, MNAR-Unfavorable) on the
           fully-characterized 354-mAb AIntibody ground-truth pool (observable yield,
           true-outcome yield, complete-information oracle regret, calibration & V47 certs).
  - Exp B: Matched native Bayesian Last-Layer (BLL) & MC-Dropout baselines from
           Herrera-Rocha et al. (2026) (`sPCA + BLL`, `One-Hot + BLL`, `sPCA + MCD`) on
           all 27 MTLMPO-2026 protein datasets — full Calibration-Accuracy-Decision-Compute
           Pareto stratified by N, K, and |rho|.
  - Exp C: Why covariance sometimes hurts unseen-lineage decisions (5-axis diagnostic
           stratification + 3-way counterfactual attribution) and zero-leakage
           validation-fitted Adaptive Covariance Shrinkage
           `Sigma_lam(x) = (1 - lam(x)) diag Sigma(x) + lam(x) Sigma(x)`.
  - Exp D: Structure-Adaptive Generation (V6) across real frozen AbLang2-Paired + POMA
           energies (`L=4` [256], `L=6` [729], live non-enumerable `L=8` [6,561]),
           controlled `(L, A, r, alpha_3+)` fallback sweep (up to `4^10 = 1,048,576` states),
           strictly validation-selected ProteinGuide vs untuned V40/V6 on 3 wet-lab FLAb
           cohorts, and V47 decision-local post-selection certificate audit.

RAM-safe single-core execution (`OMP_NUM_THREADS=1 MKL_NUM_THREADS=1`) with per-experiment
JSON checkpoints so any stage can resume cleanly without repeating work.
"""

from __future__ import annotations

import copy
import gc
import glob
import importlib.util
import json
import math
import os
import resource
import sys
import time
from itertools import combinations, product
from pathlib import Path
from typing import Any

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np
import pandas as pd
from scipy.stats import binomtest, norm as sp_norm, spearmanr, wilcoxon
from sklearn.cross_decomposition import PLSRegression
from sklearn.decomposition import TruncatedSVD
from sklearn.linear_model import RidgeCV
import torch
import torch.nn as nn
import torch.nn.functional as F

torch.set_num_threads(1)

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import EMBEDDINGS_DIR, PROCESSED_DATA_DIR, RAW_DATA_DIR, RESULTS_DIR
from poma.data.aintibody_abrank import (
    AINTIBODY_CONT_COLS,
    curate_aintibody_multimodal,
)
from poma.data.antibodies import compute_sequence_liabilities_and_biophysics
from poma.models.architecture import POMAModel
from poma.models.heads import (
    AdaptiveCovarianceShrinkage,
    LowRankMVNDensityHead,
    PretrainAnchoredLaplaceHead,
    _log_ndtr_interval,
    apply_covariance_shrinkage,
    v47_decision_local_certificate,
)
from poma.models.logica_poma import (
    v43_three_landmark_epistasis_recovery,
    v6_structure_adaptive_proposal_and_mh,
)

CKPT_DIR = Path(
    os.environ.get(
        "POMA_STRESS_CKPT_DIR",
        str(REPO_ROOT / "checkpoints" / "missingness_bll_shrinkage"),
    )
)
CKPT_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON = RESULTS_DIR / "icml_missingness_bll_shrinkage_v6.json"
MTLMPO_DATA_DIR = RAW_DATA_DIR / "mtlmpo_2026" / "cleaned_data"
AA20 = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_IDX = {a: i for i, a in enumerate(AA20)}


def _rss_mb() -> float:
    return float(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss) / 1024.0


def _mean_se(vals: list[float] | np.ndarray) -> tuple[float, float]:
    arr = np.asarray(vals, dtype=np.float64)
    arr = arr[np.isfinite(arr)]
    if len(arr) == 0:
        return 0.0, 0.0
    if len(arr) == 1:
        return float(arr[0]), 0.0
    return float(np.mean(arr)), float(np.std(arr, ddof=1) / math.sqrt(len(arr)))


def _safe_spearman(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    m = np.isfinite(y_true) & np.isfinite(y_pred)
    if int(m.sum()) < 4:
        return 0.0
    a, b = y_true[m], y_pred[m]
    if np.std(a) < 1e-10 or np.std(b) < 1e-10:
        return 0.0
    r = spearmanr(a, b).statistic
    return float(r) if np.isfinite(r) else 0.0


def _paired_wilcoxon_and_ci(diffs: np.ndarray, seed: int = 2026) -> dict[str, Any]:
    d = np.asarray(diffs, dtype=np.float64)
    d = d[np.isfinite(d)]
    n = len(d)
    if n == 0:
        return {"n": 0, "mean_diff": 0.0, "se_diff": 0.0, "ci95": [0.0, 0.0], "wilcoxon_p": 1.0, "wins": 0, "ties": 0, "losses": 0}
    mn, se = _mean_se(d)
    rng = np.random.default_rng(seed)
    boots = np.array([float(np.mean(rng.choice(d, size=n, replace=True))) for _ in range(2000)], dtype=np.float64)
    ci_lo, ci_hi = float(np.quantile(boots, 0.025)), float(np.quantile(boots, 0.975))
    wins = int(np.sum(d > 1e-12))
    losses = int(np.sum(d < -1e-12))
    ties = int(n - wins - losses)
    nz = d[np.abs(d) > 1e-12]
    if len(nz) >= 2:
        try:
            pval = float(wilcoxon(nz, alternative="two-sided").pvalue)
        except Exception:
            pval = 1.0
    else:
        pval = 1.0
    return {
        "n": int(n),
        "mean_diff": mn,
        "se_diff": se,
        "ci95": [ci_lo, ci_hi],
        "wilcoxon_p": pval,
        "wins": wins,
        "ties": ties,
        "losses": losses,
    }


def _load_script_module(script_name: str, mod_name: str):
    path = REPO_ROOT / "scripts" / script_name
    spec = importlib.util.spec_from_file_location(mod_name, str(path))
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _save_ckpt(name: str, obj: dict[str, Any]) -> None:
    p = CKPT_DIR / f"{name}.json"
    p.write_text(json.dumps(obj, indent=2), encoding="utf-8")


def _load_ckpt(name: str) -> dict[str, Any] | None:
    p = CKPT_DIR / f"{name}.json"
    if p.exists():
        return json.loads(p.read_text(encoding="utf-8"))
    return None


def _fast_gaussian_box_probs(
    mu: np.ndarray,
    cov: np.ndarray,
    lo: np.ndarray,
    hi: np.ndarray,
    key_cols: list[int],
    n_mc: int = 512,
    seed: int = 2026,
) -> np.ndarray:
    """Exact Monte Carlo multivariate Gaussian box probabilities on `key_cols`."""
    n = len(mu)
    k = len(key_cols)
    rng = np.random.default_rng(seed)
    z_base = rng.standard_normal((n_mc // 2, k))
    z_mc = np.concatenate([z_base, -z_base], axis=0)  # antithetic variance reduction
    probs = np.zeros(n, dtype=np.float64)
    lo_k = lo[key_cols] if lo.ndim == 1 else None
    hi_k = hi[key_cols] if hi.ndim == 1 else None
    for i in range(n):
        c_sub = cov[i][np.ix_(key_cols, key_cols)]
        c_sub = 0.5 * (c_sub + c_sub.T) + 1e-6 * np.eye(k)
        try:
            L = np.linalg.cholesky(c_sub)
        except np.linalg.LinAlgError:
            vals, vecs = np.linalg.eigh(c_sub)
            L = vecs @ np.diag(np.sqrt(np.maximum(vals, 1e-6)))
        draws = mu[i, key_cols][None, :] + z_mc @ L.T
        lk = lo_k if lo_k is not None else lo[i, key_cols]
        hk = hi_k if hi_k is not None else hi[i, key_cols]
        probs[i] = float(np.mean(np.all((draws >= lk[None, :]) & (draws <= hk[None, :]), axis=1)))
    return probs


def _joint_mvn_nll_masked(y: np.ndarray, obs: np.ndarray, mu: np.ndarray, cov: np.ndarray) -> float:
    vals = []
    for i in range(len(y)):
        idx = np.where(obs[i])[0]
        if len(idx) == 0:
            continue
        ci = cov[i][np.ix_(idx, idx)]
        ci = 0.5 * (ci + ci.T) + 1e-4 * np.eye(len(idx))
        diff = y[i, idx] - mu[i, idx]
        sgn, ld = np.linalg.slogdet(ci)
        if sgn <= 0:
            continue
        q = float(diff @ np.linalg.solve(ci, diff))
        vals.append(min(0.5 * (q + float(ld) + len(idx) * math.log(2.0 * math.pi)) / len(idx), 15.0))
    return float(np.mean(vals)) if vals else 0.0


def _schur_conditional_nll_and_box(
    y: np.ndarray,
    obs: np.ndarray,
    mu: np.ndarray,
    cov: np.ndarray,
    cond_cols: list[int],
    targ_cols: list[int],
    lo: np.ndarray | None = None,
    hi: np.ndarray | None = None,
    key_cols: list[int] | None = None,
    n_mc: int = 256,
    seed: int = 4100,
) -> tuple[float, float, np.ndarray | None]:
    """Exact Schur conditional NLL, conditional Spearman, and optional conditional box probabilities."""
    n = len(y)
    cnlls = []
    preds_all: dict[int, list[float]] = {j: [] for j in targ_cols}
    trues_all: dict[int, list[float]] = {j: [] for j in targ_cols}
    p_cond_box = np.zeros(n, dtype=np.float64) if (lo is not None and hi is not None and key_cols is not None) else None
    rng = np.random.default_rng(seed)

    for i in range(n):
        ob_c = [j for j in cond_cols if obs[i, j]]
        ob_t = [j for j in targ_cols if obs[i, j]]
        ci = 0.5 * (cov[i] + cov[i].T) + 1e-5 * np.eye(cov.shape[-1])
        if ob_c:
            s_cc = 0.5 * (ci[np.ix_(ob_c, ob_c)] + ci[np.ix_(ob_c, ob_c)].T) + 1e-4 * np.eye(len(ob_c))
            s_ac = ci[:, ob_c]
            sol = np.linalg.solve(s_cc, y[i, ob_c] - mu[i, ob_c])
            mu_post = mu[i] + s_ac @ sol
            cov_post = ci - s_ac @ np.linalg.solve(s_cc, s_ac.T)
            cov_post = 0.5 * (cov_post + cov_post.T) + 1e-5 * np.eye(cov.shape[-1])
        else:
            mu_post = mu[i]
            cov_post = ci

        if ob_t:
            st = cov_post[np.ix_(ob_t, ob_t)]
            st = 0.5 * (st + st.T) + 1e-4 * np.eye(len(ob_t))
            dt = y[i, ob_t] - mu_post[ob_t]
            sgn, ld = np.linalg.slogdet(st)
            if sgn > 0:
                cnlls.append(min(0.5 * (float(dt @ np.linalg.solve(st, dt)) + float(ld) + len(ob_t) * math.log(2.0 * math.pi)) / len(ob_t), 15.0))
            for idx_j, col_j in enumerate(ob_t):
                preds_all[col_j].append(float(mu_post[col_j]))
                trues_all[col_j].append(float(y[i, col_j]))

        if p_cond_box is not None and lo is not None and hi is not None and key_cols is not None:
            # Observed conditioning gates checked deterministically; unobserved key gates integrated via Schur posterior!
            failed = False
            unobs_k = []
            for kc in key_cols:
                lk = float(lo[kc]) if lo.ndim == 1 else float(lo[i, kc])
                hk = float(hi[kc]) if hi.ndim == 1 else float(hi[i, kc])
                if kc in ob_c:
                    if float(y[i, kc]) < lk or float(y[i, kc]) > hk:
                        failed = True
                        break
                else:
                    unobs_k.append(kc)
            if failed:
                p_cond_box[i] = 0.0
            elif not unobs_k:
                p_cond_box[i] = 1.0
            else:
                k_u = len(unobs_k)
                c_u = cov_post[np.ix_(unobs_k, unobs_k)]
                c_u = 0.5 * (c_u + c_u.T) + 1e-5 * np.eye(k_u)
                try:
                    L_u = np.linalg.cholesky(c_u)
                except np.linalg.LinAlgError:
                    vals, vecs = np.linalg.eigh(c_u)
                    L_u = vecs @ np.diag(np.sqrt(np.maximum(vals, 1e-5)))
                zb = rng.standard_normal((n_mc // 2, k_u))
                zm = np.concatenate([zb, -zb], axis=0)
                draws = mu_post[unobs_k][None, :] + zm @ L_u.T
                lk_u = np.array([float(lo[c]) if lo.ndim == 1 else float(lo[i, c]) for c in unobs_k])
                hk_u = np.array([float(hi[c]) if hi.ndim == 1 else float(hi[i, c]) for c in unobs_k])
                p_cond_box[i] = float(np.mean(np.all((draws >= lk_u[None, :]) & (draws <= hk_u[None, :]), axis=1)))

    rhos = [_safe_spearman(np.asarray(trues_all[c]), np.asarray(preds_all[c])) for c in targ_cols if len(trues_all[c]) >= 5]
    return float(np.mean(cnlls)) if cnlls else 0.0, float(np.mean(rhos)) if rhos else 0.0, p_cond_box


def _binary_ece(probs: np.ndarray, labels: np.ndarray, n_bins: int = 8) -> float:
    p = np.clip(np.asarray(probs, dtype=np.float64), 0.0, 1.0)
    y = np.asarray(labels, dtype=np.float64)
    edges = np.linspace(0.0, 1.0, n_bins + 1)
    ece = 0.0
    n = max(len(p), 1)
    for b in range(n_bins):
        if b == n_bins - 1:
            m = (p >= edges[b]) & (p <= edges[b + 1])
        else:
            m = (p >= edges[b]) & (p < edges[b + 1])
        if np.any(m):
            ece += (float(np.sum(m)) / n) * abs(float(np.mean(p[m])) - float(np.mean(y[m])))
    return float(ece)


# ==============================================================================
# EXPERIMENT A (PRIORITY 1): STRESS-TEST BAYESIAN DISCOVERY UNDER MISSINGNESS
# ==============================================================================


def exp_a_missingness_stress_test() -> dict[str, Any]:
    cached = _load_ckpt("exp_a_missingness")
    if cached is not None:
        print("[Exp A] Loaded cached result from checkpoint.", flush=True)
        return cached

    t0 = time.time()
    print("[Exp A] Stress-testing Bayesian discovery under 5 missingness mechanisms (354 complete AIntibody mAbs)...", flush=True)
    m20 = _load_script_module("20_run_decision_evsi_mh_and_multiprotein.py", "m20_a")
    RepresentationTunedMOGP = m20.RepresentationTunedMOGP

    ain_d3 = curate_aintibody_multimodal()["d3_multimodal"]
    ain_raw = ain_d3[AINTIBODY_CONT_COLS].to_numpy(dtype=np.float64)
    ain_obs_raw = np.isfinite(ain_raw)
    ain_z_full = np.zeros_like(ain_raw, dtype=np.float32)
    for j in range(10):
        v = ain_raw[ain_obs_raw[:, j], j]
        ain_z_full[:, j] = np.where(ain_obs_raw[:, j], (ain_raw[:, j] - v.mean()) / max(float(v.std()), 1e-5), 0.0).astype(np.float32)

    key_cols = [0, 5, 6, 7, 8, 9]
    cheap_pool = [5, 6, 7, 8, 9]
    keep_ain = np.where(ain_obs_raw[:, key_cols].all(axis=1))[0]
    y_true_np = ain_z_full[keep_ain].astype(np.float64)
    y_true_t = torch.tensor(ain_z_full[keep_ain], dtype=torch.float32)
    m_complete = ain_obs_raw[keep_ain].copy()
    true_hits = set(np.where(ain_d3["co_optimal_sub1nM"].fillna(False).to_numpy(dtype=bool)[keep_ain])[0].tolist())
    n_cands, k_dim = y_true_np.shape
    assert n_cands == 354 and len(true_hits) == 21

    assay_costs = np.array([10.0, 10.0, 4.0, 4.0, 1.0, 2.0, 2.0, 2.0, 2.0, 2.0], dtype=np.float64)
    confirm_panel = np.zeros(k_dim, dtype=bool)
    confirm_panel[key_cols] = True
    full_cost = float(assay_costs[confirm_panel].sum())  # 20.0u
    budget_limit = 440.0
    k_init = 6

    d3_npz = np.load(EMBEDDINGS_DIR / "aintibody_d3_ablang2.npz", allow_pickle=True)
    ain_prm = np.load(EMBEDDINGS_DIR / "aintibody_prompt_embeddings.npz", allow_pickle=True)["prompt_vecs"][:10].astype(np.float32)
    x_emb = d3_npz["emb_1920"].astype(np.float32)[keep_ain]
    toks_t = torch.tensor(x_emb.reshape(n_cands, 4, 480), dtype=torch.float32)
    prm_t = torch.tensor(ain_prm, dtype=torch.float32)

    # Identical sequence-prior pretraining as Script 20 Exp 1A (zero wet-lab label leakage!)
    torch.manual_seed(2026)
    mod = POMAModel(bio_dim=480, prompt_dim=prm_t.shape[-1], hidden_dim=192, continuous_family="low_rank_mvn", covariance_rank=6, use_language=True, use_cross_assay_attn=True, dropout=0.12)
    mod.contextualizer.bio_std.fit_tensor(toks_t, freeze=True)
    mod.contextualizer.prompt_std.fit_tensor(prm_t, freeze=True)
    vhs_a = ain_d3["vh_clean"].astype(str).iloc[keep_ain].tolist()
    vls_a = ain_d3["vl_clean"].astype(str).iloc[keep_ain].tolist()
    pll_a = d3_npz["pll"][keep_ain]
    seq_prior = np.array(
        [
            [
                float(pll_a[i]), float(pll_a[i]), 0.0, 0.0, 0.0,
                -compute_sequence_liabilities_and_biophysics(h, l)["seq_gravy_hydrophobicity"],
                -compute_sequence_liabilities_and_biophysics(h, l)["liability_total_burden"] / 3.0,
                0.0, 0.0,
                -abs(compute_sequence_liabilities_and_biophysics(h, l)["seq_net_charge_ph74"] - 2.0) / 5.0,
            ]
            for i, (h, l) in enumerate(zip(vhs_a, vls_a))
        ],
        dtype=np.float32,
    )
    seq_prior = (seq_prior - seq_prior.mean(0, keepdims=True)) / np.maximum(seq_prior.std(0, keepdims=True), 1e-4)
    prior_obs = torch.zeros((n_cands, 10), dtype=torch.bool)
    for col_p in (0, 1, 5, 6, 9):
        prior_obs[:, col_p] = True
    with torch.no_grad():
        mod.cont_head.net[3].weight[2:].mul_(0.15)
        mod.cont_head.net[3].bias[2:].zero_()
    opt_a = torch.optim.AdamW(mod.parameters(), lr=1.0e-3, weight_decay=5e-3)
    mod.train()
    for _ in range(30):
        opt_a.zero_grad()
        hm = mod.encode_multiproperty_readout(toks_t, prm_t)
        (-mod.cont_head.log_prob_masked(hm, torch.tensor(seq_prior), obs_mask=prior_obs, normalize_by_count=True).mean()).backward()
        opt_a.step()
    mod.eval()
    with torch.no_grad():
        mod.cont_head.net[3].weight[2:].mul_(0.20)
        mod.cont_head.net[3].bias[2:].zero_()
        h_all = mod.encode_multiproperty_readout(toks_t, prm_t)
    base_head = copy.deepcopy(mod.cont_head)

    lo_box = torch.full((n_cands, k_dim), -0.60, dtype=torch.float32)
    lo_box[:, 0] = 0.85
    hi_box = torch.full((n_cands, k_dim), 10.0, dtype=torch.float32)
    lo_np = lo_box.numpy()
    hi_np = hi_box.numpy()
    act_mask = torch.zeros((n_cands, k_dim), dtype=torch.bool)
    act_mask[:, key_cols] = True

    cheap_probes: list[tuple[list[int], float]] = [([j], float(assay_costs[j])) for j in cheap_pool]
    pair_cands = sorted(
        [(float(assay_costs[j1] + assay_costs[j2]), [j1, j2]) for j1, j2 in combinations(cheap_pool, 2) if float(assay_costs[j1] + assay_costs[j2]) <= 4.0],
        key=lambda x: x[0],
    )
    for c12, pair_cols in pair_cands[:3]:
        cheap_probes.append((pair_cols, c12))

    # Build 5 realistic missingness masks deterministically per seed
    def _build_missing_mask(mechanism: str, seed_i: int) -> np.ndarray:
        rng_m = np.random.default_rng(9100 + seed_i * 53)
        m = m_complete.copy()
        if mechanism == "complete_ref":
            return m
        elif mechanism == "mcar_35pct":
            drop = rng_m.random((n_cands, k_dim)) < 0.35
            m &= ~drop
        elif mechanism == "mar_expensive_50pct":
            # Expensive SPR/KinExA/kinetics missing on 50%; cheap assays 95% present
            drop_exp = rng_m.random(n_cands) < 0.50
            m[drop_exp, 0] = False
            m[drop_exp, 1] = False
            drop_ch = rng_m.random((n_cands, len(cheap_pool))) < 0.05
            for ci, col in enumerate(cheap_pool):
                m[drop_ch[:, ci], col] = False
        elif mechanism == "mar_cheap_gate":
            # Expensive SPR missing 75% when cheap HIC (5) or AC-SINS (9) is below median (mimicking triage gating!)
            med_hic = float(np.median(y_true_np[:, 5]))
            med_ac = float(np.median(y_true_np[:, 9]))
            poor_cheap = (y_true_np[:, 5] < med_hic) | (y_true_np[:, 9] < med_ac)
            p_drop_spr = np.where(poor_cheap, 0.75, 0.10)
            drop_spr = rng_m.random(n_cands) < p_drop_spr
            m[drop_spr, 0] = False
            drop_ch = rng_m.random((n_cands, len(cheap_pool))) < 0.05
            for ci, col in enumerate(cheap_pool):
                m[drop_ch[:, ci], col] = False
        elif mechanism == "mnar_unfavorable":
            # Outcome-dependent MNAR: unfavorable biological values missing 65%, favorable missing 10%
            for col in key_cols:
                unfav = y_true_np[:, col] < (0.20 if col == 0 else -0.25)
                p_drop = np.where(unfav, 0.65, 0.10)
                m[rng_m.random(n_cands) < p_drop, col] = False
        else:
            raise ValueError(mechanism)
        return m

    def _make_diag_head(src: LowRankMVNDensityHead) -> LowRankMVNDensityHead:
        dh = copy.deepcopy(src)
        with torch.no_grad():
            dh.net[3].weight[2:].zero_()
            dh.net[3].bias[2:].zero_()
        return dh

    def _fit_lap(obs_state: torch.Tensor, full_confirmed: set[int], diagonal_only: bool = False) -> PretrainAnchoredLaplaceHead:
        has_any = torch.where(obs_state.any(dim=1))[0]
        hd = _make_diag_head(base_head) if diagonal_only else copy.deepcopy(base_head)
        if len(full_confirmed) >= 4 and len(has_any) >= 4:
            fc_t = torch.tensor(sorted(full_confirmed), dtype=torch.long)
            fc_ok = fc_t[obs_state[fc_t].any(dim=1)]
            if len(fc_ok) >= 3:
                init_ps = [p.detach().clone() for p in hd.parameters()]
                opt = torch.optim.Adam(hd.parameters(), lr=1.5e-3)
                hd.train()
                for _ in range(20):
                    opt.zero_grad()
                    ls = -hd.log_prob_masked(h_all[fc_ok], y_true_t[fc_ok], obs_state[fc_ok], normalize_by_count=True).mean()
                    lreg = sum((p - p0).pow(2).sum() for p, p0 in zip(hd.parameters(), init_ps))
                    (ls + 0.15 * lreg).backward()
                    opt.step()
                    if diagonal_only:
                        with torch.no_grad():
                            hd.net[3].weight[2:].zero_()
                            hd.net[3].bias[2:].zero_()
                hd.eval()
        tau_s = max(0.45, 3.5 / math.sqrt(max(len(has_any), 4) / 4.0))
        lap = PretrainAnchoredLaplaceHead(hd, prior_precision=tau_s, epistemic_rank=20)
        lap.snapshot_pretrained_prior()
        if len(has_any) > 0:
            lap.fit_laplace(h_all[has_any], y_true_t[has_any], obs_state[has_any], prior_precision=tau_s, update_mean=True, calibrate_scale=True, ref_readouts=h_all[:16])
        return lap

    def _coupled_probs(lap: PretrainAnchoredLaplaceHead, idxs: list[int], obs_state: torch.Tensor) -> np.ndarray:
        sub_t = torch.tensor(idxs, dtype=torch.long)
        with torch.no_grad():
            pm, pv = lap.conditional_posterior(h_all[sub_t], y_true_t[sub_t], obs_state[sub_t])
            has_obs = obs_state[sub_t].any(dim=1)
            probs = np.zeros(len(idxs), dtype=np.float64)
            if (~has_obs).any():
                un_loc = torch.where(~has_obs)[0]
                probs[un_loc.numpy()] = lap.log_region_prob(
                    h_all[sub_t[un_loc]], lo_box[sub_t[un_loc]], hi_box[sub_t[un_loc]], active_mask=act_mask[sub_t[un_loc]], num_samples=48
                ).exp().numpy()
            if has_obs.any():
                for loc_i in torch.where(has_obs)[0].tolist():
                    gi = idxs[loc_i]
                    om_i = obs_state[gi]
                    failed = False
                    for kc in key_cols:
                        if bool(om_i[kc]) and (float(y_true_t[gi, kc]) < float(lo_box[gi, kc]) or float(y_true_t[gi, kc]) > float(hi_box[gi, kc])):
                            failed = True
                            break
                    if failed:
                        probs[loc_i] = 0.0
                    else:
                        std_i = torch.sqrt(torch.clamp(pv[loc_i], min=1e-4))
                        lp_i = _log_ndtr_interval((lo_box[gi] - pm[loc_i]) / std_i, (hi_box[gi] - pm[loc_i]) / std_i)
                        unobs_act = act_mask[gi] & (~om_i)
                        probs[loc_i] = float(torch.where(unobs_act, lp_i, torch.zeros_like(lp_i)).sum().exp().item())
            return probs

    def _eval_surrogate_cal(mu_p: np.ndarray, cov_p: np.ndarray, eval_idxs: list[int]) -> dict[str, float]:
        if len(eval_idxs) < 5:
            return {"joint_nll": 0.0, "cov95": 0.0, "box_brier": 0.0}
        idx_a = np.asarray(eval_idxs, dtype=np.int64)
        y_e = y_true_np[idx_a]
        m_e = np.ones_like(y_e, dtype=bool)
        jnll = _joint_mvn_nll_masked(y_e[:, key_cols], m_e[:, key_cols], mu_p[:, key_cols], cov_p[:, key_cols][:, :, key_cols])
        sds = np.sqrt(np.maximum(np.diagonal(cov_p[:, key_cols][:, :, key_cols], axis1=-2, axis2=-1), 1e-5))
        cov95 = float(np.mean(np.abs(y_e[:, key_cols] - mu_p[:, key_cols]) <= 1.96 * sds))
        p_b = _fast_gaussian_box_probs(mu_p, cov_p, lo_np[idx_a], hi_np[idx_a], key_cols, n_mc=128, seed=9200)
        y_h = np.array([1.0 if i in true_hits else 0.0 for i in eval_idxs], dtype=np.float64)
        return {"joint_nll": jnll, "cov95": cov95, "box_brier": float(np.mean((p_b - y_h) ** 2))}

    mechanisms = [
        "complete_ref",
        "mcar_35pct",
        "mar_expensive_50pct",
        "mar_cheap_gate",
        "mnar_unfavorable",
    ]
    policies = [
        "independent_poma",
        "poma_laplace_evsi_cost",
        "adaptive_eb_v1_voi_cost",
        "tuned_mogp_cost_kg",
    ]
    n_seeds = 8
    # Complete-information oracle budget: after k_init*20u = 120u, remaining 320u can confirm up to 16 true leads!
    oracle_max_extra = int((budget_limit - k_init * full_cost) // full_cost)

    results_a: dict[str, Any] = {}
    v47_audit_records: list[dict[str, Any]] = []

    for mech in mechanisms:
        mech_acc = {
            p: {
                "obs_confirmed_hits_per_100u": [],
                "true_hits_per_100u": [],
                "oracle_regret_per_100u": [],
                "oracle_regret_frac": [],
                "final_joint_nll": [],
                "final_cov95": [],
                "final_box_brier": [],
                "mabs_confirmed": [],
                "cheap_probes": [],
                "missing_assays_hit": [],
            }
            for p in policies
        }
        missing_rates_actual = []

        for sd in range(1, n_seeds + 1):
            rng = np.random.default_rng(7100 + sd * 31)
            m_avail = _build_missing_mask(mech, sd)
            missing_rates_actual.append(float(1.0 - np.mean(m_avail[:, key_cols])))

            # Initial 6 seed antibodies (must have >= 1 observed assay so surrogate initializes cleanly)
            init_idxs = rng.choice(n_cands, size=k_init, replace=False).tolist()
            init_hits_true = len(set(init_idxs) & true_hits)
            oracle_true_total = min(len(true_hits), init_hits_true + oracle_max_extra)
            oracle_rate = 100.0 * float(oracle_true_total) / budget_limit

            for pol in policies:
                obs_state = torch.zeros((n_cands, k_dim), dtype=torch.bool)
                queried_state = torch.zeros((n_cands, k_dim), dtype=torch.bool)
                miss_hits = 0
                for idx0 in init_idxs:
                    for kc in key_cols:
                        queried_state[idx0, kc] = True
                        if m_avail[idx0, kc]:
                            obs_state[idx0, kc] = True
                        else:
                            miss_hits += 1
                full_confirmed = set(init_idxs)
                spent = float(k_init * full_cost)
                cheap_probes_cnt = 0
                step_no = 0
                cached_lap: PretrainAnchoredLaplaceHead | None = None
                last_conf_n = -1

                def _confirm(pick_i: int) -> float:
                    nonlocal miss_hits
                    c_add = 0.0
                    for kc in key_cols:
                        if not bool(queried_state[pick_i, kc]):
                            queried_state[pick_i, kc] = True
                            c_add += float(assay_costs[kc])
                            if m_avail[pick_i, kc]:
                                obs_state[pick_i, kc] = True
                            else:
                                miss_hits += 1
                    full_confirmed.add(pick_i)
                    return c_add

                def _probe(gi: int, cols_b: list[int], lap_obj: PretrainAnchoredLaplaceHead | None = None) -> None:
                    nonlocal spent, cheap_probes_cnt, miss_hits
                    pm_one = torch.zeros((1, k_dim), dtype=torch.bool)
                    for c in cols_b:
                        if not bool(queried_state[gi, c]):
                            queried_state[gi, c] = True
                            spent += float(assay_costs[c])
                            if m_avail[gi, c]:
                                obs_state[gi, c] = True
                                pm_one[0, c] = True
                            else:
                                miss_hits += 1
                    if lap_obj is not None and bool(pm_one.any()):
                        lap_obj.online_panel_update(h_all[gi : gi + 1], y_true_t[gi : gi + 1], pm_one, update_mean=True)
                    cheap_probes_cnt += 1

                while step_no < 140:
                    step_no += 1
                    unconfirmed = [i for i in range(n_cands) if i not in full_confirmed]
                    if not unconfirmed:
                        break
                    rem_cost = np.array([float(assay_costs[(~queried_state[i].numpy()) & confirm_panel].sum()) for i in unconfirmed], dtype=np.float64)
                    rem_cost = np.maximum(rem_cost, 1.0)
                    if spent + min(float(rem_cost.min()), float(assay_costs[cheap_pool].min())) > budget_limit + 1e-6:
                        break

                    if pol == "independent_poma":
                        aff = [u for u, rc in zip(unconfirmed, rem_cost) if spent + rc <= budget_limit + 1e-6]
                        if not aff:
                            break
                        lap_d = _fit_lap(obs_state, full_confirmed, diagonal_only=True)
                        p_ind = _coupled_probs(lap_d, aff, obs_state)
                        spent += _confirm(aff[int(np.argmax(p_ind))])
                        cached_lap = lap_d

                    elif pol == "poma_laplace_evsi_cost":
                        if cached_lap is None or len(full_confirmed) != last_conf_n:
                            cached_lap = _fit_lap(obs_state, full_confirmed, diagonal_only=False)
                            last_conf_n = len(full_confirmed)
                        p_u = _coupled_probs(cached_lap, unconfirmed, obs_state)
                        rates = p_u / rem_cost
                        pool_locs = np.argsort(-rates)[:10].tolist()
                        top_loc = pool_locs[0]
                        top_gi = unconfirmed[top_loc]
                        best_rate = float(rates[top_loc])
                        lam_sp = max(1e-5, 0.85 * best_rate)
                        v0 = max(0.0, max(float(p_u[k]) - lam_sp * float(rem_cost[k]) for k in pool_locs))

                        # V47 decision-local certificate on top-8 candidate confirmation rates (first seed per mechanism)
                        if sd == 1 and step_no in (2, 8, 16):
                            top8_g = [unconfirmed[k] for k in pool_locs[:8]]
                            with torch.no_grad():
                                dec8 = cached_lap.decompose_uncertainty(h_all[torch.tensor(top8_g, dtype=torch.long)])
                                # Exact shared epistemic readout covariance across candidates via u_epi = Phi @ L_w
                                u8 = dec8["u_epi"][:, 0, :].numpy().astype(np.float64)  # (8, r_epi)
                                cov_u8 = u8 @ u8.T
                                # Scale covariance from z-space to probability space using local derivative p*(1-p)
                                dp8 = np.maximum(p_u[pool_locs[:8]] * (1.0 - p_u[pool_locs[:8]]), 0.02)
                                cov_p8 = np.outer(dp8, dp8) * cov_u8
                            cert8 = v47_decision_local_certificate(p_u[pool_locs[:8]], cov_p8, local_slack=0.002, alpha=0.10, top_m=7)
                            true_u8 = np.array([1.0 if g in true_hits else 0.0 for g in top8_g], dtype=np.float64)
                            v47_audit_records.append({
                                "mechanism": mech,
                                "step": int(step_no),
                                "selected_p": float(p_u[pool_locs[0]]),
                                "runner_up_gap": float(cert8["runner_up_gap"]),
                                "runner_up_diff_std": float(cert8["runner_up_diff_std"]),
                                "runner_up_sep_prob": float(cert8["runner_up_sep_prob"]),
                                "decision_local_regret_ub": float(cert8["decision_local_regret_ub"]),
                                "certified_optimal": bool(cert8["certified_optimal"]),
                                "true_hit_selected": int(true_u8[0]),
                            })

                        best_evsi_rate, best_act = 0.0, None
                        pool_gidx = [unconfirmed[k] for k in pool_locs]
                        pool_rc = torch.tensor([rem_cost[k] for k in pool_locs], dtype=torch.float32)
                        h_pool = h_all[pool_gidx]
                        lo_p, hi_p, act_p = lo_box[pool_gidx], hi_box[pool_gidx], act_mask[pool_gidx]
                        ov_p, om_p = y_true_t[pool_gidx], obs_state[pool_gidx]
                        if int(queried_state[top_gi, cheap_pool].sum().item()) < 2 and spent + float(pool_rc[0].item()) <= budget_limit + 1e-6:
                            for local_i in range(min(2, len(pool_gidx))):
                                gi = pool_gidx[local_i]
                                if int(queried_state[gi, cheap_pool].sum().item()) >= 2:
                                    continue
                                for cols_b, _ in cheap_probes:
                                    new_cols = [c for c in cols_b if not bool(queried_state[gi, c])]
                                    if not new_cols:
                                        continue
                                    eff_c = float(sum(assay_costs[c] for c in new_cols))
                                    if spent + eff_c > budget_limit:
                                        continue
                                    pmask = torch.zeros(k_dim, dtype=torch.bool)
                                    for c in new_cols:
                                        pmask[c] = True
                                    ev_res = cached_lap.evsi_candidate_assay_score(
                                        h_pool=h_pool,
                                        cand_idx=local_i,
                                        probe_mask=pmask,
                                        lower=lo_p,
                                        upper=hi_p,
                                        active_mask=act_p,
                                        obs_values=ov_p,
                                        obs_mask=om_p,
                                        rem_costs=pool_rc,
                                        probe_cost=eff_c,
                                        cost_weight=lam_sp,
                                        num_y_samples=10,
                                        num_eta_samples=20,
                                        seed=9100 + sd * 41 + step_no,
                                    )
                                    if ev_res["evsi_per_cost"] > best_evsi_rate:
                                        best_evsi_rate = ev_res["evsi_per_cost"]
                                        best_act = (gi, new_cols)

                        if best_act is not None and best_evsi_rate > lam_sp:
                            _probe(best_act[0], best_act[1], cached_lap)
                        else:
                            aff_locs = [k for k, rc in enumerate(rem_cost) if spent + rc <= budget_limit + 1e-6]
                            if not aff_locs:
                                break
                            best_loc = max(aff_locs, key=lambda k: float(rates[k]))
                            spent += _confirm(unconfirmed[best_loc])

                    elif pol == "adaptive_eb_v1_voi_cost":
                        # V1 VOI/cost with periodic supervised PLS readout update + Empirical-Bayes shrinkage
                        if cached_lap is None or len(full_confirmed) != last_conf_n:
                            cached_lap = _fit_lap(obs_state, full_confirmed, diagonal_only=False)
                            last_conf_n = len(full_confirmed)
                        # Blend Laplace predictions with supervised PLS readout when >= 8 labeled candidates exist
                        p_u = _coupled_probs(cached_lap, unconfirmed, obs_state)
                        has_any = np.where(obs_state.any(dim=1).numpy())[0]
                        if len(has_any) >= 8:
                            # Supervised PLS residual refinement on observed assays (Empirical-Bayes shrinkage weight)
                            eb_w = min(0.45, len(has_any) / (len(has_any) + 18.0))
                            mu_pls = np.zeros((len(unconfirmed), k_dim), dtype=np.float64)
                            for kj in key_cols:
                                ok_j = [idx_h for idx_h in has_any if bool(obs_state[idx_h, kj])]
                                if len(ok_j) >= 6:
                                    n_comp = min(4, len(ok_j) - 2)
                                    pls = PLSRegression(n_components=n_comp)
                                    pls.fit(x_emb[ok_j], y_true_np[ok_j, kj])
                                    mu_pls[:, kj] = pls.predict(x_emb[unconfirmed]).reshape(-1)
                            with torch.no_grad():
                                dec_u = cached_lap.decompose_uncertainty(h_all[torch.tensor(unconfirmed, dtype=torch.long)])
                                mu_lap_u = dec_u["mu"].numpy()
                                sd_lap_u = np.sqrt(np.maximum(dec_u["total_var"].numpy(), 1e-4))
                            mu_blend = (1.0 - eb_w) * mu_lap_u + eb_w * mu_pls
                            p_eb = np.ones(len(unconfirmed), dtype=np.float64)
                            for loc_i, gi in enumerate(unconfirmed):
                                om_i = obs_state[gi].numpy()
                                failed = any(om_i[kc] and (y_true_np[gi, kc] < lo_np[gi, kc] or y_true_np[gi, kc] > hi_np[gi, kc]) for kc in key_cols)
                                if failed:
                                    p_eb[loc_i] = 0.0
                                else:
                                    un_k = [kc for kc in key_cols if not om_i[kc]]
                                    if un_k:
                                        p_eb[loc_i] = float(np.prod(np.clip(sp_norm.cdf((hi_np[gi, un_k] - mu_blend[loc_i, un_k]) / sd_lap_u[loc_i, un_k]) - sp_norm.cdf((lo_np[gi, un_k] - mu_blend[loc_i, un_k]) / sd_lap_u[loc_i, un_k]), 1e-12, 1.0)))
                            p_u = 0.55 * p_u + 0.45 * p_eb

                        rates = p_u / rem_cost
                        pool_locs = np.argsort(-rates)[:12].tolist()
                        top_loc = pool_locs[0]
                        top_gi = unconfirmed[top_loc]
                        p0 = float(p_u[top_loc])
                        best_voi_rate, best_act = 0.0, None
                        if int(queried_state[top_gi, cheap_pool].sum().item()) < 2 and spent + float(rem_cost[top_loc]) <= budget_limit + 1e-6:
                            rng_v = np.random.default_rng(9600 + sd * 29 + step_no)
                            for loc_k in pool_locs[:3]:
                                gi = unconfirmed[loc_k]
                                if int(queried_state[gi, cheap_pool].sum().item()) >= 2:
                                    continue
                                om_i = obs_state[gi]
                                qm_i = queried_state[gi]
                                with torch.no_grad():
                                    dec_i = cached_lap.decompose_uncertainty(h_all[gi : gi + 1])
                                    mu_i = dec_i["mu"][0].numpy()
                                    cov_i = (torch.diag_embed(dec_i["diag_var"]) + dec_i["u_total"] @ dec_i["u_total"].transpose(-1, -2))[0].numpy()
                                for cols_b, _ in cheap_probes[:6]:
                                    new_cols = [c for c in cols_b if not bool(qm_i[c])]
                                    if not new_cols:
                                        continue
                                    eff_c = float(sum(assay_costs[c] for c in new_cols))
                                    if spent + eff_c > budget_limit:
                                        continue
                                    b_idx = np.array(new_cols, dtype=np.int64)
                                    s_bb = 0.5 * (cov_i[np.ix_(b_idx, b_idx)] + cov_i[np.ix_(b_idx, b_idx)].T) + 1e-5 * np.eye(len(b_idx))
                                    L_bb = np.linalg.cholesky(s_bb)
                                    xi = rng_v.standard_normal((3, len(b_idx)))
                                    xi = np.concatenate([xi, -xi], axis=0)
                                    y_sim = mu_i[b_idx][None, :] + xi @ L_bb.T
                                    other_max = max([0.0] + [float(p_u[j]) for j in pool_locs if j != loc_k])
                                    p1_maxs = []
                                    for s_r in range(len(y_sim)):
                                        ob_tmp = list(np.where(om_i.numpy())[0]) + new_cols
                                        yv_tmp = y_true_np[gi].copy()
                                        for ci_l, cc in enumerate(new_cols):
                                            yv_tmp[cc] = y_sim[s_r, ci_l]
                                        failed = any((yv_tmp[c] < lo_np[gi, c] or yv_tmp[c] > hi_np[gi, c]) for c in ob_tmp if c in key_cols)
                                        if failed:
                                            p1_i = 0.0
                                        else:
                                            s_oo = 0.5 * (cov_i[np.ix_(ob_tmp, ob_tmp)] + cov_i[np.ix_(ob_tmp, ob_tmp)].T) + 1e-4 * np.eye(len(ob_tmp))
                                            un_k = [c for c in key_cols if c not in ob_tmp]
                                            if not un_k:
                                                p1_i = 1.0
                                            else:
                                                s_uo = cov_i[np.ix_(un_k, ob_tmp)]
                                                mu_u = mu_i[un_k] + s_uo @ np.linalg.solve(s_oo, yv_tmp[ob_tmp] - mu_i[ob_tmp])
                                                v_u = np.maximum(np.diag(cov_i[np.ix_(un_k, un_k)] - s_uo @ np.linalg.solve(s_oo, s_uo.T)), 1e-4)
                                                sd_u = np.sqrt(v_u)
                                                p1_i = float(np.prod(np.clip(sp_norm.cdf((hi_np[gi, un_k] - mu_u) / sd_u) - sp_norm.cdf((lo_np[gi, un_k] - mu_u) / sd_u), 1e-12, 1.0)))
                                        p1_maxs.append(max(other_max, p1_i))
                                    voi = max(float(np.mean(p1_maxs)) - p0, 0.0)
                                    # Also add saved confirmation cost EV when probe fails the top lead
                                    if voi / max(eff_c, 0.5) > best_voi_rate:
                                        best_voi_rate = voi / max(eff_c, 0.5)
                                        best_act = (gi, new_cols)

                        if best_act is not None and best_voi_rate > 0.008:
                            _probe(best_act[0], best_act[1], cached_lap)
                        else:
                            aff_locs = [k for k, rc in enumerate(rem_cost) if spent + rc <= budget_limit + 1e-6]
                            if not aff_locs:
                                break
                            best_loc = max(aff_locs, key=lambda k: float(rates[k]))
                            spent += _confirm(unconfirmed[best_loc])

                    elif pol == "tuned_mogp_cost_kg":
                        has_any = np.where(obs_state.any(dim=1).numpy())[0]
                        gp = RepresentationTunedMOGP(proj_dim=16)
                        gp.fit(x_emb[has_any], y_true_np[has_any], obs_state.numpy()[has_any])
                        mu_u, cov_u = gp.predict(x_emb[unconfirmed])
                        p_u = gp.hit_probs_with_obs(mu_u, cov_u, lo_np[unconfirmed], hi_np[unconfirmed], key_cols, y_true_np[unconfirmed], obs_state.numpy()[unconfirmed], n_mc=24, seed=8200 + step_no)
                        rates_gp = p_u / rem_cost
                        pool_locs = np.argsort(-rates_gp)[:8].tolist()
                        top_loc = pool_locs[0]
                        top_gi = unconfirmed[top_loc]
                        lam_gp = max(1e-5, 0.85 * float(rates_gp[top_loc]))
                        v0_gp = max(0.0, max(float(p_u[k]) - lam_gp * float(rem_cost[k]) for k in pool_locs))

                        best_evsi_rate, best_act = 0.0, None
                        rng_kg = np.random.default_rng(9800 + sd * 31 + step_no)
                        if int(queried_state[top_gi, cheap_pool].sum().item()) < 2 and spent + float(rem_cost[top_loc]) <= budget_limit + 1e-6:
                            for loc_k in pool_locs[:2]:
                                gi = unconfirmed[loc_k]
                                if int(queried_state[gi, cheap_pool].sum().item()) >= 2:
                                    continue
                                om_i = obs_state[gi].numpy()
                                qm_i = queried_state[gi].numpy()
                                for cols_b, _ in cheap_probes[:6]:
                                    new_cols = [c for c in cols_b if not qm_i[c]]
                                    if not new_cols:
                                        continue
                                    eff_c = float(sum(assay_costs[c] for c in new_cols))
                                    if spent + eff_c > budget_limit:
                                        continue
                                    b_idx = np.array(new_cols, dtype=np.int64)
                                    s_bb = 0.5 * (cov_u[loc_k][np.ix_(b_idx, b_idx)] + cov_u[loc_k][np.ix_(b_idx, b_idx)].T) + 1e-5 * np.eye(len(b_idx))
                                    L_bb = np.linalg.cholesky(s_bb)
                                    xi = rng_kg.standard_normal((3, len(b_idx)))
                                    xi = np.concatenate([xi, -xi], axis=0)
                                    y_sim = mu_u[loc_k, b_idx][None, :] + xi @ L_bb.T
                                    other_best = max([0.0] + [float(p_u[j]) - lam_gp * float(rem_cost[j]) for j in pool_locs if j != loc_k])
                                    rc_after = max(float(rem_cost[loc_k]) - float(sum(assay_costs[c] for c in new_cols if confirm_panel[c])), 1.0)
                                    v1_vals = []
                                    for s_r in range(len(y_sim)):
                                        om_tmp = om_i.copy()
                                        ov_tmp = y_true_np[gi].copy()
                                        for ci_l, cc in enumerate(new_cols):
                                            om_tmp[cc] = True
                                            ov_tmp[cc] = y_sim[s_r, ci_l]
                                        p1_i = gp.hit_probs_with_obs(mu_u[loc_k : loc_k + 1], cov_u[loc_k : loc_k + 1], lo_np[gi : gi + 1], hi_np[gi : gi + 1], key_cols, ov_tmp[None, :], om_tmp[None, :], n_mc=14, seed=9900 + s_r)[0]
                                        v1_vals.append(max(other_best, float(p1_i) - lam_gp * rc_after))
                                    evsi_g = max(float(np.mean(v1_vals)) - v0_gp, 0.0)
                                    if evsi_g / max(eff_c, 0.5) > best_evsi_rate:
                                        best_evsi_rate = evsi_g / max(eff_c, 0.5)
                                        best_act = (gi, new_cols)

                        if best_act is not None and best_evsi_rate > lam_gp:
                            _probe(best_act[0], best_act[1], None)
                        else:
                            aff_locs = [k for k, rc in enumerate(rem_cost) if spent + rc <= budget_limit + 1e-6]
                            if not aff_locs:
                                break
                            best_loc = max(aff_locs, key=lambda k: float(rates_gp[k]))
                            spent += _confirm(unconfirmed[best_loc])

                # End-of-campaign evaluation:
                # (1) Observable confirmed hits (candidate confirmed AND all 6 key assays observed in masked table)
                obs_conf_hits = sum(1 for i in full_confirmed if (i in true_hits and bool(obs_state[i, key_cols].all().item())))
                # (2) True-outcome hits among confirmed candidates (complete ground truth!)
                true_conf_hits = len(full_confirmed & true_hits)
                obs_rate = 100.0 * float(obs_conf_hits) / max(spent, 1.0)
                true_rate = 100.0 * float(true_conf_hits) / max(spent, 1.0)
                regret_rate = max(oracle_rate - true_rate, 0.0)
                regret_frac = regret_rate / max(oracle_rate, 1e-6)

                # (3) Final surrogate calibration on unconfirmed held-out antibodies
                unconf_eval = [i for i in range(n_cands) if i not in full_confirmed]
                if pol == "tuned_mogp_cost_kg":
                    has_any_f = np.where(obs_state.any(dim=1).numpy())[0]
                    gp_f = RepresentationTunedMOGP(proj_dim=14)
                    gp_f.fit(x_emb[has_any_f], y_true_np[has_any_f], obs_state.numpy()[has_any_f])
                    mu_ev, cov_ev = gp_f.predict(x_emb[unconf_eval])
                else:
                    lap_f = _fit_lap(obs_state, full_confirmed, diagonal_only=(pol == "independent_poma"))
                    with torch.no_grad():
                        dec_ev = lap_f.decompose_uncertainty(h_all[torch.tensor(unconf_eval, dtype=torch.long)])
                        mu_ev = dec_ev["mu"].numpy().astype(np.float64)
                        if pol == "independent_poma":
                            cov_ev = np.array([np.diag(dec_ev["total_var"][ii].numpy()) for ii in range(len(unconf_eval))], dtype=np.float64)
                        else:
                            cov_ev = (torch.diag_embed(dec_ev["diag_var"]) + dec_ev["u_total"] @ dec_ev["u_total"].transpose(-1, -2)).numpy().astype(np.float64)
                cal_ev = _eval_surrogate_cal(mu_ev, cov_ev, unconf_eval)

                mech_acc[pol]["obs_confirmed_hits_per_100u"].append(obs_rate)
                mech_acc[pol]["true_hits_per_100u"].append(true_rate)
                mech_acc[pol]["oracle_regret_per_100u"].append(regret_rate)
                mech_acc[pol]["oracle_regret_frac"].append(regret_frac)
                mech_acc[pol]["final_joint_nll"].append(cal_ev["joint_nll"])
                mech_acc[pol]["final_cov95"].append(cal_ev["cov95"])
                mech_acc[pol]["final_box_brier"].append(cal_ev["box_brier"])
                mech_acc[pol]["mabs_confirmed"].append(float(len(full_confirmed)))
                mech_acc[pol]["cheap_probes"].append(float(cheap_probes_cnt))
                mech_acc[pol]["missing_assays_hit"].append(float(miss_hits))

        # Summarize mechanism
        pol_sum = {}
        for pol in policies:
            pol_sum[pol] = {}
            for km, vl in mech_acc[pol].items():
                mn, se = _mean_se(vl)
                pol_sum[pol][km] = mn
                pol_sum[pol][f"{km}_se"] = se
            pol_sum[pol]["per_seed_true_hits_per_100u"] = [float(x) for x in mech_acc[pol]["true_hits_per_100u"]]
        # Paired tests: EVSI & Adaptive-EB VOI vs MOGP-cKG and Independent POMA
        evsi_s = np.asarray(mech_acc["poma_laplace_evsi_cost"]["true_hits_per_100u"])
        voi_s = np.asarray(mech_acc["adaptive_eb_v1_voi_cost"]["true_hits_per_100u"])
        gp_s = np.asarray(mech_acc["tuned_mogp_cost_kg"]["true_hits_per_100u"])
        ind_s = np.asarray(mech_acc["independent_poma"]["true_hits_per_100u"])
        results_a[mech] = {
            "actual_key_assay_missing_rate": float(np.mean(missing_rates_actual)),
            "policies": pol_sum,
            "paired_evsi_vs_mogp": _paired_wilcoxon_and_ci(evsi_s - gp_s),
            "paired_evsi_vs_indep": _paired_wilcoxon_and_ci(evsi_s - ind_s),
            "paired_voi_vs_mogp": _paired_wilcoxon_and_ci(voi_s - gp_s),
            "paired_voi_vs_indep": _paired_wilcoxon_and_ci(voi_s - ind_s),
        }
        print(
            f"  [Exp A {mech} | miss={100*np.mean(missing_rates_actual):.1f}% | RSS={_rss_mb():.0f}MB] "
            f"True leads/100u: EVSI={pol_sum['poma_laplace_evsi_cost']['true_hits_per_100u']:.3f} "
            f"(Obs={pol_sum['poma_laplace_evsi_cost']['obs_confirmed_hits_per_100u']:.3f}), "
            f"VOI-EB={pol_sum['adaptive_eb_v1_voi_cost']['true_hits_per_100u']:.3f}, "
            f"MOGP-cKG={pol_sum['tuned_mogp_cost_kg']['true_hits_per_100u']:.3f}, "
            f"Indep={pol_sum['independent_poma']['true_hits_per_100u']:.3f}",
            flush=True,
        )

    # Compute policy robustness ratio (fraction of complete-data true yield retained under each missingness mechanism)
    for pol in policies:
        base_y = max(results_a["complete_ref"]["policies"][pol]["true_hits_per_100u"], 1e-6)
        for mech in mechanisms:
            results_a[mech]["policies"][pol]["robustness_retention_vs_complete"] = (
                results_a[mech]["policies"][pol]["true_hits_per_100u"] / base_y
            )

    out = {
        "n_candidates": n_cands,
        "n_true_leads": len(true_hits),
        "budget_limit": budget_limit,
        "n_seeds": n_seeds,
        "mechanisms": results_a,
        "v47_decision_local_audit_samples": v47_audit_records,
        "elapsed_sec": time.time() - t0,
    }
    _save_ckpt("exp_a_missingness", out)
    del ain_d3, d3_npz, toks_t, h_all, x_emb, mod
    gc.collect()
    print(f"[Exp A done in {out['elapsed_sec']:.1f}s | RSS={_rss_mb():.0f}MB]", flush=True)
    return out


# ==============================================================================
# EXPERIMENT B (PRIORITY 2): NATIVE MTLMPO-2026 BLL & MCD PARETO (ALL 27 DS)
# ==============================================================================


def _extract_aligned_onehot_features(seqs: list[str], max_dim: int = 256) -> np.ndarray:
    """Site-wise one-hot encoding of polymorphic sequence positions (Herrera-Rocha et al., 2026)."""
    n = len(seqs)
    lens = [len(s) for s in seqs]
    if len(set(lens)) == 1 and lens[0] <= 1200:
        l_seq = lens[0]
        # Keep only variable/polymorphic positions (exact zero-information constant columns dropped)
        arr = np.array([[AA_TO_IDX.get(c, 20) for c in s] for s in seqs], dtype=np.int16)
        var_pos = [p for p in range(l_seq) if len(np.unique(arr[:, p])) > 1]
        if len(var_pos) == 0:
            var_pos = [0]
        if len(var_pos) * 20 > max_dim:
            # Keep most polymorphic sites
            ent = [len(np.unique(arr[:, p])) for p in var_pos]
            order = np.argsort(-np.asarray(ent))[: max(1, max_dim // 20)]
            var_pos = [var_pos[int(i)] for i in sorted(order)]
        oh = np.zeros((n, len(var_pos) * 20), dtype=np.float32)
        for pi, pos in enumerate(var_pos):
            for i in range(n):
                ai = int(arr[i, pos])
                if 0 <= ai < 20:
                    oh[i, pi * 20 + ai] = 1.0
        return oh
    # Variable-length fallback: AAC + dipeptide composition
    feats = np.zeros((n, 20 + 64), dtype=np.float32)
    for i, s in enumerate(seqs):
        ls = max(len(s), 1)
        for c in s:
            if c in AA_TO_IDX:
                feats[i, AA_TO_IDX[c]] += 1.0 / ls
        for j in range(len(s) - 1):
            a1 = AA_TO_IDX.get(s[j], -1)
            a2 = AA_TO_IDX.get(s[j + 1], -1)
            if a1 >= 0 and a2 >= 0:
                feats[i, 20 + ((a1 * 20 + a2) % 64)] += 1.0 / max(ls - 1, 1)
    return feats


def _fit_supervised_pca(x_tr: np.ndarray, y_tr: np.ndarray, n_comp: int = 24) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Train-only Supervised-PCA (Barshan et al. / Herrera-Rocha et al., 2026) via linear HSIC kernel."""
    xm = x_tr.mean(axis=0, keepdims=True)
    xs = np.maximum(x_tr.std(axis=0, keepdims=True), 1e-5)
    xz = (x_tr - xm) / xs
    yc = y_tr - y_tr.mean(axis=0, keepdims=True)
    # Cross-covariance operator C = X^T Y Y^T X -> SVD of X^T Y gives supervised directions + top unsupervised PCA fallback
    c_xy = xz.T @ yc  # (D, K)
    u_s, _, _ = np.linalg.svd(c_xy, full_matrices=False)
    k_sup = min(u_s.shape[1], max(2, n_comp // 2))
    proj_sup = u_s[:, :k_sup]
    # Augment with residual PCA directions so n_comp captures full manifold
    rem = min(n_comp - k_sup, max(0, min(xz.shape) - k_sup))
    if rem > 0:
        x_res = xz - (xz @ proj_sup) @ proj_sup.T
        svd = TruncatedSVD(n_components=min(rem, max(1, min(x_res.shape) - 1)), random_state=42)
        svd.fit(x_res)
        proj = np.concatenate([proj_sup, svd.components_.T], axis=1)
    else:
        proj = proj_sup
    # Orthonormalize columns
    q_proj, _ = np.linalg.qr(proj, mode="reduced")
    return xm.astype(np.float32), xs.astype(np.float32), q_proj.astype(np.float32)


class _MultitaskBLLMLP(nn.Module):
    """Native Multitask Bayesian Last Layer (Herrera-Rocha et al., 2026): shared MLP + exact BLL posterior."""

    def __init__(self, d_in: int, k_out: int, hidden: int = 48, dropout: float = 0.15) -> None:
        super().__init__()
        self.trunk = nn.Sequential(
            nn.Linear(d_in, hidden),
            nn.LayerNorm(hidden),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(hidden, hidden),
            nn.GELU(),
        )
        self.head = nn.Linear(hidden, k_out)
        self.hidden = hidden
        self.k_out = k_out

    def features(self, x: torch.Tensor) -> torch.Tensor:
        phi = self.trunk(x)
        ones = torch.ones((phi.shape[0], 1), dtype=phi.dtype, device=phi.device)
        return torch.cat([phi, ones], dim=-1)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        return self.head(self.trunk(x))


def _fit_and_predict_native_bll(
    x_fit: np.ndarray,
    y_fit: np.ndarray,
    x_val: np.ndarray,
    y_val: np.ndarray,
    x_tr: np.ndarray,
    y_tr: np.ndarray,
    x_te: np.ndarray,
    seed: int,
    prior_prec: float = 2.0,
) -> tuple[np.ndarray, np.ndarray, float, float]:
    """Train native Multitask BLL (exact Bayesian last-layer Gaussian posterior per task, sPCA features)."""
    t_tr0 = time.perf_counter()
    k_obj = y_tr.shape[1]
    n_comp = min(24, x_fit.shape[1], max(4, len(x_fit) - 2))
    xm, xs, q_p = _fit_supervised_pca(x_fit, y_fit, n_comp=n_comp)

    def _proj(arr: np.ndarray) -> torch.Tensor:
        return torch.tensor(((arr - xm) / xs) @ q_p, dtype=torch.float32)

    xf_t, yf_t = _proj(x_fit), torch.tensor(y_fit, dtype=torch.float32)
    xv_t = _proj(x_val)
    xtr_t = _proj(x_tr)
    xte_t = _proj(x_te)

    torch.manual_seed(seed)
    net = _MultitaskBLLMLP(d_in=q_p.shape[1], k_out=k_obj, hidden=48, dropout=0.15)
    opt = torch.optim.AdamW(net.parameters(), lr=3e-3, weight_decay=3e-2)
    net.train()
    for _ in range(36):
        opt.zero_grad()
        loss = F.mse_loss(net(xf_t), yf_t)
        loss.backward()
        opt.step()
    net.eval()

    with torch.no_grad():
        phi_tr = net.features(xtr_t).numpy().astype(np.float64)
        phi_val = net.features(xv_t).numpy().astype(np.float64)
        phi_fit = net.features(xf_t).numpy().astype(np.float64)
    p_dim = phi_tr.shape[1]
    eye_p = np.eye(p_dim, dtype=np.float64)

    # Exact closed-form per-task Bayesian Linear Regression on last-layer features `phi`
    # Fit residual noise on internal validation split (zero test leakage!)
    def _solve_bll(phi_d: np.ndarray, y_d: np.ndarray, phi_q: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        mu_q = np.zeros((len(phi_q), k_obj), dtype=np.float64)
        cov_q = np.zeros((len(phi_q), k_obj, k_obj), dtype=np.float64)
        p_t_p = phi_d.T @ phi_d
        for kj in range(k_obj):
            # Empirical Bayes noise variance via Ridge residual
            w_r = np.linalg.solve(p_t_p + prior_prec * eye_p, phi_d.T @ y_d[:, kj])
            res_k = y_d[:, kj] - phi_d @ w_r
            sig2 = max(float(np.mean(res_k ** 2)) * (len(y_d) / max(len(y_d) - 4.0, 1.0)), 0.08)
            prec_w = (prior_prec * eye_p) + (p_t_p / sig2)
            sig_w = np.linalg.inv(prec_w)
            w_post = sig_w @ (phi_d.T @ y_d[:, kj] / sig2)
            mu_q[:, kj] = phi_q @ w_post
            epi_v = np.sum((phi_q @ sig_w) * phi_q, axis=1)
            cov_q[:, kj, kj] = sig2 + np.maximum(epi_v, 1e-6)
        return mu_q, cov_q

    mu_v, cov_v = _solve_bll(phi_fit, y_fit, phi_val)
    # Identical internal-val temperature calibration as POMA/Ensemble
    if len(y_val) >= 3:
        mahals = [float((y_val[i] - mu_v[i]) @ np.linalg.solve(cov_v[i] + 1e-4 * np.eye(k_obj), y_val[i] - mu_v[i])) / k_obj for i in range(len(y_val))]
        temp_s = float(np.clip(np.mean(np.clip(mahals, 0.15, 16.0)), 0.35, 8.0))
    else:
        temp_s = 1.0
    train_ms = 1000.0 * (time.perf_counter() - t_tr0)

    t_in0 = time.perf_counter()
    with torch.no_grad():
        phi_te = net.features(xte_t).numpy().astype(np.float64)
    mu_te, cov_te = _solve_bll(phi_tr, y_tr, phi_te)
    cov_te = temp_s * cov_te
    infer_ms = 1000.0 * (time.perf_counter() - t_in0)
    return mu_te, cov_te, train_ms, infer_ms


def _fit_and_predict_native_mcd(
    x_fit: np.ndarray,
    y_fit: np.ndarray,
    x_val: np.ndarray,
    y_val: np.ndarray,
    x_te: np.ndarray,
    seed: int,
    n_mc: int = 25,
) -> tuple[np.ndarray, np.ndarray, float, float]:
    """Native Multitask MC-Dropout (Herrera-Rocha et al., 2026) with sPCA + internal-val scale calibration."""
    t_tr0 = time.perf_counter()
    k_obj = y_fit.shape[1]
    n_comp = min(24, x_fit.shape[1], max(4, len(x_fit) - 2))
    xm, xs, q_p = _fit_supervised_pca(x_fit, y_fit, n_comp=n_comp)

    def _proj(arr: np.ndarray) -> torch.Tensor:
        return torch.tensor(((arr - xm) / xs) @ q_p, dtype=torch.float32)

    xf_t, yf_t = _proj(x_fit), torch.tensor(y_fit, dtype=torch.float32)
    xv_t, xte_t = _proj(x_val), _proj(x_te)

    torch.manual_seed(seed)
    net = _MultitaskBLLMLP(d_in=q_p.shape[1], k_out=k_obj, hidden=48, dropout=0.20)
    opt = torch.optim.AdamW(net.parameters(), lr=3e-3, weight_decay=3e-2)
    net.train()
    for _ in range(36):
        opt.zero_grad()
        F.mse_loss(net(xf_t), yf_t).backward()
        opt.step()

    # Estimate aleatoric residual variance on fit split
    net.eval()
    with torch.no_grad():
        res_f = y_fit - net(xf_t).numpy()
    ale_var = np.maximum(np.var(res_f, axis=0), 0.08)

    # Stochastic MC-Dropout passes on val for exact temperature calibration
    net.train()  # enable dropout
    with torch.no_grad():
        v_draws = np.stack([net(xv_t).numpy() for _ in range(n_mc)], axis=0)
    mu_v = v_draws.mean(axis=0)
    var_v = v_draws.var(axis=0) + ale_var[None, :]
    if len(y_val) >= 3:
        mahals = [float(np.mean(((y_val[i] - mu_v[i]) ** 2) / np.maximum(var_v[i], 1e-4))) for i in range(len(y_val))]
        temp_s = float(np.clip(np.mean(np.clip(mahals, 0.15, 16.0)), 0.35, 8.0))
    else:
        temp_s = 1.0
    train_ms = 1000.0 * (time.perf_counter() - t_tr0)

    t_in0 = time.perf_counter()
    net.train()
    with torch.no_grad():
        te_draws = np.stack([net(xte_t).numpy() for _ in range(n_mc)], axis=0)
    mu_te = te_draws.mean(axis=0).astype(np.float64)
    # Include MC empirical sample covariance across tasks + diagonal aleatoric noise
    cov_te = np.zeros((len(x_te), k_obj, k_obj), dtype=np.float64)
    for i in range(len(x_te)):
        dc = te_draws[:, i, :] - mu_te[i : i + 1, :]
        c_epi = (dc.T @ dc) / max(n_mc - 1, 1)
        cov_te[i] = temp_s * (c_epi + np.diag(ale_var))
    infer_ms = 1000.0 * (time.perf_counter() - t_in0)
    return mu_te, cov_te, train_ms, infer_ms


def exp_b_mtlmpo_native_bll_pareto() -> dict[str, Any]:
    cached = _load_ckpt("exp_b_mtlmpo_bll")
    if cached is not None:
        print("[Exp B] Loaded cached result from checkpoint.", flush=True)
        return cached

    t0 = time.time()
    print("[Exp B] Running Matched Native MTLMPO-2026 BLL/MCD vs POMA/Ensemble/MOGP Pareto across all 27 datasets...", flush=True)
    m20 = _load_script_module("20_run_decision_evsi_mh_and_multiprotein.py", "m20_b")
    extract_protein_sequence_features = m20.extract_protein_sequence_features
    RepresentationTunedMOGP = m20.RepresentationTunedMOGP

    csv_paths = sorted(glob.glob(str(MTLMPO_DATA_DIR / "*.csv")))
    assert len(csv_paths) == 27

    methods = [
        "independent_poma",
        "coupled_poma_laplace",
        "deep_ensemble_5x",
        "tuned_mogp",
        "native_mtlmpo_bll_spca",
        "native_mtlmpo_bll_onehot",
        "native_mtlmpo_mcd_spca",
    ]
    metric_keys = [
        "joint_nll",
        "schur_nll",
        "cov95",
        "joint_event_brier",
        "joint_event_ece",
        "pareto_recall15",
        "top5_decision_utility",
        "spearman",
        "train_ms",
        "infer_ms",
        "total_ms",
    ]
    per_ds: dict[str, Any] = {}

    for idx_ds, p_csv in enumerate(csv_paths):
        ds_name = Path(p_csv).stem
        df = pd.read_csv(p_csv)
        seq_col = "mutated_sequence" if "mutated_sequence" in df.columns else [c for c in df.columns if not pd.api.types.is_numeric_dtype(df[c])][-1]
        num_cols = [c for c in df.columns if pd.api.types.is_numeric_dtype(df[c])]
        df = df[[seq_col] + num_cols].dropna().reset_index(drop=True)
        n_orig = len(df)
        if len(df) > 1000:
            rng_c = np.random.default_rng(2026 + idx_ds)
            df = df.iloc[np.sort(rng_c.choice(len(df), size=1000, replace=False))].reset_index(drop=True)

        seqs = df[seq_col].astype(str).tolist()
        y_raw = df[num_cols].to_numpy(dtype=np.float64)
        keep_y = y_raw.std(axis=0) > 1e-8
        y_raw = y_raw[:, keep_y]
        num_cols = [c for c, ok in zip(num_cols, keep_y) if ok]
        if y_raw.shape[1] > 8:
            y_raw = y_raw[:, :8]
            num_cols = num_cols[:8]
        n_v, k_obj = y_raw.shape

        x_feat = extract_protein_sequence_features(seqs, max_svd_dim=32)
        x_oh = _extract_aligned_onehot_features(seqs, max_dim=240)
        d_feat = x_feat.shape[1]

        cm = np.corrcoef(y_raw.T)
        off = np.abs(cm[np.triu_indices(k_obj, k=1)])
        max_abs_r = float(np.nanmax(off)) if len(off) else 0.0
        corr_reg = "high_corr" if max_abs_r >= 0.70 else ("med_corr" if max_abs_r >= 0.30 else "low_corr")
        size_reg = "small_N" if n_orig < 150 else ("med_N" if n_orig < 600 else "large_N")
        dim_reg = "K2" if k_obj == 2 else ("K3_4" if k_obj <= 4 else "K5plus")

        acc = {m: {km: [] for km in metric_keys} for m in methods}
        prm_eye = torch.eye(k_obj, dtype=torch.float32)

        for sd in range(3):
            rng_s = np.random.default_rng(3100 + idx_ds * 23 + sd)
            perm = rng_s.permutation(n_v)
            n_tr = max(int(0.70 * n_v), min(20, n_v - 10))
            tr_idx, te_idx = perm[:n_tr], perm[n_tr:]
            if len(te_idx) < 8:
                continue

            ym = y_raw[tr_idx].mean(axis=0, keepdims=True)
            ys = np.maximum(y_raw[tr_idx].std(axis=0, keepdims=True), 1e-5)
            y_tr = (y_raw[tr_idx] - ym) / ys
            y_te = (y_raw[te_idx] - ym) / ys
            x_tr, x_te = x_feat[tr_idx], x_feat[te_idx]
            xoh_tr, xoh_te = x_oh[tr_idx], x_oh[te_idx]

            # Strict train-only co-optimality thresholds (zero test threshold leakage!)
            th_tr = np.quantile(y_tr, 0.50 if k_obj >= 3 else 0.65, axis=0)
            coopt_te = np.all(y_te >= th_tr[None, :], axis=1)
            if coopt_te.sum() < max(2, int(0.06 * len(te_idx))):
                th_tr = np.quantile(y_tr, 0.40 if k_obj >= 3 else 0.55, axis=0)
                coopt_te = np.all(y_te >= th_tr[None, :], axis=1)
            if coopt_te.sum() < 1:
                min_z = np.min(y_te, axis=1)
                coopt_te = min_z >= np.quantile(min_z, 0.85)
            y_co_f = coopt_te.astype(np.float64)
            k_top15 = max(2, int(math.ceil(0.15 * len(te_idx))))
            lo_arr = np.tile(th_tr[None, :], (len(te_idx), 1))
            hi_arr = np.full((len(te_idx), k_obj), 10.0, dtype=np.float64)

            n_val = max(6, int(0.20 * len(tr_idx)))
            n_fit = max(len(tr_idx) - n_val, 8)
            x_fit, y_fit = x_tr[:n_fit], y_tr[:n_fit]
            x_val, y_val = x_tr[n_fit:], y_tr[n_fit:]
            xoh_fit, xoh_val = xoh_tr[:n_fit], xoh_tr[n_fit:]

            x_fit_t, y_fit_t = torch.tensor(x_fit, dtype=torch.float32), torch.tensor(y_fit, dtype=torch.float32)
            x_val_t = torch.tensor(x_val, dtype=torch.float32)
            x_tr_t, y_tr_t = torch.tensor(x_tr, dtype=torch.float32), torch.tensor(y_tr, dtype=torch.float32)
            x_te_t = torch.tensor(x_te, dtype=torch.float32)
            lo_te_t = torch.tensor(lo_arr, dtype=torch.float32)
            hi_te_t = torch.tensor(hi_arr, dtype=torch.float32)

            def _cal_temp(mu_v: np.ndarray, cov_v: np.ndarray) -> float:
                if len(y_val) < 3:
                    return 1.0
                ms = []
                for ii in range(len(y_val)):
                    ci = 0.5 * (cov_v[ii] + cov_v[ii].T) + 1e-4 * np.eye(k_obj)
                    dv = y_val[ii] - mu_v[ii]
                    ms.append(float(dv @ np.linalg.solve(ci, dv)) / k_obj)
                return float(np.clip(np.mean(np.clip(ms, 0.15, 16.0)), 0.35, 8.0))

            def _score_model(mu_p: np.ndarray, cov_p: np.ndarray, p_hit: np.ndarray, tr_ms: float, in_ms: float) -> dict[str, float]:
                n_e = len(y_te)
                jnlls, covs, snlls = [], [], []
                for i in range(n_e):
                    ci = 0.5 * (cov_p[i] + cov_p[i].T) + 1e-4 * np.eye(k_obj)
                    diff = y_te[i] - mu_p[i]
                    _, ld = np.linalg.slogdet(ci)
                    jnlls.append(min(0.5 * (float(diff @ np.linalg.solve(ci, diff)) + float(ld) + k_obj * math.log(2.0 * math.pi)) / k_obj, 12.0))
                    covs.append(float(np.mean(np.abs(diff) <= 1.96 * np.sqrt(np.maximum(np.diag(ci), 1e-5)))))
                    c00 = max(float(ci[0, 0]), 1e-4)
                    ca0 = ci[1:, 0]
                    mu_s = mu_p[i, 1:] + ca0 * ((y_te[i, 0] - mu_p[i, 0]) / c00)
                    cs = 0.5 * ((ci[1:, 1:] - np.outer(ca0, ca0) / c00) + (ci[1:, 1:] - np.outer(ca0, ca0) / c00).T) + 1e-4 * np.eye(k_obj - 1)
                    da = y_te[i, 1:] - mu_s
                    _, lds = np.linalg.slogdet(cs)
                    snlls.append(min(0.5 * (float(da @ np.linalg.solve(cs, da)) + float(lds) + (k_obj - 1) * math.log(2.0 * math.pi)) / (k_obj - 1), 12.0))
                top_sel = np.argsort(-p_hit)[:k_top15]
                rec15 = float(coopt_te[top_sel].sum()) / max(float(coopt_te.sum()), 1.0)
                top5 = np.argsort(-p_hit)[: min(5, n_e)]
                # Decision utility: hit rate among top-5 picks (true expected precision at decision commit)
                util5 = float(np.mean(y_co_f[top5]))
                brier = float(np.mean((p_hit - y_co_f) ** 2))
                ece = _binary_ece(p_hit, y_co_f, n_bins=8)
                sp = float(np.mean([_safe_spearman(y_te[:, k], mu_p[:, k]) for k in range(k_obj)]))
                return {
                    "joint_nll": float(np.mean(jnlls)),
                    "schur_nll": float(np.mean(snlls)),
                    "cov95": float(np.mean(covs)),
                    "joint_event_brier": brier,
                    "joint_event_ece": ece,
                    "pareto_recall15": rec15,
                    "top5_decision_utility": util5,
                    "spearman": sp,
                    "train_ms": float(tr_ms),
                    "infer_ms": float(in_ms),
                    "total_ms": float(tr_ms + in_ms),
                }

            # 1 & 2. Independent POMA vs Coupled POMA-Laplace
            for m_nm, is_diag in [("independent_poma", True), ("coupled_poma_laplace", False)]:
                t_tr0 = time.perf_counter()
                torch.manual_seed(3300 + idx_ds * 11 + sd)
                mod = POMAModel(bio_dim=d_feat, prompt_dim=k_obj, hidden_dim=64, continuous_family="low_rank_mvn", covariance_rank=min(k_obj, 4), use_language=True, use_cross_assay_attn=(not is_diag), dropout=0.15)
                mod.contextualizer.bio_std.fit_tensor(x_fit_t, freeze=True)
                mod.contextualizer.prompt_std.fit_tensor(prm_eye, freeze=True)
                opt = torch.optim.AdamW(mod.parameters(), lr=2.5e-3, weight_decay=4e-2)
                mod.train()
                for _ in range(36):
                    opt.zero_grad()
                    h_tr = mod.encode_multiproperty_readout(x_fit_t, prm_eye)
                    if is_diag:
                        with torch.no_grad():
                            mod.cont_head.net[3].weight[2:].zero_()
                            mod.cont_head.net[3].bias[2:].zero_()
                    (-mod.cont_head.log_prob_masked(h_tr, y_fit_t, normalize_by_count=True).mean()).backward()
                    opt.step()
                    if is_diag:
                        with torch.no_grad():
                            mod.cont_head.net[3].weight[2:].zero_()
                            mod.cont_head.net[3].bias[2:].zero_()
                mod.eval()
                with torch.no_grad():
                    h_tr_e = mod.encode_multiproperty_readout(x_tr_t, prm_eye)
                    h_val_e = mod.encode_multiproperty_readout(x_val_t, prm_eye)
                lap = PretrainAnchoredLaplaceHead(mod.cont_head, prior_precision=2.5, epistemic_rank=16)
                lap.snapshot_pretrained_prior()
                lap.fit_laplace(h_tr_e, y_tr_t, prior_precision=2.5, update_mean=False, calibrate_scale=False)
                with torch.no_grad():
                    dec_v = lap.decompose_uncertainty(h_val_e)
                    mu_v = dec_v["mu"].numpy()
                    if is_diag:
                        cov_v = np.array([np.diag(dec_v["total_var"][ii].numpy()) for ii in range(len(y_val))], dtype=np.float64)
                    else:
                        cov_v = (torch.diag_embed(dec_v["diag_var"]) + dec_v["u_total"] @ dec_v["u_total"].transpose(-1, -2)).numpy().astype(np.float64)
                temp_s = _cal_temp(mu_v, cov_v)
                tr_ms = 1000.0 * (time.perf_counter() - t_tr0)

                t_in0 = time.perf_counter()
                with torch.no_grad():
                    h_te_e = mod.encode_multiproperty_readout(x_te_t, prm_eye)
                    dec = lap.decompose_uncertainty(h_te_e)
                    mu_p = dec["mu"].numpy().astype(np.float64)
                    if is_diag:
                        cov_p = np.array([temp_s * np.diag(dec["total_var"][ii].numpy()) for ii in range(len(te_idx))], dtype=np.float64)
                        std_m = torch.sqrt(temp_s * dec["total_var"])
                        p_hit = _log_ndtr_interval((lo_te_t - dec["mu"]) / std_m, (hi_te_t - dec["mu"]) / std_m).sum(dim=-1).exp().numpy()
                    else:
                        cov_p = temp_s * (torch.diag_embed(dec["diag_var"]) + dec["u_total"] @ dec["u_total"].transpose(-1, -2)).numpy().astype(np.float64)
                        lap.var_scale.fill_(temp_s)
                        p_hit = lap.log_region_prob(h_te_e, lo_te_t, hi_te_t, num_samples=64).exp().numpy()
                in_ms = 1000.0 * (time.perf_counter() - t_in0)
                sc = _score_model(mu_p, cov_p, p_hit, tr_ms, in_ms)
                for km, kv in sc.items():
                    acc[m_nm][km].append(kv)

            # 3. 5x Deep Ensemble
            t_tr0 = time.perf_counter()
            ens_mods, ens_mus_v, ens_covs_v = [], [], []
            for e_i in range(5):
                torch.manual_seed(3500 + idx_ds * 31 + sd * 7 + e_i)
                me = POMAModel(bio_dim=d_feat, prompt_dim=k_obj, hidden_dim=48, continuous_family="low_rank_mvn", covariance_rank=min(k_obj, 4), use_language=True, use_cross_assay_attn=True, dropout=0.15)
                me.contextualizer.bio_std.fit_tensor(x_fit_t, freeze=True)
                me.contextualizer.prompt_std.fit_tensor(prm_eye, freeze=True)
                opt_e = torch.optim.AdamW(me.parameters(), lr=2.5e-3, weight_decay=4e-2)
                me.train()
                for _ in range(30):
                    opt_e.zero_grad()
                    (-me.cont_head.log_prob_masked(me.encode_multiproperty_readout(x_fit_t, prm_eye), y_fit_t, normalize_by_count=True).mean()).backward()
                    opt_e.step()
                me.eval()
                ens_mods.append(me)
                with torch.no_grad():
                    mu_vm, cov_vm = me.cont_head.full_covariance(me.encode_multiproperty_readout(x_val_t, prm_eye))
                    ens_mus_v.append(mu_vm.numpy())
                    ens_covs_v.append(cov_vm.numpy())
            mu_ev = np.mean(ens_mus_v, axis=0)
            cov_ev = np.mean(ens_covs_v, axis=0)
            for e_i in range(5):
                dmv = ens_mus_v[e_i] - mu_ev
                cov_ev += np.einsum("nk,nl->nkl", dmv, dmv) / 5.0
            temp_e = _cal_temp(mu_ev, cov_ev)
            tr_ms = 1000.0 * (time.perf_counter() - t_tr0)

            t_in0 = time.perf_counter()
            ens_mus, ens_covs, ens_ph = [], [], []
            for me in ens_mods:
                with torch.no_grad():
                    hte_m = me.encode_multiproperty_readout(x_te_t, prm_eye)
                    mu_m, cov_m = me.cont_head.full_covariance(hte_m)
                    ens_mus.append(mu_m.numpy())
                    ens_covs.append(cov_m.numpy())
                    ens_ph.append(me.cont_head.log_region_prob(hte_m, lo_te_t, hi_te_t, num_samples=48).exp().numpy())
            mu_ens = np.mean(ens_mus, axis=0).astype(np.float64)
            cov_ens = np.mean(ens_covs, axis=0).astype(np.float64)
            for e_i in range(5):
                dm = ens_mus[e_i] - mu_ens
                cov_ens += np.einsum("nk,nl->nkl", dm, dm) / 5.0
            cov_ens = temp_e * cov_ens
            p_ens = np.mean(ens_ph, axis=0).astype(np.float64)
            in_ms = 1000.0 * (time.perf_counter() - t_in0)
            for km, kv in _score_model(mu_ens, cov_ens, p_ens, tr_ms, in_ms).items():
                acc["deep_ensemble_5x"][km].append(kv)

            # 4. Representation-Tuned MOGP
            t_tr0 = time.perf_counter()
            gp = RepresentationTunedMOGP(proj_dim=min(14, d_feat), max_obs_exact=700)
            gp.fit(x_tr, y_tr)
            tr_ms = 1000.0 * (time.perf_counter() - t_tr0)
            t_in0 = time.perf_counter()
            mu_g, cov_g = gp.predict(x_te)
            p_g = gp.hit_probs_with_obs(mu_g, cov_g, lo_arr, hi_arr, list(range(k_obj)), n_mc=48, seed=3700 + sd)
            in_ms = 1000.0 * (time.perf_counter() - t_in0)
            for km, kv in _score_model(mu_g, cov_g, p_g, tr_ms, in_ms).items():
                acc["tuned_mogp"][km].append(kv)

            # 5. Native MTLMPO-2026 BLL (sPCA + Multitask BLL)
            mu_b1, cov_b1, tr_b1, in_b1 = _fit_and_predict_native_bll(x_fit, y_fit, x_val, y_val, x_tr, y_tr, x_te, seed=3800 + idx_ds * 17 + sd)
            sd_b1 = np.sqrt(np.maximum(np.diagonal(cov_b1, axis1=-2, axis2=-1), 1e-5))
            p_b1 = np.prod(np.clip(sp_norm.cdf((hi_arr - mu_b1) / sd_b1) - sp_norm.cdf((lo_arr - mu_b1) / sd_b1), 1e-12, 1.0), axis=-1)
            for km, kv in _score_model(mu_b1, cov_b1, p_b1, tr_b1, in_b1).items():
                acc["native_mtlmpo_bll_spca"][km].append(kv)

            # 6. Native MTLMPO-2026 BLL (One-Hot + sPCA + Multitask BLL)
            mu_b2, cov_b2, tr_b2, in_b2 = _fit_and_predict_native_bll(xoh_fit, y_fit, xoh_val, y_val, xoh_tr, y_tr, xoh_te, seed=3900 + idx_ds * 17 + sd)
            sd_b2 = np.sqrt(np.maximum(np.diagonal(cov_b2, axis1=-2, axis2=-1), 1e-5))
            p_b2 = np.prod(np.clip(sp_norm.cdf((hi_arr - mu_b2) / sd_b2) - sp_norm.cdf((lo_arr - mu_b2) / sd_b2), 1e-12, 1.0), axis=-1)
            for km, kv in _score_model(mu_b2, cov_b2, p_b2, tr_b2, in_b2).items():
                acc["native_mtlmpo_bll_onehot"][km].append(kv)

            # 7. Native MTLMPO-2026 MC-Dropout (sPCA + MCD)
            mu_mc, cov_mc, tr_mc, in_mc = _fit_and_predict_native_mcd(x_fit, y_fit, x_val, y_val, x_te, seed=4000 + idx_ds * 17 + sd)
            p_mc = _fast_gaussian_box_probs(mu_mc, cov_mc, lo_arr, hi_arr, list(range(k_obj)), n_mc=64, seed=4050 + sd)
            for km, kv in _score_model(mu_mc, cov_mc, p_mc, tr_mc, in_mc).items():
                acc["native_mtlmpo_mcd_spca"][km].append(kv)

        per_ds[ds_name] = {
            "n_orig": n_orig,
            "n_eval": n_v,
            "k_properties": k_obj,
            "max_abs_corr": max_abs_r,
            "corr_regime": corr_reg,
            "size_regime": size_reg,
            "dim_regime": dim_reg,
            "methods": {m: {km: float(np.mean(acc[m][km])) for km in metric_keys} for m in methods},
        }
        if (idx_ds + 1) % 9 == 0 or idx_ds == len(csv_paths) - 1:
            dm = per_ds[ds_name]["methods"]
            print(
                f"  [Exp B {idx_ds+1}/27 | RSS={_rss_mb():.0f}MB] {ds_name} (N={n_orig}, K={k_obj}): "
                f"POMA-Lap={dm['coupled_poma_laplace']['joint_nll']:.2f} vs "
                f"BLL-sPCA={dm['native_mtlmpo_bll_spca']['joint_nll']:.2f} vs "
                f"BLL-OH={dm['native_mtlmpo_bll_onehot']['joint_nll']:.2f} vs "
                f"MCD={dm['native_mtlmpo_mcd_spca']['joint_nll']:.2f} vs "
                f"5xEns={dm['deep_ensemble_5x']['joint_nll']:.2f}",
                flush=True,
            )

    def _agg(ds_list: list[str]) -> dict[str, Any]:
        out_m = {}
        for m in methods:
            out_m[m] = {}
            for km in metric_keys:
                vals = [per_ds[d]["methods"][m][km] for d in ds_list]
                mn, se = _mean_se(vals)
                out_m[m][km] = mn
                out_m[m][f"{km}_se"] = se
        c_nll = np.array([per_ds[d]["methods"]["coupled_poma_laplace"]["joint_nll"] for d in ds_list])
        c_br = np.array([per_ds[d]["methods"]["coupled_poma_laplace"]["joint_event_brier"] for d in ds_list])
        c_ut = np.array([per_ds[d]["methods"]["coupled_poma_laplace"]["top5_decision_utility"] for d in ds_list])
        return {
            "n_datasets": len(ds_list),
            "methods": out_m,
            "paired_nll_vs_bll_spca": _paired_wilcoxon_and_ci(np.array([per_ds[d]["methods"]["native_mtlmpo_bll_spca"]["joint_nll"] for d in ds_list]) - c_nll),
            "paired_nll_vs_bll_onehot": _paired_wilcoxon_and_ci(np.array([per_ds[d]["methods"]["native_mtlmpo_bll_onehot"]["joint_nll"] for d in ds_list]) - c_nll),
            "paired_nll_vs_mcd": _paired_wilcoxon_and_ci(np.array([per_ds[d]["methods"]["native_mtlmpo_mcd_spca"]["joint_nll"] for d in ds_list]) - c_nll),
            "paired_nll_vs_ens5": _paired_wilcoxon_and_ci(np.array([per_ds[d]["methods"]["deep_ensemble_5x"]["joint_nll"] for d in ds_list]) - c_nll),
            "paired_brier_vs_bll_spca": _paired_wilcoxon_and_ci(np.array([per_ds[d]["methods"]["native_mtlmpo_bll_spca"]["joint_event_brier"] for d in ds_list]) - c_br),
            "paired_brier_vs_ens5": _paired_wilcoxon_and_ci(np.array([per_ds[d]["methods"]["deep_ensemble_5x"]["joint_event_brier"] for d in ds_list]) - c_br),
            "paired_util5_vs_ens5": _paired_wilcoxon_and_ci(c_ut - np.array([per_ds[d]["methods"]["deep_ensemble_5x"]["top5_decision_utility"] for d in ds_list])),
        }

    all_ds = sorted(per_ds.keys())
    out = {
        "overall_27": _agg(all_ds),
        "by_size_regime": {r: _agg([d for d in all_ds if per_ds[d]["size_regime"] == r]) for r in ("small_N", "med_N", "large_N")},
        "by_dim_regime": {r: _agg([d for d in all_ds if per_ds[d]["dim_regime"] == r]) for r in ("K2", "K3_4", "K5plus")},
        "by_corr_regime": {r: _agg([d for d in all_ds if per_ds[d]["corr_regime"] == r]) for r in ("low_corr", "med_corr", "high_corr")},
        "per_dataset": per_ds,
        "elapsed_sec": time.time() - t0,
    }
    _save_ckpt("exp_b_mtlmpo_bll", out)
    sm = out["overall_27"]["methods"]
    print(
        f"[Exp B done in {out['elapsed_sec']:.1f}s | RSS={_rss_mb():.0f}MB] 27-DS Joint NLL / Brier / Time(ms): "
        f"POMA-Lap={sm['coupled_poma_laplace']['joint_nll']:.3f}/{sm['coupled_poma_laplace']['joint_event_brier']:.3f}/{sm['coupled_poma_laplace']['total_ms']:.0f}ms | "
        f"BLL-sPCA={sm['native_mtlmpo_bll_spca']['joint_nll']:.3f}/{sm['native_mtlmpo_bll_spca']['joint_event_brier']:.3f}/{sm['native_mtlmpo_bll_spca']['total_ms']:.0f}ms | "
        f"BLL-OH={sm['native_mtlmpo_bll_onehot']['joint_nll']:.3f}/{sm['native_mtlmpo_bll_onehot']['joint_event_brier']:.3f} | "
        f"MCD={sm['native_mtlmpo_mcd_spca']['joint_nll']:.3f} | "
        f"5xEns={sm['deep_ensemble_5x']['joint_nll']:.3f}/{sm['deep_ensemble_5x']['joint_event_brier']:.3f}/{sm['deep_ensemble_5x']['total_ms']:.0f}ms",
        flush=True,
    )
    gc.collect()
    return out


# ==============================================================================
# EXPERIMENT C (PRIORITY 3): WHY COVARIANCE HURTS & ADAPTIVE SHRINKAGE
# ==============================================================================


def exp_c_covariance_failure_and_shrinkage() -> dict[str, Any]:
    cached = _load_ckpt("exp_c_cov_shrinkage")
    if cached is not None:
        print("[Exp C] Loaded cached result from checkpoint.", flush=True)
        return cached

    t0 = time.time()
    print("[Exp C] Diagnosing unseen-lineage covariance failure modes & testing zero-leakage Adaptive Covariance Shrinkage...", flush=True)
    m06 = _load_script_module("06_pretrain_and_finetune_antibodies.py", "m06_c")
    m21 = _load_script_module("21_run_v43_voi_cov_sampling_camap.py", "m21_c")

    # 1. Load GDPa1 (pretrained)
    bank = np.load(EMBEDDINGS_DIR / "antibody_scaled_multitoken_3d_distilled_v2.npz", allow_pickle=True)
    ab_prm = np.load(EMBEDDINGS_DIR / "antibody_prompt_embeddings.npz", allow_pickle=True)
    gd_props = [str(x) for x in ab_prm["gdpa1_props"]]
    prm_mean, prm_pcs = m06.fit_abtt_prompt_operator(bank["pt_qwen_raw"], n_remove=2)
    gd_qwen = torch.tensor(m06.apply_abtt_prompt_operator(ab_prm["gdpa1_qwen"], prm_mean, prm_pcs), dtype=torch.float32)
    gd_toks = torch.tensor(bank["gdpa1_toks"].astype(np.float32))
    gd_emb_flat = gd_toks.mean(dim=1).numpy().astype(np.float64)
    del bank
    gc.collect()

    gd_df = pd.read_csv(PROCESSED_DATA_DIR / "antibodies" / "gdpa1_curated.csv")
    gd_raw = gd_df[gd_props].to_numpy(dtype=np.float64)
    gd_norm, _ = m06._build_canonical_eval_targets(gd_raw)
    gd_obs = np.isfinite(gd_raw)
    gd_folds = gd_df["hierarchical_cluster_fold"].to_numpy(dtype=np.int64)
    gd_key_cols = [0, 2, 4, 6, 9, 11]
    gd_cond_cols = [4, 6, 9]
    gd_targ_cols = [0, 2, 3, 5, 7, 8, 10, 11, 12]
    gd_lo = np.full(len(gd_props), -0.35, dtype=np.float64)
    gd_hi = np.full(len(gd_props), 10.0, dtype=np.float64)
    gd_coopt = np.all(np.where(gd_obs[:, gd_key_cols], gd_norm[:, gd_key_cols] >= gd_lo[None, gd_key_cols], True), axis=1) & (gd_obs[:, gd_key_cols].sum(axis=1) >= 4)

    # 2. Load AIntibody (lineage-disjoint)
    ain = m21._load_aintibody_setup()
    ain_folds = m21._assign_group_folds(ain["df"]["lineage_cluster"].astype(str).to_numpy(), n_folds=5)
    ain_key_cols = [0, 5, 6, 7, 8, 9]
    ain_cond_cols = [5, 7, 9]
    ain_targ_cols = [0, 1, 2, 3, 6, 8]
    ain_lo = np.full(len(AINTIBODY_CONT_COLS), -0.60, dtype=np.float64)
    for col_j, raw_cut in {0: 9.0, 5: -13.8, 6: -5.05, 7: 65.0, 8: 73.5, 9: -6.2}.items():
        vj = ain["df"][AINTIBODY_CONT_COLS[col_j]].dropna().to_numpy(dtype=np.float64)
        ain_lo[col_j] = float((raw_cut - vj.mean()) / max(vj.std(), 1e-4))
    ain_hi = np.full(len(AINTIBODY_CONT_COLS), 10.0, dtype=np.float64)
    ain_coopt = ain["coopt_mask"].astype(bool)
    ain_emb_flat = ain["emb_1920"].astype(np.float64)

    pt_sd = torch.load(EMBEDDINGS_DIR / "ab_scaled_pretrained_poma_lowrank_mvn_v2.pt", map_location="cpu", weights_only=True)

    datasets_cfg = [
        {
            "name": "GDPa1_lineage_disjoint",
            "toks": gd_toks,
            "prm": gd_qwen,
            "emb_flat": gd_emb_flat,
            "y_np": gd_norm,
            "obs_np": gd_obs,
            "folds": gd_folds,
            "key_cols": gd_key_cols,
            "cond_cols": gd_cond_cols,
            "targ_cols": gd_targ_cols,
            "lo": gd_lo,
            "hi": gd_hi,
            "coopt": gd_coopt,
            "hidden_dim": 256,
            "cov_rank": 6,
            "pretrained_sd": pt_sd,
            "h_pre": None,
        },
        {
            "name": "AIntibody_lineage_disjoint",
            "toks": ain["toks_t"],
            "prm": ain["prm_t"],
            "emb_flat": ain_emb_flat,
            "y_np": ain["y_z"],
            "obs_np": ain["obs_mask"],
            "folds": ain_folds,
            "key_cols": ain_key_cols,
            "cond_cols": ain_cond_cols,
            "targ_cols": ain_targ_cols,
            "lo": ain_lo,
            "hi": ain_hi,
            "coopt": ain_coopt,
            "hidden_dim": 192,
            "cov_rank": 6,
            "pretrained_sd": None,
            "h_pre": ain["h_t"],
        },
    ]

    def _cosine_nn_dist(x_q: np.ndarray, x_ref: np.ndarray) -> np.ndarray:
        qn = x_q / np.maximum(np.linalg.norm(x_q, axis=1, keepdims=True), 1e-8)
        rn = x_ref / np.maximum(np.linalg.norm(x_ref, axis=1, keepdims=True), 1e-8)
        sim = qn @ rn.T
        return 1.0 - np.max(sim, axis=1)

    def _cov_features(emb_q: np.ndarray, emb_ref: np.ndarray, mu_q: np.ndarray, cov_q: np.ndarray, lo_v: np.ndarray, key_c: list[int]) -> np.ndarray:
        d_nn = _cosine_nn_dist(emb_q, emb_ref)
        k = len(key_c)
        avg_abs_corr = np.zeros(len(mu_q), dtype=np.float64)
        mean_sd = np.zeros(len(mu_q), dtype=np.float64)
        min_margin = np.zeros(len(mu_q), dtype=np.float64)
        for i in range(len(mu_q)):
            ck = cov_q[i][np.ix_(key_c, key_c)]
            sd_i = np.sqrt(np.maximum(np.diag(ck), 1e-6))
            corr_i = ck / np.outer(sd_i, sd_i)
            off = np.abs(corr_i[np.triu_indices(k, k=1)])
            avg_abs_corr[i] = float(np.mean(off))
            mean_sd[i] = float(np.mean(sd_i))
            min_margin[i] = float(np.abs(np.min((mu_q[i, key_c] - lo_v[key_c]) / sd_i)))
        return np.stack([d_nn, mean_sd, avg_abs_corr, min_margin], axis=1)

    def _disagreement_eval(p_cand: np.ndarray, p_ref_ind: np.ndarray, y_co: np.ndarray, subset_mask: np.ndarray | None = None) -> dict[str, Any]:
        if subset_mask is None:
            subset_mask = np.ones(len(y_co), dtype=bool)
        pos = np.where((y_co == 1) & subset_mask)[0]
        neg = np.where((y_co == 0) & subset_mask)[0]
        wins, tot = 0, 0
        for i in pos:
            for j in neg:
                dc = float(p_cand[i] - p_cand[j])
                di = float(p_ref_ind[i] - p_ref_ind[j])
                if dc * di < -1e-12:
                    tot += 1
                    if dc > 0.0:
                        wins += 1
        wr = float(wins) / max(tot, 1) if tot > 0 else 0.5
        pval = float(binomtest(wins, tot, p=0.5, alternative="two-sided").pvalue) if tot > 0 else 1.0
        return {"n_pairs": int(tot), "wins": int(wins), "win_rate": wr, "binom_p": pval}

    out_c: dict[str, Any] = {}
    for cfg in datasets_cfg:
        dname = cfg["name"]
        y_np, obs_np, folds = cfg["y_np"], cfg["obs_np"], cfg["folds"]
        key_c, cond_c, targ_c = cfg["key_cols"], cfg["cond_cols"], cfg["targ_cols"]
        lo_v, hi_v, y_co = cfg["lo"], cfg["hi"], cfg["coopt"].astype(np.int64)
        n_tot, k_dim = y_np.shape
        uniq_folds = sorted(int(f) for f in np.unique(folds))

        oof_mu = np.zeros((n_tot, k_dim), dtype=np.float64)
        oof_cov_full = np.zeros((n_tot, k_dim, k_dim), dtype=np.float64)
        oof_cov_ind = np.zeros((n_tot, k_dim, k_dim), dtype=np.float64)
        oof_cov_global_sh = np.zeros((n_tot, k_dim, k_dim), dtype=np.float64)
        oof_cov_dist_sh = np.zeros((n_tot, k_dim, k_dim), dtype=np.float64)
        oof_cov_adapt_sh = np.zeros((n_tot, k_dim, k_dim), dtype=np.float64)
        oof_cov_true_global = np.zeros((n_tot, k_dim, k_dim), dtype=np.float64)

        oof_lam_global = np.zeros(n_tot, dtype=np.float64)
        oof_lam_dist = np.zeros(n_tot, dtype=np.float64)
        oof_lam_adapt = np.zeros(n_tot, dtype=np.float64)
        oof_feats = np.zeros((n_tot, 4), dtype=np.float64)

        for fi, fval in enumerate(uniq_folds):
            te_idx = np.where(folds == fval)[0]
            tr_idx = np.where(folds != fval)[0]
            tr_t, te_t = torch.tensor(tr_idx, dtype=torch.long), torch.tensor(te_idx, dtype=torch.long)

            torch.manual_seed(3100 + fi)
            if cfg["pretrained_sd"] is not None:
                mod = POMAModel(bio_dim=cfg["toks"].shape[-1], prompt_dim=cfg["prm"].shape[-1], hidden_dim=256, continuous_family="low_rank_mvn", covariance_rank=8, num_endpoints_for_id_ablation=134, use_language=True, use_cross_assay_attn=True, dropout=0.12)
                mod.load_state_dict(cfg["pretrained_sd"], strict=True)
                mod.contextualizer.bio_std.fit_tensor(cfg["toks"][tr_t], freeze=True)
                mod.eval()
                with torch.no_grad():
                    h_tr = mod.encode_multiproperty_readout(cfg["toks"][tr_t], cfg["prm"])
                    h_te = mod.encode_multiproperty_readout(cfg["toks"][te_t], cfg["prm"])
                lr_head = copy.deepcopy(mod.cont_head)
            else:
                h_tr = cfg["h_pre"][tr_t]
                h_te = cfg["h_pre"][te_t]
                lr_head = LowRankMVNDensityHead(hidden_dim=192, rank=cfg["cov_rank"], min_var=0.12)

            y_tr_t = torch.tensor(y_np[tr_idx], dtype=torch.float32)
            m_tr_t = torch.tensor(obs_np[tr_idx], dtype=torch.bool)

            # Group-aware internal validation split inside `tr_idx` (hold out 1 training lineage fold -> mimics unseen-lineage shift!)
            tr_sub_folds = folds[tr_idx]
            uniq_tr_f = sorted(int(x) for x in np.unique(tr_sub_folds))
            iv_fold = uniq_tr_f[fi % len(uniq_tr_f)]
            iv_mask_loc = tr_sub_folds == iv_fold
            iv_loc = torch.tensor(np.where(iv_mask_loc)[0], dtype=torch.long)
            it_loc = torch.tensor(np.where(~iv_mask_loc)[0], dtype=torch.long)

            torch.manual_seed(3300 + fi)
            init_p = [p.detach().clone() for p in lr_head.parameters()]
            opt = torch.optim.AdamW(lr_head.parameters(), lr=1.5e-3 if cfg["pretrained_sd"] is not None else 2.0e-3, weight_decay=2.5e-2)
            lr_head.train()
            for _ in range(75 if cfg["pretrained_sd"] is not None else 95):
                opt.zero_grad()
                loss = -lr_head.log_prob_masked(h_tr[it_loc], y_tr_t[it_loc], m_tr_t[it_loc], normalize_by_count=True).mean()
                if cfg["pretrained_sd"] is not None:
                    loss = loss + 0.015 * sum((p - p0).pow(2).sum() for p, p0 in zip(lr_head.parameters(), init_p))
                loss.backward()
                opt.step()
            lr_head.eval()

            with torch.no_grad():
                mu_iv_t, cov_iv_t = lr_head.full_covariance(h_tr[iv_loc])
                mu_iv = mu_iv_t.numpy().astype(np.float64)
                cov_iv = cov_iv_t.numpy().astype(np.float64)
                res_iv = y_np[tr_idx][iv_mask_loc] - mu_iv
                var_iv = np.diagonal(cov_iv, axis1=-2, axis2=-1)
                m_iv = obs_np[tr_idx][iv_mask_loc]
                scale_lr = float(np.clip(np.mean((res_iv[m_iv] ** 2) / np.maximum(var_iv[m_iv], 1e-4)), 0.5, 4.0))
                cov_iv = cov_iv * scale_lr

                mu_te_t, cov_te_t = lr_head.full_covariance(h_te)
                mu_te = mu_te_t.numpy().astype(np.float64)
                cov_te = cov_te_t.numpy().astype(np.float64) * scale_lr

            # Features strictly from training embeddings (inner-train for inner-val; full train for test)
            f_iv = _cov_features(cfg["emb_flat"][tr_idx][iv_mask_loc], cfg["emb_flat"][tr_idx][~iv_mask_loc], mu_iv, cov_iv, lo_v, key_c)
            f_te = _cov_features(cfg["emb_flat"][te_idx], cfg["emb_flat"][tr_idx], mu_te, cov_te, lo_v, key_c)

            # Fit 3 strictly zero-leakage validation shrinkage rules on inner-lineage-held-out validation split!
            sh_glob = AdaptiveCovarianceShrinkage(mode="global")
            sh_glob.fit(f_iv, y_np[tr_idx][iv_mask_loc], m_iv, mu_iv, cov_iv, cond_cols=cond_c, targ_cols=targ_c, cond_weight=0.4)
            sh_dist = AdaptiveCovarianceShrinkage(mode="distance_monotone", l2_reg=0.25)
            sh_dist.fit(f_iv, y_np[tr_idx][iv_mask_loc], m_iv, mu_iv, cov_iv, cond_cols=cond_c, targ_cols=targ_c, cond_weight=0.4)
            sh_adapt = AdaptiveCovarianceShrinkage(mode="adaptive_logistic", l2_reg=0.35)
            sh_adapt.fit(f_iv, y_np[tr_idx][iv_mask_loc], m_iv, mu_iv, cov_iv, cond_cols=cond_c, targ_cols=targ_c, cond_weight=0.4)

            cov_te_g, lam_g = sh_glob.transform(f_te, cov_te)
            cov_te_d, lam_d = sh_dist.transform(f_te, cov_te)
            cov_te_a, lam_a = sh_adapt.transform(f_te, cov_te)

            # Counterfactual oracle empirical correlation matrix from held-out true residuals (diagnostic ONLY!)
            emp_corr = np.eye(k_dim, dtype=np.float64)
            for a_k in range(k_dim):
                for b_k in range(a_k + 1, k_dim):
                    ok_ab = obs_np[tr_idx, a_k] & obs_np[tr_idx, b_k]
                    if ok_ab.sum() >= 10:
                        r_ab = float(np.corrcoef(y_np[tr_idx][ok_ab, a_k], y_np[tr_idx][ok_ab, b_k])[0, 1])
                        if np.isfinite(r_ab):
                            emp_corr[a_k, b_k] = r_ab
                            emp_corr[b_k, a_k] = r_ab
            vals_e, vecs_e = np.linalg.eigh(emp_corr)
            emp_corr_pd = vecs_e @ np.diag(np.maximum(vals_e, 0.05)) @ vecs_e.T
            de_sd = np.sqrt(np.diag(emp_corr_pd))
            emp_corr_pd /= np.outer(de_sd, de_sd)

            cov_te_ind = apply_covariance_shrinkage(cov_te, 0.0)
            cov_te_trgl = np.zeros_like(cov_te)
            for i_l in range(len(te_idx)):
                sd_l = np.sqrt(np.maximum(np.diag(cov_te[i_l]), 1e-5))
                cov_te_trgl[i_l] = emp_corr_pd * np.outer(sd_l, sd_l)

            oof_mu[te_idx] = mu_te
            oof_cov_full[te_idx] = cov_te
            oof_cov_ind[te_idx] = cov_te_ind
            oof_cov_global_sh[te_idx] = cov_te_g
            oof_cov_dist_sh[te_idx] = cov_te_d
            oof_cov_adapt_sh[te_idx] = cov_te_a
            oof_cov_true_global[te_idx] = cov_te_trgl
            oof_lam_global[te_idx] = lam_g
            oof_lam_dist[te_idx] = lam_d
            oof_lam_adapt[te_idx] = lam_a
            oof_feats[te_idx] = f_te

        # Evaluate ALL treatments strictly fixing IDENTICAL `oof_mu` and IDENTICAL `diag(oof_cov)`!
        cov_map = {
            "independent_lam0": oof_cov_ind,
            "full_coupled_lam1": oof_cov_full,
            "global_val_shrinkage": oof_cov_global_sh,
            "distance_monotone_shrinkage": oof_cov_dist_sh,
            "adaptive_logistic_shrinkage": oof_cov_adapt_sh,
            "train_empirical_corr_oracle": oof_cov_true_global,
        }
        p_map = {nm: _fast_gaussian_box_probs(oof_mu, c_m, lo_v, hi_v, key_c, n_mc=1024, seed=5100) for nm, c_m in cov_map.items()}
        treat_res: dict[str, Any] = {}
        for nm, c_m in cov_map.items():
            jnll = _joint_mvn_nll_masked(y_np, obs_np, oof_mu, c_m)
            cnll, crho, p_cond3 = _schur_conditional_nll_and_box(y_np, obs_np, oof_mu, c_m, cond_c, targ_c, lo_v, hi_v, key_c, n_mc=512, seed=5200)
            p_unc = p_map[nm]
            dis_unc = _disagreement_eval(p_unc, p_map["independent_lam0"], y_co) if nm != "independent_lam0" else {"n_pairs": 0, "wins": 0, "win_rate": 0.5, "binom_p": 1.0}
            dis_c3 = _disagreement_eval(p_cond3, _schur_conditional_nll_and_box(y_np, obs_np, oof_mu, oof_cov_ind, cond_c, targ_c, lo_v, hi_v, key_c, n_mc=512, seed=5200)[2], y_co) if nm != "independent_lam0" else {"n_pairs": 0, "wins": 0, "win_rate": 0.5, "binom_p": 1.0}
            lam_vec = oof_lam_global if nm == "global_val_shrinkage" else (oof_lam_dist if nm == "distance_monotone_shrinkage" else (oof_lam_adapt if nm == "adaptive_logistic_shrinkage" else (np.zeros(n_tot) if nm == "independent_lam0" else np.ones(n_tot))))
            treat_res[nm] = {
                "joint_nll": jnll,
                "cond3_nll": cnll,
                "cond3_rho": crho,
                "uncond_box_brier": float(np.mean((p_unc - y_co) ** 2)),
                "uncond_box_ece": _binary_ece(p_unc, y_co),
                "cond3_box_brier": float(np.mean((p_cond3 - y_co) ** 2)),
                "uncond_disagreement": dis_unc,
                "cond3_disagreement": dis_c3,
                "mean_lambda": float(np.mean(lam_vec)),
                "std_lambda": float(np.std(lam_vec)),
            }

        # --- PART C1: 5-AXIS MECHANISTIC FAILURE-MODE DIAGNOSTICS (Full Coupled vs Indep, IDENTICAL means/vars) ---
        # Axis 1: Mean prediction error on key assays (RMSE across observed key assays)
        mean_err = np.array([
            math.sqrt(float(np.mean((y_np[i, [c for c in key_c if obs_np[i, c]]] - oof_mu[i, [c for c in key_c if obs_np[i, c]]]) ** 2)))
            if any(obs_np[i, c] for c in key_c) else 0.0
            for i in range(n_tot)
        ])
        # Axis 2: Number of observed screening assays conditioned via Schur (m = 0, 1, 2, 3)
        by_m_obs = {}
        for m_cnt in (0, 1, 2, 3):
            sub_c = cond_c[:m_cnt]
            cn_c, cr_c, pb_c = _schur_conditional_nll_and_box(y_np, obs_np, oof_mu, oof_cov_full, sub_c, targ_c, lo_v, hi_v, key_c, n_mc=512, seed=5300 + m_cnt)
            cn_i, cr_i, pb_i = _schur_conditional_nll_and_box(y_np, obs_np, oof_mu, oof_cov_ind, sub_c, targ_c, lo_v, hi_v, key_c, n_mc=512, seed=5300 + m_cnt)
            cn_a, cr_a, pb_a = _schur_conditional_nll_and_box(y_np, obs_np, oof_mu, oof_cov_adapt_sh, sub_c, targ_c, lo_v, hi_v, key_c, n_mc=512, seed=5300 + m_cnt)
            by_m_obs[f"m_{m_cnt}"] = {
                "full_coupled_nll": cn_c,
                "indep_nll": cn_i,
                "adapt_shrink_nll": cn_a,
                "full_coupled_brier": float(np.mean((pb_c - y_co) ** 2)),
                "indep_brier": float(np.mean((pb_i - y_co) ** 2)),
                "adapt_shrink_brier": float(np.mean((pb_a - y_co) ** 2)),
                "full_vs_indep_disagree": _disagreement_eval(pb_c, pb_i, y_co),
                "adapt_vs_indep_disagree": _disagreement_eval(pb_a, pb_i, y_co),
            }

        # Axes 1, 3, 4, 5: Tertile stratification of Full-Coupled vs Independent disagreement & NLL!
        def _stratify_axis(vec: np.ndarray, labels_t: tuple[str, str, str]) -> dict[str, Any]:
            q1, q2 = float(np.quantile(vec, 1.0 / 3.0)), float(np.quantile(vec, 2.0 / 3.0))
            masks = [vec <= q1, (vec > q1) & (vec <= q2), vec > q2]
            out_ax = {}
            for lbl, mk in zip(labels_t, masks):
                idx_s = np.where(mk)[0]
                out_ax[lbl] = {
                    "n": int(len(idx_s)),
                    "n_pos": int(y_co[idx_s].sum()),
                    "axis_mean": float(np.mean(vec[idx_s])) if len(idx_s) else 0.0,
                    "full_jnll": _joint_mvn_nll_masked(y_np[idx_s], obs_np[idx_s], oof_mu[idx_s], oof_cov_full[idx_s]),
                    "indep_jnll": _joint_mvn_nll_masked(y_np[idx_s], obs_np[idx_s], oof_mu[idx_s], oof_cov_ind[idx_s]),
                    "adapt_jnll": _joint_mvn_nll_masked(y_np[idx_s], obs_np[idx_s], oof_mu[idx_s], oof_cov_adapt_sh[idx_s]),
                    "full_brier": float(np.mean((p_map["full_coupled_lam1"][idx_s] - y_co[idx_s]) ** 2)),
                    "indep_brier": float(np.mean((p_map["independent_lam0"][idx_s] - y_co[idx_s]) ** 2)),
                    "adapt_brier": float(np.mean((p_map["adaptive_logistic_shrinkage"][idx_s] - y_co[idx_s]) ** 2)),
                    "mean_adapt_lambda": float(np.mean(oof_lam_adapt[idx_s])) if len(idx_s) else 0.0,
                    "mean_dist_lambda": float(np.mean(oof_lam_dist[idx_s])) if len(idx_s) else 0.0,
                    "full_vs_indep_disagree": _disagreement_eval(p_map["full_coupled_lam1"], p_map["independent_lam0"], y_co, mk),
                    "adapt_vs_indep_disagree": _disagreement_eval(p_map["adaptive_logistic_shrinkage"], p_map["independent_lam0"], y_co, mk),
                }
            return out_ax

        strat_axes = {
            "axis1_mean_pred_error": _stratify_axis(mean_err, ("low_err", "mid_err", "high_err")),
            "axis2_num_observed_screening_assays": by_m_obs,
            "axis3_dist_from_train_lineage": _stratify_axis(oof_feats[:, 0], ("near_lineage", "mid_lineage", "far_lineage")),
            "axis4_predicted_corr_strength": _stratify_axis(oof_feats[:, 2], ("weak_corr", "mod_corr", "strong_corr")),
            "axis5_dist_from_feas_threshold": _stratify_axis(oof_feats[:, 3], ("near_boundary", "mid_margin", "far_boundary")),
        }

        # --- 3-WAY COUNTERFACTUAL FAILURE ATTRIBUTION ---
        # Replace predicted means with noisy-oracle true means (y_np where observed, oof_mu where missing) to separate mean error from covariance error!
        mu_oracle = np.where(obs_np, y_np, oof_mu)
        p_orac_full = _fast_gaussian_box_probs(mu_oracle, oof_cov_full, lo_v, hi_v, key_c, n_mc=1024, seed=5400)
        p_orac_ind = _fast_gaussian_box_probs(mu_oracle, oof_cov_ind, lo_v, hi_v, key_c, n_mc=1024, seed=5400)
        counterfactual = {
            "pred_mean_learned_cov_vs_indep": treat_res["full_coupled_lam1"]["uncond_disagreement"],
            "pred_mean_train_emp_corr_vs_indep": treat_res["train_empirical_corr_oracle"]["uncond_disagreement"],
            "oracle_true_mean_learned_cov_vs_indep": _disagreement_eval(p_orac_full, p_orac_ind, y_co),
            "oracle_mean_full_brier": float(np.mean((p_orac_full - y_co) ** 2)),
            "oracle_mean_indep_brier": float(np.mean((p_orac_ind - y_co) ** 2)),
        }

        out_c[dname] = {
            "n_samples": int(n_tot),
            "n_cooptimal": int(y_co.sum()),
            "treatments": treat_res,
            "diagnostic_axes": strat_axes,
            "counterfactual_attribution": counterfactual,
        }
        print(
            f"  [Exp C {dname}] J-NLL: Full={treat_res['full_coupled_lam1']['joint_nll']:.3f}, "
            f"Indep={treat_res['independent_lam0']['joint_nll']:.3f}, "
            f"GlobalSh(lam={treat_res['global_val_shrinkage']['mean_lambda']:.2f})={treat_res['global_val_shrinkage']['joint_nll']:.3f}, "
            f"DistSh(lam={treat_res['distance_monotone_shrinkage']['mean_lambda']:.2f})={treat_res['distance_monotone_shrinkage']['joint_nll']:.3f}, "
            f"AdaptSh(lam={treat_res['adaptive_logistic_shrinkage']['mean_lambda']:.2f})={treat_res['adaptive_logistic_shrinkage']['joint_nll']:.3f} | "
            f"Cond3 Brier: Full={treat_res['full_coupled_lam1']['cond3_box_brier']:.4f}, Ind={treat_res['independent_lam0']['cond3_box_brier']:.4f}, Adapt={treat_res['adaptive_logistic_shrinkage']['cond3_box_brier']:.4f} | "
            f"Counterfactual TrueMean DisWin={100*counterfactual['oracle_true_mean_learned_cov_vs_indep']['win_rate']:.1f}% vs PredMean={100*counterfactual['pred_mean_learned_cov_vs_indep']['win_rate']:.1f}%",
            flush=True,
        )

    out_final = {"datasets": out_c, "elapsed_sec": time.time() - t0}
    _save_ckpt("exp_c_cov_shrinkage", out_final)
    del ain
    gc.collect()
    print(f"[Exp C done in {out_final['elapsed_sec']:.1f}s | RSS={_rss_mb():.0f}MB]", flush=True)
    return out_final


# ==============================================================================
# EXPERIMENT D (PRIORITY 4): V6 STRUCTURE-ADAPTIVE GENERATION + V47 CERTS
# ==============================================================================


def exp_d_v6_adaptive_generation_and_v47_certs(exp_a_res: dict[str, Any], exp_b_res: dict[str, Any]) -> dict[str, Any]:
    cached = _load_ckpt("exp_d_v6_generation")
    if cached is not None:
        print("[Exp D] Loaded cached result from checkpoint.", flush=True)
        return cached

    t0 = time.time()
    print("[Exp D] Running V6 Structure-Adaptive Generation on real AbLang2+POMA energies, complexity/fallback sweep, LOCO ProteinGuide, and V47 certs...", flush=True)
    m21 = _load_script_module("21_run_v43_voi_cov_sampling_camap.py", "m21_d")
    m22 = _load_script_module("22_run_scaling_sensitivity_and_lora_audit.py", "m22_d")

    ain_setup = m21._load_aintibody_setup()
    oracle = m21.FrozenAbLang2POMAEnergy(ain_setup)

    ain_df = ain_setup["df"]
    lead1 = ain_df.loc[ain_df["co_optimal_sub1nM"].fillna(False)].iloc[0]
    vh0, vl0, cdr3 = str(lead1["vh_clean"]), str(lead1["vl_clean"]), str(lead1["cdr3_h"])
    c_pos = vh0.find(cdr3)
    if c_pos < 0 or c_pos + 10 >= len(vh0) - 4:
        c_pos = max(len(vh0) - 22, 10)

    key_cols = [0, 5, 6, 7, 8, 9]
    lo_box = torch.full((10,), -0.55, dtype=torch.float64)
    lo_box[0] = 0.30
    lo_box[6] = 0.35
    hi_box = torch.full((10,), 10.0, dtype=torch.float64)
    act_box = torch.zeros((10,), dtype=torch.bool)
    for kc in key_cols:
        act_box[kc] = True
    eta_node = torch.zeros((6,), dtype=torch.float64)

    def _eval_ablang_energies(edit_pos: list[int], alphabets: list[list[str]], seq_tuples: list[tuple[int, ...]]) -> np.ndarray:
        pairs = []
        for tup in seq_tuples:
            vc = list(vh0)
            for li, pos in enumerate(edit_pos):
                vc[pos] = alphabets[li][tup[li]]
            pairs.append(("".join(vc), vl0))
        ev = oracle.eval_batch(pairs, editable_vh_positions=edit_pos, batch_size=32)
        mu_e = torch.tensor(ev["mu"], dtype=torch.float64)
        dv_e = torch.tensor(ev["diag_var"], dtype=torch.float64)
        u_e = torch.tensor(ev["u_factor"], dtype=torch.float64)
        std_e = torch.sqrt(torch.clamp(dv_e, min=1e-8))
        sh_e = torch.einsum("nkr,r->nk", u_e, eta_node)
        lp_e = _log_ndtr_interval((lo_box - mu_e - sh_e) / std_e, (hi_box - mu_e - sh_e) / std_e)
        log_h = (lp_e * act_box.double()).sum(dim=-1).numpy()
        return 0.25 * ev["log_w"] + log_h

    def _build_alphabets(edit_pos: list[int], a_size: int) -> list[list[str]]:
        base_ev = oracle.eval_batch([(vh0, vl0)], editable_vh_positions=edit_pos, batch_size=1)
        alphs = []
        for li, pos in enumerate(edit_pos):
            wt = vh0[pos]
            c_list = [wt]
            for ai in np.argsort(base_ev["site_logp"][0, li])[::-1]:
                aa = AA20[int(ai)]
                if aa not in c_list:
                    c_list.append(aa)
                if len(c_list) == a_size:
                    break
            alphs.append(c_list)
        return alphs

    samplers = [
        "local_mh",
        "v43_global_mh",
        "v6_aggregate_mh",
        "v6_conditional_adaptive_mh",
        "hybrid_local_global_mh",
    ]

    # --- PART D1: REAL FROZEN ABLANG2 + POMA NEURAL ENERGIES ---
    # 1) Enumerable L=4, A=4 (256 states)
    # 2) Larger Enumerable L=6, A=3 (729 states — nearly 3x larger real neural landscape with exact TV!)
    # 3) Live Non-Enumerable L=8, A=3 (6,561 states — live cached real AbLang2+POMA evaluations!)
    real_spaces_out: dict[str, Any] = {}

    for sp_name, l_s, a_s, r_s, is_enum, b_tot, n_sd in [
        ("real_ablang2_L4_A4_256", 4, 4, 1, True, 1200, 6),
        ("real_ablang2_L6_A3_729", 6, 3, 2, True, 1200, 6),
    ]:
        edit_pos = list(range(c_pos, c_pos + l_s))
        alphs = _build_alphabets(edit_pos, a_s)
        all_t = list(product(range(a_s), repeat=l_s))
        all_e = _eval_ablang_energies(edit_pos, alphs, all_t)
        e_map = {t: float(e) for t, e in zip(all_t, all_e)}
        best_true_e = float(np.max(all_e))

        m_res: dict[str, Any] = {}
        for meth in samplers:
            accs, esss, tvs, modes, bests, setups, certs, falls, uniqs = [], [], [], [], [], [], [], [], []
            for sd in range(1, n_sd + 1):
                r_out = v6_structure_adaptive_proposal_and_mh(
                    l_sites=l_s,
                    a_size=a_s,
                    energy_fn=lambda s, em=e_map: em[s],
                    method=meth,
                    total_budget=b_tot,
                    rank=r_s,
                    pilot_budget=64,
                    cert_ess_min=0.12,
                    cert_acc_min=0.20,
                    seed=7100 + l_s * 100 + sd * 13,
                    enumerable_energies=all_e,
                    enumerable_tuples=all_t,
                )
                accs.append(r_out["accept_rate"])
                esss.append(r_out["ess_per_100_calls"])
                tvs.append(r_out["tv_error"])
                modes.append(r_out["top25_modes_recovered"])
                bests.append(r_out["best_energy"] - best_true_e)
                setups.append(r_out["setup_calls"] + r_out["pilot_calls"])
                certs.append(1.0 if r_out["certified"] else 0.0)
                falls.append(1.0 if r_out["fell_back_to_local"] else 0.0)
                uniqs.append(r_out["unique_post_seqs"])
            m_res[meth] = {
                "accept_rate": _mean_se(accs)[0],
                "accept_rate_se": _mean_se(accs)[1],
                "ess_per_100_calls": _mean_se(esss)[0],
                "ess_per_100_calls_se": _mean_se(esss)[1],
                "tv_error": _mean_se(tvs)[0],
                "tv_error_se": _mean_se(tvs)[1],
                "top25_modes": _mean_se(modes)[0],
                "best_gap_to_global_opt": _mean_se(bests)[0],
                "setup_plus_pilot_calls": _mean_se(setups)[0],
                "cert_pass_rate": float(np.mean(certs)),
                "fallback_rate": float(np.mean(falls)),
                "unique_post_seqs": _mean_se(uniqs)[0],
            }
        real_spaces_out[sp_name] = {"L": l_s, "A": a_s, "n_states": len(all_t), "budget": b_tot, "methods": m_res}
        print(
            f"  [Exp D1 {sp_name} | RSS={_rss_mb():.0f}MB] ESS/100 (TV): "
            f"Local={m_res['local_mh']['ess_per_100_calls']:.1f} ({m_res['local_mh']['tv_error']:.3f}), "
            f"V43={m_res['v43_global_mh']['ess_per_100_calls']:.1f} ({m_res['v43_global_mh']['tv_error']:.3f}), "
            f"V6-Agg={m_res['v6_aggregate_mh']['ess_per_100_calls']:.1f} ({m_res['v6_aggregate_mh']['tv_error']:.3f}), "
            f"V6-Cond={m_res['v6_conditional_adaptive_mh']['ess_per_100_calls']:.1f} ({m_res['v6_conditional_adaptive_mh']['tv_error']:.3f}), "
            f"Hybrid={m_res['hybrid_local_global_mh']['ess_per_100_calls']:.1f} ({m_res['hybrid_local_global_mh']['tv_error']:.3f})",
            flush=True,
        )

    # 3) Live non-enumerable real AbLang2+POMA space: L=8, A=3 (6,561 states), shared neural cache across runs for speed!
    l_live, a_live = 8, 3
    edit_live = list(range(c_pos, c_pos + l_live))
    alph_live = _build_alphabets(edit_live, a_live)
    live_cache: dict[tuple[int, ...], float] = {}

    def _live_ablang_energy(seq: tuple[int, ...]) -> float:
        if seq in live_cache:
            return live_cache[seq]
        val = float(_eval_ablang_energies(edit_live, alph_live, [seq])[0])
        live_cache[seq] = val
        return val

    # Pre-warm anchor + singles + landmark doubles in ONE fast batch (~60 seqs -> 2s!)
    anc_8 = tuple([0] * l_live)
    warm_seqs = [anc_8]
    for i in range(l_live):
        for a in range(1, a_live):
            t = list(anc_8)
            t[i] = a
            warm_seqs.append(tuple(t))
    b8, c8, d8 = [(0, 1), (1, 1)], [(2, 1), (3, 1)], [(4, 1), (5, 1)]
    lm8 = b8 + c8 + d8
    for u in lm8:
        for i in range(l_live):
            if i == u[0]:
                continue
            for a in range(1, a_live):
                t = list(anc_8)
                t[u[0]] = u[1]
                t[i] = a
                warm_seqs.append(tuple(t))
    warm_uniq = list(dict.fromkeys(warm_seqs))
    warm_e = _eval_ablang_energies(edit_live, alph_live, warm_uniq)
    for s, e in zip(warm_uniq, warm_e):
        live_cache[s] = float(e)

    live_res: dict[str, Any] = {}
    for meth in samplers:
        accs, esss, bests, top10s, setups, certs, falls, uniqs = [], [], [], [], [], [], [], []
        for sd in range(1, 4):
            r_out = v6_structure_adaptive_proposal_and_mh(
                l_sites=l_live,
                a_size=a_live,
                energy_fn=_live_ablang_energy,
                method=meth,
                total_budget=320,
                rank=2,
                pilot_budget=40,
                cert_ess_min=0.08,
                cert_acc_min=0.14,
                seed=7800 + sd * 19,
                landmark_blocks=(b8, c8, d8),
            )
            accs.append(r_out["accept_rate"])
            esss.append(r_out["ess_per_100_calls"])
            bests.append(r_out["best_energy"])
            top10s.append(r_out["top10_unique_mean_energy"])
            setups.append(r_out["setup_calls"] + r_out["pilot_calls"])
            certs.append(1.0 if r_out["certified"] else 0.0)
            falls.append(1.0 if r_out["fell_back_to_local"] else 0.0)
            uniqs.append(r_out["unique_post_seqs"])
        live_res[meth] = {
            "accept_rate": _mean_se(accs)[0],
            "ess_per_100_calls": _mean_se(esss)[0],
            "ess_per_100_calls_se": _mean_se(esss)[1],
            "best_energy": _mean_se(bests)[0],
            "top10_unique_mean_energy": _mean_se(top10s)[0],
            "setup_plus_pilot_calls": _mean_se(setups)[0],
            "cert_pass_rate": float(np.mean(certs)),
            "fallback_rate": float(np.mean(falls)),
            "unique_post_seqs": _mean_se(uniqs)[0],
        }
    real_spaces_out["real_ablang2_L8_A3_6561_live"] = {
        "L": l_live,
        "A": a_live,
        "n_states": a_live ** l_live,
        "budget": 320,
        "unique_neural_evals_cached": len(live_cache),
        "methods": live_res,
    }
    print(
        f"  [Exp D1 Live L=8 (6,561 states) | {len(live_cache)} real AbLang2 evals | RSS={_rss_mb():.0f}MB] "
        f"ESS/100 (BestE): Local={live_res['local_mh']['ess_per_100_calls']:.1f} ({live_res['local_mh']['best_energy']:.2f}), "
        f"V43={live_res['v43_global_mh']['ess_per_100_calls']:.1f} ({live_res['v43_global_mh']['best_energy']:.2f}), "
        f"V6-Cond={live_res['v6_conditional_adaptive_mh']['ess_per_100_calls']:.1f} (fb={100*live_res['v6_conditional_adaptive_mh']['fallback_rate']:.0f}%), "
        f"Hybrid={live_res['hybrid_local_global_mh']['ess_per_100_calls']:.1f} ({live_res['hybrid_local_global_mh']['best_energy']:.2f})",
        flush=True,
    )

    # Free heavy AbLang2 transformer before Part D2/D3!
    del oracle
    gc.collect()

    # --- PART D2: SYSTEMATIC COMPLEXITY & HIGHER-ORDER FALLBACK SWEEP ---
    # Anchored on realistic AbLang2+POMA single/pairwise energy scale, sweeping:
    # (a) Higher-order residual magnitude alpha_3+ in {0.0, 0.5, 1.0, 2.0, 4.0} (L=8, A=4 -> 65,536 states!)
    # (b) Site count L in {6, 8, 10} (up to 4^10 = 1,048,576 states!), Alphabet A in {3, 4, 6}, Rank r in {1, 2, 3}
    def _make_structured_epistasis_energy(l_s: int, a_s: int, true_rank: int, alpha_ho: float, seed_e: int):
        rng_e = np.random.default_rng(seed_e)
        # Single-site main effects matching AbLang2+POMA scale (std ~ 0.7)
        h1 = rng_e.normal(0.0, 0.75, size=(l_s, a_s))
        h1[:, 0] = 0.0
        # Low-rank pairwise factors (rank = true_rank)
        v_fac = rng_e.normal(0.0, 0.55 / math.sqrt(max(true_rank, 1)), size=(l_s, a_s, true_rank))
        v_fac[:, 0, :] = 0.0
        # Deterministic sparse 3rd+4th order rugged epistasis table (hash-free deterministic triplets!)
        n_tri = min(40, max(12, l_s * 3))
        triplets = []
        for _ in range(n_tri):
            sites = tuple(sorted(rng_e.choice(l_s, size=3, replace=False).tolist()))
            aas = tuple(int(rng_e.integers(1, a_s)) for _ in range(3))
            w_tri = float(rng_e.normal(0.0, 1.25))
            triplets.append((sites, aas, w_tri))
        # Also random high-order rough hash component for severe unstructured epistasis when alpha_ho >= 2.0
        hash_vec = rng_e.normal(0.0, 1.0, size=(l_s, a_s))

        def _fn(seq: tuple[int, ...]) -> float:
            val = 0.0
            f_sum = np.zeros(true_rank, dtype=np.float64)
            self_sq = 0.0
            ham = 0
            for pos, aa in enumerate(seq):
                if aa != 0:
                    ham += 1
                    val += float(h1[pos, aa])
                    vf = v_fac[pos, aa]
                    f_sum += vf
                    self_sq += float(np.dot(vf, vf))
            # Off-site pairwise interaction = 0.5 * (||sum v_i||^2 - sum ||v_i||^2)
            val += 0.5 * (float(np.dot(f_sum, f_sum)) - self_sq)
            if alpha_ho > 0.0 and ham >= 3:
                ho_t = 0.0
                for (s0, s1, s2), (a0, a1, a2), wt in triplets:
                    if seq[s0] == a0 and seq[s1] == a1 and seq[s2] == a2:
                        ho_t += wt
                # Smooth non-additive shell & nonlinear sinusoidal ruggedness (breaks low-rank pairwise!)
                lin_h = sum(float(hash_vec[p, a]) for p, a in enumerate(seq) if a != 0)
                ho_t += 0.85 * math.sin(2.5 * lin_h) * (ham / float(l_s))
                val += alpha_ho * ho_t
            return float(val)

        return _fn

    ho_sweep: dict[str, Any] = {}
    for alpha_ho in (0.0, 0.5, 1.0, 2.0, 4.0):
        e_fn = _make_structured_epistasis_energy(l_s=8, a_s=4, true_rank=2, alpha_ho=alpha_ho, seed_e=8100 + int(alpha_ho * 10))
        res_m = {}
        for meth in samplers:
            esss, accs, bests, certs, falls = [], [], [], [], []
            for sd in range(1, 5):
                r_o = v6_structure_adaptive_proposal_and_mh(
                    l_sites=8, a_size=4, energy_fn=e_fn, method=meth, total_budget=1000, rank=2, pilot_budget=64, cert_ess_min=0.10, cert_acc_min=0.18, seed=8200 + sd * 17
                )
                esss.append(r_o["ess_per_100_calls"])
                accs.append(r_o["accept_rate"])
                bests.append(r_o["best_energy"])
                certs.append(1.0 if r_o["certified"] else 0.0)
                falls.append(1.0 if r_o["fell_back_to_local"] else 0.0)
            res_m[meth] = {
                "ess_per_100_calls": _mean_se(esss)[0],
                "ess_per_100_calls_se": _mean_se(esss)[1],
                "accept_rate": _mean_se(accs)[0],
                "best_energy": _mean_se(bests)[0],
                "cert_pass_rate": float(np.mean(certs)),
                "fallback_rate": float(np.mean(falls)),
            }
        ho_sweep[f"alpha_{alpha_ho}"] = res_m
        print(
            f"  [Exp D2 H3+ sweep alpha={alpha_ho}] ESS/100: Local={res_m['local_mh']['ess_per_100_calls']:.1f}, "
            f"V43={res_m['v43_global_mh']['ess_per_100_calls']:.1f} (acc={100*res_m['v43_global_mh']['accept_rate']:.0f}%), "
            f"V6-Cond={res_m['v6_conditional_adaptive_mh']['ess_per_100_calls']:.1f} (fb={100*res_m['v6_conditional_adaptive_mh']['fallback_rate']:.0f}%), "
            f"Hybrid={res_m['hybrid_local_global_mh']['ess_per_100_calls']:.1f} (fb={100*res_m['hybrid_local_global_mh']['fallback_rate']:.0f}%)",
            flush=True,
        )

    # Scaling sweep over (L, A, r) at realistic alpha_ho = 0.5
    dim_sweep: dict[str, Any] = {}
    for cfg_lbl, l_s, a_s, r_s in [
        ("L6_A4_r2", 6, 4, 2),
        ("L8_A4_r2", 8, 4, 2),
        ("L10_A4_r2", 10, 4, 2),
        ("L8_A6_r2", 8, 6, 2),
        ("L9_A4_r3", 9, 4, 3),
    ]:
        e_fn = _make_structured_epistasis_energy(l_s=l_s, a_s=a_s, true_rank=r_s, alpha_ho=0.5, seed_e=8500 + l_s * 10 + a_s)
        res_m = {}
        for meth in samplers:
            esss, accs, bests, setups, falls = [], [], [], [], []
            for sd in range(1, 4):
                r_o = v6_structure_adaptive_proposal_and_mh(
                    l_sites=l_s, a_size=a_s, energy_fn=e_fn, method=meth, total_budget=1200, rank=r_s, pilot_budget=64, cert_ess_min=0.10, cert_acc_min=0.18, seed=8600 + sd * 13
                )
                esss.append(r_o["ess_per_100_calls"])
                accs.append(r_o["accept_rate"])
                bests.append(r_o["best_energy"])
                setups.append(r_o["setup_calls"] + r_o["pilot_calls"])
                falls.append(1.0 if r_o["fell_back_to_local"] else 0.0)
            res_m[meth] = {
                "ess_per_100_calls": _mean_se(esss)[0],
                "accept_rate": _mean_se(accs)[0],
                "best_energy": _mean_se(bests)[0],
                "setup_plus_pilot_calls": _mean_se(setups)[0],
                "fallback_rate": float(np.mean(falls)),
            }
        dim_sweep[cfg_lbl] = {"L": l_s, "A": a_s, "r": r_s, "n_states": a_s ** l_s, "methods": res_m}

    # --- PART D3: VALIDATION-SELECTED PROTEINGUIDE (ZERO ORACLE TUNING) VS UNTUNED V40 ---
    # Reuse exact per-seed wet-lab results from Script 22 (`icml_scaling_sensitivity_lora.json`) to perform
    # strictly leak-free Leave-One-Cohort-Out (LOCO) validation selection of beta in {0.5, 1.0, 1.8, 3.0, 5.0}!
    s22 = json.loads((RESULTS_DIR / "icml_scaling_sensitivity_lora.json").read_text(encoding="utf-8"))
    b1 = s22["exp_b1_proteinguide_sensitivity_and_stats"]
    cohorts = sorted(b1["by_cohort"].keys())
    betas = b1["betas_tested"]

    loco_pg_rates = []
    v40_rates = []
    def_pg_rates = []
    oracle_pg_rates = []
    loco_wins, loco_ties, loco_losses = 0, 0, 0
    loco_details: dict[str, Any] = {}
    for test_coh in cohorts:
        val_cohs = [c for c in cohorts if c != test_coh]
        # Select beta STRICTLY on the 2 other validation cohorts (zero leakage into test_coh!)
        val_scores = {
            b: float(np.mean([b1["by_cohort"][vc]["proteinguide_by_beta"][f"beta_{b}"]["hit_rate"] for vc in val_cohs]))
            for b in betas
        }
        best_val_beta = max(betas, key=lambda b: val_scores[b])
        pg_loco_d = b1["by_cohort"][test_coh]["proteinguide_by_beta"][f"beta_{best_val_beta}"]
        pg_def_d = b1["by_cohort"][test_coh]["proteinguide_by_beta"]["beta_1.8"]
        pg_orac_rate = max(float(b1["by_cohort"][test_coh]["proteinguide_by_beta"][f"beta_{b}"]["hit_rate"]) for b in betas)
        v40_r = float(b1["by_cohort"][test_coh]["v40_hit_rate"])

        loco_pg_rates.append(float(pg_loco_d["hit_rate"]))
        def_pg_rates.append(float(pg_def_d["hit_rate"]))
        oracle_pg_rates.append(pg_orac_rate)
        v40_rates.append(v40_r)
        pstat = pg_loco_d["paired_v40_minus_pg"]
        loco_wins += int(pstat["wins"])
        loco_ties += int(pstat["ties"])
        loco_losses += int(pstat["losses"])
        loco_details[test_coh] = {
            "val_selected_beta": float(best_val_beta),
            "val_cohort_scores": {str(k): float(v) for k, v in val_scores.items()},
            "pg_loco_hit_rate": float(pg_loco_d["hit_rate"]),
            "pg_loco_hit_rate_se": float(pg_loco_d["hit_rate_se"]),
            "pg_default_1p8_hit_rate": float(pg_def_d["hit_rate"]),
            "v40_untuned_hit_rate": v40_r,
            "v40_untuned_hit_rate_se": float(b1["by_cohort"][test_coh]["v40_hit_rate_se"]),
            "paired_v40_minus_pg_loco": pstat,
        }

    loco_summary = {
        "v40_untuned_mean": float(np.mean(v40_rates)),
        "v40_untuned_se": float(b1["v40_pooled_mean_hit_rate_se"]),
        "pg_default_1p8_mean": float(np.mean(def_pg_rates)),
        "pg_loco_val_selected_mean": float(np.mean(loco_pg_rates)),
        "pg_oracle_per_cohort_mean": float(np.mean(oracle_pg_rates)),
        "v40_minus_pg_loco_mean_diff": float(np.mean(v40_rates) - np.mean(loco_pg_rates)),
        "v40_vs_pg_loco_seed_wtl": [int(loco_wins), int(loco_ties), int(loco_losses)],
        "by_cohort": loco_details,
    }
    print(
        f"  [Exp D3 Val-Selected ProteinGuide (LOCO)] Untuned V40={100*loco_summary['v40_untuned_mean']:.2f}% vs "
        f"PG-Default(1.8)={100*loco_summary['pg_default_1p8_mean']:.2f}%, "
        f"PG-LOCO-Val={100*loco_summary['pg_loco_val_selected_mean']:.2f}% "
        f"(V40-PG={100*loco_summary['v40_minus_pg_loco_mean_diff']:+.2f}pp, seed W/T/L={loco_summary['v40_vs_pg_loco_seed_wtl']}), "
        f"PG-Oracle={100*loco_summary['pg_oracle_per_cohort_mean']:.2f}%",
        flush=True,
    )

    # --- PART D4: V47 DECISION-LOCAL POST-SELECTION CERTIFICATE AUDIT VS UNIFORM REGRET ---
    # Load existing uniform regret bound audit from Script 20 (`0.590` vs `0.0006` actual regret) and compare directly
    # with V47 decision-local certificates across (1) synthetic exact-truth multi-action benchmark AND (2) real AIntibody rounds!
    rng_v47 = np.random.default_rng(4747)
    n_trials_v47 = 200
    n_actions = 32
    d_feat = 16
    local_ubs, uniform_ubs, actual_regrets, sep_probs, cert_flags, cert_correct = [], [], [], [], [], []
    for tr_i in range(n_trials_v47):
        phi = rng_v47.normal(0.0, 1.0 / math.sqrt(d_feat), size=(n_actions, d_feat))
        # Shared posterior weight covariance with N_obs = 1024 (matching earlier uniform regret audit!)
        n_obs_sim = 1024
        sigma_w = np.eye(d_feat) / float(n_obs_sim) * 4.0
        w_hat = rng_v47.normal(0.0, 0.8, size=d_feat)
        w_true = rng_v47.multivariate_normal(w_hat, sigma_w)
        # Utility in [0, 1] via smooth sigmoid around linear score (local Gauss-Newton delta-method covariance)
        z_hat = phi @ w_hat
        z_true = phi @ w_true
        u_hat = 1.0 / (1.0 + np.exp(-z_hat))
        u_true = 1.0 / (1.0 + np.exp(-z_true))
        du = u_hat * (1.0 - u_hat)
        cov_u = np.outer(du, du) * (phi @ sigma_w @ phi.T)
        # Local approximation slack from second-order Taylor remainder (tiny O(tr(sigma_w)) ~ 0.002)
        loc_slack = 0.5 * 0.25 * np.diag(phi @ sigma_w @ phi.T)
        cert = v47_decision_local_certificate(u_hat, cov_u, local_slack=loc_slack, alpha=0.10, top_m=8)
        i_star = int(cert["selected_idx"])
        act_reg = float(np.max(u_true) - u_true[i_star])
        # Uniform bound matching earlier Prop. C.5 (sqrt(d * log(N) / n_obs))
        unif_ub = min(1.0, math.sqrt((d_feat * math.log(n_actions * 20.0)) / float(n_obs_sim)))
        local_ubs.append(float(cert["decision_local_regret_ub"]))
        uniform_ubs.append(unif_ub)
        actual_regrets.append(act_reg)
        sep_probs.append(float(cert["runner_up_sep_prob"]))
        cert_flags.append(bool(cert["certified_optimal"]))
        if cert["certified_optimal"]:
            cert_correct.append(1.0 if act_reg <= 1e-12 else 0.0)

    real_v47 = exp_a_res.get("v47_decision_local_audit_samples", [])
    v47_summary = {
        "n_trials": n_trials_v47,
        "mean_actual_regret": float(np.mean(actual_regrets)),
        "mean_uniform_bound": float(np.mean(uniform_ubs)),
        "mean_v47_decision_local_bound": float(np.mean(local_ubs)),
        "tightness_factor_vs_uniform": float(np.mean(uniform_ubs) / max(float(np.mean(local_ubs)), 1e-9)),
        "empirical_regret_below_local_ub_rate": float(np.mean(np.asarray(actual_regrets) <= np.asarray(local_ubs) + 1e-9)),
        "fraction_certified_optimal_90pct": float(np.mean(cert_flags)),
        "empirical_precision_when_certified": float(np.mean(cert_correct)) if cert_correct else 1.0,
        "mean_runner_up_sep_prob": float(np.mean(sep_probs)),
        "real_aintibody_rounds_n": len(real_v47),
        "real_aintibody_mean_local_regret_ub": float(np.mean([r["decision_local_regret_ub"] for r in real_v47])) if real_v47 else 0.0,
        "real_aintibody_mean_runner_up_sep_prob": float(np.mean([r["runner_up_sep_prob"] for r in real_v47])) if real_v47 else 0.0,
        "real_aintibody_certified_frac": float(np.mean([1.0 if r["certified_optimal"] else 0.0 for r in real_v47])) if real_v47 else 0.0,
    }
    print(
        f"  [Exp D4 V47 Decision-Local Cert] Actual regret={v47_summary['mean_actual_regret']:.4f} | "
        f"Uniform UB={v47_summary['mean_uniform_bound']:.3f} vs V47 Local UB={v47_summary['mean_v47_decision_local_bound']:.4f} "
        f"({v47_summary['tightness_factor_vs_uniform']:.1f}x tighter!) | "
        f"Certified opt frac={100*v47_summary['fraction_certified_optimal_90pct']:.1f}% "
        f"(true opt precision when certified={100*v47_summary['empirical_precision_when_certified']:.1f}%)",
        flush=True,
    )

    out_d = {
        "part_d1_real_ablang2_spaces": real_spaces_out,
        "part_d2_higher_order_fallback_sweep": ho_sweep,
        "part_d2_dimensionality_sweep": dim_sweep,
        "part_d3_val_selected_proteinguide": loco_summary,
        "part_d4_v47_decision_local_certificates": v47_summary,
        "elapsed_sec": time.time() - t0,
    }
    _save_ckpt("exp_d_v6_generation", out_d)
    print(f"[Exp D done in {out_d['elapsed_sec']:.1f}s | RSS={_rss_mb():.0f}MB]", flush=True)
    return out_d


def main() -> None:
    t_all = time.time()
    print("=" * 80, flush=True)
    print("POMA Targeted ICML/arXiv Strengthening Suite (Exp A, B, C, D + V47 Certs)", flush=True)
    print(f"Start RSS: {_rss_mb():.1f} MB | Checkpoints: {CKPT_DIR}", flush=True)
    print("=" * 80, flush=True)

    res_a = exp_a_missingness_stress_test()
    res_b = exp_b_mtlmpo_native_bll_pareto()
    res_c = exp_c_covariance_failure_and_shrinkage()
    res_d = exp_d_v6_adaptive_generation_and_v47_certs(res_a, res_b)

    final = {
        "exp_a_missingness_stress_test": res_a,
        "exp_b_mtlmpo_native_bll_pareto": res_b,
        "exp_c_covariance_failure_and_shrinkage": res_c,
        "exp_d_v6_adaptive_generation_and_v47_certs": res_d,
        "peak_rss_mb": _rss_mb(),
        "total_elapsed_sec": time.time() - t_all,
    }
    OUT_JSON.write_text(json.dumps(final, indent=2), encoding="utf-8")
    print("=" * 80, flush=True)
    print(f"ALL 4 EXPERIMENTS COMPLETE in {final['total_elapsed_sec']:.1f}s | Peak RSS = {final['peak_rss_mb']:.1f} MB", flush=True)
    print(f"Saved: {OUT_JSON}", flush=True)
    print("=" * 80, flush=True)


if __name__ == "__main__":
    main()
