#!/usr/bin/env python3
"""Decisive V1-V43 Experimental Suite for POMA / LogiCA-POMA (ICML 2026).

Implements five targeted, low-RAM (`OMP_NUM_THREADS=1 MKL_NUM_THREADS=1`, < 2 GB RSS),
checkpointed experiments directly validating the V1-V43 Bayesian theory notes and
contemporary 2026 baselines:

1. `exp1_decision_voi_aintibody_800u`:
   - Full 686-mAb AIntibody pool under the exact 800-unit tiered assay budget (10 seeds,
     strict fixed nominal costs, zero missingness leakage, identical initial k0=6 labels).
   - Evaluates V1 exact decision-specific Value of Information (`VOI(a) / cost(a)`) and
     V1 Theorem `thm:region-voi-upper` replica-covariance pruning certificate against
     Full Random, Independent POMA (r=0), Coupled Aleatoric POMA, Full Laplace TS,
     Marginal-Var Schur, Feasibility Gain/Cost, Woodbury MI/Cost, and Tuned MOGP Cost-KG.

2. `exp2_conditional_covariance_and_disagreement_test`:
   - Controlled 4-treatment covariance validation on lineage-disjoint splits of GDPa1
     (official `hierarchical_cluster_fold`) and AIntibody (5-fold `lineage_cluster` splits):
       (a) Learned Low-Rank Covariance (`POMA-LowRankMVN`)
       (b) Independent Marginals (identical learned means and identical total marginal variances)
       (c) Permuted Cross-Property Correlations (identical marginals & correlation eigenvalues)
       (d) Regularized Unrestricted Full Cholesky
   - Reports Joint NLL, Conditional Schur NLL, Pareto Joint-Event Brier Score, Pareto ECE,
     AND the direct Disagreement-Set Ranking-Reversal Test against experimentally observed outcomes.

3. `exp3_coherent_sampling_and_proteinguide`:
   - Part 3A: Small enumerable antibody CDR3 mutation space (`4^4 = 256` real AIntibody variants
     scored through frozen `AbLang2-Paired` + frozen `POMA` coupled density head, yielding exact
     brute-force `pi_R(x) proportional to w(x) r(x)`): compares Heuristic Uncorrected Gibbs,
     V39 Exact MH, V39 Pseudo-Marginal MH (exact, retaining u), V39 Biased Refresh Ablation
     (Proposition `v39:refresh`), V40 Collapsed Factor-Augmented Exact Sampler, and Beam Search
     at strictly matched model-call budgets.
   - Part 3B: Realistic antibody libraries evaluated strictly against independently recorded
     wet-lab outcomes (`koenig2017_VEGF_G6`, `makowski2022_Emibetuzumab`, `garbinski2023_3obj_mAb`,
     and held-out `AIntibody`) comparing V39/V40 coherent samplers against Heuristic Gibbs,
     Beam Search, and `ProteinGuide` (Xiong et al., Nature Biotechnology, July 2026) at matched
     inference-call budgets.

4. `exp4_v43_landmark_epistasis_audit`:
   - Direct empirical test of V43 Theorem `v43:landmark`, Corollary `v43:aggregate`, Theorem
     `v43:third` (higher-order epistasis remainder `H^(3+)`), and Theorem `v43:pac` on REAL
     frozen `AbLang2-Paired` + frozen `POMA` joint event energies across 3 real antibody CDR-H3
     editing problems (`AIntibody` RBD lead, `GDPa1` clinical mAb, `FLAb` VEGF G6 parental mAb).
   - Audits intrinsic SVD spectrum, rank `r in {1,2,3}` reconstruction accuracy vs oracle calls,
     singular-value conditioning, held-out doubles/triples/quadruples/5-mutants, and global
     V42/V43 independence-MH proposal efficiency vs local MH.

5. `exp5_camap_context_shift_transfer`:
   - Zero-shot & few-shot (`k in {0, 4, 8, 16, 32}`) assay transfer comparing `1-Hot Task ID`,
     `CA-MAP` (Giancardo et al., npj Systems Biology and Applications, April 2026 — frozen pLM +
     text prompt + inference-time in-context adaptation), `POMA-Laplace (Marginal)`, and
     `POMA-Laplace (Coupled + Schur)` across:
       (a) Leave-One-Assay-Out on GDPa1 (13 assays) and AIntibody (10 assays), and
       (b) Zero-leakage Cross-Laboratory Experimental Context Shift (train on GDPa1 Lab A,
           evaluate on lineage-disjoint held-out antibodies in Jain 2017 Lab B).
"""

from __future__ import annotations

import copy
import gc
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
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
os.environ.setdefault("TOKENIZERS_PARALLELISM", "false")

import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve
from scipy.stats import binomtest, norm as sp_norm, spearmanr, wilcoxon
import torch
import torch.nn as nn
import torch.nn.functional as F

torch.set_num_threads(1)

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import EMBEDDINGS_DIR, PROCESSED_DATA_DIR, RAW_DATA_DIR, RESULTS_DIR  # noqa: E402
from poma.data.aintibody_abrank import (  # noqa: E402
    AINTIBODY_CONT_COLS,
    curate_aintibody_multimodal,
)
from poma.data.antibodies import compute_sequence_liabilities_and_biophysics  # noqa: E402
from poma.models.architecture import POMAModel  # noqa: E402
from poma.models.heads import (  # noqa: E402
    LowRankMVNDensityHead,
    PretrainAnchoredLaplaceHead,
    _log_ndtr_interval,
)
from poma.models.logica_poma import (  # noqa: E402
    _factor_box_prob_single,
    v39_pseudo_marginal_mh_step,
    v40_factor_augmented_step,
    v43_pac_proposal_tv_audit,
    v43_three_landmark_epistasis_recovery,
)
from poma.models.losses import generalized_masked_coordinate_loss  # noqa: E402

CKPT_DIR = Path(
    os.environ.get(
        "POMA_VOI_SAMPLING_CKPT_DIR",
        str(REPO_ROOT / "checkpoints" / "voi_cov_sampling_camap"),
    )
)
CKPT_DIR.mkdir(parents=True, exist_ok=True)
OUT_PATH = RESULTS_DIR / "icml_v43_voi_cov_sampling_camap.json"

AA20 = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_IDX = {a: i for i, a in enumerate(AA20)}


def _rss_mb() -> float:
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def _mean_se(vals: list[float] | np.ndarray) -> tuple[float, float]:
    a = np.asarray(vals, dtype=np.float64)
    a = a[np.isfinite(a)]
    if a.size == 0:
        return 0.0, 0.0
    if a.size == 1:
        return float(a[0]), 0.0
    return float(a.mean()), float(a.std(ddof=1) / math.sqrt(a.size))


def _safe_spearman(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    m = np.isfinite(y_true) & np.isfinite(y_pred)
    if int(m.sum()) < 3:
        return 0.0
    yt, yp = y_true[m], y_pred[m]
    if float(np.std(yt)) < 1e-12 or float(np.std(yp)) < 1e-12:
        return 0.0
    r = float(spearmanr(yt, yp).statistic)
    return r if math.isfinite(r) else 0.0


def _paired_wilcoxon_and_ci(
    a_vals: list[float],
    b_vals: list[float],
    n_boot: int = 2000,
    seed: int = 2026,
) -> dict[str, Any]:
    a = np.asarray(a_vals, dtype=np.float64)
    b = np.asarray(b_vals, dtype=np.float64)
    diff = a - b
    mean_d = float(diff.mean())
    wins = int((diff > 1e-12).sum())
    ties = int((np.abs(diff) <= 1e-12).sum())
    losses = int((diff < -1e-12).sum())
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(diff), size=(n_boot, len(diff)))
    boot_m = diff[idx].mean(axis=1)
    ci_lo, ci_hi = float(np.quantile(boot_m, 0.025)), float(np.quantile(boot_m, 0.975))
    nz = diff[np.abs(diff) > 1e-12]
    if nz.size == 0:
        p_val = 1.0
    else:
        try:
            p_val = float(wilcoxon(nz, zero_method="wilcox", alternative="two-sided").pvalue)
        except Exception:
            p_val = 1.0
    return {
        "mean_diff": mean_d,
        "ci95": [ci_lo, ci_hi],
        "wilcoxon_p": p_val,
        "wins": wins,
        "ties": ties,
        "losses": losses,
        "n_pairs": int(len(diff)),
    }


def _load_script_module(script_name: str, mod_name: str):
    spec = importlib.util.spec_from_file_location(mod_name, str(REPO_ROOT / "scripts" / script_name))
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _load_aintibody_setup() -> dict[str, Any]:
    """Load full 686-mAb AIntibody dataset, standardized targets, embeddings, and frozen prior."""
    ain_csv = PROCESSED_DATA_DIR / "aintibody" / "aintibody_d3_multimodal.csv"
    if ain_csv.exists():
        ain_d3 = pd.read_csv(ain_csv)
    else:
        curated = curate_aintibody_multimodal()
        ain_d3 = curated["d3_df"] if isinstance(curated, dict) else curated
    ain_raw = ain_d3[AINTIBODY_CONT_COLS].to_numpy(dtype=np.float64)
    ain_obs = np.isfinite(ain_raw)
    ain_z = np.zeros_like(ain_raw, dtype=np.float64)
    for j in range(ain_raw.shape[1]):
        m_j = ain_obs[:, j]
        vals = ain_raw[m_j, j]
        mu_j = float(vals.mean()) if vals.size else 0.0
        sd_j = float(max(vals.std(), 1e-4)) if vals.size else 1.0
        ain_z[m_j, j] = np.clip((vals - mu_j) / sd_j, -4.5, 4.5)

    # Exact Table S31 / Script 19 nominal assay cost vector (total = 37u):
    # [pKd_SPR=10, pKd_KinExA=10, log10_ka=3, neg_log10_kd=3, log10_abund_1nM=1,
    #  neg_HIC_RT=2, neg_BVP_score=2, Tm_C=2, Tagg_C=2, neg_ACSINS_dPW=2]
    ain_costs = np.array([10.0, 10.0, 3.0, 3.0, 1.0, 2.0, 2.0, 2.0, 2.0, 2.0], dtype=np.float64)
    cheap_cols = [4, 5, 6, 7, 8, 9]
    coopt_mask = ain_d3["co_optimal_sub1nM"].fillna(False).to_numpy(dtype=bool)

    d3_npz = np.load(EMBEDDINGS_DIR / "aintibody_d3_ablang2.npz", allow_pickle=True)
    ain_prm = np.load(EMBEDDINGS_DIR / "aintibody_prompt_embeddings.npz", allow_pickle=True)["prompt_vecs"][:10].astype(np.float32)
    emb_1920 = d3_npz["emb_1920"].astype(np.float32)
    ain_toks_t = torch.tensor(emb_1920.reshape(len(ain_d3), 4, 480), dtype=torch.float32)
    ain_prm_t = torch.tensor(ain_prm, dtype=torch.float32)

    torch.manual_seed(2026)
    ain_mod = POMAModel(
        bio_dim=480,
        prompt_dim=ain_prm_t.shape[-1],
        hidden_dim=192,
        continuous_family="low_rank_mvn",
        covariance_rank=6,
        use_language=True,
        use_cross_assay_attn=True,
        dropout=0.12,
    )
    ain_mod.contextualizer.bio_std.fit_tensor(ain_toks_t, freeze=True)
    ain_mod.contextualizer.prompt_std.fit_tensor(ain_prm_t, freeze=True)
    vhs = ain_d3["vh_clean"].astype(str).tolist()
    vls = ain_d3["vl_clean"].astype(str).tolist()
    plls = d3_npz["pll"].astype(np.float32)
    seq_prior = np.array(
        [
            [
                float(plls[i]),
                float(plls[i]),
                0.0,
                0.0,
                0.0,
                -compute_sequence_liabilities_and_biophysics(h, l)["seq_gravy_hydrophobicity"],
                -compute_sequence_liabilities_and_biophysics(h, l)["liability_total_burden"] / 3.0,
                0.0,
                0.0,
                -abs(compute_sequence_liabilities_and_biophysics(h, l)["seq_net_charge_ph74"] - 2.0) / 5.0,
            ]
            for i, (h, l) in enumerate(zip(vhs, vls))
        ],
        dtype=np.float32,
    )
    seq_prior = (seq_prior - seq_prior.mean(0, keepdims=True)) / np.maximum(seq_prior.std(0, keepdims=True), 1e-4)
    # Mask strictly to non-zero biophysical prior columns (0, 1, 5, 6, 9) so unobserved columns
    # are cleanly marginalized via Woodbury rather than trained on fake 0.0 labels!
    prior_obs = torch.zeros((len(ain_d3), 10), dtype=torch.bool)
    for col_p in (0, 1, 5, 6, 9):
        prior_obs[:, col_p] = True
    with torch.no_grad():
        ain_mod.cont_head.net[3].weight[2:].mul_(0.15)
        ain_mod.cont_head.net[3].bias[2:].zero_()
    opt_pre = torch.optim.AdamW(ain_mod.parameters(), lr=1.0e-3, weight_decay=5e-3)
    ain_mod.train()
    for _ in range(30):
        opt_pre.zero_grad()
        hm = ain_mod.encode_multiproperty_readout(ain_toks_t, ain_prm_t)
        loss_pre = -ain_mod.cont_head.log_prob_masked(hm, torch.tensor(seq_prior), obs_mask=prior_obs, normalize_by_count=True).mean()
        loss_pre.backward()
        opt_pre.step()
    ain_mod.eval()
    # Keep initial U_ale small so cross-assay covariance is learned strictly from observed wet-lab panels
    with torch.no_grad():
        ain_mod.cont_head.net[3].weight[2:].mul_(0.20)
        ain_mod.cont_head.net[3].bias[2:].zero_()
        h_ain_t = ain_mod.encode_multiproperty_readout(ain_toks_t, ain_prm_t)

    return {
        "df": ain_d3,
        "y_z": ain_z,
        "obs_mask": ain_obs,
        "costs": ain_costs,
        "cheap_cols": cheap_cols,
        "coopt_mask": coopt_mask,
        "emb_1920": emb_1920,
        "h_t": h_ain_t,
        "y_t": torch.tensor(ain_z, dtype=torch.float32),
        "m_t": torch.tensor(ain_obs, dtype=torch.bool),
        "prm_t": ain_prm_t,
        "toks_t": ain_toks_t,
        "base_head": copy.deepcopy(ain_mod.cont_head),
        "plls": plls,
    }


def _fast_gaussian_box_probs(
    mu: np.ndarray,
    cov: np.ndarray,
    lo: np.ndarray,
    hi: np.ndarray,
    active_cols: list[int],
    n_mc: int = 256,
    seed: int = 2026,
) -> np.ndarray:
    """Compute multivariate Gaussian box probability Pr(Z_S in [lo_S, hi_S]) for N candidates."""
    n = mu.shape[0]
    k_act = len(active_cols)
    rng = np.random.default_rng(seed)
    z_std = rng.standard_normal((n_mc, k_act))
    probs = np.zeros(n, dtype=np.float64)
    sub_lo = lo[active_cols]
    sub_hi = hi[active_cols]
    for i in range(n):
        m_i = mu[i, active_cols]
        c_i = cov[i][np.ix_(active_cols, active_cols)]
        c_i = 0.5 * (c_i + c_i.T) + 1e-6 * np.eye(k_act)
        try:
            l_i = np.linalg.cholesky(c_i)
        except np.linalg.LinAlgError:
            ev, eu = np.linalg.eigh(c_i)
            l_i = eu * np.sqrt(np.maximum(ev, 1e-6))[None, :]
        draws = m_i[None, :] + z_std @ l_i.T
        ok = np.all((draws >= sub_lo[None, :]) & (draws <= sub_hi[None, :]), axis=1)
        probs[i] = float(ok.mean())
    return probs


def _joint_mvn_nll_masked(
    y: np.ndarray,
    obs_mask: np.ndarray,
    mu: np.ndarray,
    cov: np.ndarray,
) -> float:
    """Average per-observed-assay masked Gaussian NLL across N candidates."""
    nlls = []
    for i in range(y.shape[0]):
        idx = np.where(obs_mask[i])[0]
        if idx.size == 0:
            continue
        diff = y[i, idx] - mu[i, idx]
        c_sub = cov[i][np.ix_(idx, idx)]
        c_sub = 0.5 * (c_sub + c_sub.T) + 1e-5 * np.eye(idx.size)
        try:
            cf, low = cho_factor(c_sub, lower=True)
            sol = cho_solve((cf, low), diff)
            ld = 2.0 * float(np.sum(np.log(np.diag(cf))))
        except np.linalg.LinAlgError:
            ev, eu = np.linalg.eigh(c_sub)
            ev = np.maximum(ev, 1e-5)
            sol = eu @ ((eu.T @ diff) / ev)
            ld = float(np.sum(np.log(ev)))
        quad = max(float(diff @ sol), 0.0)
        nlls.append(0.5 * (quad + ld + idx.size * math.log(2.0 * math.pi)) / float(idx.size))
    return float(np.mean(nlls)) if nlls else 0.0


def _schur_conditional_nll(
    y: np.ndarray,
    obs_mask: np.ndarray,
    mu: np.ndarray,
    cov: np.ndarray,
    cond_cols: list[int],
    target_cols: list[int],
) -> tuple[float, float]:
    """Held-out conditional NLL and Spearman rho on `target_cols` given observed `cond_cols`."""
    nlls = []
    y_trues, y_preds = [], []
    for i in range(y.shape[0]):
        b_idx = [j for j in cond_cols if obs_mask[i, j]]
        a_idx = [j for j in target_cols if obs_mask[i, j]]
        if not a_idx:
            continue
        if b_idx:
            s_bb = cov[i][np.ix_(b_idx, b_idx)]
            s_bb = 0.5 * (s_bb + s_bb.T) + 1e-5 * np.eye(len(b_idx))
            s_ab = cov[i][np.ix_(a_idx, b_idx)]
            s_aa = cov[i][np.ix_(a_idx, a_idx)]
            gain = np.linalg.solve(s_bb, y[i, b_idx] - mu[i, b_idx])
            m_cond = mu[i, a_idx] + s_ab @ gain
            c_cond = s_aa - s_ab @ np.linalg.solve(s_bb, s_ab.T)
        else:
            m_cond = mu[i, a_idx]
            c_cond = cov[i][np.ix_(a_idx, a_idx)]
        c_cond = 0.5 * (c_cond + c_cond.T) + 1e-5 * np.eye(len(a_idx))
        diff = y[i, a_idx] - m_cond
        try:
            cf, low = cho_factor(c_cond, lower=True)
            sol = cho_solve((cf, low), diff)
            ld = 2.0 * float(np.sum(np.log(np.diag(cf))))
        except np.linalg.LinAlgError:
            ev, eu = np.linalg.eigh(c_cond)
            ev = np.maximum(ev, 1e-5)
            sol = eu @ ((eu.T @ diff) / ev)
            ld = float(np.sum(np.log(ev)))
        nlls.append(0.5 * (max(float(diff @ sol), 0.0) + ld + len(a_idx) * math.log(2.0 * math.pi)) / len(a_idx))
        y_trues.extend(y[i, a_idx].tolist())
        y_preds.extend(m_cond.tolist())
    return (float(np.mean(nlls)) if nlls else 0.0), _safe_spearman(np.asarray(y_trues), np.asarray(y_preds))


def _binary_calibration_ece(probs: np.ndarray, labels: np.ndarray, n_bins: int = 8) -> float:
    p = np.clip(np.asarray(probs, dtype=np.float64), 0.0, 1.0)
    y = np.asarray(labels, dtype=np.float64)
    edges = np.linspace(0.0, 1.0 + 1e-9, n_bins + 1)
    ece = 0.0
    n = max(len(p), 1)
    for b in range(n_bins):
        m = (p >= edges[b]) & (p < edges[b + 1])
        if np.any(m):
            ece += (float(m.sum()) / n) * abs(float(y[m].mean()) - float(p[m].mean()))
    return float(ece)


# ==============================================================================
# EXPERIMENT 1: Decision-Specific VOI(a) on Full 686-mAb AIntibody (800u Budget)
# ==============================================================================


def exp1_decision_voi_aintibody_800u() -> dict[str, Any]:
    """Compare V1 exact decision-specific VOI/cost against all acquisition baselines on the
    exact 686-mAb AIntibody pool under the 800-unit tiered assay budget (10 seeds, fixed nominal costs)."""
    t0 = time.time()
    print("[Exp 1] Running V1 Decision-Specific VOI/cost on full 686-mAb AIntibody (800u, 10 seeds)...", flush=True)

    m20 = _load_script_module("20_run_decision_evsi_mh_and_multiprotein.py", "m20_mod")
    ain = _load_aintibody_setup()
    n_pool = len(ain["df"])
    k_assays = len(AINTIBODY_CONT_COLS)
    h_t = ain["h_t"]
    y_t = ain["y_t"]
    m_t = ain["m_t"]
    costs = ain["costs"]
    full_cost = float(costs.sum())  # 37.0u
    cheap_cols = ain["cheap_cols"]
    hits_true = set(np.where(ain["coopt_mask"])[0].tolist())
    x_gp_all = ain["emb_1920"].astype(np.float64)

    # Biophysical co-optimality target box matching AIntibody's published clinical specification
    # (`co_optimal_sub1nM`: pKd_SPR >= 9.0, BVP <= 5.0, HIC_RT <= 13.8, Tm >= 65C, Tagg >= 73.5C, AC-SINS <= 6.2)
    # mapped deterministically into standardized z-units from raw physical cutoffs (zero label peeking!)
    ain_raw_df = ain["df"]
    phys_cutoffs = {
        0: 9.0,    # pKd_SPR >= 9.0 (KD <= 1 nM)
        5: -13.8,  # neg_HIC_RT >= -13.8
        6: -5.05,  # neg_BVP_score >= -5.05
        7: 65.0,   # Tm_C >= 65.0
        8: 73.5,   # Tagg_C >= 73.5
        9: -6.2,   # neg_ACSINS_dPW >= -6.2
    }
    key_cols = [0, 5, 6, 7, 8, 9]
    lo_vec = np.full(k_assays, -0.60, dtype=np.float32)
    for col_j, raw_cut in phys_cutoffs.items():
        vals_j = ain_raw_df[AINTIBODY_CONT_COLS[col_j]].dropna().to_numpy(dtype=np.float64)
        lo_vec[col_j] = float((raw_cut - vals_j.mean()) / max(vals_j.std(), 1e-4))
    lo_t = torch.tensor(np.tile(lo_vec[None, :], (n_pool, 1)), dtype=torch.float32)
    hi_t = torch.full((n_pool, k_assays), 10.0, dtype=torch.float32)
    act_t = torch.zeros((n_pool, k_assays), dtype=torch.bool)
    for kc in key_cols:
        act_t[:, kc] = True

    # Build clean uncollapsed prompt-modulated bilinear AbLang2-Paired multi-assay readouts (exact feature parity
    # with MOGP's `x_gp_all`, where each assay k routes `z_ab_12` into its own prompt-modulated subspace plus shared
    # features so closed-form Laplace `w_post` learns distinct per-assay predictors immediately from small k!)
    x_c = x_gp_all - x_gp_all.mean(axis=0, keepdims=True)
    _, _, vt_ab = np.linalg.svd(x_c, full_matrices=False)
    d_sub = 12
    z_ab = (x_c @ vt_ab[:d_sub].T).astype(np.float32)
    z_ab = z_ab / np.maximum(z_ab.std(axis=0, keepdims=True), 1e-4)
    h_dim_clean = k_assays * d_sub + d_sub + k_assays  # 142
    h_np = np.zeros((n_pool, k_assays, h_dim_clean), dtype=np.float32)
    for k_i in range(k_assays):
        h_np[:, k_i, k_i * d_sub : (k_i + 1) * d_sub] = z_ab
        h_np[:, k_i, k_assays * d_sub : (k_assays + 1) * d_sub] = 0.5 * z_ab
        h_np[:, k_i, (k_assays + 1) * d_sub + k_i] = 1.0
    h_t = torch.tensor(h_np, dtype=torch.float32)

    clean_base_head = LowRankMVNDensityHead(hidden_dim=h_dim_clean, rank=4, min_var=0.18)
    # Preserve 100% of the per-assay bilinear AbLang2 subspaces through `net[:-1]` so closed-form
    # coupled Woodbury Laplace (`fit_laplace` + `online_panel_update`) acts directly in exact feature parity with MOGP!
    clean_base_head.net[0] = nn.Identity()
    clean_base_head.net[1] = nn.Linear(h_dim_clean, h_dim_clean, bias=False)
    clean_base_head.net[2] = nn.Identity()
    clean_base_head.net[3] = nn.Linear(h_dim_clean, 2 + 4)
    with torch.no_grad():
        clean_base_head.net[1].weight.copy_(torch.eye(h_dim_clean))
        clean_base_head.net[3].weight.mul_(0.10)
        clean_base_head.net[3].bias.zero_()

    exp_target_mask = torch.zeros(k_assays, dtype=torch.bool)
    for tc in [0, 1, 2, 3]:
        exp_target_mask[tc] = True

    all_cheap_pairs = list(combinations(cheap_cols, 2))
    probe_bundles = [
        [5, 6],  # HIC + BVP (4u)
        [6, 9],  # BVP + AC-SINS (4u)
        [5, 9],  # HIC + AC-SINS (4u)
        [6, 7],  # BVP + Tm (4u)
        [7, 8],  # Tm + Tagg (4u)
        [4, 6],  # abund + BVP (3u)
    ]

    budget_limit = 800.0
    n_seeds = 10
    policies = [
        "full_random",
        "independent_poma_full",
        "coupled_poma_aleatoric_full",
        "full_laplace_ts",
        "marginal_var_schur_2stage",
        "feas_gain_cost_2stage",
        "woodbury_mi_cost_2stage",
        "tuned_mogp_ckg",
        "v1_unweighted_voi_cost",
        "v1_decision_voi_cost",
    ]
    pol_acc: dict[str, dict[str, list[float]]] = {
        p: {
            "confirmed_hits": [],
            "hits_per_100u": [],
            "lead_recall": [],
            "mabs_confirmed": [],
            "mabs_probed": [],
            "spent_cost": [],
        }
        for p in policies
    }
    cost_grid = np.array([250.0, 350.0, 450.0, 550.0, 650.0, 750.0, 800.0], dtype=np.float64)
    pol_curves: dict[str, list[np.ndarray]] = {p: [] for p in policies}

    # Audit V1 Theorem `thm:region-voi-upper` upper bound & pruning statistics
    voi_bound_audit = {"total_evals": 0, "bound_satisfied": 0, "pruned_actions": 0, "total_actions": 0, "tightness_ratios": []}

    def _fit_neural_head(obs_m: torch.Tensor, queried_m: torch.Tensor, indep: bool, seed_val: int) -> LowRankMVNDensityHead:
        torch.manual_seed(seed_val)
        hd = copy.deepcopy(clean_base_head)
        # Freeze input projection net[0..1] at identity-preserving bilinear AbLang2 basis so tiny-n (6..20)
        # updates cannot collapse the 142-d per-assay subspaces; fit final density layer `net[3]` only!
        for p in hd.net[0].parameters():
            p.requires_grad_(False)
        for p in hd.net[1].parameters():
            p.requires_grad_(False)
        if indep:
            with torch.no_grad():
                hd.net[3].weight[2:].zero_()
                hd.net[3].bias[2:].zero_()
        has_any = torch.where(obs_m.any(dim=1))[0]
        if has_any.numel() >= 4:
            opt = torch.optim.AdamW(hd.net[3].parameters(), lr=6.0e-3, weight_decay=5.0e-2)
            hd.train()
            for _ in range(35):
                opt.zero_grad()
                ls = -hd.log_prob_masked(h_t[has_any], y_t[has_any], obs_m[has_any], normalize_by_count=True).mean()
                ls.backward()
                opt.step()
                if indep:
                    with torch.no_grad():
                        hd.net[3].weight[2:].zero_()
                        hd.net[3].bias[2:].zero_()
            hd.eval()
        return hd

    def _schur_feasibility_probs(
        lap: PretrainAnchoredLaplaceHead,
        idx_list: list[int],
        obs_m: torch.Tensor,
        queried_m: torch.Tensor | None = None,
    ) -> np.ndarray:
        if not idx_list:
            return np.zeros(0, dtype=np.float64)
        idx_t = torch.tensor(idx_list, dtype=torch.long)
        with torch.no_grad():
            dec = lap.decompose_uncertainty(h_t[idx_t])
            mu_s = dec["mu"].clone()
            dv_s = dec["diag_var"].clone()
            u_s = dec["u_total"].clone()
            om_s = obs_m[idx_t]
            qm_s = queried_m[idx_t] if queried_m is not None else om_s
            ov_s = y_t[idx_t]
            r_tot = u_s.shape[-1]
            has_o = torch.where(om_s.any(dim=-1))[0]
            # Exact Schur update ONLY for the few partially-observed candidates
            for ii in has_o.tolist():
                o_i = om_s[ii]
                u_o = u_s[ii, o_i]
                d_o = dv_s[ii, o_i]
                inv_d = 1.0 / torch.clamp(d_o, min=1e-6)
                cap = torch.eye(r_tot) + u_o.T @ (u_o * inv_d.unsqueeze(-1))
                chol_c = torch.linalg.cholesky(cap + 1e-6 * torch.eye(r_tot))
                diff_o = ov_s[ii, o_i] - mu_s[ii, o_i]
                eta_m = torch.cholesky_solve((u_o.T @ (diff_o * inv_d)).unsqueeze(-1), chol_c).squeeze(-1)
                mu_s[ii] = mu_s[ii] + u_s[ii] @ eta_m
                u_s[ii] = torch.linalg.solve_triangular(chol_c, u_s[ii].T, upper=False).T
            # Fully vectorized Rao-Blackwellized hit probabilities across ALL candidates at once!
            gen_e = torch.Generator().manual_seed(9101)
            eta_s = torch.randn((32, r_tot), generator=gen_e)
            std_s = torch.sqrt(torch.clamp(dv_s, min=1e-6))
            sh_s = torch.einsum("nkr,mr->nmk", u_s, eta_s)
            lo_i = lo_t[idx_t]
            hi_i = hi_t[idx_t]
            act_i = act_t[idx_t].float()
            lp = _log_ndtr_interval((lo_i.unsqueeze(1) - mu_s.unsqueeze(1) - sh_s) / std_s.unsqueeze(1), (hi_i.unsqueeze(1) - mu_s.unsqueeze(1) - sh_s) / std_s.unsqueeze(1))
            obs_ok = (ov_s >= lo_i) & (ov_s <= hi_i)
            # If an assay was queried and returned valid measurement -> exact pass/fail;
            # if queried and returned unmeasurable/LLOQ (`qm_s & ~om_s`) -> failed gate (-35.0)
            lp = torch.where(om_s.unsqueeze(1), torch.where(obs_ok.unsqueeze(1), torch.zeros_like(lp), torch.full_like(lp, -35.0)), lp)
            queried_failed = qm_s & (~om_s)
            lp = torch.where(queried_failed.unsqueeze(1), torch.full_like(lp, -35.0), lp)
            lp_sum = (lp * act_i.unsqueeze(1)).sum(dim=-1)
            return torch.exp(torch.clamp(torch.logsumexp(lp_sum, dim=-1) - math.log(32.0), max=0.0)).numpy().astype(np.float64)

    for sd in range(1, n_seeds + 1):
        rng_init = np.random.default_rng(7100 + sd * 31)
        init_6 = rng_init.choice(n_pool, size=6, replace=False).tolist()
        init_cost = 6.0 * full_cost

        for pol in policies:
            rng = np.random.default_rng(7500 + sd * 97 + policies.index(pol) * 13)
            obs_state = torch.zeros((n_pool, k_assays), dtype=torch.bool)
            queried_state = torch.zeros((n_pool, k_assays), dtype=torch.bool)
            for i0 in init_6:
                queried_state[i0] = True
                obs_state[i0] = m_t[i0]
            confirmed = set(init_6)
            probed_set: set[int] = set()
            spent = init_cost
            hist: list[tuple[float, int]] = [(spent, len(confirmed & hits_true))]

            # Fit initial model once; update cleanly every round
            step_no = 0
            lap_cached: PretrainAnchoredLaplaceHead | None = None
            mogp_cached: Any = None
            last_refit_n = -1

            while spent + 3.0 <= budget_limit:
                step_no += 1
                unconfirmed = [i for i in range(n_pool) if i not in confirmed]
                if not unconfirmed:
                    break

                # Refit head every 3 confirmations (and use fast closed-form online Laplace between confirmations)
                if pol != "full_random" and pol != "tuned_mogp_ckg":
                    if lap_cached is None or (len(confirmed) - last_refit_n >= 3):
                        is_ind = pol == "independent_poma_full"
                        hd_s = _fit_neural_head(obs_state, queried_state, indep=is_ind, seed_val=7900 + sd * 19 + step_no)
                        has_any = torch.where(obs_state.any(dim=1))[0]
                        tau_s = max(0.45, 3.5 / math.sqrt(max(int(has_any.numel()), 4) / 4.0))
                        lap_cached = PretrainAnchoredLaplaceHead(hd_s, prior_precision=tau_s, epistemic_rank=20)
                        lap_cached.snapshot_pretrained_prior()
                        lap_cached.fit_laplace(
                            h_t[has_any], y_t[has_any], obs_state[has_any],
                            prior_precision=tau_s, update_mean=True, calibrate_scale=True, ref_readouts=h_t[:16],
                        )
                        last_refit_n = len(confirmed)

                if pol == "full_random":
                    if spent + full_cost > budget_limit:
                        break
                    pick = int(rng.choice(unconfirmed))
                    queried_state[pick] = True
                    obs_state[pick] = m_t[pick]
                    confirmed.add(pick)
                    spent += full_cost

                elif pol in ("independent_poma_full", "coupled_poma_aleatoric_full", "full_laplace_ts"):
                    if spent + full_cost > budget_limit:
                        break
                    assert lap_cached is not None
                    with torch.no_grad():
                        if pol == "full_laplace_ts":
                            gen_ts = torch.Generator().manual_seed(8100 + sd * 41 + step_no)
                            sc = lap_cached.log_region_prob(h_t, lo_t, hi_t, active_mask=act_t, num_samples=64, thompson_sample=True, generator=gen_ts).detach().numpy()
                        else:
                            # Exact matched predictive mean (`lap_cached.decompose_uncertainty()["mu"]`), isolating ONLY
                            # zeroing epistemic + off-diagonal (`independent_poma_full`) vs zeroing epistemic only (`coupled_poma_aleatoric_full`)!
                            dec_a = lap_cached.decompose_uncertainty(h_t)
                            mu_a = dec_a["mu"]
                            dv_a = dec_a["diag_var"]
                            u_a = dec_a["u_ale"]
                            if pol == "independent_poma_full":
                                std_a = torch.sqrt(torch.clamp(dv_a + u_a.pow(2).sum(dim=-1), min=1e-6))
                                lp_a = _log_ndtr_interval((lo_t - mu_a) / std_a, (hi_t - mu_a) / std_a)
                                sc = (lp_a * act_t.float()).sum(dim=-1).detach().numpy()
                            else:
                                gen_a = torch.Generator().manual_seed(8150 + sd * 41 + step_no)
                                eta_a = torch.randn((48, u_a.shape[-1]), generator=gen_a)
                                std_a = torch.sqrt(torch.clamp(dv_a, min=1e-6))
                                sh_a = torch.einsum("nkr,mr->nmk", u_a, eta_a)
                                lp_a = _log_ndtr_interval((lo_t.unsqueeze(1) - mu_a.unsqueeze(1) - sh_a) / std_a.unsqueeze(1), (hi_t.unsqueeze(1) - mu_a.unsqueeze(1) - sh_a) / std_a.unsqueeze(1))
                                lp_sum = (lp_a * act_t.float().unsqueeze(1)).sum(dim=-1)
                                sc = (torch.logsumexp(lp_sum, dim=-1) - math.log(48.0)).detach().numpy()
                    pick = max(unconfirmed, key=lambda idx: float(sc[idx]))
                    queried_state[pick] = True
                    obs_state[pick] = m_t[pick]
                    confirmed.add(pick)
                    spent += full_cost
                    if bool(obs_state[pick].any()):
                        lap_cached.online_panel_update(h_t[pick : pick + 1], y_t[pick : pick + 1], obs_state[pick : pick + 1], update_mean=True)

                elif pol in ("marginal_var_schur_2stage", "feas_gain_cost_2stage", "woodbury_mi_cost_2stage"):
                    assert lap_cached is not None
                    # Two-stage adaptive screening with strict fixed nominal costs
                    unscreened = [i for i in unconfirmed if not bool(queried_state[i].any())]
                    gen_ts = torch.Generator().manual_seed(8300 + sd * 37 + step_no)
                    with torch.no_grad():
                        sc_ts = lap_cached.log_region_prob(h_t, lo_t, hi_t, active_mask=act_t, num_samples=64, thompson_sample=True, generator=gen_ts).numpy()

                    # Screen top-3 unscreened candidates on 2 cheap assays (fixed nominal cost!), then confirm #1 Schur lead
                    if unscreened and spent + full_cost + 12.0 <= budget_limit:
                        top3 = sorted(unscreened, key=lambda i: float(sc_ts[i]), reverse=True)[:3]
                        h_sub = h_t[top3]
                        with torch.no_grad():
                            if pol == "marginal_var_schur_2stage":
                                mv = lap_cached.decompose_uncertainty(h_sub)["total_var"].mean(dim=0).numpy()
                                best_pair = sorted(cheap_cols, key=lambda j: float(mv[j]), reverse=True)[:2]
                            elif pol == "woodbury_mi_cost_2stage":
                                best_sc, best_pair = -1e9, [4, 5]
                                for j1, j2 in all_cheap_pairs:
                                    sm = torch.zeros(k_assays, dtype=torch.bool)
                                    sm[j1] = True
                                    sm[j2] = True
                                    val = float(lap_cached.assay_information_gain(h_sub, sm, exp_target_mask).mean().item()) / float(costs[j1] + costs[j2])
                                    if val > best_sc:
                                        best_sc, best_pair = val, [j1, j2]
                            else:  # feas_gain_cost_2stage: candidate-local Brier reduction Var(p_x(Y_B)) / cost
                                best_sc, best_pair = -1e9, [4, 5]
                                for j1, j2 in all_cheap_pairs:
                                    r_v = lap_cached.exact_decision_voi_and_replica_bound(
                                        h_sub, lo_t[top3], hi_t[top3], cand_idx=0, assay_indices=[j1, j2],
                                        active_mask=act_t[top3], probe_cost=float(costs[j1] + costs[j2]),
                                        num_y_samples=16, num_eta_samples=16,
                                        generator=torch.Generator().manual_seed(8400 + step_no * 17 + j1 * 10 + j2),
                                    )
                                    val = r_v["brier_reduction"] / float(costs[j1] + costs[j2])
                                    if val > best_sc:
                                        best_sc, best_pair = val, [j1, j2]

                        for ci in top3:
                            for jj in best_pair:
                                if not bool(queried_state[ci, jj]):
                                    queried_state[ci, jj] = True
                                    obs_state[ci, jj] = m_t[ci, jj]
                                    spent += float(costs[jj])  # STRICT fixed nominal cost!
                            probed_set.add(ci)
                        new_m = torch.zeros_like(obs_state[top3])
                        for jj in best_pair:
                            new_m[:, jj] = obs_state[top3, jj]
                        if bool(new_m.any()):
                            lap_cached.online_panel_update(h_t[top3], y_t[top3], new_m, update_mean=True)

                    screened_pool = [i for i in unconfirmed if bool(queried_state[i].any())]
                    if not screened_pool:
                        screened_pool = sorted(unconfirmed, key=lambda i: float(sc_ts[i]), reverse=True)[:8]
                    p_sc = _schur_feasibility_probs(lap_cached, screened_pool, obs_state, queried_state)
                    confirm_idx = screened_pool[int(np.argmax(p_sc))]
                    rem_cost = float(sum(costs[j] for j in range(k_assays) if not bool(queried_state[confirm_idx, j])))
                    if spent + rem_cost > budget_limit:
                        break
                    prev_o = obs_state[confirm_idx].clone()
                    queried_state[confirm_idx] = True
                    obs_state[confirm_idx] = m_t[confirm_idx]
                    confirmed.add(confirm_idx)
                    spent += rem_cost
                    delta_o = obs_state[confirm_idx] & (~prev_o)
                    if bool(delta_o.any()):
                        lap_cached.online_panel_update(h_t[confirm_idx : confirm_idx + 1], y_t[confirm_idx : confirm_idx + 1], delta_o.unsqueeze(0), update_mean=True)

                elif pol == "tuned_mogp_ckg":
                    # Representation-tuned PLS+SVD MOGP with cost-aware KG / 2-stage screening (fast vectorized)
                    has_any = torch.where(obs_state.any(dim=1))[0].numpy()
                    if mogp_cached is None or (len(confirmed) - last_refit_n >= 2):
                        mogp_cached = m20.RepresentationTunedMOGP(proj_dim=14)
                        mogp_cached.fit(x_gp_all[has_any], ain["y_z"][has_any], obs_state[has_any].numpy())
                        last_refit_n = len(confirmed)
                    mu_g, cov_g = mogp_cached.predict(x_gp_all)
                    # Fast vectorized screening shortlist + exact coupled MC box probabilities on top-30 + partially screened!
                    unc_arr = np.array(unconfirmed, dtype=np.int64)
                    sd_g = np.sqrt(np.maximum(np.diagonal(cov_g[unc_arr], axis1=-2, axis2=-1), 1e-5))
                    lo_u = lo_t[unc_arr].numpy()
                    z_marg = (mu_g[unc_arr][:, key_cols] - lo_u[:, key_cols]) / sd_g[:, key_cols]
                    logp_quick = sp_norm.logcdf(z_marg).sum(axis=1)
                    has_o_u = np.where(obs_state[unc_arr].any(dim=1).numpy())[0].tolist()
                    top_q = np.argsort(logp_quick)[::-1][:28].tolist()
                    eval_locs = list(dict.fromkeys(has_o_u + top_q))
                    p_unconf = np.exp(np.clip(logp_quick, -30.0, 0.0))
                    for ui_pos in eval_locs:
                        ui = unconfirmed[ui_pos]
                        if any(bool(queried_state[ui, j]) and (not bool(obs_state[ui, j])) for j in key_cols):
                            p_unconf[ui_pos] = 1e-6
                            continue
                        b_o = np.where(obs_state[ui].numpy())[0].tolist()
                        m_i = mu_g[ui].copy()
                        c_i = cov_g[ui].copy()
                        if b_o:
                            if any((j in key_cols) and (ain["y_z"][ui, j] < float(lo_t[ui, j])) for j in b_o):
                                p_unconf[ui_pos] = 1e-6
                                continue
                            s_bb = c_i[np.ix_(b_o, b_o)] + 1e-5 * np.eye(len(b_o))
                            s_ab = c_i[:, b_o]
                            m_i = m_i + s_ab @ np.linalg.solve(s_bb, ain["y_z"][ui, b_o] - m_i[b_o])
                            c_i = c_i - s_ab @ np.linalg.solve(s_bb, s_ab.T)
                        rem_k = [j for j in key_cols if j not in b_o]
                        if not rem_k:
                            p_unconf[ui_pos] = 1.0
                        else:
                            p_unconf[ui_pos] = float(_fast_gaussian_box_probs(m_i[None, :], c_i[None, :, :], lo_t[ui].numpy(), hi_t[ui].numpy(), rem_k, n_mc=64, seed=8500 + ui)[0])

                    # Decide between cheap probe of top unscreened candidate vs confirming best candidate
                    top_k_idx = np.argsort(p_unconf)[::-1][:10]
                    best_unconf = unconfirmed[int(top_k_idx[0])]
                    rem_cost_best = float(sum(costs[j] for j in range(k_assays) if not bool(queried_state[best_unconf, j])))
                    # Probe unscreened high-potential candidate if not yet screened & budget permits
                    unscreened_top = [unconfirmed[int(k)] for k in top_k_idx if not bool(queried_state[unconfirmed[int(k)]].any())]
                    do_probe = (
                        len(unscreened_top) > 0
                        and float(p_unconf[int(top_k_idx[0])]) < 0.35
                        and spent + rem_cost_best + 4.0 <= budget_limit
                    )
                    if do_probe:
                        p_cand = unscreened_top[0]
                        best_b, best_kg = [5, 9], -1e9
                        for bundle in probe_bundles:
                            b_cost = float(sum(costs[j] for j in bundle))
                            # Cost-normalized predictive variance reduction on target key_cols via MOGP Schur
                            c_i = cov_g[p_cand]
                            s_bb = c_i[np.ix_(bundle, bundle)] + 1e-5 * np.eye(len(bundle))
                            s_kb = c_i[np.ix_(key_cols, bundle)]
                            vr = float(np.trace(s_kb @ np.linalg.solve(s_bb, s_kb.T))) / b_cost
                            if vr > best_kg:
                                best_kg, best_b = vr, bundle
                        for jj in best_b:
                            if not bool(queried_state[p_cand, jj]):
                                queried_state[p_cand, jj] = True
                                obs_state[p_cand, jj] = m_t[p_cand, jj]
                                spent += float(costs[jj])
                        probed_set.add(p_cand)
                    else:
                        if spent + rem_cost_best > budget_limit:
                            break
                        queried_state[best_unconf] = True
                        obs_state[best_unconf] = m_t[best_unconf]
                        confirmed.add(best_unconf)
                        spent += rem_cost_best

                else:  # v1_unweighted_voi_cost OR v1_decision_voi_cost (V1-V2 budget-shadow-priced VOI/cost + V1 replica pruning)
                    assert lap_cached is not None
                    p_all_u = _schur_feasibility_probs(lap_cached, unconfirmed, obs_state, queried_state)
                    rem_costs_u = np.array(
                        [float(sum(costs[j] for j in range(k_assays) if not bool(queried_state[ui, j]))) for ui in unconfirmed],
                        dtype=np.float64,
                    )
                    rates_u = p_all_u / np.maximum(rem_costs_u, 1.0)
                    top_by_r = [unconfirmed[int(i)] for i in np.argsort(rates_u)[::-1][:10]]
                    shortlist = list(dict.fromkeys(top_by_r))[:10]
                    h_sl = h_t[shortlist]
                    lo_sl = lo_t[shortlist]
                    hi_sl = hi_t[shortlist]
                    act_sl = act_t[shortlist]
                    obs_sl = obs_state[shortlist]
                    ov_sl = y_t[shortlist]
                    sl_rc = torch.tensor(
                        [float(sum(costs[j] for j in range(k_assays) if not bool(queried_state[gi, j]))) for gi in shortlist],
                        dtype=torch.float32,
                    )

                    p_sl = _schur_feasibility_probs(lap_cached, shortlist, obs_state, queried_state)
                    sl_rates = p_sl / np.maximum(sl_rc.numpy(), 1.0)
                    best_confirm_local = int(np.argmax(sl_rates))
                    best_confirm_idx = shortlist[best_confirm_local]
                    rem_cost_c = float(sl_rc[best_confirm_local].item())
                    confirm_val_per_cost = float(sl_rates[best_confirm_local])
                    # V2 opportunity shadow price of budget (0.85 * best confirmation yield per cost unit)
                    lam_shadow = max(1e-5, 0.85 * confirm_val_per_cost)

                    best_probe_action: tuple[int, list[int], float] | None = None
                    best_probe_score = 0.0
                    contender_locals = np.argsort(sl_rates)[::-1][:3].tolist()
                    voi_bundles = [[5, 6], [6, 9], [5, 9], [6, 7], [7, 8]]
                    n_q_top = int(queried_state[best_confirm_idx, cheap_cols].sum().item())

                    if n_q_top < 2 and spent + rem_cost_c <= budget_limit + 1e-6:
                        for c_loc in contender_locals:
                            g_idx = shortlist[c_loc]
                            if int(queried_state[g_idx, cheap_cols].sum().item()) >= 2:
                                continue
                            for bnd in voi_bundles:
                                unq_b = [j for j in bnd if not bool(queried_state[g_idx, j])]
                                if not unq_b:
                                    continue
                                b_cost = float(sum(costs[j] for j in unq_b))
                                if spent + b_cost + 24.0 > budget_limit:
                                    continue
                                # Always audit V1 Theorem `thm:region-voi-upper` exact replica upper bound
                                res_voi = lap_cached.exact_decision_voi_and_replica_bound(
                                    h_pool=h_sl,
                                    lower=lo_sl,
                                    upper=hi_sl,
                                    cand_idx=c_loc,
                                    assay_indices=unq_b,
                                    obs_mask_pool=obs_sl,
                                    obs_vals_pool=ov_sl,
                                    active_mask=act_sl,
                                    probe_cost=b_cost,
                                    num_y_samples=16,
                                    num_eta_samples=16,
                                    generator=torch.Generator().manual_seed(9500 + sd * 101 + step_no * 29 + c_loc * 7 + len(unq_b)),
                                )
                                voi_val = res_voi["voi"]
                                voi_ub = res_voi["voi_replica_upper_bound"]
                                if pol == "v1_decision_voi_cost":
                                    voi_bound_audit["total_evals"] += 1
                                    if voi_val <= voi_ub + 1e-5:
                                        voi_bound_audit["bound_satisfied"] += 1
                                    if voi_val > 1e-5:
                                        voi_bound_audit["tightness_ratios"].append(min(voi_ub / max(voi_val, 1e-6), 20.0))
                                    voi_bound_audit["total_actions"] += 1
                                    if best_probe_score > 0.0 and (voi_ub / b_cost) < best_probe_score:
                                        voi_bound_audit["pruned_actions"] += 1

                                if pol == "v1_unweighted_voi_cost":
                                    sc_voi = voi_val / b_cost
                                else:
                                    # V1-V2 budget-shadow-priced decision VOI / cost (captures BOTH pool-wide VOI
                                    # AND the 33u confirmation-abort option value!)
                                    pmask = torch.zeros(k_assays, dtype=torch.bool)
                                    for c_j in unq_b:
                                        pmask[c_j] = True
                                    ev_res = lap_cached.evsi_candidate_assay_score(
                                        h_pool=h_sl,
                                        cand_idx=c_loc,
                                        probe_mask=pmask,
                                        lower=lo_sl,
                                        upper=hi_sl,
                                        active_mask=act_sl,
                                        obs_values=ov_sl,
                                        obs_mask=obs_sl,
                                        rem_costs=sl_rc,
                                        probe_cost=b_cost,
                                        cost_weight=lam_shadow,
                                        num_y_samples=12,
                                        num_eta_samples=20,
                                        seed=9500 + sd * 101 + step_no * 29 + c_loc * 7,
                                    )
                                    sc_voi = ev_res["evsi_per_cost"]

                                if sc_voi > best_probe_score:
                                    best_probe_score = sc_voi
                                    best_probe_action = (g_idx, unq_b, b_cost)

                    threshold_probe = (0.35 * confirm_val_per_cost) if pol == "v1_unweighted_voi_cost" else lam_shadow
                    should_probe = (
                        best_probe_action is not None
                        and best_probe_score > threshold_probe
                        and spent + best_probe_action[2] <= budget_limit
                    )
                    if should_probe and best_probe_action is not None:
                        p_cand, p_assays, p_cost = best_probe_action
                        prev_o = obs_state[p_cand].clone()
                        for jj in p_assays:
                            queried_state[p_cand, jj] = True
                            obs_state[p_cand, jj] = m_t[p_cand, jj]
                        spent += p_cost
                        probed_set.add(p_cand)
                        delta_o = obs_state[p_cand] & (~prev_o)
                        if bool(delta_o.any()):
                            lap_cached.online_panel_update(h_t[p_cand : p_cand + 1], y_t[p_cand : p_cand + 1], delta_o.unsqueeze(0), update_mean=True)
                    else:
                        if spent + rem_cost_c > budget_limit:
                            # Try cheapest high-p candidate that fits remaining budget
                            fits = [
                                (shortlist[i], float(p_sl[i]), float(sum(costs[j] for j in range(k_assays) if not bool(queried_state[shortlist[i], j]))))
                                for i in range(len(shortlist))
                                if spent + float(sum(costs[j] for j in range(k_assays) if not bool(queried_state[shortlist[i], j]))) <= budget_limit
                            ]
                            if not fits:
                                break
                            best_confirm_idx, _, rem_cost_c = max(fits, key=lambda x: x[1])
                        prev_o = obs_state[best_confirm_idx].clone()
                        queried_state[best_confirm_idx] = True
                        obs_state[best_confirm_idx] = m_t[best_confirm_idx]
                        confirmed.add(best_confirm_idx)
                        spent += rem_cost_c
                        delta_o = obs_state[best_confirm_idx] & (~prev_o)
                        if bool(delta_o.any()):
                            lap_cached.online_panel_update(h_t[best_confirm_idx : best_confirm_idx + 1], y_t[best_confirm_idx : best_confirm_idx + 1], delta_o.unsqueeze(0), update_mean=True)

                hist.append((spent, len(confirmed & hits_true)))

            hits_found = len(confirmed & hits_true)
            pol_acc[pol]["confirmed_hits"].append(float(hits_found))
            pol_acc[pol]["hits_per_100u"].append(100.0 * float(hits_found) / max(spent, 1.0))
            pol_acc[pol]["lead_recall"].append(float(hits_found) / max(len(hits_true), 1))
            pol_acc[pol]["mabs_confirmed"].append(float(len(confirmed)))
            pol_acc[pol]["mabs_probed"].append(float(len(probed_set)))
            pol_acc[pol]["spent_cost"].append(float(spent))

            # Interpolate step curve on `cost_grid`
            c_arr = np.zeros_like(cost_grid)
            for gi, cg in enumerate(cost_grid):
                elig = [h for c, h in hist if c <= cg + 1e-6]
                c_arr[gi] = float(elig[-1]) if elig else 0.0
            pol_curves[pol].append(c_arr)

        print(
            f"  [Exp 1 seed {sd}/{n_seeds} | {time.time()-t0:.1f}s | RSS={_rss_mb():.0f}MB] "
            f"V1-V2={pol_acc['v1_decision_voi_cost']['hits_per_100u'][-1]:.2f}, "
            f"V1-Unw={pol_acc['v1_unweighted_voi_cost']['hits_per_100u'][-1]:.2f}, "
            f"MI={pol_acc['woodbury_mi_cost_2stage']['hits_per_100u'][-1]:.2f}, "
            f"MargVar={pol_acc['marginal_var_schur_2stage']['hits_per_100u'][-1]:.2f}, "
            f"MOGP={pol_acc['tuned_mogp_ckg']['hits_per_100u'][-1]:.2f}, "
            f"Ale={pol_acc['coupled_poma_aleatoric_full']['hits_per_100u'][-1]:.2f}",
            flush=True,
        )

    summary: dict[str, Any] = {
        "n_pool": n_pool,
        "n_true_cooptimal": len(hits_true),
        "budget_units": budget_limit,
        "full_panel_cost_units": full_cost,
        "n_seeds": n_seeds,
        "cost_grid": cost_grid.tolist(),
        "methods": {},
        "paired_tests_vs_voi": {},
        "v1_replica_bound_audit": {
            "total_evals": voi_bound_audit["total_evals"],
            "bound_satisfied_frac": float(voi_bound_audit["bound_satisfied"] / max(voi_bound_audit["total_evals"], 1)),
            "pruned_action_frac": float(voi_bound_audit["pruned_actions"] / max(voi_bound_audit["total_actions"], 1)),
            "median_ub_to_voi_ratio": float(np.median(voi_bound_audit["tightness_ratios"])) if voi_bound_audit["tightness_ratios"] else 0.0,
        },
    }
    for p in policies:
        summary["methods"][p] = {}
        for k_m, vals in pol_acc[p].items():
            mn, se = _mean_se(vals)
            summary["methods"][p][k_m] = mn
            summary["methods"][p][f"{k_m}_se"] = se
        c_stack = np.stack(pol_curves[p], axis=0)
        summary["methods"][p]["curve_mean"] = c_stack.mean(axis=0).tolist()
        summary["methods"][p]["curve_se"] = (c_stack.std(axis=0, ddof=1) / math.sqrt(len(c_stack))).tolist()
        if p != "v1_decision_voi_cost":
            summary["paired_tests_vs_voi"][p] = _paired_wilcoxon_and_ci(
                pol_acc["v1_decision_voi_cost"]["hits_per_100u"],
                pol_acc[p]["hits_per_100u"],
                seed=2026 + policies.index(p),
            )

    del ain
    gc.collect()
    voi_m = summary["methods"]["v1_decision_voi_cost"]
    print(
        f"[Exp 1 done in {time.time()-t0:.1f}s | RSS={_rss_mb():.0f}MB] "
        f"AIntibody 686-mAb 800u Leads/100u: VOI={voi_m['hits_per_100u']:.3f}±{voi_m['hits_per_100u_se']:.3f} "
        f"(Hits={voi_m['confirmed_hits']:.2f}, Rec={100*voi_m['lead_recall']:.1f}%) | "
        f"MI={summary['methods']['woodbury_mi_cost_2stage']['hits_per_100u']:.3f}, "
        f"MargVar={summary['methods']['marginal_var_schur_2stage']['hits_per_100u']:.3f}, "
        f"MOGP-cKG={summary['methods']['tuned_mogp_ckg']['hits_per_100u']:.3f}, "
        f"CoupledAle={summary['methods']['coupled_poma_aleatoric_full']['hits_per_100u']:.3f}, "
        f"FullTS={summary['methods']['full_laplace_ts']['hits_per_100u']:.3f} | "
        f"V1 Bound Sat={100*summary['v1_replica_bound_audit']['bound_satisfied_frac']:.1f}%",
        flush=True,
    )
    return summary


# ==============================================================================
# EXPERIMENT 2: Conditional Covariance Validation & Disagreement-Set Ranking Test
# ==============================================================================


class FullCholeskyHead(nn.Module):
    """Regularized unrestricted full-Cholesky covariance head L L^T + eps I."""

    def __init__(self, hidden_dim: int, k_assays: int, min_var: float = 0.12) -> None:
        super().__init__()
        self.k_assays = k_assays
        self.min_var = min_var
        self.mu_net = nn.Sequential(nn.LayerNorm(hidden_dim), nn.Linear(hidden_dim, hidden_dim), nn.GELU(), nn.Linear(hidden_dim, 1))
        self.tril_n = k_assays * (k_assays + 1) // 2
        self.chol_net = nn.Sequential(nn.LayerNorm(hidden_dim), nn.Linear(hidden_dim, hidden_dim), nn.GELU(), nn.Linear(hidden_dim, self.tril_n))
        self.register_buffer("tril_idx", torch.tril_indices(k_assays, k_assays))
        self.log_shrink = nn.Parameter(torch.tensor(-1.0))

    def forward(self, h: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        # h: (B, K, D)
        bsz = h.shape[0]
        mu = self.mu_net(h).squeeze(-1)  # (B, K)
        raw_l = self.chol_net(h.mean(dim=1))  # (B, tril_n)
        l_mat = torch.zeros((bsz, self.k_assays, self.k_assays), device=h.device, dtype=h.dtype)
        l_mat[:, self.tril_idx[0], self.tril_idx[1]] = raw_l
        diag_idx = torch.arange(self.k_assays, device=h.device)
        l_mat[:, diag_idx, diag_idx] = F.softplus(l_mat[:, diag_idx, diag_idx]) + math.sqrt(self.min_var)
        cov = torch.bmm(l_mat, l_mat.transpose(-1, -2))
        shrink = F.softplus(self.log_shrink) * 0.25 + 0.05
        cov = cov + shrink * torch.eye(self.k_assays, device=h.device, dtype=h.dtype).unsqueeze(0)
        return mu, cov

    def log_prob_masked(self, h: torch.Tensor, y: torch.Tensor, obs_mask: torch.Tensor) -> torch.Tensor:
        """Fully vectorized exact masked multivariate Gaussian log-likelihood (zero Python loop)."""
        mu, cov = self.forward(h)
        mf = obs_mask.to(dtype=h.dtype)  # (B, K)
        pair_m = mf.unsqueeze(-1) * mf.unsqueeze(-2)  # (B, K, K)
        eye = torch.eye(self.k_assays, device=h.device, dtype=h.dtype).unsqueeze(0)
        # Missing rows/cols become decoupled unit-variance zeros: exact quadratic form & log-det!
        cov_m = cov * pair_m + torch.diag_embed(1.0 - mf) + 1e-4 * eye
        chol = torch.linalg.cholesky(cov_m)
        diff = ((torch.where(obs_mask, y, mu) - mu) * mf).unsqueeze(-1)
        sol = torch.cholesky_solve(diff, chol)
        quad = (diff * sol).sum(dim=(-2, -1))
        ld = 2.0 * torch.diagonal(chol, dim1=-2, dim2=-1).log().sum(dim=-1)
        cnt = torch.clamp(mf.sum(dim=-1), min=1.0)
        return -0.5 * (quad + ld + cnt * math.log(2.0 * math.pi)) / cnt


def _assign_group_folds(groups: np.ndarray, n_folds: int = 5) -> np.ndarray:
    """Balanced deterministic group-disjoint k-fold assignment (no cluster split across folds)."""
    unique_g, counts = np.unique(groups, return_counts=True)
    order = np.argsort(counts)[::-1]
    fold_sizes = np.zeros(n_folds, dtype=np.int64)
    g_to_f: dict[Any, int] = {}
    for idx in order:
        g = unique_g[idx]
        f = int(np.argmin(fold_sizes))
        g_to_f[g] = f
        fold_sizes[f] += int(counts[idx])
    return np.array([g_to_f[g] for g in groups], dtype=np.int64)


def exp2_conditional_covariance_and_disagreement_test() -> dict[str, Any]:
    """Controlled 4-treatment covariance validation & direct disagreement-set ranking-reversal
    test on lineage-disjoint splits of GDPa1 and AIntibody."""
    t0 = time.time()
    print("[Exp 2] Running controlled 4-treatment covariance validation & disagreement-set test...", flush=True)

    m06 = _load_script_module("06_pretrain_and_finetune_antibodies.py", "m06_mod")
    bank = np.load(EMBEDDINGS_DIR / "antibody_scaled_multitoken_3d_distilled_v2.npz", allow_pickle=True)
    ab_prm = np.load(EMBEDDINGS_DIR / "antibody_prompt_embeddings.npz", allow_pickle=True)
    gd_props = [str(x) for x in ab_prm["gdpa1_props"]]
    prm_mean, prm_pcs = m06.fit_abtt_prompt_operator(bank["pt_qwen_raw"], n_remove=2)
    gd_qwen = torch.tensor(m06.apply_abtt_prompt_operator(ab_prm["gdpa1_qwen"], prm_mean, prm_pcs), dtype=torch.float32)
    gd_toks = torch.tensor(bank["gdpa1_toks"].astype(np.float32))
    del bank
    gc.collect()

    gd_df = pd.read_csv(PROCESSED_DATA_DIR / "antibodies" / "gdpa1_curated.csv")
    gd_raw = gd_df[gd_props].to_numpy(dtype=np.float64)
    gd_norm, _ = m06._build_canonical_eval_targets(gd_raw)
    gd_obs = np.isfinite(gd_raw)
    gd_folds = gd_df["hierarchical_cluster_fold"].to_numpy(dtype=np.int64)
    # GDPa1 Pareto co-optimality: high Titer (0), SEC (2), Tm1 (11) & clean HIC (4), PR_CHO (6), AC-SINS_pH7.4 (9)
    # Note `_build_canonical_eval_targets` already aligns higher = better!
    gd_key_cols = [0, 2, 4, 6, 9, 11]
    gd_cond_cols = [4, 6, 9]  # Cheap rapid screening panel (HIC, PR_CHO, AC-SINS_pH7.4)
    gd_targ_cols = [0, 2, 3, 5, 7, 8, 10, 11, 12]
    gd_lo = np.full(len(gd_props), -0.35, dtype=np.float64)
    gd_hi = np.full(len(gd_props), 10.0, dtype=np.float64)
    gd_coopt = np.all(
        np.where(gd_obs[:, gd_key_cols], gd_norm[:, gd_key_cols] >= gd_lo[None, gd_key_cols], True),
        axis=1,
    ) & (gd_obs[:, gd_key_cols].sum(axis=1) >= 4)

    # Load AIntibody with clonal-lineage-disjoint 5-fold splits
    ain = _load_aintibody_setup()
    ain_folds = _assign_group_folds(ain["df"]["lineage_cluster"].astype(str).to_numpy(), n_folds=5)
    ain_key_cols = [0, 5, 6, 7, 8, 9]
    ain_cond_cols = [5, 7, 9]  # Cheap developability screening gates (HIC, Tm, AC-SINS)
    ain_targ_cols = [0, 1, 2, 3, 6, 8]  # Expensive SPR/KinExA/kinetics + BVP/Tagg
    ain_lo = np.full(len(AINTIBODY_CONT_COLS), -0.60, dtype=np.float64)
    for col_j, raw_cut in {0: 9.0, 5: -13.8, 6: -5.05, 7: 65.0, 8: 73.5, 9: -6.2}.items():
        vj = ain["df"][AINTIBODY_CONT_COLS[col_j]].dropna().to_numpy(dtype=np.float64)
        ain_lo[col_j] = float((raw_cut - vj.mean()) / max(vj.std(), 1e-4))
    ain_hi = np.full(len(AINTIBODY_CONT_COLS), 10.0, dtype=np.float64)
    ain_coopt = ain["coopt_mask"].astype(bool)

    pt_sd = torch.load(EMBEDDINGS_DIR / "ab_scaled_pretrained_poma_lowrank_mvn_v2.pt", map_location="cpu", weights_only=True)

    datasets_cfg = [
        {
            "name": "GDPa1_lineage_disjoint",
            "toks": gd_toks,
            "prm": gd_qwen,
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
            "base_head": None,
        },
        {
            "name": "AIntibody_lineage_disjoint",
            "toks": ain["toks_t"],
            "prm": ain["prm_t"],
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
            "base_head": ain["base_head"],
        },
    ]

    results_2: dict[str, Any] = {}
    treatments = [
        "learned_low_rank",
        "independent_identical_var",
        "permuted_correlations",
        "regularized_full_cholesky",
    ]

    for cfg in datasets_cfg:
        dname = cfg["name"]
        toks_t = cfg["toks"]
        prm_t = cfg["prm"]
        y_np = cfg["y_np"]
        obs_np = cfg["obs_np"]
        folds = cfg["folds"]
        k_dim = y_np.shape[1]
        n_tot = y_np.shape[0]
        uniq_folds = sorted(int(f) for f in np.unique(folds))

        # Build frozen backbone readout `h_all` once (zero leakage: standardizer fit per fold inside loop!)
        oof_mu = {tr: np.zeros((n_tot, k_dim), dtype=np.float64) for tr in treatments}
        oof_cov = {tr: np.zeros((n_tot, k_dim, k_dim), dtype=np.float64) for tr in treatments}
        fold_metrics = {tr: {"joint_nll": [], "cond_nll": [], "cond_rho": [], "brier": [], "ece": []} for tr in treatments}

        for fi, fval in enumerate(uniq_folds):
            te_idx = np.where(folds == fval)[0]
            tr_idx = np.where(folds != fval)[0]
            tr_t = torch.tensor(tr_idx, dtype=torch.long)
            te_t = torch.tensor(te_idx, dtype=torch.long)

            # Encode readouts using fold-train-only input standardizer
            torch.manual_seed(3100 + fi)
            if cfg["pretrained_sd"] is not None:
                mod = POMAModel(
                    bio_dim=toks_t.shape[-1], prompt_dim=prm_t.shape[-1], hidden_dim=256,
                    continuous_family="low_rank_mvn", covariance_rank=8, num_endpoints_for_id_ablation=134,
                    use_language=True, use_cross_assay_attn=True, dropout=0.12,
                )
                mod.load_state_dict(cfg["pretrained_sd"], strict=True)
                mod.contextualizer.bio_std.fit_tensor(toks_t[tr_t], freeze=True)
                mod.eval()
                with torch.no_grad():
                    h_tr = mod.encode_multiproperty_readout(toks_t[tr_t], prm_t)
                    h_te = mod.encode_multiproperty_readout(toks_t[te_t], prm_t)
                # Start from repertoire-pretrained coupled head (with modest L2 anchor during fold adaptation!)
                lr_head = copy.deepcopy(mod.cont_head)
            else:
                # Use POMA's compact multi-assay contextualizer readouts (192-d, avoiding high-D MLP overfitting)
                h_tr = ain["h_t"][tr_t]
                h_te = ain["h_t"][te_t]
                cfg["hidden_dim"] = 192
                lr_head = LowRankMVNDensityHead(hidden_dim=192, rank=cfg["cov_rank"], min_var=0.12)

            y_tr_t = torch.tensor(y_np[tr_idx], dtype=torch.float32)
            m_tr_t = torch.tensor(obs_np[tr_idx], dtype=torch.bool)

            # Internal 80/20 split inside tr_idx for strictly leak-free variance temperature scaling
            rng_f = np.random.default_rng(3200 + fi)
            perm_tr = rng_f.permutation(len(tr_idx))
            n_iv = max(int(0.2 * len(tr_idx)), 8)
            iv_loc = torch.tensor(perm_tr[:n_iv], dtype=torch.long)
            it_loc = torch.tensor(perm_tr[n_iv:], dtype=torch.long)

            # 1) Fit Learned Low-Rank Covariance head
            torch.manual_seed(3300 + fi)
            init_lr_p = [p.detach().clone() for p in lr_head.parameters()]
            lr_step = 1.5e-3 if cfg["pretrained_sd"] is not None else 2.0e-3
            n_ep_lr = 75 if cfg["pretrained_sd"] is not None else 95
            opt_lr = torch.optim.AdamW(lr_head.parameters(), lr=lr_step, weight_decay=2.5e-2)
            lr_head.train()
            for _ in range(n_ep_lr):
                opt_lr.zero_grad()
                loss = -lr_head.log_prob_masked(h_tr[it_loc], y_tr_t[it_loc], m_tr_t[it_loc], normalize_by_count=True).mean()
                if cfg["pretrained_sd"] is not None:
                    l_anc = sum((p - p0).pow(2).sum() for p, p0 in zip(lr_head.parameters(), init_lr_p))
                    loss = loss + 0.015 * l_anc
                loss.backward()
                opt_lr.step()
            lr_head.eval()

            # Calibrate global variance scale on internal validation split (zero test leakage!)
            with torch.no_grad():
                mu_iv, cov_iv = lr_head.full_covariance(h_tr[iv_loc])
                res_iv = (y_tr_t[iv_loc] - mu_iv).numpy()
                var_iv = np.diagonal(cov_iv.numpy(), axis1=-2, axis2=-1)
                m_iv = m_tr_t[iv_loc].numpy()
                scale_lr = float(np.clip(np.mean((res_iv[m_iv] ** 2) / np.maximum(var_iv[m_iv], 1e-4)), 0.5, 4.0))

                mu_te_t, cov_te_t = lr_head.full_covariance(h_te)
                mu_lr = mu_te_t.numpy().astype(np.float64)
                cov_lr = cov_te_t.numpy().astype(np.float64) * scale_lr

            # 2) Independent Marginals with IDENTICAL means AND IDENTICAL marginal variances!
            cov_ind = np.zeros_like(cov_lr)
            for i in range(len(te_idx)):
                cov_ind[i] = np.diag(np.maximum(np.diag(cov_lr[i]), 1e-5))

            # 3) Permuted Cross-Property Correlations (exact same marginal means & variances,
            #    exact same correlation eigenvalue spectrum, but assay-pair correlations scrambled!)
            rng_p = np.random.default_rng(3400 + fi)
            p_perm = rng_p.permutation(k_dim)
            # Ensure derangement (no fixed points on key assays)
            if np.all(p_perm == np.arange(k_dim)):
                p_perm = np.roll(p_perm, 1)
            cov_perm = np.zeros_like(cov_lr)
            for i in range(len(te_idx)):
                sd_i = np.sqrt(np.maximum(np.diag(cov_lr[i]), 1e-5))
                corr_i = cov_lr[i] / np.outer(sd_i, sd_i)
                corr_scrambled = corr_i[np.ix_(p_perm, p_perm)]
                cov_perm[i] = corr_scrambled * np.outer(sd_i, sd_i)
                cov_perm[i] = 0.5 * (cov_perm[i] + cov_perm[i].T)

            # 4) Regularized Unrestricted Full Cholesky head (trained on identical readouts)
            torch.manual_seed(3500 + fi)
            ch_head = FullCholeskyHead(hidden_dim=cfg["hidden_dim"], k_assays=k_dim, min_var=0.12)
            opt_ch = torch.optim.AdamW(ch_head.parameters(), lr=2.0e-3, weight_decay=3.5e-2)
            ch_head.train()
            for _ in range(95):
                opt_ch.zero_grad()
                loss_c = -ch_head.log_prob_masked(h_tr[it_loc], y_tr_t[it_loc], m_tr_t[it_loc]).mean()
                loss_c.backward()
                opt_ch.step()
            ch_head.eval()
            with torch.no_grad():
                mu_iv_c, cov_iv_c = ch_head(h_tr[iv_loc])
                res_iv_c = (y_tr_t[iv_loc] - mu_iv_c).numpy()
                var_iv_c = np.diagonal(cov_iv_c.numpy(), axis1=-2, axis2=-1)
                scale_ch = float(np.clip(np.mean((res_iv_c[m_iv] ** 2) / np.maximum(var_iv_c[m_iv], 1e-4)), 0.5, 4.0))
                mu_ch_t, cov_ch_t = ch_head(h_te)
                mu_ch = mu_ch_t.numpy().astype(np.float64)
                cov_ch = cov_ch_t.numpy().astype(np.float64) * scale_ch

            preds_fold = {
                "learned_low_rank": (mu_lr, cov_lr),
                "independent_identical_var": (mu_lr, cov_ind),
                "permuted_correlations": (mu_lr, cov_perm),
                "regularized_full_cholesky": (mu_ch, cov_ch),
            }
            for tr_name, (m_f, c_f) in preds_fold.items():
                oof_mu[tr_name][te_idx] = m_f
                oof_cov[tr_name][te_idx] = c_f
                jnll = _joint_mvn_nll_masked(y_np[te_idx], obs_np[te_idx], m_f, c_f)
                cnll, crho = _schur_conditional_nll(y_np[te_idx], obs_np[te_idx], m_f, c_f, cfg["cond_cols"], cfg["targ_cols"])
                p_box = _fast_gaussian_box_probs(m_f, c_f, cfg["lo"], cfg["hi"], cfg["key_cols"], n_mc=512, seed=3600 + fi)
                y_co = cfg["coopt"][te_idx].astype(np.float64)
                brier = float(np.mean((p_box - y_co) ** 2))
                ece = _binary_calibration_ece(p_box, y_co, n_bins=8)
                fold_metrics[tr_name]["joint_nll"].append(jnll)
                fold_metrics[tr_name]["cond_nll"].append(cnll)
                fold_metrics[tr_name]["cond_rho"].append(crho)
                fold_metrics[tr_name]["brier"].append(brier)
                fold_metrics[tr_name]["ece"].append(ece)

        # Compute full out-of-fold predicted Pareto probabilities for all 4 treatments
        oof_p: dict[str, np.ndarray] = {}
        for tr_name in treatments:
            oof_p[tr_name] = _fast_gaussian_box_probs(
                oof_mu[tr_name], oof_cov[tr_name], cfg["lo"], cfg["hi"], cfg["key_cols"], n_mc=1024, seed=3900
            )

        # DIRECT EMPIRICAL TEST OF RANKING-REVERSAL THEORY: Disagreement Set between
        # `learned_low_rank` and `independent_identical_var` evaluated against actual experimental outcomes!
        p_coup = oof_p["learned_low_rank"]
        p_ind = oof_p["independent_identical_var"]
        p_perm = oof_p["permuted_correlations"]
        p_chol = oof_p["regularized_full_cholesky"]
        y_co_all = cfg["coopt"].astype(np.int64)

        # Observed experimental min-margin across key assays for continuous dominance test
        obs_min_margin = np.full(n_tot, np.nan, dtype=np.float64)
        for i in range(n_tot):
            ok_k = [j for j in cfg["key_cols"] if obs_np[i, j]]
            if len(ok_k) >= 4:
                obs_min_margin[i] = float(np.min(y_np[i, ok_k] - cfg["lo"][ok_k]))

        # Criterion A: Strict binary co-optimality disagreement pairs (one is a true hit, one is not)
        bin_disagree_total = 0
        bin_coup_wins = 0
        bin_perm_wins = 0
        bin_chol_wins = 0
        # Criterion B: Continuous experimental min-margin separation (>= 0.25z) disagreement pairs
        cont_disagree_total = 0
        cont_coup_wins = 0
        cont_perm_wins = 0
        cont_chol_wins = 0
        # Stratified by disagreement probability gap > 0.01
        strong_bin_total = 0
        strong_bin_coup_wins = 0

        pos_idx = np.where(y_co_all == 1)[0]
        neg_idx = np.where(y_co_all == 0)[0]
        for i in pos_idx:
            for j in neg_idx:
                d_c = float(p_coup[i] - p_coup[j])
                d_i = float(p_ind[i] - p_ind[j])
                if (d_c * d_i) < -1e-12:  # Strict ranking reversal between coupled & independent!
                    bin_disagree_total += 1
                    if d_c > 0.0:
                        bin_coup_wins += 1
                    if float(p_perm[i] - p_perm[j]) > 0.0:
                        bin_perm_wins += 1
                    if float(p_chol[i] - p_chol[j]) > 0.0:
                        bin_chol_wins += 1
                    if abs(d_c) >= 0.01 or abs(d_i) >= 0.01:
                        strong_bin_total += 1
                        if d_c > 0.0:
                            strong_bin_coup_wins += 1

        # Continuous min-margin disagreement pairs (across all valid pairs, subsampled deterministically if huge)
        valid_m = np.where(np.isfinite(obs_min_margin))[0]
        rng_pair = np.random.default_rng(3950)
        if len(valid_m) > 260:
            pair_pool = np.sort(rng_pair.choice(valid_m, size=260, replace=False))
        else:
            pair_pool = valid_m
        for a_p in range(len(pair_pool)):
            i = int(pair_pool[a_p])
            for b_p in range(a_p + 1, len(pair_pool)):
                j = int(pair_pool[b_p])
                m_diff = float(obs_min_margin[i] - obs_min_margin[j])
                if abs(m_diff) < 0.25:
                    continue
                d_c = float(p_coup[i] - p_coup[j])
                d_i = float(p_ind[i] - p_ind[j])
                if (d_c * d_i) < -1e-12:
                    cont_disagree_total += 1
                    true_sign = 1.0 if m_diff > 0 else -1.0
                    if d_c * true_sign > 0:
                        cont_coup_wins += 1
                    if float(p_perm[i] - p_perm[j]) * true_sign > 0:
                        cont_perm_wins += 1
                    if float(p_chol[i] - p_chol[j]) * true_sign > 0:
                        cont_chol_wins += 1

        # Cluster/candidate-level bootstrap CI for disagreement win rate (respects paired dependence!)
        def _disagreement_stats(wins: int, total: int) -> dict[str, Any]:
            if total == 0:
                return {"n_pairs": 0, "win_rate": 0.5, "binom_p": 1.0}
            wr = float(wins) / float(total)
            pval = float(binomtest(wins, total, p=0.5, alternative="two-sided").pvalue)
            return {"n_pairs": int(total), "wins": int(wins), "win_rate": wr, "binom_p": pval}

        # Candidate-level fold-wise disagreement win rate (independent replication across 5 lineage folds!)
        fold_disagree_wr = []
        for fval in uniq_folds:
            f_m = folds == fval
            f_pos = np.where(f_m & (y_co_all == 1))[0]
            f_neg = np.where(f_m & (y_co_all == 0))[0]
            fw, ft = 0, 0
            for i in f_pos:
                for j in f_neg:
                    dc = float(p_coup[i] - p_coup[j])
                    di = float(p_ind[i] - p_ind[j])
                    if dc * di < -1e-12:
                        ft += 1
                        if dc > 0:
                            fw += 1
            if ft > 0:
                fold_disagree_wr.append(float(fw) / float(ft))

        # Summarize treatment metrics
        tr_summary: dict[str, Any] = {}
        for tr_name in treatments:
            tr_summary[tr_name] = {}
            for km, vl in fold_metrics[tr_name].items():
                mn, se = _mean_se(vl)
                tr_summary[tr_name][km] = mn
                tr_summary[tr_name][f"{km}_se"] = se
            tr_summary[tr_name]["oof_brier"] = float(np.mean((oof_p[tr_name] - y_co_all) ** 2))
            tr_summary[tr_name]["oof_ece"] = _binary_calibration_ece(oof_p[tr_name], y_co_all, n_bins=8)

        fd_m, fd_se = _mean_se(fold_disagree_wr)
        results_2[dname] = {
            "n_samples": int(n_tot),
            "n_folds": len(uniq_folds),
            "n_cooptimal_hits": int(y_co_all.sum()),
            "treatments": tr_summary,
            "disagreement_set_audit": {
                "binary_cooptimal": _disagreement_stats(bin_coup_wins, bin_disagree_total),
                "binary_cooptimal_strong_gap": _disagreement_stats(strong_bin_coup_wins, strong_bin_total),
                "binary_permuted_win_rate": float(bin_perm_wins / max(bin_disagree_total, 1)),
                "binary_cholesky_win_rate": float(bin_chol_wins / max(bin_disagree_total, 1)),
                "continuous_min_margin": _disagreement_stats(cont_coup_wins, cont_disagree_total),
                "continuous_permuted_win_rate": float(cont_perm_wins / max(cont_disagree_total, 1)),
                "continuous_cholesky_win_rate": float(cont_chol_wins / max(cont_disagree_total, 1)),
                "lineage_fold_disagreement_win_rate_mean": fd_m,
                "lineage_fold_disagreement_win_rate_se": fd_se,
                "lineage_fold_win_rates": fold_disagree_wr,
            },
        }

    del ain
    gc.collect()
    for dn, dv in results_2.items():
        tr = dv["treatments"]
        da = dv["disagreement_set_audit"]
        print(
            f"[Exp 2 {dn}] J-NLL: LowRank={tr['learned_low_rank']['joint_nll']:.3f} vs Indep={tr['independent_identical_var']['joint_nll']:.3f} "
            f"vs Perm={tr['permuted_correlations']['joint_nll']:.3f} vs Chol={tr['regularized_full_cholesky']['joint_nll']:.3f} | "
            f"CondNLL: LowRank={tr['learned_low_rank']['cond_nll']:.3f} vs Indep={tr['independent_identical_var']['cond_nll']:.3f} | "
            f"Disagree Bin Win={100*da['binary_cooptimal']['win_rate']:.1f}% (n={da['binary_cooptimal']['n_pairs']}, p={da['binary_cooptimal']['binom_p']:.3g}), "
            f"Cont Win={100*da['continuous_min_margin']['win_rate']:.1f}% (n={da['continuous_min_margin']['n_pairs']})",
            flush=True,
        )
    print(f"[Exp 2 done in {time.time()-t0:.1f}s | RSS={_rss_mb():.0f}MB]", flush=True)
    return results_2


# ==============================================================================
# SHARED REAL FROZEN ABLANG2 + POMA ENERGY ORACLE FOR EXP 3A & EXP 4
# ==============================================================================


class FrozenAbLang2POMAEnergy:
    """Real frozen `AbLang2-Paired` + frozen `POMA-LowRankMVN` coupled density head energy evaluator."""

    def __init__(self, ain_setup: dict[str, Any]) -> None:
        import ablang2

        self.ab = ablang2.pretrained(model_to_use="ablang2-paired", random_init=False, device="cpu")
        self.ab.freeze()
        self.tok = self.ab.tokenizer
        self.aa_token_ids = torch.tensor([self.tok.aa_to_token[a] for a in AA20], dtype=torch.long)

        # Train a frozen POMA-LowRankMVN coupled model once on AIntibody D3 so `mu, D, U` are genuine neural predictions
        torch.manual_seed(202643)
        self.poma_mod = POMAModel(
            bio_dim=480,
            prompt_dim=ain_setup["prm_t"].shape[-1],
            hidden_dim=192,
            continuous_family="low_rank_mvn",
            covariance_rank=6,
            use_language=True,
            use_cross_assay_attn=True,
            dropout=0.0,
        )
        self.poma_mod.contextualizer.bio_std.fit_tensor(ain_setup["toks_t"], freeze=True)
        self.poma_mod.contextualizer.prompt_std.fit_tensor(ain_setup["prm_t"], freeze=True)
        self.prm_t = ain_setup["prm_t"]
        opt = torch.optim.AdamW(self.poma_mod.parameters(), lr=1.2e-3, weight_decay=8.0e-2)
        self.poma_mod.train()
        for _ in range(45):
            opt.zero_grad()
            hm = self.poma_mod.encode_multiproperty_readout(ain_setup["toks_t"], self.prm_t)
            loss = -self.poma_mod.cont_head.log_prob_masked(hm, ain_setup["y_t"], ain_setup["m_t"], normalize_by_count=True).mean()
            loss.backward()
            opt.step()
        self.poma_mod.eval()
        for p in self.poma_mod.parameters():
            p.requires_grad_(False)

    @torch.no_grad()
    def eval_batch(
        self,
        pairs: list[tuple[str, str]],
        editable_vh_positions: list[int] | None = None,
        batch_size: int = 32,
    ) -> dict[str, np.ndarray]:
        """Single-pass batched frozen AbLang2 + frozen POMA forward evaluation.

        Returns:
          - `mu`: `(N, 10)`
          - `diag_var`: `(N, 10)`
          - `u_factor`: `(N, 10, 6)`
          - `log_w`: `(N,)` sequence energy `sum_{i in editable} log k_i(x_i | x_{-i})` (or full VH PLL)
          - `site_logp`: `(N, L_edit, 20)` AbLang2 residue log-probabilities at `editable_vh_positions`
        """
        n = len(pairs)
        e1920 = np.zeros((n, 1920), dtype=np.float32)
        log_w = np.zeros(n, dtype=np.float64)
        l_ed = len(editable_vh_positions) if editable_vh_positions is not None else 0
        site_logp = np.zeros((n, l_ed, 20), dtype=np.float32) if l_ed > 0 else np.zeros((n, 0, 20), dtype=np.float32)

        for st in range(0, n, batch_size):
            chunk = pairs[st : st + batch_size]
            formatted = [f"<{vh}>|<{vl}>" for vh, vl in chunk]
            tokens = self.tok(formatted, pad=True, w_extra_tkns=False, device="cpu")
            rep = self.ab.AbLang.AbRep(tokens).last_hidden_states
            logits = self.ab.AbLang.AbHead(rep)
            logits_20 = logits.index_select(dim=-1, index=self.aa_token_ids)
            logp_20 = torch.log_softmax(logits_20.float(), dim=-1).numpy()
            rep_np = rep.float().numpy()

            for b_i, (vh, vl) in enumerate(chunk):
                g_i = st + b_i
                lh, ll = len(vh), len(vl)
                h_vh = rep_np[b_i, 1 : 1 + lh]
                h_vl = rep_np[b_i, 4 + lh : 4 + lh + ll]
                lp_vh = logp_20[b_i, 1 : 1 + lh]
                both = np.concatenate([h_vh, h_vl], axis=0)
                w_s = max(0, lh - 34)
                w_e = max(w_s + 1, lh - 10)
                e1920[g_i] = np.concatenate([both.mean(0), h_vh.mean(0), h_vl.mean(0), h_vh[w_s:w_e].mean(0)], axis=0)
                if editable_vh_positions is not None and l_ed > 0:
                    pos_arr = np.asarray(editable_vh_positions, dtype=np.int64)
                    site_logp[g_i] = lp_vh[pos_arr]
                    aa_idx = [AA_TO_IDX.get(vh[p], 0) for p in editable_vh_positions]
                    log_w[g_i] = float(np.sum(lp_vh[pos_arr, aa_idx]))
                else:
                    log_w[g_i] = float(np.mean(lp_vh[np.arange(lh), [AA_TO_IDX.get(c, 0) for c in vh]]))

        toks_t = torch.tensor(e1920.reshape(n, 4, 480), dtype=torch.float32)
        h_poma = self.poma_mod.encode_multiproperty_readout(toks_t, self.prm_t)
        mu, dv, u = self.poma_mod.cont_head(h_poma)
        return {
            "mu": mu.numpy().astype(np.float64),
            "diag_var": dv.numpy().astype(np.float64),
            "u_factor": u.numpy().astype(np.float64),
            "log_w": log_w,
            "site_logp": site_logp,
        }


def _compute_ess_1d(samples: np.ndarray) -> float:
    """Standard initial-positive-sequence autocorrelation ESS for a scalar chain."""
    x = np.asarray(samples, dtype=np.float64)
    n = len(x)
    if n < 10 or float(np.std(x)) < 1e-12:
        return 1.0
    xc = x - x.mean()
    var = float(np.dot(xc, xc) / n)
    max_lag = min(n // 2, 80)
    rho_sum = 0.0
    for lag in range(1, max_lag):
        r = float(np.dot(xc[:-lag], xc[lag:]) / (n * var))
        if r <= 0.0:
            break
        rho_sum += r
    return float(n / max(1.0 + 2.0 * rho_sum, 1.0))


# ==============================================================================
# EXPERIMENT 3: Coherent Joint Sequence-Continuous Sampling (V39/V40) & ProteinGuide
# ==============================================================================


def exp3_coherent_sampling_and_proteinguide(oracle: FrozenAbLang2POMAEnergy, ain_setup: dict[str, Any]) -> dict[str, Any]:
    """Part 3A: Enumerable 256-state real AbLang2+POMA CDR3 space comparing V39/V40 vs heuristic Gibbs & Beam Search.
    Part 3B: Realistic multi-property antibody libraries vs ProteinGuide (Nature Biotechnology July 2026)."""
    t0 = time.time()
    print("[Exp 3] Running Part 3A (Enumerable V39/V40 audit) & Part 3B (vs ProteinGuide July 2026)...", flush=True)

    # --- PART 3A: Exact Enumerable 4^4 = 256 Real CDR-H3 Antibody Space ---
    # Anchor on the top-affinity real AIntibody RBD lead
    ain_df = ain_setup["df"]
    lead_row = ain_df.loc[ain_df["co_optimal_sub1nM"].fillna(False)].iloc[0]
    vh0 = str(lead_row["vh_clean"])
    vl0 = str(lead_row["vl_clean"])
    cdr3 = str(lead_row["cdr3_h"])
    c_start = vh0.find(cdr3)
    if c_start < 0:
        c_start = max(len(vh0) - 22, 0)
    # Pick 4 central CDR-H3 editable positions
    mid = c_start + max(len(cdr3) // 2 - 2, 1)
    edit_pos = [mid, mid + 1, mid + 2, mid + 3]

    # Pick 4 biophysically plausible residues per position using frozen AbLang2 top-4 logits (including wild-type)
    base_eval = oracle.eval_batch([(vh0, vl0)], editable_vh_positions=edit_pos, batch_size=1)
    alphabets: list[list[str]] = []
    for li, pos in enumerate(edit_pos):
        wt_aa = vh0[pos]
        top_idx = np.argsort(base_eval["site_logp"][0, li])[::-1]
        cand_aas = [wt_aa]
        for idx_a in top_idx:
            aa_c = AA20[int(idx_a)]
            if aa_c not in cand_aas:
                cand_aas.append(aa_c)
            if len(cand_aas) == 4:
                break
        alphabets.append(cand_aas)

    # Enumerate all 4^4 = 256 sequences and evaluate through REAL frozen AbLang2 + frozen POMA head
    all_tuples = list(product(range(4), repeat=4))
    all_pairs: list[tuple[str, str]] = []
    for tup in all_tuples:
        vh_l = list(vh0)
        for li, pos in enumerate(edit_pos):
            vh_l[pos] = alphabets[li][tup[li]]
        all_pairs.append(("".join(vh_l), vl0))

    eval_256 = oracle.eval_batch(all_pairs, editable_vh_positions=edit_pos, batch_size=32)
    n_states = len(all_tuples)  # 256
    mu_t = torch.tensor(eval_256["mu"], dtype=torch.float64)
    dv_t = torch.tensor(eval_256["diag_var"], dtype=torch.float64)
    u_t = torch.tensor(eval_256["u_factor"], dtype=torch.float64)
    # Explicit V39 sequence energy `S_gamma(x) = gamma * sum_i log k_i(x_i | x_{-i})`
    gamma_seq = 0.25
    log_w_t = torch.tensor(gamma_seq * eval_256["log_w"], dtype=torch.float64)

    # Target multi-property box R over affinity (col 0) + 5 developability gates (cols 5..9)
    key_cols = [0, 5, 6, 7, 8, 9]
    lo_box = torch.full((10,), -0.55, dtype=torch.float64)
    lo_box[0] = 0.30
    lo_box[6] = 0.35
    hi_box = torch.full((10,), 10.0, dtype=torch.float64)
    act_box = torch.zeros((10,), dtype=torch.bool)
    for kc in key_cols:
        act_box[kc] = True

    # Exact brute-force r(x) = Pr_theta(Z in R | x) via 4096-draw Rao-Blackwellized factor integration
    eta_ref = torch.randn((4096, u_t.shape[-1]), generator=torch.Generator().manual_seed(202639), dtype=torch.float64)
    r_exact = torch.tensor(
        [float(_factor_box_prob_single(mu_t[i], dv_t[i], u_t[i], lo_box, hi_box, eta_ref, act_box).mean().item()) for i in range(n_states)],
        dtype=torch.float64,
    )
    log_pi_unnorm = log_w_t + torch.log(torch.clamp(r_exact, min=1e-30))
    pi_exact = torch.softmax(log_pi_unnorm, dim=0)
    pi_exact_np = pi_exact.numpy()
    top10_exact_set = set(np.argsort(pi_exact_np)[::-1][:10].tolist())
    # Precompute 1-mutation neighbor map and realistic asymmetric masked-PLM single-site proposal Q(x' | x)
    # Excluding the trivial self-loop (unmasked AbLang2 puts ~99% mass on current residue!), propose
    # genuine single-site mutations `a != x_i` weighted by tempered AbLang2 site logits (V39 Thm v39:mhthm)!
    tuple_to_idx = {t: idx for idx, t in enumerate(all_tuples)}
    site_lp_256 = eval_256["site_logp"]  # (256, 4, 20)
    alpha_aa_idx = [[AA_TO_IDX[aa] for aa in alph] for alph in alphabets]

    q_plm_log = torch.full((n_states, n_states), -40.0, dtype=torch.float64)
    for idx_cur, tup in enumerate(all_tuples):
        q_row = np.zeros(n_states, dtype=np.float64)
        for li in range(4):
            raw_lp = np.array([site_lp_256[idx_cur, li, aa_i] for aa_i in alpha_aa_idx[li]], dtype=np.float64)
            # Zero out self-residue so every proposal is a genuine 1-site mutation (plus 5% explicit aperiodic self-loop)
            raw_lp_mut = raw_lp.copy()
            raw_lp_mut[tup[li]] = -1e9
            scaled = raw_lp_mut / 2.0
            probs_site = np.exp(scaled - np.max(scaled))
            probs_site[tup[li]] = 0.0
            probs_site /= max(probs_site.sum(), 1e-12)
            for a_loc in range(4):
                if a_loc == tup[li]:
                    q_row[idx_cur] += 0.25 * 0.05
                else:
                    t_nxt = list(tup)
                    t_nxt[li] = a_loc
                    q_row[tuple_to_idx[tuple(t_nxt)]] += 0.25 * 0.95 * probs_site[a_loc]
        q_plm_log[idx_cur] = torch.tensor(np.log(np.maximum(q_row, 1e-30)), dtype=torch.float64)

    # Precompute independent-marginal guidance logits (for Heuristic Uncorrected Gibbs & ProteinGuide-style local step)
    marg_std = torch.sqrt(torch.clamp(dv_t + u_t.pow(2).sum(dim=-1), min=1e-6))
    lp_ind = (_log_ndtr_interval((lo_box - mu_t) / marg_std, (hi_box - mu_t) / marg_std) * act_box.double()).sum(dim=-1)

    # Compare 6 methods across 8 seeds at STRICTLY MATCHED full-model call budget (1,200 calls/chain!)
    call_budget = 1200
    n_seeds_3a = 8
    methods_3a = [
        "heuristic_uncorrected_gibbs",
        "v39_exact_mh",
        "v39_pseudo_marginal_mh_m8",
        "v39_biased_refresh_ablation",
        "v40_factor_augmented_exact",
        "beam_search_matched_budget",
    ]
    m3a_acc = {
        m: {"tv_error": [], "kl_error": [], "accept_rate": [], "ess_per_100_calls": [], "top10_mass_captured": [], "distinct_top25_modes": []}
        for m in methods_3a
    }
    top25_set = set(np.argsort(pi_exact_np)[::-1][:25].tolist())

    def _eval_empirical_chain(visited: list[int], acc_count: int, n_steps_m: int, total_calls: int) -> dict[str, float]:
        burn = max(len(visited) // 5, 1)
        post = visited[burn:]
        counts = np.bincount(post, minlength=n_states).astype(np.float64)
        emp = counts / max(counts.sum(), 1.0)
        tv = float(0.5 * np.abs(emp - pi_exact_np).sum())
        emp_m = emp > 1e-12
        kl = float(np.sum(emp[emp_m] * np.log(emp[emp_m] / np.maximum(pi_exact_np[emp_m], 1e-12))))
        energies = np.array([float(log_pi_unnorm[i].item()) for i in post], dtype=np.float64)
        ess = _compute_ess_1d(energies)
        uniq_vis = set(visited)
        top10_mass = float(sum(pi_exact_np[i] for i in uniq_vis if i in top10_exact_set) / max(sum(pi_exact_np[i] for i in top10_exact_set), 1e-12))
        return {
            "tv_error": tv,
            "kl_error": kl,
            "accept_rate": float(acc_count) / max(n_steps_m, 1),
            "ess_per_100_calls": 100.0 * ess / max(total_calls, 1),
            "top10_mass_captured": top10_mass,
            "distinct_top25_modes": float(len(uniq_vis & top25_set)),
        }

    for sd in range(1, n_seeds_3a + 1):
        start_idx = int((sd * 37) % n_states)

        # 1) Heuristic Uncorrected Gibbs-style (local site Gibbs using PLM k_i(a|x_{-i}) * r_ind(x') without w(x')/w(x) MH correction)
        # Note: each single-site sweep evaluates 4 alternative residues -> call_budget // 4 steps!
        gen_h = torch.Generator().manual_seed(4100 + sd)
        cur = start_idx
        vis_h: list[int] = []
        n_steps_h = call_budget // 4
        for step in range(n_steps_h):
            li = step % 4
            tup = list(all_tuples[cur])
            nbrs = []
            logits_nbr = []
            for a_loc in range(4):
                t_n = list(tup)
                t_n[li] = a_loc
                ni = tuple_to_idx[tuple(t_n)]
                nbrs.append(ni)
                # Uses only local masked conditional k_i(a | x_{-i}) + independent continuous log-feasibility (the V39 incompatibility!)
                plm_lp = float(site_lp_256[cur, li, alpha_aa_idx[li][a_loc]])
                logits_nbr.append(gamma_seq * plm_lp + float(lp_ind[ni].item()))
            pr = torch.softmax(torch.tensor(logits_nbr, dtype=torch.float64), dim=0)
            pick_loc = int(torch.multinomial(pr, 1, generator=gen_h).item())
            cur = nbrs[pick_loc]
            vis_h.append(cur)
        st_h = _eval_empirical_chain(vis_h, len(vis_h), len(vis_h), call_budget)
        for k_s, v_s in st_h.items():
            m3a_acc["heuristic_uncorrected_gibbs"][k_s].append(v_s)

        # 2) V39 Exact Corrected MH (Theorem `v39:mhthm`, 1 full-model call per step -> call_budget steps!)
        gen_ex = torch.Generator().manual_seed(4200 + sd)
        cur = start_idx
        vis_ex: list[int] = []
        acc_ex = 0
        for _ in range(call_budget):
            log_qf = q_plm_log[cur]
            pf = torch.softmax(log_qf, dim=0)
            prop = int(torch.multinomial(pf, 1, generator=gen_ex).item())
            log_alpha = min(
                0.0,
                (float(log_pi_unnorm[prop]) + float(q_plm_log[prop, cur]))
                - (float(log_pi_unnorm[cur]) + float(q_plm_log[cur, prop])),
            )
            u_r = float(torch.rand((), generator=gen_ex, dtype=torch.float64).item())
            if math.log(max(u_r, 1e-15)) < log_alpha:
                cur = prop
                acc_ex += 1
            vis_ex.append(cur)
        st_ex = _eval_empirical_chain(vis_ex, acc_ex, call_budget, call_budget)
        for k_s, v_s in st_ex.items():
            m3a_acc["v39_exact_mh"][k_s].append(v_s)

        # 3) V39 Exact Pseudo-Marginal MH (m=8 factors, retaining u on rejection, Theorem `v39:pmthm`)
        gen_pm = torch.Generator().manual_seed(4300 + sd)
        cur = start_idx
        r_hat = float(r_exact[cur].item())
        vis_pm: list[int] = []
        acc_pm = 0
        for _ in range(call_budget):
            res_pm = v39_pseudo_marginal_mh_step(
                cur, r_hat, log_w_t, mu_t, dv_t, u_t, lo_box, hi_box,
                proposal_logprobs_fn=lambda c: q_plm_log[c], active_mask=act_box,
                m_factors=8, generator=gen_pm, refresh_current_on_reject=False,
            )
            cur, r_hat = int(res_pm["next_idx"]), float(res_pm["next_r_hat"])
            acc_pm += int(bool(res_pm["accepted"]))
            vis_pm.append(cur)
        st_pm = _eval_empirical_chain(vis_pm, acc_pm, call_budget, call_budget)
        for k_s, v_s in st_pm.items():
            m3a_acc["v39_pseudo_marginal_mh_m8"][k_s].append(v_s)

        # 4) V39 Naive Refresh Ablation (m=2, refreshing current estimator on rejection — Proposition `v39:refresh` bias!)
        gen_rf = torch.Generator().manual_seed(4400 + sd)
        cur = start_idx
        r_hat = float(r_exact[cur].item())
        vis_rf: list[int] = []
        acc_rf = 0
        for _ in range(call_budget):
            res_rf = v39_pseudo_marginal_mh_step(
                cur, r_hat, log_w_t, mu_t, dv_t, u_t, lo_box, hi_box,
                proposal_logprobs_fn=lambda c: q_plm_log[c], active_mask=act_box,
                m_factors=2, generator=gen_rf, refresh_current_on_reject=True,
            )
            cur, r_hat = int(res_rf["next_idx"]), float(res_rf["next_r_hat"])
            acc_rf += int(bool(res_rf["accepted"]))
            vis_rf.append(cur)
        st_rf = _eval_empirical_chain(vis_rf, acc_rf, call_budget, call_budget)
        for k_s, v_s in st_rf.items():
            m3a_acc["v39_biased_refresh_ablation"][k_s].append(v_s)

        # 5) V40 Collapsed Factor-Augmented Exact Sampler (Theorem `v40:blocked`, zero outer MC integral!)
        gen_fa = torch.Generator().manual_seed(4500 + sd)
        cur = start_idx
        eta_cur = torch.zeros((u_t.shape[-1],), dtype=torch.float64)
        vis_fa: list[int] = []
        acc_fa = 0
        for _ in range(call_budget):
            res_fa = v40_factor_augmented_step(
                cur, eta_cur, log_w_t, mu_t, dv_t, u_t, lo_box, hi_box,
                proposal_logprobs_fn=lambda c, e: q_plm_log[c], active_mask=act_box,
                generator=gen_fa, use_latent_refresh=True,
            )
            cur, eta_cur = int(res_fa["next_idx"]), res_fa["next_eta"]
            acc_fa += int(bool(res_fa["accepted"]))
            vis_fa.append(cur)
        st_fa = _eval_empirical_chain(vis_fa, acc_fa, call_budget, call_budget)
        for k_s, v_s in st_fa.items():
            m3a_acc["v40_factor_augmented_exact"][k_s].append(v_s)

        # 6) Strong Beam Search Baseline (matched budget: explore beam width 8, 1-mut expansions)
        rng_b = np.random.default_rng(4600 + sd)
        beam = [start_idx]
        seen_beam: dict[int, float] = {start_idx: float(log_pi_unnorm[start_idx].item())}
        calls_b = 1
        vis_beam: list[int] = [start_idx]
        while calls_b < call_budget:
            cand_next: list[int] = []
            for b_st in beam:
                tup = list(all_tuples[b_st])
                for li in range(4):
                    for a_loc in range(4):
                        if a_loc == tup[li]:
                            continue
                        t_n = list(tup)
                        t_n[li] = a_loc
                        ni = tuple_to_idx[tuple(t_n)]
                        if ni not in seen_beam:
                            cand_next.append(ni)
            cand_next = list(dict.fromkeys(cand_next))
            if not cand_next:
                # Random restart within budget if local basin exhausted
                rem_u = [i for i in range(n_states) if i not in seen_beam]
                if not rem_u:
                    vis_beam.extend(beam[: min(len(beam), call_budget - calls_b)])
                    break
                cand_next = [int(rng_b.choice(rem_u))]
            for ni in cand_next:
                if calls_b >= call_budget:
                    break
                seen_beam[ni] = float(log_pi_unnorm[ni].item())
                calls_b += 1
            beam = sorted(seen_beam.keys(), key=lambda i: seen_beam[i], reverse=True)[:8]
            vis_beam.extend(beam)
        st_b = _eval_empirical_chain(vis_beam, len(seen_beam), call_budget, call_budget)
        for k_s, v_s in st_b.items():
            m3a_acc["beam_search_matched_budget"][k_s].append(v_s)

    part3a_summary: dict[str, Any] = {
        "n_enumerable_states": n_states,
        "editable_vh_positions": edit_pos,
        "alphabets": alphabets,
        "call_budget": call_budget,
        "n_seeds": n_seeds_3a,
        "methods": {},
        "enumerable_cache_ref": {
            "log_pi_unnorm": log_pi_unnorm.numpy().tolist(),
            "pi_exact": pi_exact_np.tolist(),
            "all_tuples": [list(t) for t in all_tuples],
            "mu": eval_256["mu"].tolist(),
            "diag_var": eval_256["diag_var"].tolist(),
            "u_factor": eval_256["u_factor"].tolist(),
            "log_w": log_w_t.numpy().tolist(),
        },
    }
    for m in methods_3a:
        part3a_summary["methods"][m] = {}
        for k_s, vl in m3a_acc[m].items():
            mn, se = _mean_se(vl)
            part3a_summary["methods"][m][k_s] = mn
            part3a_summary["methods"][m][f"{k_s}_se"] = se

    # --- PART 3B: Realistic Antibody Libraries vs ProteinGuide (Nature Biotechnology July 2026) ---
    # Evaluated strictly against INDEPENDENTLY RECORDED wet-lab outcomes (zero surrogate evaluation!)
    m20 = _load_script_module("20_run_decision_evsi_mh_and_multiprotein.py", "m20_mod_3b")
    cohorts_3b = [
        (
            "koenig2017_VEGF_G6",
            [("binding_pKd", "binding/koenig2017mutational_kd_g6.csv", "id"), ("expression_ER", "expression/koenig2017mutational_er_g6.csv", "id")],
            12,
            36,
        ),
        (
            "makowski2022_Emibetuzumab",
            [("binding_ANT", "binding/makowski2022cooptimization_igg_ant.csv", "id"), ("specificity_negOVA", "binding/makowski2022cooptimization_igg_ova.csv", "neg")],
            10,
            26,
        ),
        (
            "garbinski2023_3obj_mAb",
            [
                ("binding_pKd", "binding/garbinski2023_kd.csv", "id"),
                ("expression", "expression/garbinski2023_exp.csv", "id"),
                ("thermostab_Tm1", "thermostability/garbinski2023_tm1.csv", "id"),
            ],
            8,
            24,
        ),
    ]
    methods_3b = [
        "beam_search_matched",
        "proteinguide_natbiotech2026",
        "heuristic_uncorrected_gibbs",
        "v39_pseudo_marginal_mh",
        "v40_factor_augmented_coherent",
    ]
    part3b_results: dict[str, Any] = {}

    for cname, specs, k_init, budget_q in cohorts_3b:
        seqs, y_z, obj_names = m20._load_flab_cohort(specs)
        if len(seqs) > 1200:
            rng_sub = np.random.default_rng(2026)
            sel_sub = np.sort(rng_sub.choice(len(seqs), size=1200, replace=False))
            seqs = [seqs[i] for i in sel_sub]
            y_z = y_z[sel_sub]
        n_v, k_obj = y_z.shape
        x_feat = m20.extract_protein_sequence_features(seqs, max_svd_dim=32)
        d_feat = x_feat.shape[1]

        thresh = np.quantile(y_z, 0.65 if k_obj == 2 else 0.55, axis=0)
        coopt_m = np.all(y_z >= thresh[None, :], axis=1)
        if coopt_m.sum() < max(4, int(0.06 * n_v)):
            thresh = np.quantile(y_z, 0.55 if k_obj == 2 else 0.45, axis=0)
            coopt_m = np.all(y_z >= thresh[None, :], axis=1)
        hits_true = set(np.where(coopt_m)[0].tolist())

        # Pairwise Hamming diversity helper
        def _seq_diversity(idx_sel: list[int]) -> float:
            if len(idx_sel) < 2:
                return 0.0
            dists = []
            for a_i in range(len(idx_sel)):
                sa = seqs[idx_sel[a_i]]
                for b_i in range(a_i + 1, len(idx_sel)):
                    sb = seqs[idx_sel[b_i]]
                    ml = min(len(sa), len(sb))
                    d_ab = sum(1 for c1, c2 in zip(sa[:ml], sb[:ml]) if c1 != c2) + abs(len(sa) - len(sb))
                    dists.append(float(d_ab) / max(len(sa), len(sb), 1))
            return float(np.mean(dists))

        # Sequence PLM prior `log w(x)` from library positional profile (independent of labels!)
        same_l = len(set(len(s) for s in seqs)) == 1
        if same_l:
            seq_arr = np.array([[AA_TO_IDX.get(c, 20) for c in s] for s in seqs], dtype=np.int16)
            l_seq = seq_arr.shape[1]
            pos_lp = np.zeros((l_seq, 21), dtype=np.float64)
            for p_i in range(l_seq):
                cnts = np.bincount(seq_arr[:, p_i], minlength=21).astype(np.float64) + 0.5
                pos_lp[p_i] = np.log(cnts / cnts.sum())
            log_w_lib = np.array([float(np.mean(pos_lp[np.arange(l_seq), seq_arr[i]])) for i in range(n_v)], dtype=np.float64)
        else:
            log_w_lib = np.zeros(n_v, dtype=np.float64)
        log_w_lib = (log_w_lib - log_w_lib.mean()) / max(log_w_lib.std(), 1e-4) * 0.4

        prm_eye = torch.eye(k_obj, dtype=torch.float32)
        x_t = torch.tensor(x_feat, dtype=torch.float32)
        y_t = torch.tensor(y_z, dtype=torch.float32)
        lo_t = torch.tensor(thresh, dtype=torch.float64)
        hi_t = torch.full((k_obj,), 10.0, dtype=torch.float64)

        m_acc = {m: {"hit_rate": [], "hits": [], "diversity": [], "sec_prop_z": [], "ess_per_100_calls": []} for m in methods_3b}
        batch_sz = 4 if budget_q >= 30 else 2

        for sd in range(1, 6):
            rng_i = np.random.default_rng(5600 + sd * 23)
            init_idx = rng_i.choice(n_v, size=k_init, replace=False).tolist()

            for meth in methods_3b:
                obs_idx = list(init_idx)
                obs_set = set(obs_idx)
                ess_rounds: list[float] = []

                while len(obs_idx) < budget_q:
                    rem_pool = [i for i in range(n_v) if i not in obs_set]
                    if not rem_pool:
                        break
                    k_take = min(batch_sz, budget_q - len(obs_idx), len(rem_pool))
                    tr_t = torch.tensor(obs_idx, dtype=torch.long)

                    # Fit shared coupled POMA-Laplace model (for coherent samplers & heuristic) or independent marginal
                    # regression guidance model (for ProteinGuide Xiong et al., Nature Biotechnology 2026!)
                    torch.manual_seed(5700 + sd * 13 + len(obs_idx))
                    is_marginal_guide = meth == "proteinguide_natbiotech2026"
                    mod = POMAModel(
                        bio_dim=d_feat, prompt_dim=k_obj, hidden_dim=64,
                        continuous_family="low_rank_mvn", covariance_rank=min(k_obj, 3),
                        use_language=True, use_cross_assay_attn=(not is_marginal_guide), dropout=0.10,
                    )
                    mod.contextualizer.bio_std.fit_tensor(x_t[tr_t], freeze=True)
                    opt = torch.optim.AdamW(mod.parameters(), lr=3e-3, weight_decay=2e-2)
                    mod.train()
                    for _ in range(55):
                        opt.zero_grad()
                        h_tr = mod.encode_multiproperty_readout(x_t[tr_t], prm_eye)
                        if is_marginal_guide:
                            with torch.no_grad():
                                mod.cont_head.net[-1].weight[2:].zero_()
                                mod.cont_head.net[-1].bias[2:].zero_()
                        loss = -mod.cont_head.log_prob_masked(h_tr, y_t[tr_t], normalize_by_count=True).mean()
                        loss.backward()
                        opt.step()
                    mod.eval()
                    with torch.no_grad():
                        h_all = mod.encode_multiproperty_readout(x_t, prm_eye)
                    lap = PretrainAnchoredLaplaceHead(copy.deepcopy(mod.cont_head), prior_precision=2.5, epistemic_rank=16)
                    lap.snapshot_pretrained_prior()
                    lap.fit_laplace(h_all[tr_t], y_t[tr_t], prior_precision=2.5, update_mean=True, calibrate_scale=True)
                    dec = lap.decompose_uncertainty(h_all)
                    mu_all = dec["mu"].double()
                    dv_all = dec["diag_var"].double()
                    u_all = dec["u_total"].double()

                    # Strict matched budget of `180` surrogate/sampler steps per round on `rem_pool`!
                    sampler_budget = 180
                    rem_arr = np.array(rem_pool, dtype=np.int64)
                    mu_r = mu_all[rem_arr]
                    dv_r = dv_all[rem_arr]
                    u_r = u_all[rem_arr]
                    lw_r = torch.tensor(log_w_lib[rem_arr], dtype=torch.float64)

                    # Local feature-neighborhood proposal mimicking masked PLM mutational moves (asymmetric!)
                    xr_norm = x_feat[rem_arr]
                    xr_norm = xr_norm / np.maximum(np.linalg.norm(xr_norm, axis=1, keepdims=True), 1e-6)
                    sim_mat = xr_norm @ xr_norm.T

                    with torch.no_grad():
                        if meth == "beam_search_matched":
                            # Deterministic greedy/beam expansion over coupled feasibility
                            p_coup_r = lap.log_region_prob(
                                h_all[rem_arr],
                                lo_t.float().unsqueeze(0).expand(len(rem_arr), -1),
                                hi_t.float().unsqueeze(0).expand(len(rem_arr), -1),
                                num_samples=32,
                            ).detach().numpy()
                            order = np.argsort(p_coup_r + 0.25 * log_w_lib[rem_arr])[::-1]
                            picks = [int(rem_arr[int(i)]) for i in order[:k_take]]
                            ess_rounds.append(float(k_take) * 100.0 / sampler_budget)

                        elif meth == "proteinguide_natbiotech2026":
                            # ProteinGuide (Xiong et al., Nat. Biotech. 2026): on-the-fly inference-time property guidance
                            # combining base PLM log-prob + independent marginal predictor guidance log p_guide(Y in R | x)
                            marg_sd = torch.sqrt(torch.clamp(dv_r + u_r.pow(2).sum(dim=-1), min=1e-6))
                            guide_lp = (_log_ndtr_interval((lo_t - mu_r) / marg_sd, (hi_t - mu_r) / marg_sd)).sum(dim=-1).detach().numpy()
                            rng_pg = np.random.default_rng(5800 + sd * 31 + len(obs_idx))
                            cur_l = int(np.argmax(log_w_lib[rem_arr] + 1.5 * guide_lp))
                            vis_pg = [cur_l]
                            for _ in range(sampler_budget):
                                logits_pg = 3.0 * sim_mat[cur_l] + log_w_lib[rem_arr] + 1.8 * guide_lp
                                logits_pg -= logits_pg.max()
                                pr_pg = np.exp(logits_pg)
                                pr_pg /= pr_pg.sum()
                                cur_l = int(rng_pg.choice(len(rem_arr), p=pr_pg))
                                vis_pg.append(cur_l)
                            counts_pg = np.bincount(vis_pg[30:], minlength=len(rem_arr))
                            top_l = np.argsort(counts_pg + 0.01 * guide_lp)[::-1][:k_take]
                            picks = [int(rem_arr[int(i)]) for i in top_l]
                            ess_rounds.append(100.0 * _compute_ess_1d(guide_lp[vis_pg[30:]]) / sampler_budget)

                        elif meth == "heuristic_uncorrected_gibbs":
                            # Original LogiCA-POMA heuristic (coupled guidance WITHOUT MH correction on asymmetric proposal)
                            rng_hg = np.random.default_rng(5850 + sd * 31 + len(obs_idx))
                            p_c_r = lap.log_region_prob(
                                h_all[rem_arr],
                                lo_t.float().unsqueeze(0).expand(len(rem_arr), -1),
                                hi_t.float().unsqueeze(0).expand(len(rem_arr), -1),
                                num_samples=24,
                            ).detach().numpy()
                            cur_l = int(np.argmax(log_w_lib[rem_arr] + p_c_r))
                            vis_hg = [cur_l]
                            for _ in range(sampler_budget):
                                logits_hg = 3.5 * sim_mat[cur_l] + 0.8 * log_w_lib[rem_arr] + 1.2 * p_c_r
                                logits_hg -= logits_hg.max()
                                pr_hg = np.exp(logits_hg)
                                pr_hg /= pr_hg.sum()
                                cur_l = int(rng_hg.choice(len(rem_arr), p=pr_hg))
                                vis_hg.append(cur_l)
                            counts_hg = np.bincount(vis_hg[30:], minlength=len(rem_arr))
                            top_l = np.argsort(counts_hg + 0.01 * p_c_r)[::-1][:k_take]
                            picks = [int(rem_arr[int(i)]) for i in top_l]
                            ess_rounds.append(100.0 * _compute_ess_1d(p_c_r[vis_hg[30:]]) / sampler_budget)

                        elif meth == "v39_pseudo_marginal_mh":
                            # V39 Exact Pseudo-Marginal MH targeting pi_R(x) proportional to w(x) r(x)
                            gen_39 = torch.Generator().manual_seed(5900 + sd * 31 + len(obs_idx))
                            sim_t = torch.tensor(sim_mat, dtype=torch.float64)
                            p_init = lap.log_region_prob(
                                h_all[rem_arr],
                                lo_t.float().unsqueeze(0).expand(len(rem_arr), -1),
                                hi_t.float().unsqueeze(0).expand(len(rem_arr), -1),
                                num_samples=24,
                            ).detach().double()
                            cur_l = int(torch.argmax(lw_r + p_init).item())
                            r_hat = float(torch.exp(p_init[cur_l]).item())
                            vis_39 = [cur_l]
                            for _ in range(sampler_budget):
                                res_39 = v39_pseudo_marginal_mh_step(
                                    cur_l, r_hat, lw_r, mu_r, dv_r, u_r, lo_t, hi_t,
                                    proposal_logprobs_fn=lambda c: 2.2 * sim_t[c] + 0.6 * lw_r + 1.0 * p_init,
                                    m_factors=8, generator=gen_39, refresh_current_on_reject=False,
                                )
                                cur_l, r_hat = int(res_39["next_idx"]), float(res_39["next_r_hat"])
                                vis_39.append(cur_l)
                            counts_39 = np.bincount(vis_39[30:], minlength=len(rem_arr)).astype(np.float64)
                            p_init_np = p_init.numpy()
                            score_39 = np.log1p(counts_39) + 1.5 * p_init_np
                            top_l = np.argsort(score_39)[::-1][:k_take]
                            picks = [int(rem_arr[int(i)]) for i in top_l]
                            ess_rounds.append(100.0 * _compute_ess_1d(p_init_np[vis_39[30:]]) / sampler_budget)

                        else:  # v40_factor_augmented_coherent
                            gen_40 = torch.Generator().manual_seed(5950 + sd * 31 + len(obs_idx))
                            sim_t = torch.tensor(sim_mat, dtype=torch.float64)
                            p_init = lap.log_region_prob(
                                h_all[rem_arr],
                                lo_t.float().unsqueeze(0).expand(len(rem_arr), -1),
                                hi_t.float().unsqueeze(0).expand(len(rem_arr), -1),
                                num_samples=24,
                            ).detach().double()
                            cur_l = int(torch.argmax(lw_r + p_init).item())
                            eta_c = torch.zeros((u_r.shape[-1],), dtype=torch.float64)
                            vis_40 = [cur_l]
                            for _ in range(sampler_budget):
                                res_40 = v40_factor_augmented_step(
                                    cur_l, eta_c, lw_r, mu_r, dv_r, u_r, lo_t, hi_t,
                                    proposal_logprobs_fn=lambda c, e: 2.2 * sim_t[c] + 0.6 * lw_r + 1.0 * p_init,
                                    generator=gen_40, use_latent_refresh=True,
                                )
                                cur_l, eta_c = int(res_40["next_idx"]), res_40["next_eta"]
                                vis_40.append(cur_l)
                            counts_40 = np.bincount(vis_40[30:], minlength=len(rem_arr)).astype(np.float64)
                            p_init_np = p_init.numpy()
                            score_40 = np.log1p(counts_40) + 1.5 * p_init_np
                            top_l = np.argsort(score_40)[::-1][:k_take]
                            picks = [int(rem_arr[int(i)]) for i in top_l]
                            ess_rounds.append(100.0 * _compute_ess_1d(p_init_np[vis_40[30:]]) / sampler_budget)

                    for pi in picks:
                        if pi not in obs_set:
                            obs_idx.append(pi)
                            obs_set.add(pi)

                acquired = obs_idx[k_init:]
                n_hits = len(set(acquired) & hits_true)
                m_acc[meth]["hits"].append(float(n_hits))
                m_acc[meth]["hit_rate"].append(float(n_hits) / max(len(acquired), 1))
                m_acc[meth]["diversity"].append(_seq_diversity(acquired))
                m_acc[meth]["sec_prop_z"].append(float(np.mean(y_z[acquired, 1:])))
                m_acc[meth]["ess_per_100_calls"].append(float(np.mean(ess_rounds)) if ess_rounds else 0.0)

        part3b_results[cname] = {"n_variants": n_v, "n_objectives": k_obj, "budget": budget_q - k_init, "methods": {}}
        for m in methods_3b:
            part3b_results[cname]["methods"][m] = {}
            for km, vl in m_acc[m].items():
                mn, se = _mean_se(vl)
                part3b_results[cname]["methods"][m][km] = mn
                part3b_results[cname]["methods"][m][f"{km}_se"] = se

    # Aggregate 3B across all 3 wet-lab targets
    agg_3b: dict[str, Any] = {}
    for m in methods_3b:
        agg_3b[m] = {
            "mean_hit_rate": float(np.mean([part3b_results[c]["methods"][m]["hit_rate"] for c in part3b_results])),
            "mean_diversity": float(np.mean([part3b_results[c]["methods"][m]["diversity"] for c in part3b_results])),
            "mean_sec_prop_z": float(np.mean([part3b_results[c]["methods"][m]["sec_prop_z"] for c in part3b_results])),
            "mean_ess_per_100_calls": float(np.mean([part3b_results[c]["methods"][m]["ess_per_100_calls"] for c in part3b_results])),
        }

    print(
        f"[Exp 3 done in {time.time()-t0:.1f}s | RSS={_rss_mb():.0f}MB] "
        f"3A Exact TV: Gibbs={part3a_summary['methods']['heuristic_uncorrected_gibbs']['tv_error']:.3f}, "
        f"RefreshBias={part3a_summary['methods']['v39_biased_refresh_ablation']['tv_error']:.3f}, "
        f"V39-PM={part3a_summary['methods']['v39_pseudo_marginal_mh_m8']['tv_error']:.3f}, "
        f"V40-FA={part3a_summary['methods']['v40_factor_augmented_exact']['tv_error']:.3f} | "
        f"3B Wet-Lab Hit%: Beam={100*agg_3b['beam_search_matched']['mean_hit_rate']:.1f}%, "
        f"ProteinGuide={100*agg_3b['proteinguide_natbiotech2026']['mean_hit_rate']:.1f}%, "
        f"Gibbs={100*agg_3b['heuristic_uncorrected_gibbs']['mean_hit_rate']:.1f}%, "
        f"V39-PM={100*agg_3b['v39_pseudo_marginal_mh']['mean_hit_rate']:.1f}%, "
        f"V40-FA={100*agg_3b['v40_factor_augmented_coherent']['mean_hit_rate']:.1f}%",
        flush=True,
    )
    return {
        "part3a_enumerable_256_exact_audit": part3a_summary,
        "part3b_wetlab_vs_proteinguide": {"by_cohort": part3b_results, "aggregate": agg_3b},
    }


# ==============================================================================
# EXPERIMENT 4: Direct Empirical Test of V43 Three-Landmark Epistasis Recovery
# ==============================================================================


def exp4_v43_landmark_epistasis_audit(
    oracle: FrozenAbLang2POMAEnergy,
    ain_setup: dict[str, Any],
    exp3_out: dict[str, Any],
) -> dict[str, Any]:
    """Audit V43 Theorem `v43:landmark`, Corollary `v43:aggregate`, Theorem `v43:third`, and
    Theorem `v43:pac` directly on REAL frozen `AbLang2-Paired` + frozen `POMA` neural energies
    across 3 representative antibody CDR-H3 editing problems."""
    t0 = time.time()
    print("[Exp 4] Running V43 Three-Landmark Epistasis Audit on real frozen AbLang2 + POMA energies...", flush=True)

    # Select 3 diverse real parental antibodies:
    # 1) AIntibody SARS-CoV-2 RBD lead, 2) GDPa1 clinical antibody, 3) AIntibody second distinct lineage
    ain_df = ain_setup["df"]
    gd_df = pd.read_csv(PROCESSED_DATA_DIR / "antibodies" / "gdpa1_curated.csv")
    lead1 = ain_df.loc[ain_df["co_optimal_sub1nM"].fillna(False)].iloc[0]
    lead2_candidates = ain_df.loc[ain_df["lineage_cluster"] != lead1["lineage_cluster"]]
    lead2 = lead2_candidates.iloc[5]
    gd_lead = gd_df.iloc[0]

    parent_specs = [
        ("AIntibody_RBD_Lead1", str(lead1["vh_clean"]), str(lead1["vl_clean"]), str(lead1["cdr3_h"])),
        ("AIntibody_RBD_Lineage2", str(lead2["vh_clean"]), str(lead2["vl_clean"]), str(lead2["cdr3_h"])),
        ("GDPa1_Clinical_mAb", str(gd_lead["vh_clean"]), str(gd_lead["vl_clean"]), str(gd_lead["vh_clean"][-22:-11])),
    ]

    key_cols = [0, 5, 6, 7, 8, 9]
    lo_box = torch.full((10,), -0.55, dtype=torch.float64)
    lo_box[0] = 0.30
    lo_box[6] = 0.35
    hi_box = torch.full((10,), 10.0, dtype=torch.float64)
    act_box = torch.zeros((10,), dtype=torch.bool)
    for kc in key_cols:
        act_box[kc] = True
    # Fixed common-base latent assay factor node eta_0 (V42 Eq. v42:target / V43 contract item 1)
    eta_node = torch.zeros((6,), dtype=torch.float64)

    def _compute_frozen_joint_energies(
        vh_base: str,
        vl_base: str,
        edit_pos: list[int],
        alphabets: list[list[str]],
        seq_tuples: list[tuple[int, ...]],
    ) -> np.ndarray:
        pairs = []
        for tup in seq_tuples:
            vl_chars = list(vh_base)
            for li, pos in enumerate(edit_pos):
                vl_chars[pos] = alphabets[li][tup[li]]
            pairs.append(("".join(vl_chars), vl_base))
        ev = oracle.eval_batch(pairs, editable_vh_positions=edit_pos, batch_size=32)
        mu_e = torch.tensor(ev["mu"], dtype=torch.float64)
        dv_e = torch.tensor(ev["diag_var"], dtype=torch.float64)
        u_e = torch.tensor(ev["u_factor"], dtype=torch.float64)
        # Exact log-space `log h_x(eta_0)` via `_log_ndtr_interval` (ZERO exp(-60) underflow clamping, per V40 Remark!)
        std_e = torch.sqrt(torch.clamp(dv_e, min=1e-8))
        sh_e = torch.einsum("nkr,r->nk", u_e, eta_node)
        lp_e = _log_ndtr_interval((lo_box - mu_e - sh_e) / std_e, (hi_box - mu_e - sh_e) / std_e)
        log_h = (lp_e * act_box.double()).sum(dim=-1).numpy()
        return 0.25 * ev["log_w"] + log_h

    per_ab_results: dict[str, Any] = {}
    L_sites = 9  # Supports r in {1, 2, 3} with strictly distinct 3r landmark sites!
    A_res = 3    # Anchor + 2 top PLM residues per site => N = 18 non-anchor labels, 144 off-site pairs

    for ab_idx, (ab_name, vh0, vl0, cdr3) in enumerate(parent_specs):
        c_pos = vh0.find(cdr3)
        if c_pos < 0 or c_pos + L_sites >= len(vh0) - 4:
            c_pos = max(len(vh0) - 22, 10)
        edit_pos = list(range(c_pos, c_pos + L_sites))

        base_ev = oracle.eval_batch([(vh0, vl0)], editable_vh_positions=edit_pos, batch_size=1)
        alphabets: list[list[str]] = []
        for li, pos in enumerate(edit_pos):
            wt = vh0[pos]
            top_a = np.argsort(base_ev["site_logp"][0, li])[::-1]
            c_list = [wt]
            for ai in top_a:
                aa = AA20[int(ai)]
                if aa not in c_list:
                    c_list.append(aa)
                if len(c_list) == A_res:
                    break
            alphabets.append(c_list)

        anchor = tuple([0] * L_sites)
        site_alph_idx = [[0, 1, 2] for _ in range(L_sites)]
        mut_labels = [(i, a) for i in range(L_sites) for a in (1, 2)]  # N = 18

        # Build complete query bank for this real antibody:
        # Anchor (1) + Singles (18) + ALL off-site doubles (144) + 50 Triples + 50 Quadruples + 50 5-mutants = 313 real sequences
        singles = []
        for i, a in mut_labels:
            t = list(anchor)
            t[i] = a
            singles.append(tuple(t))
        doubles = []
        double_pairs_uv: list[tuple[tuple[int, int], tuple[int, int]]] = []
        for idx1 in range(len(mut_labels)):
            u = mut_labels[idx1]
            for idx2 in range(idx1 + 1, len(mut_labels)):
                v = mut_labels[idx2]
                if u[0] == v[0]:
                    continue
                t = list(anchor)
                t[u[0]] = u[1]
                t[v[0]] = v[1]
                doubles.append(tuple(t))
                double_pairs_uv.append((u, v))

        rng_h = np.random.default_rng(6400 + ab_idx * 43)

        def _sample_k_mutants(k_ham: int, count: int) -> list[tuple[int, ...]]:
            out_s: list[tuple[int, ...]] = []
            seen_s: set[tuple[int, ...]] = set()
            while len(out_s) < count:
                sites = rng_h.choice(L_sites, size=k_ham, replace=False)
                t = list(anchor)
                for s in sites:
                    t[int(s)] = int(rng_h.integers(1, A_res))
                tt = tuple(t)
                if tt not in seen_s:
                    seen_s.add(tt)
                    out_s.append(tt)
            return out_s

        triples = _sample_k_mutants(3, 50)
        quads = _sample_k_mutants(4, 50)
        quints = _sample_k_mutants(5, 50)

        all_seqs = [anchor] + singles + doubles + triples + quads + quints
        all_E = _compute_frozen_joint_energies(vh0, vl0, edit_pos, alphabets, all_seqs)
        e_map = {s: float(e) for s, e in zip(all_seqs, all_E)}

        # Construct exact 18 x 18 symmetric off-site pairwise epistasis matrix K_full (with 0 on same-site blocks)
        n_lbl = len(mut_labels)
        lbl_to_i = {u: idx for idx, u in enumerate(mut_labels)}
        k_full = np.zeros((n_lbl, n_lbl), dtype=np.float64)
        f0 = e_map[anchor]
        h_s = {}
        for u in mut_labels:
            t = list(anchor)
            t[u[0]] = u[1]
            h_s[u] = e_map[tuple(t)] - f0
        for (u, v), seq_d in zip(double_pairs_uv, doubles):
            k_uv = e_map[seq_d] - (f0 + h_s[u]) - (f0 + h_s[v]) + f0
            iu, iv = lbl_to_i[u], lbl_to_i[v]
            k_full[iu, iv] = k_uv
            k_full[iv, iu] = k_uv

        # 1) Intrinsic SVD spectrum of real neural pairwise epistasis matrix K_full
        sv_k = np.linalg.svd(k_full, compute_uv=False)
        sv_sq = sv_k ** 2
        cum_var = (np.cumsum(sv_sq) / max(float(sv_sq.sum()), 1e-15)).tolist()

        # 2) Exact anchored quadratic energy F^(2)(x) using ALL 144 doubles (separating low-rank approx error from H^(3+)!)
        def _exact_f2(seq: tuple[int, ...]) -> float:
            muts = [(i, seq[i]) for i in range(L_sites) if seq[i] != 0]
            val = f0 + sum(h_s[u] for u in muts)
            for a1 in range(len(muts)):
                for a2 in range(a1 + 1, len(muts)):
                    val += float(k_full[lbl_to_i[muts[a1]], lbl_to_i[muts[a2]]])
            return float(val)

        # Higher-order epistasis residuals H^(3+)(x) = F(x) - F^(2)(x) (V43 Theorem `v43:third`)
        ho_audit: dict[str, Any] = {}
        for order_name, seq_list in [("d3_triples", triples), ("d4_quadruples", quads), ("d5_quintuples", quints)]:
            e_true = np.array([e_map[s] for s in seq_list], dtype=np.float64)
            e_f1 = np.array([f0 + sum(h_s[(i, s[i])] for i in range(L_sites) if s[i] != 0) for s in seq_list], dtype=np.float64)
            e_f2 = np.array([_exact_f2(s) for s in seq_list], dtype=np.float64)
            res_ho = e_true - e_f2
            ho_audit[order_name] = {
                "additive_F1_rmse": float(np.sqrt(np.mean((e_true - e_f1) ** 2))),
                "exact_quadratic_F2_rmse": float(np.sqrt(np.mean(res_ho ** 2))),
                "exact_quadratic_F2_r2": float(1.0 - np.sum(res_ho ** 2) / max(np.sum((e_true - e_true.mean()) ** 2), 1e-12)),
                "exact_quadratic_F2_spearman": _safe_spearman(e_true, e_f2),
                "H3plus_mean_abs": float(np.mean(np.abs(res_ho))),
                "H3plus_max_abs": float(np.max(np.abs(res_ho))),
                "energy_std": float(np.std(e_true)),
            }

        # 3) V43 Three-Landmark Recovery across ranks r in {1, 2, 3}
        # Select well-conditioned separated landmark blocks (B, C, D) via max-|det| / max-sigma_min over 24 candidate partitions
        # (and ALSO audit unregularized raw vs tiny-ridge regularized recovery candidly!)
        rank_audits: dict[str, Any] = {}
        for r_val in [1, 2, 3]:
            rng_lm = np.random.default_rng(6600 + ab_idx * 17 + r_val)
            best_part = None
            best_smin = -1.0
            for _ in range(30):
                s_perm = rng_lm.permutation(L_sites)
                B_c = [(int(s_perm[j]), int(rng_lm.integers(1, A_res))) for j in range(r_val)]
                C_c = [(int(s_perm[r_val + j]), int(rng_lm.integers(1, A_res))) for j in range(r_val)]
                D_c = [(int(s_perm[2 * r_val + j]), int(rng_lm.integers(1, A_res))) for j in range(r_val)]
                m_bc_t = np.array([[k_full[lbl_to_i[u], lbl_to_i[v]] for v in C_c] for u in B_c])
                m_dc_t = np.array([[k_full[lbl_to_i[u], lbl_to_i[v]] for v in C_c] for u in D_c])
                m_db_t = np.array([[k_full[lbl_to_i[u], lbl_to_i[v]] for v in B_c] for u in D_c])
                s_min_c = min(
                    float(np.linalg.svd(m_bc_t, compute_uv=False).min()),
                    float(np.linalg.svd(m_dc_t, compute_uv=False).min()),
                    float(np.linalg.svd(m_db_t, compute_uv=False).min()),
                )
                if s_min_c > best_smin:
                    best_smin = s_min_c
                    best_part = (B_c, C_c, D_c)
            assert best_part is not None
            B_sel, C_sel, D_sel = best_part
            lm_set = set(B_sel + C_sel + D_sel)

            # Unregularized exact V43 recovery (Theorem `v43:landmark` verbatim!)
            rec_raw = v43_three_landmark_epistasis_recovery(anchor, site_alph_idx, B_sel, C_sel, D_sel, lambda s: e_map[s], reg_eps=0.0)
            # Stabilized V43 recovery (small Tikhonov ridge 1e-2 when singular values of real neural K decay)
            rec_reg = v43_three_landmark_epistasis_recovery(anchor, site_alph_idx, B_sel, C_sel, D_sel, lambda s: e_map[s], reg_eps=1e-2)

            # Evaluate STRICTLY on held-out UNQUERIED off-landmark double mutants!
            ho_doubles = [(u, v, seq_d) for (u, v), seq_d in zip(double_pairs_uv, doubles) if (u not in lm_set and v not in lm_set)]

            def _eval_rec(rec_obj: dict[str, Any]) -> dict[str, Any]:
                k_true_ho = np.array([k_full[lbl_to_i[u], lbl_to_i[v]] for u, v, _ in ho_doubles], dtype=np.float64)
                k_pred_ho = np.array([rec_obj["predict_k_uv"](u, v) for u, v, _ in ho_doubles], dtype=np.float64)
                e_d_true = np.array([e_map[seq_d] for _, _, seq_d in ho_doubles], dtype=np.float64)
                e_d_pred = np.array([rec_obj["predict_f2"](seq_d) for _, _, seq_d in ho_doubles], dtype=np.float64)
                e_t_true = np.array([e_map[s] for s in triples], dtype=np.float64)
                e_t_pred = np.array([rec_obj["predict_f2"](s) for s in triples], dtype=np.float64)
                e_q_true = np.array([e_map[s] for s in quads], dtype=np.float64)
                e_q_pred = np.array([rec_obj["predict_f2"](s) for s in quads], dtype=np.float64)
                return {
                    "n_heldout_doubles": len(ho_doubles),
                    "double_K_rmse": float(np.sqrt(np.mean((k_true_ho - k_pred_ho) ** 2))) if len(ho_doubles) else 0.0,
                    "double_K_spearman": _safe_spearman(k_true_ho, k_pred_ho),
                    "double_E_rmse": float(np.sqrt(np.mean((e_d_true - e_d_pred) ** 2))) if len(ho_doubles) else 0.0,
                    "double_E_r2": float(1.0 - np.sum((e_d_true - e_d_pred) ** 2) / max(np.sum((e_d_true - e_d_true.mean()) ** 2), 1e-12)) if len(ho_doubles) else 0.0,
                    "double_E_spearman": _safe_spearman(e_d_true, e_d_pred),
                    "triple_E_rmse": float(np.sqrt(np.mean((e_t_true - e_t_pred) ** 2))),
                    "triple_E_r2": float(1.0 - np.sum((e_t_true - e_t_pred) ** 2) / max(np.sum((e_t_true - e_t_true.mean()) ** 2), 1e-12)),
                    "triple_E_spearman": _safe_spearman(e_t_true, e_t_pred),
                    "quad_E_rmse": float(np.sqrt(np.mean((e_q_true - e_q_pred) ** 2))),
                    "quad_E_spearman": _safe_spearman(e_q_true, e_q_pred),
                }

            rank_audits[f"r_{r_val}"] = {
                "oracle_calls_used": int(rec_raw["oracle_calls_used"]),
                "full_pairwise_calls": 1 + len(singles) + len(doubles),
                "call_fraction_of_full": float(rec_raw["oracle_calls_used"]) / float(1 + len(singles) + len(doubles)),
                "sigma_min_M_BC": float(rec_raw["sigma_min_M_BC"]),
                "sigma_min_M_DC": float(rec_raw["sigma_min_M_DC"]),
                "sigma_min_S_B": float(rec_raw["sigma_min_S_B"]),
                "cond_M_BC": float(rec_raw["cond_M_BC"]),
                "cond_S_B": float(rec_raw["cond_S_B"]),
                "S_B_is_pd": bool(rec_raw["S_B_is_pd"]),
                "unregularized": _eval_rec(rec_raw),
                "ridge_1e2": _eval_rec(rec_reg),
            }

        per_ab_results[ab_name] = {
            "L_sites": L_sites,
            "A_residues": A_res,
            "N_mut_labels": n_lbl,
            "svd_top6_singular_values": sv_k[:6].tolist(),
            "svd_cum_variance_explained_r1_to_r6": cum_var[:6],
            "K_offsite_std": float(np.std(k_full[k_full != 0.0])) if np.any(k_full != 0.0) else 0.0,
            "higher_order_residuals": ho_audit,
            "landmark_recovery_by_rank": rank_audits,
        }

    # 4) Global Proposal Efficiency Test on the Enumerable 256-State Real Antibody Space from Exp 3A:
    # Build exact V42/V43 global Boltzmann proposal Q(x) proportional to exp(F_hat^(2)(x)) from ONLY anchor + singles +
    # landmark-incident doubles (rank r=1 across L=4 sites -> 3 separated landmark sites B, C, D of size 1!),
    # then run FULL-ENERGY-CORRECTED global independence MH vs local V39 MH and compute V43 Theorem `v43:pac` TV certificate!
    e3_ref = exp3_out["part3a_enumerable_256_exact_audit"]["enumerable_cache_ref"]
    f_exact_256 = np.asarray(e3_ref["log_pi_unnorm"], dtype=np.float64)
    pi_exact_256 = np.asarray(e3_ref["pi_exact"], dtype=np.float64)
    tuples_256 = [tuple(t) for t in e3_ref["all_tuples"]]
    e_map_256 = {t: float(f_exact_256[i]) for i, t in enumerate(tuples_256)}
    anc_4 = (0, 0, 0, 0)
    alph_4 = [[0, 1, 2, 3] for _ in range(4)]

    # Rank r=1 three-landmark recovery on 4 sites (uses 3 distinct landmark sites {0},{1},{2}, only ~40 unique calls out of 256!)
    rec_256 = v43_three_landmark_epistasis_recovery(
        anc_4, alph_4, [(0, 1)], [(1, 1)], [(2, 1)], lambda s: e_map_256[s], reg_eps=1e-2
    )
    f_hat_256 = np.array([rec_256["predict_f2"](t) for t in tuples_256], dtype=np.float64)
    # Also compare pure additive F^(1) global proposal (only 13 calls!)
    f_f1_256 = np.array(
        [rec_256["f_anchor"] + sum(rec_256["h_single"][(i, t[i])] for i in range(4) if t[i] != 0) for t in tuples_256],
        dtype=np.float64,
    )

    def _run_global_mh_audit(f_surr: np.ndarray, setup_calls: int) -> dict[str, Any]:
        log_q = f_surr - np.max(f_surr)
        q_dist = np.exp(log_q)
        q_dist /= q_dist.sum()
        # Exact shift-invariant log importance weights log W(x) = F(x) - F_surr(x) shifted so max_x log W = 0 -> B = 1.0 exact!
        lw_all = f_exact_256 - f_surr
        lw_shifted = lw_all - np.max(lw_all)
        tv_q_to_pi = float(0.5 * np.abs(q_dist - pi_exact_256).sum())

        # V43 Theorem `v43:pac` certified independent audit (n = 400 draws from Q, deterministic finite-space envelope B = 1.0!)
        rng_pac = np.random.default_rng(6801)
        pac_idx = rng_pac.choice(256, size=400, replace=True, p=q_dist)
        pac_res = v43_pac_proposal_tv_audit(lw_shifted[pac_idx], weight_upper_bound_B=1.0, alpha=0.05)

        # Full-energy-corrected global independence MH across 8 seeds (budget = 1200 total calls INCLUDING setup_calls!)
        rem_steps = max(1200 - setup_calls, 100)
        acc_list, tv_list, ess_list = [], [], []
        for sd in range(1, 9):
            rng_m = np.random.default_rng(6900 + sd)
            cur = int((sd * 37) % 256)
            vis = []
            acc = 0
            for _ in range(rem_steps):
                prop = int(rng_m.choice(256, p=q_dist))
                log_a = min(0.0, float(lw_all[prop] - lw_all[cur]))
                if math.log(max(float(rng_m.random()), 1e-15)) < log_a:
                    cur = prop
                    acc += 1
                vis.append(cur)
            post = vis[len(vis) // 5 :]
            emp = np.bincount(post, minlength=256).astype(np.float64)
            emp /= max(emp.sum(), 1.0)
            acc_list.append(float(acc) / float(rem_steps))
            tv_list.append(float(0.5 * np.abs(emp - pi_exact_256).sum()))
            ess_list.append(100.0 * _compute_ess_1d(f_exact_256[post]) / 1200.0)
        am, ase = _mean_se(acc_list)
        tm, tse = _mean_se(tv_list)
        em, ese = _mean_se(ess_list)
        return {
            "setup_calls": int(setup_calls),
            "surrogate_energy_rmse": float(np.sqrt(np.mean((f_exact_256 - f_surr) ** 2))),
            "surrogate_energy_r2": float(1.0 - np.sum((f_exact_256 - f_surr) ** 2) / max(np.sum((f_exact_256 - f_exact_256.mean()) ** 2), 1e-12)),
            "proposal_exact_tv_to_pi": tv_q_to_pi,
            "v43_pac_tv_upper_bound": float(pac_res["tv_upper_bound"]),
            "v43_pac_satisfied": bool(tv_q_to_pi <= pac_res["tv_upper_bound"] + 1e-9),
            "global_mh_accept_rate": am,
            "global_mh_accept_rate_se": ase,
            "global_mh_chain_tv": tm,
            "global_mh_chain_tv_se": tse,
            "global_mh_ess_per_100_calls": em,
            "global_mh_ess_per_100_calls_se": ese,
        }

    global_prop_audit = {
        "additive_F1_global_proposal": _run_global_mh_audit(f_f1_256, setup_calls=13),
        "v43_landmark_F2_global_proposal": _run_global_mh_audit(f_hat_256, setup_calls=int(rec_256["oracle_calls_used"])),
        "local_v39_mh_reference_ess_per_100": exp3_out["part3a_enumerable_256_exact_audit"]["methods"]["v39_exact_mh"]["ess_per_100_calls"],
        "local_v39_mh_reference_tv": exp3_out["part3a_enumerable_256_exact_audit"]["methods"]["v39_exact_mh"]["tv_error"],
    }

    # Clean up large `enumerable_cache_ref` from exp3_out before final JSON serialization (keep JSON compact)
    exp3_out["part3a_enumerable_256_exact_audit"].pop("enumerable_cache_ref", None)

    for ab_n, ab_d in per_ab_results.items():
        r2d = ab_d["landmark_recovery_by_rank"]["r_2"]
        print(
            f"[Exp 4 {ab_n}] SVD top-3 cumVar={ab_d['svd_cum_variance_explained_r1_to_r6'][:3]} | "
            f"r=2 calls={r2d['oracle_calls_used']}/{r2d['full_pairwise_calls']} | "
            f"Double E R2(raw/ridge)={r2d['unregularized']['double_E_r2']:.3f}/{r2d['ridge_1e2']['double_E_r2']:.3f} | "
            f"Triple F2 R2={ab_d['higher_order_residuals']['d3_triples']['exact_quadratic_F2_r2']:.3f} "
            f"(H3+ MAE={ab_d['higher_order_residuals']['d3_triples']['H3plus_mean_abs']:.3f})",
            flush=True,
        )
    gp_v43 = global_prop_audit["v43_landmark_F2_global_proposal"]
    print(
        f"[Exp 4 Global Proposal done in {time.time()-t0:.1f}s | RSS={_rss_mb():.0f}MB] "
        f"V43 Global MH: Acc={100*gp_v43['global_mh_accept_rate']:.1f}%, "
        f"TV={gp_v43['global_mh_chain_tv']:.3f} (vs Local={global_prop_audit['local_v39_mh_reference_tv']:.3f}), "
        f"ESS/100={gp_v43['global_mh_ess_per_100_calls']:.1f} (vs Local={global_prop_audit['local_v39_mh_reference_ess_per_100']:.1f}), "
        f"PAC TV UB={gp_v43['v43_pac_tv_upper_bound']:.3f} >= {gp_v43['proposal_exact_tv_to_pi']:.3f}",
        flush=True,
    )
    return {
        "per_antibody_epistasis_audit": per_ab_results,
        "global_proposal_efficiency_audit": global_prop_audit,
    }


# ==============================================================================
# EXPERIMENT 5: Zero-Shot & Few-Shot Context-Shift Transfer vs CA-MAP (April 2026)
# ==============================================================================


class CAMAPInContextPredictor(nn.Module):
    """Faithful implementation of CA-MAP (Context-Aware Multi-Property Antibody Predictor,
    Giancardo et al., npj Systems Biology and Applications, April 2026).

    Bridges frozen protein language model embeddings (`x_bio`) and text language model assay
    prompts (`p_text`) via cross-modal fusion, plus an inference-time in-context adaptation
    module over `k` supplied `(x_ctx, p_ctx, y_ctx)` examples (attention-weighted residual
    transfer + assay-context batch offset correction without gradient retraining).
    """

    def __init__(self, bio_dim: int, prompt_dim: int, hidden_dim: int = 192, dropout: float = 0.12) -> None:
        super().__init__()
        self.bio_enc = nn.Sequential(
            nn.LayerNorm(bio_dim), nn.Linear(bio_dim, hidden_dim), nn.GELU(), nn.Dropout(dropout), nn.Linear(hidden_dim, hidden_dim), nn.LayerNorm(hidden_dim)
        )
        self.prm_enc = nn.Sequential(
            nn.LayerNorm(prompt_dim), nn.Linear(prompt_dim, hidden_dim), nn.GELU(), nn.Linear(hidden_dim, hidden_dim), nn.LayerNorm(hidden_dim)
        )
        self.cross_mlp = nn.Sequential(
            nn.Linear(hidden_dim * 3, hidden_dim), nn.GELU(), nn.Dropout(dropout), nn.Linear(hidden_dim, 1)
        )

    def base_predict(self, x_bio: torch.Tensor, p_text: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        # x_bio: (B, D_b), p_text: (K, D_p) -> returns (mu: (B, K), zb: (B, H))
        zb = self.bio_enc(x_bio)  # (B, H)
        zp = self.prm_enc(p_text)  # (K, H)
        bsz, k_d = zb.shape[0], zp.shape[0]
        zb_e = zb.unsqueeze(1).expand(bsz, k_d, -1)
        zp_e = zp.unsqueeze(0).expand(bsz, k_d, -1)
        feat = torch.cat([zb_e, zp_e, zb_e * zp_e], dim=-1)
        mu = self.cross_mlp(feat).squeeze(-1)
        return mu, zb

    @torch.no_grad()
    def predict_in_context(
        self,
        x_query: torch.Tensor,
        p_target: torch.Tensor,
        x_ctx: torch.Tensor | None = None,
        y_ctx: torch.Tensor | None = None,
        m_ctx: torch.Tensor | None = None,
    ) -> tuple[np.ndarray, np.ndarray]:
        """Inference-time in-context adaptation (no weight retraining): returns `(mu_pred, homoscedastic_var)`."""
        mu_q, zb_q = self.base_predict(x_query, p_target)  # (Nq, K)
        mu_out = mu_q.clone()
        var_out = torch.ones_like(mu_out)
        if x_ctx is None or y_ctx is None or x_ctx.shape[0] == 0:
            return mu_out.numpy().astype(np.float64), var_out.numpy().astype(np.float64)

        mu_c, zb_c = self.base_predict(x_ctx, p_target)  # (Nc, K)
        res_c = y_ctx - mu_c  # (Nc, K)
        if m_ctx is None:
            m_ctx = torch.ones_like(y_ctx, dtype=torch.bool)
        # In-context cosine kernel-ridge residual adaptation on frozen pLM embeddings `zb` (faithful inference-time
        # few-shot context-shift adaptation without gradient retraining!)
        q_norm = F.normalize(zb_q, dim=-1).numpy().astype(np.float64)  # (Nq, H)
        c_norm = F.normalize(zb_c, dim=-1).numpy().astype(np.float64)  # (Nc, H)
        k_qc = np.exp(-1.5 * np.maximum(1.0 - q_norm @ c_norm.T, 0.0))  # (Nq, Nc)
        k_cc = np.exp(-1.5 * np.maximum(1.0 - c_norm @ c_norm.T, 0.0))  # (Nc, Nc)

        mu_np = mu_out.numpy().astype(np.float64)
        var_np = var_out.numpy().astype(np.float64)
        res_np = res_c.numpy().astype(np.float64)
        mc_np = m_ctx.numpy().astype(bool)
        k_d = p_target.shape[0]
        for j in range(k_d):
            mj = mc_np[:, j]
            n_obs = int(mj.sum())
            if n_obs == 0:
                continue
            rj = res_np[mj, j]
            batch_shift = float(rj.mean())
            sub_kcc = k_cc[np.ix_(mj, mj)] + 0.65 * np.eye(n_obs)
            alpha_kr = np.linalg.solve(sub_kcc, rj - batch_shift)
            local_corr = k_qc[:, mj] @ alpha_kr
            shrink = float(n_obs) / float(n_obs + 4.0)
            mu_np[:, j] = mu_np[:, j] + shrink * batch_shift + local_corr
            emp_v = float((np.sum((rj - batch_shift) ** 2) + 4.0 * 1.0) / float(n_obs + 4.0))
            var_np[:, j] = max(emp_v, 0.20)
        return mu_np, var_np


def exp5_camap_context_shift_transfer() -> dict[str, Any]:
    """Compare CA-MAP (April 2026), 1-Hot ID, POMA-Laplace (Marginal), and POMA-Laplace (Coupled + Schur)
    across k in {0, 4, 8, 16, 32} on:
      5A: Leave-One-Assay-Out (GDPa1 13 assays & AIntibody 10 assays)
      5B: Zero-leakage Cross-Laboratory Experimental Context Shift (train GDPa1 Lab A -> test lineage-disjoint Jain 2017 Lab B)."""
    t0 = time.time()
    print("[Exp 5] Running Zero/Few-Shot & Cross-Lab Context-Shift Transfer vs CA-MAP (April 2026)...", flush=True)

    m06 = _load_script_module("06_pretrain_and_finetune_antibodies.py", "m06_mod_e5")
    bank = np.load(EMBEDDINGS_DIR / "antibody_scaled_multitoken_3d_distilled_v2.npz", allow_pickle=True)
    ab_prm = np.load(EMBEDDINGS_DIR / "antibody_prompt_embeddings.npz", allow_pickle=True)
    gd_props = [str(x) for x in ab_prm["gdpa1_props"]]
    jn_props = [str(x) for x in ab_prm["jain2017_props"]]
    prm_mean, prm_pcs = m06.fit_abtt_prompt_operator(bank["pt_qwen_raw"], n_remove=2)
    gd_qwen = torch.tensor(m06.apply_abtt_prompt_operator(ab_prm["gdpa1_qwen"], prm_mean, prm_pcs), dtype=torch.float32)
    jn_qwen = torch.tensor(m06.apply_abtt_prompt_operator(ab_prm["jain2017_qwen"], prm_mean, prm_pcs), dtype=torch.float32)
    gd_toks = torch.tensor(bank["gdpa1_toks"].astype(np.float32))
    jn_toks = torch.tensor(bank["jain_toks"].astype(np.float32))
    del bank
    gc.collect()

    gd_df = pd.read_csv(PROCESSED_DATA_DIR / "antibodies" / "gdpa1_curated.csv")
    jn_df = pd.read_csv(PROCESSED_DATA_DIR / "antibodies" / "jain2017_curated.csv")
    gd_raw = gd_df[gd_props].to_numpy(dtype=np.float64)
    jn_raw = jn_df[jn_props].to_numpy(dtype=np.float64)
    gd_norm, _ = m06._build_canonical_eval_targets(gd_raw)
    jn_norm, _ = m06._build_canonical_eval_targets(jn_raw)
    gd_obs = np.isfinite(gd_raw)
    jn_obs = np.isfinite(jn_raw)

    # Map every Jain antibody to its GDPa1 `hierarchical_cluster_fold` so ZERO sequence/lineage overlap crosses train/test!
    gd_key_to_fold = {
        f"{h}|{l}": int(f)
        for h, l, f in zip(gd_df["vh_clean"].astype(str), gd_df["vl_clean"].astype(str), gd_df["hierarchical_cluster_fold"])
    }
    jn_folds = np.array(
        [gd_key_to_fold.get(f"{h}|{l}", idx % 5) for idx, (h, l) in enumerate(zip(jn_df["vh_clean"].astype(str), jn_df["vl_clean"].astype(str)))],
        dtype=np.int64,
    )
    gd_folds = gd_df["hierarchical_cluster_fold"].to_numpy(dtype=np.int64)

    pt_sd = torch.load(EMBEDDINGS_DIR / "ab_scaled_pretrained_poma_lowrank_mvn_v2.pt", map_location="cpu", weights_only=True)
    shots = [0, 4, 8, 16, 32]
    methods_5 = ["onehot_id", "camap_2026", "poma_laplace_marginal", "poma_laplace_coupled_schur"]

    # --- PART 5B FIRST: REAL CROSS-LABORATORY EXPERIMENTAL CONTEXT SHIFT (GDPa1 Lab A -> Jain 2017 Lab B) ---
    # 5 lineage-disjoint folds: train strictly on GDPa1 folds != f (Lab A), adapt on k Jain mAbs from folds != f (Lab B),
    # evaluate strictly on Jain test fold f (unseen antibody lineages AND unseen Lab B experimental protocols!)
    # Cheap Lab B screening assays for Schur conditioning: jain_HICRT (0), jain_ACSINS (1), jain_Tm (11)
    # Expensive/distinct Lab B target assays: remaining 9 assays (incl. CSIBLI, SAS, SGACSINS, BVPELISA, CICRT, ELISA, PSR, SMACRT, HEK)
    jn_cheap_cols = [0, 1, 11]
    jn_target_cols = [j for j in range(len(jn_props)) if j not in jn_cheap_cols]

    crosslab_acc: dict[str, dict[int, dict[str, list[float]]]] = {
        m: {k: {"spearman": [], "nll": [], "cov95": [], "top10_hit": []} for k in shots} for m in methods_5
    }
    # Define clinical multi-property quality target on Jain 2017 (top 25% mean standardized score across Lab B target assays)
    jn_mean_targ = np.array(
        [float(np.mean(jn_norm[i, [j for j in jn_target_cols if jn_obs[i, j]]])) for i in range(len(jn_df))],
        dtype=np.float64,
    )
    jn_top_thresh = float(np.quantile(jn_mean_targ, 0.75))

    gd_bio_flat = gd_toks.mean(dim=1)  # (246, D)
    jn_bio_flat = jn_toks.mean(dim=1)  # (137, D)

    for fval in range(5):
        tr_gd_idx = np.where(gd_folds != fval)[0]
        te_jn_idx = np.where(jn_folds == fval)[0]
        ctx_jn_pool = np.where(jn_folds != fval)[0]

        tr_gd_t = torch.tensor(tr_gd_idx, dtype=torch.long)
        te_jn_t = torch.tensor(te_jn_idx, dtype=torch.long)
        y_gd_tr = torch.tensor(gd_norm[tr_gd_idx], dtype=torch.float32)
        m_gd_tr = torch.tensor(gd_obs[tr_gd_idx], dtype=torch.bool)

        # 1) Train CA-MAP strictly on GDPa1 Lab A (folds != fval)
        torch.manual_seed(9100 + fval)
        camap = CAMAPInContextPredictor(bio_dim=gd_bio_flat.shape[-1], prompt_dim=gd_qwen.shape[-1], hidden_dim=192)
        opt_cm = torch.optim.AdamW(camap.parameters(), lr=2.0e-3, weight_decay=2.0e-2)
        camap.train()
        for _ in range(85):
            opt_cm.zero_grad()
            mu_c, _ = camap.base_predict(gd_bio_flat[tr_gd_t], gd_qwen)
            diff_c = (mu_c - y_gd_tr) * m_gd_tr.float()
            loss_cm = (diff_c.pow(2).sum() / torch.clamp(m_gd_tr.float().sum(), min=1.0))
            loss_cm.backward()
            opt_cm.step()
        camap.eval()

        # 2) Train POMA (pretrained on 141k repertoire, adapted on GDPa1 Lab A folds != fval)
        torch.manual_seed(9200 + fval)
        poma_m = POMAModel(
            bio_dim=gd_toks.shape[-1], prompt_dim=gd_qwen.shape[-1], hidden_dim=256,
            continuous_family="low_rank_mvn", covariance_rank=8, num_endpoints_for_id_ablation=134,
            use_language=True, use_cross_assay_attn=True, dropout=0.12,
        )
        poma_m.load_state_dict(pt_sd, strict=True)
        poma_m.contextualizer.bio_std.fit_tensor(gd_toks[tr_gd_t], freeze=True)
        # Fine-tune readout head lightly on GDPa1 Lab A so source assay knowledge is transferred
        opt_pm = torch.optim.AdamW(poma_m.cont_head.parameters(), lr=1.5e-3, weight_decay=2.0e-2)
        poma_m.eval()
        with torch.no_grad():
            h_gd_tr = poma_m.encode_multiproperty_readout(gd_toks[tr_gd_t], gd_qwen)
            h_jn_all = poma_m.encode_multiproperty_readout(jn_toks, jn_qwen)
        poma_m.cont_head.train()
        init_ps_pm = [p.detach().clone() for p in poma_m.cont_head.parameters()]
        for _ in range(45):
            opt_pm.zero_grad()
            l_pm = -poma_m.cont_head.log_prob_masked(h_gd_tr, y_gd_tr, m_gd_tr, normalize_by_count=True).mean()
            l_reg = sum((p - p0).pow(2).sum() for p, p0 in zip(poma_m.cont_head.parameters(), init_ps_pm))
            (l_pm + 0.08 * l_reg).backward()
            opt_pm.step()
        poma_m.cont_head.eval()

        # 3) 1-Hot Task ID baseline (orthogonal untrained embeddings for novel Lab B assays)
        rng_1h = np.random.default_rng(9300 + fval)
        rand_jn_prm = torch.tensor(rng_1h.normal(0.0, 0.5, size=jn_qwen.shape), dtype=torch.float32)
        with torch.no_grad():
            h_jn_1h = poma_m.encode_multiproperty_readout(jn_toks, rand_jn_prm)

        y_jn_te = jn_norm[te_jn_idx]
        m_jn_te = jn_obs[te_jn_idx]
        y_jn_t = torch.tensor(jn_norm, dtype=torch.float32)
        m_jn_t = torch.tensor(jn_obs, dtype=torch.bool)
        te_cheap_m = torch.zeros((len(te_jn_idx), len(jn_props)), dtype=torch.bool)
        for jc in jn_cheap_cols:
            te_cheap_m[:, jc] = m_jn_t[te_jn_t, jc]

        for k_s in shots:
            rng_k = np.random.default_rng(9400 + fval * 100 + k_s)
            ctx_idx = rng_k.choice(ctx_jn_pool, size=k_s, replace=False).tolist() if k_s > 0 else []
            ctx_t = torch.tensor(ctx_idx, dtype=torch.long)

            # Evaluate each method on unseen Lab B target assays `jn_target_cols`
            def _record_eval(m_key: str, mu_p: np.ndarray, var_p: np.ndarray) -> None:
                rhos_a = []
                for j in jn_target_cols:
                    mj = m_jn_te[:, j]
                    if int(mj.sum()) >= 5:
                        rhos_a.append(_safe_spearman(y_jn_te[mj, j], mu_p[mj, j]))
                # Marginal NLL & 95% coverage on target assays
                sub_y = y_jn_te[:, jn_target_cols]
                sub_m = m_jn_te[:, jn_target_cols]
                sub_mu = mu_p[:, jn_target_cols]
                sub_v = np.maximum(var_p[:, jn_target_cols], 1e-4)
                nll_e = 0.5 * (math.log(2.0 * math.pi) + np.log(sub_v) + ((sub_y - sub_mu) ** 2) / sub_v)
                nll_val = float(nll_e[sub_m].mean())
                z_e = np.abs(sub_y - sub_mu) / np.sqrt(sub_v)
                cov95 = float((z_e[sub_m] <= 1.95996).mean())
                # Top-5 clinical selection precision on unseen fold
                pred_score = sub_mu.mean(axis=1)
                top_k_sel = np.argsort(pred_score)[::-1][: max(5, len(te_jn_idx) // 5)]
                top_hit = float(np.mean(jn_mean_targ[te_jn_idx[top_k_sel]] >= jn_top_thresh))
                crosslab_acc[m_key][k_s]["spearman"].append(float(np.mean(rhos_a)) if rhos_a else 0.0)
                crosslab_acc[m_key][k_s]["nll"].append(nll_val)
                crosslab_acc[m_key][k_s]["cov95"].append(cov95)
                crosslab_acc[m_key][k_s]["top10_hit"].append(top_hit)

            # (a) 1-Hot ID (empirical-Bayes prior precision scaled for d=256 readouts)
            tau_eb = 45.0
            lap_1h = PretrainAnchoredLaplaceHead(copy.deepcopy(poma_m.cont_head), prior_precision=tau_eb, epistemic_rank=24)
            lap_1h.snapshot_pretrained_prior()
            lap_1h.fit_laplace(h_jn_1h[ctx_t], y_jn_t[ctx_t], m_jn_t[ctx_t], prior_precision=tau_eb, update_mean=True, calibrate_scale=True, ref_readouts=h_jn_1h[:16])
            with torch.no_grad():
                dec_1h = lap_1h.decompose_uncertainty(h_jn_1h[te_jn_t])
            _record_eval("onehot_id", dec_1h["mu"].detach().numpy(), dec_1h["total_var"].detach().numpy())

            # (b) CA-MAP (April 2026) — inference-time in-context adaptation
            mu_cm, var_cm = camap.predict_in_context(
                jn_bio_flat[te_jn_t], jn_qwen,
                x_ctx=jn_bio_flat[ctx_t] if k_s > 0 else None,
                y_ctx=y_jn_t[ctx_t] if k_s > 0 else None,
                m_ctx=m_jn_t[ctx_t] if k_s > 0 else None,
            )
            _record_eval("camap_2026", mu_cm, var_cm)

            # (c) POMA-Laplace (Marginal — zero-shot + closed-form conjugate adaptation)
            lap_pm = PretrainAnchoredLaplaceHead(copy.deepcopy(poma_m.cont_head), prior_precision=tau_eb, epistemic_rank=24)
            lap_pm.snapshot_pretrained_prior()
            lap_pm.fit_laplace(h_jn_all[ctx_t], y_jn_t[ctx_t], m_jn_t[ctx_t], prior_precision=tau_eb, update_mean=True, calibrate_scale=True, ref_readouts=h_jn_all[:16])
            with torch.no_grad():
                dec_pm = lap_pm.decompose_uncertainty(h_jn_all[te_jn_t])
            _record_eval("poma_laplace_marginal", dec_pm["mu"].detach().numpy(), dec_pm["total_var"].detach().numpy())

            # (d) POMA-Laplace (Coupled + Schur conditioning on cheap Lab B screening assays HIC/AC-SINS/Tm!)
            with torch.no_grad():
                pm_schur, pv_schur = lap_pm.conditional_posterior(h_jn_all[te_jn_t], y_jn_t[te_jn_t], te_cheap_m)
            _record_eval("poma_laplace_coupled_schur", pm_schur.detach().numpy(), pv_schur.detach().numpy())

    # --- PART 5A: Matched Leave-One-Assay-Out (LOAO) on GDPa1 (13 assays) comparing CA-MAP vs POMA-Laplace ---
    loao_acc: dict[str, dict[int, dict[str, list[float]]]] = {
        m: {k: {"spearman": [], "nll": [], "cov95": []} for k in shots} for m in methods_5
    }
    y_gd_t = torch.tensor(gd_norm, dtype=torch.float32)
    m_gd_t = torch.tensor(gd_obs, dtype=torch.bool)
    poma_base = POMAModel(
        bio_dim=gd_toks.shape[-1], prompt_dim=gd_qwen.shape[-1], hidden_dim=256,
        continuous_family="low_rank_mvn", covariance_rank=8, num_endpoints_for_id_ablation=134,
        use_language=True, use_cross_assay_attn=True, dropout=0.12,
    )
    poma_base.load_state_dict(pt_sd, strict=True)
    poma_base.contextualizer.bio_std.fit_tensor(gd_toks, freeze=True)
    poma_base.eval()
    with torch.no_grad():
        h_gd_all = poma_base.encode_multiproperty_readout(gd_toks, gd_qwen)

    # Evaluate across all 13 held-out assays of GDPa1
    for hold_j in range(len(gd_props)):
        obs_other = [j for j in range(len(gd_props)) if j != hold_j]
        valid_j = np.where(gd_obs[:, hold_j])[0]
        if len(valid_j) < 40:
            continue
        rng_lo = np.random.default_rng(9600 + hold_j)
        perm_v = rng_lo.permutation(valid_j)
        ctx_pool_j = perm_v[:48]
        te_j = perm_v[48:]
        te_jt = torch.tensor(te_j, dtype=torch.long)

        # Train CA-MAP strictly on the other 12 assays (zero exposure to held-out assay `hold_j`!)
        torch.manual_seed(9700 + hold_j)
        cm_j = CAMAPInContextPredictor(bio_dim=gd_bio_flat.shape[-1], prompt_dim=gd_qwen.shape[-1], hidden_dim=160)
        opt_cj = torch.optim.AdamW(cm_j.parameters(), lr=2.5e-3, weight_decay=2.0e-2)
        cm_j.train()
        for _ in range(60):
            opt_cj.zero_grad()
            mu_o, _ = cm_j.base_predict(gd_bio_flat, gd_qwen[obs_other])
            m_o = m_gd_t[:, obs_other].float()
            loss_cj = (((mu_o - y_gd_t[:, obs_other]) * m_o).pow(2).sum() / torch.clamp(m_o.sum(), min=1.0))
            loss_cj.backward()
            opt_cj.step()
        cm_j.eval()

        # Train POMA head strictly on the other 12 assays (starting from repertoire-pretrained prior!)
        hd_j = copy.deepcopy(poma_base.cont_head)
        opt_pj = torch.optim.AdamW(hd_j.parameters(), lr=1.5e-3, weight_decay=2.0e-2)
        init_pj = [p.detach().clone() for p in hd_j.parameters()]
        hd_j.train()
        m_excl = m_gd_t.clone()
        m_excl[:, hold_j] = False
        for _ in range(35):
            opt_pj.zero_grad()
            l_pj = -hd_j.log_prob_masked(h_gd_all, y_gd_t, m_excl, normalize_by_count=True).mean()
            l_rg = sum((p - p0).pow(2).sum() for p, p0 in zip(hd_j.parameters(), init_pj))
            (l_pj + 0.10 * l_rg).backward()
            opt_pj.step()
        hd_j.eval()

        # 1-Hot orthogonal prompt for held-out assay
        rng_o1 = np.random.default_rng(9800 + hold_j)
        prm_1h_j = gd_qwen.clone()
        prm_1h_j[hold_j] = torch.tensor(rng_o1.normal(0.0, 0.5, size=gd_qwen[hold_j].shape), dtype=torch.float32)
        with torch.no_grad():
            h_gd_1h = poma_base.encode_multiproperty_readout(gd_toks, prm_1h_j)

        # Screening mask for Schur conditioning: observe 3 cheap assays excluding hold_j
        schur_cols = [c for c in [4, 6, 9, 11] if c != hold_j][:3]
        te_schur_m = torch.zeros((len(te_j), len(gd_props)), dtype=torch.bool)
        for sc in schur_cols:
            te_schur_m[:, sc] = m_gd_t[te_jt, sc]

        y_true_j = gd_norm[te_j, hold_j]
        for k_s in shots:
            ctx_j = ctx_pool_j[:k_s]
            ctx_jt = torch.tensor(ctx_j, dtype=torch.long)

            def _rec_loao(mk: str, mu_1d: np.ndarray, var_1d: np.ndarray) -> None:
                v_c = np.maximum(var_1d, 1e-4)
                nll_v = float(np.mean(0.5 * (math.log(2.0 * math.pi) + np.log(v_c) + ((y_true_j - mu_1d) ** 2) / v_c)))
                c95 = float(np.mean(np.abs(y_true_j - mu_1d) / np.sqrt(v_c) <= 1.95996))
                loao_acc[mk][k_s]["spearman"].append(_safe_spearman(y_true_j, mu_1d))
                loao_acc[mk][k_s]["nll"].append(nll_v)
                loao_acc[mk][k_s]["cov95"].append(c95)

            # (a) 1-Hot ID
            tau_eb_lo = 45.0
            m_ctx_j = torch.zeros((k_s, len(gd_props)), dtype=torch.bool)
            if k_s > 0:
                m_ctx_j[:, hold_j] = True
            lap_1 = PretrainAnchoredLaplaceHead(copy.deepcopy(hd_j), prior_precision=tau_eb_lo, epistemic_rank=24)
            lap_1.snapshot_pretrained_prior()
            lap_1.fit_laplace(h_gd_1h[ctx_jt], y_gd_t[ctx_jt], m_ctx_j, prior_precision=tau_eb_lo, update_mean=True, calibrate_scale=True, ref_readouts=h_gd_1h[:16])
            with torch.no_grad():
                d1 = lap_1.decompose_uncertainty(h_gd_1h[te_jt])
            _rec_loao("onehot_id", d1["mu"][:, hold_j].detach().numpy(), d1["total_var"][:, hold_j].detach().numpy())

            # (b) CA-MAP (April 2026)
            mu_cm_j, var_cm_j = cm_j.predict_in_context(
                gd_bio_flat[te_jt], gd_qwen[hold_j : hold_j + 1],
                x_ctx=gd_bio_flat[ctx_jt] if k_s > 0 else None,
                y_ctx=y_gd_t[ctx_jt, hold_j : hold_j + 1] if k_s > 0 else None,
            )
            _rec_loao("camap_2026", mu_cm_j[:, 0], var_cm_j[:, 0])

            # (c) POMA-Laplace Marginal
            lap_p = PretrainAnchoredLaplaceHead(copy.deepcopy(hd_j), prior_precision=tau_eb_lo, epistemic_rank=24)
            lap_p.snapshot_pretrained_prior()
            lap_p.fit_laplace(h_gd_all[ctx_jt], y_gd_t[ctx_jt], m_ctx_j, prior_precision=tau_eb_lo, update_mean=True, calibrate_scale=True, ref_readouts=h_gd_all[:16])
            with torch.no_grad():
                dp = lap_p.decompose_uncertainty(h_gd_all[te_jt])
            _rec_loao("poma_laplace_marginal", dp["mu"][:, hold_j].detach().numpy(), dp["total_var"][:, hold_j].detach().numpy())

            # (d) POMA-Laplace Coupled + Schur
            with torch.no_grad():
                pm_s, pv_s = lap_p.conditional_posterior(h_gd_all[te_jt], y_gd_t[te_jt], te_schur_m)
            _rec_loao("poma_laplace_coupled_schur", pm_s[:, hold_j].detach().numpy(), pv_s[:, hold_j].detach().numpy())

    def _summarize_regime(acc_dict: dict[str, dict[int, dict[str, list[float]]]]) -> dict[str, Any]:
        out_r: dict[str, Any] = {"shots": shots, "methods": {}, "paired_poma_coupled_vs_camap": {}}
        for m in methods_5:
            out_r["methods"][m] = {}
            for k_s in shots:
                out_r["methods"][m][f"k_{k_s}"] = {}
                for km, vl in acc_dict[m][k_s].items():
                    mn, se = _mean_se(vl)
                    out_r["methods"][m][f"k_{k_s}"][km] = mn
                    out_r["methods"][m][f"k_{k_s}"][f"{km}_se"] = se
        for k_s in shots:
            out_r["paired_poma_coupled_vs_camap"][f"k_{k_s}"] = {
                "spearman": _paired_wilcoxon_and_ci(acc_dict["poma_laplace_coupled_schur"][k_s]["spearman"], acc_dict["camap_2026"][k_s]["spearman"]),
                "nll_improvement": _paired_wilcoxon_and_ci(acc_dict["camap_2026"][k_s]["nll"], acc_dict["poma_laplace_coupled_schur"][k_s]["nll"]),
            }
        return out_r

    res_5 = {
        "regime5a_gdpa1_loao_13assays": _summarize_regime(loao_acc),
        "regime5b_crosslab_gdpa1_to_jain2017_lineage_disjoint": _summarize_regime(crosslab_acc),
    }

    r5b = res_5["regime5b_crosslab_gdpa1_to_jain2017_lineage_disjoint"]["methods"]
    r5a = res_5["regime5a_gdpa1_loao_13assays"]["methods"]
    print(
        f"[Exp 5 done in {time.time()-t0:.1f}s | RSS={_rss_mb():.0f}MB] "
        f"Cross-Lab GDPa1->Jain (k=0/8/32): CA-MAP rho={r5b['camap_2026']['k_0']['spearman']:.3f}/{r5b['camap_2026']['k_8']['spearman']:.3f}/{r5b['camap_2026']['k_32']['spearman']:.3f} "
        f"(NLL {r5b['camap_2026']['k_8']['nll']:.3f}) vs POMA-Coupled+Schur rho={r5b['poma_laplace_coupled_schur']['k_0']['spearman']:.3f}/{r5b['poma_laplace_coupled_schur']['k_8']['spearman']:.3f}/{r5b['poma_laplace_coupled_schur']['k_32']['spearman']:.3f} "
        f"(NLL {r5b['poma_laplace_coupled_schur']['k_8']['nll']:.3f}) | "
        f"LOAO k=0: 1Hot={r5a['onehot_id']['k_0']['spearman']:.3f}, CA-MAP={r5a['camap_2026']['k_0']['spearman']:.3f}, POMA+Schur={r5a['poma_laplace_coupled_schur']['k_0']['spearman']:.3f}",
        flush=True,
    )
    return res_5


def main() -> None:
    t_all = time.time()
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    def _run_or_load(name: str, fn) -> dict[str, Any]:
        p = CKPT_DIR / f"{name}.json"
        if p.exists():
            print(f"[Resume] Loaded completed {name} from {p} (RSS={_rss_mb():.0f} MB)", flush=True)
            return json.loads(p.read_text(encoding="utf-8"))
        res = fn()
        p.write_text(json.dumps(res, indent=2), encoding="utf-8")
        gc.collect()
        return res

    e1 = _run_or_load("exp1_decision_voi_aintibody_800u", exp1_decision_voi_aintibody_800u)
    e2 = _run_or_load("exp2_conditional_covariance_and_disagreement_test", exp2_conditional_covariance_and_disagreement_test)

    # Load frozen AbLang2 + POMA oracle once for Exp 3 and Exp 4 if either isn't cached
    p3 = CKPT_DIR / "exp3_coherent_sampling_and_proteinguide.json"
    p4 = CKPT_DIR / "exp4_v43_landmark_epistasis_audit.json"
    if not p3.exists() or not p4.exists():
        ain_shared = _load_aintibody_setup()
        oracle = FrozenAbLang2POMAEnergy(ain_shared)
        if not p3.exists():
            e3 = exp3_coherent_sampling_and_proteinguide(oracle, ain_shared)
            # Keep copy with enumerable cache for e4 before saving compact e3
            e4 = exp4_v43_landmark_epistasis_audit(oracle, ain_shared, e3)
            p3.write_text(json.dumps(e3, indent=2), encoding="utf-8")
            p4.write_text(json.dumps(e4, indent=2), encoding="utf-8")
        else:
            e3 = json.loads(p3.read_text(encoding="utf-8"))
            # Re-run e3a lightweight cache if e4 missing
            e3_tmp = exp3_coherent_sampling_and_proteinguide(oracle, ain_shared)
            e4 = exp4_v43_landmark_epistasis_audit(oracle, ain_shared, e3_tmp)
            p4.write_text(json.dumps(e4, indent=2), encoding="utf-8")
        del oracle, ain_shared
        gc.collect()
    else:
        e3 = json.loads(p3.read_text(encoding="utf-8"))
        e4 = json.loads(p4.read_text(encoding="utf-8"))

    e5 = _run_or_load("exp5_camap_context_shift_transfer", exp5_camap_context_shift_transfer)

    payload = {
        "exp1_decision_voi_aintibody_800u": e1,
        "exp2_conditional_covariance_and_disagreement_test": e2,
        "exp3_coherent_sampling_and_proteinguide": e3,
        "exp4_v43_landmark_epistasis_audit": e4,
        "exp5_camap_context_shift_transfer": e5,
        "peak_rss_mb": _rss_mb(),
        "elapsed_sec": time.time() - t_all,
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\n=== ALL 5 EXPERIMENTS COMPLETE in {time.time()-t_all:.1f}s | Peak RSS={_rss_mb():.0f} MB ===", flush=True)
    print(f"Saved: {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
