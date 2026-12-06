#!/usr/bin/env python3
"""Step 4: Comprehensive 5-Seed TDC ADMET Benchmark (22 Endpoints), Distributional Baselines,
Deep Ensembles, Post-Hoc Conformal Calibration, and Coupled Multi-Property Covariance Evaluation.

Produces all quantitative tables for Section 3.2 & Appendix:
- Category-aggregated & per-endpoint official TDC metrics + average model rank (Tables 3 & 4)
- Calibration & proper scoring rules: NLL (z-space & Jacobian-exact raw space), CRPS, 95% Coverage,
  Winkler Interval Score, Quantile ECE, Selective MAE@80%, Variance Scaling & Split Conformal (Table 10)
- Coupled Multi-Property `LowRankMVN` vs Diagonal Gaussian on multi-assay molecules (Energy & Variogram Scores)
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import math
import multiprocessing as mp
import os
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
from sklearn.ensemble import HistGradientBoostingClassifier, HistGradientBoostingRegressor

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import EMBEDDINGS_DIR, PROCESSED_DATA_DIR, RESULTS_DIR, load_config
from poma.data.transforms import CoordinateTransform
from poma.metrics.evaluation import (
    SplitConformalCalibrator,
    VarianceTemperatureScaler,
    compute_binary_metrics,
    compute_gaussian_calibration_metrics,
    compute_regression_point_metrics,
    energy_score_multivariate,
    variogram_score_multivariate,
)
from poma.models.architecture import LatentContrastiveBaseline, NumericTokenBaseline, POMAModel
from poma.models.losses import anchored_output_ranking_loss, generalized_masked_coordinate_loss


HIGHER_IS_BETTER = {
    "mae": False,
    "rmse": False,
    "spearman": True,
    "roc-auc": True,
    "pr-auc": True,
}


def whiten_prompt_subspace(prm_emb: np.ndarray, reg: float = 1e-2) -> np.ndarray:
    """Subspace ZCA whitening of task prompt embeddings (purely unsupervised on prompt text)."""
    mean = prm_emb.mean(axis=0, keepdims=True)
    centered = prm_emb - mean
    u, s, vt = np.linalg.svd(centered, full_matrices=False)
    scale = 1.0 / np.sqrt((s ** 2) / max(len(prm_emb), 1) + reg)
    whitened = (u * (s * scale)[None, :]) @ vt
    return whitened.astype(np.float32)


def compute_within_endpoint_ranking_loss(
    log_q_matrix: torch.Tensor,
    temperature: float = 0.20,
) -> torch.Tensor:
    """Symmetric anchored output-likelihood ranking on an (M x M) compatibility matrix
    where entry (i, j) = log q_theta(v_j | P_e, X_i) for M examples of the SAME endpoint e.

    - Row-wise InfoNCE: anchors (X_i, P_e) and contrasts true value v_i against empirical marginal {v_j}.
    - Col-wise InfoNCE: anchors (v_j, P_e) and contrasts true molecule X_j against candidate molecules {X_i}
      (does NOT cancel heteroscedastic variance log sigma^2(X_i), directly aligning candidate ranking!).
    """
    loss_val_given_obj = anchored_output_ranking_loss(log_q_matrix, temperature=temperature)
    loss_obj_given_val = anchored_output_ranking_loss(log_q_matrix.T, temperature=temperature)
    return 0.5 * (loss_val_given_obj + loss_obj_given_val)


def build_endpoint_pools(
    ep_ids: list[str],
    ep_tables: dict[str, pd.DataFrame],
    admet_cfg: dict[str, Any],
    smi_to_idx: dict[str, int],
    seed: int,
) -> tuple[dict[str, dict[str, Any]], dict[str, CoordinateTransform]]:
    """Prepare train/val/test index & target tensors per endpoint for a given scaffold seed."""
    split_col = f"split_seed{seed}"
    pools: dict[str, dict[str, Any]] = {}
    transforms: dict[str, CoordinateTransform] = {}

    for ep_idx, ep_id in enumerate(ep_ids):
        meta = admet_cfg[ep_id]
        df = ep_tables[ep_id]
        df = df[df["canonical_smiles"].isin(smi_to_idx)].reset_index(drop=True)
        is_reg = meta["task_type"] == "regression"

        tr_df = df[df[split_col] == "train"]
        va_df = df[df[split_col] == "val"]
        te_df = df[df["official_split"] == "test"]

        y_tr_raw = tr_df["Y"].to_numpy(dtype=np.float64)
        y_va_raw = va_df["Y"].to_numpy(dtype=np.float64)
        y_te_raw = te_df["Y"].to_numpy(dtype=np.float64)

        if is_reg:
            pref_tf = meta.get("preferred_transform")
            if not pref_tf:
                # Use empirically audited canonical transform (`logit` for PPBR, `yeo_johnson` for others)
                pref_tf = "logit" if ep_id == "ppbr_az" else "yeo_johnson"
            bounds = meta.get("bounds")
            tf = CoordinateTransform(
                pref_tf,
                lower_bound=float(bounds[0]) if (bounds and bounds[0] is not None) else 0.0,
                upper_bound=float(bounds[1]) if (bounds and len(bounds) > 1 and bounds[1] is not None) else 100.0,
            ).fit(y_tr_raw)
            transforms[ep_id] = tf
            y_tr_norm = tf.transform(y_tr_raw)
            y_va_norm = tf.transform(y_va_raw)
            y_te_norm = tf.transform(y_te_raw)
            jac_te = tf.log_abs_det_jacobian(y_te_raw)
        else:
            y_tr_norm, y_va_norm, y_te_norm = y_tr_raw, y_va_raw, y_te_raw
            jac_te = np.zeros_like(y_te_raw)

        pools[ep_id] = {
            "ep_idx": ep_idx,
            "is_reg": is_reg,
            "metric": meta["metric"],
            "category": meta["category"],
            "tr_mol": np.array([smi_to_idx[s] for s in tr_df["canonical_smiles"]], dtype=np.int64),
            "va_mol": np.array([smi_to_idx[s] for s in va_df["canonical_smiles"]], dtype=np.int64),
            "te_mol": np.array([smi_to_idx[s] for s in te_df["canonical_smiles"]], dtype=np.int64),
            "y_tr": y_tr_norm.astype(np.float32),
            "y_va": y_va_norm.astype(np.float32),
            "y_te": y_te_norm.astype(np.float32),
            "y_va_raw": y_va_raw,
            "y_te_raw": y_te_raw,
            "jac_te": jac_te,
        }

    return pools, transforms


def train_and_eval_neural_variant(
    variant: str,
    pools: dict[str, dict[str, Any]],
    transforms: dict[str, CoordinateTransform],
    ep_ids: list[str],
    bio_emb: np.ndarray,
    prompt_emb: np.ndarray,
    seed: int,
    steps: int = 1200,
    m_per_ep: int = 32,
    eps_per_step: int = 8,
    lr: float = 1.3e-3,
    device: str = "cpu",
) -> tuple[dict[str, float], list[dict[str, float]], list[dict[str, float]]]:
    """Train a joint multi-endpoint model with temperature-balanced endpoint sampling and evaluate on test."""
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)

    bio_bank = torch.tensor(bio_emb, dtype=torch.float32, device=device)
    prm_whitened = whiten_prompt_subspace(prompt_emb) if variant != "llm_only" else prompt_emb.astype(np.float32)
    prm_bank = torch.tensor(prm_whitened, dtype=torch.float32, device=device)
    bio_dim, prm_dim = bio_bank.shape[1], prm_bank.shape[1]
    unique_tr_mols = np.unique(np.concatenate([pools[e]["tr_mol"] for e in ep_ids]))

    if variant == "latent_contrastive":
        model: nn.Module = LatentContrastiveBaseline(bio_dim=bio_dim, prompt_dim=prm_dim, proj_dim=256).to(device)
        model.bio_std.fit_tensor(bio_bank[unique_tr_mols], freeze=True)
        model.prm_std.fit_tensor(prm_bank, freeze=True)
    elif variant in ("numeric_text_llm", "regress_dont_guess"):
        model = NumericTokenBaseline(bio_dim=bio_dim, prompt_dim=prm_dim, hidden_dim=256).to(device)
        model.contextualizer.bio_std.fit_tensor(bio_bank[unique_tr_mols], freeze=True)
        model.contextualizer.prompt_std.fit_tensor(prm_bank, freeze=True)
    else:
        fam_map = {
            "regression_head": "mse",
            "chemberta_mtr": "mse",
            "mse_language": "mse",
            "gaussian_head_only": "gaussian",
            "llm_only": "gaussian",
            "poma_mlm": "gaussian",
            "poma_rank": "gaussian",
            "poma_rank_roberta": "gaussian",
            "poma_rank_hybrid": "gaussian",
            "poma_student_t": "student_t",
            "poma_gmm": "gmm",
            "poma_quantile_crps": "quantile_crps",
            "ensemble_member": "gaussian",
        }
        use_lang = variant not in ("regression_head", "chemberta_mtr", "gaussian_head_only")
        ablate_bio = variant == "llm_only"
        model = POMAModel(
            bio_dim=bio_dim,
            prompt_dim=prm_dim,
            hidden_dim=256,
            continuous_family=fam_map[variant],
            num_endpoints_for_id_ablation=len(ep_ids) + 4,
            use_language=use_lang,
            ablate_bio=ablate_bio,
            dropout=0.10,
        ).to(device)
        model.contextualizer.bio_std.fit_tensor(bio_bank[unique_tr_mols], freeze=True)
        if use_lang and isinstance(model.contextualizer.prompt_std, nn.Module) and hasattr(model.contextualizer.prompt_std, "fit_tensor"):
            model.contextualizer.prompt_std.fit_tensor(prm_bank, freeze=True)

    wd = 6e-4 if bio_dim > 2000 else 2e-4
    optimizer = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=wd)
    scheduler = torch.optim.lr_scheduler.CosineAnnealingLR(optimizer, T_max=steps, eta_min=lr * 0.05)

    # Temperature-balanced endpoint sampling weights proportional to N_e^0.5
    ep_weights = np.array([math.sqrt(len(pools[e]["tr_mol"])) for e in ep_ids], dtype=np.float64)
    ep_weights /= ep_weights.sum()

    use_ranking = variant in ("poma_rank", "poma_rank_roberta", "poma_rank_hybrid", "poma_student_t", "poma_gmm")
    best_va_loss = float("inf")
    best_state: dict[str, torch.Tensor] | None = None

    for step_idx in range(1, steps + 1):
        model.train()
        chosen_eps = rng.choice(len(ep_ids), size=eps_per_step, replace=False, p=ep_weights)
        optimizer.zero_grad()
        step_loss = torch.zeros((), device=device)

        if isinstance(model, (LatentContrastiveBaseline, NumericTokenBaseline)):
            for e_i in chosen_eps:
                p_info = pools[ep_ids[e_i]]
                n_tr = len(p_info["tr_mol"])
                sel = rng.choice(n_tr, size=min(m_per_ep, n_tr), replace=False)
                b_mol = torch.tensor(p_info["tr_mol"][sel], dtype=torch.long, device=device)
                b_y = torch.tensor(p_info["y_tr"][sel], dtype=torch.float32, device=device)
                b_bio = bio_bank[b_mol]
                b_prm = prm_bank[e_i].unsqueeze(0).expand(len(b_mol), -1)
                if isinstance(model, LatentContrastiveBaseline):
                    z_bio = F.normalize(model.bio_encoder(model.bio_std(b_bio)), dim=-1)
                    z_prop = F.normalize(model.prop_encoder(torch.cat([model.prm_std(b_prm), b_y.unsqueeze(-1)], dim=-1)), dim=-1)
                    scale = torch.clamp(model.logit_scale.exp(), max=50.0)
                    logits = scale * (z_bio @ z_prop.T)
                    loss_e = 0.5 * (
                        F.cross_entropy(logits, torch.arange(len(b_mol), device=device))
                        + F.cross_entropy(logits.T, torch.arange(len(b_mol), device=device))
                    )
                else:
                    w_wt = 0.6 if variant == "regress_dont_guess" else 0.0
                    loss_e = model.loss(b_bio, b_prm, b_y, wasserstein_weight=w_wt)
                step_loss = step_loss + loss_e / eps_per_step
        else:
            mol_chunks, y_chunks, ep_chunks, wrong_ep_chunks, slices = [], [], [], [], []
            offset = 0
            for e_i in chosen_eps:
                p_info = pools[ep_ids[e_i]]
                n_tr = len(p_info["tr_mol"])
                sel = rng.choice(n_tr, size=min(m_per_ep, n_tr), replace=False)
                b_len = len(sel)
                mol_chunks.append(p_info["tr_mol"][sel])
                y_chunks.append(p_info["y_tr"][sel])
                ep_chunks.append(np.full(b_len, e_i, dtype=np.int64))
                wrong_e = int((e_i + rng.integers(1, len(ep_ids))) % len(ep_ids))
                wrong_ep_chunks.append(np.full(b_len, wrong_e, dtype=np.int64))
                slices.append((e_i, p_info["is_reg"], offset, offset + b_len))
                offset += b_len

            cat_mol = torch.tensor(np.concatenate(mol_chunks), dtype=torch.long, device=device)
            cat_y = torch.tensor(np.concatenate(y_chunks), dtype=torch.float32, device=device)
            cat_ep = torch.tensor(np.concatenate(ep_chunks), dtype=torch.long, device=device)
            cat_bio = bio_bank[cat_mol]
            cat_prm = prm_bank[cat_ep] if model.use_language else None
            h_all = model.encode_readout(cat_bio, prompt_states=cat_prm, endpoint_ids=cat_ep)
            h_wrong_all = None
            if use_ranking and model.use_language:
                cat_wrong_ep = torch.tensor(np.concatenate(wrong_ep_chunks), dtype=torch.long, device=device)
                h_wrong_all = model.encode_readout(cat_bio, prompt_states=prm_bank[cat_wrong_ep])

            for e_i, is_reg, st, en in slices:
                h = h_all[st:en]
                b_y = cat_y[st:en]
                b_len = en - st
                if is_reg:
                    if model.continuous_family == "mse":
                        loss_e = F.mse_loss(model.cont_head(h), b_y)
                    elif model.continuous_family == "quantile_crps":
                        loss_e = model.cont_head.crps_loss(h, b_y).mean()
                    else:
                        lp = model.cont_head.log_prob(h, b_y)
                        if model.continuous_family == "gaussian":
                            _, v_cur = model.cont_head(h)
                            w_beta = torch.clamp(v_cur.detach().sqrt(), min=0.40, max=1.60)
                            loss_e = (-lp * w_beta).mean()
                        else:
                            loss_e = generalized_masked_coordinate_loss(lp)
                        if use_ranking and b_len >= 6:
                            p_vec_e = prm_bank[e_i] if model.use_language else None
                            loss_e = loss_e + 0.25 * model.pmi_ranking_loss(
                                h, b_y, prompt_vec=p_vec_e, temperature=0.65
                            )
                            if h_wrong_all is not None:
                                lp_wrong = model.cont_head.ranking_log_prob(h_wrong_all[st:en], b_y)
                                lp_right = model.cont_head.ranking_log_prob(h, b_y)
                                loss_e = loss_e + 0.05 * F.softplus((lp_wrong - lp_right) / 0.65).mean()
                else:
                    lp_c = model.binary_head.log_prob(h, b_y)
                    loss_e = generalized_masked_coordinate_loss(lp_c)
                    if use_ranking and (b_y > 0.5).any() and (b_y < 0.5).any():
                        logits_b = model.binary_head(h)
                        log_odds = logits_b[:, 1] - logits_b[:, 0]
                        pos_lo = log_odds[b_y > 0.5].unsqueeze(1)
                        neg_lo = log_odds[b_y < 0.5].unsqueeze(0)
                        loss_e = loss_e + 0.30 * F.softplus(-(pos_lo - neg_lo) / 0.60).mean()

                step_loss = step_loss + loss_e / eps_per_step

        step_loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
        optimizer.step()
        scheduler.step()

        # Fair bounded-metric validation checkpointing on scaffold validation split (`va_mol`)
        if not isinstance(model, (LatentContrastiveBaseline, NumericTokenBaseline)) and (
            step_idx in (int(steps * 0.78), int(steps * 0.90), steps)
        ):
            model.eval()
            va_losses = []
            with torch.inference_mode():
                for e_i, ep_id in enumerate(ep_ids):
                    p_info = pools[ep_id]
                    va_mol = torch.tensor(p_info["va_mol"][:256], dtype=torch.long, device=device)
                    va_y = torch.tensor(p_info["y_va"][:256], dtype=torch.float32, device=device)
                    h_v = model.encode_readout(
                        bio_bank[va_mol],
                        prompt_states=prm_bank[e_i].unsqueeze(0).expand(len(va_mol), -1) if model.use_language else None,
                        endpoint_ids=torch.full_like(va_mol, e_i),
                    )
                    if p_info["is_reg"]:
                        if model.continuous_family == "mse":
                            mv = model.cont_head(h_v)
                        elif model.continuous_family == "quantile_crps":
                            qv = model.cont_head(h_v)
                            mv = qv[:, qv.shape[1] // 2]
                        elif model.continuous_family == "student_t":
                            _, mv, _ = model.cont_head(h_v)
                        elif model.continuous_family == "gmm":
                            mv, _ = model.cont_head.mean_and_var(h_v)
                        else:
                            mv, _ = model.cont_head(h_v)
                        va_losses.append(float(F.l1_loss(mv, va_y).item()))
                    else:
                        va_losses.append(float(-model.binary_head.log_prob(h_v, va_y).mean().item()))
            mean_va = float(np.mean(va_losses))
            if mean_va < best_va_loss:
                best_va_loss = mean_va
                best_state = {k: v.detach().clone() for k, v in model.state_dict().items()}

    if best_state is not None:
        model.load_state_dict(best_state)

    # Evaluation across all 22 held-out scaffold test sets + validation calibration wrappers
    model.eval()
    ep_metrics: dict[str, float] = {}
    cal_raw_rows: list[dict[str, float]] = []
    cal_conformal_rows: list[dict[str, float]] = []

    with torch.inference_mode():
        for e_i, ep_id in enumerate(ep_ids):
            p_info = pools[ep_id]
            is_reg = p_info["is_reg"]
            te_mol = torch.tensor(p_info["te_mol"], dtype=torch.long, device=device)
            va_mol = torch.tensor(p_info["va_mol"], dtype=torch.long, device=device)
            b_te = bio_bank[te_mol]
            b_va = bio_bank[va_mol]
            p_te = prm_bank[e_i].unsqueeze(0).expand(len(te_mol), -1)
            p_va = prm_bank[e_i].unsqueeze(0).expand(len(va_mol), -1)
            id_te = torch.full_like(te_mol, e_i)
            id_va = torch.full_like(va_mol, e_i)

            if isinstance(model, LatentContrastiveBaseline):
                grid = torch.linspace(-3.5, 3.5, 141, device=device) if is_reg else torch.tensor([0.0, 1.0], device=device)
                sims = torch.stack(
                    [model.similarity(b_te, p_te, torch.full((len(te_mol),), float(g), device=device)) for g in grid],
                    dim=-1,
                )
                probs = torch.softmax(sims, dim=-1)
                if is_reg:
                    pred_z = (probs * grid.unsqueeze(0)).sum(dim=-1).cpu().numpy()
                    pred_raw = transforms[ep_id].inverse_transform(pred_z)
                    ep_metrics[ep_id] = compute_regression_point_metrics(p_info["y_te_raw"], pred_raw)[p_info["metric"]]
                else:
                    ep_metrics[ep_id] = compute_binary_metrics(p_info["y_te_raw"], probs[:, 1].cpu().numpy())[p_info["metric"]]

            elif isinstance(model, NumericTokenBaseline):
                mu_z, std_z = model.predict_mean_and_std(b_te, p_te)
                mu_np, std_np = mu_z.cpu().numpy(), std_z.cpu().numpy()
                if is_reg:
                    pred_raw = transforms[ep_id].inverse_transform(mu_np)
                    ep_metrics[ep_id] = compute_regression_point_metrics(p_info["y_te_raw"], pred_raw)[p_info["metric"]]
                    cal_raw_rows.append(compute_gaussian_calibration_metrics(p_info["y_te"], mu_np, std_np))
                else:
                    ep_metrics[ep_id] = compute_binary_metrics(p_info["y_te_raw"], np.clip(mu_np, 1e-5, 1.0 - 1e-5))[p_info["metric"]]

            else:
                h_te = model.encode_readout(b_te, prompt_states=p_te, endpoint_ids=id_te)
                h_va = model.encode_readout(b_va, prompt_states=p_va, endpoint_ids=id_va)

                if is_reg:
                    if model.continuous_family == "mse":
                        mu_np = model.cont_head(h_te).cpu().numpy()
                        std_np = None
                        mu_va_np, std_va_np = None, None
                    elif model.continuous_family == "quantile_crps":
                        q_te = model.cont_head(h_te).cpu().numpy()
                        q_va = model.cont_head(h_va).cpu().numpy()
                        mu_np = q_te[:, q_te.shape[1] // 2]
                        std_np = np.maximum((q_te[:, -2] - q_te[:, 1]) / 3.29, 1e-3)
                        mu_va_np = q_va[:, q_va.shape[1] // 2]
                        std_va_np = np.maximum((q_va[:, -2] - q_va[:, 1]) / 3.29, 1e-3)
                    elif model.continuous_family == "student_t":
                        df_t, loc_t, sc_t = model.cont_head(h_te)
                        df_v, loc_v, sc_v = model.cont_head(h_va)
                        mu_np = loc_t.cpu().numpy()
                        std_np = (sc_t * torch.sqrt(df_t / (df_t - 2.0))).cpu().numpy()
                        mu_va_np = loc_v.cpu().numpy()
                        std_va_np = (sc_v * torch.sqrt(df_v / (df_v - 2.0))).cpu().numpy()
                    elif model.continuous_family == "gmm":
                        m_t, v_t = model.cont_head.mean_and_var(h_te)
                        m_v, v_v = model.cont_head.mean_and_var(h_va)
                        mu_np, std_np = m_t.cpu().numpy(), torch.sqrt(v_t).cpu().numpy()
                        mu_va_np, std_va_np = m_v.cpu().numpy(), torch.sqrt(v_v).cpu().numpy()
                    else:
                        m_t, v_t = model.cont_head(h_te)
                        m_v, v_v = model.cont_head(h_va)
                        mu_np, std_np = m_t.cpu().numpy(), torch.sqrt(v_t).cpu().numpy()
                        mu_va_np, std_va_np = m_v.cpu().numpy(), torch.sqrt(v_v).cpu().numpy()

                    pred_raw = transforms[ep_id].inverse_transform(mu_np)
                    ep_metrics[ep_id] = compute_regression_point_metrics(p_info["y_te_raw"], pred_raw)[p_info["metric"]]

                    if std_np is not None and mu_va_np is not None and std_va_np is not None:
                        vt_scaler = VarianceTemperatureScaler().fit(p_info["y_va"], mu_va_np, std_va_np)
                        std_scaled = vt_scaler.calibrate_std(std_np)
                        cal = compute_gaussian_calibration_metrics(p_info["y_te"], mu_np, std_scaled)
                        cal["raw_space_nll"] = float(cal["nll"] - np.mean(p_info["jac_te"]))
                        cal["intrinsic_nll"] = float(compute_gaussian_calibration_metrics(p_info["y_te"], mu_np, std_np)["nll"])
                        cal_raw_rows.append(cal)

                        conformal = SplitConformalCalibrator(alpha=0.05).fit(p_info["y_va"], mu_va_np, std_va_np)
                        lo_c, hi_c = conformal.predict_interval(mu_np, std_np)
                        cal_sc = dict(cal)
                        cal_sc["conformal_coverage_95"] = float(np.mean((p_info["y_te"] >= lo_c) & (p_info["y_te"] <= hi_c)))
                        cal_sc["conformal_width_95"] = float(np.mean(hi_c - lo_c))
                        cal_conformal_rows.append(cal_sc)
                else:
                    prob_pos = model.binary_head.prob_positive(h_te).cpu().numpy()
                    ep_metrics[ep_id] = compute_binary_metrics(p_info["y_te_raw"], prob_pos)[p_info["metric"]]

    return ep_metrics, cal_raw_rows, cal_conformal_rows


def eval_deep_ensemble_5x(
    pools: dict[str, dict[str, Any]],
    transforms: dict[str, CoordinateTransform],
    ep_ids: list[str],
    bio_emb: np.ndarray,
    prompt_emb: np.ndarray,
    base_seed: int,
    steps: int = 700,
    device: str = "cpu",
) -> tuple[dict[str, float], list[dict[str, float]]]:
    """Train a 5-member heteroscedastic Gaussian ensemble (Lakshminarayanan et al. NeurIPS 2017)."""
    bio_bank = torch.tensor(bio_emb, dtype=torch.float32, device=device)
    prm_bank = torch.tensor(prompt_emb, dtype=torch.float32, device=device)
    members: list[POMAModel] = []

    ep_weights = np.array([math.sqrt(len(pools[e]["tr_mol"])) for e in ep_ids], dtype=np.float64)
    ep_weights /= ep_weights.sum()

    for m_idx in range(5):
        m_seed = base_seed * 100 + m_idx
        torch.manual_seed(m_seed)
        rng = np.random.default_rng(m_seed)
        net = POMAModel(
            bio_dim=bio_bank.shape[1],
            prompt_dim=prm_bank.shape[1],
            hidden_dim=256,
            continuous_family="gaussian",
            num_endpoints_for_id_ablation=len(ep_ids) + 4,
            use_language=False,
        ).to(device)
        opt = torch.optim.AdamW(net.parameters(), lr=1.2e-3, weight_decay=2e-4)
        net.train()
        for _ in range(steps):
            chosen_eps = rng.choice(len(ep_ids), size=8, replace=False, p=ep_weights)
            opt.zero_grad()
            mol_chunks, y_chunks, ep_chunks, slices = [], [], [], []
            off = 0
            for e_i in chosen_eps:
                p_info = pools[ep_ids[e_i]]
                sel = rng.choice(len(p_info["tr_mol"]), size=min(24, len(p_info["tr_mol"])), replace=False)
                mol_chunks.append(p_info["tr_mol"][sel])
                y_chunks.append(p_info["y_tr"][sel])
                ep_chunks.append(np.full(len(sel), e_i, dtype=np.int64))
                slices.append((p_info["is_reg"], off, off + len(sel)))
                off += len(sel)
            cat_mol = torch.tensor(np.concatenate(mol_chunks), dtype=torch.long, device=device)
            cat_y = torch.tensor(np.concatenate(y_chunks), dtype=torch.float32, device=device)
            cat_ep = torch.tensor(np.concatenate(ep_chunks), dtype=torch.long, device=device)
            h_all = net.encode_readout(bio_bank[cat_mol], endpoint_ids=cat_ep)
            loss = torch.zeros((), device=device)
            for is_reg, st, en in slices:
                if is_reg:
                    loss = loss + generalized_masked_coordinate_loss(net.cont_head.log_prob(h_all[st:en], cat_y[st:en])) / 8.0
                else:
                    loss = loss + generalized_masked_coordinate_loss(net.binary_head.log_prob(h_all[st:en], cat_y[st:en])) / 8.0
            loss.backward()
            opt.step()
        members.append(net.eval())

    ep_metrics: dict[str, float] = {}
    cal_rows: list[dict[str, float]] = []
    with torch.inference_mode():
        for e_i, ep_id in enumerate(ep_ids):
            p_info = pools[ep_id]
            te_mol = torch.tensor(p_info["te_mol"], dtype=torch.long, device=device)
            id_te = torch.full_like(te_mol, e_i)
            b_te = bio_bank[te_mol]
            if p_info["is_reg"]:
                mus, vars_ = [], []
                for net in members:
                    m_t, v_t = net.cont_head(net.encode_readout(b_te, endpoint_ids=id_te))
                    mus.append(m_t.cpu().numpy())
                    vars_.append(v_t.cpu().numpy())
                mus_arr = np.stack(mus, axis=0)
                vars_arr = np.stack(vars_, axis=0)
                ens_mu = mus_arr.mean(axis=0)
                # Law of total variance: E[sigma^2] + Var[mu]
                ens_var = vars_arr.mean(axis=0) + mus_arr.var(axis=0)
                ens_std = np.sqrt(np.maximum(ens_var, 1e-6))
                pred_raw = transforms[ep_id].inverse_transform(ens_mu)
                ep_metrics[ep_id] = compute_regression_point_metrics(p_info["y_te_raw"], pred_raw)[p_info["metric"]]
                cal_rows.append(compute_gaussian_calibration_metrics(p_info["y_te"], ens_mu, ens_std))
            else:
                probs = np.mean(
                    [net.binary_head.prob_positive(net.encode_readout(b_te, endpoint_ids=id_te)).cpu().numpy() for net in members],
                    axis=0,
                )
                ep_metrics[ep_id] = compute_binary_metrics(p_info["y_te_raw"], probs)[p_info["metric"]]

    return ep_metrics, cal_rows


def eval_morgan_gbdt_baseline(
    pools: dict[str, dict[str, Any]],
    transforms: dict[str, CoordinateTransform],
    ep_ids: list[str],
    morgan_2d: np.ndarray,
    seed: int,
) -> dict[str, float]:
    """Strong TDC leaderboard-style Morgan ECFP4 + RDKit 2D Gradient Boosted Trees baseline."""
    ep_metrics: dict[str, float] = {}
    for ep_id in ep_ids:
        p_info = pools[ep_id]
        x_tr = morgan_2d[p_info["tr_mol"]]
        x_te = morgan_2d[p_info["te_mol"]]
        if p_info["is_reg"]:
            reg = HistGradientBoostingRegressor(max_iter=200, max_depth=8, random_state=seed)
            reg.fit(x_tr, p_info["y_tr"])
            pred_z = reg.predict(x_te)
            pred_raw = transforms[ep_id].inverse_transform(pred_z)
            ep_metrics[ep_id] = compute_regression_point_metrics(p_info["y_te_raw"], pred_raw)[p_info["metric"]]
        else:
            clf = HistGradientBoostingClassifier(max_iter=200, max_depth=8, random_state=seed)
            clf.fit(x_tr, p_info["y_tr"].astype(np.int64))
            prob = clf.predict_proba(x_te)[:, 1]
            ep_metrics[ep_id] = compute_binary_metrics(p_info["y_te_raw"], prob)[p_info["metric"]]
    return ep_metrics


def eval_coupled_multiproperty_compounds(
    bio_emb: np.ndarray,
    smi_to_idx: dict[str, int],
    device: str = "cpu",
) -> dict[str, Any]:
    """Compare Coupled `LowRankMVN` vs Independent `POMA-MLM` on coupled small-molecule properties
    (`AqSolDB`, `cLogP`, `TPSA`, `QED`, `MW`) using Energy Score, Variogram Score, and Joint NLL."""
    df = pd.read_csv(PROCESSED_DATA_DIR / "tdc_admet" / "admet_multiproperty_matrix.csv")
    cols = ["solubility_aqsoldb", "physchem_clogp", "physchem_tpsa", "physchem_qed", "physchem_mw"]
    aq_split = pd.read_csv(PROCESSED_DATA_DIR / "tdc_admet" / "solubility_aqsoldb.csv")[["canonical_smiles", "official_split"]].drop_duplicates("canonical_smiles")
    sub = df[df["canonical_smiles"].isin(smi_to_idx) & df["solubility_aqsoldb"].notna()].merge(aq_split, on="canonical_smiles", how="inner").reset_index(drop=True)

    rng = np.random.default_rng(42)
    tr_idx = np.where(sub["official_split"] != "test")[0]
    te_idx = np.where(sub["official_split"] == "test")[0]

    raw = sub[cols].to_numpy(dtype=np.float64)
    norm = np.zeros_like(raw)
    for j in range(len(cols)):
        tf = CoordinateTransform("yeo_johnson").fit(raw[tr_idx, j])
        norm[:, j] = tf.transform(raw[:, j])

    mol_indices = np.array([smi_to_idx[s] for s in sub["canonical_smiles"]], dtype=np.int64)
    x_tr = torch.tensor(bio_emb[mol_indices[tr_idx]], dtype=torch.float32, device=device)
    y_tr = torch.tensor(norm[tr_idx], dtype=torch.float32, device=device)
    x_te = torch.tensor(bio_emb[mol_indices[te_idx]], dtype=torch.float32, device=device)
    y_te_np = norm[te_idx]
    y_te_t = torch.tensor(y_te_np, dtype=torch.float32, device=device)

    torch.manual_seed(42)
    prm_dummy = torch.eye(len(cols), 64, device=device)

    res: dict[str, Any] = {}
    for name, fam in [("independent_gaussian", "gaussian"), ("coupled_lowrank_mvn", "low_rank_mvn")]:
        torch.manual_seed(42)
        model = POMAModel(bio_dim=x_tr.shape[1], prompt_dim=64, hidden_dim=192, continuous_family=fam, covariance_rank=5).to(device)
        model.contextualizer.bio_std.fit_tensor(x_tr, freeze=True)
        model.contextualizer.prompt_std.fit_tensor(prm_dummy, freeze=True)
        opt = torch.optim.AdamW(model.parameters(), lr=1.5e-3, weight_decay=1e-4)
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=360, eta_min=1e-4)
        model.train()
        for _ in range(360):
            sel = torch.randint(0, len(x_tr), (256,), device=device)
            opt.zero_grad()
            h_mp = model.encode_multiproperty_readout(x_tr[sel], prm_dummy)
            if fam == "low_rank_mvn":
                lp = model.cont_head.log_prob_masked(h_mp, y_tr[sel], normalize_by_count=True)
                loss = generalized_masked_coordinate_loss(lp)
            else:
                lp = model.cont_head.log_prob(h_mp, y_tr[sel])
                loss = generalized_masked_coordinate_loss(lp)
            loss.backward()
            opt.step()
            sched.step()

        model.eval()
        with torch.inference_mode():
            h_te = model.encode_multiproperty_readout(x_te, prm_dummy)
            if fam == "low_rank_mvn":
                joint_nll = float(-model.cont_head.log_prob_masked(h_te, y_te_t, normalize_by_count=False).mean().item())
                mu_all, cov_all = model.cont_head.full_covariance(h_te)
                mvn = torch.distributions.MultivariateNormal(mu_all, covariance_matrix=cov_all)
                draws = mvn.sample((64,)).permute(1, 0, 2).cpu().numpy()
            else:
                mu_all, var_all = model.cont_head(h_te)
                joint_nll = float(-model.cont_head.log_prob(h_te, y_te_t).sum(dim=-1).mean().item())
                draws = (
                    mu_all.cpu().numpy()[:, None, :]
                    + np.sqrt(var_all.cpu().numpy())[:, None, :] * rng.normal(size=(len(x_te), 64, len(cols)))
                )

            res[name] = {
                "joint_5prop_nll": joint_nll,
                "energy_score": energy_score_multivariate(y_te_np, draws),
                "variogram_score": variogram_score_multivariate(y_te_np, draws),
            }
    return res


_G_STATE: dict[str, Any] = {}


def _run_admet_worker(job: tuple[str, int, int, str]) -> tuple[str, int, dict[str, float], list[dict[str, float]], list[dict[str, float]]]:
    torch.set_num_threads(1)
    kind, seed, steps, device = job
    pools = _G_STATE["pools_by_seed"][seed]
    transforms = _G_STATE["transforms_by_seed"][seed]
    ep_ids = _G_STATE["ep_ids"]

    if kind == "tdc_morgan_gbdt":
        res = eval_morgan_gbdt_baseline(pools, transforms, ep_ids, _G_STATE["morgan_2d"], seed=seed)
        return kind, seed, res, [], []
    if kind == "deep_ensemble_5x":
        res, cal_r = eval_deep_ensemble_5x(
            pools, transforms, ep_ids, _G_STATE["sf_emb"], _G_STATE["qwen_prm"], base_seed=seed, steps=min(steps, 650), device=device
        )
        return kind, seed, res, cal_r, []

    b_key, p_key = _G_STATE["variant_inputs"][kind]
    ep_res, cal_r, cal_c = train_and_eval_neural_variant(
        variant=kind,
        pools=pools,
        transforms=transforms,
        ep_ids=ep_ids,
        bio_emb=_G_STATE[b_key],
        prompt_emb=_G_STATE[p_key],
        seed=seed,
        steps=steps,
        device=device,
    )
    return kind, seed, ep_res, cal_r, cal_c


def main() -> None:
    parser = argparse.ArgumentParser(description="Run full 5-seed POMA TDC ADMET benchmark.")
    parser.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3, 4, 5])
    parser.add_argument("--steps", type=int, default=1200)
    parser.add_argument("--workers", type=int, default=16)
    parser.add_argument("--device", default="cpu")
    args = parser.parse_args()

    cfg = load_config()
    admet_cfg = cfg["tdc_admet"]["endpoints"]

    sf_npz = np.load(EMBEDDINGS_DIR / "admet_selformer_embeddings.npz", allow_pickle=True)
    cb_npz = np.load(EMBEDDINGS_DIR / "admet_chemberta_embeddings.npz", allow_pickle=True)
    prm_npz = np.load(EMBEDDINGS_DIR / "admet_prompt_embeddings_full.npz", allow_pickle=True)

    smi_to_idx = {str(s): i for i, s in enumerate(sf_npz["canonical_smiles"])}
    ep_ids = [str(e) for e in prm_npz["endpoint_ids"]]

    sf_emb = sf_npz["embeddings"]
    morgan_2d = sf_npz["morgan_2d"]
    hybrid_emb = np.concatenate([sf_emb, morgan_2d], axis=1)
    cb_emb = cb_npz["embeddings"]

    qwen_prm = prm_npz["standard"]
    roberta_prm = prm_npz["roberta_standard"]

    ep_tables = {
        ep_id: pd.read_csv(PROCESSED_DATA_DIR / "tdc_admet" / f"{ep_id}.csv")
        for ep_id in ep_ids
    }

    variant_inputs = {
        "regression_head": ("sf_emb", "qwen_prm"),
        "gaussian_head_only": ("sf_emb", "qwen_prm"),
        "mse_language": ("sf_emb", "qwen_prm"),
        "numeric_text_llm": ("sf_emb", "qwen_prm"),
        "regress_dont_guess": ("sf_emb", "qwen_prm"),
        "llm_only": ("sf_emb", "qwen_prm"),
        "latent_contrastive": ("sf_emb", "qwen_prm"),
        "chemberta_mtr": ("cb_emb", "qwen_prm"),
        "poma_quantile_crps": ("sf_emb", "qwen_prm"),
        "poma_student_t": ("sf_emb", "qwen_prm"),
        "poma_gmm": ("sf_emb", "qwen_prm"),
        "poma_mlm": ("sf_emb", "qwen_prm"),
        "poma_rank_roberta": ("sf_emb", "roberta_prm"),
        "poma_rank": ("sf_emb", "qwen_prm"),
        "poma_rank_hybrid": ("hybrid_emb", "qwen_prm"),
    }

    pools_by_seed, transforms_by_seed = {}, {}
    for seed in args.seeds:
        p_s, t_s = build_endpoint_pools(ep_ids, ep_tables, admet_cfg, smi_to_idx, seed)
        pools_by_seed[seed] = p_s
        transforms_by_seed[seed] = t_s

    _G_STATE.update(
        {
            "ep_ids": ep_ids,
            "sf_emb": sf_emb,
            "morgan_2d": morgan_2d,
            "hybrid_emb": hybrid_emb,
            "cb_emb": cb_emb,
            "qwen_prm": qwen_prm,
            "roberta_prm": roberta_prm,
            "variant_inputs": variant_inputs,
            "pools_by_seed": pools_by_seed,
            "transforms_by_seed": transforms_by_seed,
        }
    )

    all_models = ["tdc_morgan_gbdt", "deep_ensemble_5x"] + list(variant_inputs.keys())
    model_seed_scores: dict[str, dict[str, list[float]]] = {m: {e: [] for e in ep_ids} for m in all_models}
    model_cal_raw: dict[str, list[dict[str, float]]] = {m: [] for m in all_models}
    model_cal_conf: dict[str, list[dict[str, float]]] = {m: [] for m in all_models}

    jobs = [(m, seed, args.steps, args.device) for seed in args.seeds for m in all_models]
    t0 = time.time()
    print(f"Dispatching {len(jobs)} (seed, model) ADMET benchmark jobs across {args.workers} parallel workers...")
    ctx = mp.get_context("fork")
    done_cnt = 0
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=ctx) as ex:
        futs = [ex.submit(_run_admet_worker, jb) for jb in jobs]
        for fut in as_completed(futs):
            m_name, sd, ep_res, cal_r, cal_c = fut.result()
            done_cnt += 1
            for ep_id, val in ep_res.items():
                model_seed_scores[m_name][ep_id].append(val)
            model_cal_raw[m_name].extend(cal_r)
            model_cal_conf[m_name].extend(cal_c)
            if done_cnt % 10 == 0 or done_cnt == len(jobs):
                print(
                    f"  [{done_cnt:2d}/{len(jobs)}] seed={sd} {m_name:20s} | "
                    f"Caco2={ep_res['caco2_wang']:.3f} BBB={ep_res['bbb_martins']:.3f} ({time.time()-t0:.1f}s)"
                )

    torch.set_num_threads(4)

    # Aggregate per-endpoint mean/std, category normalized rank/score, and overall Avg. rank
    summary_models: dict[str, Any] = {}
    for m_name, ep_dict in model_seed_scores.items():
        summary_models[m_name] = {
            "endpoints": {
                ep_id: {
                    "metric": admet_cfg[ep_id]["metric"],
                    "category": admet_cfg[ep_id]["category"],
                    "mean": float(np.mean(vals)),
                    "std": float(np.std(vals)),
                }
                for ep_id, vals in ep_dict.items()
            },
            "calibration": (
                {k: float(np.mean([r[k] for r in model_cal_raw[m_name]])) for k in model_cal_raw[m_name][0]}
                if model_cal_raw[m_name]
                else {}
            ),
            "posthoc_conformal": (
                {k: float(np.mean([r[k] for r in model_cal_conf[m_name]])) for k in model_cal_conf[m_name][0]}
                if model_cal_conf[m_name]
                else {}
            ),
        }

    # Compute per-category and overall average ranks across the core Table 3 models
    table3_models = [
        "tdc_morgan_gbdt",
        "regression_head",
        "gaussian_head_only",
        "mse_language",
        "numeric_text_llm",
        "regress_dont_guess",
        "llm_only",
        "latent_contrastive",
        "deep_ensemble_5x",
        "poma_mlm",
        "poma_rank",
        "poma_rank_hybrid",
    ]
    categories = ["Absorption", "Distribution", "Metabolism", "Excretion", "Toxicity"]
    ranks_per_ep: dict[str, dict[str, float]] = {}
    for ep_id in ep_ids:
        metric = admet_cfg[ep_id]["metric"]
        hib = HIGHER_IS_BETTER[metric]
        scores_m = [(m, summary_models[m]["endpoints"][ep_id]["mean"]) for m in table3_models]
        scores_m.sort(key=lambda x: x[1], reverse=hib)
        ranks_per_ep[ep_id] = {m: float(rk + 1) for rk, (m, _) in enumerate(scores_m)}

    for m in table3_models:
        cat_ranks = {}
        for cat in categories:
            cat_eps = [e for e in ep_ids if admet_cfg[e]["category"] == cat]
            cat_ranks[cat] = float(np.mean([ranks_per_ep[e][m] for e in cat_eps]))
        summary_models[m]["category_avg_rank"] = cat_ranks
        summary_models[m]["overall_avg_rank"] = float(np.mean([ranks_per_ep[e][m] for e in ep_ids]))

    print("\nRunning Coupled Multi-Property Compound Covariance Evaluation...")
    coupled_compound_res = eval_coupled_multiproperty_compounds(sf_emb, smi_to_idx, device=args.device)

    full_out = {
        "models": summary_models,
        "coupled_multiproperty_compounds": coupled_compound_res,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_json = RESULTS_DIR / "admet_benchmark_results.json"
    out_json.write_text(json.dumps(full_out, indent=2), encoding="utf-8")
    print("Saved complete ADMET benchmark & calibration results to:", out_json)


if __name__ == "__main__":
    main()
