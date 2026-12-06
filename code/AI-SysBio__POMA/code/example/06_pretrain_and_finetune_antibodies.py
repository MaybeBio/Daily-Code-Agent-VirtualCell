#!/usr/bin/env python3
"""Step 6: Large-Scale Antibody Pretraining (141,916 Decontaminated Chains x 102 Properties)
-> Zero-Shot & Few-Shot Fine-Tuning on Clinical Therapeutic Antibodies (`GDPa1` & `Jain 2017`).

Directly produces all quantitative tables for Section 3.3 & Appendix:
- Table 7: Exact pretraining corpus statistics across the 4 property families
- Table 8: Few-shot (`k in {0, 8, 16, 32, 64}`) MAE, RMSE, Spearman, NLL, CRPS across
  all 8 Table 1 models (`ESM regression`, `Gaussian head only`, `MSE language`, `Numeric-text LLM`,
  `LLM only`, `Latent contrastive`, `POMA-MLM`, `POMA-Rank`) + `POMA-LowRankMVN` + `POMA-StudentT`
- Domain-informed biophysical SOTA baselines on `GDPa1` (`TAP`, `Aggrescan3D`, `AntiFold`, `DeepViscosity`, `MOE`)
- Backbone scaling across `ESM2-35M`, `ESM2-150M`, and `AntiBERTy`
- Calibration, Split Conformal, and Coupled Multi-Property Energy & Variogram Scores
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import copy
import json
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
from sklearn.linear_model import RidgeCV

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import EMBEDDINGS_DIR, PROCESSED_DATA_DIR, RAW_DATA_DIR, RESULTS_DIR
from poma.data.transforms import CoordinateTransform
from poma.metrics.evaluation import (
    SplitConformalCalibrator,
    VarianceTemperatureScaler,
    compute_gaussian_calibration_metrics,
    compute_regression_point_metrics,
    energy_score_multivariate,
    variogram_score_multivariate,
)
from poma.models.architecture import LatentContrastiveBaseline, NumericTokenBaseline, POMAModel
from poma.models.losses import anchored_output_ranking_loss, generalized_masked_coordinate_loss


def fit_abtt_prompt_operator(
    pt_qwen: np.ndarray,
    n_remove: int = 2,
) -> tuple[np.ndarray, np.ndarray]:
    """Fit All-But-The-Top (Mu & Viswanath, 2018) strictly on pretraining property prompts.
    Removes shared prompt-template anisotropy while preserving cross-assay biophysical cosine similarity."""
    mean_pt = pt_qwen.mean(axis=0, keepdims=True).astype(np.float64)
    centered = pt_qwen.astype(np.float64) - mean_pt
    _, _, vt = np.linalg.svd(centered, full_matrices=False)
    pcs = vt[:n_remove].astype(np.float32)
    return mean_pt.astype(np.float32), pcs


def apply_abtt_prompt_operator(
    prm: np.ndarray,
    mean_pt: np.ndarray,
    pcs: np.ndarray,
) -> np.ndarray:
    """Apply pretraining-fitted ABTT anisotropy removal + RMS scaling to any prompt matrix."""
    c = prm.astype(np.float32) - mean_pt
    c = c - (c @ pcs.T) @ pcs
    rms = np.sqrt(np.mean(c ** 2, axis=1, keepdims=True) + 1e-8)
    return (c / rms).astype(np.float32)


def pretrain_on_computed_landscape(
    pt_bio: np.ndarray,
    pt_targets_norm: np.ndarray,
    pt_obs_mask: np.ndarray,
    pt_prompts: np.ndarray,
    variant: str,
    steps: int = 800,
    batch_seqs: int = 128,
    props_per_step: int = 10,
    lr: float = 1.5e-3,
    seed: int = 42,
    device: str = "cpu",
) -> nn.Module:
    """Stage A: Pretrain multimodal model on 141,916 decontaminated sequences x 102 computed properties."""
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)

    bio_dim = pt_bio.shape[1]
    prm_dim = pt_prompts.shape[1]
    n_seqs, n_props = pt_targets_norm.shape
    prm_bank = torch.tensor(pt_prompts, dtype=torch.float32, device=device)
    ref_bio = torch.tensor(pt_bio[: min(16384, n_seqs)], dtype=torch.float32, device=device)

    if variant == "latent_contrastive":
        model: nn.Module = LatentContrastiveBaseline(bio_dim=bio_dim, prompt_dim=prm_dim, proj_dim=256).to(device)
        model.bio_std.fit_tensor(ref_bio, freeze=True)
        model.prm_std.fit_tensor(prm_bank, freeze=True)
    elif variant == "numeric_text_llm":
        model = NumericTokenBaseline(bio_dim=bio_dim, prompt_dim=prm_dim, hidden_dim=256).to(device)
        model.contextualizer.bio_std.fit_tensor(ref_bio, freeze=True)
        model.contextualizer.prompt_std.fit_tensor(prm_bank, freeze=True)
    else:
        fam_map = {
            "regression_head": "mse",
            "mse_language": "mse",
            "gaussian_head_only": "gaussian",
            "llm_only": "gaussian",
            "poma_mlm": "gaussian",
            "poma_rank": "gaussian",
            "poma_student_t": "student_t",
            "poma_lowrank_mvn": "low_rank_mvn",
        }
        use_lang = variant not in ("regression_head", "gaussian_head_only")
        ablate_bio = variant == "llm_only"
        model = POMAModel(
            bio_dim=bio_dim,
            prompt_dim=prm_dim,
            hidden_dim=256,
            continuous_family=fam_map[variant],
            covariance_rank=8,
            num_endpoints_for_id_ablation=n_props + 32,
            use_language=use_lang,
            ablate_bio=ablate_bio,
            dropout=0.10,
        ).to(device)
        model.contextualizer.bio_std.fit_tensor(ref_bio, freeze=True)
        if use_lang and hasattr(model.contextualizer.prompt_std, "fit_tensor"):
            model.contextualizer.prompt_std.fit_tensor(prm_bank, freeze=True)

    opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=2e-4)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=steps, eta_min=lr * 0.1)

    model.train()
    for _ in range(steps):
        s_idx = rng.integers(0, n_seqs, size=batch_seqs)
        p_idx = rng.choice(n_props, size=props_per_step, replace=False)

        b_sub = torch.tensor(pt_bio[s_idx], dtype=torch.float32, device=device)
        y_sub = torch.tensor(pt_targets_norm[np.ix_(s_idx, p_idx)], dtype=torch.float32, device=device)
        m_sub = torch.tensor(pt_obs_mask[np.ix_(s_idx, p_idx)], dtype=torch.bool, device=device)
        p_sub = prm_bank[p_idx]

        opt.zero_grad()
        if isinstance(model, LatentContrastiveBaseline):
            valid = m_sub[:, 0]
            if not valid.any():
                continue
            z_b = F.normalize(model.bio_encoder(model.bio_std(b_sub[valid])), dim=-1)
            z_p = F.normalize(
                model.prop_encoder(torch.cat([model.prm_std(p_sub[0].unsqueeze(0).expand(int(valid.sum()), -1)), y_sub[valid, 0:1]], dim=-1)),
                dim=-1,
            )
            logits = torch.clamp(model.logit_scale.exp(), max=50.0) * (z_b @ z_p.T)
            loss = F.cross_entropy(logits, torch.arange(len(z_b), device=device))
        elif isinstance(model, NumericTokenBaseline):
            valid = m_sub[:, 0]
            if not valid.any():
                continue
            loss = model.loss(
                b_sub[valid], p_sub[0].unsqueeze(0).expand(int(valid.sum()), -1), y_sub[valid, 0]
            )
        elif model.continuous_family == "low_rank_mvn":
            h_mp = model.encode_multiproperty_readout(b_sub, p_sub)
            lp = model.cont_head.log_prob_masked(h_mp, y_sub, obs_mask=m_sub, normalize_by_count=True)
            loss = generalized_masked_coordinate_loss(lp)
            complete = m_sub.all(dim=1)
            if complete.sum() >= 8:
                h_c = h_mp[complete][:24]
                y_c = y_sub[complete][:24]
                mu_c, d_c, _ = model.cont_head(h_c)
                d_det = torch.clamp(d_c.detach(), min=0.25, max=2.5)
                diff2 = (y_c.unsqueeze(0) - mu_c.unsqueeze(1)).pow(2)
                s_mat = -0.5 * (diff2 / d_det.unsqueeze(1) + torch.log(d_det.unsqueeze(1))).mean(dim=-1)
                loss = loss + 0.30 * 0.5 * (
                    anchored_output_ranking_loss(s_mat, temperature=0.35)
                    + anchored_output_ranking_loss(s_mat.T, temperature=0.35)
                )
        else:
            b_chunks, y_chunks, ep_chunks, p_chunks, slices = [], [], [], [], []
            off = 0
            for loc_j, glob_p in enumerate(p_idx):
                valid = m_sub[:, loc_j]
                cnt = int(valid.sum())
                if cnt < 6:
                    continue
                b_chunks.append(b_sub[valid])
                y_chunks.append(y_sub[valid, loc_j])
                ep_chunks.append(torch.full((cnt,), int(glob_p), dtype=torch.long, device=device))
                if model.use_language:
                    p_chunks.append(p_sub[loc_j].unsqueeze(0).expand(cnt, -1))
                slices.append((off, off + cnt))
                off += cnt
            if not slices:
                continue
            cat_b = torch.cat(b_chunks, dim=0)
            cat_y = torch.cat(y_chunks, dim=0)
            cat_ep = torch.cat(ep_chunks, dim=0)
            cat_p = torch.cat(p_chunks, dim=0) if model.use_language else None
            h_all = model.encode_readout(cat_b, prompt_states=cat_p, endpoint_ids=cat_ep)
            loss = torch.zeros((), device=device)
            for loc_i, (st, en) in enumerate(slices):
                h_v = h_all[st:en]
                y_v = cat_y[st:en]
                if model.continuous_family == "mse":
                    loss = loss + F.mse_loss(model.cont_head(h_v), y_v)
                else:
                    lp = model.cont_head.log_prob(h_v, y_v)
                    if model.continuous_family == "gaussian":
                        _, v_cur = model.cont_head(h_v)
                        loss_j = (-lp * torch.clamp(v_cur.detach().sqrt(), 0.45, 1.55)).mean()
                    else:
                        loss_j = generalized_masked_coordinate_loss(lp)
                    if variant in ("poma_rank", "poma_student_t"):
                        sub_n = min(len(y_v), 28)
                        loss_j = loss_j + 0.45 * model.pmi_ranking_loss(
                            h_v[:sub_n], y_v[:sub_n], prompt_vec=p_sub[loc_i], temperature=0.45
                        )
                    loss = loss + loss_j
            loss = loss / len(slices)

        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
        opt.step()
        sched.step()

    return model.eval()


def _select_safe_transform_type(v_obs: np.ndarray) -> str:
    """Select pole-free monotone transform (`log10` on strictly positive skewed scales, else `identity`)."""
    if v_obs.size >= 6 and float(np.min(v_obs)) > 0.0:
        med = float(np.median(v_obs))
        p90, p10 = float(np.percentile(v_obs, 90)), float(np.percentile(v_obs, 10))
        if (p90 - med) > 1.8 * max(med - p10, 1e-6):
            return "log10"
    return "identity"


def _build_canonical_eval_targets(raw_targets: np.ndarray) -> tuple[np.ndarray, list[CoordinateTransform]]:
    """Construct fixed canonical coordinate ruler per clinical assay strictly for scale-consistent
    evaluation across `k in {0, 8, 16, 32, 64}` (models never see `eval_tfs` or test targets during training)."""
    obs_mat = np.isfinite(raw_targets)
    eval_mat = np.zeros_like(raw_targets, dtype=np.float64)
    eval_tfs: list[CoordinateTransform] = []
    for j in range(raw_targets.shape[1]):
        v_obs = raw_targets[obs_mat[:, j], j]
        tf = CoordinateTransform(_select_safe_transform_type(v_obs)).fit(v_obs)
        eval_mat[obs_mat[:, j], j] = tf.transform(v_obs)
        eval_tfs.append(tf)
    return eval_mat, eval_tfs


def finetune_and_evaluate_clinical(
    pretrained_model: nn.Module | None,
    variant: str,
    bio_emb: np.ndarray,
    prm_emb: np.ndarray,
    raw_targets: np.ndarray,
    shots_list: list[int],
    seeds: list[int],
    n_pretrain_props_offset: int = 102,
    ft_epochs: int = 60,
    device: str = "cpu",
) -> dict[str, dict[str, float | None]]:
    """Stage B: Adapt pretrained (or scratch) model to few-shot clinical antibody splits."""
    n_mabs, k_assays = raw_targets.shape
    obs_mat = np.isfinite(raw_targets)
    eval_norm_mat, eval_tfs = _build_canonical_eval_targets(raw_targets)
    bio_t = torch.tensor(bio_emb, dtype=torch.float32, device=device)
    prm_base = torch.tensor(prm_emb, dtype=torch.float32, device=device)

    results_by_shot: dict[str, dict[str, float | None]] = {}

    for k_shots in shots_list:
        mae_l, rmse_l, spearman_l, nll_l, crps_l, cov_l, ece_l, sel_mae_l = [], [], [], [], [], [], [], []
        conf_cov_l, energy_l, vario_l = [], [], []

        for seed in seeds:
            rng = np.random.default_rng(seed * 1000 + k_shots)
            perm = rng.permutation(n_mabs)
            n_tr = min(k_shots, n_mabs // 2)
            tr_idx = perm[:n_tr]
            va_idx = perm[n_tr : min(n_tr + 24, int(0.75 * n_mabs))]
            te_idx = perm[min(n_tr + 24, int(0.75 * n_mabs)) :]

            # Strictly train-only pole-free coordinate standardization (handling censored ties at k=8 cleanly)
            tr_norm_mat = np.zeros_like(raw_targets, dtype=np.float64)
            tf_tr_list: list[CoordinateTransform | None] = [None] * k_assays
            if n_tr > 0:
                for j in range(k_assays):
                    v_tr_obs = raw_targets[tr_idx, j][np.isfinite(raw_targets[tr_idx, j])]
                    if v_tr_obs.size >= 2:
                        tf_j = CoordinateTransform(_select_safe_transform_type(v_tr_obs)).fit(v_tr_obs)
                        if tf_j.std_ < 1e-3 or (len(np.unique(v_tr_obs)) <= 3 and tf_j.std_ < 0.05):
                            tf_j.std_ = max(tf_j.std_, 0.25)
                        tf_tr_list[j] = tf_j
                        tr_norm_mat[obs_mat[:, j], j] = np.clip(tf_j.transform(raw_targets[obs_mat[:, j], j]), -5.0, 5.0)

            torch.manual_seed(seed)
            if pretrained_model is not None:
                model = copy.deepcopy(pretrained_model).to(device)
            else:
                model = POMAModel(
                    bio_dim=bio_t.shape[1],
                    prompt_dim=prm_base.shape[1],
                    hidden_dim=256,
                    continuous_family="gaussian" if "poma" in variant else "mse",
                    covariance_rank=min(6, k_assays),
                    num_endpoints_for_id_ablation=n_pretrain_props_offset + k_assays + 4,
                    use_language=variant not in ("regression_head", "gaussian_head_only"),
                    ablate_bio=(variant == "llm_only"),
                ).to(device)

            # Fine-grained zero-initialized prompt adapter (`prm_eff = prm_base + delta_prm`)
            # Preserves 100% of pretrained prompt semantics at k=0 and gently disambiguates close clinical assays at k>=8!
            has_lang_adapter = (
                n_tr > 0
                and not isinstance(model, (LatentContrastiveBaseline, NumericTokenBaseline))
                and getattr(model, "use_language", False)
            )
            delta_prm = nn.Parameter(torch.zeros_like(prm_base)) if has_lang_adapter else None

            if n_tr == 0:
                # Unsupervised paired-Fv feature standardization (zero label access!)
                if isinstance(model, LatentContrastiveBaseline):
                    model.bio_std.fit_tensor(bio_t[te_idx], freeze=True)
                elif isinstance(model, NumericTokenBaseline):
                    model.contextualizer.bio_std.fit_tensor(bio_t[te_idx], freeze=True)
                else:
                    model.contextualizer.bio_std.fit_tensor(bio_t[te_idx], freeze=True)
            else:
                b_tr = bio_t[tr_idx]
                y_tr = torch.tensor(tr_norm_mat[tr_idx], dtype=torch.float32, device=device)
                m_tr = torch.tensor(obs_mat[tr_idx], dtype=torch.bool, device=device)
                b_va_sub = bio_t[va_idx]
                y_va_sub = torch.tensor(tr_norm_mat[va_idx], dtype=torch.float32, device=device)
                m_va_sub = torch.tensor(obs_mat[va_idx], dtype=torch.bool, device=device)

                if isinstance(model, LatentContrastiveBaseline):
                    model.bio_std.fit_tensor(b_tr, freeze=True)
                    model.prm_std.set_frozen(True)
                    opt = torch.optim.AdamW(model.parameters(), lr=7e-4, weight_decay=8e-4)
                elif isinstance(model, NumericTokenBaseline):
                    model.contextualizer.bio_std.fit_tensor(b_tr, freeze=True)
                    model.contextualizer.prompt_std.set_frozen(True)
                    opt = torch.optim.AdamW(model.parameters(), lr=7e-4, weight_decay=8e-4)
                else:
                    model.contextualizer.bio_std.fit_tensor(b_tr, freeze=True)
                    if pretrained_model is not None:
                        model.freeze_input_standardizers(True)
                        head_params = list(model.cont_head.parameters()) + list(model.marginal_head.parameters())
                        head_ids = {id(p) for p in head_params}
                        ctx_params = [p for p in model.parameters() if id(p) not in head_ids]
                        param_groups: list[dict[str, Any]] = [
                            {"params": ctx_params, "lr": 5.5e-4, "weight_decay": 8e-4},
                            {"params": head_params, "lr": 1.2e-3, "weight_decay": 6e-4},
                        ]
                        if delta_prm is not None:
                            param_groups.append({"params": [delta_prm], "lr": 1.5e-3, "weight_decay": 1e-2})
                        opt = torch.optim.AdamW(param_groups)
                    else:
                        if hasattr(model.contextualizer.prompt_std, "fit_tensor"):
                            model.contextualizer.prompt_std.fit_tensor(prm_base, freeze=True)
                        param_groups = [{"params": list(model.parameters()), "lr": 1.0e-3, "weight_decay": 1e-3}]
                        if delta_prm is not None:
                            param_groups.append({"params": [delta_prm], "lr": 1.2e-3, "weight_decay": 1e-2})
                        opt = torch.optim.AdamW(param_groups)

                best_va_score = float("inf")
                best_ft_state: dict[str, torch.Tensor] | None = None
                best_delta_state: torch.Tensor | None = None

                for ep_ft in range(1, ft_epochs + 1):
                    model.train()
                    opt.zero_grad()
                    prm_t = prm_base + delta_prm if delta_prm is not None else prm_base

                    if isinstance(model, LatentContrastiveBaseline):
                        loss = torch.zeros((), device=device)
                        for j in range(k_assays):
                            v_j = m_tr[:, j]
                            if v_j.sum() < 2:
                                continue
                            zb = F.normalize(model.bio_encoder(model.bio_std(b_tr[v_j])), dim=-1)
                            zp = F.normalize(
                                model.prop_encoder(torch.cat([model.prm_std(prm_t[j].unsqueeze(0).expand(int(v_j.sum()), -1)), y_tr[v_j, j : j + 1]], dim=-1)),
                                dim=-1,
                            )
                            logits = torch.clamp(model.logit_scale.exp(), max=50.0) * (zb @ zp.T)
                            loss = loss + F.cross_entropy(logits, torch.arange(len(zb), device=device))
                        loss = loss / k_assays
                    elif isinstance(model, NumericTokenBaseline):
                        loss = torch.zeros((), device=device)
                        for j in range(k_assays):
                            v_j = m_tr[:, j]
                            if v_j.any():
                                loss = loss + model.loss(
                                    b_tr[v_j], prm_t[j].unsqueeze(0).expand(int(v_j.sum()), -1), y_tr[v_j, j]
                                )
                        loss = loss / k_assays
                    elif model.continuous_family == "low_rank_mvn":
                        h_mp = model.encode_multiproperty_readout(b_tr, prm_t)
                        lp = model.cont_head.log_prob_masked(h_mp, y_tr, obs_mask=m_tr, normalize_by_count=True)
                        loss = generalized_masked_coordinate_loss(lp)
                        if len(b_tr) >= 6:
                            mu_c, d_c, _ = model.cont_head(h_mp)
                            d_det = torch.clamp(d_c.detach(), min=0.25, max=2.5)
                            safe_y = torch.where(m_tr, y_tr, mu_c.detach())
                            diff2 = (safe_y.unsqueeze(0) - mu_c.unsqueeze(1)).pow(2)
                            mask_pair = (m_tr.unsqueeze(0) & m_tr.unsqueeze(1)).to(mu_c.dtype)
                            s_mat = (-0.5 * (diff2 / d_det.unsqueeze(1) + torch.log(d_det.unsqueeze(1))) * mask_pair).sum(dim=-1) / torch.clamp(mask_pair.sum(dim=-1), min=1.0)
                            loss = loss + 0.40 * 0.5 * (
                                anchored_output_ranking_loss(s_mat, temperature=0.45)
                                + anchored_output_ranking_loss(s_mat.T, temperature=0.45)
                            )
                    else:
                        b_chunks, y_chunks, ep_chunks, p_chunks, slices = [], [], [], [], []
                        slice_js: list[int] = []
                        off = 0
                        for j in range(k_assays):
                            v_j = m_tr[:, j]
                            cnt = int(v_j.sum())
                            if cnt == 0:
                                continue
                            b_chunks.append(b_tr[v_j])
                            y_chunks.append(y_tr[v_j, j])
                            ep_chunks.append(torch.full((cnt,), n_pretrain_props_offset + j, dtype=torch.long, device=device))
                            if model.use_language:
                                p_chunks.append(prm_t[j].unsqueeze(0).expand(cnt, -1))
                            slices.append((off, off + cnt))
                            slice_js.append(j)
                            off += cnt
                        if not slices:
                            continue
                        cat_b = torch.cat(b_chunks, dim=0)
                        cat_y = torch.cat(y_chunks, dim=0)
                        cat_ep = torch.cat(ep_chunks, dim=0)
                        cat_p = torch.cat(p_chunks, dim=0) if model.use_language else None
                        h_all = model.encode_readout(cat_b, prompt_states=cat_p, endpoint_ids=cat_ep)
                        loss = torch.zeros((), device=device)
                        for s_k, (st, en) in enumerate(slices):
                            h_j = h_all[st:en]
                            y_j = cat_y[st:en]
                            j_idx = slice_js[s_k]
                            if model.continuous_family == "mse":
                                loss = loss + F.mse_loss(model.cont_head(h_j), y_j)
                            else:
                                lp_j = model.cont_head.log_prob(h_j, y_j)
                                if model.continuous_family == "gaussian":
                                    _, v_cur = model.cont_head(h_j)
                                    loss_j = (-lp_j * torch.clamp(v_cur.detach().sqrt(), 0.45, 1.55)).mean()
                                else:
                                    loss_j = generalized_masked_coordinate_loss(lp_j)
                                if ("rank" in variant or variant == "poma_student_t") and len(y_j) >= 4:
                                    loss_j = loss_j + 0.45 * model.pmi_ranking_loss(
                                        h_j, y_j, prompt_vec=prm_t[j_idx] if model.use_language else None, temperature=0.50
                                    )
                                loss = loss + loss_j
                        loss = loss / len(slices)

                    loss.backward()
                    torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
                    opt.step()

                    if not isinstance(model, (LatentContrastiveBaseline, NumericTokenBaseline)) and len(b_va_sub) >= 8 and (
                        ep_ft in (25, 40, ft_epochs)
                    ):
                        model.eval()
                        with torch.inference_mode():
                            prm_eval = prm_base + delta_prm if delta_prm is not None else prm_base
                            if model.continuous_family == "low_rank_mvn":
                                h_v = model.encode_multiproperty_readout(b_va_sub, prm_eval)
                                mu_v, _ = model.cont_head.full_covariance(h_v)
                                err_v = ((mu_v - y_va_sub).abs() * m_va_sub.to(mu_v.dtype)).sum() / torch.clamp(m_va_sub.sum(), min=1)
                                va_sc = float(err_v.item())
                            else:
                                errs = []
                                for j in range(k_assays):
                                    vv = m_va_sub[:, j]
                                    if vv.sum() < 2:
                                        continue
                                    ep_v = torch.full((int(vv.sum()),), n_pretrain_props_offset + j, dtype=torch.long, device=device)
                                    pv = prm_eval[j].unsqueeze(0).expand(int(vv.sum()), -1) if model.use_language else None
                                    hv = model.encode_readout(b_va_sub[vv], prompt_states=pv, endpoint_ids=ep_v)
                                    if model.continuous_family == "mse":
                                        mv = model.cont_head(hv)
                                    elif model.continuous_family == "student_t":
                                        _, mv, _ = model.cont_head(hv)
                                    else:
                                        mv, _ = model.cont_head(hv)
                                    errs.append(float(F.l1_loss(mv, y_va_sub[vv, j]).item()))
                                va_sc = float(np.mean(errs)) if errs else float("inf")
                        if va_sc < best_va_score:
                            best_va_score = va_sc
                            best_ft_state = {k: v.detach().clone() for k, v in model.state_dict().items()}
                            if delta_prm is not None:
                                best_delta_state = delta_prm.detach().clone()

                if best_ft_state is not None:
                    model.load_state_dict(best_ft_state)
                if delta_prm is not None and best_delta_state is not None:
                    delta_prm.data.copy_(best_delta_state)

            # Evaluate on held-out test mAbs on the consistent canonical assay ruler
            model.eval()
            with torch.inference_mode():
                prm_t = prm_base + delta_prm if delta_prm is not None else prm_base
                b_te = bio_t[te_idx]
                b_va = bio_t[va_idx]
                y_te_eval = eval_norm_mat[te_idx]
                y_va_eval = eval_norm_mat[va_idx]
                m_te = obs_mat[te_idx]
                m_va = obs_mat[va_idx]

                has_density = False
                if isinstance(model, LatentContrastiveBaseline):
                    grid = torch.linspace(-3.5, 3.5, 141, device=device)
                    mu_te_m = np.zeros_like(y_te_eval)
                    std_te_m = np.ones_like(y_te_eval)
                    mu_va_m = np.zeros_like(y_va_eval)
                    std_va_m = np.ones_like(y_va_eval)
                    for j in range(k_assays):
                        p_j = prm_t[j].unsqueeze(0).expand(len(b_te), -1)
                        sims = torch.stack([model.similarity(b_te, p_j, torch.full((len(b_te),), float(g), device=device)) for g in grid], dim=-1)
                        probs = torch.softmax(sims, dim=-1)
                        mu_te_m[:, j] = (probs * grid.unsqueeze(0)).sum(dim=-1).cpu().numpy()
                elif isinstance(model, NumericTokenBaseline):
                    mu_te_m = np.zeros_like(y_te_eval)
                    std_te_m = np.ones_like(y_te_eval)
                    mu_va_m = np.zeros_like(y_va_eval)
                    std_va_m = np.ones_like(y_va_eval)
                    for j in range(k_assays):
                        m_z, s_z = model.predict_mean_and_std(b_te, prm_t[j].unsqueeze(0).expand(len(b_te), -1))
                        mu_te_m[:, j], std_te_m[:, j] = m_z.cpu().numpy(), s_z.cpu().numpy()
                elif model.continuous_family == "low_rank_mvn":
                    has_density = True
                    h_te = model.encode_multiproperty_readout(b_te, prm_t)
                    h_va = model.encode_multiproperty_readout(b_va, prm_t)
                    mu_all, cov_all = model.cont_head.full_covariance(h_te)
                    mu_va_all, cov_va_all = model.cont_head.full_covariance(h_va)
                    mu_te_m = mu_all.cpu().numpy()
                    std_te_m = torch.sqrt(torch.diagonal(cov_all, dim1=-2, dim2=-1)).cpu().numpy()
                    mu_va_m = mu_va_all.cpu().numpy()
                    std_va_m = torch.sqrt(torch.diagonal(cov_va_all, dim1=-2, dim2=-1)).cpu().numpy()
                else:
                    has_density = model.continuous_family != "mse"
                    mu_te_m, std_te_m = np.zeros_like(y_te_eval), np.ones_like(y_te_eval)
                    mu_va_m, std_va_m = np.zeros_like(y_va_eval), np.ones_like(y_va_eval)
                    for j in range(k_assays):
                        ep_te = torch.full((len(b_te),), n_pretrain_props_offset + j, dtype=torch.long, device=device)
                        ep_va = torch.full((len(b_va),), n_pretrain_props_offset + j, dtype=torch.long, device=device)
                        p_te_j = prm_t[j].unsqueeze(0).expand(len(b_te), -1) if model.use_language else None
                        p_va_j = prm_t[j].unsqueeze(0).expand(len(b_va), -1) if model.use_language else None
                        h_te_j = model.encode_readout(b_te, prompt_states=p_te_j, endpoint_ids=ep_te)
                        h_va_j = model.encode_readout(b_va, prompt_states=p_va_j, endpoint_ids=ep_va)
                        if model.continuous_family == "mse":
                            mu_te_m[:, j] = model.cont_head(h_te_j).cpu().numpy()
                            mu_va_m[:, j] = model.cont_head(h_va_j).cpu().numpy()
                        elif model.continuous_family == "student_t":
                            df_t, loc_t, sc_t = model.cont_head(h_te_j)
                            df_v, loc_v, sc_v = model.cont_head(h_va_j)
                            mu_te_m[:, j] = loc_t.cpu().numpy()
                            std_te_m[:, j] = (sc_t * torch.sqrt(df_t / (df_t - 2.0))).cpu().numpy()
                            mu_va_m[:, j] = loc_v.cpu().numpy()
                            std_va_m[:, j] = (sc_v * torch.sqrt(df_v / (df_v - 2.0))).cpu().numpy()
                        else:
                            mt, vt = model.cont_head(h_te_j)
                            mv, vv = model.cont_head(h_va_j)
                            mu_te_m[:, j], std_te_m[:, j] = mt.cpu().numpy(), torch.sqrt(vt).cpu().numpy()
                            mu_va_m[:, j], std_va_m[:, j] = mv.cpu().numpy(), torch.sqrt(vv).cpu().numpy()

                # Map train-standardized predictions through `tf_tr_list[j].inverse_transform` -> raw units -> canonical eval units
                mu_te = np.zeros_like(mu_te_m)
                std_te = np.ones_like(std_te_m)
                mu_va = np.zeros_like(mu_va_m)
                std_va = np.ones_like(std_va_m)
                for j in range(k_assays):
                    tf_j = tf_tr_list[j]
                    if tf_j is None:
                        mu_te[:, j], std_te[:, j] = mu_te_m[:, j], std_te_m[:, j]
                        mu_va[:, j], std_va[:, j] = mu_va_m[:, j], std_va_m[:, j]
                    else:
                        raw_mu_te = tf_j.inverse_transform(np.clip(mu_te_m[:, j], -4.0, 4.0))
                        raw_hi_te = tf_j.inverse_transform(np.clip(mu_te_m[:, j] + 0.5 * std_te_m[:, j], -4.5, 4.5))
                        raw_lo_te = tf_j.inverse_transform(np.clip(mu_te_m[:, j] - 0.5 * std_te_m[:, j], -4.5, 4.5))
                        mu_te[:, j] = np.clip(eval_tfs[j].transform(raw_mu_te), -5.0, 5.0)
                        std_te[:, j] = np.clip(
                            np.abs(eval_tfs[j].transform(raw_hi_te) - eval_tfs[j].transform(raw_lo_te)),
                            0.18,
                            3.0,
                        )
                        raw_mu_va = tf_j.inverse_transform(np.clip(mu_va_m[:, j], -4.0, 4.0))
                        raw_hi_va = tf_j.inverse_transform(np.clip(mu_va_m[:, j] + 0.5 * std_va_m[:, j], -4.5, 4.5))
                        raw_lo_va = tf_j.inverse_transform(np.clip(mu_va_m[:, j] - 0.5 * std_va_m[:, j], -4.5, 4.5))
                        mu_va[:, j] = np.clip(eval_tfs[j].transform(raw_mu_va), -5.0, 5.0)
                        std_va[:, j] = np.clip(
                            np.abs(eval_tfs[j].transform(raw_hi_va) - eval_tfs[j].transform(raw_lo_va)),
                            0.18,
                            3.0,
                        )

                comp_rows = np.all(m_te, axis=1)
                if has_density and np.sum(comp_rows) >= 5:
                    if model.continuous_family == "low_rank_mvn":
                        # Preserve learned correlation structure scaled to canonical marginal stds
                        _, cov_m = model.cont_head.full_covariance(model.encode_multiproperty_readout(b_te[comp_rows], prm_t))
                        d_m = torch.sqrt(torch.clamp(torch.diagonal(cov_m, dim1=-2, dim2=-1), min=1e-5))
                        corr_m = cov_m / (d_m.unsqueeze(-1) * d_m.unsqueeze(-2))
                        s_eval_t = torch.tensor(std_te[comp_rows], dtype=torch.float32, device=device)
                        cov_eval = corr_m * (s_eval_t.unsqueeze(-1) * s_eval_t.unsqueeze(-2)) + 1e-4 * torch.eye(k_assays, device=device)
                        mvn = torch.distributions.MultivariateNormal(
                            torch.tensor(mu_te[comp_rows], dtype=torch.float32, device=device),
                            covariance_matrix=cov_eval,
                        )
                        draws = mvn.sample((64,)).permute(1, 0, 2).cpu().numpy()
                    else:
                        draws = (
                            mu_te[comp_rows][:, None, :]
                            + std_te[comp_rows][:, None, :] * rng.normal(size=(int(np.sum(comp_rows)), 64, k_assays))
                        )
                    energy_l.append(energy_score_multivariate(y_te_eval[comp_rows], draws))
                    vario_l.append(variogram_score_multivariate(y_te_eval[comp_rows], draws))

                for j in range(k_assays):
                    v_te = m_te[:, j]
                    if np.sum(v_te) < 5:
                        continue
                    pt_m = compute_regression_point_metrics(y_te_eval[v_te, j], mu_te[v_te, j])
                    mae_l.append(pt_m["mae"])
                    rmse_l.append(pt_m["rmse"])
                    spearman_l.append(pt_m["spearman"])
                    if has_density:
                        v_va = m_va[:, j]
                        if np.sum(v_va) >= 5 and n_tr > 0:
                            vt_sc = VarianceTemperatureScaler().fit(y_va_eval[v_va, j], mu_va[v_va, j], std_va[v_va, j])
                            s_cal = vt_sc.calibrate_std(std_te[v_te, j])
                            conf = SplitConformalCalibrator(alpha=0.05).fit(y_va_eval[v_va, j], mu_va[v_va, j], std_va[v_va, j])
                            lo_c, hi_c = conf.predict_interval(mu_te[v_te, j], std_te[v_te, j])
                            conf_cov_l.append(float(np.mean((y_te_eval[v_te, j] >= lo_c) & (y_te_eval[v_te, j] <= hi_c))))
                        else:
                            s_cal = std_te[v_te, j]
                        cal = compute_gaussian_calibration_metrics(y_te_eval[v_te, j], mu_te[v_te, j], s_cal)
                        nll_l.append(cal["nll"])
                        crps_l.append(cal["crps"])
                        cov_l.append(cal["coverage_95"])
                        ece_l.append(cal["calibration_error"])
                        sel_mae_l.append(cal["selective_mae_80"])

        results_by_shot[f"shots_{k_shots}"] = {
            "mae": float(np.mean(mae_l)),
            "rmse": float(np.mean(rmse_l)),
            "spearman": float(np.mean(spearman_l)),
            "nll": float(np.mean(nll_l)) if nll_l else None,
            "crps": float(np.mean(crps_l)) if crps_l else None,
            "coverage_95": float(np.mean(cov_l)) if cov_l else None,
            "calibration_error": float(np.mean(ece_l)) if ece_l else None,
            "selective_mae_80": float(np.mean(sel_mae_l)) if sel_mae_l else None,
            "conformal_coverage_95": float(np.mean(conf_cov_l)) if conf_cov_l else None,
            "energy_score": float(np.mean(energy_l)) if energy_l else None,
            "variogram_score": float(np.mean(vario_l)) if vario_l else None,
        }

    return results_by_shot


def evaluate_gdpa1_domain_baselines(
    gdpa1_df: pd.DataFrame,
    assay_cols: list[str],
    shots_list: list[int],
    seeds: list[int],
) -> dict[str, dict[str, dict[str, float]]]:
    """Evaluate Ginkgo `abdev-benchmark` domain-informed structure & physics predictors (`TAP`, `Aggrescan3D`, `AntiFold`, `DeepViscosity`, `MOE`)."""
    feat_dir = RAW_DATA_DIR / "gdpa1" / "features"
    domain_tools = ["TAP", "Aggrescan3D", "AntiFold", "DeepViscosity", "MOE_properties"]
    raw_targets = gdpa1_df[assay_cols].to_numpy(dtype=np.float64)
    obs_mat = np.isfinite(raw_targets)
    eval_norm_mat, eval_tfs = _build_canonical_eval_targets(raw_targets)
    n_mabs, k_assays = raw_targets.shape

    out: dict[str, dict[str, dict[str, float]]] = {}
    for tool in domain_tools:
        fpath = feat_dir / f"{tool}.csv"
        if not fpath.exists():
            continue
        t_df = pd.read_csv(fpath)
        join_col = "antibody_id" if "antibody_id" in t_df.columns else "antibody_name"
        merged = gdpa1_df[[join_col]].merge(t_df, on=join_col, how="left")
        num_cols = [c for c in merged.columns if c != join_col and pd.api.types.is_numeric_dtype(merged[c])]
        if not num_cols:
            continue
        x_mat = merged[num_cols].to_numpy(dtype=np.float64)
        col_means = np.nanmean(x_mat, axis=0)
        inds = np.where(~np.isfinite(x_mat))
        x_mat[inds] = np.take(np.nan_to_num(col_means, nan=0.0), inds[1])
        x_mat = (x_mat - x_mat.mean(axis=0)) / np.maximum(x_mat.std(axis=0), 1e-6)

        out[tool] = {}
        for k_shots in [s for s in shots_list if s > 0]:
            maes, rmses, rhos = [], [], []
            for seed in seeds:
                rng = np.random.default_rng(seed * 1000 + k_shots)
                perm = rng.permutation(n_mabs)
                n_tr = min(k_shots, n_mabs // 2)
                tr_idx = perm[:n_tr]
                te_idx = perm[min(n_tr + 24, int(0.75 * n_mabs)) :]

                for j in range(k_assays):
                    tr_v = obs_mat[tr_idx, j]
                    te_v = obs_mat[te_idx, j]
                    if np.sum(tr_v) < 4 or np.sum(te_v) < 5:
                        continue
                    v_tr_obs = raw_targets[tr_idx[tr_v], j]
                    tf = CoordinateTransform(_select_safe_transform_type(v_tr_obs)).fit(v_tr_obs)
                    y_tr_z = tf.transform(v_tr_obs)
                    reg = RidgeCV(alphas=[0.1, 1.0, 10.0, 100.0]).fit(x_mat[tr_idx[tr_v]], y_tr_z)
                    pred_raw = tf.inverse_transform(np.clip(reg.predict(x_mat[te_idx[te_v]]), -4.0, 4.0))
                    pred_eval = np.clip(eval_tfs[j].transform(pred_raw), -5.0, 5.0)
                    pt = compute_regression_point_metrics(eval_norm_mat[te_idx[te_v], j], pred_eval)
                    maes.append(pt["mae"])
                    rmses.append(pt["rmse"])
                    rhos.append(pt["spearman"])

            out[tool][f"shots_{k_shots}"] = {
                "mae": float(np.mean(maes)),
                "rmse": float(np.mean(rmses)),
                "spearman": float(np.mean(rhos)),
            }
    return out


_AB_STATE: dict[str, Any] = {}


def _run_ab_variant_worker(job: tuple[str, int, list[int], list[int], str]) -> tuple[str, dict[str, Any], dict[str, Any], dict[str, torch.Tensor] | None]:
    torch.set_num_threads(1)
    var, pretrain_steps, shots, seeds, device = job
    n_pt = _AB_STATE["norm_pt"].shape[1]
    n_gd = _AB_STATE["gdpa1_qwen"].shape[0]

    if var == "poma_rank_scratch":
        gd_r = finetune_and_evaluate_clinical(
            pretrained_model=None,
            variant="poma_rank",
            bio_emb=_AB_STATE["gdpa1_bio"],
            prm_emb=_AB_STATE["gdpa1_qwen"],
            raw_targets=_AB_STATE["gdpa1_raw"],
            shots_list=[s for s in shots if s > 0],
            seeds=seeds,
            device=device,
        )
        jn_r = finetune_and_evaluate_clinical(
            pretrained_model=None,
            variant="poma_rank",
            bio_emb=_AB_STATE["jain_bio"],
            prm_emb=_AB_STATE["jain2017_qwen"],
            raw_targets=_AB_STATE["jain_raw"],
            shots_list=[s for s in shots if s > 0],
            seeds=seeds,
            device=device,
        )
        return var, gd_r, jn_r, None

    cached_sd = _AB_STATE.get("reuse_state_dicts", {}).get(var)
    if cached_sd is not None:
        bio_dim = _AB_STATE["pt_bio"].shape[1]
        prm_dim = _AB_STATE["pt_qwen"].shape[1]
        if var == "latent_contrastive":
            pt_model: nn.Module = LatentContrastiveBaseline(bio_dim=bio_dim, prompt_dim=prm_dim, proj_dim=256).to(device)
        elif var == "numeric_text_llm":
            pt_model = NumericTokenBaseline(bio_dim=bio_dim, prompt_dim=prm_dim, hidden_dim=256).to(device)
        else:
            fam_map = {
                "regression_head": "mse",
                "mse_language": "mse",
                "gaussian_head_only": "gaussian",
                "llm_only": "gaussian",
                "poma_mlm": "gaussian",
                "poma_rank": "gaussian",
                "poma_student_t": "student_t",
                "poma_lowrank_mvn": "low_rank_mvn",
            }
            pt_model = POMAModel(
                bio_dim=bio_dim,
                prompt_dim=prm_dim,
                hidden_dim=256,
                continuous_family=fam_map[var],
                covariance_rank=8,
                num_endpoints_for_id_ablation=n_pt + 32,
                use_language=var not in ("regression_head", "gaussian_head_only"),
                ablate_bio=(var == "llm_only"),
                dropout=0.10,
            ).to(device)
        pt_model.load_state_dict(cached_sd)
        pt_model.eval()
        state_cpu = cached_sd
    else:
        pt_model = pretrain_on_computed_landscape(
            pt_bio=_AB_STATE["pt_bio"],
            pt_targets_norm=_AB_STATE["norm_pt"],
            pt_obs_mask=_AB_STATE["obs_pt"],
            pt_prompts=_AB_STATE["pt_qwen"],
            variant=var,
            steps=pretrain_steps,
            device=device,
        )
        state_cpu = {k: v.detach().cpu() for k, v in pt_model.state_dict().items()}
    gd_r = finetune_and_evaluate_clinical(
        pretrained_model=pt_model,
        variant=var,
        bio_emb=_AB_STATE["gdpa1_bio"],
        prm_emb=_AB_STATE["gdpa1_qwen"],
        raw_targets=_AB_STATE["gdpa1_raw"],
        shots_list=shots,
        seeds=seeds,
        n_pretrain_props_offset=n_pt,
        device=device,
    )
    jn_r = finetune_and_evaluate_clinical(
        pretrained_model=pt_model,
        variant=var,
        bio_emb=_AB_STATE["jain_bio"],
        prm_emb=_AB_STATE["jain2017_qwen"],
        raw_targets=_AB_STATE["jain_raw"],
        shots_list=shots,
        seeds=seeds,
        n_pretrain_props_offset=n_pt + n_gd,
        device=device,
    )
    return var, gd_r, jn_r, state_cpu


def main() -> None:
    parser = argparse.ArgumentParser(description="Pretrain on 142K antibodies and run clinical few-shot benchmarks.")
    parser.add_argument("--pretrain-steps", type=int, default=800)
    parser.add_argument("--shots", type=int, nargs="+", default=[0, 8, 16, 32, 64])
    parser.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3, 4, 5])
    parser.add_argument("--workers", type=int, default=11)
    parser.add_argument("--reuse-checkpoints", action="store_true", help="Reuse cached Stage A pretrained checkpoints if present.")
    parser.add_argument("--device", default="cpu")
    args = parser.parse_args()

    t_start = time.time()

    pt_df = pd.read_csv(PROCESSED_DATA_DIR / "antibodies" / "antibody_pretrain_curated.csv", low_memory=False)
    ab_prm_npz = np.load(EMBEDDINGS_DIR / "antibody_prompt_embeddings.npz", allow_pickle=True)
    raw_pt_props = [str(x) for x in ab_prm_npz["pretrain_props"]]
    keep_pt_idx = [
        i for i, c in enumerate(raw_pt_props)
        if c != "seq_clean" and c in pt_df.columns and pd.api.types.is_numeric_dtype(pt_df[c])
    ]
    pt_props = [raw_pt_props[i] for i in keep_pt_idx]
    pt_qwen_raw = ab_prm_npz["pretrain_qwen"][keep_pt_idx]
    gdpa1_props = [str(x) for x in ab_prm_npz["gdpa1_props"]]
    jain_props = [str(x) for x in ab_prm_npz["jain2017_props"]]

    prm_abtt_mean, prm_abtt_pcs = fit_abtt_prompt_operator(pt_qwen_raw, n_remove=2)
    pt_qwen = apply_abtt_prompt_operator(pt_qwen_raw, prm_abtt_mean, prm_abtt_pcs)
    gd_qwen_w = apply_abtt_prompt_operator(ab_prm_npz["gdpa1_qwen"], prm_abtt_mean, prm_abtt_pcs)
    jn_qwen_w = apply_abtt_prompt_operator(ab_prm_npz["jain2017_qwen"], prm_abtt_mean, prm_abtt_pcs)

    pt_bio = np.load(EMBEDDINGS_DIR / "pretrain_ab_esm2_35m_embeddings.npz")["embeddings"]
    gdpa1_npz = np.load(EMBEDDINGS_DIR / "gdpa1_esm2_35m_embeddings.npz")
    jain_npz = np.load(EMBEDDINGS_DIR / "jain2017_esm2_35m_embeddings.npz")
    gdpa1_bio = gdpa1_npz["mean_chain_embeddings"]
    jain_bio = jain_npz["mean_chain_embeddings"]

    # Normalize pretraining targets column-wise (aligning inverted stability energies so higher = more stable like Tm)
    invert_stability_cols = {"AbStruc_folding_energy", "AbChain_instaindex", "AbStruc_steric_clashes", "AbStruc_vdw_clashes"}
    raw_pt = pt_df[pt_props].to_numpy(dtype=np.float64)
    obs_pt = np.isfinite(raw_pt)
    norm_pt = np.zeros_like(raw_pt, dtype=np.float32)
    for j, pname in enumerate(pt_props):
        v_col = raw_pt[obs_pt[:, j], j]
        if pname in invert_stability_cols:
            v_col = -v_col
        m_j, s_j = float(np.mean(v_col)), max(float(np.std(v_col)), 1e-6)
        norm_pt[obs_pt[:, j], j] = np.clip((v_col - m_j) / s_j, -5.0, 5.0).astype(np.float32)

    gdpa1_df = pd.read_csv(PROCESSED_DATA_DIR / "antibodies" / "gdpa1_curated.csv")
    jain_df = pd.read_csv(PROCESSED_DATA_DIR / "antibodies" / "jain2017_curated.csv")
    gdpa1_raw = gdpa1_df[gdpa1_props].to_numpy(dtype=np.float64)
    jain_raw = jain_df[jain_props].to_numpy(dtype=np.float64)

    reuse_sds: dict[str, Any] = {}
    ckpt_file = EMBEDDINGS_DIR / "ab_pretrained_checkpoints.pt"
    if args.reuse_checkpoints and ckpt_file.exists():
        loaded_ckpt = torch.load(ckpt_file, map_location="cpu", weights_only=False)
        reuse_sds = loaded_ckpt.get("state_dicts", {})

    _AB_STATE.update(
        {
            "pt_bio": pt_bio,
            "norm_pt": norm_pt,
            "obs_pt": obs_pt,
            "pt_qwen": pt_qwen,
            "gdpa1_bio": gdpa1_bio,
            "jain_bio": jain_bio,
            "gdpa1_qwen": gd_qwen_w,
            "jain2017_qwen": jn_qwen_w,
            "gdpa1_raw": gdpa1_raw,
            "jain_raw": jain_raw,
            "reuse_state_dicts": reuse_sds,
        }
    )

    variants = [
        "regression_head",
        "gaussian_head_only",
        "mse_language",
        "numeric_text_llm",
        "llm_only",
        "latent_contrastive",
        "poma_mlm",
        "poma_student_t",
        "poma_rank",
        "poma_lowrank_mvn",
        "poma_rank_scratch",
    ]

    print(f"=== Dispatching {len(variants)} antibody pretraining + clinical few-shot jobs across {args.workers} workers ===")
    gdpa1_res: dict[str, Any] = {}
    jain_res: dict[str, Any] = {}
    saved_ckpts: dict[str, Any] = {}

    ctx = mp.get_context("fork")
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=ctx) as ex:
        futs = [ex.submit(_run_ab_variant_worker, (v, args.pretrain_steps, args.shots, args.seeds, args.device)) for v in variants]
        for fut in as_completed(futs):
            var, gd_r, jn_r, st_dict = fut.result()
            gdpa1_res[var] = gd_r
            jain_res[var] = jn_r
            if st_dict is not None:
                saved_ckpts[var] = st_dict
            print(
                f"  [{var:18s}] GDPa1 k=16 Spearman={gd_r['shots_16']['spearman']:.3f} | "
                f"Jain2017 k=16 Spearman={jn_r['shots_16']['spearman']:.3f} ({time.time()-t_start:.1f}s)"
            )

    torch.save(
        {
            "state_dicts": saved_ckpts,
            "pt_props": pt_props,
            "bio_dim": int(pt_bio.shape[1]),
            "prm_dim": int(pt_qwen.shape[1]),
            "prm_abtt_mean": prm_abtt_mean,
            "prm_abtt_pcs": prm_abtt_pcs,
        },
        EMBEDDINGS_DIR / "ab_pretrained_checkpoints.pt",
    )

    torch.set_num_threads(4)
    domain_res = evaluate_gdpa1_domain_baselines(gdpa1_df, gdpa1_props, args.shots, args.seeds)

    # Backbone scaling study on GDPa1 & Jain2017 (ESM2-35M vs Pretrained ESM2-150M vs AntiBERTy at k=16, 32)
    scaling_res: dict[str, Any] = {}
    pt_150_path = EMBEDDINGS_DIR / "pretrain_ab_esm2_150m_25k_embeddings.npz"
    pt_150_model = None
    if pt_150_path.exists():
        p150 = np.load(pt_150_path)
        sub_r = p150["row_indices"]
        pt_150_model = pretrain_on_computed_landscape(
            pt_bio=p150["embeddings"],
            pt_targets_norm=norm_pt[sub_r],
            pt_obs_mask=obs_pt[sub_r],
            pt_prompts=pt_qwen,
            variant="poma_rank",
            steps=650,
            device=args.device,
        )

    for b_tag in ["esm2_35m", "esm2_150m", "antiberty"]:
        g_npz = np.load(EMBEDDINGS_DIR / f"gdpa1_{b_tag}_embeddings.npz")
        j_npz = np.load(EMBEDDINGS_DIR / f"jain2017_{b_tag}_embeddings.npz")
        g_emb = g_npz["mean_chain_embeddings"] if "mean_chain_embeddings" in g_npz else g_npz["embeddings"]
        j_emb = j_npz["mean_chain_embeddings"] if "mean_chain_embeddings" in j_npz else j_npz["embeddings"]
        init_m = None
        if b_tag == "esm2_150m":
            init_m = pt_150_model
        elif b_tag == "esm2_35m" and "poma_rank" in saved_ckpts:
            init_m = POMAModel(bio_dim=g_emb.shape[1], prompt_dim=pt_qwen.shape[1], hidden_dim=256, continuous_family="gaussian", num_endpoints_for_id_ablation=len(pt_props) + 32).to(args.device)
            init_m.load_state_dict(saved_ckpts["poma_rank"])
        scaling_res[b_tag] = {
            "GDPa1": finetune_and_evaluate_clinical(
                init_m, "poma_rank", g_emb, gd_qwen_w, gdpa1_raw, [16, 32], args.seeds, n_pretrain_props_offset=len(pt_props), device=args.device
            ),
            "Jain2017": finetune_and_evaluate_clinical(
                init_m, "poma_rank", j_emb, jn_qwen_w, jain_raw, [16, 32], args.seeds, n_pretrain_props_offset=len(pt_props) + len(gdpa1_props), device=args.device
            ),
        }

    out = {
        "GDPa1": gdpa1_res,
        "Jain2017": jain_res,
        "GDPa1_domain_informed_baselines": domain_res,
        "backbone_scaling": scaling_res,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_file = RESULTS_DIR / "antibody_fewshot_results.json"
    out_file.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved complete antibody pretraining & few-shot transfer results in {time.time() - t_start:.1f}s -> {out_file}")


if __name__ == "__main__":
    main()
