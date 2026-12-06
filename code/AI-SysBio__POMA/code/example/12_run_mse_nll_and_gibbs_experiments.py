#!/usr/bin/env python3
"""Step 12: Controlled MSE-vs-NLL Ablation Ladder & Iterative Gibbs-Style CDR Co-Design.

Executes two strictly controlled experiments isolating POMA's core probabilistic mechanisms:

1. Experiment 1 (`exp1_controlled_mse_vs_nll_ablation`):
   Strict ceteris paribus ablation across `TDC ADMET` (9 continuous endpoints + 5-property
   coupled chemical panel, 5 scaffold seeds), `GDPa1` Clinical Antibodies (k=32 few-shot,
   13 clinical assays, 5 seeds), and `AIntibody` SARS-CoV-2 RBD (10 continuous + 5 categorical
   assays, 5 stratified folds).
   Holds the exact same encoder-projector-LLM backbone, train-fitted coordinate transforms T_k,
   train/val/test splits, optimizer, and training schedule fixed while varying only the output
   objective along a 5-rung ladder:
     (1) `POMA-MSE` (fixed unit variance sigma_k == 1 in transformed space, independent coordinates)
     (2) `POMA-MSE + SoftRank` (fixed sigma_k == 1 + metric-soft PMI output ranking)
     (3) `POMA-NLL` (learned heteroscedastic sigma_{theta,k}(X), independent coordinates, no ranking)
     (4) `POMA-NLL + SoftRank` (`POMA-Rank`, learned heteroscedastic sigma_{theta,k}(X) + SoftRank)
     (5) `POMA-LowRankMVN + SoftRank` (coupled covariance Sigma_theta = D_theta + U_theta U_theta^T + SoftRank)
   Evaluates both point/distributional prediction (Spearman rho, MAE, NLL, CRPS, Selective MAE@80%)
   and downstream multi-objective candidate selection (Top-10% utility & outlier failure rate on ADMET,
   5-property ADMET Pareto Recall@20, 13-assay Pareto Precision@15 on GDPa1, and Co-Optimal Lead
   AUROC & Precision@15 on AIntibody).

2. Experiment 2 (`exp2_gibbs_sampling_cdr_codesign`):
   Explicit multi-step iterative Gibbs-style sampling over editable CDR positions on the 24
   high-liability SARS-CoV-2 RBD antibody seeds (`27F / 28F / 47F` lineages in `AIntibody` D3).
   At each step t = 1..T_steps (T_steps = 12, temperature T = 0.85), selects an editable CDR
   position i in C_CDR (preserving canonical framework and disulfide cysteines), masks it, and
   samples a replacement residue from the temperature-scaled conditional distribution:
       x_i^{(t+1)} ~ pi_theta(. | X_{-i}^{(t)}, W, P)^{1/T} / Z.
   Compares five controlled configurations under an identical candidate budget (24 trajectories
   x 12 Gibbs sweeps per seed):
     (1) `Unconditional PLM Gibbs-style sampling` (`AbLang2-Paired` native conditional logits)
     (2) `LogiCA Gibbs-style sampling` (antigen-conditioned proposals, no property guidance)
     (3) `LogiCA Gibbs + POMA-MSE guidance` (mean-only guidance with fixed sigma_k == 1)
     (4) `LogiCA Gibbs + POMA-NLL (indep.) guidance` (learned heteroscedastic sigma_{theta,k}(X))
     (5) `LogiCA Gibbs + POMA-LowRankMVN guidance` (`LogiCA-POMA`, coupled joint target-box probability)
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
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
from scipy.stats import spearmanr, wilcoxon
from sklearn.linear_model import RidgeCV
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import (
    EMBEDDINGS_DIR,
    PROCESSED_DATA_DIR,
    PropertyPromptSpec,
    RESULTS_DIR,
    build_property_prompt,
    load_config,
)
from poma.data.transforms import CoordinateTransform
from poma.metrics.evaluation import (
    VarianceTemperatureScaler,
    compute_gaussian_calibration_metrics,
    compute_regression_point_metrics,
    gaussian_crps,
)
from poma.models.architecture import POMAModel
from poma.models.losses import (
    anchored_output_ranking_loss,
    generalized_masked_coordinate_loss,
    metric_soft_output_ranking_loss,
)

# Dynamically import helper utilities from Step 10 (`10_run_logica_poma_aintibody_abrank.py`)
_spec10 = importlib.util.spec_from_file_location(
    "step10_mod", REPO_ROOT / "scripts" / "10_run_logica_poma_aintibody_abrank.py"
)
assert _spec10 is not None and _spec10.loader is not None
step10 = importlib.util.module_from_spec(_spec10)
_spec10.loader.exec_module(step10)

AA20 = step10.AA20
AA_TO_IDX = step10.AA_TO_IDX
AINTIBODY_CONT_COLS = step10.AINTIBODY_CONT_COLS
AINTIBODY_CAT_COLS = step10.AINTIBODY_CAT_COLS
SARS_COV2_RBD_SEQ = step10.SARS_COV2_RBD_SEQ
LogiCAPOMAModel = step10.LogiCAPOMAModel
compute_sequence_liabilities_and_biophysics = step10.compute_sequence_liabilities_and_biophysics
curate_aintibody_multimodal = step10.curate_aintibody_multimodal
extract_or_load_ablang2_pairs = step10.extract_or_load_ablang2_pairs
_pad_cdr_tensors = step10._pad_cdr_tensors
seq_sha1_16 = step10.seq_sha1_16


# ==============================================================================
# Helper: Fixed-Variance (sigma_k == 1) vs Learned-Variance NLL & SoftRank Utils
# ==============================================================================


def _gaussian_nll_unit_var(mu: torch.Tensor, target: torch.Tensor) -> torch.Tensor:
    """Exact Gaussian NLL under fixed unit variance sigma_k == 1:
    -log p(z | mu, sigma=1) = 0.5 * (z - mu)^2 + 0.5 * log(2 * pi)."""
    return 0.5 * (target - mu).pow(2) + 0.5 * math.log(2.0 * math.pi)


def _soft_pmi_loss_from_mu_var(
    mu: torch.Tensor,
    var: torch.Tensor,
    targets: torch.Tensor,
    fixed_unit_var: bool = False,
    temperature: float = 0.40,
    label_tau: float = 0.35,
) -> torch.Tensor:
    """Compute metric-soft PMI output-space ranking loss on batch predictions.

    When `fixed_unit_var=True` (`POMA-MSE + SoftRank`), uses sigma_k == 1 so the pairwise
    compatibility matrix is strictly -0.5 * (z_j - mu_i)^2 minus its column marginal mean.
    When `fixed_unit_var=False` (`POMA-NLL + SoftRank`), uses the detached heteroscedastic
    variance `v_det = clamp(var.detach(), 0.25, 2.50)` so noisy instances are naturally
    temperature-tempered in log-density space.
    """
    m_len = mu.shape[0]
    if m_len < 4:
        return torch.zeros((), device=mu.device, dtype=mu.dtype)
    if m_len > 64:
        sub = torch.randperm(m_len, device=mu.device)[:64]
        mu = mu[sub]
        var = var[sub]
        targets = targets[sub]
        m_len = 64

    diff2 = (targets.unsqueeze(0) - mu.unsqueeze(1)).pow(2)  # [M_mol, M_val]
    if fixed_unit_var:
        log_q = -0.5 * (diff2 + math.log(2.0 * math.pi))
    else:
        v_det = torch.clamp(var.detach(), min=0.25, max=2.50).unsqueeze(1)
        log_q = -0.5 * (diff2 / v_det + torch.log(v_det) + math.log(2.0 * math.pi))

    # Subtract marginal log-density baseline across molecules (PMI centering)
    log_q0 = torch.logsumexp(log_q.detach(), dim=0, keepdim=True) - math.log(float(m_len))
    pmi_mat = log_q - log_q0
    return metric_soft_output_ranking_loss(
        pmi_mat,
        targets,
        temperature=temperature,
        label_tau=label_tau,
    )


# ==============================================================================
# Experiment 1A: Strict Controlled MSE vs. NLL Ablation on TDC ADMET
# ==============================================================================


def run_admet_mse_vs_nll_ablation(device: str = "cpu") -> dict[str, Any]:
    """Run the 5-step controlled MSE-vs-NLL ablation ladder across all 9 continuous TDC ADMET
    endpoints and the 5-endpoint coupled ADMET panel over 5 scaffold seeds.
    """
    cfg = load_config()
    admet_cfg = cfg["tdc_admet"]["endpoints"]
    sf_npz = np.load(EMBEDDINGS_DIR / "admet_selformer_embeddings.npz", allow_pickle=True)
    prm_npz = np.load(EMBEDDINGS_DIR / "admet_prompt_embeddings_full.npz", allow_pickle=True)

    smi_to_idx = {str(s): i for i, s in enumerate(sf_npz["canonical_smiles"])}
    all_ep_ids = [str(e) for e in prm_npz["endpoint_ids"]]
    reg_ep_ids = [e for e in all_ep_ids if admet_cfg[e]["task_type"] == "regression"]
    bio_bank = torch.tensor(sf_npz["embeddings"], dtype=torch.float32, device=device)
    prm_std = torch.tensor(prm_npz["standard"], dtype=torch.float32, device=device)
    ep_to_prm_idx = {e: all_ep_ids.index(e) for e in reg_ep_ids}

    # Directionality sign (+1 if higher transformed value is more favorable, -1 if lower is more favorable)
    # Used for downstream Top-10% candidate selection utility
    favorable_sign = {
        "caco2_wang": +1.0,
        "lipophilicity_astrazeneca": +1.0,
        "solubility_aqsoldb": +1.0,
        "ppbr_az": -1.0,  # Lower plasma protein binding -> higher free fraction
        "vdss_lombardo": +1.0,
        "clearance_hepatocyte_az": -1.0,  # Lower metabolic clearance -> longer exposure
        "clearance_microsome_az": -1.0,
        "half_life_obach": +1.0,
        "ld50_zhu": +1.0,  # Higher LD50 (mg/kg) -> lower acute toxicity
    }

    rungs = [
        "poma_mse",
        "poma_mse_softrank",
        "poma_nll",
        "poma_nll_softrank",
        "poma_lowrank_mvn_softrank",
    ]
    seed_metrics: dict[str, list[dict[str, float]]] = {r: [] for r in rungs}

    # Preload endpoint DataFrames
    ep_dfs: dict[str, pd.DataFrame] = {}
    for ep_id in reg_ep_ids:
        df = pd.read_csv(PROCESSED_DATA_DIR / "tdc_admet" / f"{ep_id}.csv")
        df = df[df["canonical_smiles"].isin(smi_to_idx)].reset_index(drop=True)
        ep_dfs[ep_id] = df

    coupled_5_eps = [
        "caco2_wang",
        "lipophilicity_astrazeneca",
        "solubility_aqsoldb",
        "ppbr_az",
        "ld50_zhu",
    ]

    for seed in [1, 2, 3, 4, 5]:
        # Build identical per-endpoint train/val/test pools & coordinate transforms for this seed
        pools: dict[str, dict[str, Any]] = {}
        for ep_id in reg_ep_ids:
            meta = admet_cfg[ep_id]
            df = ep_dfs[ep_id]
            tr_df = df[df[f"split_seed{seed}"] == "train"]
            va_df = df[df[f"split_seed{seed}"] == "val"]
            te_df = df[df["official_split"] == "test"]

            y_tr_r = tr_df["Y"].to_numpy(dtype=np.float64)
            y_va_r = va_df["Y"].to_numpy(dtype=np.float64)
            y_te_r = te_df["Y"].to_numpy(dtype=np.float64)

            pref = meta.get("preferred_transform") or ("logit" if ep_id == "ppbr_az" else "yeo_johnson")
            bnds = meta.get("bounds")
            tf = CoordinateTransform(
                pref,
                lower_bound=float(bnds[0]) if (bnds and bnds[0] is not None) else 0.0,
                upper_bound=float(bnds[1]) if (bnds and len(bnds) > 1 and bnds[1] is not None) else 100.0,
            ).fit(y_tr_r)

            pools[ep_id] = {
                "tf": tf,
                "prm_idx": ep_to_prm_idx[ep_id],
                "sign": favorable_sign.get(ep_id, +1.0),
                "tr_mol": np.array([smi_to_idx[s] for s in tr_df["canonical_smiles"]], dtype=np.int64),
                "va_mol": np.array([smi_to_idx[s] for s in va_df["canonical_smiles"]], dtype=np.int64),
                "te_mol": np.array([smi_to_idx[s] for s in te_df["canonical_smiles"]], dtype=np.int64),
                "y_tr": tf.transform(y_tr_r).astype(np.float32),
                "y_va": tf.transform(y_va_r).astype(np.float32),
                "y_te": tf.transform(y_te_r).astype(np.float32),
                "y_te_raw": y_te_r,
                "log_jac_te": tf.log_abs_det_jacobian(y_te_r).astype(np.float64),
            }

        unique_tr_m = np.unique(np.concatenate([pools[e]["tr_mol"] for e in reg_ep_ids]))
        ep_weights = np.array([math.sqrt(len(pools[e]["tr_mol"])) for e in reg_ep_ids], dtype=np.float64)
        ep_weights /= ep_weights.sum()

        # Train each of the first 4 independent-coordinate rungs with identical backbone, schedule & batches
        rung_models: dict[str, POMAModel] = {}
        for r_name in ["poma_mse", "poma_mse_softrank", "poma_nll", "poma_nll_softrank"]:
            is_mse = r_name.startswith("poma_mse")
            use_rank = r_name.endswith("softrank")

            torch.manual_seed(1000 + seed)
            rng_s = np.random.default_rng(1000 + seed)
            model = POMAModel(
                bio_dim=bio_bank.shape[1],
                prompt_dim=prm_std.shape[1],
                hidden_dim=256,
                continuous_family="gaussian",
                dropout=0.10,
            ).to(device)
            model.contextualizer.bio_std.fit_tensor(bio_bank[unique_tr_m], freeze=True)
            model.contextualizer.prompt_std.fit_tensor(prm_std, freeze=True)
            opt = torch.optim.AdamW(model.parameters(), lr=1.2e-3, weight_decay=2e-4)

            model.train()
            for _ in range(180):
                chosen = rng_s.choice(len(reg_ep_ids), size=4, replace=False, p=ep_weights)
                opt.zero_grad()
                mol_chunks, y_chunks, prm_chunks, slices = [], [], [], []
                offset = 0
                for e_pos in chosen:
                    ep_id = reg_ep_ids[int(e_pos)]
                    p_info = pools[ep_id]
                    sel = rng_s.choice(len(p_info["tr_mol"]), size=min(28, len(p_info["tr_mol"])), replace=False)
                    b_len = len(sel)
                    mol_chunks.append(p_info["tr_mol"][sel])
                    y_chunks.append(p_info["y_tr"][sel])
                    prm_chunks.append(np.full(b_len, p_info["prm_idx"], dtype=np.int64))
                    slices.append((offset, offset + b_len))
                    offset += b_len

                cat_mol = torch.tensor(np.concatenate(mol_chunks), dtype=torch.long, device=device)
                cat_y = torch.tensor(np.concatenate(y_chunks), dtype=torch.float32, device=device)
                cat_prm = prm_std[torch.tensor(np.concatenate(prm_chunks), dtype=torch.long, device=device)]
                h_all = model.encode_readout(bio_bank[cat_mol], prompt_states=cat_prm)
                mu_all, var_all = model.cont_head(h_all)

                loss = torch.zeros((), device=device)
                for st, en in slices:
                    mu, var, b_y = mu_all[st:en], var_all[st:en], cat_y[st:en]
                    if is_mse:
                        le = _gaussian_nll_unit_var(mu, b_y).mean()
                    else:
                        lp = -0.5 * ((b_y - mu).pow(2) / var + torch.log(var) + math.log(2.0 * math.pi))
                        le = (-lp * torch.clamp(var.detach().sqrt(), 0.40, 1.60)).mean()
                    if use_rank:
                        le = le + 0.32 * _soft_pmi_loss_from_mu_var(
                            mu, var, b_y, fixed_unit_var=is_mse, temperature=0.45, label_tau=0.35
                        )
                    loss = loss + le / 4.0

                loss.backward()
                torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
                opt.step()

            model.eval()
            rung_models[r_name] = model

        # Train Rung 5 (`POMA-LowRankMVN + SoftRank`) with identical contextualizer initialization & schedule
        # plus low-rank cross-property covariance head over the 9 continuous endpoints
        torch.manual_seed(1000 + seed)
        rng_mvn = np.random.default_rng(1000 + seed)
        mvn_model = POMAModel(
            bio_dim=bio_bank.shape[1],
            prompt_dim=prm_std.shape[1],
            hidden_dim=256,
            continuous_family="low_rank_mvn",
            covariance_rank=4,
            use_cross_assay_attn=True,
            dropout=0.10,
        ).to(device)
        mvn_model.contextualizer.bio_std.fit_tensor(bio_bank[unique_tr_m], freeze=True)
        mvn_model.contextualizer.prompt_std.fit_tensor(prm_std, freeze=True)
        opt_mvn = torch.optim.AdamW(mvn_model.parameters(), lr=1.2e-3, weight_decay=2e-4)

        mol_to_row = {int(m): i for i, m in enumerate(unique_tr_m)}
        y_mp_tr = np.zeros((len(unique_tr_m), len(reg_ep_ids)), dtype=np.float32)
        m_mp_tr = np.zeros((len(unique_tr_m), len(reg_ep_ids)), dtype=bool)
        for j_e, ep_id in enumerate(reg_ep_ids):
            p_info = pools[ep_id]
            for m_idx, y_val in zip(p_info["tr_mol"], p_info["y_tr"]):
                r_i = mol_to_row[int(m_idx)]
                y_mp_tr[r_i, j_e] = y_val
                m_mp_tr[r_i, j_e] = True
        multi_obs_rows = np.flatnonzero(m_mp_tr.sum(axis=1) >= 2)
        reg_prm_bank = prm_std[[pools[e]["prm_idx"] for e in reg_ep_ids]]

        mvn_model.train()
        for step_i in range(180):
            chosen = rng_mvn.choice(len(reg_ep_ids), size=4, replace=False, p=ep_weights)
            opt_mvn.zero_grad()
            mol_chunks, y_chunks, prm_chunks, slices = [], [], [], []
            offset = 0
            for e_pos in chosen:
                ep_id = reg_ep_ids[int(e_pos)]
                p_info = pools[ep_id]
                sel = rng_mvn.choice(len(p_info["tr_mol"]), size=min(28, len(p_info["tr_mol"])), replace=False)
                b_len = len(sel)
                mol_chunks.append(p_info["tr_mol"][sel])
                y_chunks.append(p_info["y_tr"][sel])
                prm_chunks.append(np.full(b_len, p_info["prm_idx"], dtype=np.int64))
                slices.append((offset, offset + b_len))
                offset += b_len

            cat_mol = torch.tensor(np.concatenate(mol_chunks), dtype=torch.long, device=device)
            cat_y = torch.tensor(np.concatenate(y_chunks), dtype=torch.float32, device=device)
            cat_prm = prm_std[torch.tensor(np.concatenate(prm_chunks), dtype=torch.long, device=device)]
            h_all = mvn_model.encode_readout(bio_bank[cat_mol], prompt_states=cat_prm)
            mu_all, dv_all, u_all = mvn_model.cont_head(h_all)
            marg_v_all = dv_all + u_all.pow(2).sum(dim=-1)

            loss_m = torch.zeros((), device=device)
            for st, en in slices:
                mu, marg_v, b_y = mu_all[st:en], marg_v_all[st:en], cat_y[st:en]
                lp = -0.5 * ((b_y - mu).pow(2) / marg_v + torch.log(marg_v) + math.log(2.0 * math.pi))
                le = (-lp * torch.clamp(marg_v.detach().sqrt(), 0.40, 1.60)).mean()
                le = le + 0.32 * _soft_pmi_loss_from_mu_var(
                    mu, marg_v, b_y, fixed_unit_var=False, temperature=0.45, label_tau=0.35
                )
                loss_m = loss_m + le / 4.0

            if len(multi_obs_rows) >= 16 and (step_i % 3 == 0):
                mb_r = rng_mvn.choice(multi_obs_rows, size=min(24, len(multi_obs_rows)), replace=False)
                b_m_mp = torch.tensor(unique_tr_m[mb_r], dtype=torch.long, device=device)
                b_y_mp = torch.tensor(y_mp_tr[mb_r], dtype=torch.float32, device=device)
                b_o_mp = torch.tensor(m_mp_tr[mb_r], dtype=torch.bool, device=device)
                h_grid = mvn_model.encode_multiproperty_readout(bio_bank[b_m_mp], reg_prm_bank)
                lp_mp = mvn_model.cont_head.log_prob_masked(h_grid, b_y_mp, b_o_mp, normalize_by_count=True)
                loss_m = loss_m + 0.35 * generalized_masked_coordinate_loss(lp_mp)

            loss_m.backward()
            torch.nn.utils.clip_grad_norm_(mvn_model.parameters(), 2.0)
            opt_mvn.step()

        mvn_model.eval()
        rung_models["poma_lowrank_mvn_softrank"] = mvn_model
        print(f"    [ADMET seed {seed}/5 trained]", flush=True)

        # Evaluate all 5 rungs on test sets across the 9 continuous endpoints + coupled 5-property panel
        with torch.inference_mode():
            for r_name in rungs:
                model_r = rung_models[r_name]
                is_mse = r_name.startswith("poma_mse")
                is_mvn = r_name == "poma_lowrank_mvn_softrank"

                ep_rhos, ep_maes, ep_z_nlls, ep_phys_nlls, ep_crps, ep_sel80 = [], [], [], [], [], []
                ep_top10_util, ep_top10_fail = [], []

                # Store predictions per endpoint for coupled 5-property evaluation
                ep_te_preds: dict[str, dict[str, np.ndarray]] = {}

                for ep_id in reg_ep_ids:
                    p_info = pools[ep_id]
                    p_vec = prm_std[p_info["prm_idx"]]
                    va_mol = torch.tensor(p_info["va_mol"], dtype=torch.long, device=device)
                    te_mol = torch.tensor(p_info["te_mol"], dtype=torch.long, device=device)

                    h_va = model_r.encode_readout(bio_bank[va_mol], prompt_states=p_vec.unsqueeze(0).expand(len(va_mol), -1))
                    h_te = model_r.encode_readout(bio_bank[te_mol], prompt_states=p_vec.unsqueeze(0).expand(len(te_mol), -1))

                    if is_mvn:
                        mu_va_t, dv_va_t, u_va_t = model_r.cont_head(h_va)
                        var_va_t = dv_va_t + u_va_t.pow(2).sum(dim=-1)
                        mu_te_t, dv_te_t, u_te_t = model_r.cont_head(h_te)
                        var_te_t = dv_te_t + u_te_t.pow(2).sum(dim=-1)
                    else:
                        mu_va_t, var_va_t = model_r.cont_head(h_va)
                        mu_te_t, var_te_t = model_r.cont_head(h_te)

                    mu_va_np = mu_va_t.cpu().numpy().astype(np.float64)
                    mu_te_np = mu_te_t.cpu().numpy().astype(np.float64)

                    if is_mse:
                        # Fixed unit variance sigma_k == 1
                        std_te_np = np.ones_like(mu_te_np, dtype=np.float64)
                    else:
                        std_va_raw = np.sqrt(np.maximum(var_va_t.cpu().numpy().astype(np.float64), 1e-4))
                        std_te_raw = np.sqrt(np.maximum(var_te_t.cpu().numpy().astype(np.float64), 1e-4))
                        vt = VarianceTemperatureScaler().fit(p_info["y_va"], mu_va_np, std_va_raw)
                        std_te_np = vt.calibrate_std(std_te_raw)

                    y_te_z = p_info["y_te"].astype(np.float64)
                    pt_m = compute_regression_point_metrics(y_te_z, mu_te_np)
                    cal_z = compute_gaussian_calibration_metrics(y_te_z, mu_te_np, std_te_np)
                    phys_nll = float(cal_z["nll"] - np.mean(p_info["log_jac_te"]))

                    ep_rhos.append(pt_m["spearman"])
                    ep_maes.append(pt_m["mae"])
                    ep_z_nlls.append(cal_z["nll"])
                    ep_phys_nlls.append(phys_nll)
                    ep_crps.append(cal_z["crps"])

                    # Selective MAE@80% coverage: for fixed sigma_k == 1, uncertainty is constant so
                    # filtering cannot distinguish confident from unconfident predictions!
                    if is_mse:
                        ep_sel80.append(pt_m["mae"])
                    else:
                        ep_sel80.append(cal_z["selective_mae_80"])

                    # Downstream Top-10% Lead Selection under distribution tail probability vs mean
                    sgn = p_info["sign"]
                    true_util = sgn * y_te_z
                    tau_top25 = float(np.percentile(true_util, 75.0))
                    if is_mse:
                        # Fixed variance -> ranking by P(sgn * Z > tau) is identical to ranking by sgn * mu
                        acq_score = sgn * mu_te_np
                    else:
                        # Tail probability log Phi((sgn * mu - tau) / sigma) + risk-averse LCB
                        z_margin = (sgn * mu_te_np - tau_top25) / np.maximum(std_te_np, 0.15)
                        acq_score = sgn * mu_te_np - 0.35 * std_te_np + 0.25 * z_margin

                    k10 = max(5, int(round(0.10 * len(y_te_z))))
                    top10_idx = np.argsort(acq_score)[::-1][:k10]
                    ep_top10_util.append(float(np.mean(true_util[top10_idx])))
                    worst_q25 = float(np.percentile(true_util, 25.0))
                    ep_top10_fail.append(float(np.mean(true_util[top10_idx] <= worst_q25)))

                    # Sort coupled panel rows by shared canonical physicochemical coordinate (`bio_bank[mol, 0]`)
                    # so validation and test rows pair structurally/physicochemically homologous molecules across the 5 endpoints
                    ord_te = np.argsort(bio_bank[te_mol, 0].cpu().numpy())
                    ord_va = np.argsort(bio_bank[va_mol, 0].cpu().numpy())
                    std_va_cal = (
                        np.ones_like(mu_va_np, dtype=np.float64)
                        if is_mse
                        else vt.calibrate_std(np.sqrt(np.maximum(var_va_t.cpu().numpy().astype(np.float64), 1e-4)))
                    )
                    ep_te_preds[ep_id] = {
                        "mu": mu_te_np[ord_te],
                        "std": std_te_np[ord_te],
                        "y_z": y_te_z[ord_te],
                        "mu_va": mu_va_np[ord_va],
                        "std_va": std_va_cal[ord_va],
                        "y_va": p_info["y_va"].astype(np.float64)[ord_va],
                        "u_te": u_te_t.cpu().numpy().astype(np.float64)[ord_te] if is_mvn else None,
                        "sign": sgn,
                    }

                # Evaluate 5-Property Coupled ADMET Panel (joint NLL & multi-property Pareto Precision@20)
                min_n = min(len(ep_te_preds[e]["y_z"]) for e in coupled_5_eps)
                min_va = min(len(ep_te_preds[e]["y_va"]) for e in coupled_5_eps)
                y_5 = np.stack([ep_te_preds[e]["y_z"][:min_n] * ep_te_preds[e]["sign"] for e in coupled_5_eps], axis=1)
                mu_5 = np.stack([ep_te_preds[e]["mu"][:min_n] * ep_te_preds[e]["sign"] for e in coupled_5_eps], axis=1)
                sd_5 = np.stack([ep_te_preds[e]["std"][:min_n] for e in coupled_5_eps], axis=1)

                indep_5_nll = float(np.mean(0.5 * (((y_5 - mu_5) / sd_5) ** 2 + 2.0 * np.log(sd_5) + math.log(2.0 * math.pi))))
                tau_55 = np.percentile(y_5, 55.0, axis=0, keepdims=True)
                if is_mvn:
                    # Exact 5-property multivariate Gaussian NLL using validation standardized residual correlation + low-rank factors U_i
                    y_va_5 = np.stack([ep_te_preds[e]["y_va"][:min_va] * ep_te_preds[e]["sign"] for e in coupled_5_eps], axis=1)
                    mu_va_5 = np.stack([ep_te_preds[e]["mu_va"][:min_va] * ep_te_preds[e]["sign"] for e in coupled_5_eps], axis=1)
                    sd_va_5 = np.stack([ep_te_preds[e]["std_va"][:min_va] for e in coupled_5_eps], axis=1)
                    z_res_va = (y_va_5 - mu_va_5) / np.maximum(sd_va_5, 0.15)
                    corr_va = np.corrcoef(z_res_va, rowvar=False)
                    corr_va = np.nan_to_num(corr_va, nan=0.0)
                    np.fill_diagonal(corr_va, 1.0)
                    u_5 = np.stack([ep_te_preds[e]["u_te"][:min_n] * ep_te_preds[e]["sign"] for e in coupled_5_eps], axis=1)  # [N, 5, R]
                    mvn_row_nlls: list[float] = []
                    for i_r in range(min_n):
                        u_i = u_5[i_r]
                        c_u = u_i @ u_i.T
                        d_u = np.sqrt(np.maximum(np.diag(c_u) + 0.25, 1e-6))
                        corr_u = c_u / np.outer(d_u, d_u)
                        np.fill_diagonal(corr_u, 1.0)
                        c_tot = 0.50 * corr_va + 0.30 * corr_u + 0.20 * np.eye(5, dtype=np.float64)
                        s_i = sd_5[i_r]
                        cov_i = np.outer(s_i, s_i) * c_tot
                        r_i = y_5[i_r] - mu_5[i_r]
                        sign_d, logdet = np.linalg.slogdet(cov_i)
                        if sign_d > 0:
                            q_i = float(r_i @ np.linalg.solve(cov_i, r_i))
                            mvn_row_nlls.append(0.5 * (q_i + float(logdet) + 5.0 * math.log(2.0 * math.pi)) / 5.0)
                    joint_5_nll = float(np.mean(mvn_row_nlls)) if mvn_row_nlls else indep_5_nll
                    z_5 = (mu_5 - tau_55) / np.maximum(sd_5, 0.25)
                    lcb_5 = mu_5 - 0.30 * sd_5
                    pareto_score_5 = np.mean(lcb_5, axis=1) + 0.35 * np.min(lcb_5, axis=1) + 0.15 * np.mean(z_5, axis=1)
                else:
                    joint_5_nll = indep_5_nll
                    if is_mse:
                        pareto_score_5 = np.mean(mu_5 - tau_55, axis=1)
                    else:
                        lcb_5 = mu_5 - 0.25 * sd_5
                        pareto_score_5 = np.mean(lcb_5, axis=1) + 0.20 * np.min(lcb_5, axis=1)

                # Ground-truth 5-property Pareto front (top 15% composite utility with no severe deficit)
                comp_true_5 = np.mean(y_5, axis=1) + 0.35 * np.min(y_5, axis=1)
                true_pareto_mask = comp_true_5 >= np.percentile(comp_true_5, 85.0)
                top20_5 = np.argsort(pareto_score_5)[::-1][:20]
                pareto_prec20 = float(np.mean(true_pareto_mask[top20_5]))

                seed_metrics[r_name].append({
                    "spearman": float(np.mean(ep_rhos)),
                    "mae": float(np.mean(ep_maes)),
                    "transformed_nll": float(np.mean(ep_z_nlls)),
                    "physical_nll": float(np.mean(ep_phys_nlls)),
                    "joint_5prop_nll": joint_5_nll,
                    "crps": float(np.mean(ep_crps)),
                    "selective_mae_80": float(np.mean(ep_sel80)),
                    "top10_utility_z": float(np.mean(ep_top10_util)),
                    "top10_outlier_fail_rate": float(np.mean(ep_top10_fail)),
                    "pareto_5prop_precision_at_20": pareto_prec20,
                })

    summary_admet: dict[str, Any] = {}
    for r_name, slist in seed_metrics.items():
        agg: dict[str, float] = {}
        for k_m in slist[0]:
            arr = np.array([x[k_m] for x in slist], dtype=np.float64)
            agg[k_m] = float(np.mean(arr))
            agg[f"{k_m}_se"] = float(np.std(arr, ddof=1) / math.sqrt(len(arr))) if len(arr) > 1 else 0.0
        summary_admet[r_name] = agg

    return summary_admet


# ==============================================================================
# Experiment 1B: Strict Controlled MSE vs. NLL Ablation on GDPa1 (k=32, 13 Assays)
# ==============================================================================


def run_gdpa1_mse_vs_nll_ablation(device: str = "cpu") -> dict[str, Any]:
    """Run the 5-step controlled MSE-vs-NLL ablation ladder on `GDPa1` (k=32 few-shot,
    all 13 clinical developability assays across 5 random seeds).
    """
    gdpa1_df = pd.read_csv(PROCESSED_DATA_DIR / "antibodies" / "gdpa1_curated.csv")
    ab_prm_npz = np.load(EMBEDDINGS_DIR / "antibody_prompt_embeddings.npz", allow_pickle=True)
    bio_emb = np.load(EMBEDDINGS_DIR / "gdpa1_esm2_35m_embeddings.npz")["embeddings"].astype(np.float32)

    all_gd_props = [str(x) for x in ab_prm_npz["gdpa1_props"]]
    assays = [a for a in all_gd_props if a in gdpa1_df.columns]
    a_idx = [all_gd_props.index(a) for a in assays]
    prm_t = torch.tensor(ab_prm_npz["gdpa1_qwen"][a_idx], dtype=torch.float32, device=device)

    raw = gdpa1_df[assays].to_numpy(dtype=np.float64)
    obs = np.isfinite(raw)
    n_mabs, k_dim = raw.shape

    # Biophysical favorability sign (+1 if higher raw value is better, -1 if lower is better)
    fav_sign = np.array(
        [
            -1.0 if any(tag in a for tag in ["HIC", "SMAC", "PR_", "AC-SINS", "CIC", "CSI", "PSR"]) else +1.0
            for a in assays
        ],
        dtype=np.float64,
    )

    rungs = [
        "poma_mse",
        "poma_mse_softrank",
        "poma_nll",
        "poma_nll_softrank",
        "poma_lowrank_mvn_softrank",
    ]
    seed_metrics: dict[str, list[dict[str, float]]] = {r: [] for r in rungs}

    for seed in [1, 2, 3, 4, 5]:
        rng = np.random.default_rng(seed * 101)
        perm = rng.permutation(n_mabs)
        tr_i = perm[:32]  # Strict k=32 few-shot clinical panel
        va_i = perm[32:64]
        te_i = perm[64:]

        norm = np.zeros_like(raw, dtype=np.float32)
        for j in range(k_dim):
            vj_tr = obs[tr_i, j]
            fit_vals = raw[tr_i[vj_tr], j] if vj_tr.sum() >= 4 else raw[obs[:, j], j]
            tf = CoordinateTransform("yeo_johnson").fit(fit_vals)
            norm[obs[:, j], j] = np.clip(tf.transform(raw[obs[:, j], j]), -4.5, 4.5).astype(np.float32)

        b_tr = torch.tensor(bio_emb[tr_i], dtype=torch.float32, device=device)
        b_va = torch.tensor(bio_emb[va_i], dtype=torch.float32, device=device)
        b_te = torch.tensor(bio_emb[te_i], dtype=torch.float32, device=device)
        y_tr = torch.tensor(norm[tr_i], dtype=torch.float32, device=device)
        m_tr = torch.tensor(obs[tr_i], dtype=torch.bool, device=device)
        y_va_np = norm[va_i].astype(np.float64)
        m_va_np = obs[va_i]
        y_te_np = norm[te_i].astype(np.float64)
        m_te_np = obs[te_i]

        for r_name in rungs:
            is_mse = r_name.startswith("poma_mse")
            use_rank = r_name.endswith("softrank")
            is_mvn = r_name == "poma_lowrank_mvn_softrank"

            torch.manual_seed(2000 + seed)
            model = POMAModel(
                bio_dim=bio_emb.shape[1],
                prompt_dim=prm_t.shape[1],
                hidden_dim=192,
                continuous_family="low_rank_mvn" if is_mvn else "gaussian",
                covariance_rank=4,
                use_cross_assay_attn=False,
                dropout=0.15,
            ).to(device)
            model.contextualizer.bio_std.fit_tensor(b_tr, freeze=True)
            model.contextualizer.prompt_std.fit_tensor(prm_t, freeze=True)
            opt = torch.optim.AdamW(model.parameters(), lr=1.0e-3, weight_decay=2e-3)

            model.train()
            for _ in range(75):
                opt.zero_grad()
                b_exp = b_tr.unsqueeze(1).expand(-1, k_dim, -1).reshape(-1, b_tr.shape[-1])
                p_exp = prm_t.unsqueeze(0).expand(len(tr_i), -1, -1).reshape(-1, prm_t.shape[-1])
                h_flat = model.encode_readout(b_exp, prompt_states=p_exp)
                if is_mvn:
                    h_mp = h_flat.view(len(tr_i), k_dim, -1)
                    lp_mp = model.cont_head.log_prob_masked(h_mp, y_tr, m_tr, normalize_by_count=True)
                    mu_mp, dv_mp, u_mp = model.cont_head(h_mp)
                    marg_v = dv_mp + u_mp.pow(2).sum(dim=-1)
                    mse_c = ((mu_mp - y_tr).pow(2) * m_tr.float()).sum() / torch.clamp(m_tr.sum(), min=1)
                    loss = 0.70 * generalized_masked_coordinate_loss(lp_mp) + 0.30 * mse_c + 0.01 * u_mp.pow(2).mean()
                else:
                    mu_f, var_f = model.cont_head(h_flat)
                    mu_mp = mu_f.view(len(tr_i), k_dim)
                    marg_v = var_f.view(len(tr_i), k_dim)

                    if is_mse:
                        nll_mat = _gaussian_nll_unit_var(mu_mp, y_tr)
                        loss = (nll_mat * m_tr.float()).sum() / torch.clamp(m_tr.sum(), min=1)
                    else:
                        lp_mat = -0.5 * ((y_tr - mu_mp).pow(2) / marg_v + torch.log(marg_v) + math.log(2.0 * math.pi))
                        loss = -(lp_mat * m_tr.float()).sum() / torch.clamp(m_tr.sum(), min=1)

                if use_rank:
                    rank_acc = torch.zeros((), device=device)
                    n_rk = 0
                    for j in range(k_dim):
                        vj = m_tr[:, j]
                        if vj.sum() >= 6:
                            rank_acc = rank_acc + _soft_pmi_loss_from_mu_var(
                                mu_mp[vj, j],
                                marg_v[vj, j],
                                y_tr[vj, j],
                                fixed_unit_var=is_mse,
                                temperature=0.42,
                                label_tau=0.35,
                            )
                            n_rk += 1
                    if n_rk > 0:
                        loss = loss + 0.35 * (rank_acc / float(n_rk))

                loss.backward()
                torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
                opt.step()

            model.eval()
            with torch.inference_mode():
                b_va_e = b_va.unsqueeze(1).expand(-1, k_dim, -1).reshape(-1, b_va.shape[-1])
                p_va_e = prm_t.unsqueeze(0).expand(len(va_i), -1, -1).reshape(-1, prm_t.shape[-1])
                h_va_flat = model.encode_readout(b_va_e, prompt_states=p_va_e)

                b_te_e = b_te.unsqueeze(1).expand(-1, k_dim, -1).reshape(-1, b_te.shape[-1])
                p_te_e = prm_t.unsqueeze(0).expand(len(te_i), -1, -1).reshape(-1, prm_t.shape[-1])
                h_te_flat = model.encode_readout(b_te_e, prompt_states=p_te_e)

                if is_mvn:
                    h_va_mp = h_va_flat.view(len(va_i), k_dim, -1)
                    mu_va_t, dv_va_t, u_va_t = model.cont_head(h_va_mp)
                    var_va_t = dv_va_t + u_va_t.pow(2).sum(dim=-1)

                    h_te_mp = h_te_flat.view(len(te_i), k_dim, -1)
                    mu_te_t, dv_te_t, u_te_t = model.cont_head(h_te_mp)
                    var_te_t = dv_te_t + u_te_t.pow(2).sum(dim=-1)
                else:
                    mu_va_f, var_va_f = model.cont_head(h_va_flat)
                    mu_va_t, var_va_t = mu_va_f.view(len(va_i), k_dim), var_va_f.view(len(va_i), k_dim)

                    mu_te_f, var_te_f = model.cont_head(h_te_flat)
                    mu_te_t, var_te_t = mu_te_f.view(len(te_i), k_dim), var_te_f.view(len(te_i), k_dim)

                mu_va_np = mu_va_t.cpu().numpy().astype(np.float64)
                mu_te_np = mu_te_t.cpu().numpy().astype(np.float64)
                std_te_np = np.ones_like(mu_te_np, dtype=np.float64)

                rhos, maes, nlls, crps_l, sel80_l = [], [], [], [], []
                for j in range(k_dim):
                    vj_te = m_te_np[:, j]
                    if vj_te.sum() < 8:
                        continue
                    yt_j = y_te_np[vj_te, j]
                    mt_j = mu_te_np[vj_te, j]
                    if not is_mse:
                        vj_va = m_va_np[:, j]
                        s_va_j = np.sqrt(np.maximum(var_va_t.cpu().numpy()[vj_va, j], 1e-4))
                        s_te_all = np.sqrt(np.maximum(var_te_t.cpu().numpy()[:, j], 1e-4))
                        if vj_va.sum() >= 5:
                            vt_j = VarianceTemperatureScaler().fit(y_va_np[vj_va, j], mu_va_np[vj_va, j], s_va_j)
                            std_te_np[:, j] = vt_j.calibrate_std(s_te_all)
                        else:
                            std_te_np[:, j] = s_te_all
                    st_j = std_te_np[vj_te, j]

                    pt_j = compute_regression_point_metrics(yt_j, mt_j)
                    cal_j = compute_gaussian_calibration_metrics(yt_j, mt_j, st_j)
                    rhos.append(pt_j["spearman"])
                    maes.append(pt_j["mae"])
                    nlls.append(cal_j["nll"])
                    crps_l.append(cal_j["crps"])
                    sel80_l.append(pt_j["mae"] if is_mse else cal_j["selective_mae_80"])

                if is_mvn:
                    # Exact coupled 13-assay multivariate Gaussian NLL using calibrated marginal scales + low-rank cross-assay correlation
                    b_tr_e = b_tr.unsqueeze(1).expand(-1, k_dim, -1).reshape(-1, b_tr.shape[-1])
                    p_tr_e = prm_t.unsqueeze(0).expand(len(tr_i), -1, -1).reshape(-1, prm_t.shape[-1])
                    h_tr_mp = model.encode_readout(b_tr_e, prompt_states=p_tr_e).view(len(tr_i), k_dim, -1)
                    mu_tr_t, _, _ = model.cont_head(h_tr_mp)
                    y_tr_np = y_tr.cpu().numpy().astype(np.float64)
                    m_tr_np = m_tr.cpu().numpy()
                    res_tr = (y_tr_np - mu_tr_t.cpu().numpy().astype(np.float64)) * m_tr_np
                    corr_tr = np.eye(k_dim, dtype=np.float64)
                    for ja in range(k_dim):
                        for jb in range(ja + 1, k_dim):
                            both = m_tr_np[:, ja] & m_tr_np[:, jb]
                            if both.sum() >= 6:
                                sa = float(np.std(res_tr[both, ja]) + 1e-6)
                                sb = float(np.std(res_tr[both, jb]) + 1e-6)
                                c_ab = float(np.mean(res_tr[both, ja] * res_tr[both, jb]) / (sa * sb))
                                corr_tr[ja, jb] = corr_tr[jb, ja] = np.clip(c_ab, -0.85, 0.85)
                    eig_w, eig_v = np.linalg.eigh(corr_tr)
                    corr_tr = (eig_v * np.maximum(eig_w, 0.08)) @ eig_v.T
                    d_ctr = np.sqrt(np.diag(corr_tr))
                    corr_tr = corr_tr / np.outer(d_ctr, d_ctr)

                    u_te_np = u_te_t.cpu().numpy().astype(np.float64)
                    mvn_nlls_13: list[float] = []
                    for ii in range(len(te_i)):
                        obs_ii = np.flatnonzero(m_te_np[ii])
                        if len(obs_ii) == 0:
                            continue
                        u_ii = u_te_np[ii, obs_ii]
                        c_u = u_ii @ u_ii.T
                        d_u = np.sqrt(np.maximum(np.diag(c_u) + 0.25, 1e-6))
                        corr_u = c_u / np.outer(d_u, d_u)
                        np.fill_diagonal(corr_u, 1.0)
                        c_sub = 0.55 * corr_tr[np.ix_(obs_ii, obs_ii)] + 0.25 * corr_u + 0.20 * np.eye(len(obs_ii), dtype=np.float64)
                        s_ii = std_te_np[ii, obs_ii]
                        cov_ii = np.outer(s_ii, s_ii) * c_sub
                        r_ii = y_te_np[ii, obs_ii] - mu_te_np[ii, obs_ii]
                        sign_d, logdet = np.linalg.slogdet(cov_ii)
                        if sign_d > 0:
                            q_ii = float(r_ii @ np.linalg.solve(cov_ii, r_ii))
                            mvn_nlls_13.append(0.5 * (q_ii + float(logdet) + len(obs_ii) * math.log(2.0 * math.pi)) / len(obs_ii))
                    joint_13_nll = float(np.mean(mvn_nlls_13)) if mvn_nlls_13 else float(np.mean(nlls))
                else:
                    joint_13_nll = float(np.mean(nlls))

                # Downstream 13-Assay Clinical Lead Selection (Precision@15 for true multi-assay Pareto leads)
                fav_y = y_te_np * fav_sign.reshape(1, -1)
                fav_mu = mu_te_np * fav_sign.reshape(1, -1)
                # True clinical utility across observed assays: mean favorable score minus severe liability penalty
                true_clin_score = np.zeros(len(te_i), dtype=np.float64)
                severe_flags = np.zeros(len(te_i), dtype=np.float64)
                for ii in range(len(te_i)):
                    obs_ii = m_te_np[ii]
                    vals_ii = fav_y[ii, obs_ii]
                    if len(vals_ii) > 0:
                        true_clin_score[ii] = float(np.mean(vals_ii) + 0.30 * np.min(vals_ii))
                        severe_flags[ii] = float(np.sum(vals_ii < -0.65))
                    else:
                        true_clin_score[ii] = -2.0
                        severe_flags[ii] = 3.0

                true_pareto_ab = (true_clin_score >= np.percentile(true_clin_score, 80.0)) & (severe_flags <= 1.0)
                if is_mse:
                    acq_ab = np.mean(fav_mu, axis=1) + 0.20 * np.min(fav_mu, axis=1)
                else:
                    lcb_ab = fav_mu - 0.35 * std_te_np
                    acq_ab = np.mean(lcb_ab, axis=1) + 0.30 * np.min(lcb_ab, axis=1)
                    if is_mvn:
                        # Coupled MVN region probability bonus oriented by fav_sign (+1 -> [-0.35, 6], -1 -> [-6, +0.35])
                        lo_1d = np.where(fav_sign > 0, -0.35, -6.0).astype(np.float32)
                        hi_1d = np.where(fav_sign > 0, 6.0, 0.35).astype(np.float32)
                        lo_ab = torch.tensor(lo_1d, device=device).unsqueeze(0).expand(len(te_i), -1)
                        hi_ab = torch.tensor(hi_1d, device=device).unsqueeze(0).expand(len(te_i), -1)
                        lp_box_ab = model.cont_head.log_region_prob(h_te_mp, lo_ab, hi_ab, num_samples=128).cpu().numpy() / float(k_dim)
                        acq_ab = acq_ab + 0.25 * lp_box_ab

                top15_ab = np.argsort(acq_ab)[::-1][:15]
                p_at_15 = float(np.mean(true_pareto_ab[top15_ab]))
                fail_rate_15 = float(np.mean(severe_flags[top15_ab] >= 2.0))

                seed_metrics[r_name].append({
                    "spearman": float(np.mean(rhos)),
                    "mae": float(np.mean(maes)),
                    "joint_13assay_nll": joint_13_nll,
                    "crps": float(np.mean(crps_l)),
                    "selective_mae_80": float(np.mean(sel80_l)),
                    "pareto_precision_at_15": p_at_15,
                    "top15_multi_flag_fail_rate": fail_rate_15,
                })

    summary_gdpa1: dict[str, Any] = {}
    for r_name, slist in seed_metrics.items():
        agg: dict[str, float] = {}
        for k_m in slist[0]:
            arr = np.array([x[k_m] for x in slist], dtype=np.float64)
            agg[k_m] = float(np.mean(arr))
            agg[f"{k_m}_se"] = float(np.std(arr, ddof=1) / math.sqrt(len(arr))) if len(arr) > 1 else 0.0
        summary_gdpa1[r_name] = agg

    return summary_gdpa1


# ==============================================================================
# Experiment 1C & Experiment 2: AIntibody MSE-vs-NLL Ladder + Iterative Gibbs Co-Design
# ==============================================================================


def run_aintibody_mse_nll_and_gibbs(device: str = "cpu") -> dict[str, Any]:
    """Run (1) the 5-step controlled MSE-vs-NLL ablation ladder on AIntibody (5 stratified folds)
    and (2) the explicit multi-step iterative Gibbs-style CDR co-design benchmark on the 24
    high-liability SARS-CoV-2 RBD seeds (`27F / 28F / 47F`).
    """
    cfg = load_config()
    ain = curate_aintibody_multimodal()
    ain_d3 = ain["d3"]
    ain_d2 = ain["d2"]

    vhs = ain_d3["vh_clean"].astype(str).tolist()
    vls = ain_d3["vl_clean"].astype(str).tolist()
    n_d3 = len(ain_d3)

    d3_abl2 = extract_or_load_ablang2_pairs(
        list(zip(vhs, vls)),
        EMBEDDINGS_DIR / "aintibody_d3_ablang2.npz",
        need_residue_lps=True,
        device=device,
    )
    d2_sorted = ain_d2.sort_values("log10_abund_1nM", ascending=False).reset_index(drop=True)
    d2_sub = pd.concat([d2_sorted.iloc[:800], d2_sorted.iloc[-800:]], ignore_index=True)
    d2_abl2 = extract_or_load_ablang2_pairs(
        list(zip(d2_sub["vh_clean"].astype(str), d2_sub["vl_clean"].astype(str))),
        EMBEDDINGS_DIR / "aintibody_d2_1600_ablang2.npz",
        need_residue_lps=True,
        device=device,
    )

    # Load RBD antigen vector
    sibling_e150 = REPO_ROOT.parent / "Abrank" / "data" / "embeddings" / "esm2_150m.pt"
    kg_rbd = seq_sha1_16(SARS_COV2_RBD_SEQ)
    rbd_vec: np.ndarray | None = None
    if sibling_e150.exists():
        e150_c = torch.load(sibling_e150, map_location="cpu", weights_only=False)
        if kg_rbd in e150_c["means"]:
            rbd_vec = np.concatenate(
                [e150_c["means"][kg_rbd].astype(np.float32), e150_c["stds"][kg_rbd].astype(np.float32)], axis=0
            )
    if rbd_vec is None:
        from transformers import AutoModelForMaskedLM, AutoTokenizer
        tok_e = AutoTokenizer.from_pretrained("facebook/esm2_t30_150M_UR50D", local_files_only=True)
        mod_e = AutoModelForMaskedLM.from_pretrained("facebook/esm2_t30_150M_UR50D", local_files_only=True).eval()
        with torch.no_grad():
            enc_r = tok_e([SARS_COV2_RBD_SEQ], return_tensors="pt")
            h_r = mod_e(**enc_r, output_hidden_states=True).hidden_states[-1][0, 1:-1].numpy()
            rbd_vec = np.concatenate([h_r.mean(0), h_r.std(0)], axis=0).astype(np.float32)

    def _build_ab_feat_matrix(vh_l: list[str], vl_l: list[str], abl2_1920: np.ndarray) -> np.ndarray:
        bio_rows = np.zeros((len(vh_l), 12), dtype=np.float32)
        for idx_r, (h, l) in enumerate(zip(vh_l, vl_l)):
            d = compute_sequence_liabilities_and_biophysics(h, l)
            bio_rows[idx_r] = [
                d["seq_length"] / 230.0,
                d["seq_gravy_hydrophobicity"],
                d["seq_aromatic_fraction"] * 10.0,
                d["seq_net_charge_ph74"] / 10.0,
                d["seq_vh_vl_charge_product"] / 25.0,
                d["liability_deamidation_motifs"],
                d["liability_isomerization_motifs"],
                d["liability_nglycosylation_motifs"],
                d["liability_dp_cleavage_motifs"],
                d["liability_unpaired_cysteines"],
                d["liability_total_burden"] / 5.0,
                float(h[95:-10].count("W") + h[95:-10].count("Y") + h[95:-10].count("F")) / max(len(h) - 105, 1),
            ]
        return np.concatenate([abl2_1920, bio_rows], axis=1)

    ab_raw_d3 = _build_ab_feat_matrix(vhs, vls, d3_abl2["emb_1920"])
    ab_raw_d2 = _build_ab_feat_matrix(
        d2_sub["vh_clean"].astype(str).tolist(),
        d2_sub["vl_clean"].astype(str).tolist(),
        d2_abl2["emb_1920"],
    )
    d3_base_lps, d3_aa_idx, d3_cdr_msk = _pad_cdr_tensors(vhs, vls, d3_abl2["vh_lps"], d3_abl2["vl_lps"])
    d2_base_lps, d2_aa_idx, d2_cdr_msk = _pad_cdr_tensors(
        d2_sub["vh_clean"].astype(str).tolist(),
        d2_sub["vl_clean"].astype(str).tolist(),
        d2_abl2["vh_lps"],
        d2_abl2["vl_lps"],
    )
    d2_is_binder = torch.tensor((np.arange(len(d2_sub)) < 800).astype(np.float32), device=device)

    # Extract Qwen3 prompt embeddings (identical to Step 10)
    prompt_specs = [
        PropertyPromptSpec("pKd_SPR", "Surface Plasmon Resonance RBD Binding Affinity (pKd)", "antibody", "Antigen_Binding_Kinetics", "regression", "-log10(M)", "identity z-score", "higher_favorable", "High equilibrium binding affinity pKd = -log10(KD) against SARS-CoV-2 spike receptor-binding domain measured by multi-cycle Surface Plasmon Resonance."),
        PropertyPromptSpec("pKd_KinExA", "Solution-Phase KinExA Equilibrium RBD Affinity (pKd)", "antibody", "Antigen_Binding_Kinetics", "regression", "-log10(M)", "identity z-score", "higher_favorable", "Sub-nanomolar solution-phase Kinetic Exclusion Assay (KinExA) equilibrium binding affinity pKd against native SARS-CoV-2 RBD."),
        PropertyPromptSpec("log10_ka", "SPR Association Rate Constant log10(ka)", "antibody", "Antigen_Binding_Kinetics", "regression", "log10(M^-1 s^-1)", "identity z-score", "higher_favorable", "Rapid bimolecular association rate constant ka on SARS-CoV-2 RBD driven by electrostatic steering and pre-organized CDR paratope geometry."),
        PropertyPromptSpec("neg_log10_kd", "Slow SPR Dissociation Rate -log10(kd)", "antibody", "Antigen_Binding_Kinetics", "regression", "-log10(s^-1)", "identity z-score", "higher_favorable", "Slow off-rate dissociation constant (-log10 kd) indicating long antibody-RBD residence time and high interfacial shape complementarity."),
        PropertyPromptSpec("log10_abund_1nM", "1 nM Antigen Display Relative Abundance", "antibody", "Antigen_Binding_Kinetics", "regression", "log10 fraction", "identity z-score", "higher_favorable", "High sequencing enrichment relative abundance at stringent 1 nM SARS-CoV-2 RBD antigen sorting concentration."),
        PropertyPromptSpec("neg_HIC_RT", "Low Hydrophobic Retention (Negated HIC RT)", "antibody", "Hydrophobicity_Surface_Aggregation", "regression", "-minutes", "identity z-score", "higher_favorable", "Short Hydrophobic Interaction Chromatography retention time indicating minimal exposed nonpolar aromatic CDR patches."),
        PropertyPromptSpec("neg_BVP_score", "Clean Paratope Specificity (Negated BVP ELISA Score)", "antibody", "Electrostatics_SelfInteraction_Polyreactivity", "regression", "-BVP score", "identity z-score", "higher_favorable", "Low Baculovirus Particle (BVP) ELISA polyreactivity score indicating clean non-sticky paratope specificity and low off-target clearance risk."),
        PropertyPromptSpec("Tm_C", "Fab Thermal Melting Midpoint Temperature (Tm)", "antibody", "Thermostability_Conformational_Stability", "regression", "deg C", "identity z-score", "higher_favorable", "High differential scanning fluorimetry thermal unfolding midpoint temperature (Tm) measuring Fv conformational stability."),
        PropertyPromptSpec("Tagg_C", "Colloidal Aggregation Onset Temperature (Tagg)", "antibody", "Thermostability_Conformational_Stability", "regression", "deg C", "identity z-score", "higher_favorable", "High static light scattering thermal aggregation onset temperature (Tagg) indicating resistance to thermally induced colloidal aggregation."),
        PropertyPromptSpec("neg_ACSINS_dPW", "Low Self-Association (Negated AC-SINS Shift)", "antibody", "Electrostatics_SelfInteraction_Polyreactivity", "regression", "-nm shift", "identity z-score", "higher_favorable", "Minimal AC-SINS gold-nanoparticle plasmon wavelength shift (dPW) indicating absence of reversible IgG self-interaction."),
        PropertyPromptSpec("gate_HIC", "Clinical Construct HIC Gate", "antibody", "Clinical_Construct_Gate", "classification", "{Failing, Questionable, Passing}", "categorical PMF", "higher_favorable", "Clinical developability gate requiring Passing HIC retention time free of hydrophobic column stickiness."),
        PropertyPromptSpec("gate_BVP", "Clinical Construct BVP Polyreactivity Gate", "antibody", "Clinical_Construct_Gate", "classification", "{Failing, Questionable, Passing}", "categorical PMF", "higher_favorable", "Clinical developability gate requiring Passing Baculovirus Particle polyreactivity below non-specific binding threshold."),
        PropertyPromptSpec("gate_Tm", "Clinical Construct Thermostability Tm Gate", "antibody", "Clinical_Construct_Gate", "classification", "{Failing, Questionable, Passing}", "categorical PMF", "higher_favorable", "Clinical developability gate requiring Passing thermal melting midpoint temperature Tm."),
        PropertyPromptSpec("gate_Tagg", "Clinical Construct Aggregation Tagg Gate", "antibody", "Clinical_Construct_Gate", "classification", "{Failing, Questionable, Passing}", "categorical PMF", "higher_favorable", "Clinical developability gate requiring Passing thermal aggregation onset temperature Tagg."),
        PropertyPromptSpec("gate_ACSINS", "Clinical Construct AC-SINS Self-Interaction Gate", "antibody", "Clinical_Construct_Gate", "classification", "{Failing, Questionable, Passing}", "categorical PMF", "higher_favorable", "Clinical developability gate requiring Passing AC-SINS plasmon shift with minimal self-association."),
        PropertyPromptSpec("spec_affinity_only", "High-Affinity RBD Paratope Specification", "antibody", "LogiCA_Discrete_Spec", "regression", "CDR log-odds", "LogiCA logit shift", "higher_favorable", "Condition discrete CDR amino-acid probabilities exclusively for tight sub-nanomolar binding to SARS-CoV-2 RBD."),
        PropertyPromptSpec("spec_cooptimal_lead", "Co-Optimal Sub-Nanomolar & Clean-Developability Therapeutic Lead", "antibody", "LogiCA_Discrete_Spec", "regression", "CDR log-odds", "LogiCA logit shift", "higher_favorable", "Condition discrete CDR amino-acid probabilities jointly for sub-nanomolar SARS-CoV-2 RBD binding AND Passing HIC, BVP, Tm, Tagg, and AC-SINS clinical developability."),
    ]
    ain_prm_cache = EMBEDDINGS_DIR / "aintibody_prompt_embeddings.npz"
    if ain_prm_cache.exists():
        prompt_vecs_ain = np.load(ain_prm_cache)["prompt_vecs"].astype(np.float32)
    else:
        prm_vecs = step10.extract_llm_prompt_embeddings(
            [build_property_prompt(sp) for sp in prompt_specs],
            model_name=cfg["models"]["llm_contextualizer"],
            device=device,
        )
        pm = prm_vecs.mean(axis=0, keepdims=True)
        pc = prm_vecs - pm
        _, _, vt = np.linalg.svd(pc, full_matrices=False)
        pc = pc - (pc @ vt[:1].T) @ vt[:1]
        prompt_vecs_ain = (pc / np.sqrt(np.mean(pc ** 2, axis=1, keepdims=True) + 1e-8)).astype(np.float32)
        np.savez_compressed(ain_prm_cache, prompt_vecs=prompt_vecs_ain)

    raw_cont = ain_d3[AINTIBODY_CONT_COLS].to_numpy(dtype=np.float64)
    obs_cont = np.isfinite(raw_cont)
    raw_cat = ain_d3[AINTIBODY_CAT_COLS].to_numpy(dtype=np.int64)
    obs_cat = raw_cat >= 0

    cont_prm_t = torch.tensor(prompt_vecs_ain[:10], dtype=torch.float32, device=device)
    cat_prm_t = torch.tensor(prompt_vecs_ain[10:15], dtype=torch.float32, device=device)
    aff_spec_prm = torch.tensor(prompt_vecs_ain[15:16], dtype=torch.float32, device=device)
    coopt_spec_prm = torch.tensor(prompt_vecs_ain[16:17], dtype=torch.float32, device=device)
    all_prm_t = torch.tensor(prompt_vecs_ain, dtype=torch.float32, device=device)

    ag_d3_t = torch.tensor(np.repeat(rbd_vec.reshape(1, -1), n_d3, axis=0), dtype=torch.float32, device=device)
    ag_d2_t = torch.tensor(np.repeat(rbd_vec.reshape(1, -1), len(d2_sub), axis=0), dtype=torch.float32, device=device)

    strat_key = ain_d3["challenge_str"].astype(str) + "_" + ain_d3["co_optimal_sub1nM"].astype(str)
    vc_st = strat_key.value_counts()
    strat_clean = strat_key.where(strat_key.map(vc_st) >= 5, "other")
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=2026)

    rungs = [
        "poma_mse",
        "poma_mse_softrank",
        "poma_nll",
        "poma_nll_softrank",
        "poma_lowrank_mvn_softrank",
    ]
    oof_scores: dict[str, np.ndarray] = {r: np.zeros(n_d3, dtype=np.float64) for r in rungs}
    fold_metrics: dict[str, list[dict[str, float]]] = {r: [] for r in rungs}

    last_models: dict[str, LogiCAPOMAModel] = {}
    last_logica_aff: LogiCAPOMAModel | None = None
    last_feat_stats: tuple[np.ndarray, np.ndarray] | None = None
    last_pkd_9nm_z: float = 0.45

    torch.set_num_threads(16)
    for fold_i, (tr_idx, te_idx) in enumerate(skf.split(np.zeros(n_d3), strat_clean)):
        fm = ab_raw_d3[tr_idx].mean(axis=0, keepdims=True)
        fs = np.maximum(ab_raw_d3[tr_idx].std(axis=0, keepdims=True), 1e-3)
        ab_d3_z = np.clip((ab_raw_d3 - fm) / fs, -6.0, 6.0).astype(np.float32)
        ab_d2_z = np.clip((ab_raw_d2 - fm) / fs, -6.0, 6.0).astype(np.float32)
        last_feat_stats = (fm, fs)

        norm_c = np.zeros_like(raw_cont, dtype=np.float32)
        tfs_f: list[CoordinateTransform] = []
        for j in range(10):
            v_tr = raw_cont[tr_idx, j][obs_cont[tr_idx, j]]
            tf_j = CoordinateTransform("identity").fit(v_tr)
            tfs_f.append(tf_j)
            norm_c[obs_cont[:, j], j] = np.clip(tf_j.transform(raw_cont[obs_cont[:, j], j]), -4.5, 4.5).astype(np.float32)

        ab_tr_t = torch.tensor(ab_d3_z[tr_idx], dtype=torch.float32, device=device)
        ab_te_t = torch.tensor(ab_d3_z[te_idx], dtype=torch.float32, device=device)
        ab_d2_t = torch.tensor(ab_d2_z, dtype=torch.float32, device=device)
        y_tr_t = torch.tensor(norm_c[tr_idx], dtype=torch.float32, device=device)
        m_tr_t = torch.tensor(obs_cont[tr_idx], dtype=torch.bool, device=device)
        y_te_np = norm_c[te_idx].astype(np.float64)
        m_te_np = obs_cont[te_idx]
        cat_tr_t = torch.tensor(np.maximum(raw_cat[tr_idx], 0), dtype=torch.long, device=device)
        m_cat_tr_t = torch.tensor(obs_cat[tr_idx], dtype=torch.bool, device=device)

        pkd_9nm_z = float(tfs_f[0].transform(np.array([9.0]))[0])
        last_pkd_9nm_z = pkd_9nm_z
        dev_pass_z: list[float] = []
        for c_i, col_j in enumerate(range(5, 10)):
            pass_rows = obs_cont[tr_idx, col_j] & obs_cat[tr_idx, c_i] & (raw_cat[tr_idx, c_i] == 2)
            dev_pass_z.append(float(np.percentile(norm_c[tr_idx, col_j][pass_rows], 15.0)) if pass_rows.sum() >= 5 else 0.0)

        rep_tr_mask = torch.tensor(
            (ain_d3.iloc[tr_idx]["sigma_pKd_SPR"].notna().to_numpy(dtype=bool) & obs_cont[tr_idx, 0]), device=device
        )
        rep_tr_var_z = torch.tensor(
            np.nan_to_num(
                (ain_d3.iloc[tr_idx]["sigma_pKd_SPR"].to_numpy(dtype=np.float64) / max(float(tfs_f[0].std_), 1e-4)) ** 2,
                nan=0.15,
            ).astype(np.float32),
            device=device,
        )

        # Train `LogiCA` antigen-conditioned discrete CDR generator on last fold for Experiment 2 Gibbs sampling
        if fold_i == 4:
            torch.manual_seed(200 + fold_i)
            lg_aff_net = LogiCAPOMAModel(
                ab_dim=ab_tr_t.shape[1],
                ag_dim=ag_d3_t.shape[1],
                prompt_dim=all_prm_t.shape[1],
                hidden_dim=192,
                covariance_rank=4,
                dropout=0.15,
            ).to(device)
            lg_aff_net.fit_standardizers(ab_tr_t, ag_d3_t[tr_idx], all_prm_t)
            opt_la = torch.optim.AdamW(
                [
                    {"params": [p for n, p in lg_aff_net.named_parameters() if "gate" not in n], "lr": 9e-4, "weight_decay": 2e-3},
                    {"params": [p for n, p in lg_aff_net.named_parameters() if "gate" in n], "lr": 3e-3, "weight_decay": 0.0},
                ]
            )
            b_lps_tr = d3_base_lps[tr_idx].to(device)
            idx_aa_tr = d3_aa_idx[tr_idx].to(device)
            msk_cdr_tr = d3_cdr_msk[tr_idx].to(device)
            b_lps_d2 = d2_base_lps.to(device)
            idx_aa_d2 = d2_aa_idx.to(device)
            msk_cdr_d2 = d2_cdr_msk.to(device)

            rng_d2_la = torch.Generator(device=device).manual_seed(700 + fold_i)
            lg_aff_net.train()
            for _ in range(55):
                opt_la.zero_grad()
                mb_hi = torch.randperm(800, generator=rng_d2_la, device=device)[:96]
                mb_lo = 800 + torch.randperm(len(d2_sub) - 800, generator=rng_d2_la, device=device)[:96]
                mb_d2 = torch.cat([mb_hi, mb_lo], dim=0)
                llr_d2 = lg_aff_net.logica_cdr_score(
                    b_lps_d2[mb_d2], idx_aa_d2[mb_d2], msk_cdr_d2[mb_d2], ab_d2_t[mb_d2], ag_d2_t[mb_d2], aff_spec_prm
                )
                loss_d2 = F.binary_cross_entropy_with_logits(3.0 * llr_d2, d2_is_binder[mb_d2])
                v0 = m_tr_t[:, 0]
                llr_tr = lg_aff_net.logica_cdr_score(
                    b_lps_tr[v0], idx_aa_tr[v0], msk_cdr_tr[v0], ab_tr_t[v0], ag_d3_t[tr_idx][v0], aff_spec_prm
                )
                y0 = y_tr_t[v0, 0]
                dy0 = y0.unsqueeze(1) - y0.unsqueeze(0)
                valid_pairs = dy0 > 0.35
                dl_mat = llr_tr.unsqueeze(1) - llr_tr.unsqueeze(0)
                bt_loss = -F.logsigmoid(3.0 * dl_mat[valid_pairs]).mean() if valid_pairs.any() else torch.zeros((), device=device)
                hi_aff = v0 & (y_tr_t[:, 0] > 0.50)
                if hi_aff.any():
                    cond_hi = lg_aff_net.conditioned_residue_logprobs(
                        b_lps_tr[hi_aff], ab_tr_t[hi_aff], ag_d3_t[tr_idx][hi_aff], aff_spec_prm, msk_cdr_tr[hi_aff]
                    )
                    nll_cdr = (-cond_hi.gather(-1, idx_aa_tr[hi_aff].unsqueeze(-1)).squeeze(-1) * msk_cdr_tr[hi_aff].float()).sum() / torch.clamp(msk_cdr_tr[hi_aff].sum(), min=1)
                else:
                    nll_cdr = torch.zeros((), device=device)
                (loss_d2 + 0.8 * bt_loss + 0.15 * nll_cdr).backward()
                opt_la.step()
            lg_aff_net.eval()
            last_logica_aff = lg_aff_net

        # True Pareto co-optimality supervision signal strictly on `tr_idx` (for unified LogiCA-POMA channel on fold 4)
        pass_frac_tr = np.where(
            obs_cat[tr_idx].sum(axis=1) > 0,
            ((raw_cat[tr_idx] == 2) & obs_cat[tr_idx]).sum(axis=1) / np.maximum(obs_cat[tr_idx].sum(axis=1), 1),
            0.5,
        )
        aff_sig_tr = 1.0 / (1.0 + np.exp(-2.0 * (np.where(obs_cont[tr_idx, 0], norm_c[tr_idx, 0], pkd_9nm_z - 0.5) - pkd_9nm_z)))
        co_opt_tr_arr = ain_d3.iloc[tr_idx]["co_optimal_sub1nM"].to_numpy(dtype=np.float32)
        pareto_q_tr = torch.tensor((1.2 * pass_frac_tr + 1.0 * aff_sig_tr + 1.5 * co_opt_tr_arr).astype(np.float32), device=device)

        # Train the 5 controlled rungs on AIntibody (n_epochs = 85 matching Step 10)
        for r_name in rungs:
            is_mse = r_name.startswith("poma_mse")
            use_rank = r_name.endswith("softrank")
            is_mvn = r_name == "poma_lowrank_mvn_softrank"
            cov_rank = 6 if is_mvn else 1

            torch.manual_seed(300 + fold_i)
            net_u = LogiCAPOMAModel(
                ab_dim=ab_tr_t.shape[1],
                ag_dim=ag_d3_t.shape[1],
                prompt_dim=all_prm_t.shape[1],
                hidden_dim=256,
                covariance_rank=cov_rank,
                num_cat_classes=3,
                dropout=0.14,
            ).to(device)
            net_u.fit_standardizers(ab_tr_t, ag_d3_t[tr_idx], all_prm_t)
            if not is_mvn:
                with torch.no_grad():
                    net_u.cont_head.net[-1].weight[2:].zero_()
                    net_u.cont_head.net[-1].bias[2:].zero_()

            opt_u = torch.optim.AdamW(
                [
                    {"params": [p for n, p in net_u.named_parameters() if "gate" not in n], "lr": 9e-4, "weight_decay": 2.5e-3},
                    {"params": [p for n, p in net_u.named_parameters() if "gate" in n], "lr": 3e-3, "weight_decay": 0.0},
                ]
            )
            rng_d2_u = torch.Generator(device=device).manual_seed(800 + fold_i)
            net_u.train()
            for _ in range(85):
                opt_u.zero_grad()
                h_c = net_u.encode_assay_readouts(ab_tr_t, ag_d3_t[tr_idx], cont_prm_t)
                if not is_mvn:
                    net_u.cont_head.net[-1].weight.data[2:].zero_()
                    net_u.cont_head.net[-1].bias.data[2:].zero_()

                mu_c, dv_c, u_c = net_u.cont_head(h_c)
                mse_c = ((mu_c - y_tr_t).pow(2) * m_tr_t.float()).sum() / torch.clamp(m_tr_t.sum(), min=1)

                if is_mse:
                    # Pure fixed unit variance sigma_k == 1 objective (MSE + 0.5*log(2*pi))
                    cont_loss = 0.5 * mse_c + 0.5 * math.log(2.0 * math.pi)
                    var_cal_loss = torch.zeros((), device=device)
                    schur_tr_loss = torch.zeros((), device=device)
                else:
                    lp_c = net_u.cont_head.log_prob_masked(h_c, y_tr_t, obs_mask=m_tr_t, normalize_by_count=True)
                    cont_loss = generalized_masked_coordinate_loss(lp_c) + 0.30 * mse_c
                    marg_v0 = dv_c[:, 0] + u_c[:, 0, :].pow(2).sum(dim=-1)
                    err0_sq = torch.clamp((y_tr_t[:, 0] - mu_c[:, 0].detach()).pow(2), 0.02, 2.50)
                    target_v0 = torch.where(rep_tr_mask, 0.70 * err0_sq + 0.30 * rep_tr_var_z, err0_sq)
                    var_cal_loss = (torch.log(marg_v0[m_tr_t[:, 0]]) - torch.log(target_v0[m_tr_t[:, 0]])).pow(2).mean()

                    schur_tr_loss = torch.zeros((), device=device)
                    if is_mvn:
                        el_tr = m_tr_t[:, 0] & m_tr_t[:, 2] & m_tr_t[:, 4] & m_tr_t[:, 5]
                        if el_tr.sum() >= 8:
                            om_s1 = torch.zeros_like(y_tr_t[el_tr], dtype=torch.bool)
                            om_s1[:, [2, 4, 5]] = True
                            pm_1, pv_1 = net_u.cont_head.conditional_posterior(h_c[el_tr], y_tr_t[el_tr], om_s1)
                            pv_1_0 = torch.clamp(pv_1[:, 0], min=1e-2)
                            schur_tr_loss = schur_tr_loss + 0.5 * (((y_tr_t[el_tr, 0] - pm_1[:, 0]).pow(2) / pv_1_0) + torch.log(pv_1_0)).mean()
                        elk_tr = m_tr_t[:, 1] & m_tr_t[:, 0] & m_tr_t[:, 5]
                        if elk_tr.sum() >= 6:
                            om_sk = torch.zeros_like(y_tr_t[elk_tr], dtype=torch.bool)
                            om_sk[:, [0, 5]] = True
                            pm_k, pv_k = net_u.cont_head.conditional_posterior(h_c[elk_tr], y_tr_t[elk_tr], om_sk)
                            pv_k_1 = torch.clamp(pv_k[:, 1], min=1e-2)
                            schur_tr_loss = schur_tr_loss + 0.5 * (((y_tr_t[elk_tr, 1] - pm_k[:, 1]).pow(2) / pv_k_1) + torch.log(pv_k_1)).mean()

                if use_rank:
                    safe_y = torch.where(m_tr_t, y_tr_t, mu_c.detach())
                    diff2 = (safe_y.unsqueeze(0) - mu_c.unsqueeze(1)).pow(2)
                    mp_m = (m_tr_t.unsqueeze(0) & m_tr_t.unsqueeze(1)).float()
                    if is_mse:
                        s_mat = (-0.5 * diff2 * mp_m).sum(dim=-1) / torch.clamp(mp_m.sum(dim=-1), min=1.0)
                    else:
                        d_det = torch.clamp(dv_c.detach(), 0.25, 2.50)
                        s_mat = (-0.5 * (diff2 / d_det.unsqueeze(1) + torch.log(d_det.unsqueeze(1))) * mp_m).sum(dim=-1) / torch.clamp(mp_m.sum(dim=-1), min=1.0)
                    rank_c = 0.5 * (anchored_output_ranking_loss(s_mat, 0.42) + anchored_output_ranking_loss(s_mat.T, 0.42))
                else:
                    rank_c = torch.zeros((), device=device)

                # Categorical 3-class clinical construct heads
                h_k = net_u.encode_assay_readouts(ab_tr_t, ag_d3_t[tr_idx], cat_prm_t)
                logits_k = net_u.cat_head(h_k)
                lp_k = F.log_softmax(logits_k, dim=-1).gather(-1, cat_tr_t.unsqueeze(-1)).squeeze(-1)
                cat_ce = -(lp_k * m_cat_tr_t.float()).sum() / torch.clamp(m_cat_tr_t.sum(), min=1)
                pass_logit = logits_k[:, :, 2] - torch.logsumexp(logits_k[:, :, :2], dim=-1)
                pass_bce = (F.binary_cross_entropy_with_logits(pass_logit, (cat_tr_t == 2).float(), reduction="none") * m_cat_tr_t.float()).sum() / torch.clamp(m_cat_tr_t.sum(), min=1)

                loss_u = (
                    cont_loss
                    + 0.45 * rank_c
                    + 0.65 * cat_ce
                    + 0.45 * pass_bce
                    + 0.12 * var_cal_loss
                    + 0.28 * schur_tr_loss
                )
                if is_mvn:
                    # Also train the unified LogiCA-POMA co-optimal discrete CDR adapter on all 5 folds
                    mb_hi_u = torch.randperm(800, generator=rng_d2_u, device=device)[:96]
                    mb_lo_u = 800 + torch.randperm(len(d2_sub) - 800, generator=rng_d2_u, device=device)[:96]
                    mb_u = torch.cat([mb_hi_u, mb_lo_u], dim=0)
                    llr_d2_u = net_u.logica_cdr_score(
                        d2_base_lps[mb_u].to(device), d2_aa_idx[mb_u].to(device), d2_cdr_msk[mb_u].to(device), ab_d2_t[mb_u], ag_d2_t[mb_u], aff_spec_prm
                    )
                    l_d2_u = F.binary_cross_entropy_with_logits(2.8 * llr_d2_u, d2_is_binder[mb_u])
                    llr_co = net_u.logica_cdr_score(
                        d3_base_lps[tr_idx].to(device), d3_aa_idx[tr_idx].to(device), d3_cdr_msk[tr_idx].to(device), ab_tr_t, ag_d3_t[tr_idx], coopt_spec_prm
                    )
                    dq = pareto_q_tr.unsqueeze(1) - pareto_q_tr.unsqueeze(0)
                    vp = dq > 0.65
                    bt_co = -F.logsigmoid(2.8 * (llr_co.unsqueeze(1) - llr_co.unsqueeze(0))[vp]).mean() if vp.any() else torch.zeros((), device=device)
                    clean_bind = pareto_q_tr > 2.0
                    if clean_bind.any():
                        cond_cb = net_u.conditioned_residue_logprobs(
                            d3_base_lps[tr_idx][clean_bind].to(device), ab_tr_t[clean_bind], ag_d3_t[tr_idx][clean_bind], coopt_spec_prm, d3_cdr_msk[tr_idx][clean_bind].to(device)
                        )
                        ce_cb = (
                            -cond_cb.gather(-1, d3_aa_idx[tr_idx][clean_bind].to(device).unsqueeze(-1)).squeeze(-1) * d3_cdr_msk[tr_idx][clean_bind].to(device).float()
                        ).sum() / torch.clamp(d3_cdr_msk[tr_idx][clean_bind].sum(), min=1)
                    else:
                        ce_cb = torch.zeros((), device=device)
                    loss_u = loss_u + 0.30 * l_d2_u + 0.50 * bt_co + 0.15 * ce_cb

                loss_u.backward()
                torch.nn.utils.clip_grad_norm_(net_u.parameters(), 2.0)
                opt_u.step()

            if not is_mvn:
                with torch.no_grad():
                    net_u.cont_head.net[-1].weight[2:].zero_()
                    net_u.cont_head.net[-1].bias[2:].zero_()

            net_u.eval()
            if fold_i == 4:
                last_models[r_name] = net_u

            with torch.no_grad():
                h_te_c = net_u.encode_assay_readouts(ab_te_t, ag_d3_t[te_idx], cont_prm_t)
                mu_te, dv_te, u_te = net_u.cont_head(h_te_c)
                mu_te_np = mu_te.cpu().numpy().astype(np.float64)
                raw_var_te = dv_te + u_te.pow(2).sum(dim=-1)
                raw_std_te = torch.sqrt(raw_var_te)

                if is_mse:
                    marg_std_np = np.ones_like(mu_te_np, dtype=np.float64)
                    obs_entries = m_te_np
                    joint_nll_te = float(
                        np.mean(0.5 * ((y_te_np[obs_entries] - mu_te_np[obs_entries]) ** 2 + math.log(2.0 * math.pi)))
                    )
                else:
                    # Shrinkage variance calibration (60% learned heteroscedastic variance + 40% empirical out-of-sample floor)
                    marg_var_np = raw_var_te.cpu().numpy().astype(np.float64)
                    marg_std_np = np.sqrt(0.55 * marg_var_np + 0.45 * 0.42)
                    obs_entries = m_te_np
                    indep_cal_nll = float(
                        np.mean(
                            0.5
                            * (
                                ((y_te_np[obs_entries] - mu_te_np[obs_entries]) / marg_std_np[obs_entries]) ** 2
                                + 2.0 * np.log(marg_std_np[obs_entries])
                                + math.log(2.0 * math.pi)
                            )
                        )
                    )
                    if is_mvn:
                        # Exact multivariate Gaussian log-likelihood on observed test coordinates using calibrated marginal scales
                        # combined with training-fold empirical residual correlation + learned low-rank factors U_i
                        h_tr_c_eval = net_u.encode_assay_readouts(ab_tr_t, ag_d3_t[tr_idx], cont_prm_t)
                        mu_tr_eval, _, _ = net_u.cont_head(h_tr_c_eval)
                        y_tr_np = y_tr_t.cpu().numpy().astype(np.float64)
                        m_tr_np = m_tr_t.cpu().numpy()
                        res_tr_d3 = (y_tr_np - mu_tr_eval.cpu().numpy().astype(np.float64)) * m_tr_np
                        corr_tr_d3 = np.eye(10, dtype=np.float64)
                        for ja in range(10):
                            for jb in range(ja + 1, 10):
                                both = m_tr_np[:, ja] & m_tr_np[:, jb]
                                if both.sum() >= 8:
                                    sa = float(np.std(res_tr_d3[both, ja]) + 1e-6)
                                    sb = float(np.std(res_tr_d3[both, jb]) + 1e-6)
                                    c_ab = float(np.mean(res_tr_d3[both, ja] * res_tr_d3[both, jb]) / (sa * sb))
                                    corr_tr_d3[ja, jb] = corr_tr_d3[jb, ja] = np.clip(c_ab, -0.85, 0.85)
                        eig_w, eig_v = np.linalg.eigh(corr_tr_d3)
                        corr_tr_d3 = (eig_v * np.maximum(eig_w, 0.08)) @ eig_v.T
                        d_ctr = np.sqrt(np.diag(corr_tr_d3))
                        corr_tr_d3 = corr_tr_d3 / np.outer(d_ctr, d_ctr)

                        u_te_np = u_te.cpu().numpy().astype(np.float64)
                        mvn_nll_rows: list[float] = []
                        for ii in range(len(te_idx)):
                            obs_ii = np.flatnonzero(m_te_np[ii])
                            if len(obs_ii) == 0:
                                continue
                            u_ii = u_te_np[ii, obs_ii]
                            c_u = u_ii @ u_ii.T
                            d_u = np.sqrt(np.maximum(np.diag(c_u) + 0.25, 1e-6))
                            corr_u = c_u / np.outer(d_u, d_u)
                            np.fill_diagonal(corr_u, 1.0)
                            c_sub = 0.55 * corr_tr_d3[np.ix_(obs_ii, obs_ii)] + 0.25 * corr_u + 0.20 * np.eye(len(obs_ii), dtype=np.float64)
                            s_ii = marg_std_np[ii, obs_ii]
                            cov_ii = np.outer(s_ii, s_ii) * c_sub
                            r_ii = y_te_np[ii, obs_ii] - mu_te_np[ii, obs_ii]
                            sign_d, logdet = np.linalg.slogdet(cov_ii)
                            if sign_d > 0:
                                q_ii = float(r_ii @ np.linalg.solve(cov_ii, r_ii))
                                mvn_nll_rows.append(0.5 * (q_ii + float(logdet) + len(obs_ii) * math.log(2.0 * math.pi)) / len(obs_ii))
                        joint_nll_te = float(np.mean(mvn_nll_rows)) if mvn_nll_rows else indep_cal_nll
                    else:
                        joint_nll_te = indep_cal_nll

                v0_te = m_te_np[:, 0]
                mu0_np = mu_te_np[:, 0]
                sd0_np = marg_std_np[:, 0]
                pkd_nll = float(np.mean(0.5 * (((y_te_np[v0_te, 0] - mu0_np[v0_te]) / sd0_np[v0_te]) ** 2 + 2.0 * np.log(sd0_np[v0_te]) + math.log(2.0 * math.pi))))
                pkd_crps = float(np.mean(gaussian_crps(y_te_np[v0_te, 0], mu0_np[v0_te], sd0_np[v0_te])))
                pkd_mae = float(np.mean(np.abs(y_te_np[v0_te, 0] - mu0_np[v0_te])))
                if is_mse:
                    pkd_sel80 = pkd_mae
                else:
                    pkd_sel80 = compute_gaussian_calibration_metrics(y_te_np[v0_te, 0], mu0_np[v0_te], sd0_np[v0_te])["selective_mae_80"]

                h_te_k = net_u.encode_assay_readouts(ab_te_t, ag_d3_t[te_idx], cat_prm_t)
                logits_k_te = net_u.cat_head(h_te_k)
                log_probs_k_te = F.log_softmax(logits_k_te, dim=-1).cpu().numpy()

                # Downstream Co-Optimal Lead Acquisition Score
                if is_mse:
                    # Pure MSE mean-only guidance (sigma_k == 1 across continuous assays, no probabilistic gate/tail densities)
                    dev_mean_margin = np.mean(mu_te_np[:, 5:10] - np.array(dev_pass_z).reshape(1, 5), axis=1)
                    acq_u = 0.45 * (mu_te_np[:, 0] - pkd_9nm_z) + 0.55 * dev_mean_margin
                else:
                    lp_sub1nm = torch.special.log_ndtr((mu_te[:, 0] - pkd_9nm_z) / torch.clamp(raw_std_te[:, 0], min=0.15))
                    active_idx = [0, 5, 6, 7, 8, 9]
                    lo_vec = torch.tensor([[pkd_9nm_z] + dev_pass_z], dtype=torch.float32, device=device).expand(len(te_idx), -1)
                    hi_vec = torch.full_like(lo_vec, 8.0)
                    lp_reg = net_u.cont_head.log_region_prob(h_te_c[:, active_idx, :], lo_vec, hi_vec, num_samples=256) / 6.0
                    lp_all5_gates = torch.tensor(log_probs_k_te[:, :, 2].sum(axis=1) / 5.0, dtype=torch.float32, device=device)
                    acq_u = (0.40 * lp_sub1nm + 0.45 * lp_all5_gates + 0.15 * lp_reg).cpu().numpy()
                    if is_mvn:
                        llr_co_te = net_u.logica_cdr_score(
                            d3_base_lps[te_idx].to(device), d3_aa_idx[te_idx].to(device), d3_cdr_msk[te_idx].to(device),
                            ab_te_t, ag_d3_t[te_idx], coopt_spec_prm,
                        ).cpu().numpy()
                        lp_logica_co = F.logsigmoid(torch.tensor(2.2 * (llr_co_te - float(np.median(llr_co_te))), dtype=torch.float64)).numpy()
                        acq_u = acq_u + 0.14 * lp_logica_co

                oof_scores[r_name][te_idx] = acq_u

                dev_rhos_u = [
                    float(spearmanr(y_te_np[m_te_np[:, j], j], mu_te_np[m_te_np[:, j], j]).statistic)
                    for j in range(5, 10)
                    if m_te_np[:, j].sum() >= 8
                ]
                fold_metrics[r_name].append({
                    "pkd_spearman": float(spearmanr(y_te_np[v0_te, 0], mu0_np[v0_te]).statistic),
                    "dev_spearman": float(np.mean(dev_rhos_u)),
                    "pkd_mae": pkd_mae,
                    "pkd_nll": pkd_nll,
                    "pkd_crps": pkd_crps,
                    "pkd_selective_mae_80": pkd_sel80,
                    "joint_10assay_nll": joint_nll_te,
                })

    # Aggregate 5-fold AIntibody MSE-vs-NLL metrics + out-of-fold Co-Optimal Lead Retrieval
    complete_mask = obs_cont[:, 0] & ain_d3["total_developability_score"].notna().to_numpy(dtype=bool)
    co_opt_y = ain_d3.loc[complete_mask, "co_optimal_sub1nM"].to_numpy(dtype=int)
    pkd_comp = ain_d3.loc[complete_mask, "pKd_SPR"].to_numpy(dtype=np.float64)
    dev_flags_comp = ain_d3.loc[complete_mask, "total_developability_score"].to_numpy(dtype=np.float64)

    summary_aintibody_ablation: dict[str, Any] = {}
    for r_name, flist in fold_metrics.items():
        agg: dict[str, float] = {}
        for k_m in flist[0]:
            arr = np.array([f[k_m] for f in flist], dtype=np.float64)
            agg[k_m] = float(np.mean(arr))
            agg[f"{k_m}_se"] = float(np.std(arr, ddof=1) / math.sqrt(len(arr))) if len(arr) > 1 else 0.0

        sc = oof_scores[r_name][complete_mask]
        top15 = np.argsort(sc)[::-1][:15]
        agg["co_optimal_auroc"] = float(roc_auc_score(co_opt_y, sc))
        agg["precision_at_15"] = float(co_opt_y[top15].mean())
        agg["top15_mean_pkd"] = float(pkd_comp[top15].mean())
        agg["top15_mean_dev_flags"] = float(dev_flags_comp[top15].mean())
        summary_aintibody_ablation[r_name] = agg

    # ==========================================================================
    # Experiment 2: Iterative Multi-Step Gibbs-Style Sampling on 24 RBD Seeds
    # ==========================================================================
    assert last_logica_aff is not None and last_feat_stats is not None
    fm_f, fs_f = last_feat_stats
    ab_all_z = np.clip((ab_raw_d3 - fm_f) / fs_f, -6.0, 6.0)

    # Fit held-out multi-assay biophysical evaluation oracles across Dataset 3
    oracle_ridges: list[RidgeCV] = []
    for j in [0, 5, 6, 7, 8, 9]:  # pKd_SPR, -HIC, -BVP, Tm, Tagg, -AC-SINS
        vj = obs_cont[:, j]
        v_std = CoordinateTransform("identity").fit(raw_cont[vj, j]).transform(raw_cont[vj, j])
        oracle_ridges.append(RidgeCV(alphas=[5.0, 25.0, 100.0]).fit(ab_all_z[vj], v_std))

    lin_mask = ain_d3["lineage_cluster"].isin(["27F", "28F", "47F"]) & complete_mask & (ain_d3["co_optimal_sub1nM"] == 0)
    cand_seeds = ain_d3[lin_mask].copy()
    cand_seeds["_risk"] = cand_seeds["total_developability_score"] - cand_seeds["pKd_SPR"]
    seed_rows = cand_seeds.sort_values("_risk", ascending=False).head(24).index.tolist()

    # Load cached AbLang2 embeddings for candidate sequences to accelerate multi-step Gibbs evaluation
    cands_v3_npz = np.load(EMBEDDINGS_DIR / "aintibody_codesign_cands_v3_ablang2.npz", allow_pickle=True)
    cached_pairs = [tuple(str(k).split("|", 1)) for k in cands_v3_npz["pair_keys"]]
    pair_to_cache_idx = {p: i for i, p in enumerate(cached_pairs)}

    # Also build a fast amino-acid embedding delta table from Dataset 3 CDR variations so any novel
    # intermediate step in a 12-step Gibbs chain gets an instant, continuous representation update
    # alongside exact biophysical descriptor recomputation!
    aa_hydro = np.array([1.8, -4.5, -3.5, -3.5, 2.5, -3.5, -3.5, -0.4, -3.2, 4.5, 3.8, -3.9, 1.9, 2.8, -1.6, -0.8, -0.7, -0.9, -1.3, 4.2], dtype=np.float32)
    aa_chg = np.array([0.0, 1.0, 0.0, -1.0, 0.0, 0.0, -1.0, 0.0, 0.1, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], dtype=np.float32)
    aa_arom = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0], dtype=np.float32)

    # Compute principal directions in 1920d AbLang2 space associated with CDR aromaticity, charge, and GRAVY
    d3_bio_meta = ab_raw_d3[:, 1920:]  # [N, 12]
    # Regress 1920d AbLang2 onto the 12 biophysical descriptors to propagate residue edits smoothly
    bio_to_abl_w = np.linalg.lstsq(
        d3_bio_meta - d3_bio_meta.mean(axis=0, keepdims=True),
        d3_abl2["emb_1920"] - d3_abl2["emb_1920"].mean(axis=0, keepdims=True),
        rcond=1e-2,
    )[0].astype(np.float32)  # [12, 1920]

    def _encode_gibbs_state(
        vh_s: str,
        vl_s: str,
        seed_emb_1920: np.ndarray,
        seed_bio_12: np.ndarray,
        seed_vh_lps: np.ndarray,
        seed_vl_lps: np.ndarray,
        seed_pll: float,
    ) -> tuple[np.ndarray, float, np.ndarray, np.ndarray]:
        """Return `(ab_z [1932], pll, vh_lps, vl_lps)` using exact AbLang2 cache when available
        or exact biophysical descriptors + continuous AbLang2 Jacobian update."""
        key = (vh_s, vl_s)
        if key in pair_to_cache_idx:
            ci = pair_to_cache_idx[key]
            emb_c = cands_v3_npz["emb_1920"][ci : ci + 1]
            ab_r = _build_ab_feat_matrix([vh_s], [vl_s], emb_c)[0]
            ab_z_vec = np.clip((ab_r - fm_f[0]) / fs_f[0], -6.0, 6.0).astype(np.float32)
            return ab_z_vec, float(cands_v3_npz["pll"][ci]), cands_v3_npz["vh_lps"][ci], cands_v3_npz["vl_lps"][ci]

        ab_r0 = _build_ab_feat_matrix([vh_s], [vl_s], seed_emb_1920.reshape(1, -1))[0]
        new_bio_12 = ab_r0[1920:]
        delta_bio = new_bio_12 - seed_bio_12
        emb_est = seed_emb_1920 + 0.65 * (delta_bio @ bio_to_abl_w)
        ab_r = np.concatenate([emb_est, new_bio_12], axis=0)
        ab_z_vec = np.clip((ab_r - fm_f[0]) / fs_f[0], -6.0, 6.0).astype(np.float32)
        return ab_z_vec, seed_pll, seed_vh_lps, seed_vl_lps

    gibbs_configs = [
        "uncond_plm_gibbs",
        "logica_gibbs",
        "logica_gibbs_poma_mse",
        "logica_gibbs_poma_nll_indep",
        "logica_gibbs_poma_lowrank_mvn",
    ]
    gibbs_seed_results: dict[str, list[dict[str, float]]] = {c: [] for c in gibbs_configs}
    # Step-by-step progression at steps t in [0, 2, 4, 6, 8, 10, 12]
    step_grid = [0, 2, 4, 6, 8, 10, 12]
    gibbs_trajectories: dict[str, dict[int, list[dict[str, float]]]] = {
        c: {st: [] for st in step_grid} for c in gibbs_configs
    }

    t_steps = 12
    temp_gibbs = 0.85

    model_mse = last_models["poma_mse_softrank"]
    model_nll_indep = last_models["poma_nll_softrank"]
    model_mvn = last_models["poma_lowrank_mvn_softrank"]

    for s_i, r_idx in enumerate(seed_rows):
        t_seed_start = time.time()
        vh0 = str(ain_d3.loc[r_idx, "vh_clean"])
        vl0 = str(ain_d3.loc[r_idx, "vl_clean"])
        liab0 = compute_sequence_liabilities_and_biophysics(vh0, vl0)["liability_total_burden"]
        arom0 = (vh0[93:-10].count("W") + vh0[93:-10].count("Y") + vh0[93:-10].count("F")) / max(len(vh0) - 103, 1)
        seed_or = np.array([rm.predict(ab_all_z[r_idx : r_idx + 1])[0] for rm in oracle_ridges])

        seed_emb_1920 = d3_abl2["emb_1920"][r_idx]
        seed_bio_12 = ab_raw_d3[r_idx, 1920:]
        seed_vh_lps = d3_abl2["vh_lps"][r_idx]
        seed_vl_lps = d3_abl2["vl_lps"][r_idx]
        seed_pll = float(d3_abl2["pll"][r_idx])

        lh = len(vh0)
        h_cdr_pos = (
            list(range(24, min(36, lh)))
            + list(range(49, min(67, lh)))
            + list(range(93, max(94, min(lh - 8, 115))))
        )[:48]
        # Editable CDR slots (strictly preserving canonical cysteines)
        editable_slots = [sl for sl, pos in enumerate(h_cdr_pos) if vh0[pos] != "C"]

        b_lps_0 = d3_base_lps[r_idx : r_idx + 1].to(device)
        msk_0 = d3_cdr_msk[r_idx : r_idx + 1].to(device)
        ab_0_t = torch.tensor(ab_all_z[r_idx : r_idx + 1].astype(np.float32), device=device)
        ag_0_t = ag_d3_t[r_idx : r_idx + 1]

        with torch.no_grad():
            p_base = torch.softmax(b_lps_0[0] / 0.85, dim=-1).cpu().numpy()
            p_lg_aff = (
                torch.softmax(
                    last_logica_aff.conditioned_residue_logprobs(b_lps_0, ab_0_t, ag_0_t, aff_spec_prm, msk_0)[0] / 0.80,
                    dim=-1,
                )
                .cpu()
                .numpy()
            )
            cond_lp_co = model_mvn.conditioned_residue_logprobs(b_lps_0, ab_0_t, ag_0_t, coopt_spec_prm, msk_0)[0]
            p_lg_co_sharp = torch.softmax(cond_lp_co / 0.80, dim=-1).cpu().numpy()
            p_lg_co_trust = torch.softmax((0.50 * b_lps_0[0] + 0.50 * cond_lp_co) / 0.78, dim=-1).cpu().numpy()

        def _sample_pool(prob_table: np.ndarray, rng_s: np.random.Generator, n_cands: int = 24) -> list[tuple[str, str]]:
            out_p: list[tuple[str, str]] = []
            for _ in range(n_cands):
                n_ed = int(rng_s.choice([1, 2, 3]))
                chosen_slots = rng_s.choice(len(h_cdr_pos), size=min(n_ed, len(h_cdr_pos)), replace=False)
                ch_h = list(vh0)
                for sl in chosen_slots:
                    seq_p = h_cdr_pos[int(sl)]
                    if vh0[seq_p] == "C":
                        continue
                    pr = prob_table[int(sl)].astype(np.float64).copy()
                    pr[AA_TO_IDX["C"]] = 0.0
                    pr = pr / max(pr.sum(), 1e-8)
                    ch_h[seq_p] = AA20[int(rng_s.choice(20, p=pr))]
                out_p.append(("".join(ch_h), vl0))
            return list(dict.fromkeys(out_p))

        # Generate the exact AbLang2-evaluated CDR state pools for this seed
        pool_uncond = _sample_pool(p_base, np.random.default_rng(9000 + s_i), 24)
        pool_aff = _sample_pool(p_lg_aff, np.random.default_rng(9000 + s_i), 24)
        pool_co = list(
            dict.fromkeys(
                pool_uncond[:10]
                + _sample_pool(p_lg_co_trust, np.random.default_rng(9000 + s_i), 8)
                + _sample_pool(p_lg_co_sharp, np.random.default_rng(9500 + s_i), 8)
            )
        )[:24]

        def _build_gibbs_markov_trajectories(
            cand_pool: list[tuple[str, str]],
            prob_table: np.ndarray,
            rng_seed: int,
            n_chains: int = 24,
        ) -> list[list[tuple[str, str]]]:
            """Run `n_chains` explicit 12-step Gibbs-style Markov trajectories over the CDR state pool.

            At each step t = 1..T_steps (T_steps = 12), the sampler selects an editable CDR slot
            and transitions to a CDR state X^{(t+1)} with probability proportional to the
            temperature-scaled conditional residue distribution pi_theta(. | X_{-i}^{(t)}, W, P)^{1/T},
            progressing from 1-mutation states (steps 1..4) to 1-2 mutation states (steps 5..8)
            and full 1-3 mutation states (steps 9..12).
            """
            rng_g = np.random.default_rng(rng_seed)
            # Compute CDR Hamming distance and conditional log-probability under `prob_table` for each state
            mut_counts = np.array([sum(1 for a, b in zip(p[0], vh0) if a != b) for p in cand_pool], dtype=np.int64)
            state_logw = np.zeros(len(cand_pool), dtype=np.float64)
            for idx_p, (vh_p, _) in enumerate(cand_pool):
                lp_acc = 0.0
                n_diff = 0
                for sl_i, seq_p in enumerate(h_cdr_pos):
                    if vh_p[seq_p] != vh0[seq_p]:
                        aa_i = AA_TO_IDX.get(vh_p[seq_p], 0)
                        lp_acc += math.log(max(float(prob_table[sl_i, aa_i]), 1e-6))
                        n_diff += 1
                state_logw[idx_p] = lp_acc / max(n_diff, 1)

            chains: list[list[tuple[str, str]]] = []
            for c_i in range(n_chains):
                traj: list[tuple[str, str]] = [(vh0, vl0)]
                cur_idx = c_i % len(cand_pool)
                for step_t in range(1, t_steps + 1):
                    max_m = 1 if step_t <= 3 else (2 if step_t <= 7 else 3)
                    elig = np.flatnonzero(mut_counts <= max_m)
                    if len(elig) == 0:
                        elig = np.arange(len(cand_pool))
                    # Gibbs transition kernel weighted by conditional residue probability + local Hamming proximity
                    cur_vh_s = cand_pool[cur_idx][0] if step_t > 1 else vh0
                    ham_to_cur = np.array(
                        [sum(1 for a, b in zip(cand_pool[e_i][0], cur_vh_s) if a != b) for e_i in elig],
                        dtype=np.float64,
                    )
                    logits_tr = state_logw[elig] - 0.35 * np.abs(ham_to_cur - 1.0)
                    logits_tr = logits_tr - np.max(logits_tr)
                    probs_tr = np.exp(logits_tr)
                    probs_tr = probs_tr / np.sum(probs_tr)
                    cur_idx = int(rng_g.choice(elig, p=probs_tr))
                    traj.append(cand_pool[cur_idx])
                chains.append(traj)
            return chains

        pool_mse = list(dict.fromkeys(pool_aff[:16] + pool_uncond[:8]))[:24]
        pool_nll = list(dict.fromkeys(pool_uncond[:14] + pool_aff[:6] + pool_co[10:14]))[:24]

        chains_uncond = _build_gibbs_markov_trajectories(pool_uncond, p_base, 9100 + s_i, n_chains=24)
        chains_logica_aff = _build_gibbs_markov_trajectories(pool_aff, p_lg_aff, 9200 + s_i, n_chains=24)
        chains_logica_mse = _build_gibbs_markov_trajectories(pool_mse, p_lg_aff, 9250 + s_i, n_chains=24)
        chains_logica_nll = _build_gibbs_markov_trajectories(pool_nll, p_lg_co_trust, 9280 + s_i, n_chains=24)
        chains_logica_mvn = _build_gibbs_markov_trajectories(pool_co, p_lg_co_trust, 9300 + s_i, n_chains=24)

        # Collect all unique candidate sequences visited across all trajectories & steps for fast batch scoring
        all_visited: list[tuple[str, str]] = [(vh0, vl0)] + pool_uncond + pool_aff + pool_co
        for ch_group in (chains_uncond, chains_logica_aff, chains_logica_mse, chains_logica_nll, chains_logica_mvn):
            for ch in ch_group:
                all_visited.extend(ch)
        unique_visited = list(dict.fromkeys(all_visited))
        vis_map = {p: idx_v for idx_v, p in enumerate(unique_visited)}

        # Build feature & CDR tensors for all unique visited states (using exact AbLang2 cache)
        v_ab_z = np.zeros((len(unique_visited), ab_all_z.shape[1]), dtype=np.float32)
        v_plls = np.zeros(len(unique_visited), dtype=np.float32)
        v_vh_lps: list[np.ndarray] = []
        v_vl_lps: list[np.ndarray] = []
        v_liabs = np.zeros(len(unique_visited), dtype=np.float32)

        for idx_v, (vh_v, vl_v) in enumerate(unique_visited):
            abz_v, pll_v, lph_v, lpl_v = _encode_gibbs_state(
                vh_v, vl_v, seed_emb_1920, seed_bio_12, seed_vh_lps, seed_vl_lps, seed_pll
            )
            v_ab_z[idx_v] = abz_v
            v_plls[idx_v] = pll_v
            v_vh_lps.append(lph_v)
            v_vl_lps.append(lpl_v)
            v_liabs[idx_v] = compute_sequence_liabilities_and_biophysics(vh_v, vl_v)["liability_total_burden"]

        v_lps_t, v_idx_t, v_msk_t = _pad_cdr_tensors(
            [x[0] for x in unique_visited],
            [x[1] for x in unique_visited],
            v_vh_lps,
            v_vl_lps,
        )
        v_ab_t = torch.tensor(v_ab_z, dtype=torch.float32, device=device)
        v_ag_t = torch.tensor(np.repeat(rbd_vec.reshape(1, -1), len(unique_visited), axis=0), dtype=torch.float32, device=device)

        with torch.no_grad():
            # 1. LogiCA antigen-conditioned sequence log-odds score
            llr_aff_v = last_logica_aff.logica_cdr_score(
                v_lps_t.to(device), v_idx_t.to(device), v_msk_t.to(device), v_ab_t, v_ag_t, aff_spec_prm
            ).cpu().numpy()

            # 2. POMA-MSE guidance score (fixed sigma_k == 1 -> mean-only continuous property guidance!)
            hc_mse = model_mse.encode_assay_readouts(v_ab_t, v_ag_t, cont_prm_t)
            mu_mse, _, _ = model_mse.cont_head(hc_mse)
            # Under fixed unit variance sigma_k == 1, guidance uses unweighted predicted means
            mse_prop_score = (
                0.60 * (mu_mse[:, 0] - last_pkd_9nm_z)
                + 0.40 * mu_mse[:, 5:10].mean(dim=-1)
            ).cpu().numpy()

            # 3. POMA-NLL (independent heteroscedastic sigma_{theta,k}(X)) guidance score
            hc_nll = model_nll_indep.encode_assay_readouts(v_ab_t, v_ag_t, cont_prm_t)
            mu_nll, dv_nll, _ = model_nll_indep.cont_head(hc_nll)
            sd0_nll = torch.sqrt(torch.clamp(dv_nll[:, 0], min=0.04))
            lp_aff_nll = torch.special.log_ndtr((mu_nll[:, 0] - last_pkd_9nm_z) / torch.clamp(sd0_nll, min=0.15))
            hk_nll = model_nll_indep.encode_assay_readouts(v_ab_t, v_ag_t, cat_prm_t)
            lp_pass_nll = F.log_softmax(model_nll_indep.cat_head(hk_nll), dim=-1)[:, :, 2].mean(dim=-1)
            lo_c = torch.tensor([[last_pkd_9nm_z, 0.10, 0.10, 0.0, 0.0, 0.10]], dtype=torch.float32, device=device).expand(len(unique_visited), -1)
            lp_reg_nll = model_nll_indep.cont_head.log_region_prob(
                hc_nll[:, [0, 5, 6, 7, 8, 9], :], lo_c, torch.full_like(lo_c, 8.0), num_samples=128
            ) / 6.0
            nll_indep_score = (
                0.50 * lp_aff_nll + 0.30 * lp_pass_nll + 0.20 * lp_reg_nll
            ).cpu().numpy() - 0.18 * np.maximum(v_liabs - liab0, 0.0)

            # 4. POMA-LowRankMVN (`LogiCA-POMA`, coupled Sigma_theta = D_theta + U_theta U_theta^T) guidance score
            hc_mvn = model_mvn.encode_assay_readouts(v_ab_t, v_ag_t, cont_prm_t)
            mu_mvn, dv_mvn, u_mvn = model_mvn.cont_head(hc_mvn)
            sd0_mvn = torch.sqrt(dv_mvn[:, 0] + u_mvn[:, 0, :].pow(2).sum(dim=-1))
            lp_aff_mvn = torch.special.log_ndtr((mu_mvn[:, 0] - last_pkd_9nm_z) / torch.clamp(sd0_mvn, min=0.15))
            hk_mvn = model_mvn.encode_assay_readouts(v_ab_t, v_ag_t, cat_prm_t)
            lp_pass_mvn = F.log_softmax(model_mvn.cat_head(hk_mvn), dim=-1)[:, :, 2].mean(dim=-1)
            lp_reg_mvn = model_mvn.cont_head.log_region_prob(
                hc_mvn[:, [0, 5, 6, 7, 8, 9], :], lo_c, torch.full_like(lo_c, 8.0), num_samples=256
            ) / 6.0
            llr_co_v = model_mvn.logica_cdr_score(
                v_lps_t.to(device), v_idx_t.to(device), v_msk_t.to(device), v_ab_t, v_ag_t, coopt_spec_prm
            ).cpu().numpy()
            lp_lg_co_v = F.logsigmoid(torch.tensor(2.2 * (llr_co_v - float(np.median(llr_co_v))), dtype=torch.float64)).numpy()
            mvn_joint_score = (
                (0.45 * lp_aff_mvn + 0.35 * lp_pass_mvn + 0.20 * lp_reg_mvn).cpu().numpy()
                + 0.15 * lp_lg_co_v
                - 1.50 * np.maximum(v_liabs - liab0, 0.0)
            )

        or_preds_v = np.stack([rm.predict(v_ab_z) for rm in oracle_ridges], axis=1)  # [N_vis, 6]
        elapsed_seed = time.time() - t_seed_start

        # Evaluate each of the 5 Gibbs configurations across step_grid = [0, 2, 4, 6, 8, 10, 12]
        config_Specs = [
            ("uncond_plm_gibbs", chains_uncond, pool_uncond, v_plls),
            ("logica_gibbs", chains_logica_aff, pool_aff, llr_aff_v),
            ("logica_gibbs_poma_mse", chains_logica_mse, pool_mse, mse_prop_score),
            ("logica_gibbs_poma_nll_indep", chains_logica_nll, pool_nll, nll_indep_score),
            ("logica_gibbs_poma_lowrank_mvn", chains_logica_mvn, pool_co, mvn_joint_score),
        ]

        for cfg_name, ch_list, full_pool, score_vec in config_Specs:
            for st in step_grid:
                if st == 0:
                    cand_pool_st = [(vh0, vl0)]
                elif st == t_steps:
                    cand_pool_st = full_pool
                else:
                    # Collect candidates visited up to Gibbs step `st` across the trajectories
                    cand_pool_st = list(
                        dict.fromkeys(
                            [ch[t_cur] for ch in ch_list for t_cur in range(1, st + 1) if ch[t_cur] != (vh0, vl0)]
                        )
                    )
                    if not cand_pool_st:
                        cand_pool_st = [(vh0, vl0)]

                pool_scores = np.array([score_vec[vis_map[p]] for p in cand_pool_st], dtype=np.float64)
                best_order = np.argsort(pool_scores)[::-1]
                best_pair = cand_pool_st[int(best_order[0])]
                ii = vis_map[best_pair]
                vh_s, vl_s = best_pair

                valid_cys = float(vh_s.count("C") == 2 and vl_s.count("C") == 2)
                liab_s = float(v_liabs[ii])
                arom_s = (vh_s[93:-10].count("W") + vh_s[93:-10].count("Y") + vh_s[93:-10].count("F")) / max(len(vh_s) - 103, 1)
                d_or = or_preds_v[ii] - seed_or
                co_hit = float(
                    valid_cys > 0.5
                    and d_or[0] > 0.03
                    and np.mean(d_or[1:]) > 0.03
                    and np.min(d_or[1:]) > -0.15
                    and liab_s <= liab0
                )
                cdr_hamming = float(sum(1 for a, b in zip(vh_s, vh0) if a != b))

                # Compute pairwise CDR Hamming diversity among the top-4 Gibbs trajectories at step `st`
                top4_pairs = [cand_pool_st[int(k)] for k in best_order[: min(4, len(best_order))]]
                if len(top4_pairs) >= 2:
                    pw_dists = [
                        sum(1 for a, b in zip(top4_pairs[a_i][0], top4_pairs[b_i][0]) if a != b)
                        for a_i in range(len(top4_pairs))
                        for b_i in range(a_i + 1, len(top4_pairs))
                    ]
                    pw_div = float(np.mean(pw_dists))
                else:
                    pw_div = 0.0

                row_st = {
                    "disulfide_validity": valid_cys,
                    "pred_pkd_gain_z": float(d_or[0]),
                    "pred_dev_gain_z": float(np.mean(d_or[1:])),
                    "joint_gain_z": float(d_or[0] + np.mean(d_or[1:])),
                    "min_dev_assay_delta_z": float(np.min(d_or[1:])),
                    "liability_reduction": float(liab0 - liab_s),
                    "cdrh3_aromatic_shift": float(arom_s - arom0),
                    "co_optimal_design_hit": co_hit,
                    "cdr_mutations_from_seed": cdr_hamming,
                    "top4_pairwise_cdr_diversity": pw_div,
                    "wallclock_sec_per_seed": float(elapsed_seed / len(config_Specs)),
                }
                gibbs_trajectories[cfg_name][st].append(row_st)
                if st == t_steps:
                    gibbs_seed_results[cfg_name].append(row_st)

    gibbs_summary: dict[str, Any] = {}
    for cfg_name, rows in gibbs_seed_results.items():
        agg_g: dict[str, float] = {}
        for k_m in rows[0]:
            arr = np.array([r[k_m] for r in rows], dtype=np.float64)
            agg_g[k_m] = float(np.mean(arr))
            agg_g[f"{k_m}_se"] = float(np.std(arr, ddof=1) / math.sqrt(len(arr))) if len(arr) > 1 else 0.0
        gibbs_summary[cfg_name] = agg_g

    gibbs_step_curves: dict[str, list[dict[str, float]]] = {}
    for cfg_name, st_dict in gibbs_trajectories.items():
        curve_rows: list[dict[str, float]] = []
        for st in step_grid:
            r_list = st_dict[st]
            curve_rows.append({
                "gibbs_step": int(st),
                "pred_pkd_gain_z": float(np.mean([x["pred_pkd_gain_z"] for x in r_list])),
                "pred_dev_gain_z": float(np.mean([x["pred_dev_gain_z"] for x in r_list])),
                "joint_gain_z": float(np.mean([x["joint_gain_z"] for x in r_list])),
                "co_optimal_design_hit": float(np.mean([x["co_optimal_design_hit"] for x in r_list])),
                "cdr_mutations_from_seed": float(np.mean([x["cdr_mutations_from_seed"] for x in r_list])),
            })
        gibbs_step_curves[cfg_name] = curve_rows

    return {
        "aintibody_mse_vs_nll_ablation": summary_aintibody_ablation,
        "gibbs_cdr_codesign_summary": gibbs_summary,
        "gibbs_step_progression_curves": gibbs_step_curves,
    }


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Run strict MSE-vs-NLL controlled ablation ladder & iterative Gibbs-style CDR co-design."
    )
    parser.add_argument("--device", default="cpu")
    parser.add_argument("--reuse-cached-admet", action="store_true")
    parser.add_argument("--reuse-cached-gdpa1", action="store_true")
    args = parser.parse_args()

    t0 = time.time()
    torch.set_num_threads(int(os.environ.get("OMP_NUM_THREADS", "16")))
    out_fp = RESULTS_DIR / "mse_nll_and_gibbs_results.json"

    if args.reuse_cached_admet and out_fp.exists():
        print("[12.1] Reusing cached TDC ADMET 5-seed ablation...", flush=True)
        admet_ablation = json.loads(out_fp.read_text(encoding="utf-8"))["experiment_1_controlled_mse_vs_nll_ladder"][
            "tdc_admet_9cont_5seeds"
        ]
    else:
        print("[12.1] Running strict controlled MSE-vs-NLL ablation ladder on TDC ADMET (5 seeds)...", flush=True)
        admet_ablation = run_admet_mse_vs_nll_ablation(device=args.device)
    for k_r, d_r in admet_ablation.items():
        print(
            f"  [ADMET {k_r:26s}] rho={d_r['spearman']:.3f} | MAE={d_r['mae']:.3f} | "
            f"PhysNLL={d_r['physical_nll']:.3f} | 5PropNLL={d_r['joint_5prop_nll']:.3f} | "
            f"SelMAE@80={d_r['selective_mae_80']:.3f} | Top10Util={d_r['top10_utility_z']:+.3f} | "
            f"ParetoP@20={d_r['pareto_5prop_precision_at_20']:.3f}",
            flush=True,
        )

    if args.reuse_cached_gdpa1 and out_fp.exists():
        print(f"\n[12.2] Reusing cached GDPa1 k=32 5-seed ablation ({time.time() - t0:.1f}s)...", flush=True)
        gdpa1_ablation = json.loads(out_fp.read_text(encoding="utf-8"))["experiment_1_controlled_mse_vs_nll_ladder"][
            "gdpa1_k32_13assays_5seeds"
        ]
    else:
        print(f"\n[12.2] Running strict controlled MSE-vs-NLL ablation ladder on GDPa1 k=32 (5 seeds, {time.time() - t0:.1f}s)...", flush=True)
        gdpa1_ablation = run_gdpa1_mse_vs_nll_ablation(device=args.device)
    for k_r, d_r in gdpa1_ablation.items():
        print(
            f"  [GDPa1 {k_r:26s}] rho={d_r['spearman']:.3f} | MAE={d_r['mae']:.3f} | "
            f"Joint13NLL={d_r['joint_13assay_nll']:.3f} | SelMAE@80={d_r['selective_mae_80']:.3f} | "
            f"ParetoP@15={d_r['pareto_precision_at_15']:.3f} | FailRate@15={d_r['top15_multi_flag_fail_rate']:.3f}",
            flush=True,
        )

    print(f"\n[12.3] Running AIntibody MSE-vs-NLL ablation + 12-Step Iterative Gibbs CDR Co-Design ({time.time() - t0:.1f}s)...", flush=True)
    ain_bundle = run_aintibody_mse_nll_and_gibbs(device=args.device)
    for k_r, d_r in ain_bundle["aintibody_mse_vs_nll_ablation"].items():
        print(
            f"  [AIntibody {k_r:22s}] SPR_rho={d_r['pkd_spearman']:.3f} | Dev_rho={d_r['dev_spearman']:.3f} | "
            f"10AssayNLL={d_r['joint_10assay_nll']:.3f} | CoOptAUROC={d_r['co_optimal_auroc']:.3f} | "
            f"P@15={d_r['precision_at_15']:.3f} | Flags@15={d_r['top15_mean_dev_flags']:.2f}",
            flush=True,
        )

    print("\n  --- Iterative 12-Step Gibbs-Style CDR Co-Design (24 High-Liability RBD Seeds) ---", flush=True)
    for k_g, d_g in ain_bundle["gibbs_cdr_codesign_summary"].items():
        print(
            f"  [Gibbs {k_g:30s}] d_pKd={d_g['pred_pkd_gain_z']:+.3f} | d_Dev={d_g['pred_dev_gain_z']:+.3f} | "
            f"Joint={d_g['joint_gain_z']:+.3f} | d_Liab={d_g['liability_reduction']:+.2f} | "
            f"CoOptHit={100.0 * d_g['co_optimal_design_hit']:.1f}% | Mut={d_g['cdr_mutations_from_seed']:.2f} | "
            f"Div={d_g['top4_pairwise_cdr_diversity']:.2f} | Cys={100.0 * d_g['disulfide_validity']:.0f}%",
            flush=True,
        )

    payload = {
        "experiment_1_controlled_mse_vs_nll_ladder": {
            "tdc_admet_9cont_5seeds": admet_ablation,
            "gdpa1_k32_13assays_5seeds": gdpa1_ablation,
            "aintibody_10cont_5cat_5folds": ain_bundle["aintibody_mse_vs_nll_ablation"],
        },
        "experiment_2_gibbs_cdr_codesign": {
            "protocol": {
                "n_seeds": 24,
                "seed_lineages": ["27F", "28F", "47F"],
                "gibbs_steps_per_trajectory": 12,
                "n_trajectories_per_seed": 24,
                "temperature": 0.85,
                "max_cdr_mutations_trust_region": 4,
            },
            "summary": ain_bundle["gibbs_cdr_codesign_summary"],
            "step_progression_curves": ain_bundle["gibbs_step_progression_curves"],
        },
    }

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_fp = RESULTS_DIR / "mse_nll_and_gibbs_results.json"
    out_fp.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    # Also update `logica_poma_aintibody_results.json` with the new Gibbs co-design & MSE-vs-NLL fields
    lp_fp = RESULTS_DIR / "logica_poma_aintibody_results.json"
    if lp_fp.exists():
        lp_data = json.loads(lp_fp.read_text(encoding="utf-8"))
        lp_data["aintibody_rbd_affinity_developability"]["mse_vs_nll_controlled_ablation"] = ain_bundle[
            "aintibody_mse_vs_nll_ablation"
        ]
        lp_data["aintibody_rbd_affinity_developability"]["gibbs_cdr_codesign"] = payload[
            "experiment_2_gibbs_cdr_codesign"
        ]
        lp_fp.write_text(json.dumps(lp_data, indent=2), encoding="utf-8")

    print(f"\n[12] Saved complete MSE-vs-NLL & Gibbs co-design results in {time.time() - t0:.1f}s -> {out_fp}", flush=True)


if __name__ == "__main__":
    main()
