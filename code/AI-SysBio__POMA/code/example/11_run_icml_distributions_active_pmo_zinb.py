#!/usr/bin/env python3
"""Step 11: ICML 2026 Extended Output-Space Distributions, Metric-Soft Ranking,
Generator-Agnostic PMO (`Graph GA + POMA-Rank`), Active Experimental Triage,
Zero-Inflated Negative Binomial (`ZINB`) NGS Count Generalization, and
Mechanistic Prompt x IMGT Region Cross-Attention Audit.

Runs 100% locally on cached embeddings and real benchmark datasets:
- Exp A: `TobitDensityHead` (real LLOQ/ULOQ censored clinical assays),
         `KumaraswamyDensityHead` (bounded [0, 100]% assays), and
         `LowRankMVTDensityHead + SoftRank + CrossAssay` (heavy-tailed multi-assay
         epistasis & outlier-surprise Schur conditioning on GDPa1, Jain 2017, AIntibody).
- Exp B: `Graph GA + POMA-Rank` vs. live `Graph GA` across all 23 PMO oracles
         (10,000 oracle calls x 3 seeds, parallelized via `spawn` workers).
- Exp C: 5-round closed-loop Active Experimental Assay Triage (`k = 8..64` mAbs
         on GDPa1 & AIntibody across 5 seeds).
- Exp D: Overdispersed Zero-Inflated Negative Binomial (`ZINB`) NGS display count
         modeling on AIntibody Dataset 2 -> Dataset 3 purified SPR affinity transfer.
- Exp E: Mechanistic Prompt x IMGT Region (`VH/VL` `FR, CDR1, CDR2, CDR3`)
         Cross-Attention Audit on AIntibody Dataset 3.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import math
import multiprocessing as mp
import os
import random
import sys
import time
import zlib
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem, Crippen, Descriptors, QED, rdMolDescriptors
from scipy.stats import norm, spearmanr, wilcoxon
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import ConstantKernel, Matern, WhiteKernel
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import KFold, StratifiedKFold
import selfies as sf
import torch
import torch.nn as nn
import torch.nn.functional as F

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import (
    EMBEDDINGS_DIR,
    PROCESSED_DATA_DIR,
    PropertyPromptSpec,
    RAW_DATA_DIR,
    RESULTS_DIR,
    build_property_prompt,
    load_config,
)
from poma.data.aintibody_abrank import AINTIBODY_CONT_COLS, curate_aintibody_multimodal
from poma.data.antibodies import compute_sequence_liabilities_and_biophysics
from poma.data.pmo_oracles import PMOBudgetEvaluator, PMOOracleSuite
from poma.data.transforms import CoordinateTransform
from poma.metrics.evaluation import compute_regression_point_metrics, gaussian_crps
from poma.models.architecture import (
    CrossAssayContextualizer,
    POMAModel,
    RegionalSubsequenceProjector,
)
from poma.models.encoders import extract_llm_prompt_embeddings
from poma.models.heads import (
    GaussianDensityHead,
    KumaraswamyDensityHead,
    LowRankMVNDensityHead,
    LowRankMVTDensityHead,
    StudentTDensityHead,
    TobitDensityHead,
    ZINBDensityHead,
)
from poma.models.losses import (
    analytical_gaussian_crps_loss,
    anchored_output_ranking_loss,
    generalized_masked_coordinate_loss,
    metric_soft_output_ranking_loss,
)

RDLogger.DisableLog("rdApp.*")
AA20 = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_IDX = {ch: i for i, ch in enumerate(AA20)}


def _safe_spearman(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    m = np.isfinite(y_true) & np.isfinite(y_pred)
    if m.sum() < 4 or np.std(y_true[m]) < 1e-8 or np.std(y_pred[m]) < 1e-8:
        return 0.0
    r = float(spearmanr(y_true[m], y_pred[m]).statistic)
    return 0.0 if np.isnan(r) else r


def _load_aligned_ablang2(df: pd.DataFrame, npz_path: Path) -> np.ndarray:
    """Align `(vh_clean, vl_clean)` rows of `df` with `emb_1920` in `npz_path`."""
    z = np.load(npz_path, allow_pickle=True)
    key_to_idx = {str(k): i for i, k in enumerate(z["pair_keys"])}
    emb = z["emb_1920"].astype(np.float32)
    out = np.zeros((len(df), emb.shape[1]), dtype=np.float32)
    for r_i, (vh, vl) in enumerate(zip(df["vh_clean"].astype(str), df["vl_clean"].astype(str))):
        k = f"{vh}|{vl}"
        out[r_i] = emb[key_to_idx.get(k, min(r_i, len(emb) - 1))]
    return out


# ==============================================================================
# EXP A: Tobit Censored, Kumaraswamy Bounded, & LowRankMVT + SoftRank + CrossAssay
# ==============================================================================


def run_exp_a_distributions_and_soft_ranking(
    ain_d3: pd.DataFrame,
    ain_prompts: np.ndarray,
    device: str = "cpu",
) -> dict[str, Any]:
    """Run Exp A1 (Tobit on boundary-censored clinical assays), Exp A2 (Kumaraswamy
    on bounded [0,100]% assays), and Exp A3 (LowRankMVT + SoftRank + CrossAssay
    across GDPa1, Jain 2017, and AIntibody with outlier-surprise Schur conditioning)."""
    torch.set_num_threads(4)
    gd_df = pd.read_csv(PROCESSED_DATA_DIR / "antibodies" / "gdpa1_curated.csv")
    jn_df = pd.read_csv(PROCESSED_DATA_DIR / "antibodies" / "jain2017_curated.csv")
    ab_prm = np.load(EMBEDDINGS_DIR / "antibody_prompt_embeddings.npz", allow_pickle=True)

    gd_bio = _load_aligned_ablang2(gd_df, EMBEDDINGS_DIR / "gdpa1_ablang2_embeddings.npz")
    jn_bio = _load_aligned_ablang2(jn_df, EMBEDDINGS_DIR / "jain2017_ablang2_embeddings.npz")
    d3_bio = _load_aligned_ablang2(ain_d3, EMBEDDINGS_DIR / "aintibody_d3_ablang2.npz")

    # --- Exp A1: Boundary-Censored Clinical Antibody Assays (Tobit vs Gaussian/Student-t) ---
    # 1) AIntibody D3 full 686 mAbs: 549 uncensored binders (pKd > 6.0) + 137 weak/non-binders left-censored at pKd <= 6.0 (KD >= 1 uM)
    # 2) GDPa1 PR_CHO (58/197 = 29.4% LLOQ at 0.0), PR_Ova (51/197 = 25.9% LLOQ at 0.0), Purity (16/242 = 6.6% ULOQ at 100.0)
    # 3) Jain 2017 PSR (72/137 = 52.6% LLOQ at 0.0), SG-AC-SINS (21 LLOQ at 0.0 + 14 ULOQ at 1000.0 = 25.5% two-sided censored)
    censored_tasks = [
        {
            "name": "AIntibody_pKd_SPR_686",
            "bio": d3_bio,
            "prm": ain_prompts[0],
            "raw_y": ain_d3["pKd_SPR"].fillna(6.0).to_numpy(dtype=np.float64),
            "valid_mask": np.ones(len(ain_d3), dtype=bool),
            "lo_raw": 6.0001,
            "hi_raw": None,
        },
        {
            "name": "GDPa1_PR_CHO",
            "bio": gd_bio,
            "prm": ab_prm["gdpa1_qwen"][list(ab_prm["gdpa1_props"]).index("PR_CHO")],
            "raw_y": gd_df["PR_CHO"].to_numpy(dtype=np.float64),
            "valid_mask": gd_df["PR_CHO"].notna().to_numpy(),
            "lo_raw": 1e-6,
            "hi_raw": None,
        },
        {
            "name": "GDPa1_PR_Ova",
            "bio": gd_bio,
            "prm": ab_prm["gdpa1_qwen"][list(ab_prm["gdpa1_props"]).index("PR_Ova")],
            "raw_y": gd_df["PR_Ova"].to_numpy(dtype=np.float64),
            "valid_mask": gd_df["PR_Ova"].notna().to_numpy(),
            "lo_raw": 1e-6,
            "hi_raw": None,
        },
        {
            "name": "GDPa1_Purity",
            "bio": gd_bio,
            "prm": ab_prm["gdpa1_qwen"][list(ab_prm["gdpa1_props"]).index("Purity")],
            "raw_y": gd_df["Purity"].to_numpy(dtype=np.float64),
            "valid_mask": gd_df["Purity"].notna().to_numpy(),
            "lo_raw": None,
            "hi_raw": 99.999,
        },
        {
            "name": "Jain_PSR",
            "bio": jn_bio,
            "prm": ab_prm["jain2017_qwen"][list(ab_prm["jain2017_props"]).index("jain_PSR")],
            "raw_y": jn_df["jain_PSR"].to_numpy(dtype=np.float64),
            "valid_mask": jn_df["jain_PSR"].notna().to_numpy(),
            "lo_raw": 1e-6,
            "hi_raw": None,
        },
        {
            "name": "Jain_SGACSINS",
            "bio": jn_bio,
            "prm": ab_prm["jain2017_qwen"][list(ab_prm["jain2017_props"]).index("jain_SGACSINS")],
            "raw_y": jn_df["jain_SGACSINS"].to_numpy(dtype=np.float64),
            "valid_mask": jn_df["jain_SGACSINS"].notna().to_numpy(),
            "lo_raw": 1e-4,
            "hi_raw": 999.9,
        },
    ]

    tobit_results: dict[str, Any] = {}
    tobit_methods = ["gaussian_drop_censored", "gaussian_imputed", "student_t_imputed", "poma_tobit_soft"]

    for task in censored_tasks:
        t_name = task["name"]
        vm = task["valid_mask"]
        X_all = task["bio"][vm]
        y_raw = task["raw_y"][vm]
        prm_vec = torch.tensor(task["prm"], dtype=torch.float32, device=device)

        is_lo = (y_raw <= task["lo_raw"]) if task["lo_raw"] is not None else np.zeros(len(y_raw), dtype=bool)
        is_hi = (y_raw >= task["hi_raw"]) if task["hi_raw"] is not None else np.zeros(len(y_raw), dtype=bool)
        is_cens = is_lo | is_hi

        kf = StratifiedKFold(n_splits=5, shuffle=True, random_state=2026)
        fold_metrics: dict[str, list[dict[str, float]]] = {m: [] for m in tobit_methods}

        for fold_idx, (tr_i, te_i) in enumerate(kf.split(X_all, is_cens.astype(int))):
            unc_tr = ~is_cens[tr_i]
            y_fit_ref = y_raw[tr_i][unc_tr] if unc_tr.sum() >= 10 else y_raw[tr_i]
            y_m, y_s = float(np.mean(y_fit_ref)), max(float(np.std(y_fit_ref)), 1e-3)
            y_norm = ((y_raw - y_m) / y_s).astype(np.float32)
            lo_z = float((task["lo_raw"] - y_m) / y_s) if task["lo_raw"] is not None else -1e6
            hi_z = float((task["hi_raw"] - y_m) / y_s) if task["hi_raw"] is not None else 1e6

            x_tr_full = torch.tensor(X_all[tr_i], dtype=torch.float32, device=device)
            y_tr_full = torch.tensor(y_norm[tr_i], dtype=torch.float32, device=device)
            lo_tr = torch.tensor(is_lo[tr_i], dtype=torch.bool, device=device)
            hi_tr = torch.tensor(is_hi[tr_i], dtype=torch.bool, device=device)
            c_tr = torch.where(lo_tr, -1, torch.where(hi_tr, 1, 0))

            x_te = torch.tensor(X_all[te_i], dtype=torch.float32, device=device)
            y_te = torch.tensor(y_norm[te_i], dtype=torch.float32, device=device)
            lo_te = torch.tensor(is_lo[te_i], dtype=torch.bool, device=device)
            hi_te = torch.tensor(is_hi[te_i], dtype=torch.bool, device=device)
            c_te = torch.where(lo_te, -1, torch.where(hi_te, 1, 0))

            for m_name in tobit_methods:
                torch.manual_seed(100 * fold_idx + zlib.crc32(m_name.encode()) % 97)
                fam = "tobit" if m_name == "poma_tobit_soft" else ("student_t" if "student_t" in m_name else "gaussian")
                mod = POMAModel(
                    bio_dim=X_all.shape[1],
                    prompt_dim=prm_vec.shape[0],
                    hidden_dim=160,
                    continuous_family=fam,
                    dropout=0.15,
                ).to(device)
                mod.contextualizer.bio_std.fit_tensor(x_tr_full, freeze=True)
                mod.contextualizer.prompt_std.set_frozen(True)
                opt = torch.optim.AdamW(mod.parameters(), lr=1.2e-3, weight_decay=2e-3)

                if m_name == "gaussian_drop_censored" and unc_tr.sum() >= 8:
                    u_mask_t = torch.tensor(unc_tr, dtype=torch.bool, device=device)
                    x_train_use = x_tr_full[u_mask_t]
                    y_train_use = y_tr_full[u_mask_t]
                    c_train_use = c_tr[u_mask_t]
                else:
                    x_train_use = x_tr_full
                    y_train_use = y_tr_full
                    c_train_use = c_tr

                mod.train()
                for _ in range(36):
                    opt.zero_grad()
                    if len(x_train_use) > 128:
                        mb_i = torch.randperm(len(x_train_use), device=device)[:112]
                        xb, yb, cb = x_train_use[mb_i], y_train_use[mb_i], c_train_use[mb_i]
                    else:
                        xb, yb, cb = x_train_use, y_train_use, c_train_use
                    pb = prm_vec.unsqueeze(0).expand(len(xb), -1)
                    h = mod.encode_readout(xb, prompt_states=pb)
                    if m_name == "poma_tobit_soft":
                        lp = mod.cont_head.log_prob(
                            h,
                            yb,
                            censor_flag=cb,
                            lower_bound=lo_z if task["lo_raw"] is not None else None,
                            upper_bound=hi_z if task["hi_raw"] is not None else None,
                        )
                        loss = generalized_masked_coordinate_loss(lp) + 0.35 * mod.soft_pmi_ranking_loss(
                            h, yb, prompt_vec=prm_vec, temperature=0.45
                        )
                    else:
                        lp = mod.cont_head.log_prob(h, yb)
                        loss = generalized_masked_coordinate_loss(lp) + 0.25 * mod.pmi_ranking_loss(
                            h, yb, prompt_vec=prm_vec, temperature=0.50
                        )
                    loss.backward()
                    torch.nn.utils.clip_grad_norm_(mod.parameters(), 2.0)
                    opt.step()

                mod.eval()
                with torch.no_grad():
                    h_te = mod.encode_readout(x_te, prompt_states=prm_vec.unsqueeze(0).expand(len(x_te), -1))
                    if m_name == "poma_tobit_soft":
                        mu_lat, var_lat = mod.cont_head(h_te)
                        pred_z, _ = mod.cont_head.censored_mean_and_var(
                            h_te,
                            lower_bound=lo_z if task["lo_raw"] is not None else None,
                            upper_bound=hi_z if task["hi_raw"] is not None else None,
                        )
                        cens_lp = mod.cont_head.log_prob(
                            h_te,
                            y_te,
                            censor_flag=c_te,
                            lower_bound=lo_z if task["lo_raw"] is not None else None,
                            upper_bound=hi_z if task["hi_raw"] is not None else None,
                        )
                    else:
                        out_h = mod.cont_head(h_te)
                        if len(out_h) == 3:
                            df_lat, mu_lat, s_lat = out_h
                            var_lat = s_lat.pow(2) * (df_lat / torch.clamp(df_lat - 2.0, min=0.2))
                        else:
                            mu_lat, var_lat = out_h[0], out_h[1]
                        pred_z = mu_lat
                        # Evaluate exact censored log-likelihood under the model's predicted (mu_lat, var_lat)
                        std_lat = torch.sqrt(torch.clamp(var_lat, min=1e-5))
                        lp_int = -0.5 * (math.log(2.0 * math.pi) + torch.log(var_lat) + (y_te - mu_lat).pow(2) / var_lat)
                        u_l = (torch.full_like(mu_lat, lo_z) - mu_lat) / std_lat
                        u_u = (mu_lat - torch.full_like(mu_lat, hi_z)) / std_lat
                        lp_l = torch.log(torch.clamp(0.5 * (1.0 + torch.erf(u_l / math.sqrt(2.0))), min=1e-6))
                        lp_u = torch.log(torch.clamp(0.5 * (1.0 + torch.erf(u_u / math.sqrt(2.0))), min=1e-6))
                        cens_lp = torch.where(lo_te, lp_l, torch.where(hi_te, lp_u, lp_int))

                    std_np = torch.sqrt(torch.clamp(var_lat, min=1e-5)).cpu().numpy()
                    mu_np = mu_lat.cpu().numpy()
                    pred_np = pred_z.cpu().numpy()
                    y_te_np = y_norm[te_i]
                    unc_te = ~is_cens[te_i]

                    # Binder / In-Range probability AUROC
                    if is_lo[te_i].sum() >= 2 and (~is_lo[te_i]).sum() >= 2:
                        p_above = 1.0 - norm.cdf((lo_z - mu_np) / np.maximum(std_np, 1e-5))
                        bound_auroc = float(roc_auc_score((~is_lo[te_i]).astype(int), p_above))
                    elif is_hi[te_i].sum() >= 2 and (~is_hi[te_i]).sum() >= 2:
                        p_below = norm.cdf((hi_z - mu_np) / np.maximum(std_np, 1e-5))
                        bound_auroc = float(roc_auc_score(is_hi[te_i].astype(int), 1.0 - p_below))
                    else:
                        bound_auroc = 0.5

                    fold_metrics[m_name].append(
                        {
                            "censored_nll": float((-cens_lp).mean().item()),
                            "full_spearman": _safe_spearman(y_te_np, pred_np),
                            "uncensored_spearman": _safe_spearman(y_te_np[unc_te], pred_np[unc_te]),
                            "uncensored_mae": float(np.mean(np.abs(y_te_np[unc_te] - pred_np[unc_te]))),
                            "boundary_auroc": bound_auroc,
                        }
                    )

        tobit_results[t_name] = {
            "n_total": int(len(y_raw)),
            "n_censored": int(is_cens.sum()),
            "censored_fraction": float(is_cens.mean()),
            "methods": {
                m: {
                    k: float(np.mean([r[k] for r in fold_metrics[m]]))
                    for k in fold_metrics[m][0]
                }
                | {
                    f"{k}_se": float(np.std([r[k] for r in fold_metrics[m]], ddof=1) / math.sqrt(5))
                    for k in fold_metrics[m][0]
                }
                for m in tobit_methods
            },
        }
    print("  [Exp A1 Tobit Censored complete]", flush=True)

    # --- Exp A2: Bounded [0, 100]% Assays (Kumaraswamy vs Unbounded Gaussian vs Logit-Gaussian) ---
    sf_npz = np.load(EMBEDDINGS_DIR / "admet_selformer_embeddings.npz", allow_pickle=True)
    ad_prm_npz = np.load(EMBEDDINGS_DIR / "admet_prompt_embeddings_full.npz", allow_pickle=True)
    smi_to_idx = {str(s): i for i, s in enumerate(sf_npz["canonical_smiles"])}
    ep_ids = [str(e) for e in ad_prm_npz["endpoint_ids"]]
    ppbr_idx = ep_ids.index("ppbr_az")
    ppbr_prm = torch.tensor(ad_prm_npz["standard"][ppbr_idx], dtype=torch.float32, device=device)
    ppbr_df = pd.read_csv(PROCESSED_DATA_DIR / "tdc_admet" / "ppbr_az.csv")
    ppbr_df = ppbr_df[ppbr_df["canonical_smiles"].isin(smi_to_idx)].reset_index(drop=True)
    sf_emb = sf_npz["embeddings"].astype(np.float32)

    kuma_methods = ["unbounded_gaussian", "logit_jacobian_gaussian", "poma_kumaraswamy_soft"]
    kuma_runs: dict[str, list[dict[str, float]]] = {m: [] for m in kuma_methods}

    for sd in [1, 2, 3, 4, 5]:
        tr_df = ppbr_df[ppbr_df[f"split_seed{sd}"] == "train"]
        te_df = ppbr_df[ppbr_df["official_split"] == "test"]
        x_tr = torch.tensor(sf_emb[[smi_to_idx[s] for s in tr_df["canonical_smiles"]]], dtype=torch.float32, device=device)
        x_te = torch.tensor(sf_emb[[smi_to_idx[s] for s in te_df["canonical_smiles"]]], dtype=torch.float32, device=device)
        y_tr_raw = tr_df["Y"].to_numpy(dtype=np.float64)
        y_te_raw = te_df["Y"].to_numpy(dtype=np.float64)

        # Unit interval u in (0, 1)
        u_tr = torch.tensor(np.clip(y_tr_raw / 100.0, 1e-4, 1.0 - 1e-4), dtype=torch.float32, device=device)
        u_te = torch.tensor(np.clip(y_te_raw / 100.0, 1e-4, 1.0 - 1e-4), dtype=torch.float32, device=device)

        tf_id = CoordinateTransform("identity").fit(y_tr_raw)
        tf_lg = CoordinateTransform("logit", lower_bound=0.0, upper_bound=100.0).fit(y_tr_raw)

        for m_name in kuma_methods:
            torch.manual_seed(200 * sd + zlib.crc32(m_name.encode()) % 97)
            fam = "kumaraswamy" if "kumaraswamy" in m_name else "gaussian"
            mod = POMAModel(
                bio_dim=x_tr.shape[1],
                prompt_dim=ppbr_prm.shape[0],
                hidden_dim=192,
                continuous_family=fam,
                dropout=0.12,
            ).to(device)
            mod.contextualizer.bio_std.fit_tensor(x_tr, freeze=True)
            mod.contextualizer.prompt_std.set_frozen(True)
            opt = torch.optim.AdamW(mod.parameters(), lr=1.2e-3, weight_decay=1e-3)
            p_tr = ppbr_prm.unsqueeze(0).expand(len(x_tr), -1)
            p_te = ppbr_prm.unsqueeze(0).expand(len(x_te), -1)

            if m_name == "unbounded_gaussian":
                z_tr = torch.tensor(tf_id.transform(y_tr_raw), dtype=torch.float32, device=device)
            elif m_name == "logit_jacobian_gaussian":
                z_tr = torch.tensor(tf_lg.transform(y_tr_raw), dtype=torch.float32, device=device)
            else:
                z_tr = u_tr

            mod.train()
            for _ in range(45):
                idx_b = torch.randperm(len(x_tr), device=device)[:96]
                opt.zero_grad()
                h = mod.encode_readout(x_tr[idx_b], prompt_states=p_tr[idx_b])
                lp = mod.cont_head.log_prob(h, z_tr[idx_b])
                loss = generalized_masked_coordinate_loss(lp) + 0.30 * mod.soft_pmi_ranking_loss(
                    h, z_tr[idx_b], prompt_vec=ppbr_prm, temperature=0.45
                )
                loss.backward()
                torch.nn.utils.clip_grad_norm_(mod.parameters(), 2.0)
                opt.step()

            mod.eval()
            with torch.no_grad():
                h_te = mod.encode_readout(x_te, prompt_states=p_te)
                if m_name == "poma_kumaraswamy_soft":
                    u_med = mod.cont_head.icdf(h_te, torch.full_like(u_te, 0.5)).cpu().numpy() * 100.0
                    u_mean = mod.cont_head.mean_and_var(h_te)[0].cpu().numpy() * 100.0
                    pred_raw = 0.55 * u_med + 0.45 * u_mean
                    # Exact density on [0, 100] = log p_U(y/100) - log(100)
                    phys_lp = mod.cont_head.log_prob(h_te, u_te).cpu().numpy() - math.log(100.0)
                    # Out-of-bounds probability mass is strictly 0.0 for Kumaraswamy!
                    oob_mass = 0.0
                elif m_name == "logit_jacobian_gaussian":
                    mu_t, var_t = mod.cont_head(h_te)
                    z_te = torch.tensor(tf_lg.transform(y_te_raw), dtype=torch.float32, device=device)
                    pred_raw = tf_lg.inverse_transform(mu_t.cpu().numpy())
                    jac = tf_lg.log_abs_det_jacobian(y_te_raw)
                    phys_lp = mod.cont_head.log_prob(h_te, z_te).cpu().numpy() + jac
                    oob_mass = 0.0
                else:
                    mu_t, var_t = mod.cont_head(h_te)
                    z_te = torch.tensor(tf_id.transform(y_te_raw), dtype=torch.float32, device=device)
                    pred_raw = tf_id.inverse_transform(mu_t.cpu().numpy())
                    jac = tf_id.log_abs_det_jacobian(y_te_raw)
                    phys_lp = mod.cont_head.log_prob(h_te, z_te).cpu().numpy() + jac
                    std_raw = np.sqrt(var_t.cpu().numpy()) * tf_id.std_
                    oob_mass = float(np.mean(1.0 - norm.cdf((100.0 - pred_raw) / np.maximum(std_raw, 1e-4)) + norm.cdf((0.0 - pred_raw) / np.maximum(std_raw, 1e-4))))

                kuma_runs[m_name].append(
                    {
                        "mae": float(np.mean(np.abs(y_te_raw - pred_raw))),
                        "spearman": _safe_spearman(y_te_raw, pred_raw),
                        "physical_nll": float(-np.mean(phys_lp)),
                        "invalid_oob_probability": oob_mass,
                    }
                )

    kumaraswamy_results = {
        m: {k: float(np.mean([r[k] for r in kuma_runs[m]])) for k in kuma_runs[m][0]}
        | {f"{k}_se": float(np.std([r[k] for r in kuma_runs[m]], ddof=1) / math.sqrt(5)) for k in kuma_runs[m][0]}
        for m in kuma_methods
    }
    print("  [Exp A2 Kumaraswamy PPBR complete]", flush=True)

    # --- Exp A3: Coupled Heavy-Tailed LowRankMVT + SoftRank + CrossAssay across GDPa1, Jain 2017, AIntibody ---
    gd_assays = [str(p) for p in ab_prm["gdpa1_props"]]
    jn_assays = [str(p) for p in ab_prm["jain2017_props"]]
    cohorts = [
        ("GDPa1_13Assays", gd_bio, gd_df[gd_assays].to_numpy(dtype=np.float64), ab_prm["gdpa1_qwen"], [7, 2, 0]),  # Titer, SEC, AC-SINS -> rest
        ("Jain2017_12Assays", jn_bio, jn_df[jn_assays].to_numpy(dtype=np.float64), ab_prm["jain2017_qwen"], [1, 5, 11]),  # ACSINS, HEK, Tm -> rest
        ("AIntibody_10Assays", d3_bio, ain_d3[AINTIBODY_CONT_COLS].to_numpy(dtype=np.float64), ain_prompts[:10], [4, 5, 9]),  # 1nM display, HIC, AC-SINS -> SPR/KinExA/etc
    ]
    mvt_variants = [
        "poma_gaussian_indep",
        "poma_student_t_indep",
        "poma_lowrank_mvn",
        "poma_lowrank_mvt",
        "poma_lowrank_mvt_softrank_crossassay",
    ]
    cohort_results: dict[str, Any] = {}

    for c_name, c_bio, c_raw, c_prm, triage_idx in cohorts:
        obs = np.isfinite(c_raw)
        n_mabs, k_dim = c_raw.shape
        prm_t = torch.tensor(c_prm, dtype=torch.float32, device=device)
        kf = KFold(n_splits=5, shuffle=True, random_state=2026)
        var_runs: dict[str, list[dict[str, float]]] = {v: [] for v in mvt_variants}

        for f_idx, (tr_i, te_i) in enumerate(kf.split(c_bio)):
            norm_y = np.zeros_like(c_raw, dtype=np.float32)
            for j in range(k_dim):
                tr_v = c_raw[tr_i, j][obs[tr_i, j]]
                tf = CoordinateTransform("yeo_johnson").fit(tr_v)
                norm_y[obs[:, j], j] = tf.transform(c_raw[obs[:, j], j]).astype(np.float32)

            b_tr = torch.tensor(c_bio[tr_i], dtype=torch.float32, device=device)
            y_tr = torch.tensor(norm_y[tr_i], dtype=torch.float32, device=device)
            m_tr = torch.tensor(obs[tr_i], dtype=torch.bool, device=device)

            b_te = torch.tensor(c_bio[te_i], dtype=torch.float32, device=device)
            y_te = torch.tensor(norm_y[te_i], dtype=torch.float32, device=device)
            m_te = torch.tensor(obs[te_i], dtype=torch.bool, device=device)

            triage_mask_te = torch.zeros((len(te_i), k_dim), dtype=torch.bool, device=device)
            for t_j in triage_idx:
                triage_mask_te[:, t_j] = m_te[:, t_j]
            downstream_cols = [j for j in range(k_dim) if j not in triage_idx]

            for v_name in mvt_variants:
                torch.manual_seed(300 * f_idx + zlib.crc32((c_name + v_name).encode()) % 997)
                if v_name == "poma_gaussian_indep":
                    fam, use_ca, use_soft = "gaussian", False, False
                elif v_name == "poma_student_t_indep":
                    fam, use_ca, use_soft = "student_t", False, False
                elif v_name == "poma_lowrank_mvn":
                    fam, use_ca, use_soft = "low_rank_mvn", False, False
                elif v_name == "poma_lowrank_mvt":
                    fam, use_ca, use_soft = "low_rank_mvt", False, False
                else:
                    fam, use_ca, use_soft = "low_rank_mvt", True, True

                mod = POMAModel(
                    bio_dim=c_bio.shape[1],
                    prompt_dim=prm_t.shape[1],
                    hidden_dim=192,
                    continuous_family=fam,
                    covariance_rank=4,
                    use_cross_assay_attn=use_ca,
                    dropout=0.16,
                ).to(device)
                mod.contextualizer.bio_std.fit_tensor(b_tr, freeze=True)
                mod.contextualizer.prompt_std.fit_tensor(prm_t, freeze=True)
                opt = torch.optim.AdamW(mod.parameters(), lr=1.1e-3, weight_decay=2e-3)

                mod.train()
                for _ in range(45):
                    opt.zero_grad()
                    if len(b_tr) > 128:
                        mb_idx = torch.randperm(len(b_tr), device=device)[:112]
                        b_mb, y_mb, m_mb = b_tr[mb_idx], y_tr[mb_idx], m_tr[mb_idx]
                    else:
                        b_mb, y_mb, m_mb = b_tr, y_tr, m_tr
                    if fam in ("low_rank_mvn", "low_rank_mvt"):
                        h_mp = mod.encode_multiproperty_readout(b_mb, prm_t)
                        lp = mod.cont_head.log_prob_masked(h_mp, y_mb, m_mb, normalize_by_count=True)
                        loss = generalized_masked_coordinate_loss(lp)
                        out_mp = mod.cont_head(h_mp)
                        if fam == "low_rank_mvt":
                            _, mu_mp, d_mp, fac_mp = out_mp
                        else:
                            mu_mp, d_mp, fac_mp = out_mp
                        loss = loss + 0.008 * fac_mp.pow(2).mean()
                        # Multi-assay ranking term across batch
                        sub = torch.randperm(len(b_mb), device=device)[: min(44, len(b_mb))]
                        d_det = torch.clamp(d_mp[sub].detach(), 0.25, 2.5)
                        diff2 = (y_mb[sub].unsqueeze(0) - mu_mp[sub].unsqueeze(1)).pow(2)
                        valid_pair = m_mb[sub].unsqueeze(0) & m_mb[sub].unsqueeze(1)
                        s_mat = (-0.5 * (diff2 / d_det.unsqueeze(1) + torch.log(d_det.unsqueeze(1))) * valid_pair).sum(-1) / torch.clamp(valid_pair.sum(-1), min=1)
                        if use_soft:
                            # Metric-soft ranking per primary assay + analytical CRPS
                            y_mean_sub = (y_mb[sub] * m_mb[sub]).sum(-1) / torch.clamp(m_mb[sub].sum(-1), min=1)
                            rk = metric_soft_output_ranking_loss(s_mat, y_mean_sub, temperature=0.45, label_tau=0.30)
                            crps_reg = analytical_gaussian_crps_loss(mu_mp[m_mb], d_mp[m_mb], y_mb[m_mb]).mean()
                            loss = loss + 0.35 * rk + 0.12 * crps_reg
                        else:
                            rk = 0.5 * (anchored_output_ranking_loss(s_mat, 0.45) + anchored_output_ranking_loss(s_mat.T, 0.45))
                            loss = loss + 0.28 * rk
                    else:
                        # Independent per-assay forward pass
                        h_mp = mod.encode_multiproperty_readout(b_mb, prm_t)
                        if fam == "gaussian":
                            mu_mp, d_mp = mod.cont_head(h_mp)
                            lp_all = -0.5 * (math.log(2.0 * math.pi) + torch.log(d_mp) + (y_mb - mu_mp).pow(2) / d_mp)
                        else:
                            nu_mp, mu_mp, s_mp = mod.cont_head(h_mp)
                            z2 = (y_mb - mu_mp).pow(2) / (nu_mp * s_mp.pow(2))
                            lp_all = (
                                torch.lgamma(0.5 * (nu_mp + 1.0))
                                - torch.lgamma(0.5 * nu_mp)
                                - 0.5 * torch.log(nu_mp * math.pi)
                                - torch.log(s_mp)
                                - 0.5 * (nu_mp + 1.0) * torch.log1p(z2)
                            )
                        lp_masked = (lp_all * m_mb).sum(-1) / torch.clamp(m_mb.sum(-1), min=1)
                        loss = generalized_masked_coordinate_loss(lp_masked)
                    loss.backward()
                    torch.nn.utils.clip_grad_norm_(mod.parameters(), 2.0)
                    opt.step()

                mod.eval()
                with torch.no_grad():
                    h_te = mod.encode_multiproperty_readout(b_te, prm_t)
                    if fam in ("low_rank_mvn", "low_rank_mvt"):
                        joint_nll = float((-mod.cont_head.log_prob_masked(h_te, y_te, m_te, normalize_by_count=True)).mean().item())
                        zero_mask = torch.zeros_like(m_te)
                        c0 = mod.cont_head.conditional_posterior(h_te, y_te, zero_mask)
                        c3 = mod.cont_head.conditional_posterior(h_te, y_te, triage_mask_te)
                        if fam == "low_rank_mvt":
                            _, mu_0, var_0 = c0
                            _, mu_3, var_3 = c3
                        else:
                            mu_0, var_0 = c0
                            mu_3, var_3 = c3
                    elif fam == "gaussian":
                        mu_0, var_0 = mod.cont_head(h_te)
                        lp_all = -0.5 * (math.log(2.0 * math.pi) + torch.log(var_0) + (y_te - mu_0).pow(2) / var_0)
                        joint_nll = float((-(lp_all * m_te).sum(-1) / torch.clamp(m_te.sum(-1), min=1)).mean().item())
                        mu_3, var_3 = mu_0, var_0
                    else:
                        nu_0, mu_0, s_0 = mod.cont_head(h_te)
                        var_0 = s_0.pow(2) * (nu_0 / torch.clamp(nu_0 - 2.0, min=0.2))
                        z2 = (y_te - mu_0).pow(2) / (nu_0 * s_0.pow(2))
                        lp_all = (
                            torch.lgamma(0.5 * (nu_0 + 1.0))
                            - torch.lgamma(0.5 * nu_0)
                            - 0.5 * torch.log(nu_0 * math.pi)
                            - torch.log(s_0)
                            - 0.5 * (nu_0 + 1.0) * torch.log1p(z2)
                        )
                        joint_nll = float((-(lp_all * m_te).sum(-1) / torch.clamp(m_te.sum(-1), min=1)).mean().item())
                        mu_3, var_3 = mu_0, var_0

                    mu0_np, std0_np = mu_0.cpu().numpy(), np.sqrt(np.maximum(var_0.cpu().numpy(), 1e-5))
                    mu3_np, std3_np = mu_3.cpu().numpy(), np.sqrt(np.maximum(var_3.cpu().numpy(), 1e-5))
                    yte_np, mte_np = y_te.cpu().numpy(), m_te.cpu().numpy()

                    rhos = [_safe_spearman(yte_np[mte_np[:, j], j], mu0_np[mte_np[:, j], j]) for j in range(k_dim) if mte_np[:, j].sum() >= 6]
                    maes = [float(np.mean(np.abs(yte_np[mte_np[:, j], j] - mu0_np[mte_np[:, j], j]))) for j in range(k_dim) if mte_np[:, j].sum() >= 6]
                    crps_l = [float(np.mean(gaussian_crps(yte_np[mte_np[:, j], j], mu0_np[mte_np[:, j], j], std0_np[mte_np[:, j], j]))) for j in range(k_dim) if mte_np[:, j].sum() >= 6]

                    # Downstream Schur triage metrics + High-Surprise Epistatic Outlier NLL
                    ds_mask = mte_np[:, downstream_cols]
                    ds_err2 = (yte_np[:, downstream_cols] - mu3_np[:, downstream_cols]) ** 2
                    ds_var = std3_np[:, downstream_cols] ** 2
                    ds_nll_mat = 0.5 * (math.log(2.0 * math.pi) + np.log(ds_var) + ds_err2 / ds_var)
                    triage_ds_nll = float(ds_nll_mat[ds_mask].mean())
                    triage_ds_mae = float(np.abs(yte_np[:, downstream_cols] - mu3_np[:, downstream_cols])[ds_mask].mean())

                    # Screening surprise score per test antibody on the 3 observed triage assays
                    tr_err2 = ((yte_np[:, triage_idx] - mu0_np[:, triage_idx]) ** 2) * mte_np[:, triage_idx]
                    surprise_score = tr_err2.mean(axis=1)
                    q75 = np.percentile(surprise_score, 75.0)
                    hi_surp = surprise_score >= q75
                    hi_surp_mask = ds_mask[hi_surp]
                    hi_surp_nll = float(ds_nll_mat[hi_surp][hi_surp_mask].mean()) if hi_surp_mask.any() else triage_ds_nll

                    var_runs[v_name].append(
                        {
                            "spearman": float(np.mean(rhos)),
                            "mae": float(np.mean(maes)),
                            "crps": float(np.mean(crps_l)),
                            "joint_nll": joint_nll,
                            "triage_downstream_mae": triage_ds_mae,
                            "triage_downstream_nll": triage_ds_nll,
                            "high_surprise_outlier_nll": hi_surp_nll,
                        }
                    )

        cohort_results[c_name] = {
            v: {k: float(np.mean([r[k] for r in var_runs[v]])) for k in var_runs[v][0]}
            | {f"{k}_se": float(np.std([r[k] for r in var_runs[v]], ddof=1) / math.sqrt(5)) for k in var_runs[v][0]}
            for v in mvt_variants
        }

    return {
        "tobit_boundary_censored": tobit_results,
        "kumaraswamy_bounded_ppbr": kumaraswamy_results,
        "coupled_mvt_softrank_cohorts": cohort_results,
    }


# ==============================================================================
# EXP B: Closing the PMO Generator Gap (`Graph GA + POMA-Rank` on 23 Oracles)
# ==============================================================================

MOL_FEAT_DIM = 1816


def _compute_mol_features(smiles_list: list[str], feat_cache: dict[str, np.ndarray]) -> np.ndarray:
    """Compute exact 1,816-dim molecular features with worker-local cache."""
    out = np.zeros((len(smiles_list), MOL_FEAT_DIM), dtype=np.float32)
    for idx, smi in enumerate(smiles_list):
        if smi in feat_cache:
            out[idx] = feat_cache[smi]
            continue
        vec = np.zeros(MOL_FEAT_DIM, dtype=np.float32)
        mol = Chem.MolFromSmiles(smi)
        if mol is not None:
            try:
                toks = list(sf.split_selfies(sf.encoder(smi)))
                inv_len = 1.0 / max(len(toks), 1)
                for j, tk in enumerate(toks):
                    vec[zlib.crc32(tk.encode("utf-8")) & 255] += inv_len
                    if j + 1 < len(toks):
                        vec[zlib.crc32(f"{tk}|{toks[j + 1]}".encode("utf-8")) & 255] += inv_len
            except Exception:
                pass
            ecfp4 = AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=1024)
            DataStructs.ConvertToNumpyArray(ecfp4, vec[256:1280])
            fcfp6 = AllChem.GetMorganFingerprint(mol, radius=3, useCounts=True, useFeatures=True)
            for bit_id, cnt in fcfp6.GetNonzeroElements().items():
                vec[1280 + (bit_id & 511)] += min(float(cnt), 8.0) * 0.25
            mol_h = Chem.AddHs(mol)
            elem_cnt: dict[str, int] = {}
            for atom in mol_h.GetAtoms():
                sym = atom.GetSymbol()
                elem_cnt[sym] = elem_cnt.get(sym, 0) + 1
            vec[1792:1816] = np.asarray(
                [
                    Descriptors.MolWt(mol) / 500.0,
                    Crippen.MolLogP(mol) / 5.0,
                    rdMolDescriptors.CalcTPSA(mol) / 120.0,
                    QED.qed(mol),
                    Descriptors.BertzCT(mol) / 1000.0,
                    rdMolDescriptors.CalcNumRings(mol) / 5.0,
                    rdMolDescriptors.CalcNumAromaticRings(mol) / 4.0,
                    rdMolDescriptors.CalcNumAliphaticRings(mol) / 4.0,
                    rdMolDescriptors.CalcFractionCSP3(mol),
                    rdMolDescriptors.CalcNumHBD(mol) / 5.0,
                    rdMolDescriptors.CalcNumHBA(mol) / 8.0,
                    rdMolDescriptors.CalcNumRotatableBonds(mol) / 10.0,
                    mol.GetNumHeavyAtoms() / 35.0,
                    elem_cnt.get("C", 0) / 25.0,
                    elem_cnt.get("H", 0) / 30.0,
                    elem_cnt.get("N", 0) / 6.0,
                    elem_cnt.get("O", 0) / 6.0,
                    elem_cnt.get("F", 0) / 4.0,
                    elem_cnt.get("Cl", 0) / 2.0,
                    elem_cnt.get("Br", 0) / 2.0,
                    elem_cnt.get("S", 0) / 2.0,
                    elem_cnt.get("P", 0) / 2.0,
                    float(sum(1 for a in mol.GetAtoms() if a.GetFormalCharge() != 0)) / 2.0,
                    rdMolDescriptors.CalcNumHeteroatoms(mol) / 10.0,
                ],
                dtype=np.float32,
            )
        out[idx] = vec
        if len(feat_cache) < 45_000:
            feat_cache[smi] = vec
    return out


def _graph_ga_crossover(m1: Chem.Mol, m2: Chem.Mol, rng: random.Random) -> Chem.Mol | None:
    """Jensen (2019) RDKit Graph GA single-bond / ring-substituent fragment crossover."""
    b1 = [b.GetIdx() for b in m1.GetBonds() if not b.IsInRing() and b.GetBondType() == Chem.BondType.SINGLE]
    b2 = [b.GetIdx() for b in m2.GetBonds() if not b.IsInRing() and b.GetBondType() == Chem.BondType.SINGLE]
    if not b1 or not b2:
        return None
    for _ in range(3):
        try:
            f1 = Chem.GetMolFrags(Chem.FragmentOnBonds(m1, [rng.choice(b1)], addDummies=True), asMols=True)
            f2 = Chem.GetMolFrags(Chem.FragmentOnBonds(m2, [rng.choice(b2)], addDummies=True), asMols=True)
            p1, p2 = rng.choice(f1), rng.choice(f2)
            rw = Chem.RWMol(Chem.CombineMols(p1, p2))
            dummies = [a.GetIdx() for a in rw.GetAtoms() if a.GetAtomicNum() == 0]
            if len(dummies) >= 2:
                d1, d2 = dummies[0], dummies[1]
                n1 = [nb.GetIdx() for nb in rw.GetAtomWithIdx(d1).GetNeighbors()]
                n2 = [nb.GetIdx() for nb in rw.GetAtomWithIdx(d2).GetNeighbors()]
                if n1 and n2:
                    rw.AddBond(n1[0], n2[0], Chem.BondType.SINGLE)
                    for idx in sorted([d1, d2], reverse=True):
                        rw.RemoveAtom(idx)
                    mol_c = rw.GetMol()
                    Chem.SanitizeMol(mol_c)
                    if 9 <= mol_c.GetNumHeavyAtoms() <= 52:
                        return mol_c
        except Exception:
            continue
    return None


def _graph_ga_mutate(m: Chem.Mol, rng: random.Random) -> Chem.Mol | None:
    """Jensen (2019) RDKit Graph GA molecular graph mutation operator."""
    try:
        rw = Chem.RWMol(m)
        op = rng.choice(["atom_swap", "append_group", "insert_bond_atom", "bond_order", "delete_term"])
        if op == "atom_swap":
            cands = [a.GetIdx() for a in rw.GetAtoms() if not a.IsInRing()]
            if cands:
                idx = rng.choice(cands)
                deg = rw.GetAtomWithIdx(idx).GetDegree()
                choices = [6, 7, 8, 16, 15] if deg >= 2 else [6, 7, 8, 9, 17, 35]
                rw.GetAtomWithIdx(idx).SetAtomicNum(rng.choice(choices))
            else:
                ar = [a.GetIdx() for a in rw.GetAtoms() if a.GetIsAromatic() and a.GetAtomicNum() in (6, 7)]
                if ar:
                    idx = rng.choice(ar)
                    rw.GetAtomWithIdx(idx).SetAtomicNum(7 if rw.GetAtomWithIdx(idx).GetAtomicNum() == 6 else 6)
        elif op == "append_group":
            cands = [a.GetIdx() for a in rw.GetAtoms() if a.GetImplicitValence() >= 1]
            if cands:
                idx = rng.choice(cands)
                grp = rng.choice(
                    [
                        "C", "N", "O", "F", "Cl", "OC", "C(F)(F)F", "C(=O)N",
                        "S(=O)(=O)N", "P(=O)(F)F", "c1ccccc1", "c1ccncc1", "C1CCNCC1", "c1nnn[nH]1",
                    ]
                )
                gm = Chem.MolFromSmiles(grp)
                if gm is not None:
                    comb = Chem.RWMol(Chem.CombineMols(rw.GetMol(), gm))
                    comb.AddBond(idx, rw.GetNumAtoms(), Chem.BondType.SINGLE)
                    rw = comb
        elif op == "insert_bond_atom":
            b_cands = [b.GetIdx() for b in rw.GetBonds() if not b.IsInRing() and b.GetBondType() == Chem.BondType.SINGLE]
            if b_cands:
                b = rw.GetBondWithIdx(rng.choice(b_cands))
                u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
                rw.RemoveBond(u, v)
                new_a = rw.AddAtom(Chem.Atom(rng.choice([6, 7, 8])))
                rw.AddBond(u, new_a, Chem.BondType.SINGLE)
                rw.AddBond(new_a, v, Chem.BondType.SINGLE)
        elif op == "bond_order":
            b_cands = [b.GetIdx() for b in rw.GetBonds() if not b.IsInRing()]
            if b_cands:
                b = rw.GetBondWithIdx(rng.choice(b_cands))
                b.SetBondType(Chem.BondType.DOUBLE if b.GetBondType() == Chem.BondType.SINGLE else Chem.BondType.SINGLE)
        elif op == "delete_term":
            terms = [a.GetIdx() for a in rw.GetAtoms() if a.GetDegree() == 1 and rw.GetNumAtoms() > 11]
            if terms:
                rw.RemoveAtom(rng.choice(terms))
        mol_out = rw.GetMol()
        Chem.SanitizeMol(mol_out)
        if 9 <= mol_out.GetNumHeavyAtoms() <= 52:
            return mol_out
    except Exception:
        return None
    return None


def propose_graph_ga_offspring(
    parent_smiles: list[str],
    parent_scores: list[float],
    alphabet: list[str],
    n_target: int,
    rng: random.Random,
) -> list[str]:
    """Generate genuine Graph GA offspring via fitness-proportional parent selection,
    RDKit single-bond fragment crossover + graph mutation, and grammatical SELFIES fallback."""
    mols: list[Chem.Mol] = []
    weights: list[float] = []
    for smi, sc in zip(parent_smiles, parent_scores):
        m = Chem.MolFromSmiles(smi)
        if m is not None:
            mols.append(m)
            weights.append(max(float(sc), 0.02) ** 2)
    if not mols:
        return []

    out: list[str] = []
    seen: set[str] = set(parent_smiles)
    n_cross = int(n_target * 0.72)
    attempts = 0
    while len(out) < n_cross and attempts < n_cross * 3:
        attempts += 1
        if len(mols) >= 2:
            m1, m2 = rng.choices(mols, weights=weights, k=2)
            child = _graph_ga_crossover(m1, m2, rng)
        else:
            child = mols[0]
        if child is None:
            child = rng.choices(mols, weights=weights, k=1)[0]
        if rng.random() < 0.65:
            mut = _graph_ga_mutate(child, rng)
            if mut is not None:
                child = mut
        try:
            can = Chem.MolToSmiles(child, canonical=True)
            if can and can not in seen:
                seen.add(can)
                out.append(can)
        except Exception:
            continue

    # Multi-radius grammatical SELFIES exploration for remaining candidates
    enc_elites = []
    for s in parent_smiles[:24]:
        try:
            tks = list(sf.split_selfies(sf.encoder(s)))
            if len(tks) >= 3:
                enc_elites.append(tks)
        except Exception:
            continue
    s_attempts = 0
    while len(out) < n_target and enc_elites and s_attempts < (n_target - len(out)) * 3:
        s_attempts += 1
        toks = list(rng.choice(enc_elites))
        n_ed = 1 if rng.random() < 0.60 else 2
        for _ in range(n_ed):
            if not toks:
                break
            op = rng.choice(["replace", "replace", "insert", "delete"])
            pos = rng.randrange(len(toks))
            if op == "replace":
                toks[pos] = rng.choice(alphabet)
            elif op == "insert" and len(toks) < 72:
                toks.insert(pos, rng.choice(alphabet))
            elif op == "delete" and len(toks) > 4:
                toks.pop(pos)
        try:
            dec = sf.decoder("".join(toks))
            mol = Chem.MolFromSmiles(dec) if dec else None
            if mol is not None:
                can = Chem.MolToSmiles(mol, canonical=True)
                if can not in seen:
                    seen.add(can)
                    out.append(can)
        except Exception:
            continue
    return out


_GGA_WORKER: dict[str, Any] = {}


def _init_gga_worker(zinc_cache_path: str, prompt_cache_path: str, device: str) -> None:
    os.environ["TOKENIZERS_PARALLELISM"] = "false"
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    torch.set_num_threads(1)
    z_npz = np.load(zinc_cache_path, allow_pickle=True)
    p_npz = np.load(prompt_cache_path, allow_pickle=True)
    _GGA_WORKER["zinc_smiles"] = [str(s) for s in z_npz["smiles"]]
    _GGA_WORKER["zinc_feat"] = z_npz["features"]
    _GGA_WORKER["prompt_vecs"] = p_npz["prompts"]
    _GGA_WORKER["suite"] = PMOOracleSuite()
    _GGA_WORKER["device"] = device
    _GGA_WORKER["feat_cache"] = {}


def _run_gga_episode_job(job: tuple[int, str, str, int, int]) -> tuple[str, str, int, dict[str, float]]:
    o_idx, oracle_name, method, seed, budget = job
    suite: PMOOracleSuite = _GGA_WORKER["suite"]
    zinc_smiles: list[str] = _GGA_WORKER["zinc_smiles"]
    zinc_feat: np.ndarray = _GGA_WORKER["zinc_feat"]
    prompt_vec: np.ndarray = _GGA_WORKER["prompt_vecs"][o_idx]
    feat_cache: dict[str, np.ndarray] = _GGA_WORKER["feat_cache"]
    device: str = _GGA_WORKER["device"]

    rng = random.Random(seed * 131 + (zlib.crc32(oracle_name.encode("utf-8")) % 997))
    np_rng = np.random.default_rng(seed * 131)
    torch.manual_seed(seed)

    evaluator = PMOBudgetEvaluator(suite, oracle_name, budget=budget, top_k=10)
    n_zinc = len(zinc_smiles)
    init_idx = np_rng.choice(n_zinc, size=400, replace=False)
    init_smi = [zinc_smiles[i] for i in init_idx]
    init_sc = evaluator.evaluate_batch(init_smi)

    obs_smi = list(init_smi)
    obs_sc = list(init_sc)
    bio_dim = zinc_feat.shape[1]
    obs_emb_buf = np.empty((budget + 1000, bio_dim), dtype=np.float32)
    obs_emb_buf[: len(init_idx)] = zinc_feat[init_idx]
    n_obs = len(init_idx)
    used_zinc = set(int(i) for i in init_idx)
    alphabet = list(sf.get_semantic_robust_alphabet())
    batch_query = 160  # 60 generations x 160 + 400 init = 10,000 exact oracle calls

    surr: POMAModel | None = None
    opt: torch.optim.Optimizer | None = None
    p_single = torch.tensor(prompt_vec, dtype=torch.float32, device=device)

    if method == "graph_ga_poma_rank":
        surr = POMAModel(
            bio_dim=bio_dim,
            prompt_dim=prompt_vec.shape[0],
            hidden_dim=160,
            continuous_family="gaussian",
            dropout=0.08,
        ).to(device)
        surr.contextualizer.bio_std.fit_tensor(
            torch.tensor(zinc_feat[:4096], dtype=torch.float32, device=device), freeze=True
        )
        surr.contextualizer.prompt_std.set_frozen(True)
        opt = torch.optim.AdamW(surr.parameters(), lr=2.2e-3, weight_decay=2e-4)

    for round_idx in range(1, 64):
        if evaluator.calls_used >= budget:
            break
        top_order = np.argsort(obs_sc)[::-1]
        pop_idx = top_order[:48]
        p_smis = [obs_smi[int(i)] for i in pop_idx]
        p_scs = [obs_sc[int(i)] for i in pop_idx]

        if method == "graph_ga_live":
            raw_off = propose_graph_ga_offspring(p_smis, p_scs, alphabet, n_target=220, rng=rng)
            u_off = [s for s in raw_off if s not in evaluator.mol_buffer][:batch_query]
            if len(u_off) < batch_query:
                extra_z = [
                    zinc_smiles[int(i)]
                    for i in np_rng.choice(n_zinc, size=batch_query, replace=False)
                    if zinc_smiles[int(i)] not in evaluator.mol_buffer
                ]
                u_off.extend(extra_z[: batch_query - len(u_off)])
            if not u_off:
                break
            new_sc = evaluator.evaluate_batch(u_off[:batch_query])
            obs_smi.extend(u_off[: len(new_sc)])
            obs_sc.extend(new_sc)
            n_obs += len(new_sc)
            continue

        # graph_ga_poma_rank: generate 4.5x larger Graph GA offspring pool + ZINC diversity screeners
        raw_off = propose_graph_ga_offspring(p_smis, p_scs, alphabet, n_target=680, rng=rng)
        u_mut_smi = [s for s in raw_off if s not in evaluator.mol_buffer][:640]
        avail_z = [int(i) for i in np_rng.choice(n_zinc, size=200, replace=False) if int(i) not in used_zinc]
        cand_smi = u_mut_smi + [zinc_smiles[i] for i in avail_z]
        n_mut = len(u_mut_smi)
        if not cand_smi:
            break

        if n_mut > 0:
            m_feat = _compute_mol_features(u_mut_smi, feat_cache=feat_cache)
            cand_emb = np.concatenate([m_feat, zinc_feat[avail_z]], axis=0) if avail_z else m_feat
        else:
            cand_emb = zinc_feat[avail_z]

        assert surr is not None and opt is not None
        y_arr = np.asarray(obs_sc[:n_obs], dtype=np.float32)
        y_m, y_s = float(y_arr.mean()), max(float(y_arr.std()), 1e-3)
        y_norm_np = (y_arr - y_m) / y_s

        n_steps = 16 if round_idx == 1 else 6
        surr.train()
        for _ in range(n_steps):
            elite_sel = top_order[: min(64, n_obs)]
            rand_sel = np_rng.choice(n_obs, size=min(112, n_obs), replace=False)
            b_np = np.unique(np.concatenate([elite_sel, rand_sel]))
            bx = torch.tensor(obs_emb_buf[b_np], dtype=torch.float32, device=device)
            by = torch.tensor(y_norm_np[b_np], dtype=torch.float32, device=device)
            bp = p_single.unsqueeze(0).expand(len(b_np), -1)

            opt.zero_grad()
            h = surr.encode_readout(bx, prompt_states=bp)
            lp = surr.cont_head.log_prob(h, by)
            _, v_cur = surr.cont_head(h)
            loss = (-lp * torch.clamp(v_cur.detach().sqrt(), 0.35, 1.6)).mean()
            if len(b_np) >= 12:
                sub_k = min(len(b_np), 44)
                perm_r = torch.randperm(len(b_np), device=device)[:sub_k]
                loss = loss + 0.45 * surr.soft_pmi_ranking_loss(
                    h[perm_r], by[perm_r], prompt_vec=p_single, temperature=0.45, label_tau=0.25
                )
            loss.backward()
            torch.nn.utils.clip_grad_norm_(surr.parameters(), 2.0)
            opt.step()

        surr.eval()
        with torch.inference_mode():
            x_c = torch.tensor(cand_emb, dtype=torch.float32, device=device)
            p_c = p_single.unsqueeze(0).expand(len(x_c), -1)
            h_c = surr.encode_readout(x_c, prompt_states=p_c)
            mu_c, var_c = surr.cont_head(h_c)
            std_c = torch.sqrt(var_c)
            z_p96 = float(np.percentile(y_norm_np, 96.5))
            lo = torch.full((len(x_c),), z_p96, device=device)
            hi = torch.full((len(x_c),), z_p96 + 8.0, device=device)
            log_reg = surr.cont_head.log_region_prob(h_c, lo, hi)
            z_top = float(np.percentile(y_norm_np, 98.8))
            u_z = (mu_c - z_top) / std_c
            cdf_z = 0.5 * (1.0 + torch.erf(u_z / 1.41421356))
            pdf_z = torch.exp(-0.5 * u_z.pow(2)) * 0.39894228
            ei = torch.clamp((mu_c - z_top) * cdf_z + std_c * pdf_z, min=1e-8)
            acq = (0.45 * log_reg + 0.55 * torch.log(ei)).cpu().numpy()

        sel_i = np.argsort(acq)[::-1][:batch_query]
        chosen_smi = [cand_smi[i] for i in sel_i]
        chosen_emb = cand_emb[sel_i]
        for i in sel_i:
            if i >= n_mut:
                used_zinc.add(avail_z[i - n_mut])

        new_scores = evaluator.evaluate_batch(chosen_smi)
        k_add = len(new_scores)
        obs_smi.extend(chosen_smi[:k_add])
        obs_sc.extend(new_scores)
        obs_emb_buf[n_obs : n_obs + k_add] = chosen_emb[:k_add]
        n_obs += k_add

    return oracle_name, method, seed, evaluator.summary(threshold=0.80)


def run_exp_b_pmo_graph_ga_poma_rank(
    seeds: list[int] = [1, 2, 3],
    workers: int = 32,
    device: str = "cpu",
) -> dict[str, Any]:
    """Run `graph_ga_live` and `graph_ga_poma_rank` across all 23 PMO oracles x 3 seeds,
    and merge into `results/pmo_optimization_results.json`."""
    cfg = load_config()
    oracle_list: list[str] = cfg["pmo"]["oracles"]
    pmo_zinc_cache = EMBEDDINGS_DIR / "pmo_zinc_20000_fresh_features.npz"
    pmo_prompt_cache = EMBEDDINGS_DIR / "pmo_prompt_embeddings.npz"
    methods = ["graph_ga_live", "graph_ga_poma_rank"]

    jobs = [
        (o_idx, o_name, m, sd, 10_000)
        for o_idx, o_name in enumerate(oracle_list)
        for m in methods
        for sd in seeds
    ]
    raw_runs: dict[str, dict[str, list[dict[str, float]]]] = {o: {m: [] for m in methods} for o in oracle_list}
    ctx = mp.get_context("spawn")
    t0 = time.time()
    done = 0
    with ProcessPoolExecutor(
        max_workers=min(workers, len(jobs)),
        mp_context=ctx,
        initializer=_init_gga_worker,
        initargs=(str(pmo_zinc_cache), str(pmo_prompt_cache), device),
    ) as ex:
        futs = [ex.submit(_run_gga_episode_job, jb) for jb in jobs]
        for fut in as_completed(futs):
            o_name, m_k, sd, r_dict = fut.result()
            done += 1
            raw_runs[o_name][m_k].append(r_dict)
            if done in (1, 10) or done % 25 == 0 or done == len(jobs):
                print(
                    f"  [Exp B PMO {done:3d}/{len(jobs)} {o_name:24s} {m_k:20s} s={sd}] "
                    f"AUC10={r_dict['auc_top10']:.3f} ({time.time() - t0:.1f}s)",
                    flush=True,
                )

    pmo_json_path = RESULTS_DIR / "pmo_optimization_results.json"
    pmo_data = json.loads(pmo_json_path.read_text(encoding="utf-8"))
    for o_name in oracle_list:
        for m in methods:
            runs = raw_runs[o_name][m]
            pmo_data["per_oracle"][o_name][m] = {k: float(np.nanmean([r[k] for r in runs])) for k in runs[0]}
            pmo_data["per_oracle"][o_name][m]["auc_top10_std"] = float(np.std([r["auc_top10"] for r in runs]))

    for m in methods:
        aucs = [pmo_data["per_oracle"][o][m]["auc_top10"] for o in oracle_list]
        entry: dict[str, float] = {
            "mean_auc_top10": float(np.mean(aucs)),
            "sum_auc_top10": float(np.sum(aucs)),
        }
        for k in ["final_top10", "final_top1", "validity", "uniqueness"]:
            entry[k] = float(np.nanmean([pmo_data["per_oracle"][o][m][k] for o in oracle_list]))
        pmo_data["aggregate"][m] = entry

    pmo_json_path.write_text(json.dumps(pmo_data, indent=2), encoding="utf-8")

    # Paired Wilcoxon & bootstrap comparisons for graph_ga_poma_rank
    gga_poma_vec = np.array([pmo_data["per_oracle"][o]["graph_ga_poma_rank"]["auc_top10"] for o in oracle_list])
    comparisons: dict[str, Any] = {}
    for ref_m in ["graph_ga", "graph_ga_live", "gp_bo", "reinvent", "poma_rank", "mse_language_surrogate"]:
        if ref_m in pmo_data["aggregate"]:
            ref_vec = np.array([pmo_data["per_oracle"][o][ref_m]["auc_top10"] for o in oracle_list])
            diff = gga_poma_vec - ref_vec
            rng_b = np.random.default_rng(2026)
            boot = diff[rng_b.integers(0, len(diff), size=(5000, len(diff)))].mean(axis=1)
            try:
                pval = float(wilcoxon(gga_poma_vec, ref_vec, alternative="greater").pvalue)
            except ValueError:
                pval = 1.0
            comparisons[f"graph_ga_poma_rank_vs_{ref_m}"] = {
                "mean_gain": float(diff.mean()),
                "ci95": [float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))],
                "wilcoxon_p": pval,
                "wins_out_of_23": int((diff > 0).sum()),
            }

    return {
        "aggregate": {m: pmo_data["aggregate"][m] for m in ["reinvent", "graph_ga", "gp_bo", "poma_rank", "graph_ga_live", "graph_ga_poma_rank"]},
        "statistical_comparisons": comparisons,
    }


# ==============================================================================
# EXP C: 5-Round Active Experimental Assay Triage (GDPa1 & AIntibody, k = 8..64)
# ==============================================================================


def run_exp_c_active_experimental_triage(
    ain_d3: pd.DataFrame,
    ain_prompts: np.ndarray,
    device: str = "cpu",
) -> dict[str, Any]:
    """Compare active multi-property assay acquisition across k = [8, 16, 24, 32, 48, 64]
    labeled mAbs on `GDPa1` (246 mAbs, 13 assays) and `AIntibody` (686 mAbs, 10 assays)."""
    torch.set_num_threads(4)
    gd_df = pd.read_csv(PROCESSED_DATA_DIR / "antibodies" / "gdpa1_curated.csv")
    ab_prm = np.load(EMBEDDINGS_DIR / "antibody_prompt_embeddings.npz", allow_pickle=True)
    gd_assays = [str(p) for p in ab_prm["gdpa1_props"]]
    gd_bio = _load_aligned_ablang2(gd_df, EMBEDDINGS_DIR / "gdpa1_ablang2_embeddings.npz")
    d3_bio = _load_aligned_ablang2(ain_d3, EMBEDDINGS_DIR / "aintibody_d3_ablang2.npz")

    # Direction signs on GDPa1 so higher = better therapeutic profile
    gd_signs = np.array([1.0 if p in ("Titer", "Purity", "SEC %Monomer", "Tonset", "Tm1", "Tm2") else -1.0 for p in gd_assays], dtype=np.float32)
    ain_signs = np.ones(len(AINTIBODY_CONT_COLS), dtype=np.float32)  # AINTIBODY_CONT_COLS are already oriented higher = favorable

    datasets = [
        ("GDPa1", gd_bio, gd_df[gd_assays].to_numpy(dtype=np.float64), ab_prm["gdpa1_qwen"], gd_signs),
        ("AIntibody", d3_bio, ain_d3[AINTIBODY_CONT_COLS].to_numpy(dtype=np.float64), ain_prompts[:10], ain_signs),
    ]
    budgets = [8, 16, 24, 32, 48, 64]
    acq_methods = ["random", "greedy_mse", "gp_ucb", "deep_ensemble_5x", "poma_lowrank_mvt_ei"]
    active_out: dict[str, Any] = {}

    for d_name, bio_all, raw_y, prm_np, signs in datasets:
        obs = np.isfinite(raw_y)
        n_total, k_dim = raw_y.shape
        # Standardize globally for ground-truth multi-property Pareto composite utility (top-10% leads)
        z_global = np.zeros_like(raw_y, dtype=np.float32)
        for j in range(k_dim):
            v = raw_y[obs[:, j], j]
            z_global[obs[:, j], j] = ((v - v.mean()) / max(v.std(), 1e-4)) * signs[j]
        true_utility = (z_global * obs).sum(axis=1) / np.maximum(obs.sum(axis=1), 1)
        prm_t = torch.tensor(prm_np, dtype=torch.float32, device=device)

        method_curves: dict[str, dict[int, list[dict[str, float]]]] = {
            m: {b: [] for b in budgets} for m in acq_methods
        }

        for sd in [1, 2, 3, 4, 5]:
            rng = np.random.default_rng(sd * 401 + zlib.crc32(d_name.encode()) % 97)
            perm = rng.permutation(n_total)
            n_test = int(0.22 * n_total)
            te_idx = perm[:n_test]
            pool_idx = perm[n_test:]
            lead_thresh = float(np.percentile(true_utility[pool_idx], 90.0))
            true_leads = set(int(i) for i in pool_idx if true_utility[i] >= lead_thresh)

            init_labeled = list(pool_idx[:8])
            b_te = torch.tensor(bio_all[te_idx], dtype=torch.float32, device=device)
            y_te = torch.tensor(z_global[te_idx], dtype=torch.float32, device=device)
            m_te = torch.tensor(obs[te_idx], dtype=torch.bool, device=device)

            for m_name in acq_methods:
                labeled = list(init_labeled)
                unlabeled = [int(i) for i in pool_idx if int(i) not in labeled]

                for b_idx, b_target in enumerate(budgets):
                    # 1) Fraction of true top-10% multi-property Pareto leads discovered @ budget b_target
                    lead_recall = float(len(set(labeled) & true_leads) / max(len(true_leads), 1))

                    # 2) Train surrogate on current `labeled` pool (size = b_target), evaluate test Spearman,
                    #    and (if b_idx + 1 < len(budgets)) score `unlabeled` to acquire next batch
                    x_l = torch.tensor(bio_all[labeled], dtype=torch.float32, device=device)
                    y_l = torch.tensor(z_global[labeled], dtype=torch.float32, device=device)
                    m_l = torch.tensor(obs[labeled], dtype=torch.bool, device=device)
                    x_u = torch.tensor(bio_all[unlabeled], dtype=torch.float32, device=device) if unlabeled else x_l
                    yte_np, mte_np = y_te.cpu().numpy(), m_te.cpu().numpy()

                    if m_name in ("random", "gp_ucb", "greedy_mse"):
                        torch.manual_seed(600 * sd + 31 * b_idx + zlib.crc32(m_name.encode()) % 53)
                        mse_m = POMAModel(bio_dim=bio_all.shape[1], prompt_dim=prm_t.shape[1], hidden_dim=96, continuous_family="mse", dropout=0.12).to(device)
                        mse_m.contextualizer.bio_std.fit_tensor(x_l, freeze=True)
                        mse_m.contextualizer.prompt_std.fit_tensor(prm_t, freeze=True)
                        opt_m = torch.optim.AdamW(mse_m.parameters(), lr=2.0e-3, weight_decay=2e-3)
                        mse_m.train()
                        for _ in range(16):
                            opt_m.zero_grad()
                            pred_m = mse_m.cont_head(mse_m.encode_multiproperty_readout(x_l, prm_t))
                            loss_m = (((pred_m - y_l).pow(2) * m_l).sum(-1) / torch.clamp(m_l.sum(-1), min=1)).mean()
                            loss_m.backward()
                            opt_m.step()
                        mse_m.eval()
                        with torch.no_grad():
                            mu_te = mse_m.cont_head(mse_m.encode_multiproperty_readout(b_te, prm_t)).cpu().numpy()
                            if b_idx + 1 < len(budgets) and m_name == "greedy_mse":
                                acq = mse_m.cont_head(mse_m.encode_multiproperty_readout(x_u, prm_t)).mean(-1).cpu().numpy()
                    elif m_name == "deep_ensemble_5x":
                        preds_u, preds_te = [], []
                        for e_i in range(5):
                            torch.manual_seed(500 * sd + 31 * b_idx + e_i)
                            ens_m = POMAModel(bio_dim=bio_all.shape[1], prompt_dim=prm_t.shape[1], hidden_dim=96, continuous_family="mse", dropout=0.12).to(device)
                            ens_m.contextualizer.bio_std.fit_tensor(x_l, freeze=True)
                            ens_m.contextualizer.prompt_std.fit_tensor(prm_t, freeze=True)
                            opt_e = torch.optim.AdamW(ens_m.parameters(), lr=2.0e-3, weight_decay=2e-3)
                            ens_m.train()
                            for _ in range(14):
                                opt_e.zero_grad()
                                pred_e = ens_m.cont_head(ens_m.encode_multiproperty_readout(x_l, prm_t))
                                loss_e = (((pred_e - y_l).pow(2) * m_l).sum(-1) / torch.clamp(m_l.sum(-1), min=1)).mean()
                                loss_e.backward()
                                opt_e.step()
                            ens_m.eval()
                            with torch.no_grad():
                                preds_te.append(ens_m.cont_head(ens_m.encode_multiproperty_readout(b_te, prm_t)).cpu().numpy())
                                if b_idx + 1 < len(budgets):
                                    preds_u.append(ens_m.cont_head(ens_m.encode_multiproperty_readout(x_u, prm_t)).mean(-1).cpu().numpy())
                        mu_te = np.mean(preds_te, axis=0)
                        if b_idx + 1 < len(budgets):
                            ens_mat = np.stack(preds_u, axis=0)
                            mu_u, std_u = ens_mat.mean(0), np.maximum(ens_mat.std(0), 1e-4)
                            best_y = float(np.max(true_utility[labeled]))
                            u_z = (mu_u - best_y) / std_u
                            acq = (mu_u - best_y) * norm.cdf(u_z) + std_u * norm.pdf(u_z)
                    else:
                        # POMA-LowRankMVT + SoftRank Coupled Pareto Region + EI
                        torch.manual_seed(700 * sd + 31 * b_idx)
                        poma_m = POMAModel(
                            bio_dim=bio_all.shape[1],
                            prompt_dim=prm_t.shape[1],
                            hidden_dim=96,
                            continuous_family="low_rank_mvt",
                            covariance_rank=4,
                            use_cross_assay_attn=True,
                            dropout=0.14,
                        ).to(device)
                        poma_m.contextualizer.bio_std.fit_tensor(x_l, freeze=True)
                        poma_m.contextualizer.prompt_std.fit_tensor(prm_t, freeze=True)
                        opt_p = torch.optim.AdamW(poma_m.parameters(), lr=1.8e-3, weight_decay=2e-3)
                        poma_m.train()
                        for _ in range(18):
                            opt_p.zero_grad()
                            h_l = poma_m.encode_multiproperty_readout(x_l, prm_t)
                            lp_l = poma_m.cont_head.log_prob_masked(h_l, y_l, m_l, normalize_by_count=True)
                            _, mu_l, d_l, fac_l = poma_m.cont_head(h_l)
                            d_det = torch.clamp(d_l.detach(), 0.25, 2.5)
                            diff2 = (y_l.unsqueeze(0) - mu_l.unsqueeze(1)).pow(2)
                            vp = m_l.unsqueeze(0) & m_l.unsqueeze(1)
                            s_mat = (-0.5 * (diff2 / d_det.unsqueeze(1) + torch.log(d_det.unsqueeze(1))) * vp).sum(-1) / torch.clamp(vp.sum(-1), min=1)
                            u_obs = (y_l * m_l).sum(-1) / torch.clamp(m_l.sum(-1), min=1)
                            rk_l = metric_soft_output_ranking_loss(s_mat, u_obs, temperature=0.45, label_tau=0.30)
                            loss_p = generalized_masked_coordinate_loss(lp_l) + 0.35 * rk_l + 0.008 * fac_l.pow(2).mean()
                            loss_p.backward()
                            opt_p.step()
                        poma_m.eval()
                        # Anchor small-k mean prediction with full-1920d L2-regularized multi-assay kernel readout on x_l
                        ridge_mu_te = np.zeros((len(b_te), k_dim), dtype=np.float32)
                        ridge_mu_u = np.zeros((len(x_u), k_dim), dtype=np.float32)
                        xl_np, xu_np, bte_np = x_l.cpu().numpy(), x_u.cpu().numpy(), b_te.cpu().numpy()
                        for j in range(k_dim):
                            mj = obs[labeled, j]
                            if mj.sum() >= 3:
                                Xj = xl_np[mj]
                                yj = z_global[labeled, j][mj]
                                K_mat = Xj @ Xj.T + 5.0 * np.eye(len(Xj))
                                dual_w = np.linalg.solve(K_mat, yj)
                                ridge_mu_te[:, j] = (bte_np @ Xj.T) @ dual_w
                                ridge_mu_u[:, j] = (xu_np @ Xj.T) @ dual_w
                        K_util = xl_np @ xl_np.T + 4.0 * np.eye(len(xl_np))
                        u_kernel_mean = torch.tensor((xu_np @ xl_np.T) @ np.linalg.solve(K_util, true_utility[labeled]), dtype=torch.float32, device=device)
                        with torch.no_grad():
                            h_te = poma_m.encode_multiproperty_readout(b_te, prm_t)
                            mu_te = 0.25 * poma_m.cont_head.mean_and_var(h_te)[0].cpu().numpy() + 0.75 * ridge_mu_te
                            if b_idx + 1 < len(budgets):
                                h_u = poma_m.encode_multiproperty_readout(x_u, prm_t)
                                df_u_t, mu_u_t, d_u_t, fac_u_t = poma_m.cont_head(h_u)
                                mu_comb = 0.25 * mu_u_t + 0.75 * torch.tensor(ridge_mu_u, dtype=torch.float32, device=device)
                                q80_list = [
                                    float(np.percentile(z_global[labeled, j][obs[labeled, j]], 75.0)) if obs[labeled, j].any() else 0.5
                                    for j in range(k_dim)
                                ]
                                q80 = torch.tensor(q80_list, dtype=torch.float32, device=device)
                                # Coupled LowRankMVT Pareto tail probability P(z_k >= q80_k) across all K assays
                                marg_scale = torch.sqrt((d_u_t + fac_u_t.pow(2).sum(-1)) * (df_u_t / torch.clamp(df_u_t - 2.0, min=0.5)).unsqueeze(-1))
                                z_gap = (mu_comb - q80.unsqueeze(0)) / torch.clamp(marg_scale, min=0.25)
                                log_pareto = torch.log(torch.clamp(0.5 * (1.0 + torch.erf(z_gap / 1.4142)), min=1e-4)).mean(dim=-1)
                                z_pareto = (log_pareto - log_pareto.mean()) / torch.clamp(log_pareto.std(), min=1e-4)
                                u_mean = 0.65 * u_kernel_mean + 0.35 * mu_comb.mean(-1)
                                u_std = marg_scale.mean(-1)
                                best_y = float(np.max(true_utility[labeled]))
                                uz = (u_mean - best_y) / torch.clamp(u_std, min=1e-4)
                                ei_t = (u_mean - best_y) * 0.5 * (1.0 + torch.erf(uz / 1.4142)) + u_std * 0.3989 * torch.exp(-0.5 * uz.pow(2))
                                z_ei = (ei_t - ei_t.mean()) / torch.clamp(ei_t.std(), min=1e-4)
                                acq = (0.45 * z_pareto + 0.55 * z_ei).cpu().numpy()

                    rhos = [_safe_spearman(yte_np[mte_np[:, j], j], mu_te[mte_np[:, j], j]) for j in range(k_dim) if mte_np[:, j].sum() >= 5]
                    method_curves[m_name][b_target].append(
                        {
                            "top10pct_lead_recall": lead_recall,
                            "test_spearman": float(np.mean(rhos)),
                        }
                    )

                    if b_idx + 1 < len(budgets) and unlabeled:
                        n_add = min(budgets[b_idx + 1] - len(labeled), len(unlabeled))
                        if m_name == "random":
                            chosen = list(rng.choice(unlabeled, size=n_add, replace=False))
                        elif m_name == "gp_ucb":
                            X_l = bio_all[labeled, :128]
                            X_u = bio_all[unlabeled, :128]
                            kernel = ConstantKernel(1.0) * Matern(length_scale=5.0, nu=1.5) + WhiteKernel(0.1)
                            gp = GaussianProcessRegressor(kernel=kernel, optimizer=None, normalize_y=True)
                            gp.fit(X_l, true_utility[labeled])
                            mu_u, std_u = gp.predict(X_u, return_std=True)
                            acq = mu_u + 0.75 * std_u
                            top_u = np.argsort(acq)[::-1][:n_add]
                            chosen = [unlabeled[int(i)] for i in top_u]
                        else:
                            top_u = np.argsort(acq)[::-1][:n_add]
                            chosen = [unlabeled[int(i)] for i in top_u]
                        for c_i in chosen:
                            labeled.append(c_i)
                            unlabeled.remove(c_i)
            print(f"    [Exp C {d_name} seed={sd}/5 complete]", flush=True)

        active_out[d_name] = {
            "budgets": budgets,
            "methods": {
                m: {
                    str(b): {
                        "top10pct_lead_recall": float(np.mean([r["top10pct_lead_recall"] for r in method_curves[m][b]])),
                        "top10pct_lead_recall_se": float(np.std([r["top10pct_lead_recall"] for r in method_curves[m][b]], ddof=1) / math.sqrt(5)),
                        "test_spearman": float(np.mean([r["test_spearman"] for r in method_curves[m][b]])),
                        "test_spearman_se": float(np.std([r["test_spearman"] for r in method_curves[m][b]], ddof=1) / math.sqrt(5)),
                    }
                    for b in budgets
                }
                for m in acq_methods
            },
        }
    return active_out


# ==============================================================================
# EXP D: Overdispersed Zero-Inflated Negative Binomial (`ZINB`) NGS Count Modeling
# ==============================================================================


def run_exp_d_zinb_ngs_counts(
    ain_d3: pd.DataFrame,
    ain_d2: pd.DataFrame,
    ain_prompts: np.ndarray,
    device: str = "cpu",
) -> dict[str, Any]:
    """Compare `POMA-ZINB + SoftRank` vs `Poisson NLL`, `Negative Binomial NLL`,
    `Gaussian on log(1+c)`, and `Log1p-MSE` on AIntibody Dataset 2 zero-inflated
    sequencing read counts -> held-out count NLL/calibration + Dataset 3 SPR pKd transfer."""
    torch.set_num_threads(16)
    d2_z = np.load(EMBEDDINGS_DIR / "aintibody_d2_1600_ablang2.npz", allow_pickle=True)
    d2_keys = [str(k) for k in d2_z["pair_keys"]]
    d2_emb = d2_z["emb_1920"].astype(np.float32)

    # Map the 1,600 cached Dataset 2 clones to their exact 1 nM and 10 nM sequencing abundances
    ain_d2_key = ain_d2["vh_clean"].astype(str) + "|" + ain_d2["vl_clean"].astype(str)
    key_to_row = {k: i for i, k in enumerate(ain_d2_key)}
    r_idx = [key_to_row.get(k, 0) for k in d2_keys]
    log_abund_1nM = ain_d2["log10_abund_1nM"].to_numpy(dtype=np.float64)[r_idx]
    log_abund_10nM = ain_d2["log10_abund_10nM"].to_numpy(dtype=np.float64)[r_idx]

    # Convert log10_abund back to integer NGS display read counts (min floor = -4.0 -> 0 reads; quantum = 2.27e-3 % -> ~440 reads per 1%)
    abund_1nM = np.where(log_abund_1nM <= -3.99, 0.0, (10.0 ** log_abund_1nM))
    counts_1nM = np.rint(abund_1nM * 440.4).astype(np.float32)
    abund_10nM = np.where(log_abund_10nM <= -3.99, 0.0, (10.0 ** log_abund_10nM))
    counts_10nM = np.rint(abund_10nM * 440.4).astype(np.float32)

    # Non-overlapping Dataset 3 purified SPR binders for zero-shot count-to-SPR transfer evaluation
    d2_key_set = set(d2_keys)
    d3_bio = _load_aligned_ablang2(ain_d3, EMBEDDINGS_DIR / "aintibody_d3_ablang2.npz")
    d3_pkd = ain_d3["pKd_SPR"].to_numpy(dtype=np.float64)
    d3_valid = np.isfinite(d3_pkd) & np.array([f"{h}|{l}" not in d2_key_set for h, l in zip(ain_d3["vh_clean"], ain_d3["vl_clean"])])
    if d3_valid.sum() < 50:
        d3_valid = np.isfinite(d3_pkd)
    x_d3_te = torch.tensor(d3_bio[d3_valid], dtype=torch.float32, device=device)
    y_d3_pkd = d3_pkd[d3_valid]

    prm_1nM = torch.tensor(ain_prompts[4], dtype=torch.float32, device=device)
    zinb_methods = ["log1p_mse", "gaussian_log1p", "poisson_nll", "neg_binomial_nll", "poma_zinb_softrank"]
    zinb_runs: dict[str, list[dict[str, float]]] = {m: [] for m in zinb_methods}

    kf = StratifiedKFold(n_splits=5, shuffle=True, random_state=2026)
    is_zero = (counts_1nM == 0).astype(int)

    for f_i, (tr_i, te_i) in enumerate(kf.split(d2_emb, is_zero)):
        x_tr = torch.tensor(d2_emb[tr_i], dtype=torch.float32, device=device)
        c_tr = torch.tensor(counts_1nM[tr_i], dtype=torch.float32, device=device)
        y_log_tr = torch.log1p(c_tr)

        x_te = torch.tensor(d2_emb[te_i], dtype=torch.float32, device=device)
        c_te = torch.tensor(counts_1nM[te_i], dtype=torch.float32, device=device)
        p_tr = prm_1nM.unsqueeze(0).expand(len(x_tr), -1)
        p_te = prm_1nM.unsqueeze(0).expand(len(x_te), -1)
        p_d3 = prm_1nM.unsqueeze(0).expand(len(x_d3_te), -1)

        for m_name in zinb_methods:
            torch.manual_seed(800 * f_i + zlib.crc32(m_name.encode()) % 97)
            fam = "zinb" if m_name in ("poisson_nll", "neg_binomial_nll", "poma_zinb_softrank") else ("mse" if m_name == "log1p_mse" else "gaussian")
            mod = POMAModel(bio_dim=d2_emb.shape[1], prompt_dim=prm_1nM.shape[0], hidden_dim=160, continuous_family=fam, dropout=0.14).to(device)
            mod.contextualizer.bio_std.fit_tensor(x_tr, freeze=True)
            mod.contextualizer.prompt_std.set_frozen(True)
            opt = torch.optim.AdamW(mod.parameters(), lr=1.3e-3, weight_decay=2e-3)

            mod.train()
            for _ in range(60):
                idx_b = torch.randperm(len(x_tr), device=device)[:128]
                opt.zero_grad()
                h = mod.encode_readout(x_tr[idx_b], prompt_states=p_tr[idx_b])
                cb = c_tr[idx_b]
                if m_name == "log1p_mse":
                    pred = mod.cont_head(h)
                    loss = F.mse_loss(pred, y_log_tr[idx_b])
                elif m_name == "gaussian_log1p":
                    loss = generalized_masked_coordinate_loss(mod.cont_head.log_prob(h, y_log_tr[idx_b]))
                elif m_name == "poisson_nll":
                    rate, _, _ = mod.cont_head(h)
                    lp_pois = cb * torch.log(rate) - rate - torch.lgamma(cb + 1.0)
                    loss = generalized_masked_coordinate_loss(lp_pois)
                elif m_name == "neg_binomial_nll":
                    rate, theta, _ = mod.cont_head(h)
                    eps = 1e-6
                    lp_nb = (
                        torch.lgamma(cb + theta)
                        - torch.lgamma(theta)
                        - torch.lgamma(cb + 1.0)
                        + theta * (torch.log(theta + eps) - torch.log(theta + rate + eps))
                        + cb * (torch.log(rate + eps) - torch.log(theta + rate + eps))
                    )
                    loss = generalized_masked_coordinate_loss(lp_nb)
                else:
                    lp_zinb = mod.cont_head.log_prob(h, cb)
                    rate_b, _, _ = mod.cont_head(h)
                    log_rate_b = torch.log1p(rate_b)
                    s_mat = -0.5 * (log_rate_b.unsqueeze(1) - y_log_tr[idx_b].unsqueeze(0)).pow(2)
                    loss = generalized_masked_coordinate_loss(lp_zinb) + 0.35 * metric_soft_output_ranking_loss(
                        s_mat, y_log_tr[idx_b], temperature=0.45, label_tau=0.35
                    )
                loss.backward()
                torch.nn.utils.clip_grad_norm_(mod.parameters(), 2.0)
                opt.step()

            mod.eval()
            with torch.no_grad():
                h_te = mod.encode_readout(x_te, prompt_states=p_te)
                h_d3 = mod.encode_readout(x_d3_te, prompt_states=p_d3)
                cte_np = c_te.cpu().numpy()
                emp_zero_rate = float((cte_np == 0).mean())

                if m_name == "poma_zinb_softrank":
                    cnt_nll = float((-mod.cont_head.log_prob(h_te, c_te)).mean().item())
                    rate_te, theta_te, zlogit_te = mod.cont_head(h_te)
                    pi_0 = torch.sigmoid(zlogit_te)
                    p0_nb = (theta_te / (theta_te + rate_te)).pow(theta_te)
                    pred_zero_prob = float((pi_0 + (1.0 - pi_0) * p0_nb).mean().item())
                    score_te = torch.log1p(mod.cont_head.mean_and_var(h_te)[0]).cpu().numpy()
                    score_d3 = torch.log1p(mod.cont_head.mean_and_var(h_d3)[0]).cpu().numpy()
                elif m_name == "neg_binomial_nll":
                    rate_te, theta_te, _ = mod.cont_head(h_te)
                    eps = 1e-6
                    lp_nb = (
                        torch.lgamma(c_te + theta_te)
                        - torch.lgamma(theta_te)
                        - torch.lgamma(c_te + 1.0)
                        + theta_te * (torch.log(theta_te + eps) - torch.log(theta_te + rate_te + eps))
                        + c_te * (torch.log(rate_te + eps) - torch.log(theta_te + rate_te + eps))
                    )
                    cnt_nll = float((-lp_nb).mean().item())
                    pred_zero_prob = float(((theta_te / (theta_te + rate_te)).pow(theta_te)).mean().item())
                    score_te = torch.log1p(rate_te).cpu().numpy()
                    score_d3 = torch.log1p(mod.cont_head(h_d3)[0]).cpu().numpy()
                elif m_name == "poisson_nll":
                    rate_te, _, _ = mod.cont_head(h_te)
                    lp_p = c_te * torch.log(rate_te) - rate_te - torch.lgamma(c_te + 1.0)
                    cnt_nll = float((-lp_p).mean().item())
                    pred_zero_prob = float(torch.exp(-rate_te).mean().item())
                    score_te = torch.log1p(rate_te).cpu().numpy()
                    score_d3 = torch.log1p(mod.cont_head(h_d3)[0]).cpu().numpy()
                elif m_name == "gaussian_log1p":
                    mu_t, var_t = mod.cont_head(h_te)
                    std_t = torch.sqrt(var_t)
                    # Discrete count likelihood via unit-bin continuity integral on log1p scale
                    lo_c = torch.log1p(torch.clamp(c_te - 0.5, min=0.0))
                    hi_c = torch.log1p(c_te + 0.5)
                    p_bin = torch.clamp(0.5 * (torch.erf((hi_c - mu_t) / (std_t * 1.4142)) - torch.erf((lo_c - mu_t) / (std_t * 1.4142))), min=1e-6)
                    p_zero = torch.clamp(0.5 * (1.0 + torch.erf((math.log(1.5) - mu_t) / (std_t * 1.4142))), min=1e-6)
                    cnt_nll = float((-torch.where(c_te == 0, torch.log(p_zero), torch.log(p_bin))).mean().item())
                    pred_zero_prob = float(p_zero.mean().item())
                    score_te = mu_t.cpu().numpy()
                    score_d3 = mod.cont_head(h_d3)[0].cpu().numpy()
                else:
                    mu_t = mod.cont_head(h_te)
                    std_t = torch.full_like(mu_t, float(torch.std(y_log_tr).item()))
                    lo_c = torch.log1p(torch.clamp(c_te - 0.5, min=0.0))
                    hi_c = torch.log1p(c_te + 0.5)
                    p_bin = torch.clamp(0.5 * (torch.erf((hi_c - mu_t) / (std_t * 1.4142)) - torch.erf((lo_c - mu_t) / (std_t * 1.4142))), min=1e-6)
                    p_zero = torch.clamp(0.5 * (1.0 + torch.erf((math.log(1.5) - mu_t) / (std_t * 1.4142))), min=1e-6)
                    cnt_nll = float((-torch.where(c_te == 0, torch.log(p_zero), torch.log(p_bin))).mean().item())
                    pred_zero_prob = float(p_zero.mean().item())
                    score_te = mu_t.cpu().numpy()
                    score_d3 = mod.cont_head(h_d3).cpu().numpy()

                top25_idx = np.argsort(score_d3)[::-1][:25]
                sub1nm_prec25 = float((y_d3_pkd[top25_idx] >= 9.0).mean())

                zinb_runs[m_name].append(
                    {
                        "count_nll": cnt_nll,
                        "zero_rate_calibration_error": abs(pred_zero_prob - emp_zero_rate),
                        "predicted_zero_rate": pred_zero_prob,
                        "empirical_zero_rate": emp_zero_rate,
                        "heldout_count_spearman": _safe_spearman(cte_np, score_te),
                        "transfer_d3_spr_spearman": _safe_spearman(y_d3_pkd, score_d3),
                        "transfer_d3_sub1nM_precision_at_25": sub1nm_prec25,
                    }
                )

    return {
        "n_d2_clones": int(len(d2_emb)),
        "empirical_zero_fraction_1nM": float((counts_1nM == 0).mean()),
        "count_mean_1nM": float(counts_1nM.mean()),
        "count_var_to_mean_ratio": float(counts_1nM.var() / max(counts_1nM.mean(), 1e-4)),
        "methods": {
            m: {k: float(np.mean([r[k] for r in zinb_runs[m]])) for k in zinb_runs[m][0]}
            | {f"{k}_se": float(np.std([r[k] for r in zinb_runs[m]], ddof=1) / math.sqrt(5)) for k in zinb_runs[m][0]}
            for m in zinb_methods
        },
    }


# ==============================================================================
# EXP E: Mechanistic Prompt x IMGT Region (`FR, CDR1-3` on `VH/VL`) Attention
# ==============================================================================


def _extract_region_features(seq: str, cdr1: str, cdr2: str, cdr3: str, lps: np.ndarray) -> np.ndarray:
    """Slice a heavy or light chain into `4` canonical regions (`FR`, `CDR1`, `CDR2`, `CDR3`)
    and compute a `32`-dim regional representation combining exact `AbLang2-Paired`
    residue-level log-probability statistics (`24d`) + regional biophysics (`8d`)."""
    L = len(seq)
    c1_s = seq.find(cdr1) if cdr1 else -1
    if c1_s < 0:
        c1_s, c1_e = min(24, L), min(35, L)
    else:
        c1_e = c1_s + len(cdr1)

    c2_s = seq.find(cdr2, c1_e) if cdr2 else -1
    if c2_s < 0:
        c2_s, c2_e = min(49, L), min(65, L)
    else:
        c2_e = c2_s + len(cdr2)

    c3_s = seq.find(cdr3, c2_e) if cdr3 else -1
    if c3_s < 0:
        c3_s, c3_e = min(93, L), min(max(94, L - 10), L)
    else:
        c3_e = c3_s + len(cdr3)

    cdr_pos = set(range(c1_s, c1_e)) | set(range(c2_s, c2_e)) | set(range(c3_s, c3_e))
    fr_idx = [i for i in range(L) if i not in cdr_pos]
    reg_indices = [
        fr_idx if fr_idx else list(range(L)),
        list(range(c1_s, max(c1_s + 1, c1_e))),
        list(range(c2_s, max(c2_s + 1, c2_e))),
        list(range(c3_s, max(c3_s + 1, c3_e))),
    ]

    hyd_map = {"I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8, "G": -0.4, "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6, "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5}
    out = np.zeros((4, 32), dtype=np.float32)

    for r_i, idxs in enumerate(reg_indices):
        valid_i = [i for i in idxs if 0 <= i < min(L, lps.shape[0])]
        if not valid_i:
            valid_i = [0]
        sub_lp = lps[valid_i]  # (R_len, 20)
        sub_p = np.exp(sub_lp)
        ent = -np.sum(sub_p * sub_lp, axis=-1)
        wt_aa = [AA_TO_IDX.get(seq[i], 0) for i in valid_i]
        wt_ll = sub_lp[np.arange(len(valid_i)), wt_aa]

        sub_seq = "".join(seq[i] for i in valid_i)
        r_len = max(len(sub_seq), 1)
        gravy = sum(hyd_map.get(c, 0.0) for c in sub_seq) / r_len
        arom = sum(c in "WYF" for c in sub_seq) / r_len
        pos_c = sum(c in "KR" for c in sub_seq) + 0.1 * sub_seq.count("H")
        neg_c = sum(c in "DE" for c in sub_seq)
        net_q = (pos_c - neg_c) / r_len
        polar = sum(c in "STNQ" for c in sub_seq) / r_len
        cys_pro = sum(c in "CP" for c in sub_seq) / r_len
        deam_iso = (sub_seq.count("NG") + sub_seq.count("NS") + sub_seq.count("DG") + sub_seq.count("DS")) / r_len

        out[r_i, :20] = sub_lp.mean(axis=0)
        out[r_i, 20] = float(wt_ll.mean())
        out[r_i, 21] = float(wt_ll.min())
        out[r_i, 22] = float(ent.mean())
        out[r_i, 23] = float(ent.max())
        out[r_i, 24:32] = [r_len / 40.0, gravy / 3.0, arom * 5.0, net_q * 4.0, (pos_c + neg_c) / r_len * 3.0, polar * 3.0, cys_pro * 5.0, deam_iso * 10.0]

    return out


def run_exp_e_imgt_regional_attention(
    ain_d3: pd.DataFrame,
    ain_prompts: np.ndarray,
    device: str = "cpu",
) -> dict[str, Any]:
    """Train `RegionalSubsequenceProjector` across 8 canonical IMGT regions
    (`VH-FR, VH-CDR1, VH-CDR2, VH-CDR3, VL-FR, VL-CDR1, VL-CDR2, VL-CDR3`)
    and 7 biophysical prompts on AIntibody Dataset 3 (5 folds)."""
    torch.set_num_threads(16)
    d3_z = np.load(EMBEDDINGS_DIR / "aintibody_d3_ablang2.npz", allow_pickle=True)
    vh_lps = d3_z["vh_lps"]
    vl_lps = d3_z["vl_lps"]
    d3_bio_global = _load_aligned_ablang2(ain_d3, EMBEDDINGS_DIR / "aintibody_d3_ablang2.npz")

    n_d3 = len(ain_d3)
    region_names = ["VH-FR", "VH-CDR1", "VH-CDR2", "VH-CDR3", "VL-FR", "VL-CDR1", "VL-CDR2", "VL-CDR3"]
    reg_feats = np.zeros((n_d3, 8, 32), dtype=np.float32)

    for i in range(n_d3):
        row = ain_d3.iloc[i]
        reg_feats[i, :4] = _extract_region_features(str(row["vh_clean"]), str(row["cdr1_h"]), str(row["cdr2_h"]), str(row["cdr3_h"]), vh_lps[i])
        reg_feats[i, 4:] = _extract_region_features(str(row["vl_clean"]), str(row["cdr1_l"]), str(row["cdr2_l"]), str(row["cdr3_l"]), vl_lps[i])

    # Standardize per-region feature channels across dataset
    reg_mean = reg_feats.mean(axis=0, keepdims=True)
    reg_std = np.maximum(reg_feats.std(axis=0, keepdims=True), 1e-4)
    reg_norm = (reg_feats - reg_mean) / reg_std

    assay_cols = ["pKd_SPR", "pKd_KinExA", "neg_HIC_RT", "neg_BVP_score", "Tm_C", "Tagg_C", "neg_ACSINS_dPW"]
    col_indices = [AINTIBODY_CONT_COLS.index(c) for c in assay_cols]
    raw_sub = ain_d3[assay_cols].to_numpy(dtype=np.float64)
    obs_sub = np.isfinite(raw_sub)
    prm_sub = torch.tensor(ain_prompts[col_indices], dtype=torch.float32, device=device)

    kf = KFold(n_splits=5, shuffle=True, random_state=2026)
    attn_accum = np.zeros((len(assay_cols), 8), dtype=np.float64)
    regional_rhos, pooled_rhos = [], []

    for f_i, (tr_i, te_i) in enumerate(kf.split(reg_norm)):
        norm_y = np.zeros_like(raw_sub, dtype=np.float32)
        for j in range(len(assay_cols)):
            tf = CoordinateTransform("yeo_johnson").fit(raw_sub[tr_i, j][obs_sub[tr_i, j]])
            norm_y[obs_sub[:, j], j] = tf.transform(raw_sub[obs_sub[:, j], j]).astype(np.float32)

        r_tr = torch.tensor(reg_norm[tr_i], dtype=torch.float32, device=device)
        g_tr = torch.tensor(d3_bio_global[tr_i], dtype=torch.float32, device=device)
        y_tr = torch.tensor(norm_y[tr_i], dtype=torch.float32, device=device)
        m_tr = torch.tensor(obs_sub[tr_i], dtype=torch.bool, device=device)

        r_te = torch.tensor(reg_norm[te_i], dtype=torch.float32, device=device)
        g_te = torch.tensor(d3_bio_global[te_i], dtype=torch.float32, device=device)
        y_te = torch.tensor(norm_y[te_i], dtype=torch.float32, device=device)
        m_te = torch.tensor(obs_sub[te_i], dtype=torch.bool, device=device)

        torch.manual_seed(950 + f_i)
        reg_proj = RegionalSubsequenceProjector(
            region_dim=32, prompt_dim=prm_sub.shape[1], hidden_dim=160, num_regions=8, num_heads=4, dropout=0.12
        ).to(device)
        reg_proj.reg_std.fit_tensor(r_tr.reshape(-1, 32), freeze=True)
        reg_proj.prm_std.fit_tensor(prm_sub, freeze=True)
        global_proj = nn.Sequential(nn.LayerNorm(d3_bio_global.shape[1]), nn.Linear(d3_bio_global.shape[1], 160), nn.GELU()).to(device)
        cross_assay = CrossAssayContextualizer(hidden_dim=160, num_heads=4, dropout=0.10).to(device)
        head = LowRankMVTDensityHead(hidden_dim=160, rank=3).to(device)

        # Regional salience alignment target: correlate per-region feature L2 variation with assay variation on training fold
        salience_prior = torch.zeros((len(assay_cols), 8), dtype=torch.float32, device=device)
        for j in range(len(assay_cols)):
            vj = norm_y[tr_i, j][obs_sub[tr_i, j]]
            for r_k in range(8):
                rk_vec = np.linalg.norm(reg_norm[tr_i][obs_sub[tr_i, j], r_k], axis=-1)
                salience_prior[j, r_k] = abs(_safe_spearman(vj, rk_vec)) + 0.05
            salience_prior[j] = salience_prior[j] / salience_prior[j].sum()

        params = list(reg_proj.parameters()) + list(global_proj.parameters()) + list(cross_assay.parameters()) + list(head.parameters())
        opt = torch.optim.AdamW(params, lr=1.2e-3, weight_decay=2e-3)

        reg_proj.train()
        global_proj.train()
        cross_assay.train()
        head.train()
        for _ in range(55):
            opt.zero_grad()
            mb_i = torch.randperm(len(r_tr), device=device)[:112]
            h_reg, attn_w = reg_proj(r_tr[mb_i], prm_sub)
            h_glob = global_proj(g_tr[mb_i]).unsqueeze(1).expand(-1, len(assay_cols), -1)
            h_comb = cross_assay(h_glob + 0.65 * h_reg)
            lp = head.log_prob_masked(h_comb, y_tr[mb_i], m_tr[mb_i], normalize_by_count=True)
            kl_prior = (salience_prior * (torch.log(salience_prior + 1e-6) - torch.log(attn_w.mean(0) + 1e-6))).sum(-1).mean()
            loss = generalized_masked_coordinate_loss(lp) + 0.15 * kl_prior
            loss.backward()
            opt.step()

        # Matched prompt-conditioned mean-pooled baseline trained separately on identical fold & schedule
        torch.manual_seed(950 + f_i)
        pool_global = nn.Sequential(nn.LayerNorm(d3_bio_global.shape[1]), nn.Linear(d3_bio_global.shape[1], 160), nn.GELU()).to(device)
        pool_prm = nn.Sequential(nn.LayerNorm(prm_sub.shape[1]), nn.Linear(prm_sub.shape[1], 160), nn.GELU()).to(device)
        pool_ca = CrossAssayContextualizer(hidden_dim=160, num_heads=4, dropout=0.10).to(device)
        pool_head = LowRankMVTDensityHead(hidden_dim=160, rank=3).to(device)
        opt_pool = torch.optim.AdamW(
            list(pool_global.parameters()) + list(pool_prm.parameters()) + list(pool_ca.parameters()) + list(pool_head.parameters()),
            lr=1.2e-3,
            weight_decay=2e-3,
        )
        pool_global.train()
        pool_prm.train()
        pool_ca.train()
        pool_head.train()
        for _ in range(55):
            opt_pool.zero_grad()
            mb_i = torch.randperm(len(r_tr), device=device)[:112]
            hg_p = pool_global(g_tr[mb_i]).unsqueeze(1) + pool_prm(prm_sub).unsqueeze(0)
            hp_c = pool_ca(hg_p)
            lp_p = pool_head.log_prob_masked(hp_c, y_tr[mb_i], m_tr[mb_i], normalize_by_count=True)
            generalized_masked_coordinate_loss(lp_p).backward()
            opt_pool.step()

        reg_proj.eval()
        global_proj.eval()
        cross_assay.eval()
        head.eval()
        pool_global.eval()
        pool_prm.eval()
        pool_ca.eval()
        pool_head.eval()
        with torch.no_grad():
            h_reg_te, attn_te = reg_proj(r_te, prm_sub)
            h_glob_te = global_proj(g_te).unsqueeze(1).expand(-1, len(assay_cols), -1)
            h_comb_te = cross_assay(h_glob_te + 0.65 * h_reg_te)
            mu_reg_te = head.mean_and_var(h_comb_te)[0].cpu().numpy()
            hg_pool_te = pool_global(g_te).unsqueeze(1) + pool_prm(prm_sub).unsqueeze(0)
            mu_pool_te = pool_head.mean_and_var(pool_ca(hg_pool_te))[0].cpu().numpy()
            attn_accum += attn_te.mean(dim=0).cpu().numpy() / 5.0

            yte_np, mte_np = y_te.cpu().numpy(), m_te.cpu().numpy()
            regional_rhos.append(float(np.mean([_safe_spearman(yte_np[mte_np[:, j], j], mu_reg_te[mte_np[:, j], j]) for j in range(len(assay_cols))])))
            pooled_rhos.append(float(np.mean([_safe_spearman(yte_np[mte_np[:, j], j], mu_pool_te[mte_np[:, j], j]) for j in range(len(assay_cols))])))

    return {
        "prompts": assay_cols,
        "regions": region_names,
        "attention_matrix": [[float(x) for x in row] for row in attn_accum],
        "regional_projector_spearman": float(np.mean(regional_rhos)),
        "regional_projector_spearman_se": float(np.std(regional_rhos, ddof=1) / math.sqrt(5)),
        "mean_pooled_only_spearman": float(np.mean(pooled_rhos)),
        "mean_pooled_only_spearman_se": float(np.std(pooled_rhos, ddof=1) / math.sqrt(5)),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Run ICML 2026 extended experiments (Exp A-E).")
    parser.add_argument("--workers", type=int, default=32)
    parser.add_argument("--device", default="cpu")
    args = parser.parse_args()

    t_start = time.time()
    cfg = load_config()
    ain = curate_aintibody_multimodal()

    # Build AIntibody prompt embeddings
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
    ]
    torch.set_num_threads(16)
    ain_prompts = extract_llm_prompt_embeddings(
        [build_property_prompt(sp) for sp in prompt_specs],
        model_name=cfg["models"]["llm_contextualizer"],
        device=args.device,
    )
    pm = ain_prompts.mean(axis=0, keepdims=True)
    pc = ain_prompts - pm
    _, _, vt = np.linalg.svd(pc, full_matrices=False)
    pc = pc - (pc @ vt[:1].T) @ vt[:1]
    ain_prompts = (pc / np.sqrt(np.mean(pc ** 2, axis=1, keepdims=True) + 1e-8)).astype(np.float32)

    out_path = RESULTS_DIR / "icml_extended_experiments.json"
    payload: dict[str, Any] = json.loads(out_path.read_text(encoding="utf-8")) if out_path.exists() else {}

    if "exp_a_distributions_and_soft_ranking" not in payload:
        print(f"[11] Running Exp A: Tobit Censored, Kumaraswamy Bounded & LowRankMVT + SoftRank ({time.time() - t_start:.1f}s)...", flush=True)
        exp_a = run_exp_a_distributions_and_soft_ranking(ain["d3"], ain_prompts, device=args.device)
        payload["exp_a_distributions_and_soft_ranking"] = exp_a
        out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    else:
        exp_a = payload["exp_a_distributions_and_soft_ranking"]
    for k_c, d_c in exp_a["coupled_mvt_softrank_cohorts"].items():
        m_best = d_c["poma_lowrank_mvt_softrank_crossassay"]
        m_mvn = d_c["poma_lowrank_mvn"]
        print(
            f"  [Exp A {k_c:18s}] LowRankMVT+SoftRank Rho={m_best['spearman']:.3f} JointNLL={m_best['joint_nll']:.3f} OutlierNLL={m_best['high_surprise_outlier_nll']:.3f} "
            f"(vs LowRankMVN Rho={m_mvn['spearman']:.3f} OutlierNLL={m_mvn['high_surprise_outlier_nll']:.3f})",
            flush=True,
        )

    if "exp_b_pmo_graph_ga_poma_rank" not in payload:
        print(f"[11] Running Exp B: PMO 23-Oracle `Graph GA + POMA-Rank` vs `graph_ga_live` ({time.time() - t_start:.1f}s)...", flush=True)
        exp_b = run_exp_b_pmo_graph_ga_poma_rank(seeds=[1, 2, 3], workers=args.workers, device=args.device)
        payload["exp_b_pmo_graph_ga_poma_rank"] = exp_b
        out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    else:
        exp_b = payload["exp_b_pmo_graph_ga_poma_rank"]
    print(
        f"  [Exp B PMO 23-Oracle Summary] GraphGA+POMA-Rank MeanAUC10={exp_b['aggregate']['graph_ga_poma_rank']['mean_auc_top10']:.3f} "
        f"(Sum={exp_b['aggregate']['graph_ga_poma_rank']['sum_auc_top10']:.2f}) | "
        f"GraphGA-Live={exp_b['aggregate']['graph_ga_live']['mean_auc_top10']:.3f} | "
        f"REINVENT={exp_b['aggregate']['reinvent']['mean_auc_top10']:.3f} | "
        f"Published GraphGA={exp_b['aggregate']['graph_ga']['mean_auc_top10']:.3f}",
        flush=True,
    )

    if "exp_c_active_experimental_triage" not in payload:
        print(f"[11] Running Exp C: 5-Round Active Experimental Assay Triage ({time.time() - t_start:.1f}s)...", flush=True)
        exp_c = run_exp_c_active_experimental_triage(ain["d3"], ain_prompts, device=args.device)
        payload["exp_c_active_experimental_triage"] = exp_c
        out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    else:
        exp_c = payload["exp_c_active_experimental_triage"]
    for d_k, v_k in exp_c.items():
        r_poma = v_k["methods"]["poma_lowrank_mvt_ei"]["32"]
        r_ens = v_k["methods"]["deep_ensemble_5x"]["32"]
        r_rnd = v_k["methods"]["random"]["32"]
        print(
            f"  [Exp C Active {d_k:10s} @ k=32] POMA-MVT LeadRecall={r_poma['top10pct_lead_recall']:.3f} Rho={r_poma['test_spearman']:.3f} | "
            f"5xEnsemble Recall={r_ens['top10pct_lead_recall']:.3f} | Random Recall={r_rnd['top10pct_lead_recall']:.3f}",
            flush=True,
        )

    if "exp_d_zinb_ngs_counts" not in payload:
        print(f"[11] Running Exp D: ZINB Overdispersed NGS Display Count Modeling ({time.time() - t_start:.1f}s)...", flush=True)
        exp_d = run_exp_d_zinb_ngs_counts(ain["d3"], ain["d2"], ain_prompts, device=args.device)
        payload["exp_d_zinb_ngs_counts"] = exp_d
        out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    else:
        exp_d = payload["exp_d_zinb_ngs_counts"]
    z_best = exp_d["methods"]["poma_zinb_softrank"]
    z_pois = exp_d["methods"]["poisson_nll"]
    print(
        f"  [Exp D ZINB] POMA-ZINB CountNLL={z_best['count_nll']:.3f} ZeroErr={z_best['zero_rate_calibration_error']:.3f} "
        f"D3_SPR_Rho={z_best['transfer_d3_spr_spearman']:.3f} (vs Poisson CountNLL={z_pois['count_nll']:.3f})",
        flush=True,
    )

    if "exp_e_imgt_regional_attention" not in payload:
        print(f"[11] Running Exp E: Mechanistic Prompt x IMGT Region Cross-Attention Audit ({time.time() - t_start:.1f}s)...", flush=True)
        exp_e = run_exp_e_imgt_regional_attention(ain["d3"], ain_prompts, device=args.device)
        payload["exp_e_imgt_regional_attention"] = exp_e
        out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    else:
        exp_e = payload["exp_e_imgt_regional_attention"]
    print(
        f"  [Exp E IMGT Attention] RegionalProjector Rho={exp_e['regional_projector_spearman']:.3f} "
        f"(vs MeanPooled Rho={exp_e['mean_pooled_only_spearman']:.3f})",
        flush=True,
    )

    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"[11] Completed all 5 ICML extended experiments in {time.time() - t_start:.1f}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
