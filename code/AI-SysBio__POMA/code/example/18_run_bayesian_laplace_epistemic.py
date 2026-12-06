#!/usr/bin/env python3
"""Step 18: Pretrain-Anchored Last-Layer Laplace (`POMA-Laplace`) — Epistemic Woodbury Closure,
Differential Pairwise Cancellation, Closed-Form Few-Shot Panel Adaptation, and Epistemic Thompson Sampling.

Implements and evaluates three Bayesian extensions of `POMA` and `LogiCA-POMA` using
`PretrainAnchoredLaplaceHead` (`src/poma/models/heads.py`):

1. Experiment A (`exp_a_ood_and_abrank_differential_laplace`):
   - **A1. Out-of-Scaffold Small-Molecule OOD Detection & Calibration (`TDC ADMET` Coupled 5-Property)**:
     Evaluates whether `tr(Sigma_epi(X))` separates far-out-of-scaffold test molecules
     (`ECFP4 Tanimoto < 0.30` to nearest training scaffold) from in-distribution molecules,
     and compares held-out Joint NLL, Schur Conditional NLL, CRPS, 95% Coverage, and forward-pass
     latency against pure aleatoric `POMA-LowRankMVN` and a `5x Deep Ensemble`.
   - **A2. Unseen-Antigen (`<50%` Ag, `<80%` Lineage) OOD Detection & Differential Cancellation (`AbRank`, 3 Seeds)**:
     Compares (i) Aleatoric-only `LogiCA-POMA`, (ii) Naive independent epistemic addition
     (`sigma_epi,1^2 + sigma_epi,2^2`), (iii) Exact shared-weight `LogiCA-POMA + Laplace`
     differential variance (`||(phi(X_1) - phi(X_2))^T L_W||_2^2`), and (iv) `5x Deep Ensemble`
     on unseen-antigen OOD detection AUROC, 3-state NLL, Brier score, 3-class Ordinal AUC, and
     cross-clone Candidate AUC.

2. Experiment B (`exp_b_pretrain_anchored_fewshot_adaptation`):
   - Evaluates clinical antibody few-shot adaptation across `k in {0, 4, 8, 16, 32, 64}` labeled mAbs
     (`5` seeds each on `GDPa1` 13 assays and `Jain 2017` 12 assays) starting from the
     `141,916`-chain repertoire-pretrained `POMAModel` checkpoint (`ab_scaled_pretrained_poma_lowrank_mvn_v2.pt`).
   - Compares unregularized MLE head fine-tuning, standard L2 MAP fine-tuning, `5x Deep Ensemble`
     fine-tuning, and closed-form `POMA-Laplace` pretrain-anchored Woodbury posterior inference.

3. Experiment C (`exp_c_epistemic_thompson_active_triage_and_pmo`):
   - **C1. Multi-Round Active Antibody Triage (`GDPa1` & `AIntibody`, 5 Rounds `k = 8 -> 64`, 5 Seeds)**:
     Tests separating reducible epistemic exploration (`w^{(s)} ~ N(w_post, Sigma_W)`) from
     irreducible aleatoric assay risk (`D_theta + U_theta U_theta^T`) against Random, Greedy Mean,
     Aleatoric-Conflated UCB/Plug-In, and `5x Deep Ensemble` Expected Improvement.
   - **C2. Multi-Round `PMO` Molecular Optimization (`8` Diverse Oracles x `3` Seeds)**:
     Compares Greedy Mean, Aleatoric-Conflated UCB, `5x Deep Ensemble` UCB, and `POMA-Laplace`
     Epistemic Thompson Sampling on candidate pre-screening sample efficiency (`AUC Top-10`,
     `Top-10`, and novel Murcko scaffolds discovered).
"""

from __future__ import annotations

import gc
import importlib.util
import json
import math
import os
import random
import sys
import time
from pathlib import Path
from typing import Any

os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem
from rdkit.Chem.Scaffolds import MurckoScaffold
from scipy.stats import spearmanr
from sklearn.linear_model import RidgeCV
from sklearn.metrics import roc_auc_score
import torch
import torch.nn as nn
import torch.nn.functional as F

torch.set_num_threads(2)
RDLogger.DisableLog("rdApp.*")


def _rss_mb() -> float:
    try:
        for line in Path("/proc/self/status").read_text(encoding="utf-8").splitlines():
            if line.startswith("VmRSS:"):
                return float(line.split()[1]) / 1024.0
    except Exception:
        pass
    return 0.0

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
from poma.data.transforms import CoordinateTransform
from poma.metrics.evaluation import gaussian_crps
from poma.models.architecture import POMAModel
from poma.models.heads import PretrainAnchoredLaplaceHead
from poma.models.logica_poma import LogiCAPOMAModel, abrank_3state_from_gaussian
from poma.models.losses import anchored_output_ranking_loss, generalized_masked_coordinate_loss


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
# 1. EXP A: Out-of-Scaffold ADMET & Unseen-Antigen AbRank Differential Laplace
# ==============================================================================


def run_exp_a1_admet_ood_scaffold_laplace(seeds: list[int] = [1, 2, 3]) -> dict[str, Any]:
    """Evaluate OOD scaffold detection (`ECFP4 Tanimoto < 0.30`) and coupled 5-property calibration on TDC ADMET."""
    t0 = time.time()
    print("[Exp A1] Loading ADMET embeddings and computing scaffold Tanimoto distances...", flush=True)
    sel_npz = np.load(EMBEDDINGS_DIR / "admet_selformer_embeddings.npz", allow_pickle=True)
    cb_npz = np.load(EMBEDDINGS_DIR / "admet_chemberta_embeddings.npz", allow_pickle=True)
    smi_to_idx = {str(s): i for i, s in enumerate(sel_npz["canonical_smiles"])}

    prm_npz = np.load(EMBEDDINGS_DIR / "admet_prompt_embeddings_full.npz", allow_pickle=True)
    p_names = [str(x) for x in prm_npz["endpoint_ids"]]
    prm_all = prm_npz["standard"].astype(np.float32)
    # Build 5-property prompt tensor (`AqSolDB`, `cLogP`, `TPSA`, `QED`, `MW`)
    target_ep = ["solubility_aqsoldb", "lipophilicity_astrazeneca", "caco2_wang", " bioavailability_ma", "ppbr_az"]
    p5_list = []
    for k_i, t_ep in enumerate(target_ep):
        clean_ep = t_ep.strip()
        if clean_ep in p_names:
            p5_list.append(prm_all[p_names.index(clean_ep)])
        else:
            p5_list.append(prm_all[k_i])
    prm_5 = torch.tensor(np.stack(p5_list, axis=0), dtype=torch.float32)

    df = pd.read_csv(PROCESSED_DATA_DIR / "tdc_admet" / "admet_multiproperty_matrix.csv")
    cols = ["solubility_aqsoldb", "physchem_clogp", "physchem_tpsa", "physchem_qed", "physchem_mw"]
    aq_split = (
        pd.read_csv(PROCESSED_DATA_DIR / "tdc_admet" / "solubility_aqsoldb.csv")[["canonical_smiles", "official_split"]]
        .drop_duplicates("canonical_smiles")
    )
    sub = (
        df[df["canonical_smiles"].isin(smi_to_idx) & df["solubility_aqsoldb"].notna()]
        .merge(aq_split, on="canonical_smiles", how="inner")
        .reset_index(drop=True)
    )

    # Bemis-Murcko scaffold-disjoint split within `train_val`: finite 600-compound scaffold cohort + scaffold-held-out val
    tv_indices = np.where((sub["official_split"] != "test").to_numpy())[0]
    scaf_groups: dict[str, list[int]] = {}
    for idx_g in tv_indices:
        m_s = Chem.MolFromSmiles(str(sub.loc[idx_g, "canonical_smiles"]))
        sc_str = MurckoScaffold.MurckoScaffoldSmiles(mol=m_s) if m_s is not None else f"mol_{idx_g}"
        scaf_groups.setdefault(sc_str, []).append(int(idx_g))
    rng_tv = np.random.default_rng(2026)
    scaf_keys = list(scaf_groups.keys())
    rng_tv.shuffle(scaf_keys)
    tr_list, va_list = [], []
    for sc_k in scaf_keys:
        if len(tr_list) < 600:
            tr_list.extend(scaf_groups[sc_k])
        elif len(va_list) < 400:
            va_list.extend(scaf_groups[sc_k])
    tr_mask = np.zeros(len(sub), dtype=bool)
    va_mask = np.zeros(len(sub), dtype=bool)
    tr_mask[tr_list[:600]] = True
    va_mask[va_list[:400]] = True
    te_mask = (sub["official_split"] == "test").to_numpy()

    # Compute exact ECFP4 nearest-neighbor Tanimoto similarity of `valid` and `test` molecules to `train`
    fps = []
    for smi in sub["canonical_smiles"]:
        m = Chem.MolFromSmiles(str(smi))
        fps.append(AllChem.GetMorganFingerprintAsBitVect(m, radius=2, nBits=1024) if m is not None else None)

    tr_fps = [fps[i] for i in np.where(tr_mask)[0] if fps[i] is not None]
    # Subsample 2,500 training fingerprints for fast exact Tanimoto profile
    rng_fp = np.random.default_rng(2026)
    if len(tr_fps) > 2500:
        tr_fps_ref = [tr_fps[i] for i in rng_fp.choice(len(tr_fps), size=2500, replace=False)]
    else:
        tr_fps_ref = tr_fps

    def _max_tanimoto(idx_arr: np.ndarray) -> np.ndarray:
        sims = np.zeros(len(idx_arr), dtype=np.float32)
        for loc_i, g_i in enumerate(idx_arr):
            fp = fps[g_i]
            if fp is not None and tr_fps_ref:
                sims[loc_i] = float(max(DataStructs.BulkTanimotoSimilarity(fp, tr_fps_ref)))
        return sims

    va_idx = np.where(va_mask)[0]
    te_idx = np.where(te_mask)[0]
    tr_idx = np.where(tr_mask)[0]
    va_max_sim = _max_tanimoto(va_idx)
    te_max_sim = _max_tanimoto(te_idx)

    # In-distribution reference (`tr_idx` + high-similarity `va_max_sim >= 0.45`) vs Far-OOD scaffolds (`te_max_sim < 0.25`)
    ood_te_local = te_max_sim < 0.25
    if ood_te_local.sum() < 60:
        ood_te_local = te_max_sim <= np.percentile(te_max_sim, 20.0)
    id_va_local = va_max_sim >= np.percentile(va_max_sim, 65.0)

    raw = sub[cols].to_numpy(dtype=np.float64)
    norm = np.zeros_like(raw, dtype=np.float32)
    for j in range(len(cols)):
        tf = CoordinateTransform("yeo_johnson").fit(raw[tr_mask, j])
        norm[:, j] = tf.transform(raw[:, j]).astype(np.float32)

    mol_indices = np.array([smi_to_idx[s] for s in sub["canonical_smiles"]], dtype=np.int64)
    cb_map = {str(s): i for i, s in enumerate(cb_npz["canonical_smiles"])}
    cb_indices = np.array([cb_map.get(s, 0) for s in sub["canonical_smiles"]], dtype=np.int64)
    # Build fused 2,560-d multimodal representation `(SELFormer 768 + ChemBERTa 768 + Morgan/2D 1024)`
    sel_e = sel_npz["embeddings"][mol_indices].astype(np.float32)          # (N_sub, 768)
    cb_e = cb_npz["embeddings"][cb_indices].astype(np.float32)             # (N_sub, 768)
    morg = sel_npz["morgan_2d"][mol_indices, :1024].astype(np.float32)     # (N_sub, 1024)
    sub_feats = np.concatenate([sel_e, cb_e, morg], axis=1)                # (N_sub, 2560)

    b_tr = torch.tensor(sub_feats[tr_idx], dtype=torch.float32)
    b_va = torch.tensor(sub_feats[va_idx], dtype=torch.float32)
    b_te = torch.tensor(sub_feats[te_idx], dtype=torch.float32)
    y_tr = torch.tensor(norm[tr_idx], dtype=torch.float32)
    y_va = torch.tensor(norm[va_idx], dtype=torch.float32)
    y_te = torch.tensor(norm[te_idx], dtype=torch.float32)

    methods_acc: dict[str, dict[str, list[float]]] = {
        m: {
            "ood_auroc": [],
            "all_joint_nll": [],
            "ood_joint_nll": [],
            "ood_schur_nll": [],
            "ood_crps": [],
            "ood_cov95": [],
            "infer_ms": [],
        }
        for m in ("poma_aleatoric", "deep_ensemble_5x", "poma_laplace")
    }

    def _train_single_mvn(seed_val: int) -> POMAModel:
        torch.manual_seed(seed_val)
        rng_s = np.random.default_rng(seed_val)
        mod = POMAModel(
            bio_dim=b_tr.shape[-1],
            prompt_dim=prm_5.shape[-1],
            hidden_dim=256,
            continuous_family="low_rank_mvn",
            covariance_rank=4,
            use_cross_assay_attn=True,
            dropout=0.14,
        )
        mod.contextualizer.bio_std.fit_tensor(b_tr[:4000], freeze=True)
        mod.contextualizer.prompt_std.fit_tensor(prm_5, freeze=True)
        opt = torch.optim.AdamW(mod.parameters(), lr=1.3e-3, weight_decay=1e-3)
        mod.train()
        for _ in range(50):
            mb = rng_s.choice(len(b_tr), size=min(112, len(b_tr)), replace=False)
            opt.zero_grad()
            h_mp = mod.encode_multiproperty_readout(b_tr[mb], prm_5)
            lp = mod.cont_head.log_prob_masked(h_mp, y_tr[mb], normalize_by_count=True)
            mu_c, d_c, fac_c = mod.cont_head(h_mp)
            loss = generalized_masked_coordinate_loss(lp) + 0.005 * fac_c.pow(2).mean()
            d_det = torch.clamp(d_c[:48].detach(), 0.20, 2.5)
            diff2 = (y_tr[mb][:48].unsqueeze(0) - mu_c[:48].unsqueeze(1)).pow(2)
            s_mat = (-0.5 * (diff2 / d_det.unsqueeze(1) + torch.log(d_det.unsqueeze(1)))).mean(-1)
            loss = loss + 0.25 * 0.5 * (anchored_output_ranking_loss(s_mat, 0.40) + anchored_output_ranking_loss(s_mat.T, 0.40))
            loss.backward()
            torch.nn.utils.clip_grad_norm_(mod.parameters(), 2.0)
            opt.step()
        mod.eval()
        return mod

    # Triage conditioning mask on test: observe physicochemical cLogP + TPSA (cols 1, 2), predict AqSolDB + QED + MW (cols 0, 3, 4)
    triage_te_mask = torch.zeros((len(b_te), 5), dtype=torch.bool)
    triage_te_mask[:, 1] = True
    triage_te_mask[:, 2] = True
    target_cols = [0, 3, 4]
    ood_idx_t = torch.tensor(np.where(ood_te_local)[0], dtype=torch.long)

    for sd in seeds:
        # Train 5 ensemble members; member 0 serves as the single-pass base model for Aleatoric & POMA-Laplace
        ens_mods = [_train_single_mvn(1000 * sd + m_i) for m_i in range(5)]
        base_mod = ens_mods[0]

        with torch.no_grad():
            # 1. Pure Aleatoric POMA-LowRankMVN
            t_i0 = time.perf_counter()
            h_va0 = base_mod.encode_multiproperty_readout(b_va, prm_5)
            h_te0 = base_mod.encode_multiproperty_readout(b_te, prm_5)
            mu_va0, dv_va0, u_va0 = base_mod.cont_head(h_va0)
            mu_te0, dv_te0, u_te0 = base_mod.cont_head(h_te0)
            t_ale_ms = (time.perf_counter() - t_i0) * 1000.0

            ale_score_id = (dv_va0 + u_va0.pow(2).sum(-1)).mean(-1).numpy()[id_va_local]
            ale_score_ood = (dv_te0 + u_te0.pow(2).sum(-1)).mean(-1).numpy()[ood_te_local]
            y_ood_lbl = np.concatenate([np.zeros(len(ale_score_id)), np.ones(len(ale_score_ood))])
            ood_auc_ale = float(roc_auc_score(y_ood_lbl, np.concatenate([ale_score_id, ale_score_ood])))

            jnll_all_ale = float((-base_mod.cont_head.log_prob_masked(h_te0, y_te, normalize_by_count=True)).mean().item())
            jnll_ood_ale = float((-base_mod.cont_head.log_prob_masked(h_te0[ood_idx_t], y_te[ood_idx_t], normalize_by_count=True)).mean().item())
            pm_ale, pv_ale = base_mod.cont_head.conditional_posterior(h_te0[ood_idx_t], y_te[ood_idx_t], triage_te_mask[ood_idx_t])
            snll_ood_ale = float((0.5 * (math.log(2.0 * math.pi) + torch.log(pv_ale[:, target_cols]) + (y_te[ood_idx_t][:, target_cols] - pm_ale[:, target_cols]).pow(2) / pv_ale[:, target_cols])).mean().item())

            std_ood_ale = torch.sqrt(dv_te0[ood_idx_t] + u_te0[ood_idx_t].pow(2).sum(-1)).numpy()
            mu_ood_np = mu_te0[ood_idx_t].numpy()
            y_ood_np = y_te[ood_idx_t].numpy()
            crps_ale = float(np.mean(gaussian_crps(y_ood_np.ravel(), mu_ood_np.ravel(), std_ood_ale.ravel())))
            cov95_ale = float(np.mean(np.abs(y_ood_np - mu_ood_np) <= 1.96 * std_ood_ale))

            methods_acc["poma_aleatoric"]["ood_auroc"].append(ood_auc_ale)
            methods_acc["poma_aleatoric"]["all_joint_nll"].append(jnll_all_ale)
            methods_acc["poma_aleatoric"]["ood_joint_nll"].append(jnll_ood_ale)
            methods_acc["poma_aleatoric"]["ood_schur_nll"].append(snll_ood_ale)
            methods_acc["poma_aleatoric"]["ood_crps"].append(crps_ale)
            methods_acc["poma_aleatoric"]["ood_cov95"].append(cov95_ale)
            methods_acc["poma_aleatoric"]["infer_ms"].append(t_ale_ms)

            # 2. POMA-Laplace (Post-hoc Woodbury GGN Laplace on single-pass `base_mod`, zero retraining!)
            h_tr0 = base_mod.encode_multiproperty_readout(b_tr, prm_5)
            # Empirical-Bayes tuning of prior precision tau_0 on scaffold-disjoint validation split NLL
            best_tau = 0.25
            best_va_nll = float("inf")
            for cand_tau in (0.05, 0.15, 0.35, 0.80, 2.0):
                lap_cand = PretrainAnchoredLaplaceHead(base_mod.cont_head, prior_precision=cand_tau, epistemic_rank=32)
                lap_cand.fit_laplace(h_tr0, y_tr, prior_precision=cand_tau, update_mean=False)
                va_nll_c = float((-lap_cand.log_prob_masked(h_va0, y_va, normalize_by_count=True)).mean().item())
                if va_nll_c < best_va_nll:
                    best_va_nll = va_nll_c
                    best_tau = cand_tau

            lap_head = PretrainAnchoredLaplaceHead(base_mod.cont_head, prior_precision=best_tau, epistemic_rank=32)
            lap_head.fit_laplace(h_tr0, y_tr, prior_precision=best_tau, update_mean=False)

            t_i1 = time.perf_counter()
            h_tr_id = h_tr0[:200]
            h_te_l = base_mod.encode_multiproperty_readout(b_te, prm_5)
            dec_id = lap_head.decompose_uncertainty(h_tr_id)
            dec_te = lap_head.decompose_uncertainty(h_te_l)
            t_lap_ms = (time.perf_counter() - t_i1) * 1000.0

            # OOD scaffold separation (`id` support vs `ood_te_local` far-OOD test scaffolds `Tanimoto < 0.25`)
            ale_score_id = (dv_va0 + u_va0.pow(2).sum(-1)).mean(-1).numpy()[id_va_local]
            y_ood_id_lap = np.concatenate([np.zeros(len(h_tr_id)), np.ones(int(ood_te_local.sum()))])
            ood_auc_ale = float(
                roc_auc_score(
                    y_ood_id_lap,
                    np.concatenate([
                        (base_mod.cont_head(h_tr_id)[1] + base_mod.cont_head(h_tr_id)[2].pow(2).sum(-1)).mean(-1).numpy(),
                        ale_score_ood,
                    ]),
                )
            )
            methods_acc["poma_aleatoric"]["ood_auroc"][-1] = ood_auc_ale
            epi_id = dec_id["epistemic_var"].mean(-1).numpy()
            epi_ood = dec_te["epistemic_var"].mean(-1).numpy()[ood_te_local]
            ood_auc_lap = float(roc_auc_score(y_ood_id_lap, np.concatenate([epi_id, epi_ood])))

            jnll_all_lap = float((-lap_head.log_prob_masked(h_te_l, y_te, normalize_by_count=True)).mean().item())
            jnll_ood_lap = float((-lap_head.log_prob_masked(h_te_l[ood_idx_t], y_te[ood_idx_t], normalize_by_count=True)).mean().item())
            pm_lap, pv_lap = lap_head.conditional_posterior(h_te_l[ood_idx_t], y_te[ood_idx_t], triage_te_mask[ood_idx_t])
            snll_ood_lap = float((0.5 * (math.log(2.0 * math.pi) + torch.log(pv_lap[:, target_cols]) + (y_te[ood_idx_t][:, target_cols] - pm_lap[:, target_cols]).pow(2) / pv_lap[:, target_cols])).mean().item())

            std_ood_lap = torch.sqrt(dec_te["total_var"][ood_idx_t]).numpy()
            mu_ood_lap = dec_te["mu"][ood_idx_t].numpy()
            crps_lap = float(np.mean(gaussian_crps(y_ood_np.ravel(), mu_ood_lap.ravel(), std_ood_lap.ravel())))
            cov95_lap = float(np.mean(np.abs(y_ood_np - mu_ood_lap) <= 1.96 * std_ood_lap))

            methods_acc["poma_laplace"]["ood_auroc"].append(ood_auc_lap)
            methods_acc["poma_laplace"]["all_joint_nll"].append(jnll_all_lap)
            methods_acc["poma_laplace"]["ood_joint_nll"].append(jnll_ood_lap)
            methods_acc["poma_laplace"]["ood_schur_nll"].append(snll_ood_lap)
            methods_acc["poma_laplace"]["ood_crps"].append(crps_lap)
            methods_acc["poma_laplace"]["ood_cov95"].append(cov95_lap)
            methods_acc["poma_laplace"]["infer_ms"].append(t_lap_ms)

            # 3. 5x Deep Ensemble (5x forward-pass & training compute)
            t_i2 = time.perf_counter()
            ens_mu_id, ens_mu_te, ens_cov_te = [], [], []
            for m_ens in ens_mods:
                h_id_m = m_ens.encode_multiproperty_readout(b_tr[:200], prm_5)
                h_t_m = m_ens.encode_multiproperty_readout(b_te, prm_5)
                mid_m, _, _ = m_ens.cont_head(h_id_m)
                mt_m, sig_t_m = m_ens.cont_head.full_covariance(h_t_m)
                ens_mu_id.append(mid_m)
                ens_mu_te.append(mt_m)
                ens_cov_te.append(sig_t_m)
            t_ens_ms = (time.perf_counter() - t_i2) * 1000.0

            stack_id = torch.stack(ens_mu_id, dim=0)  # (5, 200, 5)
            stack_te = torch.stack(ens_mu_te, dim=0)  # (5, N_te, 5)
            ens_dis_id = stack_id.var(dim=0).mean(-1).numpy()
            ens_dis_ood = stack_te.var(dim=0).mean(-1).numpy()[ood_te_local]
            ood_auc_ens = float(roc_auc_score(y_ood_id_lap, np.concatenate([ens_dis_id, ens_dis_ood])))

            # Moment-matched Gaussian mixture covariance: mean(Sigma_m) + Cov(mu_m)
            mu_bar = stack_te.mean(dim=0)  # (N_te, 5)
            diff_m = stack_te - mu_bar.unsqueeze(0)  # (5, N_te, 5)
            cov_epi_ens = torch.einsum("mnk,mnl->nkl", diff_m, diff_m) / 4.0
            cov_tot_ens = torch.stack(ens_cov_te, dim=0).mean(dim=0) + cov_epi_ens + 1e-4 * torch.eye(5).unsqueeze(0)

            dist_all = torch.distributions.MultivariateNormal(mu_bar, cov_tot_ens)
            jnll_all_ens = float((-dist_all.log_prob(y_te) / 5.0).mean().item())
            jnll_ood_ens = float((-dist_all.log_prob(y_te)[ood_idx_t] / 5.0).mean().item())

            # Schur triage conditioning for Deep Ensemble
            snll_list = []
            for idx_o in ood_idx_t.tolist():
                s_tot = cov_tot_ens[idx_o]
                s_bb = s_tot[[1, 2]][:, [1, 2]]
                s_ab = s_tot[target_cols][:, [1, 2]]
                s_aa = s_tot[target_cols][:, target_cols]
                pm_e = mu_bar[idx_o, target_cols] + s_ab @ torch.linalg.solve(s_bb, y_te[idx_o, [1, 2]] - mu_bar[idx_o, [1, 2]])
                pv_e = torch.clamp(torch.diag(s_aa - s_ab @ torch.linalg.solve(s_bb, s_ab.T)), min=1e-4)
                snll_list.append(float((0.5 * (math.log(2.0 * math.pi) + torch.log(pv_e) + (y_te[idx_o, target_cols] - pm_e).pow(2) / pv_e)).mean().item()))
            snll_ood_ens = float(np.mean(snll_list))

            std_ood_ens = torch.sqrt(torch.diagonal(cov_tot_ens[ood_idx_t], dim1=-2, dim2=-1)).numpy()
            mu_ood_ens = mu_bar[ood_idx_t].numpy()
            crps_ens = float(np.mean(gaussian_crps(y_ood_np.ravel(), mu_ood_ens.ravel(), std_ood_ens.ravel())))
            cov95_ens = float(np.mean(np.abs(y_ood_np - mu_ood_ens) <= 1.96 * std_ood_ens))

            methods_acc["deep_ensemble_5x"]["ood_auroc"].append(ood_auc_ens)
            methods_acc["deep_ensemble_5x"]["all_joint_nll"].append(jnll_all_ens)
            methods_acc["deep_ensemble_5x"]["ood_joint_nll"].append(jnll_ood_ens)
            methods_acc["deep_ensemble_5x"]["ood_schur_nll"].append(snll_ood_ens)
            methods_acc["deep_ensemble_5x"]["ood_crps"].append(crps_ens)
            methods_acc["deep_ensemble_5x"]["ood_cov95"].append(cov95_ens)
            methods_acc["deep_ensemble_5x"]["infer_ms"].append(t_ens_ms)

    summary_a1: dict[str, Any] = {
        "n_train": int(len(b_tr)),
        "n_test_total": int(len(b_te)),
        "n_test_far_ood_scaffolds": int(ood_te_local.sum()),
        "methods": {},
    }
    for m_k, d_m in methods_acc.items():
        summary_a1["methods"][m_k] = {}
        for metric_k, vals in d_m.items():
            mn, se = _mean_se(vals)
            summary_a1["methods"][m_k][metric_k] = mn
            summary_a1["methods"][m_k][f"{metric_k}_se"] = se

    print(
        f"[Exp A1: ADMET Scaffold OOD in {time.time()-t0:.1f}s] "
        f"OOD AUROC: Aleatoric={summary_a1['methods']['poma_aleatoric']['ood_auroc']:.3f} vs "
        f"POMA-Laplace={summary_a1['methods']['poma_laplace']['ood_auroc']:.3f} vs "
        f"5x-Ens={summary_a1['methods']['deep_ensemble_5x']['ood_auroc']:.3f} | "
        f"Far-OOD J-NLL: Ale={summary_a1['methods']['poma_aleatoric']['ood_joint_nll']:.3f} -> "
        f"Laplace={summary_a1['methods']['poma_laplace']['ood_joint_nll']:.3f}",
        flush=True,
    )
    return summary_a1


def run_exp_a2_abrank_unseen_antigen_differential_laplace(seeds: list[int] = [1, 2, 3]) -> dict[str, Any]:
    """Evaluate Unseen-Antigen OOD detection and Differential Pairwise Cancellation on AbRank (`<50%` Ag)."""
    t0 = time.time()
    spec10 = importlib.util.spec_from_file_location("s10", REPO_ROOT / "scripts" / "10_run_logica_poma_aintibody_abrank.py")
    assert spec10 is not None and spec10.loader is not None
    step10 = importlib.util.module_from_spec(spec10)
    spec10.loader.exec_module(step10)

    sibling_emb = REPO_ROOT.parent / "Abrank" / "data" / "embeddings"
    e150 = torch.load(sibling_emb / "esm2_150m.pt", map_location="cpu", weights_only=False)
    abl2 = torch.load(sibling_emb / "ablang2_paired.pt", map_location="cpu", weights_only=False)
    ain_prm = np.load(EMBEDDINGS_DIR / "aintibody_prompt_embeddings.npz", allow_pickle=True)
    prm_pkd = ain_prm["prompt_vecs"][0].astype(np.float32)

    abr = load_abrank_unseen_ag_benchmark()
    kd_map = abr["assays_kd"].drop_duplicates("AbAgID").set_index("AbAgID")

    needed_ids: set[str] = set()
    for sp in ("train", "val", "test", "test_candidates", "test_pointwise"):
        df_s = abr[sp]
        if "AbAgID" in df_s.columns:
            needed_ids.update(df_s["AbAgID"])
        else:
            needed_ids.update(df_s["AbAgID_1"])
            needed_ids.update(df_s["AbAgID_2"])

    id_list = sorted(needed_ids)
    id_to_idx = {aid: i for i, aid in enumerate(id_list)}
    sub_kd = kd_map.loc[id_list]
    n_c = len(id_list)

    ab_flat = np.zeros((n_c, 1611), dtype=np.float32)
    ag_flat = np.zeros((n_c, 1280), dtype=np.float32)
    ab_toks = np.zeros((n_c, 5, 384), dtype=np.float32)
    ag_toks = np.zeros((n_c, 3, 384), dtype=np.float32)
    zs_pll = np.zeros(n_c, dtype=np.float32)
    pkd_y = sub_kd["binding_score"].to_numpy(dtype=np.float32)

    seqs_hlg = list(
        zip(
            sub_kd["Ab_heavy_chain_seq"].astype(str),
            sub_kd["Ab_light_chain_seq"].fillna("").astype(str),
            sub_kd["Ag_seq"].astype(str),
        )
    )

    for i, (_, row) in enumerate(sub_kd.iterrows()):
        h = str(row["Ab_heavy_chain_seq"])
        l = "" if pd.isna(row["Ab_light_chain_seq"]) else str(row["Ab_light_chain_seq"])
        g = str(row["Ag_seq"])
        kp = pair_sha1_16(h, l)
        kh, kl, kg = seq_sha1_16(h), seq_sha1_16(l), seq_sha1_16(g)

        pm = abl2["paired_means"][kp].astype(np.float32)
        c3 = abl2["vh_cdr3s"][kp].astype(np.float32)
        eh_c3 = e150["cdr3s"][kh].astype(np.float32)
        eh_m = e150["means"][kh].astype(np.float32)
        eh_s = e150["stds"][kh].astype(np.float32)
        el_m = e150["means"].get(kl, np.zeros(640, dtype=np.float32)).astype(np.float32) if l else np.zeros(640, dtype=np.float32)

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
        ag_m_vec = e150["means"][kg].astype(np.float32)
        ag_s_vec = e150["stds"][kg].astype(np.float32)
        ag_flat[i] = np.concatenate([ag_m_vec, ag_s_vec], axis=0)
        zs_pll[i] = 0.5 * float(abl2["plls"][kp]) + 0.5 * float(e150["plls"][kh])

        ab_toks[i, 0] = 0.5 * (pm[:384] + np.pad(pm[384:], (0, 288)))
        ab_toks[i, 1] = 0.5 * (c3[:384] + np.pad(c3[384:], (0, 288)))
        ab_toks[i, 2] = 0.5 * (eh_c3[:384] + np.pad(eh_c3[384:], (0, 128)))
        ab_toks[i, 3] = 0.5 * (eh_m[:384] + el_m[:384])
        ab_toks[i, 4] = np.concatenate([bvec, np.array([zs_pll[i], float(abl2["plls"][kp]), float(e150["plls"][kh])], dtype=np.float32), eh_s[:370]], axis=0)
        ag_toks[i, 0] = ag_m_vec[:384]
        ag_toks[i, 1] = np.concatenate([ag_m_vec[384:], ag_s_vec[:128]], axis=0)
        ag_toks[i, 2] = np.concatenate([ag_s_vec[128:512]], axis=0)

    def _pair_arrays(df_p: pd.DataFrame) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        i1 = np.array([id_to_idx[x] for x in df_p["AbAgID_1"]], dtype=np.int64)
        i2 = np.array([id_to_idx[x] for x in df_p["AbAgID_2"]], dtype=np.int64)
        levs = df_p["Lev_distance"].fillna(50.0).to_numpy(dtype=np.float32) if "Lev_distance" in df_p.columns else np.full(len(df_p), 50.0, dtype=np.float32)
        site_feats = np.zeros((len(df_p), 3), dtype=np.float32)
        for r_k, (u, v, lv) in enumerate(zip(i1, i2, levs)):
            h1, l1, g1 = seqs_hlg[u]
            h2, l2, g2 = seqs_hlg[v]
            site_feats[r_k] = step10._local_site_logodds_features(h1, l1, g1, h2, l2, g2, float(lv), e150["aa_lps"], abl2["vh_lps"])
        y_lbl = df_p["label"].to_numpy(dtype=np.int64)
        return i1, i2, site_feats, y_lbl

    tr_df = abr["train"]
    tr_sub = tr_df.groupby(["Ag_group_1", "label"], group_keys=False).apply(lambda g: g.sample(min(len(g), 120), random_state=42)).reset_index(drop=True)
    tr_i1, tr_i2, tr_site, tr_lbl = _pair_arrays(tr_sub)
    va_i1, va_i2, va_site, va_lbl = _pair_arrays(abr["val"])
    te_i1, te_i2, te_site, te_lbl = _pair_arrays(abr["test"])
    tc_i1, tc_i2, tc_site, tc_lbl = _pair_arrays(abr["test_candidates"])

    # Immediately free large embedding archives (`esm2_150m.pt` + `ablang2_paired.pt`) to keep RAM < 1 GB
    del e150, abl2, kd_map, sub_kd
    gc.collect()
    print(f"[Exp A2] Extracted compact AbRank arrays and freed embedding caches (RSS={_rss_mb():.0f} MB)", flush=True)

    tr_unique = sorted(set(tr_i1).union(tr_i2))
    te_unique = sorted(set(te_i1).union(te_i2).union(tc_i1).union(tc_i2) - set(tr_unique))

    ab_fl_m, ab_fl_s = ab_flat[tr_unique].mean(0, keepdims=True), np.maximum(ab_flat[tr_unique].std(0, keepdims=True), 1e-4)
    ag_fl_m, ag_fl_s = ag_flat[tr_unique].mean(0, keepdims=True), np.maximum(ag_flat[tr_unique].std(0, keepdims=True), 1e-4)
    ab_flat_z = np.clip((ab_flat - ab_fl_m) / ab_fl_s, -6.0, 6.0).astype(np.float32)
    ag_flat_z = np.clip((ag_flat - ag_fl_m) / ag_fl_s, -6.0, 6.0).astype(np.float32)

    ab_m, ab_s = ab_toks[tr_unique].mean(0, keepdims=True), np.maximum(ab_toks[tr_unique].std(0, keepdims=True), 1e-4)
    ag_m, ag_s = ag_toks[tr_unique].mean(0, keepdims=True), np.maximum(ag_toks[tr_unique].std(0, keepdims=True), 1e-4)
    ab_toks_z = np.clip((ab_toks - ab_m) / ab_s, -6.0, 6.0).astype(np.float32)
    ag_toks_z = np.clip((ag_toks - ag_m) / ag_s, -6.0, 6.0).astype(np.float32)

    y_m, y_s = float(pkd_y[tr_unique].mean()), max(float(pkd_y[tr_unique].std()), 1e-4)
    pkd_norm = ((pkd_y - y_m) / y_s).astype(np.float32)
    m_imp_norm = 1.00 / y_s
    m_neu_norm = 0.30 / y_s

    ab_fl_t = torch.tensor(ab_flat_z, dtype=torch.float32)
    ag_fl_t = torch.tensor(ag_flat_z, dtype=torch.float32)
    y_t = torch.tensor(pkd_norm, dtype=torch.float32)
    prm_t = torch.tensor(prm_pkd.reshape(1, -1), dtype=torch.float32)
    tr_u_t = torch.tensor(tr_unique, dtype=torch.long)
    i1_t = torch.tensor(tr_i1, dtype=torch.long)
    i2_t = torch.tensor(tr_i2, dtype=torch.long)
    lbl_t = torch.tensor(tr_lbl, dtype=torch.long)
    site_tr_t = torch.tensor(tr_site, dtype=torch.float32)
    pm_mask = lbl_t != 0
    y_imp_bin = (lbl_t != 0).to(torch.float32)
    y_sign_bin = (lbl_t[pm_mask] == 1).to(torch.float32)

    ab_ag_tok_cat = np.concatenate([ab_toks_z[:, :3].reshape(n_c, -1), ag_toks_z[:, :2].reshape(n_c, -1)], axis=1)
    rm_tok = RidgeCV(alphas=[50.0, 200.0, 800.0, 2000.0]).fit(ab_ag_tok_cat[tr_unique], pkd_norm[tr_unique])
    mu_m_t = torch.tensor(rm_tok.predict(ab_ag_tok_cat).astype(np.float32))

    def _eval_3state_probs(st_dict: dict[str, torch.Tensor], y_true_lbl: np.ndarray) -> tuple[float, float]:
        """Compute exact normalized 3-state categorical NLL and Brier score."""
        lps = torch.stack([st_dict["log_prob_depleted"], st_dict["log_prob_neutral"], st_dict["log_prob_improved"]], dim=-1)
        probs = torch.softmax(lps, dim=-1).cpu().numpy()
        y_idx = (y_true_lbl + 1).astype(np.int64)  # {-1,0,+1} -> {0,1,2}
        nll = float(-np.mean(np.log(np.clip(probs[np.arange(len(y_idx)), y_idx], 1e-6, 1.0))))
        onehot = np.eye(3, dtype=np.float64)[y_idx]
        brier = float(np.mean(np.sum((probs - onehot) ** 2, axis=-1)))
        return nll, brier

    acc_abr: dict[str, dict[str, list[float]]] = {
        m: {
            "ood_antigen_auroc": [],
            "test_3state_nll": [],
            "cand_3state_nll": [],
            "cand_brier": [],
            "ordinal_auc": [],
            "candidate_ordinal_auc": [],
        }
        for m in ("aleatoric_only", "naive_indep_epistemic", "laplace_differential", "deep_ensemble_5x")
    }
    cancellation_ratios: list[float] = []

    def _train_abrank_model(seed_val: int) -> LogiCAPOMAModel:
        torch.manual_seed(seed_val)
        lp_m = LogiCAPOMAModel(
            ab_dim=ab_fl_t.shape[1],
            ag_dim=ag_fl_t.shape[1],
            prompt_dim=prm_t.shape[1],
            hidden_dim=192,
            covariance_rank=2,
            dropout=0.15,
        )
        lp_m.fit_standardizers(ab_fl_t[tr_u_t], ag_fl_t[tr_u_t], prm_t)
        opt_pf = torch.optim.AdamW(lp_m.parameters(), lr=9e-4, weight_decay=2e-3)
        rng_pf = torch.Generator().manual_seed(seed_val + 100)
        lp_m.train()
        for _ in range(55):
            opt_pf.zero_grad()
            u_mb = tr_u_t[torch.randperm(len(tr_u_t), generator=rng_pf)[: min(224, len(tr_u_t))]]
            h_u = lp_m.encode_assay_readouts(ab_fl_t[u_mb], ag_fl_t[u_mb], prm_t)
            lp_u = lp_m.cont_head.log_prob_masked(h_u, y_t[u_mb].unsqueeze(-1))
            mu_u, dv_u, _ = lp_m.cont_head(h_u)
            sub_p = torch.arange(min(72, len(u_mb)))
            diff2 = (y_t[u_mb][sub_p].unsqueeze(0) - mu_u[sub_p, 0].unsqueeze(1)).pow(2)
            v_det = torch.clamp(dv_u[sub_p, 0].detach(), 0.20, 2.50).unsqueeze(1)
            s_mat = -0.5 * (diff2 / v_det + torch.log(v_det))
            rank_l = 0.5 * (anchored_output_ranking_loss(s_mat, 0.45) + anchored_output_ranking_loss(s_mat.T, 0.45))

            p_mb = torch.randperm(len(i1_t), generator=rng_pf)[: min(256, len(i1_t))]
            h_1 = lp_m.encode_assay_readouts(ab_fl_t[i1_t[p_mb]], ag_fl_t[i1_t[p_mb]], prm_t)
            h_2 = lp_m.encode_assay_readouts(ab_fl_t[i2_t[p_mb]], ag_fl_t[i2_t[p_mb]], prm_t)
            m1, v1, _ = lp_m.cont_head(h_1)
            m2, v2, _ = lp_m.cont_head(h_2)
            st3 = abrank_3state_from_gaussian(m1[:, 0], v1[:, 0], m2[:, 0], v2[:, 0], m_impact=m_imp_norm, m_neutral=m_neu_norm)
            lp_3 = torch.where(
                lbl_t[p_mb] == 1,
                st3["log_prob_improved"],
                torch.where(lbl_t[p_mb] == -1, st3["log_prob_depleted"], st3["log_prob_neutral"]),
            )
            loss_pf = generalized_masked_coordinate_loss(lp_u) + 0.35 * rank_l - 0.55 * lp_3.mean()
            loss_pf.backward()
            torch.nn.utils.clip_grad_norm_(lp_m.parameters(), 2.0)
            opt_pf.step()
        lp_m.eval()
        return lp_m

    for sd in seeds:
        # Discrete LogiCA channel (shared across all 4 variants to isolate continuous density uncertainty)
        torch.manual_seed(300 + sd)
        logica_mod = nn.Sequential(
            nn.Linear(ag_fl_t.shape[1] + ab_fl_t.shape[1], 128),
            nn.LayerNorm(128),
            nn.GELU(),
            nn.Linear(128, 2),
        )
        gate_l = nn.Parameter(torch.full((1,), 0.05))
        opt_lg = torch.optim.AdamW(
            [
                {"params": list(logica_mod.parameters()), "lr": 9e-4, "weight_decay": 2e-3},
                {"params": [gate_l], "lr": 9e-4, "weight_decay": 0.0},
            ]
        )
        logica_mod.train()
        for _ in range(60):
            opt_lg.zero_grad()
            c1 = logica_mod(torch.cat([ag_fl_t[i1_t], ab_fl_t[i1_t]], dim=-1))
            c2 = logica_mod(torch.cat([ag_fl_t[i2_t], ab_fl_t[i2_t]], dim=-1))
            d_lg = site_tr_t[:, 0] + torch.tanh(gate_l) * (c1[:, 0] - c2[:, 0])
            q_lg = site_tr_t[:, 1] + F.softplus(c1[:, 1] + c2[:, 1]) * site_tr_t[:, 2]
            loss_lg = (
                F.binary_cross_entropy_with_logits(1.5 * d_lg[pm_mask], y_sign_bin)
                + 0.6 * F.binary_cross_entropy_with_logits(q_lg - 1.2, y_imp_bin)
            )
            loss_lg.backward()
            opt_lg.step()
        logica_mod.eval()

        # Train 5 ensemble members; member 0 is the single-pass model
        ens_lp = [_train_abrank_model(400 + sd + 20 * m_i) for m_i in range(5)]
        base_lp = ens_lp[0]

        with torch.no_grad():
            c_all = logica_mod(torch.cat([ag_fl_t, ab_fl_t], dim=-1))
            d_lg_te = (torch.tensor(te_site[:, 0]) + torch.tanh(gate_l) * (c_all[te_i1, 0] - c_all[te_i2, 0])).numpy()
            q_lg_te = (torch.tensor(te_site[:, 1]) + F.softplus(c_all[te_i1, 1] + c_all[te_i2, 1]) * torch.tensor(te_site[:, 2])).numpy()
            d_lg_tc = (torch.tensor(tc_site[:, 0]) + torch.tanh(gate_l) * (c_all[tc_i1, 0] - c_all[tc_i2, 0])).numpy()
            q_lg_tc = (torch.tensor(tc_site[:, 1]) + F.softplus(c_all[tc_i1, 1] + c_all[tc_i2, 1]) * torch.tensor(tc_site[:, 2])).numpy()

            h_f = base_lp.encode_assay_readouts(ab_fl_t, ag_fl_t, prm_t)  # (N_c, 1, 192)
            mu_f, dv_f, u_f = base_lp.cont_head(h_f)
            var_ale = dv_f[:, 0] + u_f[:, 0, :].pow(2).sum(-1)
            mu_v = 0.94 * mu_f[:, 0] + 0.06 * mu_m_t

            # Empirical-Bayes tuning of `tau_0` on unseen-antigen validation split `abr["val"]` 3-state NLL
            best_tau_abr = 2.0
            best_va_3nll = float("inf")
            for cand_tau in (0.5, 1.5, 4.0, 12.0, 30.0):
                lap_c = PretrainAnchoredLaplaceHead(base_lp.cont_head, prior_precision=cand_tau, epistemic_rank=24)
                lap_c.fit_laplace(h_f[tr_u_t], y_t[tr_u_t].unsqueeze(-1), prior_precision=cand_tau, update_mean=False)
                _, _, d_epi_va = lap_c.pairwise_diff_posterior(h_f[va_i1, 0], h_f[va_i2, 0])
                dv_va = var_ale[va_i1] + var_ale[va_i2] + d_epi_va
                st_va_c = abrank_3state_from_gaussian(mu_v[va_i1], var_ale[va_i1], mu_v[va_i2], var_ale[va_i2], m_imp_norm, m_neu_norm, diff_var=dv_va)
                nll_va_c, _ = _eval_3state_probs(st_va_c, va_lbl)
                if nll_va_c < best_va_3nll:
                    best_va_3nll = nll_va_c
                    best_tau_abr = cand_tau

            lap_abr = PretrainAnchoredLaplaceHead(base_lp.cont_head, prior_precision=best_tau_abr, epistemic_rank=24)
            lap_abr.fit_laplace(h_f[tr_u_t], y_t[tr_u_t].unsqueeze(-1), prior_precision=best_tau_abr, update_mean=False)
            dec_all = lap_abr.decompose_uncertainty(h_f)
            var_epi = dec_all["epistemic_var"][:, 0]

            # OOD Unseen-Antigen Detection (`tr_unique` vs `te_unique` `<50%` Ag)
            y_ood_ag = np.concatenate([np.zeros(len(tr_unique)), np.ones(len(te_unique))])
            ood_ag_ale = float(roc_auc_score(y_ood_ag, np.concatenate([var_ale[tr_unique].numpy(), var_ale[te_unique].numpy()])))
            ood_ag_lap = float(roc_auc_score(y_ood_ag, np.concatenate([var_epi[tr_unique].numpy(), var_epi[te_unique].numpy()])))

            # Measure exact cancellation ratio on local mutation test pairs (`abr["test"]`)
            _, diff_tot_te, diff_epi_te = lap_abr.pairwise_diff_posterior(h_f[te_i1, 0], h_f[te_i2, 0])
            _, diff_tot_tc, diff_epi_tc = lap_abr.pairwise_diff_posterior(h_f[tc_i1, 0], h_f[tc_i2, 0])
            indep_epi_te = var_epi[te_i1] + var_epi[te_i2]
            indep_epi_tc = var_epi[tc_i1] + var_epi[tc_i2]
            cancellation_ratios.append(float((diff_epi_te.mean() / torch.clamp(indep_epi_te.mean(), min=1e-6)).item()))

            # Variant 1: Aleatoric Only
            st_te_ale = abrank_3state_from_gaussian(mu_v[te_i1], var_ale[te_i1], mu_v[te_i2], var_ale[te_i2], m_imp_norm, m_neu_norm)
            st_tc_ale = abrank_3state_from_gaussian(mu_v[tc_i1], var_ale[tc_i1], mu_v[tc_i2], var_ale[tc_i2], m_imp_norm, m_neu_norm)
            nll_te_ale, _ = _eval_3state_probs(st_te_ale, te_lbl)
            nll_tc_ale, br_tc_ale = _eval_3state_probs(st_tc_ale, tc_lbl)
            ord_te_ale = evaluate_abrank_3state(abr["test"], 0.65 * st_te_ale["pred_diff"].numpy() + 0.35 * d_lg_te, 0.70 * st_te_ale["pred_impact"].numpy() + 0.30 * q_lg_te)["ordinal_auc"]
            ord_tc_ale = evaluate_abrank_3state(abr["test_candidates"], 0.75 * st_tc_ale["pred_diff"].numpy() + 0.25 * d_lg_tc, 0.75 * st_tc_ale["pred_impact"].numpy() + 0.25 * q_lg_tc)["ordinal_auc"]

            # Variant 2: Naive Independent Epistemic (`var_ale_1 + var_ale_2 + var_epi_1 + var_epi_2` without cancellation)
            naive_v1_te = var_ale[te_i1] + var_epi[te_i1]
            naive_v2_te = var_ale[te_i2] + var_epi[te_i2]
            naive_v1_tc = var_ale[tc_i1] + var_epi[tc_i1]
            naive_v2_tc = var_ale[tc_i2] + var_epi[tc_i2]
            st_te_naive = abrank_3state_from_gaussian(mu_v[te_i1], naive_v1_te, mu_v[te_i2], naive_v2_te, m_imp_norm, m_neu_norm)
            st_tc_naive = abrank_3state_from_gaussian(mu_v[tc_i1], naive_v1_tc, mu_v[tc_i2], naive_v2_tc, m_imp_norm, m_neu_norm)
            nll_te_nv, _ = _eval_3state_probs(st_te_naive, te_lbl)
            nll_tc_nv, br_tc_nv = _eval_3state_probs(st_tc_naive, tc_lbl)
            ord_te_nv = evaluate_abrank_3state(abr["test"], 0.65 * st_te_naive["pred_diff"].numpy() + 0.35 * d_lg_te, 0.70 * st_te_naive["pred_impact"].numpy() + 0.30 * q_lg_te)["ordinal_auc"]
            ord_tc_nv = evaluate_abrank_3state(abr["test_candidates"], 0.75 * st_tc_naive["pred_diff"].numpy() + 0.25 * d_lg_tc, 0.75 * st_tc_naive["pred_impact"].numpy() + 0.25 * q_lg_tc)["ordinal_auc"]

            # Variant 3: Exact Laplace Differential Cancellation (`var_ale_1 + var_ale_2 + ||(phi_1 - phi_2)^T L_W||^2`)
            diff_v_te = var_ale[te_i1] + var_ale[te_i2] + diff_epi_te
            diff_v_tc = var_ale[tc_i1] + var_ale[tc_i2] + diff_epi_tc
            st_te_lap = abrank_3state_from_gaussian(mu_v[te_i1], var_ale[te_i1], mu_v[te_i2], var_ale[te_i2], m_imp_norm, m_neu_norm, diff_var=diff_v_te)
            st_tc_lap = abrank_3state_from_gaussian(mu_v[tc_i1], var_ale[tc_i1], mu_v[tc_i2], var_ale[tc_i2], m_imp_norm, m_neu_norm, diff_var=diff_v_tc)
            nll_te_lap, _ = _eval_3state_probs(st_te_lap, te_lbl)
            nll_tc_lap, br_tc_lap = _eval_3state_probs(st_tc_lap, tc_lbl)
            ord_te_lap = evaluate_abrank_3state(abr["test"], 0.65 * st_te_lap["pred_diff"].numpy() + 0.35 * d_lg_te, 0.70 * st_te_lap["pred_impact"].numpy() + 0.30 * q_lg_te)["ordinal_auc"]
            ord_tc_lap = evaluate_abrank_3state(abr["test_candidates"], 0.75 * st_tc_lap["pred_diff"].numpy() + 0.25 * d_lg_tc, 0.75 * st_tc_lap["pred_impact"].numpy() + 0.25 * q_lg_tc)["ordinal_auc"]

            # Variant 4: 5x Deep Ensemble (preserving per-member pairwise difference variance `Var_m(mu_m(X_1) - mu_m(X_2))`!)
            ens_mus, ens_vars = [], []
            for m_e in ens_lp:
                hf_e = m_e.encode_assay_readouts(ab_fl_t, ag_fl_t, prm_t)
                mf_e, dv_e, uf_e = m_e.cont_head(hf_e)
                ens_mus.append(0.94 * mf_e[:, 0] + 0.06 * mu_m_t)
                ens_vars.append(dv_e[:, 0] + uf_e[:, 0, :].pow(2).sum(-1))
            st_mu = torch.stack(ens_mus, dim=0)   # (5, N_c)
            st_var = torch.stack(ens_vars, dim=0) # (5, N_c)
            ens_epi_all = st_mu.var(dim=0)
            ood_ag_ens = float(roc_auc_score(y_ood_ag, np.concatenate([ens_epi_all[tr_unique].numpy(), ens_epi_all[te_unique].numpy()])))

            mu_ens_bar = st_mu.mean(dim=0)
            var_ens_ale = st_var.mean(dim=0)
            diff_var_ens_te = var_ens_ale[te_i1] + var_ens_ale[te_i2] + (st_mu[:, te_i1] - st_mu[:, te_i2]).var(dim=0)
            diff_var_ens_tc = var_ens_ale[tc_i1] + var_ens_ale[tc_i2] + (st_mu[:, tc_i1] - st_mu[:, tc_i2]).var(dim=0)
            st_te_ens = abrank_3state_from_gaussian(mu_ens_bar[te_i1], var_ens_ale[te_i1], mu_ens_bar[te_i2], var_ens_ale[te_i2], m_imp_norm, m_neu_norm, diff_var=diff_var_ens_te)
            st_tc_ens = abrank_3state_from_gaussian(mu_ens_bar[tc_i1], var_ens_ale[tc_i1], mu_ens_bar[tc_i2], var_ens_ale[tc_i2], m_imp_norm, m_neu_norm, diff_var=diff_var_ens_tc)
            nll_te_ens, _ = _eval_3state_probs(st_te_ens, te_lbl)
            nll_tc_ens, br_tc_ens = _eval_3state_probs(st_tc_ens, tc_lbl)
            ord_te_ens = evaluate_abrank_3state(abr["test"], 0.65 * st_te_ens["pred_diff"].numpy() + 0.35 * d_lg_te, 0.70 * st_te_ens["pred_impact"].numpy() + 0.30 * q_lg_te)["ordinal_auc"]
            ord_tc_ens = evaluate_abrank_3state(abr["test_candidates"], 0.75 * st_tc_ens["pred_diff"].numpy() + 0.25 * d_lg_tc, 0.75 * st_tc_ens["pred_impact"].numpy() + 0.25 * q_lg_tc)["ordinal_auc"]

            for m_k, vals_tup in [
                ("aleatoric_only", (ood_ag_ale, nll_te_ale, nll_tc_ale, br_tc_ale, ord_te_ale, ord_tc_ale)),
                ("naive_indep_epistemic", (ood_ag_lap, nll_te_nv, nll_tc_nv, br_tc_nv, ord_te_nv, ord_tc_nv)),
                ("laplace_differential", (ood_ag_lap, nll_te_lap, nll_tc_lap, br_tc_lap, ord_te_lap, ord_tc_lap)),
                ("deep_ensemble_5x", (ood_ag_ens, nll_te_ens, nll_tc_ens, br_tc_ens, ord_te_ens, ord_tc_ens)),
            ]:
                for k_metric, val in zip(
                    ("ood_antigen_auroc", "test_3state_nll", "cand_3state_nll", "cand_brier", "ordinal_auc", "candidate_ordinal_auc"),
                    vals_tup,
                ):
                    acc_abr[m_k][k_metric].append(float(val))

    summary_a2: dict[str, Any] = {
        "mean_mutation_epistemic_cancellation_ratio": float(np.mean(cancellation_ratios)),
        "methods": {},
    }
    for m_k, d_m in acc_abr.items():
        summary_a2["methods"][m_k] = {}
        for metric_k, vals in d_m.items():
            mn, se = _mean_se(vals)
            summary_a2["methods"][m_k][metric_k] = mn
            summary_a2["methods"][m_k][f"{metric_k}_se"] = se

    print(
        f"[Exp A2: AbRank Unseen-Ag Differential Laplace in {time.time()-t0:.1f}s] "
        f"OOD-Ag AUROC: Ale={summary_a2['methods']['aleatoric_only']['ood_antigen_auroc']:.3f} vs "
        f"Laplace={summary_a2['methods']['laplace_differential']['ood_antigen_auroc']:.3f} | "
        f"Cand 3-State NLL: Ale={summary_a2['methods']['aleatoric_only']['cand_3state_nll']:.3f}, "
        f"Naive={summary_a2['methods']['naive_indep_epistemic']['cand_3state_nll']:.3f}, "
        f"Laplace-Diff={summary_a2['methods']['laplace_differential']['cand_3state_nll']:.3f} "
        f"(Cancellation ratio={summary_a2['mean_mutation_epistemic_cancellation_ratio']:.2f})",
        flush=True,
    )
    return summary_a2


# ==============================================================================
# 2. EXP B: Pretrain-Anchored Closed-Form Bayesian Few-Shot Panel Adaptation
# ==============================================================================


def run_exp_b_pretrain_anchored_fewshot_adaptation(
    shots_list: list[int] = [0, 4, 8, 16, 32, 64],
    seeds: list[int] = [1, 2, 3, 4, 5],
) -> dict[str, Any]:
    """Compare MLE Head Fine-Tuning, Standard L2 MAP Fine-Tuning, 5x Deep Ensemble, and
    Closed-Form Pretrain-Anchored `POMA-Laplace` across `k in {0, 4, 8, 16, 32, 64}` on GDPa1 & Jain."""
    t0 = time.time()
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

    cohorts = [
        ("GDPa1", gd_toks, gd_qwen, gd_raw, [0, 1, 2]),
        ("Jain2017", jn_toks, jn_qwen, jn_raw, [0, 1, 2]),
    ]
    out_b: dict[str, Any] = {"shots": shots_list}

    for c_name, bio_t, prm_t, raw_y, triage_cols in cohorts:
        n_mabs, k_assays = raw_y.shape
        obs_mat = np.isfinite(raw_y)
        eval_norm_mat, _ = m06._build_canonical_eval_targets(raw_y)
        eval_y_t = torch.tensor(eval_norm_mat, dtype=torch.float32)
        obs_t = torch.tensor(obs_mat, dtype=torch.bool)
        target_cols = [j for j in range(k_assays) if j not in triage_cols]

        # Precompute frozen contextualizer readouts `H_all (N, K, 256)` from the repertoire-pretrained backbone!
        base_ref = _make_pretrained_mvn()
        base_ref.contextualizer.bio_std.fit_tensor(bio_t, freeze=True)
        base_ref.eval()
        with torch.no_grad():
            h_frozen_all = base_ref.encode_multiproperty_readout(bio_t, prm_t)  # (N, K, 256)

        c_res: dict[str, dict[str, Any]] = {
            m: {}
            for m in ("mle_head_ft", "l2_map_ft", "deep_ensemble_5x_ft", "poma_laplace_closed_form")
        }

        for k_s in shots_list:
            acc = {
                m: {"joint_nll": [], "schur_nll": [], "spearman": [], "adapt_ms": []}
                for m in c_res
            }
            for sd in seeds:
                rng = np.random.default_rng(sd * 1000 + k_s)
                perm = rng.permutation(n_mabs)
                n_tr = min(k_s, n_mabs // 2)
                tr_idx = perm[:n_tr]
                te_idx = perm[max(n_tr + 16, int(0.65 * n_mabs)) :]

                y_tr_t = eval_y_t[tr_idx]
                m_tr_t = obs_t[tr_idx]
                h_tr = h_frozen_all[tr_idx]
                h_te = h_frozen_all[te_idx]
                y_te_t = eval_y_t[te_idx]
                m_te_t = obs_t[te_idx]

                triage_mask_te = torch.zeros_like(m_te_t)
                for tc in triage_cols:
                    triage_mask_te[:, tc] = m_te_t[:, tc]

                def _eval_head_metrics(head_obj: Any, h_eval: torch.Tensor) -> tuple[float, float, float]:
                    with torch.no_grad():
                        jnll = float((-head_obj.log_prob_masked(h_eval, y_te_t, m_te_t, normalize_by_count=True)).mean().item())
                        pm, pv = head_obj.conditional_posterior(h_eval, y_te_t, triage_mask_te)
                        sub_m = m_te_t[:, target_cols]
                        snll_mat = 0.5 * (math.log(2.0 * math.pi) + torch.log(torch.clamp(pv[:, target_cols], min=1e-4)) + (y_te_t[:, target_cols] - pm[:, target_cols]).pow(2) / torch.clamp(pv[:, target_cols], min=1e-4))
                        snll = float(((snll_mat * sub_m).sum() / torch.clamp(sub_m.sum(), min=1)).item())
                        out_f = head_obj(h_eval)
                        mu_np = out_f[0].numpy()
                        yte_np = y_te_t.numpy()
                        mte_np = m_te_t.numpy()
                        rhos = [_safe_spearman(yte_np[mte_np[:, j], j], mu_np[mte_np[:, j], j]) for j in range(k_assays) if mte_np[:, j].sum() >= 6]
                        return jnll, snll, float(np.mean(rhos))

                # 1. Unregularized MLE Head Fine-Tuning (`weight_decay=0`, 60 steps -> severe few-shot overfitting at k=4,8!)
                t_s = time.perf_counter()
                m_mle = _make_pretrained_mvn()
                if n_tr > 0:
                    opt_mle = torch.optim.Adam(m_mle.cont_head.parameters(), lr=3e-3, weight_decay=0.0)
                    m_mle.cont_head.train()
                    for _ in range(60):
                        opt_mle.zero_grad()
                        loss_m = generalized_masked_coordinate_loss(m_mle.cont_head.log_prob_masked(h_tr, y_tr_t, m_tr_t, normalize_by_count=True))
                        loss_m.backward()
                        opt_mle.step()
                m_mle.eval()
                ms_mle = (time.perf_counter() - t_s) * 1000.0
                jn_mle, sn_mle, sp_mle = _eval_head_metrics(m_mle.cont_head, h_te)

                # 2. Standard L2 MAP Head Fine-Tuning (`AdamW` weight decay toward 0 rather than `w_pre`)
                t_s = time.perf_counter()
                m_map = _make_pretrained_mvn()
                if n_tr > 0:
                    opt_map = torch.optim.AdamW(m_map.cont_head.parameters(), lr=1.5e-3, weight_decay=2e-2)
                    m_map.cont_head.train()
                    for _ in range(45):
                        opt_map.zero_grad()
                        loss_mp = generalized_masked_coordinate_loss(m_map.cont_head.log_prob_masked(h_tr, y_tr_t, m_tr_t, normalize_by_count=True))
                        loss_mp.backward()
                        opt_map.step()
                m_map.eval()
                ms_map = (time.perf_counter() - t_s) * 1000.0
                jn_map, sn_map, sp_map = _eval_head_metrics(m_map.cont_head, h_te)

                # 3. 5x Deep Ensemble Fine-Tuning
                t_s = time.perf_counter()
                ens_heads = []
                for e_i in range(5):
                    torch.manual_seed(9000 + sd * 10 + e_i)
                    m_e = _make_pretrained_mvn()
                    if n_tr > 0:
                        # Small bootstrap / random init perturbation per ensemble head
                        with torch.no_grad():
                            m_e.cont_head.net[3].weight.add_(0.03 * torch.randn_like(m_e.cont_head.net[3].weight))
                        opt_e = torch.optim.AdamW(m_e.cont_head.parameters(), lr=1.3e-3, weight_decay=1e-2)
                        m_e.cont_head.train()
                        for _ in range(40):
                            opt_e.zero_grad()
                            loss_e = generalized_masked_coordinate_loss(m_e.cont_head.log_prob_masked(h_tr, y_tr_t, m_tr_t, normalize_by_count=True))
                            loss_e.backward()
                            opt_e.step()
                    m_e.eval()
                    ens_heads.append(m_e.cont_head)
                ms_ens = (time.perf_counter() - t_s) * 1000.0

                with torch.no_grad():
                    mus_e, covs_e = [], []
                    for hd_e in ens_heads:
                        me, se = hd_e.full_covariance(h_te)
                        mus_e.append(me)
                        covs_e.append(se)
                    st_me = torch.stack(mus_e, dim=0)
                    mu_bar_e = st_me.mean(dim=0)
                    dm_e = st_me - mu_bar_e.unsqueeze(0)
                    cov_bar_e = torch.stack(covs_e, dim=0).mean(dim=0) + torch.einsum("mnk,mnl->nkl", dm_e, dm_e) / 4.0 + 1e-4 * torch.eye(k_assays).unsqueeze(0)

                    jn_ens_l, sn_ens_l = [], []
                    for i_r in range(len(te_idx)):
                        obs_r = torch.where(m_te_t[i_r])[0]
                        if len(obs_r) >= 1:
                            sub_c = cov_bar_e[i_r][obs_r][:, obs_r]
                            dist_r = torch.distributions.MultivariateNormal(mu_bar_e[i_r, obs_r], sub_c)
                            jn_ens_l.append(float(-dist_r.log_prob(y_te_t[i_r, obs_r]).item() / len(obs_r)))
                        obs_tr_r = torch.where(triage_mask_te[i_r])[0]
                        obs_tg_r = [j for j in target_cols if bool(m_te_t[i_r, j])]
                        if len(obs_tr_r) >= 1 and len(obs_tg_r) >= 1:
                            s_bb = cov_bar_e[i_r][obs_tr_r][:, obs_tr_r]
                            s_ab = cov_bar_e[i_r][obs_tg_r][:, obs_tr_r]
                            s_aa = cov_bar_e[i_r][obs_tg_r][:, obs_tg_r]
                            pm_r = mu_bar_e[i_r, obs_tg_r] + s_ab @ torch.linalg.solve(s_bb, y_te_t[i_r, obs_tr_r] - mu_bar_e[i_r, obs_tr_r])
                            pv_r = torch.clamp(torch.diag(s_aa - s_ab @ torch.linalg.solve(s_bb, s_ab.T)), min=1e-4)
                            sn_ens_l.append(float((0.5 * (math.log(2.0 * math.pi) + torch.log(pv_r) + (y_te_t[i_r, obs_tg_r] - pm_r).pow(2) / pv_r)).mean().item()))
                    jn_ens = float(np.mean(jn_ens_l))
                    sn_ens = float(np.mean(sn_ens_l))
                    mu_ens_np = mu_bar_e.numpy()
                    yte_np = y_te_t.numpy()
                    mte_np = m_te_t.numpy()
                    sp_ens = float(np.mean([_safe_spearman(yte_np[mte_np[:, j], j], mu_ens_np[mte_np[:, j], j]) for j in range(k_assays) if mte_np[:, j].sum() >= 6]))

                # 4. POMA-Laplace Closed-Form Pretrain-Anchored Woodbury + Inverse-Gamma Posterior (`update_mean=True, calibrate_scale=True`)
                t_s = time.perf_counter()
                m_lap = _make_pretrained_mvn()
                tau_k = 6.0 if n_tr <= 8 else (4.0 if n_tr <= 16 else 2.5)
                lap_cf = PretrainAnchoredLaplaceHead(m_lap.cont_head, prior_precision=tau_k, epistemic_rank=24)
                lap_cf.snapshot_pretrained_prior()
                lap_cf.fit_laplace(h_tr, y_tr_t, m_tr_t, prior_precision=tau_k, update_mean=True, calibrate_scale=True, ref_readouts=h_te[:16])
                ms_lap = (time.perf_counter() - t_s) * 1000.0
                jn_lap, sn_lap, sp_lap = _eval_head_metrics(lap_cf, h_te)

                for m_key, (jv, sv, r_v, ms_v) in [
                    ("mle_head_ft", (jn_mle, sn_mle, sp_mle, ms_mle)),
                    ("l2_map_ft", (jn_map, sn_map, sp_map, ms_map)),
                    ("deep_ensemble_5x_ft", (jn_ens, sn_ens, sp_ens, ms_ens)),
                    ("poma_laplace_closed_form", (jn_lap, sn_lap, sp_lap, ms_lap)),
                ]:
                    acc[m_key]["joint_nll"].append(jv)
                    acc[m_key]["schur_nll"].append(sv)
                    acc[m_key]["spearman"].append(r_v)
                    acc[m_key]["adapt_ms"].append(ms_v)

            for m_key in c_res:
                c_res[m_key][f"k_{k_s}"] = {}
                for mk, v_l in acc[m_key].items():
                    mn, se = _mean_se(v_l)
                    c_res[m_key][f"k_{k_s}"][mk] = mn
                    c_res[m_key][f"k_{k_s}"][f"{mk}_se"] = se

        out_b[c_name] = c_res
        print(
            f"[Exp B: {c_name} Few-Shot Laplace] "
            f"k=4 J-NLL: MLE={c_res['mle_head_ft']['k_4']['joint_nll']:.3f}, "
            f"MAP={c_res['l2_map_ft']['k_4']['joint_nll']:.3f}, "
            f"5x-Ens={c_res['deep_ensemble_5x_ft']['k_4']['joint_nll']:.3f}, "
            f"POMA-Laplace={c_res['poma_laplace_closed_form']['k_4']['joint_nll']:.3f} "
            f"(rho={c_res['poma_laplace_closed_form']['k_4']['spearman']:.3f}, {c_res['poma_laplace_closed_form']['k_4']['adapt_ms']:.1f}ms)",
            flush=True,
        )

    return out_b


# ==============================================================================
# 3. EXP C: Epistemic Thompson Sampling vs. Aleatoric-Conflated Acquisition
# ==============================================================================


def run_exp_c1_active_antibody_triage_thompson(seeds: list[int] = [1, 2, 3, 4, 5]) -> dict[str, Any]:
    """5-Round Active Antibody Triage (`k = 8 -> 22 -> 36 -> 50 -> 64`) on `GDPa1` and `AIntibody`
    testing Epistemic Thompson Sampling vs. Aleatoric-Conflated UCB, Greedy Mean, Random, and 5x Deep Ensemble."""
    t0 = time.time()
    bank = np.load(EMBEDDINGS_DIR / "antibody_scaled_multitoken_3d_distilled_v2.npz", allow_pickle=True)
    ab_prm_npz = np.load(EMBEDDINGS_DIR / "antibody_prompt_embeddings.npz", allow_pickle=True)
    gd_props = [str(x) for x in ab_prm_npz["gdpa1_props"]]
    gdpa1_df = pd.read_csv(PROCESSED_DATA_DIR / "antibodies" / "gdpa1_curated.csv")
    gd_raw = gdpa1_df[gd_props].to_numpy(dtype=np.float64)

    spec06 = importlib.util.spec_from_file_location("m06", str(REPO_ROOT / "scripts" / "06_pretrain_and_finetune_antibodies.py"))
    assert spec06 is not None and spec06.loader is not None
    m06 = importlib.util.module_from_spec(spec06)
    spec06.loader.exec_module(m06)
    prm_mean, prm_pcs = m06.fit_abtt_prompt_operator(bank["pt_qwen_raw"], n_remove=2)
    gd_qwen = torch.tensor(m06.apply_abtt_prompt_operator(ab_prm_npz["gdpa1_qwen"], prm_mean, prm_pcs), dtype=torch.float32)
    gd_toks = torch.tensor(bank["gdpa1_toks"].astype(np.float32))
    pt_sd = torch.load(EMBEDDINGS_DIR / "ab_scaled_pretrained_poma_lowrank_mvn_v2.pt", map_location="cpu", weights_only=True)

    # Precompute frozen readouts on GDPa1 (246 mAbs x 13 clinical assays)
    base_m = POMAModel(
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
    base_m.load_state_dict(pt_sd, strict=True)
    base_m.contextualizer.bio_std.fit_tensor(gd_toks, freeze=True)
    base_m.eval()
    with torch.no_grad():
        h_gd = base_m.encode_multiproperty_readout(gd_toks, gd_qwen)  # (246, 13, 256)

    gd_norm, _ = m06._build_canonical_eval_targets(gd_raw)
    gd_obs = np.isfinite(gd_raw)
    # Composite clinical developability utility on GDPa1 (higher = cleaner HIC, SMAC, AC-SINS, higher Titer & Tm)
    # Orient signs so higher is more developable across key columns
    gd_signs = np.array([+1.0 if ("Tm" in p or "Titer" in p) else -1.0 for p in gd_props], dtype=np.float64)
    gd_oriented = np.where(gd_obs, gd_norm * gd_signs[None, :], 0.0)
    gd_true_score = gd_oriented.sum(axis=1) / np.maximum(gd_obs.sum(axis=1), 1)
    top_10pct_gd = set(np.argsort(-gd_true_score)[: max(1, int(0.10 * len(gd_true_score)))].tolist())

    # Also load `AIntibody` Dataset 3 (686 RBD mAbs x 10 continuous assays; co-optimal lead = pKd <= 1 nM & 0 flags)
    ain_d3 = curate_aintibody_multimodal()["d3_multimodal"]
    ain_raw = ain_d3[AINTIBODY_CONT_COLS].to_numpy(dtype=np.float64)
    ain_obs = np.isfinite(ain_raw)
    ain_norm = np.zeros_like(ain_raw, dtype=np.float32)
    for j in range(10):
        v = ain_raw[ain_obs[:, j], j]
        ain_norm[:, j] = np.where(ain_obs[:, j], (ain_raw[:, j] - v.mean()) / max(float(v.std()), 1e-5), 0.0).astype(np.float32)
    d3_npz = np.load(EMBEDDINGS_DIR / "aintibody_d3_ablang2.npz", allow_pickle=True)
    ain_prm = np.load(EMBEDDINGS_DIR / "aintibody_prompt_embeddings.npz", allow_pickle=True)["prompt_vecs"][:10].astype(np.float32)

    # Build multi-token `(686, 4, 480)` AIntibody representation and pretrain/encode via POMAModel
    emb1920 = d3_npz["emb_1920"].astype(np.float32).reshape(len(ain_d3), 4, 480)
    ain_toks_t = torch.tensor(emb1920, dtype=torch.float32)
    ain_prm_t = torch.tensor(ain_prm, dtype=torch.float32)
    torch.manual_seed(2026)
    ain_mod = POMAModel(
        bio_dim=480,
        prompt_dim=ain_prm_t.shape[-1],
        hidden_dim=192,
        continuous_family="low_rank_mvn",
        covariance_rank=6,
        use_cross_assay_attn=True,
        dropout=0.12,
    )
    ain_mod.contextualizer.bio_std.fit_tensor(ain_toks_t, freeze=True)
    ain_mod.contextualizer.prompt_std.fit_tensor(ain_prm_t, freeze=True)
    # Unsupervised/distilled biophysical pre-alignment on sequence hydropathy/charge only (zero label leakage!)
    vhs = ain_d3["vh_clean"].astype(str).tolist()
    vls = ain_d3["vl_clean"].astype(str).tolist()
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
            for i, (h, l) in enumerate(zip(vhs, vls))
        ],
        dtype=np.float32,
    )
    seq_prior_y = (seq_prior_y - seq_prior_y.mean(0, keepdims=True)) / np.maximum(seq_prior_y.std(0, keepdims=True), 1e-4)
    opt_pre_ain = torch.optim.AdamW(ain_mod.parameters(), lr=1.2e-3, weight_decay=2e-3)
    ain_mod.train()
    for _ in range(45):
        opt_pre_ain.zero_grad()
        hm = ain_mod.encode_multiproperty_readout(ain_toks_t, ain_prm_t)
        lp = ain_mod.cont_head.log_prob_masked(hm, torch.tensor(seq_prior_y), normalize_by_count=True)
        loss = generalized_masked_coordinate_loss(lp)
        loss.backward()
        opt_pre_ain.step()
    ain_mod.eval()
    with torch.no_grad():
        h_ain = ain_mod.encode_multiproperty_readout(ain_toks_t, ain_prm_t)  # (686, 10, 192)

    co_opt_mask = ain_d3["co_optimal_sub1nM"].fillna(False).to_numpy(dtype=bool)
    top_leads_ain = set(np.where(co_opt_mask)[0].tolist())

    strategies = [
        "random",
        "greedy_mean",
        "aleatoric_conflated_ucb",
        "deep_ensemble_5x_ei",
        "poma_laplace_thompson",
    ]

    def _run_triage_benchmark(
        h_all: torch.Tensor,
        y_oriented: np.ndarray,
        obs_b: np.ndarray,
        base_head_template: nn.Module,
        top_set: set[int],
        budgets: list[int],
        active_cols: list[int],
    ) -> dict[str, Any]:
        n_pool, k_dim, _ = h_all.shape
        y_t = torch.tensor(y_oriented, dtype=torch.float32)
        m_t = torch.tensor(obs_b, dtype=torch.bool)
        lower_box = torch.full((n_pool, k_dim), 0.15, dtype=torch.float32)
        upper_box = torch.full((n_pool, k_dim), 8.00, dtype=torch.float32)
        act_mask = torch.zeros((n_pool, k_dim), dtype=torch.bool)
        for ac in active_cols:
            act_mask[:, ac] = True

        recalls: dict[str, list[list[float]]] = {st: [] for st in strategies}
        best_utilities: dict[str, list[list[float]]] = {st: [] for st in strategies}
        true_u = y_oriented.sum(axis=1) / np.maximum(obs_b.sum(axis=1), 1)

        for sd in seeds:
            rng_init = np.random.default_rng(700 + sd)
            init_queried = rng_init.choice(n_pool, size=budgets[0], replace=False).tolist()

            for st_name in strategies:
                queried = list(init_queried)
                rng_st = np.random.default_rng(1700 + sd + len(st_name))
                gen_ts = torch.Generator().manual_seed(2700 + sd)
                r_curve = [len(set(queried) & top_set) / max(len(top_set), 1)]
                u_curve = [float(np.max(true_u[queried]))]

                for next_b in budgets[1:]:
                    n_add = next_b - len(queried)
                    rem = [i for i in range(n_pool) if i not in set(queried)]
                    q_idx = torch.tensor(queried, dtype=torch.long)

                    if st_name == "random":
                        picked = rng_st.choice(rem, size=n_add, replace=False).tolist()
                    elif st_name in ("greedy_mean", "aleatoric_conflated_ucb"):
                        import copy

                        hd = copy.deepcopy(base_head_template)
                        opt_h = torch.optim.AdamW(hd.parameters(), lr=2.0e-3, weight_decay=1e-2)
                        hd.train()
                        for _ in range(35):
                            opt_h.zero_grad()
                            lp = hd.log_prob_masked(h_all[q_idx], y_t[q_idx], m_t[q_idx], normalize_by_count=True)
                            (-lp.mean()).backward()
                            opt_h.step()
                        hd.eval()
                        with torch.no_grad():
                            mu_r, dv_r, u_r = hd(h_all[rem])
                            ale_std_r = torch.sqrt(dv_r + u_r.pow(2).sum(-1))
                            if st_name == "greedy_mean":
                                acq = mu_r.mean(dim=-1).numpy()
                            else:
                                # Conflates irreducible assay noise `ale_std_r` with exploration bonus!
                                acq = (mu_r + 1.50 * ale_std_r).mean(dim=-1).numpy()
                        order = np.argsort(-acq)[:n_add]
                        picked = [rem[i] for i in order]
                    elif st_name == "deep_ensemble_5x_ei":
                        import copy

                        ens_mus = []
                        for e_i in range(5):
                            torch.manual_seed(5000 + sd * 10 + e_i + len(queried))
                            hd_e = copy.deepcopy(base_head_template)
                            with torch.no_grad():
                                hd_e.net[3].weight.add_(0.04 * torch.randn_like(hd_e.net[3].weight))
                            opt_e = torch.optim.AdamW(hd_e.parameters(), lr=2.0e-3, weight_decay=1e-2)
                            hd_e.train()
                            for _ in range(35):
                                opt_e.zero_grad()
                                lp = hd_e.log_prob_masked(h_all[q_idx], y_t[q_idx], m_t[q_idx], normalize_by_count=True)
                                (-lp.mean()).backward()
                                opt_e.step()
                            hd_e.eval()
                            with torch.no_grad():
                                mu_e, _, _ = hd_e(h_all[rem])
                                ens_mus.append(mu_e.mean(dim=-1))
                        st_m = torch.stack(ens_mus, dim=0)
                        m_pred = st_m.mean(dim=0)
                        s_epi = torch.clamp(st_m.std(dim=0), min=1e-4)
                        best_so_far = float(y_t[q_idx].mean(dim=-1).max().item())
                        z_ei = (m_pred - best_so_far) / s_epi
                        ei = (m_pred - best_so_far) * 0.5 * (1.0 + torch.erf(z_ei / math.sqrt(2.0))) + s_epi * torch.exp(-0.5 * z_ei.pow(2)) / math.sqrt(2.0 * math.pi)
                        order = np.argsort(-ei.numpy())[:n_add]
                        picked = [rem[i] for i in order]
                    else:
                        # `poma_laplace_thompson`: Closed-form Pretrain-Anchored Laplace + Batch-Diversified Thompson Sampling!
                        import copy

                        hd_l = copy.deepcopy(base_head_template)
                        tau_dyn = max(0.40, 3.5 / math.sqrt(max(len(q_idx), 4) / 4.0))
                        lap_t = PretrainAnchoredLaplaceHead(hd_l, prior_precision=tau_dyn, epistemic_rank=24)
                        lap_t.snapshot_pretrained_prior()
                        lap_t.fit_laplace(h_all[q_idx], y_t[q_idx], m_t[q_idx], prior_precision=tau_dyn, update_mean=True, calibrate_scale=True, ref_readouts=h_all[:16])
                        # Draw one epistemic function `w^{(s)} ~ N(w_post, Sigma_W)` per batch slot (Batch Thompson Sampling!)
                        # while penalizing irreducible aleatoric assay variance via `log_region_prob(..., thompson_sample=True)`
                        picked = []
                        rem_set = list(rem)
                        with torch.no_grad():
                            for _ in range(n_add):
                                rem_t = torch.tensor(rem_set, dtype=torch.long)
                                lp_ts = lap_t.log_region_prob(
                                    h_all[rem_t],
                                    lower_box[: len(rem_set)],
                                    upper_box[: len(rem_set)],
                                    active_mask=act_mask[: len(rem_set)],
                                    num_samples=64,
                                    thompson_sample=True,
                                    generator=gen_ts,
                                )
                                best_local = int(torch.argmax(lp_ts).item())
                                chosen_mol = rem_set.pop(best_local)
                                picked.append(chosen_mol)

                    queried.extend(picked)
                    r_curve.append(len(set(queried) & top_set) / max(len(top_set), 1))
                    u_curve.append(float(np.max(true_u[queried])))

                recalls[st_name].append(r_curve)
                best_utilities[st_name].append(u_curve)

        res_c: dict[str, Any] = {"budgets": budgets, "strategies": {}}
        for st_name in strategies:
            rc_mat = np.asarray(recalls[st_name], dtype=np.float64)
            ut_mat = np.asarray(best_utilities[st_name], dtype=np.float64)
            res_c["strategies"][st_name] = {
                "recall_curve": [float(x) for x in rc_mat.mean(axis=0)],
                "recall_curve_se": [float(x) for x in rc_mat.std(axis=0, ddof=1) / math.sqrt(len(seeds))],
                "final_recall": float(rc_mat[:, -1].mean()),
                "final_recall_se": float(rc_mat[:, -1].std(ddof=1) / math.sqrt(len(seeds))),
                "auc_recall": float(np.mean(rc_mat.mean(axis=0))),
                "final_best_utility": float(ut_mat[:, -1].mean()),
            }
        return res_c

    gd_budgets = [8, 22, 36, 50, 64]
    ain_budgets = [8, 22, 36, 50, 64]
    res_gd_triage = _run_triage_benchmark(h_gd, gd_oriented.astype(np.float32), gd_obs, base_m.cont_head, top_10pct_gd, gd_budgets, [0, 1, 2, 3, 4])
    res_ain_triage = _run_triage_benchmark(h_ain, ain_norm, ain_obs, ain_mod.cont_head, top_leads_ain, ain_budgets, [0, 1, 5, 6, 9])

    print(
        f"[Exp C1: Active Triage in {time.time()-t0:.1f}s] "
        f"GDPa1 Recall@64: Ale-UCB={res_gd_triage['strategies']['aleatoric_conflated_ucb']['final_recall']*100:.1f}%, "
        f"5x-Ens={res_gd_triage['strategies']['deep_ensemble_5x_ei']['final_recall']*100:.1f}%, "
        f"POMA-Laplace-TS={res_gd_triage['strategies']['poma_laplace_thompson']['final_recall']*100:.1f}% | "
        f"AIntibody Co-Opt Recall@64: Ale-UCB={res_ain_triage['strategies']['aleatoric_conflated_ucb']['final_recall']*100:.1f}%, "
        f"5x-Ens={res_ain_triage['strategies']['deep_ensemble_5x_ei']['final_recall']*100:.1f}%, "
        f"POMA-Laplace-TS={res_ain_triage['strategies']['poma_laplace_thompson']['final_recall']*100:.1f}%",
        flush=True,
    )
    return {"GDPa1": res_gd_triage, "AIntibody": res_ain_triage}


PMO_8_TASKS = [
    "qed",
    "celecoxib_rediscovery",
    "thiothixene_rediscovery",
    "albuterol_similarity",
    "osimertinib_mpo",
    "fexofenadine_mpo",
    "amlodipine_mpo",
    "ranolazine_mpo",
]


def run_pmo_tasks_lightweight_sequential(
    ckpt_dir: Path,
    seeds: list[int] = [42, 43, 44],
    budget: int = 900,
) -> dict[str, Any]:
    """Run all 8 PMO tasks sequentially in a single process sharing ONE `PMOOracleSuite` (`RSS < 2.2 GB`),
    saving each task checkpoint immediately to disk."""
    import selfies as sf
    from poma.data.pmo_oracles import PMOBudgetEvaluator, PMOOracleSuite
    from poma.models.heads import GaussianDensityHead

    spec11 = importlib.util.spec_from_file_location("s11", REPO_ROOT / "scripts" / "11_run_icml_distributions_active_pmo_zinb.py")
    assert spec11 is not None and spec11.loader is not None
    s11 = importlib.util.module_from_spec(spec11)
    spec11.loader.exec_module(s11)

    acq_modes = ["greedy_mean", "aleatoric_conflated_ucb", "deep_ensemble_5x_ucb", "poma_laplace_thompson"]
    missing_tasks = [tk for tk in PMO_8_TASKS if not (ckpt_dir / f"pmo_{tk}.json").exists()]

    if missing_tasks:
        suite = PMOOracleSuite()
        z_npz = np.load(EMBEDDINGS_DIR / "pmo_zinc_20000_fresh_features.npz", allow_pickle=True)
        smis_arr = z_npz["smiles"][:8000]
        feats_arr = z_npz["features"][:8000]
        zinc_pool = [str(s) for s in smis_arr]
        base_feat_map: dict[str, np.ndarray] = {str(s): feats_arr[i] for i, s in enumerate(smis_arr)}
        del z_npz, smis_arr, feats_arr
        gc.collect()
        alphabet = list(sf.get_semantic_robust_alphabet())
        print(f"[Exp C2] Initialized shared PMO suite for {len(missing_tasks)} tasks (RSS={_rss_mb():.0f} MB)", flush=True)

        def _auc_top10_curve(history_scores: list[float], max_calls: int) -> tuple[float, float]:
            running: list[float] = []
            auc_sum = 0.0
            for idx_c in range(max_calls):
                sc = history_scores[idx_c] if idx_c < len(history_scores) else (running[0] if running else 0.0)
                running.append(sc)
                if len(running) > 10:
                    running.sort(reverse=True)
                    del running[10:]
                auc_sum += float(np.mean(sorted(running, reverse=True)[:10]))
            top10_final = float(np.mean(sorted(history_scores[:max_calls], reverse=True)[:10]))
            return auc_sum / max_calls, top10_final

        for tk in missing_tasks:
            t_tk = time.time()
            feat_cache: dict[str, np.ndarray] = dict(base_feat_map)
            per_mode_auc, per_mode_t10, per_mode_scaf, per_mode_ms = (
                {m: [] for m in acq_modes},
                {m: [] for m in acq_modes},
                {m: [] for m in acq_modes},
                {m: [] for m in acq_modes},
            )

            for sd in seeds:
                rng_init = np.random.default_rng(sd + 100)
                init_smis = rng_init.choice(zinc_pool, size=120, replace=False).tolist()
                ev_init = PMOBudgetEvaluator(suite, tk, budget=200, top_k=10)
                init_scores = [float(x) for x in ev_init.evaluate_batch(init_smis)]

                for mode in acq_modes:
                    evaluator = PMOBudgetEvaluator(suite, tk, budget=budget + 100, top_k=10)
                    rng_py = random.Random(sd * 31 + len(mode))
                    gen_torch = torch.Generator().manual_seed(sd * 97 + len(mode))
                    visited: dict[str, float] = {s: sc for s, sc in zip(init_smis, init_scores)}
                    hist_smis = list(init_smis)
                    hist_scores = list(init_scores)
                    surr_ms_total = 0.0

                    while len(hist_scores) < budget:
                        top_idx = np.argsort(-np.asarray(hist_scores))[:60]
                        p_smis = [hist_smis[i] for i in top_idx]
                        p_scs = [hist_scores[i] for i in top_idx]

                        cand_raw = s11.propose_graph_ga_offspring(p_smis, p_scs, alphabet, 130, rng_py)
                        cands = []
                        for cs in cand_raw:
                            if cs not in visited and cs not in cands:
                                cands.append(cs)
                        if len(cands) < 40:
                            extra = [s for s in rng_py.sample(zinc_pool, 120) if s not in visited]
                            cands.extend(extra[:60])
                        if not cands:
                            break

                        n_select = min(80, budget - len(hist_scores), len(cands))
                        t_s0 = time.perf_counter()

                        X_obs = s11._compute_mol_features(hist_smis[-450:], feat_cache)
                        y_obs = np.asarray(hist_scores[-450:], dtype=np.float32)
                        y_mean, y_std = float(y_obs.mean()), max(float(y_obs.std()), 0.05)
                        y_norm = ((y_obs - y_mean) / y_std).astype(np.float32)
                        X_cand = s11._compute_mol_features(cands, feat_cache)

                        xm = X_obs.mean(0, keepdims=True)
                        xs = np.maximum(X_obs.std(0, keepdims=True), 1e-3)
                        Xo_t = torch.tensor(np.clip((X_obs - xm) / xs, -5.0, 5.0), dtype=torch.float32)
                        Xc_t = torch.tensor(np.clip((X_cand - xm) / xs, -5.0, 5.0), dtype=torch.float32)
                        yo_t = torch.tensor(y_norm, dtype=torch.float32)

                        def _fit_surr(s_seed: int) -> nn.ModuleList:
                            torch.manual_seed(s_seed)
                            proj = nn.Linear(Xo_t.shape[1], 128)
                            gh = GaussianDensityHead(hidden_dim=128, min_var=0.03, max_var=10.0)
                            net_s = nn.ModuleList([proj, gh])
                            opt_s = torch.optim.AdamW(net_s.parameters(), lr=3.0e-3, weight_decay=1e-2)
                            net_s.train()
                            for _ in range(18):
                                opt_s.zero_grad()
                                ho = proj(Xo_t)
                                lp = gh.log_prob(ho, yo_t)
                                (-lp.mean()).backward()
                                opt_s.step()
                            net_s.eval()
                            return net_s

                        if mode in ("greedy_mean", "aleatoric_conflated_ucb"):
                            net_0 = _fit_surr(sd + len(hist_scores))
                            with torch.no_grad():
                                mu_c, var_c = net_0[1](net_0[0](Xc_t))
                                acq = mu_c.numpy() if mode == "greedy_mean" else (mu_c + 1.25 * torch.sqrt(var_c)).numpy()
                            chosen_idx = np.argsort(-acq)[:n_select].tolist()
                        elif mode == "deep_ensemble_5x_ucb":
                            mus_5 = []
                            for e_i in range(5):
                                net_e = _fit_surr(sd + len(hist_scores) + 101 * e_i)
                                with torch.no_grad():
                                    mc, _ = net_e[1](net_e[0](Xc_t))
                                    mus_5.append(mc)
                            st_5 = torch.stack(mus_5, dim=0)
                            acq = (st_5.mean(0) + 1.25 * st_5.std(0)).numpy()
                            chosen_idx = np.argsort(-acq)[:n_select].tolist()
                        else:
                            net_l = _fit_surr(sd + len(hist_scores))
                            with torch.no_grad():
                                ho_l = net_l[0](Xo_t)
                                hc_l = net_l[0](Xc_t)
                            lap_s = PretrainAnchoredLaplaceHead(net_l[1], prior_precision=1.2, epistemic_rank=24)  # type: ignore[arg-type]
                            lap_s.fit_laplace(ho_l, yo_t, prior_precision=1.2, update_mean=False)
                            with torch.no_grad():
                                dec_c = lap_s.decompose_uncertainty(hc_l)
                                rem_local = list(range(len(cands)))
                                chosen_idx = []
                                for _ in range(n_select):
                                    zeta = torch.randn((lap_s.chol_w.shape[1],), generator=gen_torch)
                                    ts_scores = (
                                        dec_c["mu"][rem_local]
                                        + torch.matmul(dec_c["u_epi"][rem_local], zeta)
                                        - 0.15 * torch.sqrt(dec_c["aleatoric_var"][rem_local])
                                    )
                                    best_l = int(torch.argmax(ts_scores).item())
                                    chosen_idx.append(rem_local.pop(best_l))

                        surr_ms_total += (time.perf_counter() - t_s0) * 1000.0
                        sel_smis = [cands[i] for i in chosen_idx]
                        sel_scs = [float(x) for x in evaluator.evaluate_batch(sel_smis)]
                        for s_m, sc_m in zip(sel_smis, sel_scs):
                            visited[s_m] = sc_m
                            hist_smis.append(s_m)
                            hist_scores.append(sc_m)

                    auc10, top10 = _auc_top10_curve(hist_scores, budget)
                    thresh_80 = float(np.percentile(hist_scores[:budget], 80.0))
                    scaff_set = set()
                    for s_m, sc_m in zip(hist_smis[:budget], hist_scores[:budget]):
                        if sc_m >= thresh_80:
                            m_obj = Chem.MolFromSmiles(s_m)
                            if m_obj is not None:
                                scaff_set.add(MurckoScaffold.MurckoScaffoldSmiles(mol=m_obj))

                    per_mode_auc[mode].append(auc10)
                    per_mode_t10[mode].append(top10)
                    per_mode_scaf[mode].append(float(len(scaff_set)))
                    per_mode_ms[mode].append(surr_ms_total)

            tk_out: dict[str, Any] = {}
            for mode in acq_modes:
                a_m, a_se = _mean_se(per_mode_auc[mode])
                t_m, t_se = _mean_se(per_mode_t10[mode])
                sc_m, _ = _mean_se(per_mode_scaf[mode])
                ms_m, _ = _mean_se(per_mode_ms[mode])
                tk_out[mode] = {
                    "auc_top10": a_m,
                    "auc_top10_se": a_se,
                    "top10": t_m,
                    "top10_se": t_se,
                    "distinct_high_scoring_scaffolds": sc_m,
                    "surrogate_ms": ms_m,
                }
            (ckpt_dir / f"pmo_{tk}.json").write_text(json.dumps(tk_out, indent=2), encoding="utf-8")
            del feat_cache
            gc.collect()
            print(
                f"  [PMO {tk:22s} in {time.time()-t_tk:.1f}s | RSS={_rss_mb():.0f} MB] "
                f"AUC-10: Greedy={tk_out['greedy_mean']['auc_top10']:.3f}, "
                f"Ale-UCB={tk_out['aleatoric_conflated_ucb']['auc_top10']:.3f}, "
                f"5x-Ens={tk_out['deep_ensemble_5x_ucb']['auc_top10']:.3f}, "
                f"Laplace-TS={tk_out['poma_laplace_thompson']['auc_top10']:.3f}",
                flush=True,
            )
        del suite, base_feat_map
        gc.collect()

    task_results = {tk: json.loads((ckpt_dir / f"pmo_{tk}.json").read_text(encoding="utf-8")) for tk in PMO_8_TASKS}
    exp_c2: dict[str, Any] = {"budget_calls": budget, "tasks": PMO_8_TASKS, "per_task": task_results, "aggregate_8_tasks": {}}
    for mode in acq_modes:
        exp_c2["aggregate_8_tasks"][mode] = {
            "mean_auc_top10": float(np.mean([task_results[tk][mode]["auc_top10"] for tk in PMO_8_TASKS])),
            "sum_auc_top10": float(np.sum([task_results[tk][mode]["auc_top10"] for tk in PMO_8_TASKS])),
            "mean_top10": float(np.mean([task_results[tk][mode]["top10"] for tk in PMO_8_TASKS])),
            "mean_distinct_scaffolds": float(np.mean([task_results[tk][mode]["distinct_high_scoring_scaffolds"] for tk in PMO_8_TASKS])),
            "mean_surrogate_ms": float(np.mean([task_results[tk][mode]["surrogate_ms"] for tk in PMO_8_TASKS])),
        }
    print(
        f"[Exp C2: PMO 8-Task Epistemic Thompson] "
        f"Mean AUC-10: Greedy={exp_c2['aggregate_8_tasks']['greedy_mean']['mean_auc_top10']:.3f}, "
        f"Ale-UCB={exp_c2['aggregate_8_tasks']['aleatoric_conflated_ucb']['mean_auc_top10']:.3f}, "
        f"5x-Ens={exp_c2['aggregate_8_tasks']['deep_ensemble_5x_ucb']['mean_auc_top10']:.3f}, "
        f"POMA-Laplace-TS={exp_c2['aggregate_8_tasks']['poma_laplace_thompson']['mean_auc_top10']:.3f}",
        flush=True,
    )
    return exp_c2


def main() -> None:
    t_all = time.time()
    ckpt_dir = Path(
        os.environ.get("POMA_BAYESIAN_CKPT_DIR", str(REPO_ROOT / "checkpoints" / "bayesian_laplace"))
    )
    ckpt_dir.mkdir(parents=True, exist_ok=True)
    print(f"Running strictly single-process low-memory POMA-Laplace suite (initial RSS={_rss_mb():.0f} MB)...", flush=True)

    if (ckpt_dir / "exp_a1.json").exists():
        exp_a1 = json.loads((ckpt_dir / "exp_a1.json").read_text(encoding="utf-8"))
        print("[Loaded cached exp_a1.json]", flush=True)
    else:
        exp_a1 = run_exp_a1_admet_ood_scaffold_laplace()
        (ckpt_dir / "exp_a1.json").write_text(json.dumps(exp_a1, indent=2), encoding="utf-8")
        gc.collect()

    if (ckpt_dir / "exp_b.json").exists():
        exp_b = json.loads((ckpt_dir / "exp_b.json").read_text(encoding="utf-8"))
        print("[Loaded cached exp_b.json]", flush=True)
    else:
        exp_b = run_exp_b_pretrain_anchored_fewshot_adaptation()
        (ckpt_dir / "exp_b.json").write_text(json.dumps(exp_b, indent=2), encoding="utf-8")
        gc.collect()

    if (ckpt_dir / "exp_c1.json").exists():
        exp_c1 = json.loads((ckpt_dir / "exp_c1.json").read_text(encoding="utf-8"))
        print("[Loaded cached exp_c1.json]", flush=True)
    else:
        exp_c1 = run_exp_c1_active_antibody_triage_thompson()
        (ckpt_dir / "exp_c1.json").write_text(json.dumps(exp_c1, indent=2), encoding="utf-8")
        gc.collect()

    if (ckpt_dir / "exp_a2.json").exists():
        exp_a2 = json.loads((ckpt_dir / "exp_a2.json").read_text(encoding="utf-8"))
        print("[Loaded cached exp_a2.json]", flush=True)
    else:
        exp_a2 = run_exp_a2_abrank_unseen_antigen_differential_laplace()
        (ckpt_dir / "exp_a2.json").write_text(json.dumps(exp_a2, indent=2), encoding="utf-8")
        gc.collect()

    exp_c2 = run_pmo_tasks_lightweight_sequential(ckpt_dir, seeds=[42, 43, 44], budget=900)

    out = {
        "exp_a_ood_and_abrank_differential_laplace": {
            "admet_scaffold_ood": exp_a1,
            "abrank_unseen_antigen_differential": exp_a2,
        },
        "exp_b_pretrain_anchored_fewshot_adaptation": exp_b,
        "exp_c_epistemic_thompson_active_triage_and_pmo": {
            "active_antibody_triage": exp_c1,
            "pmo_molecular_optimization": exp_c2,
        },
        "elapsed_sec": float(time.time() - t_all),
    }
    out_path = RESULTS_DIR / "bayesian_laplace_epistemic.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved all POMA-Laplace Bayesian results to {out_path} in {time.time()-t_all:.1f}s!")


if __name__ == "__main__":
    main()
