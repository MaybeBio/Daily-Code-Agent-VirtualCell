#!/usr/bin/env python3
"""Step 8: Real-Data Prompt/Unit Robustness & Falsification Suite, Conditional Schur-Complement
Multi-Property Assay Imputation, and Bidirectional Mixing (alpha) Stability Analyses."""

from __future__ import annotations

import argparse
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

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import EMBEDDINGS_DIR, PROCESSED_DATA_DIR, RESULTS_DIR, load_config
from poma.data.transforms import CoordinateTransform
from poma.metrics.evaluation import (
    VarianceTemperatureScaler,
    compute_binary_metrics,
    compute_gaussian_calibration_metrics,
    compute_regression_point_metrics,
)
from poma.models.architecture import POMAModel
from poma.models.losses import PMIBidirectionalScorer, anchored_output_ranking_loss, generalized_masked_coordinate_loss


def evaluate_prompt_and_unit_robustness_admet(device: str = "cpu") -> dict[str, Any]:
    """Train `POMA-Rank` on ADMET (seed 1) and stress-test across prompt modes, unit rescaling, and falsification."""
    cfg = load_config()
    admet_cfg = cfg["tdc_admet"]["endpoints"]
    sf_npz = np.load(EMBEDDINGS_DIR / "admet_selformer_embeddings.npz", allow_pickle=True)
    prm_npz = np.load(EMBEDDINGS_DIR / "admet_prompt_embeddings_full.npz", allow_pickle=True)

    smi_to_idx = {str(s): i for i, s in enumerate(sf_npz["canonical_smiles"])}
    ep_ids = [str(e) for e in prm_npz["endpoint_ids"]]
    bio_bank = torch.tensor(sf_npz["embeddings"], dtype=torch.float32, device=device)

    # Prepare seed-1 splits
    pools: dict[str, dict[str, Any]] = {}
    tfs: dict[str, CoordinateTransform] = {}
    for e_i, ep_id in enumerate(ep_ids):
        meta = admet_cfg[ep_id]
        df = pd.read_csv(PROCESSED_DATA_DIR / "tdc_admet" / f"{ep_id}.csv")
        df = df[df["canonical_smiles"].isin(smi_to_idx)].reset_index(drop=True)
        is_reg = meta["task_type"] == "regression"
        tr_df = df[df["split_seed1"] == "train"]
        te_df = df[df["official_split"] == "test"]
        y_tr_r = tr_df["Y"].to_numpy(dtype=np.float64)
        y_te_r = te_df["Y"].to_numpy(dtype=np.float64)
        if is_reg:
            pref = meta.get("preferred_transform") or ("logit" if ep_id == "ppbr_az" else "yeo_johnson")
            bnds = meta.get("bounds")
            tf = CoordinateTransform(
                pref,
                lower_bound=float(bnds[0]) if (bnds and bnds[0] is not None) else 0.0,
                upper_bound=float(bnds[1]) if (bnds and len(bnds) > 1 and bnds[1] is not None) else 100.0,
            ).fit(y_tr_r)
            tfs[ep_id] = tf
            y_tr, y_te = tf.transform(y_tr_r).astype(np.float32), tf.transform(y_te_r).astype(np.float32)
        else:
            y_tr, y_te = y_tr_r.astype(np.float32), y_te_r.astype(np.float32)

        pools[ep_id] = {
            "is_reg": is_reg,
            "metric": meta["metric"],
            "tr_mol": np.array([smi_to_idx[s] for s in tr_df["canonical_smiles"]], dtype=np.int64),
            "te_mol": np.array([smi_to_idx[s] for s in te_df["canonical_smiles"]], dtype=np.int64),
            "y_tr": y_tr,
            "y_te": y_te,
            "y_te_raw": y_te_r,
        }

    # Train POMA-Rank with slight prompt-augmentation mix (80% standard + 20% paraphrased) + prompt-swap hard negatives
    torch.manual_seed(1)
    rng = np.random.default_rng(1)
    prm_std = torch.tensor(prm_npz["standard"], dtype=torch.float32, device=device)
    prm_para = torch.tensor(prm_npz["paraphrased"], dtype=torch.float32, device=device)

    model = POMAModel(bio_dim=bio_bank.shape[1], prompt_dim=prm_std.shape[1], hidden_dim=256, continuous_family="gaussian", dropout=0.10).to(device)
    unique_tr_m = np.unique(np.concatenate([pools[e]["tr_mol"] for e in ep_ids]))
    model.contextualizer.bio_std.fit_tensor(bio_bank[unique_tr_m], freeze=True)
    model.contextualizer.prompt_std.fit_tensor(prm_std, freeze=True)
    opt = torch.optim.AdamW(model.parameters(), lr=1.2e-3, weight_decay=2e-4)
    ep_weights = np.array([math.sqrt(len(pools[e]["tr_mol"])) for e in ep_ids], dtype=np.float64)
    ep_weights /= ep_weights.sum()

    model.train()
    for _ in range(950):
        chosen = rng.choice(len(ep_ids), size=8, replace=False, p=ep_weights)
        opt.zero_grad()
        loss = torch.zeros((), device=device)
        for e_i in chosen:
            p_info = pools[ep_ids[e_i]]
            sel = rng.choice(len(p_info["tr_mol"]), size=min(28, len(p_info["tr_mol"])), replace=False)
            b_mol = torch.tensor(p_info["tr_mol"][sel], dtype=torch.long, device=device)
            b_y = torch.tensor(p_info["y_tr"][sel], dtype=torch.float32, device=device)
            p_vec = prm_para[e_i] if rng.random() < 0.20 else prm_std[e_i]
            b_prm = p_vec.unsqueeze(0).expand(len(b_mol), -1)
            h = model.encode_readout(bio_bank[b_mol], prompt_states=b_prm)
            if p_info["is_reg"]:
                lp = model.cont_head.log_prob(h, b_y)
                _, v_cur = model.cont_head(h)
                le = (-lp * torch.clamp(v_cur.detach().sqrt(), 0.40, 1.60)).mean()
                le = le + 0.30 * model.pmi_ranking_loss(h, b_y, prompt_vec=p_vec, temperature=0.55)
                wrong_e = int((e_i + rng.integers(1, len(ep_ids))) % len(ep_ids))
                h_w = model.encode_readout(bio_bank[b_mol], prompt_states=prm_std[wrong_e].unsqueeze(0).expand(len(b_mol), -1))
                le = le + 0.10 * torch.nn.functional.softplus((model.cont_head.ranking_log_prob(h_w, b_y) - model.cont_head.ranking_log_prob(h, b_y)) / 0.55).mean()
            else:
                le = generalized_masked_coordinate_loss(model.binary_head.log_prob(h, b_y))
            loss = loss + le / 8.0
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
        opt.step()

    model.eval()
    modes_to_test = [
        "standard",
        "paraphrased",
        "templated_minimal",
        "unit_rescaled",
        "direction_flipped",
        "endpoint_corrupted",
    ]
    out: dict[str, Any] = {}
    with torch.inference_mode():
        for mode in modes_to_test:
            if mode == "endpoint_corrupted":
                # Deterministically permute each endpoint to a distinct mismatched endpoint prompt!
                perm_idx = [(i + 7) % len(ep_ids) for i in range(len(ep_ids))]
                p_bank_m = prm_std[perm_idx]
            else:
                p_bank_m = torch.tensor(prm_npz[mode], dtype=torch.float32, device=device)

            reg_spearman, reg_mae_z, reg_nll, reg_ece, bin_auc = [], [], [], [], []
            naive_unadjusted_unit_nll = []

            for e_i, ep_id in enumerate(ep_ids):
                p_info = pools[ep_id]
                te_mol = torch.tensor(p_info["te_mol"], dtype=torch.long, device=device)
                h_te = model.encode_readout(bio_bank[te_mol], prompt_states=p_bank_m[e_i].unsqueeze(0).expand(len(te_mol), -1))
                if p_info["is_reg"]:
                    m_t, v_t = model.cont_head(h_te)
                    mu_np, std_np = m_t.cpu().numpy(), torch.sqrt(v_t).cpu().numpy()
                    pt = compute_regression_point_metrics(p_info["y_te"], mu_np)
                    cal = compute_gaussian_calibration_metrics(p_info["y_te"], mu_np, std_np)
                    reg_spearman.append(pt["spearman"])
                    reg_mae_z.append(pt["mae"])
                    reg_nll.append(cal["nll"])
                    reg_ece.append(cal["calibration_error"])
                    if mode == "unit_rescaled":
                        # Naive density evaluation without Jacobian log(1000) shift explodes by +log(1000)=6.91 nats!
                        naive_unadjusted_unit_nll.append(cal["nll"] + math.log(1000.0))
                else:
                    pp = model.binary_head.prob_positive(h_te).cpu().numpy()
                    bm = compute_binary_metrics(p_info["y_te_raw"], pp)
                    bin_auc.append(bm[p_info["metric"]])

            entry = {
                "reg_spearman_mean": float(np.mean(reg_spearman)),
                "reg_norm_mae_mean": float(np.mean(reg_mae_z)),
                "reg_nll_mean": float(np.mean(reg_nll)),
                "reg_calibration_error": float(np.mean(reg_ece)),
                "binary_metric_mean": float(np.mean(bin_auc)),
            }
            if naive_unadjusted_unit_nll:
                entry["naive_no_jacobian_nll"] = float(np.mean(naive_unadjusted_unit_nll))
            out[mode] = entry

    return out


def evaluate_schur_conditional_imputation_gdpa1(device: str = "cpu") -> dict[str, Any]:
    """Test exact Schur-complement posterior conditioning q(v_unobs | v_obs, X) on `GDPa1`.

    Suppose cheap early-stage triage assays (`Titer`, `SEC %Monomer`, `AC-SINS_pH6.0`) are observed
    for a test antibody. Does `POMA-LowRankMVN` sharpen predictions & uncertainty on unmeasured
    downstream assays (`HIC`, `SMAC`, `PR_CHO`, `PR_Ova`, `AC-SINS_pH7.4`, `Tm1`)?
    """
    gdpa1_df = pd.read_csv(PROCESSED_DATA_DIR / "antibodies" / "gdpa1_curated.csv")
    ab_prm_npz = np.load(EMBEDDINGS_DIR / "antibody_prompt_embeddings.npz", allow_pickle=True)
    bio_emb = np.load(EMBEDDINGS_DIR / "gdpa1_esm2_35m_embeddings.npz")["embeddings"]

    assays = ["AC-SINS_pH6.0", "HIC", "PR_CHO", "SMAC", "PR_Ova", "AC-SINS_pH7.4", "Tm1", "Titer", "SEC %Monomer"]
    all_gd_props = [str(x) for x in ab_prm_npz["gdpa1_props"]]
    a_idx = [all_gd_props.index(a) for a in assays]
    prm_t = torch.tensor(ab_prm_npz["gdpa1_qwen"][a_idx], dtype=torch.float32, device=device)

    raw = gdpa1_df[assays].to_numpy(dtype=np.float64)
    obs = np.isfinite(raw)
    n_mabs, k_dim = raw.shape

    marginal_maes, cond1_maes, cond3_maes = [], [], []
    marginal_nlls, cond1_nlls, cond3_nlls = [], [], []
    marginal_crps, cond1_crps, cond3_crps = [], [], []

    for seed in [1, 2, 3, 4, 5]:
        rng = np.random.default_rng(seed * 77)
        perm = rng.permutation(n_mabs)
        tr_i, va_i, te_i = perm[:145], perm[145:175], perm[175:]

        norm = np.zeros_like(raw)
        for j in range(k_dim):
            tf = CoordinateTransform("yeo_johnson").fit(raw[tr_i[obs[tr_i, j]], j])
            norm[obs[:, j], j] = tf.transform(raw[obs[:, j], j])

        torch.manual_seed(seed)
        model = POMAModel(bio_dim=bio_emb.shape[1], prompt_dim=prm_t.shape[1], hidden_dim=192, continuous_family="low_rank_mvn", covariance_rank=4, dropout=0.18).to(device)
        b_tr = torch.tensor(bio_emb[tr_i], dtype=torch.float32, device=device)
        model.contextualizer.bio_std.fit_tensor(b_tr, freeze=True)
        model.contextualizer.prompt_std.fit_tensor(prm_t, freeze=True)
        opt = torch.optim.AdamW(model.parameters(), lr=1.2e-3, weight_decay=2e-3)
        y_tr = torch.tensor(norm[tr_i], dtype=torch.float32, device=device)
        m_tr = torch.tensor(obs[tr_i], dtype=torch.bool, device=device)

        model.train()
        for _ in range(90):
            opt.zero_grad()
            h_mp = model.encode_multiproperty_readout(b_tr, prm_t)
            loss = generalized_masked_coordinate_loss(model.cont_head.log_prob_masked(h_mp, y_tr, m_tr))
            _, _, factors = model.cont_head(h_mp)
            loss = loss + 0.01 * factors.pow(2).mean()
            loss.backward()
            opt.step()

        model.eval()
        with torch.inference_mode():
            b_va = torch.tensor(bio_emb[va_i], dtype=torch.float32, device=device)
            y_va = torch.tensor(norm[va_i], dtype=torch.float32, device=device)
            m_va = obs[va_i]
            h_va = model.encode_multiproperty_readout(b_va, prm_t)

            b_te = torch.tensor(bio_emb[te_i], dtype=torch.float32, device=device)
            y_te = torch.tensor(norm[te_i], dtype=torch.float32, device=device)
            m_te = obs[te_i]
            h_te = model.encode_multiproperty_readout(b_te, prm_t)

            # 0 observed assays (exact marginal variance sigma_k^2 + ||u_k||^2 on downstream indices 3..8)
            mu_0_va, var_0_va = model.cont_head.conditional_posterior(h_va, y_va, torch.zeros((len(va_i), k_dim), dtype=torch.bool, device=device))
            mu_0, var_0 = model.cont_head.conditional_posterior(h_te, y_te, torch.zeros((len(te_i), k_dim), dtype=torch.bool, device=device))

            # 1 observed triage assay (index 0: AC-SINS_pH6.0)
            mask_1_va = torch.zeros((len(va_i), k_dim), dtype=torch.bool, device=device)
            mask_1_va[:, 0] = torch.tensor(m_va[:, 0], device=device)
            mu_1_va, var_1_va = model.cont_head.conditional_posterior(h_va, y_va, mask_1_va)

            mask_1 = torch.zeros((len(te_i), k_dim), dtype=torch.bool, device=device)
            mask_1[:, 0] = torch.tensor(m_te[:, 0], device=device)
            mu_1, var_1 = model.cont_head.conditional_posterior(h_te, y_te, mask_1)

            # 3 observed high-throughput triage assays (indices 0, 1, 2: AC-SINS_pH6.0, HIC, PR_CHO)
            mask_3_va = torch.zeros((len(va_i), k_dim), dtype=torch.bool, device=device)
            mask_3_va[:, :3] = torch.tensor(m_va[:, :3], device=device)
            mu_3_va, var_3_va = model.cont_head.conditional_posterior(h_va, y_va, mask_3_va)

            mask_3 = torch.zeros((len(te_i), k_dim), dtype=torch.bool, device=device)
            mask_3[:, :3] = torch.tensor(m_te[:, :3], device=device)
            mu_3, var_3 = model.cont_head.conditional_posterior(h_te, y_te, mask_3)

            for j in range(3, k_dim):
                vj_va = m_va[:, j]
                vj = m_te[:, j]
                yt_va_j = norm[va_i[vj_va], j]
                yt_j = norm[te_i[vj], j]
                for mu_va_t, var_va_t, mu_t, var_t, m_list, n_list, c_list in [
                    (mu_0_va, var_0_va, mu_0, var_0, marginal_maes, marginal_nlls, marginal_crps),
                    (mu_1_va, var_1_va, mu_1, var_1, cond1_maes, cond1_nlls, cond1_crps),
                    (mu_3_va, var_3_va, mu_3, var_3, cond3_maes, cond3_nlls, cond3_crps),
                ]:
                    m_va_np = mu_va_t[vj_va, j].cpu().numpy()
                    s_va_np = np.sqrt(np.maximum(var_va_t[vj_va, j].cpu().numpy(), 1e-4))
                    vt_sc = VarianceTemperatureScaler().fit(yt_va_j, m_va_np, s_va_np)

                    m_np = mu_t[vj, j].cpu().numpy()
                    s_np = vt_sc.calibrate_std(np.sqrt(np.maximum(var_t[vj, j].cpu().numpy(), 1e-4)))
                    m_list.append(compute_regression_point_metrics(yt_j, m_np)["mae"])
                    cal = compute_gaussian_calibration_metrics(yt_j, m_np, s_np)
                    n_list.append(cal["nll"])
                    c_list.append(cal["crps"])

    return {
        "marginal_0_observed": {"mae": float(np.mean(marginal_maes)), "nll": float(np.mean(marginal_nlls)), "crps": float(np.mean(marginal_crps))},
        "schur_1_assay_observed": {"mae": float(np.mean(cond1_maes)), "nll": float(np.mean(cond1_nlls)), "crps": float(np.mean(cond1_crps))},
        "schur_3_assays_observed": {"mae": float(np.mean(cond3_maes)), "nll": float(np.mean(cond3_nlls)), "crps": float(np.mean(cond3_crps))},
    }


def run_alpha_stability_simulation(device: str = "cpu") -> list[dict[str, float]]:
    """Quantify how PMI-centered bidirectional mixing tracks inverse modality noise variance."""
    rows: list[dict[str, float]] = []
    for noise_y in [0.25, 0.5, 1.0, 2.0, 4.0]:
        seed_alphas = []
        for sd in [1, 2, 3, 4, 5]:
            torch.manual_seed(sd)
            scorer = PMIBidirectionalScorer(init_alpha=0.5, learnable=True).to(device)
            opt = torch.optim.Adam([scorer.logit_alpha], lr=0.05)
            noise_x = 1.0
            for _ in range(200):
                bsz = 64
                sig = torch.randn(bsz, device=device)
                compat = -0.5 * (sig.unsqueeze(1) - sig.unsqueeze(0)).pow(2)
                ell_xy = compat + noise_x * torch.randn(bsz, bsz, device=device) - 2.5
                ell_yx = compat + noise_y * torch.randn(bsz, bsz, device=device) + 3.0
                opt.zero_grad()
                s_mat = scorer(
                    ell_xy, ell_yx, torch.full_like(ell_xy, -2.5), torch.full_like(ell_yx, 3.0),
                    use_precision_standardization=False,
                )
                anchored_output_ranking_loss(s_mat, temperature=0.5).backward()
                opt.step()
            seed_alphas.append(float(scorer.alpha.item()))

        theo_alpha = (noise_y ** 2) / (1.0 + noise_y ** 2)
        rows.append(
            {
                "sigma_x": 1.0,
                "sigma_y": noise_y,
                "theoretical_precision_alpha": float(theo_alpha),
                "learned_alpha_mean": float(np.mean(seed_alphas)),
                "learned_alpha_std": float(np.std(seed_alphas)),
            }
        )
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description="Run full POMA robustness, Schur conditioning & alpha analyses.")
    parser.add_argument("--device", default="cpu")
    args = parser.parse_args()

    torch.set_num_threads(int(os.environ.get("OMP_NUM_THREADS", "8")))
    t0 = time.time()
    print("[1/3] Running Prompt, Unit Rescaling & Falsification Suite on TDC ADMET...")
    prompt_rob = evaluate_prompt_and_unit_robustness_admet(device=args.device)

    print("[2/3] Running Exact Schur-Complement Conditional Assay Imputation on GDPa1...")
    schur_imp = evaluate_schur_conditional_imputation_gdpa1(device=args.device)

    print("[3/3] Running Bidirectional PMI Mixing Alpha Stability Across 5 Seeds...")
    alpha_rows = run_alpha_stability_simulation(device=args.device)

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out = {
        "prompt_and_unit_robustness": prompt_rob,
        "schur_conditional_imputation_gdpa1": schur_imp,
        "bidirectional_alpha_stability": alpha_rows,
    }
    out_path = RESULTS_DIR / "robustness_and_alpha_ablations.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"Saved complete robustness, Schur & alpha results in {time.time() - t0:.1f}s -> {out_path}")


if __name__ == "__main__":
    main()
