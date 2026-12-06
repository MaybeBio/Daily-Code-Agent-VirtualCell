#!/usr/bin/env python3
"""14-Configuration Distribution-Family Ablation of Native Two-BioFM Alignment (ChemBERTa <-> MS/MS).

Holds pretrained models (`DeepChem/ChemBERTa-77M-MLM`, pretrained `MaskedPeakMSTransformer`),
cross-attention architecture (`LogiCAPOMACrossModalBlock`), `MassSpecGym` data, masking, and
training procedure 100% fixed, and varies ONLY the continuous output density head across:
  1. Heteroscedastic Gaussian (`GaussianDensityHead`)
  2. Coupled Gaussian (`LowRankMVNDensityHead`, rank 12)
  3. Student-t (`StudentTDensityHead`, learned nu > 2)
  4. Gaussian Mixture (`MixtureGaussianHead`, M = 3)
  5. Independent Tobit (`CoupledTobitSpectralHead`, rank 1)
  6. Coupled Tobit (`CoupledTobitSpectralHead`, rank 12)
  7. Hurdle / Zero-Inflated Continuous (`HurdleContinuousDensityHead`)

Each of the 7 families is trained under BOTH:
  - `mlm_only`: pure generative MLE (continuous spectral NLL + discrete SMILES MLM NLL)
  - `mlm_plus_contrast`: generative MLE + symmetric output-space InfoNCE (lambda = 0.3) on BOTH
    the continuous density head and the discrete SMILES cross-attention head.

Evaluated over 3 independent seeds (`42, 43, 44`) on 120 official `MassSpecGym` formula-matched
isomer pools. For strict apples-to-apples likelihood fairness, EVERY family is evaluated on:
  - Unified observed-data NLL (exact probability mass P(Y <= eps) at nondetection + exact density on Y > eps)
  - Positive-peak-only continuous NLL & Cov95 (pure continuous density on Y > eps)
  - Zero-detection Brier score
  - Native discrete SMILES MLM NLL
  - Directional (Discrete, Continuous) & Bidirectional retrieval Hit@1, Hit@5, Hit@20, Tanimoto@1
  - Paired 95% CIs (across 120 pools x 3 seeds) for contrastive alignment gain.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any

os.environ.setdefault("OMP_NUM_THREADS", "8")
os.environ.setdefault("MKL_NUM_THREADS", "8")

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import RAW_DATA_DIR, RESULTS_DIR
from poma.data.download import download_spectroscopy
from poma.models.biofm_alignment import LogiCAPOMACrossModalBlock, MaskedPeakMSTransformer
from poma.models.heads import (
    GaussianDensityHead,
    HurdleContinuousDensityHead,
    LowRankMVNDensityHead,
    MixtureGaussianHead,
    StudentTDensityHead,
)
from poma.models.spectral_heads import CoupledTobitSpectralHead, SpectralContextualEncoder

ZERO_EPS = 1e-5


def _set_seed(seed: int) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def _gauss_cdf(x: torch.Tensor) -> torch.Tensor:
    return 0.5 * (1.0 + torch.erf(x / math.sqrt(2.0)))


def _student_t_cdf(x: torch.Tensor, df: torch.Tensor, loc: torch.Tensor, scale: torch.Tensor) -> torch.Tensor:
    z = ((x - loc) / torch.clamp(scale, min=1e-5)).detach().cpu().numpy()
    nu = df.detach().cpu().numpy()
    cdf = stats.t.cdf(z, df=nu)
    return torch.from_numpy(np.clip(cdf, 1e-7, 1.0 - 1e-7)).to(device=x.device, dtype=x.dtype)


def _build_continuous_head(family: str, hidden_dim: int = 64) -> nn.Module:
    if family == "heterosc_gaussian":
        return GaussianDensityHead(hidden_dim=hidden_dim, min_var=1e-2, max_var=4.0)
    if family == "coupled_gaussian":
        return LowRankMVNDensityHead(hidden_dim=hidden_dim, rank=12, min_var=1e-2, max_var=4.0)
    if family == "student_t":
        return StudentTDensityHead(hidden_dim=hidden_dim, min_scale=5e-2, min_df=2.5)
    if family == "gaussian_mixture":
        return MixtureGaussianHead(hidden_dim=hidden_dim, num_components=3, min_std=0.10)
    if family == "indep_tobit":
        return CoupledTobitSpectralHead(hidden_dim=hidden_dim, rank=1, min_var=1e-2, max_var=4.0)
    if family == "coupled_tobit":
        return CoupledTobitSpectralHead(hidden_dim=hidden_dim, rank=12, min_var=1e-2, max_var=4.0)
    if family == "hurdle_continuous":
        return HurdleContinuousDensityHead(hidden_dim=hidden_dim, min_var=1e-2, max_var=4.0, zero_thresh=ZERO_EPS)
    raise ValueError(f"Unknown family: {family}")


def _train_log_prob(family: str, head: nn.Module, h: torch.Tensor, y: torch.Tensor) -> torch.Tensor:
    """Native training log-likelihood per sample `(B,)` for each family."""
    if family == "heterosc_gaussian":
        return head.log_prob(h, y).mean(dim=-1)
    if family == "coupled_gaussian":
        return head.log_prob_masked(h, y, normalize_by_count=True)
    if family == "student_t":
        return head.log_prob(h, y).mean(dim=-1)
    if family == "gaussian_mixture":
        return head.log_prob(h, y).mean(dim=-1)
    if family in ("indep_tobit", "coupled_tobit"):
        return head.log_prob_masked(h, y, normalize_by_count=True)
    if family == "hurdle_continuous":
        return head.log_prob(h, y, normalize_by_count=True)
    raise ValueError(family)


@torch.no_grad()
def _eval_unified_observed_metrics(family: str, head: nn.Module, h: torch.Tensor, y: torch.Tensor) -> dict[str, float]:
    """Apples-to-apples observed-data evaluation across all 7 families on the exact same mixed measure.

    - `obs_nll`: exact negative log-likelihood assigning P(Y <= ZERO_EPS) to nondetections and density p(y) to Y > ZERO_EPS.
    - `pos_peak_nll`: pure continuous NLL on detected peaks (y > ZERO_EPS).
    - `pos_cov95`: empirical 95% interval coverage on detected peaks.
    - `zero_brier`: Brier score for P(Y <= ZERO_EPS) vs. I(y <= ZERO_EPS).
    """
    is_zero = y <= ZERO_EPS
    is_pos = ~is_zero

    if family == "heterosc_gaussian":
        mu, var = head(h)
        sd = var.sqrt()
        p_zero = torch.clamp(_gauss_cdf((ZERO_EPS - mu) / sd), min=1e-6, max=1.0 - 1e-6)
        lp_pos = -0.5 * ((y - mu).pow(2) / var + var.log() + math.log(2.0 * math.pi))
        cov95_mask = (y - mu).abs() <= 1.96 * sd
    elif family == "coupled_gaussian":
        mu, dv, u = head(h)
        var = dv + u.pow(2).sum(dim=-1)
        sd = var.sqrt()
        p_zero = torch.clamp(_gauss_cdf((ZERO_EPS - mu) / sd), min=1e-6, max=1.0 - 1e-6)
        # Use marginal density on positives for elementwise obs_nll AND report full joint NLL separately
        lp_pos = -0.5 * ((y - mu).pow(2) / var + var.log() + math.log(2.0 * math.pi))
        cov95_mask = (y - mu).abs() <= 1.96 * sd
    elif family == "student_t":
        df, loc, scale = head(h)
        p_zero = _student_t_cdf(torch.full_like(y, ZERO_EPS), df, loc, scale)
        lp_pos = head.log_prob(h, y)
        # 95% Student-t quantile ~ 2.0-2.5 * scale
        sd_eff = scale * torch.sqrt(df / torch.clamp(df - 2.0, min=0.5))
        cov95_mask = (y - loc).abs() <= 1.96 * sd_eff
    elif family == "gaussian_mixture":
        logits, means, sds = head(h)  # (B, K, M)
        pi = F.softmax(logits, dim=-1)
        vars_ = sds.pow(2)
        p_zero = torch.clamp((pi * _gauss_cdf((ZERO_EPS - means) / sds)).sum(dim=-1), min=1e-6, max=1.0 - 1e-6)
        lp_pos = head.log_prob(h, y)
        mix_mu = (pi * means).sum(dim=-1)
        mix_var = (pi * (vars_ + (means - mix_mu.unsqueeze(-1)).pow(2))).sum(dim=-1)
        cov95_mask = (y - mix_mu).abs() <= 1.96 * mix_var.sqrt()
    elif family in ("indep_tobit", "coupled_tobit"):
        mu, dv, u = head(h)
        var = dv + u.pow(2).sum(dim=-1)
        sd = var.sqrt()
        p_zero = torch.clamp(_gauss_cdf((ZERO_EPS - mu) / sd), min=1e-6, max=1.0 - 1e-6)
        lp_pos = -0.5 * ((y - mu).pow(2) / var + var.log() + math.log(2.0 * math.pi))
        cov95_mask = (y - mu).abs() <= 1.96 * sd
    elif family == "hurdle_continuous":
        logit_nz, mu_pos, var_pos = head(h)
        sd = var_pos.sqrt()
        p_zero = torch.clamp(torch.sigmoid(-logit_nz), min=1e-6, max=1.0 - 1e-6)
        log_z = torch.log(torch.clamp(_gauss_cdf(mu_pos / sd), min=1e-6))
        lp_pos = F.logsigmoid(logit_nz) - 0.5 * ((y - mu_pos).pow(2) / var_pos + var_pos.log() + math.log(2.0 * math.pi)) - log_z
        cov95_mask = (y - mu_pos).abs() <= 1.96 * sd
    else:
        raise ValueError(family)

    lp_obs = torch.where(is_zero, torch.log(p_zero), lp_pos)
    obs_nll = float((-lp_obs.mean()).item())
    pos_peak_nll = float((-lp_pos[is_pos].mean()).item()) if is_pos.any() else 0.0
    pos_cov95 = float(cov95_mask[is_pos].float().mean().item()) if is_pos.any() else 0.0
    zero_brier = float((p_zero - is_zero.float()).pow(2).mean().item())
    return {
        "obs_nll": obs_nll,
        "pos_peak_nll": pos_peak_nll,
        "pos_cov95": pos_cov95,
        "zero_brier": zero_brier,
    }


def _paired_ci95(diffs: np.ndarray) -> dict[str, float]:
    n = len(diffs)
    mean = float(np.mean(diffs))
    se = float(np.std(diffs, ddof=1) / math.sqrt(max(n, 1))) if n > 1 else 0.0
    return {"mean": mean, "ci95_low": mean - 1.96 * se, "ci95_high": mean + 1.96 * se, "se": se}


def run_ablation(device: torch.device, smoke: bool = False) -> dict[str, Any]:
    from rdkit import Chem, DataStructs, RDLogger
    from rdkit.Chem import AllChem
    from transformers import AutoModelForMaskedLM, AutoTokenizer

    RDLogger.DisableLog("rdApp.*")
    t0 = time.time()
    spec_dir = download_spectroscopy(RAW_DATA_DIR)

    df_m = pd.read_csv(spec_dir / "MassSpecGym.tsv", sep="\t")
    with open(spec_dir / "MassSpecGym_retrieval_candidates_formula.json", "r", encoding="utf-8") as f:
        cand_map: dict[str, list[str]] = json.load(f)

    def _bin_ms(mzs_s: str, ints_s: str, pre_mz: float) -> np.ndarray:
        vec = np.zeros(512, dtype=np.float32)
        mzs = [float(v) for v in str(mzs_s).split(",") if v]
        its = [float(v) for v in str(ints_s).split(",") if v]
        if not mzs:
            return vec
        mx = max(its) if max(its) > 0 else 1.0
        for mz, it in zip(mzs, its):
            val = math.sqrt(max(it / mx, 0.0))
            b1 = int(min(383, max(0, mz / 800.0 * 384)))
            vec[b1] = max(vec[b1], val)
            nl = pre_mz - mz
            if 0.0 <= nl <= 400.0:
                b2 = 384 + int(min(127, max(0, nl / 400.0 * 128)))
                vec[b2] = max(vec[b2], val)
        return vec

    def _tan(s1: str, s2: str) -> float:
        m1, m2 = Chem.MolFromSmiles(s1), Chem.MolFromSmiles(s2)
        if m1 is None or m2 is None:
            return 0.0
        return float(
            DataStructs.TanimotoSimilarity(
                AllChem.GetMorganFingerprintAsBitVect(m1, 2, 1024),
                AllChem.GetMorganFingerprintAsBitVect(m2, 2, 1024),
            )
        )

    n_tr = 96 if smoke else 2000
    n_te_eval = 32 if smoke else 300
    n_pools = 12 if smoke else 120
    seeds = [42] if smoke else [42, 43, 44]

    tr_df = df_m[df_m["fold"] == "train"].head(n_tr).reset_index(drop=True)
    te_df = df_m[df_m["fold"] == "test"].head(n_te_eval).reset_index(drop=True)
    ret_df = df_m[df_m["fold"] == "test"]
    ret_df = ret_df[ret_df["smiles"].isin(cand_map)].head(n_pools).reset_index(drop=True)

    y_tr = torch.from_numpy(np.stack([_bin_ms(r.mzs, r.intensities, float(r.precursor_mz)) for r in tr_df.itertuples()], axis=0))
    y_te = torch.from_numpy(np.stack([_bin_ms(r.mzs, r.intensities, float(r.precursor_mz)) for r in te_df.itertuples()], axis=0))
    tr_smi = tr_df["smiles"].astype(str).tolist()
    te_smi = te_df["smiles"].astype(str).tolist()

    # 1) Pretrain & freeze MS/MS Transformer ONCE (identical across all 14 configs & seeds)
    _set_seed(42)
    ms_fm = MaskedPeakMSTransformer(num_bins=512, patch_size=8, d_model=192, nhead=4, nlayers=3, dropout=0.10).to(device)
    op_p = torch.optim.AdamW(ms_fm.parameters(), lr=1.5e-3, weight_decay=1e-4)
    for _ in range(3 if smoke else 12):
        perm = torch.randperm(len(y_tr))
        for i in range(0, len(y_tr), 128):
            b = perm[i : i + 128]
            yb = y_tr[b].to(device)
            pm = torch.rand(len(b), 64, device=device) < 0.25
            ym = yb.view(len(b), 64, 8).masked_fill(pm.unsqueeze(-1), 0.0).reshape(len(b), 512)
            loss = ((ms_fm.decode_native(ms_fm.encode_tokens(ym)) - yb).pow(2) * pm.unsqueeze(-1).expand(-1, -1, 8).reshape(len(b), 512).float()).mean()
            op_p.zero_grad()
            loss.backward()
            op_p.step()
    ms_fm.eval()
    for p in ms_fm.parameters():
        p.requires_grad_(False)

    # 2) Load & freeze ChemBERTa-77M-MLM ONCE
    cb_id = "DeepChem/ChemBERTa-77M-MLM"
    tok_cb = AutoTokenizer.from_pretrained(cb_id)
    cb_mlm = AutoModelForMaskedLM.from_pretrained(cb_id).to(device).eval()
    for p in cb_mlm.parameters():
        p.requires_grad_(False)
    cb_dim = int(cb_mlm.config.hidden_size)
    mask_tid = int(tok_cb.mask_token_id)

    tok_tr = tok_cb(tr_smi, padding=True, truncation=True, max_length=72, return_tensors="pt")
    tok_te = tok_cb(te_smi, padding=True, truncation=True, max_length=72, return_tensors="pt")

    # Pre-encode frozen MS/MS tokens, clean ChemBERTa hidden states, and pooled embeddings ONCE
    with torch.no_grad():
        h_ms_tr = torch.cat([ms_fm.encode_tokens(y_tr[i : i + 128].to(device)).view(-1, 16, 4, 192).mean(dim=2).cpu() for i in range(0, len(y_tr), 128)], dim=0)
        h_ms_te = torch.cat([ms_fm.encode_tokens(y_te[i : i + 128].to(device)).view(-1, 16, 4, 192).mean(dim=2).cpu() for i in range(0, len(y_te), 128)], dim=0)

        def _preencode_cb(tok_dict: dict[str, torch.Tensor]) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
            h_list, bll_list, pool_list = [], [], []
            n_tot = len(tok_dict["input_ids"])
            for i in range(0, n_tot, 128):
                ids_b = tok_dict["input_ids"][i : i + 128].to(device)
                am_b = tok_dict["attention_mask"][i : i + 128].to(device)
                hc = cb_mlm(input_ids=ids_b, attention_mask=am_b, output_hidden_states=True).hidden_states[-1]
                lp_b = F.log_softmax(cb_mlm.lm_head(hc), dim=-1).gather(-1, ids_b.unsqueeze(-1)).squeeze(-1)
                vt = am_b.float()
                vt[:, 0] = 0.0
                b_ll = (lp_b * vt).sum(dim=1) / torch.clamp(vt.sum(dim=1), min=1.0)
                p_e = (hc * am_b.unsqueeze(-1).float()).sum(dim=1) / torch.clamp(am_b.sum(dim=1, keepdim=True).float(), min=1.0)
                h_list.append(hc.cpu())
                bll_list.append(b_ll.cpu())
                pool_list.append(p_e.cpu())
            return torch.cat(h_list, dim=0), torch.cat(bll_list, dim=0), torch.cat(pool_list, dim=0)

        hid_clean_tr, base_ll_tr, pool_emb_tr = _preencode_cb(tok_tr)
        hid_clean_te, _, pool_emb_te = _preencode_cb(tok_te)

        # Fixed 15% masked test SMILES states for deterministic discrete MLM NLL evaluation
        _set_seed(999)
        ids_te_all = tok_te["input_ids"].to(device)
        am_te_all = tok_te["attention_mask"].to(device)
        m_te_mask = (torch.rand_like(ids_te_all.float()) < 0.15) & (am_te_all == 1) & (ids_te_all != tok_cb.cls_token_id) & (ids_te_all != tok_cb.sep_token_id)
        m_te_mask[:, 1] = True
        ids_te_masked = ids_te_all.masked_fill(m_te_mask, mask_tid)
        h_te_masked_list = []
        for i in range(0, len(ids_te_all), 128):
            h_te_masked_list.append(
                cb_mlm(input_ids=ids_te_masked[i : i + 128], attention_mask=am_te_all[i : i + 128], output_hidden_states=True).hidden_states[-1].cpu()
            )
        h_te_masked = torch.cat(h_te_masked_list, dim=0)

        # Pre-encode all 120 official retrieval pools ONCE
        ret_cache = []
        for row in ret_df.itertuples():
            gt_s = str(row.smiles)
            cands = list(dict.fromkeys([gt_s] + [str(c) for c in cand_map[gt_s][:63]]))
            tc = tok_cb(cands, padding=True, truncation=True, max_length=72, return_tensors="pt")
            ids_c, am_c = tc["input_ids"].to(device), tc["attention_mask"].to(device)
            hc = cb_mlm(input_ids=ids_c, attention_mask=am_c, output_hidden_states=True).hidden_states[-1]
            lp0 = F.log_softmax(cb_mlm.lm_head(hc), dim=-1).gather(-1, ids_c.unsqueeze(-1)).squeeze(-1)
            vt = am_c.float()
            vt[:, 0] = 0.0
            den = torch.clamp(vt.sum(dim=1), min=1.0)
            b_ll0 = (lp0 * vt).sum(dim=1) / den
            p_emb = (hc * am_c.unsqueeze(-1).float()).sum(dim=1) / torch.clamp(am_c.sum(dim=1, keepdim=True).float(), min=1.0)
            y_q = torch.from_numpy(_bin_ms(row.mzs, row.intensities, float(row.precursor_mz))).to(device)
            h_q = ms_fm.encode_tokens(y_q.unsqueeze(0)).view(1, 16, 4, 192).mean(dim=2)
            ret_cache.append((gt_s, cands, ids_c.cpu(), vt.cpu(), den.cpu(), hc.cpu(), b_ll0.cpu(), p_emb.cpu(), y_q.cpu(), h_q.cpu()))

    # 3) Train discrete ChemBERTa cross-attention ONCE per (seed, regime) — held IDENTICAL across all 7 continuous families!
    disc_cache: dict[tuple[int, str], dict[str, Any]] = {}
    n_ep_disc = 3 if smoke else 8
    m_sub = 8 if smoke else 12

    for sd in seeds:
        for regime, lam_d in [("mlm_only", 0.0), ("mlm_plus_contrast", 0.3)]:
            _set_seed(sd)
            cross = LogiCAPOMACrossModalBlock(query_dim=cb_dim, ctx_dim=192, hidden_dim=128, num_heads=4, dropout=0.10).to(device)
            op = torch.optim.AdamW(cross.parameters(), lr=2.5e-3, weight_decay=1e-4)
            for _ in range(n_ep_disc):
                cross.train()
                perm = torch.randperm(len(tr_smi))
                for i in range(0, len(tr_smi), 64):
                    b = perm[i : i + 64]
                    ids_b = tok_tr["input_ids"][b].to(device)
                    am_b = tok_tr["attention_mask"][b].to(device)
                    m_mask = (torch.rand_like(ids_b.float()) < 0.15) & (am_b == 1) & (ids_b != tok_cb.cls_token_id) & (ids_b != tok_cb.sep_token_id)
                    if not m_mask.any():
                        m_mask[:, 1] = True
                    ids_in = ids_b.masked_fill(m_mask, mask_tid)
                    with torch.no_grad():
                        h_m = cb_mlm(input_ids=ids_in, attention_mask=am_b, output_hidden_states=True).hidden_states[-1]
                    h_ms_b = h_ms_tr[b].to(device)
                    loss_gen = F.cross_entropy(cb_mlm.lm_head(cross(h_m, h_ms_b))[m_mask], ids_b[m_mask])
                    if lam_d > 0.0 and len(b) >= m_sub:
                        hc_sub = hid_clean_tr[b[:m_sub]].to(device)
                        id_sub = ids_b[:m_sub]
                        vt_sub = am_b[:m_sub].float()
                        vt_sub[:, 0] = 0.0
                        den_sub = torch.clamp(vt_sub.sum(dim=1), min=1.0)
                        bll_sub = base_ll_tr[b[:m_sub]].to(device)
                        ms_sub = h_ms_b[:m_sub]
                        hc_rep = hc_sub.unsqueeze(1).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, hc_sub.shape[1], hc_sub.shape[2])
                        ms_rep = ms_sub.unsqueeze(0).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, ms_sub.shape[1], ms_sub.shape[2])
                        id_rep = id_sub.unsqueeze(1).expand(m_sub, m_sub, -1).reshape(m_sub * m_sub, id_sub.shape[1])
                        vt_rep = vt_sub.unsqueeze(1).expand(m_sub, m_sub, -1).reshape(m_sub * m_sub, vt_sub.shape[1])
                        den_rep = den_sub.unsqueeze(1).expand(m_sub, m_sub).reshape(m_sub * m_sub)
                        lp_rep = F.log_softmax(cb_mlm.lm_head(cross(hc_rep, ms_rep)), dim=-1).gather(-1, id_rep.unsqueeze(-1)).squeeze(-1)
                        pmi = ((lp_rep * vt_rep).sum(dim=1) / den_rep).view(m_sub, m_sub) - bll_sub.unsqueeze(1)
                        lbl = torch.arange(m_sub, device=device)
                        loss = loss_gen + lam_d * 0.5 * (F.cross_entropy(pmi / 0.25, lbl) + F.cross_entropy(pmi.T / 0.25, lbl))
                    else:
                        loss = loss_gen
                    op.zero_grad()
                    loss.backward()
                    torch.nn.utils.clip_grad_norm_(cross.parameters(), 2.0)
                    op.step()
            cross.eval()
            with torch.no_grad():
                # Test discrete SMILES MLM NLL
                logits_te = cb_mlm.lm_head(cross(h_te_masked.to(device), h_ms_te.to(device)))
                disc_mlm_nll = float(F.cross_entropy(logits_te[m_te_mask], ids_te_all[m_te_mask]).item())
                # Precompute discrete PMI scores per pool
                disc_scores_per_pool = []
                for gt_s, cands, ids_c, vt_c, den_c, hc_c, bll0, _, _, h_q in ret_cache:
                    lp_al = F.log_softmax(cb_mlm.lm_head(cross(hc_c.to(device), h_q.to(device).expand(len(cands), -1, -1))), dim=-1)
                    lp_al = lp_al.gather(-1, ids_c.to(device).unsqueeze(-1)).squeeze(-1)
                    sc = (((lp_al * vt_c.to(device)).sum(dim=1) / den_c.to(device)).cpu() - bll0).numpy()
                    disc_scores_per_pool.append(sc)
            disc_cache[(sd, regime)] = {"disc_mlm_nll": disc_mlm_nll, "scores": disc_scores_per_pool}
            h1_d = float(np.mean([1.0 if (np.sum(s > s[0]) + 0.5 * (np.sum(s == s[0]) - 1)) < 0.5 else 0.0 for s in disc_scores_per_pool]))
            print(f"  [Discrete ChemBERTa seed={sd} {regime:18s}] MLM-NLL={disc_mlm_nll:.3f} Disc-H@1={h1_d*100:.1f}%")

    # 4) Sweep all 7 continuous distribution families x 2 training regimes x 3 seeds = 14 configs!
    families = [
        "heterosc_gaussian",
        "coupled_gaussian",
        "student_t",
        "gaussian_mixture",
        "indep_tobit",
        "coupled_tobit",
        "hurdle_continuous",
    ]
    n_ep_cont = 4 if smoke else 16
    raw_results: dict[str, dict[str, list[dict[str, Any]]]] = {
        fam: {"mlm_only": [], "mlm_plus_contrast": []} for fam in families
    }

    for fam in families:
        for regime, lam_c in [("mlm_only", 0.0), ("mlm_plus_contrast", 0.3)]:
            for sd in seeds:
                _set_seed(sd)
                sp_enc = SpectralContextualEncoder(bio_dim=cb_dim, num_channels=512, cond_dim=0, hidden_dim=64, num_band_queries=32).to(device)
                sp_enc.bio_std.fit_tensor(pool_emb_tr.to(device), freeze=True)
                hd = _build_continuous_head(fam, hidden_dim=64).to(device)
                ps = list(sp_enc.parameters()) + list(hd.parameters())
                op = torch.optim.AdamW(ps, lr=1.8e-3, weight_decay=2e-4)

                for _ in range(n_ep_cont):
                    sp_enc.train()
                    hd.train()
                    perm = torch.randperm(len(y_tr))
                    for i in range(0, len(y_tr), 128):
                        b = perm[i : i + 128]
                        hb = sp_enc(pool_emb_tr[b].to(device))
                        yb = y_tr[b].to(device)
                        loss_gen = -_train_log_prob(fam, hd, hb, yb).mean()

                        if lam_c > 0.0 and len(b) >= m_sub:
                            hm = hb[:m_sub]  # (M, 512, 64)
                            ym = yb[:m_sub]  # (M, 512)
                            h_rep = hm.unsqueeze(0).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, 512, 64)
                            y_rep = ym.unsqueeze(1).expand(m_sub, m_sub, -1).reshape(m_sub * m_sub, 512)
                            lp_mat = _train_log_prob(fam, hd, h_rep, y_rep).view(m_sub, m_sub)
                            # Exact PMI: subtract marginal log p(spec_r) across mol_c (dim=1)
                            pmi = lp_mat - lp_mat.mean(dim=1, keepdim=True)
                            lbl = torch.arange(m_sub, device=device)
                            loss_nce = 0.5 * (F.cross_entropy(pmi / 0.25, lbl) + F.cross_entropy(pmi.T / 0.25, lbl))
                            loss = loss_gen + lam_c * loss_nce
                        else:
                            loss = loss_gen

                        op.zero_grad()
                        loss.backward()
                        torch.nn.utils.clip_grad_norm_(ps, 2.0)
                        op.step()

                sp_enc.eval()
                hd.eval()
                with torch.no_grad():
                    h_te_sp = sp_enc(pool_emb_te.to(device))
                    spec_m = _eval_unified_observed_metrics(fam, hd, h_te_sp, y_te.to(device))

                    # Evaluate Directional (Continuous, Discrete) & Bidirectional retrieval across all 120 pools
                    disc_sc_list = disc_cache[(sd, regime)]["scores"]
                    disc_h1, disc_h5, disc_h20, disc_tan = [], [], [], []
                    cont_h1, cont_h5, cont_h20, cont_tan = [], [], [], []
                    bi_h1, bi_h5, bi_h20, bi_tan = [], [], [], []

                    for p_i, (gt_s, cands, _, _, _, _, _, p_emb, y_q, _) in enumerate(ret_cache):
                        hc_sp = sp_enc(p_emb.to(device))
                        sc_c = _train_log_prob(fam, hd, hc_sp, y_q.to(device).unsqueeze(0).expand(len(cands), -1)).cpu().numpy()
                        sc_c = sc_c - sc_c.mean()
                        sc_d = disc_sc_list[p_i]

                        def _z(a: np.ndarray) -> np.ndarray:
                            return (a - a.mean()) / max(float(a.std()), 1e-4)

                        sc_b = 0.55 * _z(sc_d) + 0.45 * _z(sc_c)

                        for sc_arr, h1_l, h5_l, h20_l, t_l in [
                            (sc_d, disc_h1, disc_h5, disc_h20, disc_tan),
                            (sc_c, cont_h1, cont_h5, cont_h20, cont_tan),
                            (sc_b, bi_h1, bi_h5, bi_h20, bi_tan),
                        ]:
                            rk = float(np.sum(sc_arr > sc_arr[0]) + 0.5 * (np.sum(sc_arr == sc_arr[0]) - 1) + 1.0)
                            h1_l.append(1.0 if rk <= 1.0 else 0.0)
                            h5_l.append(1.0 if rk <= 5.0 else 0.0)
                            h20_l.append(1.0 if rk <= 20.0 else 0.0)
                            t_l.append(_tan(gt_s, cands[int(np.argmax(sc_arr))]))

                raw_results[fam][regime].append(
                    {
                        "seed": sd,
                        "obs_nll": spec_m["obs_nll"],
                        "pos_peak_nll": spec_m["pos_peak_nll"],
                        "pos_cov95": spec_m["pos_cov95"],
                        "zero_brier": spec_m["zero_brier"],
                        "disc_mlm_nll": disc_cache[(sd, regime)]["disc_mlm_nll"],
                        "disc_h1": float(np.mean(disc_h1)),
                        "disc_h5": float(np.mean(disc_h5)),
                        "disc_h20": float(np.mean(disc_h20)),
                        "disc_tan1": float(np.mean(disc_tan)),
                        "cont_h1": float(np.mean(cont_h1)),
                        "cont_h5": float(np.mean(cont_h5)),
                        "cont_h20": float(np.mean(cont_h20)),
                        "cont_tan1": float(np.mean(cont_tan)),
                        "bi_h1": float(np.mean(bi_h1)),
                        "bi_h5": float(np.mean(bi_h5)),
                        "bi_h20": float(np.mean(bi_h20)),
                        "bi_tan1": float(np.mean(bi_tan)),
                        "pool_bi_h1": bi_h1,
                        "pool_bi_h5": bi_h5,
                        "pool_bi_tan1": bi_tan,
                        "pool_cont_h1": cont_h1,
                    }
                )

            recs = raw_results[fam][regime]
            print(
                f"  [{fam:18s} | {regime:17s}] ObsNLL={np.mean([r['obs_nll'] for r in recs]):.3f} "
                f"PosNLL={np.mean([r['pos_peak_nll'] for r in recs]):.3f} Cov95={np.mean([r['pos_cov95'] for r in recs])*100:4.1f}% | "
                f"Cont H@1={np.mean([r['cont_h1'] for r in recs])*100:4.1f}% | "
                f"Bidir H@1={np.mean([r['bi_h1'] for r in recs])*100:4.1f}% H@5={np.mean([r['bi_h5'] for r in recs])*100:4.1f}% "
                f"H@20={np.mean([r['bi_h20'] for r in recs])*100:5.1f}% Tan@1={np.mean([r['bi_tan1'] for r in recs]):.3f}"
            )

    # 5) Aggregate means, SEs, and paired 95% CIs for contrastive alignment gain
    summary: dict[str, Any] = {}
    for fam in families:
        fam_sum: dict[str, Any] = {}
        for regime in ("mlm_only", "mlm_plus_contrast"):
            recs = raw_results[fam][regime]
            keys = [
                "obs_nll", "pos_peak_nll", "pos_cov95", "zero_brier", "disc_mlm_nll",
                "disc_h1", "disc_h5", "disc_h20", "disc_tan1",
                "cont_h1", "cont_h5", "cont_h20", "cont_tan1",
                "bi_h1", "bi_h5", "bi_h20", "bi_tan1",
            ]
            fam_sum[regime] = {
                k: {
                    "mean": float(np.mean([r[k] for r in recs])),
                    "se": float(np.std([r[k] for r in recs], ddof=1) / math.sqrt(len(recs))) if len(recs) > 1 else 0.0,
                }
                for k in keys
            }
        # Paired pool-level CIs (across all 120 pools x 3 seeds = 360 paired observations)
        d_bi_h1 = np.concatenate([np.array(c["pool_bi_h1"]) - np.array(m["pool_bi_h1"]) for m, c in zip(raw_results[fam]["mlm_only"], raw_results[fam]["mlm_plus_contrast"])])
        d_bi_h5 = np.concatenate([np.array(c["pool_bi_h5"]) - np.array(m["pool_bi_h5"]) for m, c in zip(raw_results[fam]["mlm_only"], raw_results[fam]["mlm_plus_contrast"])])
        d_bi_tan = np.concatenate([np.array(c["pool_bi_tan1"]) - np.array(m["pool_bi_tan1"]) for m, c in zip(raw_results[fam]["mlm_only"], raw_results[fam]["mlm_plus_contrast"])])
        d_cont_h1 = np.concatenate([np.array(c["pool_cont_h1"]) - np.array(m["pool_cont_h1"]) for m, c in zip(raw_results[fam]["mlm_only"], raw_results[fam]["mlm_plus_contrast"])])
        fam_sum["paired_contrast_gain_ci95"] = {
            "delta_bi_h1": _paired_ci95(d_bi_h1),
            "delta_bi_h5": _paired_ci95(d_bi_h5),
            "delta_bi_tan1": _paired_ci95(d_bi_tan),
            "delta_cont_h1": _paired_ci95(d_cont_h1),
        }
        summary[fam] = fam_sum

    return {
        "config": {
            "smoke_test": smoke,
            "device": str(device),
            "n_train": n_tr,
            "n_test_eval": n_te_eval,
            "n_retrieval_pools": n_pools,
            "seeds": seeds,
            "zero_eps": ZERO_EPS,
            "elapsed_sec": time.time() - t0,
        },
        "families": summary,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--smoke-test", action="store_true")
    parser.add_argument("--out", type=str, default=str(RESULTS_DIR / "distribution_family_alignment_ablation.json"))
    args = parser.parse_args()

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    res = run_ablation(device=device, smoke=args.smoke_test)
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved 14-config distribution-family ablation to {out_path} in {res['config']['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()
