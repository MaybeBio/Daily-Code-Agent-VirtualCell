#!/usr/bin/env python3
"""Multi-Omics Track 3: Regulatory DNA Sequence -> Multi-Cell-Type Expression (`lentiMPRA`, Nature 2025).

Evaluates POMA (`LowRankMVNDensityHead`, `PretrainAnchoredLaplaceHead`) on Agarwal et al. (Nature 2025)
human lentiMPRA (`Taykhoom/lenti-mpra-glm-tang`), mapping 230-bp cis-regulatory DNA sequences to K = 4
coupled regulatory channels: (K562-fwd, K562-rev, HepG2-fwd, HepG2-rev) under strict leak-free
chromosome/official splits (`cross_cell_split_leakage == False`) and arbitrary cell-type missingness:
  - Exp O3a (Forward DNA -> 4-Channel Coupled Regulatory Density):
    Exact Woodbury masked Joint NLL, Pearson/Spearman r, CRPS, 95% Coverage, and Differential
    Cell-Type Specificity (Delta = HepG2 - K562) NLL & AUROC comparing `CNN MSE`, `Indep. Gaussian`,
    `Coupled POMA-MVN (r=3)`, and `Coupled POMA-Laplace`.
  - Exp O3b (Zero-Retraining Cross-Orientation & Cross-Cell-Type Schur Conditioning):
    (i) Observe forward-orientation activity -> Schur posterior over reverse orientation, and
    (ii) Observe K562 activity -> Schur posterior over unmeasured HepG2 cell type.
  - Exp O3c (Exact-Target 230-bp DNA Enhancer MH Design):
    Antagonistic cell-type-specific enhancer design (High HepG2, Low K562) using coupled box
    feasibility P(Z_HepG2 > tau_hi, Z_K562 < tau_lo | DNA), comparing `Exact-Target MH`,
    `Factor-Augmented MH`, `Uncorrected Gibbs`, and `Greedy`.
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

os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
from scipy.stats import pearsonr, spearmanr
from sklearn.metrics import roc_auc_score

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import RAW_DATA_DIR, RESULTS_DIR
from poma.data.download import download_multiomics
from poma.models.heads import GaussianDensityHead, LowRankMVNDensityHead, PretrainAnchoredLaplaceHead
from poma.models.spectral_heads import spectral_exact_mh_chain


DNA_ALPH = "ACGT"
DNA_LUT = np.full(256, 4, dtype=np.int64)
for _i, _ch in enumerate(DNA_ALPH):
    DNA_LUT[ord(_ch)] = _i
    DNA_LUT[ord(_ch.lower())] = _i

CHANNELS = [
    ("K562", "forward"),
    ("K562", "reverse"),
    ("HepG2", "forward"),
    ("HepG2", "reverse"),
]


def encode_dna_onehot(seqs: list[str], seq_len: int = 230) -> torch.Tensor:
    """Fast vectorized `(N, 4, seq_len)` one-hot DNA encoding."""
    n = len(seqs)
    idx = np.zeros((n, seq_len), dtype=np.int64)
    for i, s in enumerate(seqs):
        b = np.frombuffer(s[:seq_len].encode("ascii"), dtype=np.uint8)
        m = min(len(b), seq_len)
        idx[i, :m] = DNA_LUT[b[:m]]
    oh = np.zeros((n, 5, seq_len), dtype=np.float32)
    rows = np.arange(n)[:, None]
    cols = np.arange(seq_len)[None, :]
    oh[rows, idx, cols] = 1.0
    return torch.from_numpy(oh[:, :4, :])


def load_lentimpra_split(pq_path: Path) -> tuple[list[str], np.ndarray, np.ndarray]:
    """Pivot lentiMPRA parquet by `global_cre_id` into `(seqs, y (N, 4), obs_mask (N, 4))`."""
    df = pd.read_parquet(
        pq_path,
        columns=["global_cre_id", "cell_line", "adapter_orientation", "label", "sequence", "cross_cell_split_leakage"],
    )
    df = df[df["cross_cell_split_leakage"] == False].copy()
    seq_map = df.drop_duplicates("global_cre_id").set_index("global_cre_id")["sequence"]
    piv = df.pivot_table(index="global_cre_id", columns=["cell_line", "adapter_orientation"], values="label", aggfunc="mean")
    for ch in CHANNELS:
        if ch not in piv.columns:
            piv[ch] = np.nan
    piv = piv[CHANNELS]
    seqs = seq_map.loc[piv.index].tolist()
    y_raw = piv.to_numpy(dtype=np.float32)
    obs = np.isfinite(y_raw)
    y_clean = np.where(obs, y_raw, 0.0).astype(np.float32)
    return seqs, y_clean, obs


class MultiScaleDNAContextualEncoder(nn.Module):
    """Multi-scale 1D motif CNN + channel-conditioned contextualizer -> `(B, 4, H)`."""

    def __init__(self, num_channels: int = 4, hidden_dim: int = 128) -> None:
        super().__init__()
        self.conv7 = nn.Conv1d(4, 48, kernel_size=7, padding=3)
        self.conv11 = nn.Conv1d(4, 48, kernel_size=11, padding=5)
        self.conv15 = nn.Conv1d(4, 32, kernel_size=15, padding=7)
        self.bn1 = nn.BatchNorm1d(128)
        self.conv2 = nn.Conv1d(128, 128, kernel_size=5, padding=4, dilation=2)
        self.bn2 = nn.BatchNorm1d(128)
        self.pool_proj = nn.Sequential(
            nn.Linear(256, hidden_dim),
            nn.LayerNorm(hidden_dim),
            nn.GELU(),
        )
        self.ch_emb = nn.Embedding(num_channels, hidden_dim)
        self.ch_ffn = nn.Sequential(
            nn.LayerNorm(hidden_dim * 2),
            nn.Linear(hidden_dim * 2, hidden_dim),
            nn.GELU(),
            nn.Dropout(0.10),
            nn.Linear(hidden_dim, hidden_dim),
        )
        self.num_channels = num_channels

    def forward(self, x_oh: torch.Tensor) -> torch.Tensor:
        h1 = torch.cat([self.conv7(x_oh), self.conv11(x_oh), self.conv15(x_oh)], dim=1)
        h1 = F.gelu(self.bn1(h1))
        h2 = F.gelu(self.bn2(self.conv2(h1))) + h1
        pooled = torch.cat([h2.mean(dim=-1), h2.amax(dim=-1)], dim=-1)  # (B, 256)
        z = self.pool_proj(pooled)  # (B, H)
        bsz = z.shape[0]
        ch_ids = torch.arange(self.num_channels, device=x_oh.device)
        ch_e = self.ch_emb(ch_ids).unsqueeze(0).expand(bsz, -1, -1)  # (B, K, H)
        z_rep = z.unsqueeze(1).expand(-1, self.num_channels, -1)
        return z_rep + self.ch_ffn(torch.cat([z_rep, ch_e], dim=-1))


def gaussian_crps(mu: torch.Tensor, std: torch.Tensor, target: torch.Tensor, mask: torch.Tensor) -> float:
    z = (target - mu) / torch.clamp(std, min=1e-5)
    pdf = torch.exp(-0.5 * z.pow(2)) / math.sqrt(2.0 * math.pi)
    cdf = 0.5 * (1.0 + torch.erf(z / math.sqrt(2.0)))
    crps = std * (z * (2.0 * cdf - 1.0) + 2.0 * pdf - 1.0 / math.sqrt(math.pi))
    m = mask.float()
    return float((crps * m).sum().item() / max(float(m.sum().item()), 1.0))


def main() -> None:
    parser = argparse.ArgumentParser(description="Multi-Omics Track 3: lentiMPRA DNA -> Multi-Cell-Type Expression")
    parser.add_argument("--smoke-test", action="store_true", help="Fast verification pass (<25s)")
    parser.add_argument("--device", type=str, default="cuda" if torch.cuda.is_available() else "cpu")
    args = parser.parse_args()

    t0 = time.time()
    device = torch.device(args.device)
    mo_dir = download_multiomics(RAW_DATA_DIR)

    tr_seqs, tr_y, tr_m = load_lentimpra_split(mo_dir / "lentimpra_train.parquet")
    va_seqs, va_y, va_m = load_lentimpra_split(mo_dir / "lentimpra_validation.parquet")
    te_seqs, te_y, te_m = load_lentimpra_split(mo_dir / "lentimpra_test.parquet")

    # Retain ALL paired K562+HepG2 CREs in train + stratified single-cell-type CREs for fast CPU/GPU training
    rng = np.random.default_rng(2026)
    tr_both = np.where(tr_m.all(axis=1))[0]
    tr_single = np.where(~tr_m.all(axis=1))[0]
    n_single_cap = 1200 if args.smoke_test else 16000
    n_both_cap = 800 if args.smoke_test else len(tr_both)
    sel_tr = np.concatenate([
        rng.choice(tr_both, size=min(n_both_cap, len(tr_both)), replace=False),
        rng.choice(tr_single, size=min(n_single_cap, len(tr_single)), replace=False),
    ])
    rng.shuffle(sel_tr)

    tr_seqs_s = [tr_seqs[i] for i in sel_tr]
    tr_y_s, tr_m_s = tr_y[sel_tr], tr_m[sel_tr]

    # Validation cap for fast early stopping (retain all paired val CREs)
    va_both = np.where(va_m.all(axis=1))[0]
    va_single = np.where(~va_m.all(axis=1))[0]
    sel_va = np.concatenate([
        va_both,
        rng.choice(va_single, size=min(400 if args.smoke_test else 3000, len(va_single)), replace=False),
    ])
    va_seqs_s = [va_seqs[i] for i in sel_va]
    va_y_s, va_m_s = va_y[sel_va], va_m[sel_va]

    # Test set: full official test (or capped in smoke) + held-out non-train paired K562+HepG2 CREs
    if args.smoke_test:
        te_both = np.where(te_m.all(axis=1))[0]
        te_single = np.where(~te_m.all(axis=1))[0]
        sel_te = np.concatenate([te_both, rng.choice(te_single, size=min(500, len(te_single)), replace=False)])
        te_seqs_s = [te_seqs[i] for i in sel_te]
        te_y_s, te_m_s = te_y[sel_te], te_m[sel_te]
    else:
        te_seqs_s, te_y_s, te_m_s = te_seqs, te_y, te_m

    # Train-only per-channel standardization
    ch_mean = np.array([tr_y_s[tr_m_s[:, c], c].mean() for c in range(4)], dtype=np.float32)
    ch_std = np.array([max(float(tr_y_s[tr_m_s[:, c], c].std()), 1e-4) for c in range(4)], dtype=np.float32)

    z_tr = torch.from_numpy(np.where(tr_m_s, (tr_y_s - ch_mean) / ch_std, 0.0).astype(np.float32))
    z_va = torch.from_numpy(np.where(va_m_s, (va_y_s - ch_mean) / ch_std, 0.0).astype(np.float32))
    z_te = torch.from_numpy(np.where(te_m_s, (te_y_s - ch_mean) / ch_std, 0.0).astype(np.float32))
    m_tr = torch.from_numpy(tr_m_s)
    m_va = torch.from_numpy(va_m_s)
    m_te = torch.from_numpy(te_m_s)

    x_tr = encode_dna_onehot(tr_seqs_s)
    x_va = encode_dna_onehot(va_seqs_s)
    x_te = encode_dna_onehot(te_seqs_s)

    print(
        f"[Multi-Omics Track 3: lentiMPRA] train={len(tr_seqs_s)} (paired={int(tr_m_s.all(1).sum())}), "
        f"val={len(va_seqs_s)}, test={len(te_seqs_s)} (paired={int(te_m_s.all(1).sum())}) on {device}."
    )

    epochs = 6 if args.smoke_test else 22
    batch_size = 160
    hidden_dim = 128

    models: dict[str, tuple[MultiScaleDNAContextualEncoder, nn.Module]] = {}
    exp_o3a: dict[str, dict[str, float]] = {}

    # Paired held-out CREs across val+test (strictly zero overlap with train) for cross-cell-type Schur & differential specificity
    paired_va_idx = np.where(va_m_s.all(axis=1))[0]
    paired_te_idx = np.where(te_m_s.all(axis=1))[0]
    x_pair = torch.cat([x_va[paired_va_idx], x_te[paired_te_idx]], dim=0)
    z_pair = torch.cat([z_va[paired_va_idx], z_te[paired_te_idx]], dim=0)

    for m_name in ["cnn_mse", "indep_gauss", "coupled_poma_mvn"]:
        torch.manual_seed(42)
        enc = MultiScaleDNAContextualEncoder(num_channels=4, hidden_dim=hidden_dim).to(device)
        if m_name == "cnn_mse":
            hd: nn.Module = nn.Linear(hidden_dim, 1).to(device)
        elif m_name == "indep_gauss":
            hd = GaussianDensityHead(hidden_dim=hidden_dim, min_var=2e-2, max_var=12.0).to(device)
        else:
            hd = LowRankMVNDensityHead(hidden_dim=hidden_dim, rank=3, min_var=2e-2, max_var=12.0).to(device)

        params = list(enc.parameters()) + list(hd.parameters())
        opt = torch.optim.AdamW(params, lr=1.5e-3, weight_decay=2e-4)
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)

        best_val = float("inf")
        best_st = None
        for ep in range(epochs):
            enc.train()
            hd.train()
            perm = torch.randperm(len(x_tr))
            for i in range(0, len(x_tr), batch_size):
                b = perm[i : i + batch_size]
                hb = enc(x_tr[b].to(device))
                zb = z_tr[b].to(device)
                mb = m_tr[b].to(device)
                if m_name == "cnn_mse":
                    pr = hd(hb).squeeze(-1)
                    loss = ((pr - zb).pow(2) * mb.float()).sum() / torch.clamp(mb.float().sum(), min=1.0)
                elif m_name == "indep_gauss":
                    lp = hd.log_prob(hb, zb) * mb.float()
                    loss = -(lp.sum(dim=-1) / torch.clamp(mb.float().sum(dim=-1), min=1.0)).mean()
                else:
                    loss = -hd.log_prob_masked(hb, zb, obs_mask=mb, normalize_by_count=True).mean()
                opt.zero_grad()
                loss.backward()
                torch.nn.utils.clip_grad_norm_(params, 2.0)
                opt.step()
            sched.step()

            if (ep + 1) % 3 == 0 or ep == epochs - 1:
                enc.eval()
                hd.eval()
                v_losses = []
                with torch.no_grad():
                    for i in range(0, len(x_va), 256):
                        hv = enc(x_va[i : i + 256].to(device))
                        zv = z_va[i : i + 256].to(device)
                        mv = m_va[i : i + 256].to(device)
                        if m_name == "cnn_mse":
                            vl = (((hd(hv).squeeze(-1) - zv).pow(2) * mv.float()).sum() / torch.clamp(mv.float().sum(), min=1.0)).item()
                        elif m_name == "indep_gauss":
                            vl = (-(hd.log_prob(hv, zv) * mv.float()).sum() / torch.clamp(mv.float().sum(), min=1.0)).item()
                        else:
                            vl = (-hd.log_prob_masked(hv, zv, obs_mask=mv, normalize_by_count=True).mean()).item()
                        v_losses.append(float(vl))
                mv_l = float(np.mean(v_losses))
                if mv_l < best_val:
                    best_val = mv_l
                    best_st = (
                        {k: v.detach().cpu().clone() for k, v in enc.state_dict().items()},
                        {k: v.detach().cpu().clone() for k, v in hd.state_dict().items()},
                    )

        if best_st is not None:
            enc.load_state_dict(best_st[0])
            hd.load_state_dict(best_st[1])
        enc.eval()
        hd.eval()
        models[m_name] = (enc, hd)

    # Fit PretrainAnchoredLaplaceHead on validation fold for `coupled_poma_mvn`
    enc_mvn, hd_mvn = models["coupled_poma_mvn"]
    assert isinstance(hd_mvn, LowRankMVNDensityHead)
    lap = PretrainAnchoredLaplaceHead(hd_mvn, prior_precision=2.5).to(device)
    with torch.no_grad():
        h_va_all = torch.cat([enc_mvn(x_va[i : i + 256].to(device)) for i in range(0, len(x_va), 256)], dim=0)
    lap.fit_laplace(h_va_all, z_va.to(device), m_va.to(device), update_mean=False, calibrate_scale=True)

    # Evaluate Exp O3a across all 4 methods on official test set + paired differential specificity
    for m_key in ["cnn_mse", "indep_gauss", "coupled_poma_mvn", "coupled_poma_laplace"]:
        enc = enc_mvn if m_key == "coupled_poma_laplace" else models[m_key][0]
        hd = lap if m_key == "coupled_poma_laplace" else models[m_key][1]
        mu_chunks, std_chunks, jnll_chunks = [], [], []
        with torch.no_grad():
            for i in range(0, len(x_te), 256):
                ht = enc(x_te[i : i + 256].to(device))
                zt = z_te[i : i + 256].to(device)
                mt = m_te[i : i + 256].to(device)
                if m_key == "cnn_mse":
                    mu_b = hd(ht).squeeze(-1)
                    std_b = torch.ones_like(mu_b)
                    lp_b = -0.5 * ((zt - mu_b).pow(2) + math.log(2.0 * math.pi)) * mt.float()
                    jnll_b = -(lp_b.sum(dim=-1) / torch.clamp(mt.float().sum(dim=-1), min=1.0))
                elif m_key == "indep_gauss":
                    mu_b, var_b = hd(ht)
                    std_b = torch.sqrt(var_b)
                    lp_b = hd.log_prob(ht, zt) * mt.float()
                    jnll_b = -(lp_b.sum(dim=-1) / torch.clamp(mt.float().sum(dim=-1), min=1.0))
                elif m_key == "coupled_poma_mvn":
                    mu_b, dv_b, u_b = hd(ht)
                    std_b = torch.sqrt(dv_b + u_b.pow(2).sum(dim=-1))
                    jnll_b = -hd.log_prob_masked(ht, zt, obs_mask=mt, normalize_by_count=True)
                else:
                    dec = lap.decompose_uncertainty(ht)
                    mu_b = dec["mu"]
                    std_b = torch.sqrt(dec["total_var"])
                    jnll_b = -lap.log_prob_masked(ht, zt, obs_mask=mt, normalize_by_count=True)
                mu_chunks.append(mu_b.cpu())
                std_chunks.append(std_b.cpu())
                jnll_chunks.append(jnll_b.cpu())

        mu_te = torch.cat(mu_chunks, dim=0)
        std_te = torch.cat(std_chunks, dim=0)
        jnll_all = torch.cat(jnll_chunks, dim=0)

        p_list, r_list = [], []
        for c in range(4):
            idx_c = m_te[:, c].numpy()
            if idx_c.sum() > 10:
                p_list.append(float(pearsonr(mu_te[idx_c, c].numpy(), z_te[idx_c, c].numpy()).statistic))
                r_list.append(float(spearmanr(mu_te[idx_c, c].numpy(), z_te[idx_c, c].numpy()).statistic))

        cov95 = float((((z_te - mu_te).abs() <= 1.96 * std_te).float() * m_te.float()).sum().item() / m_te.float().sum().item())
        crps_v = gaussian_crps(mu_te, std_te, z_te, m_te)

        # Differential cell-type specificity: Delta = mean(HepG2) - mean(K562) on held-out paired CREs
        # Contrast vector w = [-0.5, -0.5, +0.5, +0.5] -> Var(w^T Z) = w^T Sigma w!
        w_diff = torch.tensor([-0.5, -0.5, 0.5, 0.5], device=device)
        with torch.no_grad():
            hp = enc(x_pair.to(device))
            zp = z_pair.to(device)
            true_diff = (zp @ w_diff).cpu().numpy()
            if m_key == "cnn_mse":
                mp = hd(hp).squeeze(-1)
                pred_diff = (mp @ w_diff).cpu().numpy()
                diff_var = np.full_like(pred_diff, float(w_diff.pow(2).sum().item()))
            elif m_key == "indep_gauss":
                mp, vp = hd(hp)
                pred_diff = (mp @ w_diff).cpu().numpy()
                diff_var = (vp @ w_diff.pow(2)).cpu().numpy()
            elif m_key == "coupled_poma_mvn":
                mp, dvp, up = hd(hp)
                pred_diff = (mp @ w_diff).cpu().numpy()
                # Exact w^T (D + U U^T) w = sum w_k^2 d_k + ||U^T w||_2^2
                utw = torch.einsum("bkr,k->br", up, w_diff)
                diff_var = (dvp @ w_diff.pow(2) + utw.pow(2).sum(dim=-1)).cpu().numpy()
            else:
                dec_p = lap.decompose_uncertainty(hp)
                mp = dec_p["mu"]
                pred_diff = (mp @ w_diff).cpu().numpy()
                utw = torch.einsum("bkr,k->br", dec_p["u_total"], w_diff)
                diff_var = (dec_p["diag_var"] @ w_diff.pow(2) + utw.pow(2).sum(dim=-1)).cpu().numpy()

            diff_var = np.clip(diff_var, 1e-4, None)
            diff_nll = float((0.5 * ((true_diff - pred_diff) ** 2 / diff_var + np.log(diff_var) + math.log(2 * math.pi))).mean())
            diff_auc = float(roc_auc_score((true_diff > 0.5).astype(int), pred_diff)) if (true_diff > 0.5).sum() >= 5 else 0.5

        exp_o3a[m_key] = {
            "masked_joint_nll": float(jnll_all.mean().item()),
            "masked_joint_nll_se": float(jnll_all.std(unbiased=False).item() / math.sqrt(len(jnll_all))),
            "mean_pearson": float(np.mean(p_list)),
            "mean_spearman": float(np.mean(r_list)),
            "crps": crps_v,
            "cov95": cov95,
            "diff_specificity_nll": diff_nll,
            "diff_specificity_auroc": diff_auc,
        }

    # Exp O3b: Zero-Retraining Schur Conditioning (1) Forward -> Reverse orientation, (2) K562 -> HepG2 cell type
    with torch.no_grad():
        # (1) Forward (ch 0,2) -> Reverse (ch 1,3) on test CREs with both orientations observed
        both_k562 = (m_te[:, 0] & m_te[:, 1]).nonzero(as_tuple=False).squeeze(-1)
        both_hepg2 = (m_te[:, 2] & m_te[:, 3]).nonzero(as_tuple=False).squeeze(-1)
        n_ori = min(len(both_k562), 1500)
        idx_ori = both_k562[:n_ori]
        h_ori = enc_mvn(x_te[idx_ori].to(device))
        z_ori = z_te[idx_ori].to(device)
        mu0_ori, dv0_ori, u0_ori = hd_mvn(h_ori)
        var0_ori = dv0_ori + u0_ori.pow(2).sum(dim=-1)
        obs_fwd = torch.zeros_like(z_ori, dtype=torch.bool)
        obs_fwd[:, 0] = True  # Observe K562 forward -> predict K562 reverse!
        pm_ori, pv_ori = hd_mvn.conditional_posterior(h_ori, z_ori, obs_fwd)

        ori_0_mae = float((z_ori[:, 1] - mu0_ori[:, 1]).abs().mean().item())
        ori_s_mae = float((z_ori[:, 1] - pm_ori[:, 1]).abs().mean().item())
        ori_0_nll = float((0.5 * ((z_ori[:, 1] - mu0_ori[:, 1]).pow(2) / var0_ori[:, 1] + var0_ori[:, 1].log() + math.log(2 * math.pi))).mean().item())
        ori_s_nll = float((0.5 * ((z_ori[:, 1] - pm_ori[:, 1]).pow(2) / pv_ori[:, 1] + pv_ori[:, 1].log() + math.log(2 * math.pi))).mean().item())

        # (2) Cross-Cell-Type Schur: Observe K562 (ch 0, 1) -> predict HepG2 (ch 2, 3) on held-out paired CREs
        hp_all = enc_mvn(x_pair.to(device))
        zp_all = z_pair.to(device)
        mu0_p, dv0_p, u0_p = hd_mvn(hp_all)
        var0_p = dv0_p + u0_p.pow(2).sum(dim=-1)
        obs_k562 = torch.zeros_like(zp_all, dtype=torch.bool)
        obs_k562[:, :2] = True
        pm_hep, pv_hep = hd_mvn.conditional_posterior(hp_all, zp_all, obs_k562)

        hep_0_mae = float((zp_all[:, 2:] - mu0_p[:, 2:]).abs().mean().item())
        hep_s_mae = float((zp_all[:, 2:] - pm_hep[:, 2:]).abs().mean().item())
        hep_0_nll = float((0.5 * ((zp_all[:, 2:] - mu0_p[:, 2:]).pow(2) / var0_p[:, 2:] + var0_p[:, 2:].log() + math.log(2 * math.pi))).mean().item())
        hep_s_nll = float((0.5 * ((zp_all[:, 2:] - pm_hep[:, 2:]).pow(2) / pv_hep[:, 2:] + pv_hep[:, 2:].log() + math.log(2 * math.pi))).mean().item())
        hep_0_r = float(pearsonr(mu0_p[:, 2:].mean(dim=-1).cpu().numpy(), zp_all[:, 2:].mean(dim=-1).cpu().numpy()).statistic)
        hep_s_r = float(pearsonr(pm_hep[:, 2:].mean(dim=-1).cpu().numpy(), zp_all[:, 2:].mean(dim=-1).cpu().numpy()).statistic)

    exp_o3b_schur = {
        "fwd_to_rev_orientation": {
            "n_cres": int(n_ori),
            "marginal_0_obs": {"mae": ori_0_mae, "nll": ori_0_nll},
            "schur_given_fwd": {"mae": ori_s_mae, "nll": ori_s_nll},
        },
        "k562_to_hepg2_cross_celltype": {
            "n_paired_cres": int(len(x_pair)),
            "marginal_0_obs": {"mae": hep_0_mae, "nll": hep_0_nll, "pearson": hep_0_r},
            "schur_given_k562": {"mae": hep_s_mae, "nll": hep_s_nll, "pearson": hep_s_r},
        },
    }

    # Exp O3c: Exact-Target 230-bp DNA Enhancer MH Design (Antagonistic: High HepG2 > 1.0z, Low K562 < 0.0z)
    n_seeds_mh = 6 if args.smoke_test else 20
    n_steps_mh = 30 if args.smoke_test else 80
    # Target box: K562 in [-inf, 0.0], HepG2 in [+1.0, +inf]
    box_lo = torch.tensor([-10.0, -10.0, 1.0, 1.0], device=device)
    box_hi = torch.tensor([0.0, 0.0, 10.0, 10.0], device=device)
    mh_records: dict[str, list[dict[str, float]]] = {
        "exact_mh": [],
        "factor_augmented_mh": [],
        "uncorrected_gibbs": [],
        "greedy_search": [],
    }

    # Pick K562-active / neutral test sequences as challenging starting seeds
    seed_pool = [te_seqs_s[i] for i in range(min(len(te_seqs_s), 500)) if len(te_seqs_s[i]) == 230]
    for qi in range(min(n_seeds_mh, len(seed_pool))):
        seed_dna = seed_pool[qi]
        # Edit a 40-bp core regulatory window (positions 95..135) preserving flanking context & GC stability
        win_lo, win_hi = 95, 135

        gen_qmc = torch.Generator(device=device).manual_seed(202607)
        xi_half = torch.randn((16, 3), generator=gen_qmc, device=device)
        eta_qmc = torch.cat([xi_half, -xi_half], dim=0)  # (32, 3) antithetic CRN

        def _box_log_prob(dna_list: list[str]) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
            xb = encode_dna_onehot(dna_list).to(device)
            with torch.no_grad():
                hb = enc_mvn(xb)
                mu_b, dv_b, u_b = hd_mvn(hb)  # (B, 4), (B, 4), (B, 4, 3)
                std_b = torch.sqrt(dv_b).unsqueeze(0)  # (1, B, 4)
                # Rao-Blackwellized coupled box probability: E_eta[prod_k (Phi(hi) - Phi(lo))]
                shift = torch.einsum("bkr,mr->mbk", u_b, eta_qmc)  # (M, B, 4)
                smu = mu_b.unsqueeze(0) + shift
                p_hi = 0.5 * (1.0 + torch.erf((box_hi - smu) / (std_b * math.sqrt(2.0))))
                p_lo = 0.5 * (1.0 + torch.erf((box_lo - smu) / (std_b * math.sqrt(2.0))))
                log_prod = torch.log(torch.clamp(p_hi - p_lo, min=1e-12)).sum(dim=-1)  # (M, B)
                lp_box = torch.logsumexp(log_prod, dim=0) - math.log(eta_qmc.shape[0])
                hepg2_m = mu_b[:, 2:].mean(dim=-1)
                k562_m = mu_b[:, :2].mean(dim=-1)
            # Soft GC-content naturalness prior around 48%
            gc_pen = torch.tensor(
                [-12.0 * (((s.count("G") + s.count("C")) / 230.0) - 0.48) ** 2 for s in dna_list],
                device=device,
                dtype=torch.float32,
            )
            return lp_box + gc_pen, hepg2_m, k562_m

        def _log_target_dna(states: list[object]) -> torch.Tensor:
            lp, _, _ = _box_log_prob([str(s) for s in states])
            return lp

        def _propose_dna(curr: object, gen: torch.Generator) -> tuple[object, float]:
            arr = list(str(curr))
            # Symmetric 2-nt motif mutation inside core window
            for _ in range(2):
                pos = int(torch.randint(win_lo, win_hi, (1,), generator=gen).item())
                arr[pos] = DNA_ALPH[int(torch.randint(0, 4, (1,), generator=gen).item())]
            return "".join(arr), 0.0

        s_lp0, s_hep0, s_k562_0 = _box_log_prob([seed_dna])
        seed_spec = float((s_hep0 - s_k562_0)[0].item())

        r_mh = spectral_exact_mh_chain(seed_dna, _propose_dna, _log_target_dna, n_steps=n_steps_mh, mh_correct=True, rng_seed=800 + qi)
        r_ug = spectral_exact_mh_chain(seed_dna, _propose_dna, _log_target_dna, n_steps=n_steps_mh, mh_correct=False, rng_seed=800 + qi)

        # Collapsed Factor-Augmented MH (Theorem 2.4!)
        gen_fa = torch.Generator().manual_seed(900 + qi)
        curr_s = seed_dna
        eta = torch.randn((1, 3), generator=gen_fa).to(device)

        def _fa_cond_lp(seq_s: str, eta_v: torch.Tensor) -> float:
            xb = encode_dna_onehot([seq_s]).to(device)
            with torch.no_grad():
                mu_b, dv_b, u_b = hd_mvn(enc_mvn(xb))
                smu = mu_b + torch.bmm(u_b, eta_v.unsqueeze(-1)).squeeze(-1)
                std = torch.sqrt(dv_b)
                p_hi = 0.5 * (1.0 + torch.erf((box_hi - smu) / (std * math.sqrt(2.0))))
                p_lo = 0.5 * (1.0 + torch.erf((box_lo - smu) / (std * math.sqrt(2.0))))
                lp = torch.log(torch.clamp(p_hi - p_lo, min=1e-12)).sum().item()
            gc = (seq_s.count("G") + seq_s.count("C")) / 230.0
            return float(lp - 12.0 * (gc - 0.48) ** 2)

        curr_flp = _fa_cond_lp(curr_s, eta)
        best_fa_s = curr_s
        best_fa_lp = float(s_lp0[0].item())
        fa_trace = []
        for _ in range(n_steps_mh):
            xi = torch.randn((1, 3), generator=gen_fa).to(device)
            eta_p = math.sqrt(0.85) * eta + math.sqrt(0.15) * xi
            prop_s, _ = _propose_dna(curr_s, gen_fa)
            prop_flp = _fa_cond_lp(str(prop_s), eta_p)
            if math.log(max(float(torch.rand((), generator=gen_fa).item()), 1e-12)) < min(0.0, prop_flp - curr_flp):
                curr_s = str(prop_s)
                eta = eta_p
                curr_flp = prop_flp
            mlp = float(_log_target_dna([curr_s])[0].item())
            fa_trace.append(mlp)
            if mlp > best_fa_lp:
                best_fa_lp = mlp
                best_fa_s = curr_s

        # Greedy comparator
        gen_gr = torch.Generator().manual_seed(800 + qi)
        curr_gr = seed_dna
        best_gr_lp = float(s_lp0[0].item())
        gr_trace = []
        for _ in range(n_steps_mh):
            prop_gr, _ = _propose_dna(curr_gr, gen_gr)
            plp = float(_log_target_dna([prop_gr])[0].item())
            if plp >= best_gr_lp:
                curr_gr = str(prop_gr)
                best_gr_lp = plp
            gr_trace.append(best_gr_lp)

        for tag_m, bseq, blp, mlp_m in [
            ("exact_mh", str(r_mh["best_state"]), float(r_mh["best_log_target"]), float(r_mh["mean_log_target"])),
            ("factor_augmented_mh", best_fa_s, best_fa_lp, float(np.mean(fa_trace))),
            ("uncorrected_gibbs", str(r_ug["best_state"]), float(r_ug["best_log_target"]), float(r_ug["mean_log_target"])),
            ("greedy_search", curr_gr, best_gr_lp, float(np.mean(gr_trace))),
        ]:
            _, b_hep, b_k562 = _box_log_prob([bseq])
            b_spec = float((b_hep - b_k562)[0].item())
            mh_records[tag_m].append(
                {
                    "best_log_target": blp,
                    "mean_log_target": mlp_m,
                    "best_hepg2_z": float(b_hep[0].item()),
                    "best_k562_z": float(b_k562[0].item()),
                    "specificity_gain": b_spec - seed_spec,
                    "box_hit": 1.0 if (float(b_hep[0].item()) > 1.0 and float(b_k562[0].item()) < 0.0) else 0.0,
                }
            )

    def _agg(d: dict[str, list[dict[str, float]]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, lst in d.items():
            out[k] = {m: float(np.mean([r[m] for r in lst])) for m in lst[0]}
            for m in lst[0]:
                out[k][f"{m}_se"] = float(np.std([r[m] for r in lst], ddof=0) / math.sqrt(len(lst)))
        return out

    final_res = {
        "config": {
            "smoke_test": args.smoke_test,
            "device": str(device),
            "n_train_cres": len(tr_seqs_s),
            "n_val_cres": len(va_seqs_s),
            "n_test_cres": len(te_seqs_s),
            "n_paired_eval_cres": int(len(x_pair)),
            "k_channels": 4,
            "elapsed_sec": time.time() - t0,
        },
        "exp_o3a_forward_and_differential_specificity": exp_o3a,
        "exp_o3b_zero_retraining_schur": exp_o3b_schur,
        "exp_o3c_dna_enhancer_mh_design": _agg(mh_records),
    }

    out_path = RESULTS_DIR / (
        "multiomics_track3_smoke.json" if args.smoke_test else "multiomics_track3_lentimpra.json"
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(final_res, indent=2), encoding="utf-8")
    print(f"[Multi-Omics Track 3] Saved results to {out_path} in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
