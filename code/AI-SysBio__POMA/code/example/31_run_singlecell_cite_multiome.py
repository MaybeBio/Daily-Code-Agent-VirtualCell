#!/usr/bin/env python3
"""Multi-Omics Track 1: Single-Cell Multi-Omics (`OpenProblems` NeurIPS 2021 BMMC `GSE194122`).

Evaluates POMA (`LowRankMVNDensityHead`, `PretrainAnchoredLaplaceHead`, `CoupledTobitSpectralHead`,
`SpectralContextualEncoder`) on BOTH official OpenProblems single-cell multimodal benchmarks under
strict unseen-site donor splits (train/val on Sites 1-3, test on completely held-out Site 4):

  Part 1 — `CITE-seq` (`scRNA-seq` <-> `134` Surface Protein ADTs, 90,261 BMMC cells):
    - Exp O1a (Forward `scRNA-seq -> 134 Surface Proteins` on unseen Site 4):
      Joint NLL, Pearson r, Spearman rho, RMSE, and CRPS across `Ridge`, `MLP MSE`,
      `Indep. Gaussian`, `Coupled POMA-MVN (r=12)`, and `Coupled POMA-Laplace`.
    - Exp O1b (Zero-Retraining Flow-Cytometry Panel Schur Conditioning):
      Observe 20 canonical flow-cytometry surface markers (CD3, CD4, CD8, CD14, CD19, CD34, CD56,
      HLA-DR, etc.) -> zero-retraining Schur posterior over the remaining 114 unmeasured proteins.
    - Exp O1c (Cross-Site Donor Shift `k=32` `POMA-Laplace` Calibration & Bidirectional `Match Modality`):
      (i) Closed-form `k=32` unseen-site calibration (`POMA-Laplace` vs. zero-shot vs. gradient FT), and
      (ii) Official OpenProblems cell-to-cell matching (`ADT -> scRNA-seq` across 256 unseen-site cells):
           `Coupled POMA-PMI` vs. `CLIP-SingleCell Contrastive` vs. `Cosine` vs. `Indep. Gaussian`.

  Part 2 — `10x Multiome` (`scRNA-seq` <-> `scATAC-seq`, 69,249 BMMC cells, K = 512 genomic-ordered ATAC peaks):
    - Exp O1d (Forward Sparse Chromatin Accessibility & Bidirectional `ATAC -> RNA` Matching):
      Compare `MLP MSE`, `Indep. Gaussian`, `Indep. Tobit`, and `Coupled POMA-Tobit (r=16)` on >85%
      sparse chromatin accessibility (Censored Joint NLL, Zero-Peak ECE, Open-Peak AUROC, and
      bidirectional `ATAC -> RNA` cell-matching Hit@5 / Hit@20).
"""

from __future__ import annotations

import argparse
import copy
import gzip
import json
import math
import os
import shutil
import sys
import time
from pathlib import Path
from typing import Any

os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")

import anndata as ad
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
from scipy.sparse import issparse
from scipy.stats import pearsonr, spearmanr
from sklearn.decomposition import TruncatedSVD
from sklearn.linear_model import Ridge
from sklearn.metrics import roc_auc_score

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import RAW_DATA_DIR, RESULTS_DIR
from poma.data.download import download_multiomics
from poma.models.heads import GaussianDensityHead, LowRankMVNDensityHead, PretrainAnchoredLaplaceHead
from poma.models.spectral_heads import CoupledTobitSpectralHead, SpectralContextualEncoder


CANONICAL_FLOW_PANEL = [
    "CD3", "CD4", "CD8", "CD14", "CD16", "CD19", "CD25", "CD27", "CD33", "CD34",
    "CD38", "CD44", "CD45RA", "CD45RO", "CD56", "CD86", "CD11c", "CD123", "CD7", "HLA-DR",
]


def ensure_uncompressed(gz_path: Path) -> Path:
    out_p = gz_path.with_suffix("")
    if not out_p.exists():
        with gzip.open(gz_path, "rb") as fin, open(out_p, "wb") as fout:
            shutil.copyfileobj(fin, fout)
    return out_p


def gaussian_crps(mu: torch.Tensor, std: torch.Tensor, target: torch.Tensor) -> float:
    z = (target - mu) / torch.clamp(std, min=1e-5)
    pdf = torch.exp(-0.5 * z.pow(2)) / math.sqrt(2.0 * math.pi)
    cdf = 0.5 * (1.0 + torch.erf(z / math.sqrt(2.0)))
    crps = std * (z * (2.0 * cdf - 1.0) + 2.0 * pdf - 1.0 / math.sqrt(math.pi))
    return float(crps.mean().item())


class MultiChannelOmicsEncoder(nn.Module):
    """Fast, expressive cell-state encoder mapping `(B, D_in)` -> `(B, K, hidden_dim)` for
    named biological modalities (surface proteins, ATAC peaks, tumor proteins) where each
    channel `k` has both shared latent-program factors and channel-specific linear/nonlinear loadings."""

    def __init__(self, in_dim: int, num_channels: int, hidden_dim: int = 96, rank_in: int = 48) -> None:
        super().__init__()
        self.in_norm = nn.LayerNorm(in_dim)
        self.trunk = nn.Sequential(
            nn.Linear(in_dim, 256),
            nn.LayerNorm(256),
            nn.GELU(),
            nn.Dropout(0.10),
            nn.Linear(256, rank_in),
            nn.GELU(),
        )
        # Channel-specific projection from cell latent z (B, rank_in) -> (B, K, hidden_dim) via low-rank factorization
        self.ch_load = nn.Parameter(torch.randn(num_channels, rank_in, 16) * (1.0 / math.sqrt(rank_in)))
        self.to_h = nn.Linear(16 + rank_in, hidden_dim)
        self.ch_bias = nn.Parameter(torch.zeros(1, num_channels, hidden_dim))
        self.out_norm = nn.LayerNorm(hidden_dim)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        z = self.trunk(self.in_norm(x))  # (B, R)
        # Channel-specific bilinear interaction: (B, K, 16)
        ch_spec = torch.einsum("br,krd->bkd", z, self.ch_load)
        z_rep = z.unsqueeze(1).expand(-1, ch_spec.shape[1], -1)
        h = self.to_h(torch.cat([ch_spec, z_rep], dim=-1)) + self.ch_bias
        return self.out_norm(h)


class ClipSingleCellContrastive(nn.Module):
    """Symmetric InfoNCE latent contrastive baseline for single-cell modality matching."""

    def __init__(self, x_dim: int, y_dim: int, proj_dim: int = 128) -> None:
        super().__init__()
        self.enc_x = nn.Sequential(nn.LayerNorm(x_dim), nn.Linear(x_dim, 256), nn.GELU(), nn.Linear(256, proj_dim))
        self.enc_y = nn.Sequential(nn.LayerNorm(y_dim), nn.Linear(y_dim, 256), nn.GELU(), nn.Linear(256, proj_dim))
        self.logit_scale = nn.Parameter(torch.tensor(math.log(14.0)))

    def forward_emb(self, x: torch.Tensor, y: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        return F.normalize(self.enc_x(x), dim=-1), F.normalize(self.enc_y(y), dim=-1)

    def loss(self, x: torch.Tensor, y: torch.Tensor) -> torch.Tensor:
        zx, zy = self.forward_emb(x, y)
        logits = torch.clamp(self.logit_scale.exp(), max=50.0) * (zx @ zy.T)
        lbl = torch.arange(x.shape[0], device=x.device)
        return 0.5 * (F.cross_entropy(logits, lbl) + F.cross_entropy(logits.T, lbl))


def run_cite_seq(mo_dir: Path, device: torch.device, smoke: bool = False) -> dict[str, Any]:
    h5_p = ensure_uncompressed(mo_dir / "bmmc_cite_processed.h5ad.gz")
    adata = ad.read_h5ad(h5_p)

    gex_mask = (adata.var["feature_types"] == "GEX").to_numpy()
    adt_mask = (adata.var["feature_types"] == "ADT").to_numpy()
    adt_names = adata.var_names[adt_mask].tolist()
    sites = adata.obs["Site"].astype(str).to_numpy()

    rng = np.random.default_rng(2026)
    tr_pool = np.where(np.isin(sites, ["site1", "site2"]))[0]
    va_pool = np.where(sites == "site3")[0]
    te_pool = np.where(sites == "site4")[0]  # Completely unseen sequencing site & donors!

    n_tr = 1200 if smoke else 10000
    n_va = 400 if smoke else 2500
    n_te = 500 if smoke else 3500
    tr_idx = rng.choice(tr_pool, size=min(n_tr, len(tr_pool)), replace=False)
    va_idx = rng.choice(va_pool, size=min(n_va, len(va_pool)), replace=False)
    te_idx = rng.choice(te_pool, size=min(n_te, len(te_pool)), replace=False)

    def _slice_x_y(idx: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        xg = adata.X[idx][:, gex_mask]
        ya = adata.X[idx][:, adt_mask]
        return (xg.toarray() if issparse(xg) else np.asarray(xg)).astype(np.float32), (
            ya.toarray() if issparse(ya) else np.asarray(ya)
        ).astype(np.float32)

    x_tr_raw, y_tr_raw = _slice_x_y(tr_idx)
    x_va_raw, y_va_raw = _slice_x_y(va_idx)
    x_te_raw, y_te_raw = _slice_x_y(te_idx)
    del adata

    # Train-only TruncatedSVD (128 PCs) on GEX + train-only ADT standardization (zero transductive leakage!)
    svd = TruncatedSVD(n_components=128, random_state=42)
    x_tr_np = svd.fit_transform(x_tr_raw).astype(np.float32)
    x_va_np = svd.transform(x_va_raw).astype(np.float32)
    x_te_np = svd.transform(x_te_raw).astype(np.float32)

    ym = y_tr_raw.mean(axis=0, keepdims=True)
    ys = np.clip(y_tr_raw.std(axis=0, keepdims=True), 1e-4, None)
    z_tr = torch.from_numpy((y_tr_raw - ym) / ys)
    z_va = torch.from_numpy((y_va_raw - ym) / ys)
    z_te = torch.from_numpy((y_te_raw - ym) / ys)
    x_tr = torch.from_numpy(x_tr_np)
    x_va = torch.from_numpy(x_va_np)
    x_te = torch.from_numpy(x_te_np)
    k_adt = z_tr.shape[1]

    print(f"[Track 1a: CITE-seq] Unseen-site split (train Sites 1-2={len(x_tr)}, val Site 3={len(x_va)}, test Site 4={len(x_te)}, K={k_adt} ADTs).")

    # 1. Ridge baseline
    ridge = Ridge(alpha=50.0)
    ridge.fit(x_tr_np, z_tr.numpy())
    pr_r = ridge.predict(x_te_np)
    res_var_r = np.clip(np.var(z_va.numpy() - ridge.predict(x_va_np), axis=0, keepdims=True), 1e-2, None)
    r_nll = float((0.5 * ((z_te.numpy() - pr_r) ** 2 / res_var_r + np.log(res_var_r) + math.log(2 * math.pi))).mean())
    r_pear = float(np.nanmean([pearsonr(pr_r[:, j], z_te.numpy()[:, j]).statistic for j in range(k_adt)]))
    r_spear = float(np.nanmean([spearmanr(pr_r[:, j], z_te.numpy()[:, j]).statistic for j in range(k_adt)]))
    r_rmse = float(np.sqrt(np.mean((pr_r - z_te.numpy()) ** 2)))
    r_crps = gaussian_crps(torch.from_numpy(pr_r), torch.from_numpy(np.sqrt(res_var_r)).expand_as(z_te), z_te)

    o1a_metrics: dict[str, dict[str, float]] = {
        "ridge_linear": {"joint_nll": r_nll, "pearson": r_pear, "spearman": r_spear, "rmse": r_rmse, "crps": r_crps}
    }

    epochs = 8 if smoke else 26
    batch_size = 160
    hidden_dim = 96
    trained: dict[str, tuple[nn.Module, nn.Module]] = {}

    for m_name in ["mlp_mse", "indep_gauss", "coupled_poma_mvn"]:
        torch.manual_seed(42)
        enc = MultiChannelOmicsEncoder(in_dim=128, num_channels=k_adt, hidden_dim=hidden_dim, rank_in=48).to(device)
        if m_name == "mlp_mse":
            hd: nn.Module = nn.Linear(hidden_dim, 1).to(device)
        elif m_name == "indep_gauss":
            hd = GaussianDensityHead(hidden_dim=hidden_dim, min_var=2e-2, max_var=16.0).to(device)
        else:
            hd = LowRankMVNDensityHead(hidden_dim=hidden_dim, rank=12, min_var=2e-2, max_var=16.0).to(device)

        params = list(enc.parameters()) + list(hd.parameters())
        opt = torch.optim.AdamW(params, lr=1.5e-3, weight_decay=2e-4)
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)
        best_v, best_st = float("inf"), None

        for ep in range(epochs):
            enc.train()
            hd.train()
            perm = torch.randperm(len(x_tr))
            for i in range(0, len(x_tr), batch_size):
                b = perm[i : i + batch_size]
                hb = enc(x_tr[b].to(device))
                zb = z_tr[b].to(device)
                if m_name == "mlp_mse":
                    loss = F.mse_loss(hd(hb).squeeze(-1), zb)
                elif m_name == "indep_gauss":
                    loss = -hd.log_prob(hb, zb).mean()
                else:
                    loss = -hd.log_prob_masked(hb, zb, normalize_by_count=True).mean()
                opt.zero_grad()
                loss.backward()
                torch.nn.utils.clip_grad_norm_(params, 2.0)
                opt.step()
            sched.step()

            if (ep + 1) % 4 == 0 or ep == epochs - 1:
                enc.eval()
                hd.eval()
                with torch.no_grad():
                    hv = enc(x_va.to(device))
                    zv = z_va.to(device)
                    if m_name == "mlp_mse":
                        vl = float(F.mse_loss(hd(hv).squeeze(-1), zv).item())
                    elif m_name == "indep_gauss":
                        vl = float((-hd.log_prob(hv, zv).mean()).item())
                    else:
                        vl = float((-hd.log_prob_masked(hv, zv, normalize_by_count=True).mean()).item())
                if vl < best_v:
                    best_v = vl
                    best_st = (
                        {k: v.detach().cpu().clone() for k, v in enc.state_dict().items()},
                        {k: v.detach().cpu().clone() for k, v in hd.state_dict().items()},
                    )

        if best_st is not None:
            enc.load_state_dict(best_st[0])
            hd.load_state_dict(best_st[1])
        enc.eval()
        hd.eval()
        trained[m_name] = (enc, hd)

    enc_mvn, hd_mvn = trained["coupled_poma_mvn"]
    assert isinstance(hd_mvn, LowRankMVNDensityHead)
    lap = PretrainAnchoredLaplaceHead(hd_mvn, prior_precision=2.5).to(device)
    with torch.no_grad():
        h_va_m = enc_mvn(x_va.to(device))
    lap.fit_laplace(h_va_m, z_va.to(device), torch.ones_like(z_va, dtype=torch.bool, device=device), update_mean=False, calibrate_scale=True)

    # Evaluate Exp O1a on unseen Site 4
    for mk in ["mlp_mse", "indep_gauss", "coupled_poma_mvn", "coupled_poma_laplace"]:
        enc = enc_mvn if mk == "coupled_poma_laplace" else trained[mk][0]
        hd = lap if mk == "coupled_poma_laplace" else trained[mk][1]
        with torch.no_grad():
            ht = enc(x_te.to(device))
            zt = z_te.to(device)
            if mk == "mlp_mse":
                mu_p = hd(ht).squeeze(-1)
                std_p = torch.ones_like(mu_p)
                jnll = float((0.5 * ((zt - mu_p).pow(2) + math.log(2 * math.pi))).mean().item())
            elif mk == "indep_gauss":
                mu_p, var_p = hd(ht)
                std_p = torch.sqrt(var_p)
                jnll = float((-hd.log_prob(ht, zt).mean()).item())
            elif mk == "coupled_poma_mvn":
                mu_p, dv_p, u_p = hd(ht)
                std_p = torch.sqrt(dv_p + u_p.pow(2).sum(dim=-1))
                jnll = float((-hd.log_prob_masked(ht, zt, normalize_by_count=True).mean()).item())
            else:
                dec = lap.decompose_uncertainty(ht)
                mu_p, std_p = dec["mu"], torch.sqrt(dec["total_var"])
                jnll = float((-lap.log_prob_masked(ht, zt, torch.ones_like(zt, dtype=torch.bool), normalize_by_count=True).mean()).item())
            mp_np = mu_p.cpu().numpy()
            zt_np = z_te.numpy()
            pear = float(np.nanmean([pearsonr(mp_np[:, j], zt_np[:, j]).statistic for j in range(k_adt)]))
            spear = float(np.nanmean([spearmanr(mp_np[:, j], zt_np[:, j]).statistic for j in range(k_adt)]))
            rmse = float(np.sqrt(np.mean((mp_np - zt_np) ** 2)))
            crps_v = gaussian_crps(mu_p.cpu(), std_p.cpu(), z_te)
        o1a_metrics[mk] = {"joint_nll": jnll, "pearson": pear, "spearman": spear, "rmse": rmse, "crps": crps_v}

    # Exp O1b: Zero-Retraining Flow-Cytometry 20-Marker Schur Conditioning -> Remaining 114 Surface Proteins
    flow_idx = [i for i, nm in enumerate(adt_names) if nm in CANONICAL_FLOW_PANEL]
    if len(flow_idx) < 20:
        for i in range(k_adt):
            if i not in flow_idx:
                flow_idx.append(i)
            if len(flow_idx) >= 20:
                break
    flow_mask = torch.zeros((k_adt,), dtype=torch.bool, device=device)
    flow_mask[flow_idx] = True
    unobs_mask = ~flow_mask

    with torch.no_grad():
        n_sch = min(len(x_te), 1500)
        h_s = enc_mvn(x_te[:n_sch].to(device))
        z_s = z_te[:n_sch].to(device)
        mu0, dv0, u0 = hd_mvn(h_s)
        var0 = dv0 + u0.pow(2).sum(dim=-1)
        obs_b = flow_mask.unsqueeze(0).expand(n_sch, -1)
        pm, pv = hd_mvn.conditional_posterior(h_s, z_s, obs_b)

        z_u = z_s[:, unobs_mask]
        m0_u, v0_u = mu0[:, unobs_mask], var0[:, unobs_mask]
        mp_u, vp_u = pm[:, unobs_mask], pv[:, unobs_mask]

        o1b_schur = {
            "n_observed_flow_markers": int(flow_mask.sum().item()),
            "n_imputed_proteins": int(unobs_mask.sum().item()),
            "marginal_0_obs": {
                "mae": float((z_u - m0_u).abs().mean().item()),
                "rmse": float(torch.sqrt((z_u - m0_u).pow(2).mean()).item()),
                "nll": float((0.5 * ((z_u - m0_u).pow(2) / v0_u + v0_u.log() + math.log(2 * math.pi))).mean().item()),
            },
            "schur_given_20_flow_markers": {
                "mae": float((z_u - mp_u).abs().mean().item()),
                "rmse": float(torch.sqrt((z_u - mp_u).pow(2).mean()).item()),
                "nll": float((0.5 * ((z_u - mp_u).pow(2) / vp_u + vp_u.log() + math.log(2 * math.pi))).mean().item()),
            },
        }

    # Exp O1c(i): Few-Shot k=32 Unseen-Site4 Calibration (`POMA-Laplace` vs zero-shot vs gradient FT)
    k_shot = 32
    x_cal, z_cal = x_te[:k_shot].to(device), z_te[:k_shot].to(device)
    x_eval, z_eval = x_te[k_shot:].to(device), z_te[k_shot:].to(device)
    with torch.no_grad():
        h_cal = enc_mvn(x_cal)
        h_eval = enc_mvn(x_eval)
        nll_zero_shot = float((-hd_mvn.log_prob_masked(h_eval, z_eval, normalize_by_count=True).mean()).item())
        rmse_zero_shot = float(torch.sqrt((hd_mvn(h_eval)[0] - z_eval).pow(2).mean()).item())

    lap_s4 = PretrainAnchoredLaplaceHead(hd_mvn, prior_precision=2.0).to(device)
    lap_s4.fit_laplace(h_cal, z_cal, torch.ones_like(z_cal, dtype=torch.bool), update_mean=True, calibrate_scale=True)
    with torch.no_grad():
        nll_lap_s4 = float((-lap_s4.log_prob_masked(h_eval, z_eval, torch.ones_like(z_eval, dtype=torch.bool), normalize_by_count=True).mean()).item())
        rmse_lap_s4 = float(torch.sqrt((lap_s4.decompose_uncertainty(h_eval)["mu"] - z_eval).pow(2).mean()).item())

    hd_ft = copy.deepcopy(hd_mvn)
    opt_ft = torch.optim.Adam(hd_ft.parameters(), lr=4e-3)
    hd_ft.train()
    for _ in range(35):
        loss_ft = -hd_ft.log_prob_masked(h_cal.detach(), z_cal, normalize_by_count=True).mean()
        opt_ft.zero_grad()
        loss_ft.backward()
        opt_ft.step()
    hd_ft.eval()
    with torch.no_grad():
        nll_ft_s4 = float((-hd_ft.log_prob_masked(h_eval, z_eval, normalize_by_count=True).mean()).item())
        rmse_ft_s4 = float(torch.sqrt((hd_ft(h_eval)[0] - z_eval).pow(2).mean()).item())

    # Exp O1c(ii): Official OpenProblems Modality Matching (`ADT -> scRNA-seq` across M=256 unseen Site 4 cells)
    torch.manual_seed(42)
    clip_sc = ClipSingleCellContrastive(128, k_adt).to(device)
    opt_c = torch.optim.AdamW(clip_sc.parameters(), lr=1.5e-3, weight_decay=2e-4)
    for _ in range(epochs):
        clip_sc.train()
        pm_c = torch.randperm(len(x_tr))
        for i in range(0, len(x_tr), batch_size):
            b = pm_c[i : i + batch_size]
            lc = clip_sc.loss(x_tr[b].to(device), z_tr[b].to(device))
            opt_c.zero_grad()
            lc.backward()
            opt_c.step()
    clip_sc.eval()

    m_match = 128 if smoke else 256
    x_m, z_m = x_eval[:m_match], z_eval[:m_match]
    enc_mse, hd_mse = trained["mlp_mse"]
    enc_ig, hd_ig = trained["indep_gauss"]
    assert isinstance(hd_ig, GaussianDensityHead)

    with torch.no_grad():
        zx_m, zy_m = clip_sc.forward_emb(x_m, z_m)
        sim_clip = zy_m @ zx_m.T  # (M_adt_query, M_rna_cand)

        pred_mse = hd_mse(enc_mse(x_m)).squeeze(-1)
        sim_cos = F.normalize(z_m, dim=-1) @ F.normalize(pred_mse, dim=-1).T

        h_ig_m = enc_ig(x_m)
        h_mvn_m = enc_mvn(x_m)
        mu_mvn_m, _, _ = hd_mvn(h_mvn_m)
        y_bar_m = mu_mvn_m.mean(dim=0, keepdim=True).expand(m_match, -1)
        lp_hub_mvn = hd_mvn.log_prob_masked(h_mvn_m, y_bar_m, normalize_by_count=True)

        sim_ig = torch.zeros((m_match, m_match), device=device)
        sim_poma = torch.zeros((m_match, m_match), device=device)
        for qi in range(m_match):
            yq = z_m[qi : qi + 1].expand(m_match, -1)
            sim_ig[qi] = hd_ig.log_prob(h_ig_m, yq).mean(dim=-1)
            sim_poma[qi] = hd_mvn.log_prob_masked(h_mvn_m, yq, normalize_by_count=True) - 0.35 * lp_hub_mvn

        def _match_stats(sc: torch.Tensor) -> dict[str, float]:
            ranks = torch.argsort(sc, dim=-1, descending=True)
            gt = torch.arange(m_match, device=device).unsqueeze(-1)
            pos = (ranks == gt).nonzero(as_tuple=False)[:, 1].float()
            return {
                "hit_at_1": float((pos < 1).float().mean().item()),
                "hit_at_5": float((pos < 5).float().mean().item()),
                "hit_at_20": float((pos < 20).float().mean().item()),
                "median_rank": float(pos.median().item() + 1.0),
                "foscttm": float((pos / float(m_match - 1)).mean().item()),
            }

        o1c_matching = {
            "n_cells_matched": m_match,
            "cosine_mse_match": _match_stats(sim_cos),
            "clip_singlecell_contrastive": _match_stats(sim_clip),
            "indep_gauss_nll": _match_stats(sim_ig),
            "coupled_poma_pmi": _match_stats(sim_poma),
        }

    return {
        "n_train_cells": len(x_tr),
        "n_val_cells": len(x_va),
        "n_test_site4_cells": len(x_te),
        "k_surface_proteins": k_adt,
        "exp_o1a_forward_unseen_site4": o1a_metrics,
        "exp_o1b_schur_20_flow_markers": o1b_schur,
        "exp_o1c_unseen_site4_k32_adaptation": {
            "zero_shot_mvn": {"joint_nll": nll_zero_shot, "rmse": rmse_zero_shot},
            "k32_gradient_ft": {"joint_nll": nll_ft_s4, "rmse": rmse_ft_s4},
            "k32_poma_laplace": {"joint_nll": nll_lap_s4, "rmse": rmse_lap_s4},
        },
        "exp_o1c_modality_matching_adt_to_rna": o1c_matching,
    }


def run_multiome_atac(mo_dir: Path, device: torch.device, smoke: bool = False) -> dict[str, Any]:
    h5_p = ensure_uncompressed(mo_dir / "bmmc_multiome_processed.h5ad.gz")
    adata = ad.read_h5ad(h5_p, backed="r")
    sites = adata.obs["Site"].astype(str).to_numpy()
    gex_idx = np.where((adata.var["feature_types"] == "GEX").to_numpy())[0]
    atac_idx_all = np.where((adata.var["feature_types"] == "ATAC").to_numpy())[0]

    rng = np.random.default_rng(2026)
    tr_pool = np.where(np.isin(sites, ["site1", "site2"]))[0]
    va_pool = np.where(sites == "site3")[0]
    te_pool = np.where(sites == "site4")[0]

    n_tr = 900 if smoke else 6000
    n_va = 300 if smoke else 1500
    n_te = 400 if smoke else 2000
    tr_cells = np.sort(rng.choice(tr_pool, size=min(n_tr, len(tr_pool)), replace=False))
    va_cells = np.sort(rng.choice(va_pool, size=min(n_va, len(va_pool)), replace=False))
    te_cells = np.sort(rng.choice(te_pool, size=min(n_te, len(te_pool)), replace=False))

    # Select top K=512 most-variable ATAC peaks on training cells ONLY, preserving genomic order!
    x_tr_gex = adata[tr_cells, gex_idx].X
    x_tr_gex = (x_tr_gex.toarray() if issparse(x_tr_gex) else np.asarray(x_tr_gex)).astype(np.float32)

    atac_tr_sp = adata[tr_cells, atac_idx_all].X
    # Fast sparse mean & variance across training cells
    if issparse(atac_tr_sp):
        m1 = np.asarray(atac_tr_sp.mean(axis=0)).ravel()
        m2 = np.asarray(atac_tr_sp.power(2).mean(axis=0)).ravel()
        var_atac = m2 - m1 ** 2
    else:
        var_atac = np.var(np.asarray(atac_tr_sp), axis=0)
    k_atac = 512
    top_local = np.sort(np.argsort(var_atac)[-k_atac:])  # preserve genomic coordinate order
    top_atac_cols = atac_idx_all[top_local]

    y_tr_atac = atac_tr_sp[:, top_local]
    y_tr_atac = np.clip((y_tr_atac.toarray() if issparse(y_tr_atac) else np.asarray(y_tr_atac)).astype(np.float32), 0.0, None)

    def _load_split(cell_idx: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        xg = adata[cell_idx, gex_idx].X
        ya = adata[cell_idx, top_atac_cols].X
        xg_d = (xg.toarray() if issparse(xg) else np.asarray(xg)).astype(np.float32)
        ya_d = np.clip((ya.toarray() if issparse(ya) else np.asarray(ya)).astype(np.float32), 0.0, None)
        return xg_d, ya_d

    x_va_gex, y_va_atac = _load_split(va_cells)
    x_te_gex, y_te_atac = _load_split(te_cells)
    adata.file.close()

    svd = TruncatedSVD(n_components=128, random_state=42)
    x_tr = torch.from_numpy(svd.fit_transform(x_tr_gex).astype(np.float32))
    x_va = torch.from_numpy(svd.transform(x_va_gex).astype(np.float32))
    x_te = torch.from_numpy(svd.transform(x_te_gex).astype(np.float32))

    # Scale positive ATAC accessibility by train 95th percentile so values live in [0, ~2] while preserving exact zeros!
    pos_vals = y_tr_atac[y_tr_atac > 1e-7]
    atac_scale = float(np.percentile(pos_vals, 90)) if pos_vals.size > 0 else 1.0
    y_tr = torch.from_numpy(y_tr_atac / max(atac_scale, 1e-4))
    y_va = torch.from_numpy(y_va_atac / max(atac_scale, 1e-4))
    y_te = torch.from_numpy(y_te_atac / max(atac_scale, 1e-4))
    emp_zero_rate = float((y_te <= 1e-7).float().mean().item())
    print(f"[Track 1b: 10x Multiome] train={len(x_tr)}, val={len(x_va)}, test Site 4={len(x_te)}, K={k_atac} ATAC peaks (zero_rate={emp_zero_rate:.3f}).")

    epochs = 8 if smoke else 24
    batch_size = 160
    hidden_dim = 96
    models_m: dict[str, tuple[nn.Module, nn.Module]] = {}
    o1d_metrics: dict[str, dict[str, float | None]] = {}

    for m_name in ["mlp_mse", "indep_gauss", "indep_tobit", "coupled_poma_tobit"]:
        torch.manual_seed(42)
        enc = MultiChannelOmicsEncoder(in_dim=128, num_channels=k_atac, hidden_dim=hidden_dim, rank_in=48).to(device)
        if m_name == "mlp_mse":
            hd: nn.Module = nn.Linear(hidden_dim, 1).to(device)
        elif m_name == "indep_gauss":
            hd = GaussianDensityHead(hidden_dim=hidden_dim, min_var=2e-3, max_var=8.0).to(device)
        elif m_name == "indep_tobit":
            hd = CoupledTobitSpectralHead(hidden_dim=hidden_dim, rank=0, censor_threshold=0.0, min_var=2e-3).to(device)
        else:
            hd = CoupledTobitSpectralHead(hidden_dim=hidden_dim, rank=16, censor_threshold=0.0, min_var=2e-3, qmc_samples=24).to(device)

        params = list(enc.parameters()) + list(hd.parameters())
        opt = torch.optim.AdamW(params, lr=1.5e-3, weight_decay=2e-4)
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)
        best_v, best_st = float("inf"), None

        for ep in range(epochs):
            enc.train()
            hd.train()
            perm = torch.randperm(len(x_tr))
            for i in range(0, len(x_tr), batch_size):
                b = perm[i : i + batch_size]
                hb = enc(x_tr[b].to(device))
                yb = y_tr[b].to(device)
                if m_name == "mlp_mse":
                    loss = F.mse_loss(F.relu(hd(hb).squeeze(-1)), yb)
                elif m_name == "indep_gauss":
                    loss = -hd.log_prob(hb, yb).mean()
                else:
                    loss = -hd.log_prob_masked(hb, yb, normalize_by_count=True).mean()
                opt.zero_grad()
                loss.backward()
                torch.nn.utils.clip_grad_norm_(params, 2.0)
                opt.step()
            sched.step()

            if (ep + 1) % 4 == 0 or ep == epochs - 1:
                enc.eval()
                hd.eval()
                with torch.no_grad():
                    hv = enc(x_va.to(device))
                    yv = y_va.to(device)
                    if m_name == "mlp_mse":
                        vl = float(F.mse_loss(F.relu(hd(hv).squeeze(-1)), yv).item())
                    elif m_name == "indep_gauss":
                        vl = float((-hd.log_prob(hv, yv).mean()).item())
                    else:
                        vl = float((-hd.log_prob_masked(hv, yv, normalize_by_count=True).mean()).item())
                if vl < best_v:
                    best_v = vl
                    best_st = (
                        {k: v.detach().cpu().clone() for k, v in enc.state_dict().items()},
                        {k: v.detach().cpu().clone() for k, v in hd.state_dict().items()},
                    )

        if best_st is not None:
            enc.load_state_dict(best_st[0])
            hd.load_state_dict(best_st[1])
        enc.eval()
        hd.eval()
        models_m[m_name] = (enc, hd)

        with torch.no_grad():
            ht = enc(x_te.to(device))
            yt = y_te.to(device)
            if m_name == "mlp_mse":
                pr = F.relu(hd(ht).squeeze(-1))
                nll_v = None
                pz = float((pr <= 1e-3).float().mean().item())
            elif m_name == "indep_gauss":
                mu_g, var_g = hd(ht)
                pr = torch.clamp(mu_g, min=0.0)
                nll_v = float((-hd.log_prob(ht, yt).mean()).item())
                pz = float((0.5 * (1.0 + torch.erf((0.0 - mu_g) / torch.sqrt(2.0 * var_g)))).mean().item())
            else:
                assert isinstance(hd, CoupledTobitSpectralHead)
                pr = hd.predict_expected_spectrum(ht)
                nll_v = float((-hd.log_prob_masked(ht, yt, normalize_by_count=True).mean()).item())
                pz = float(hd.zero_probability(ht).mean().item())

            open_gt = (yt > 1e-7).cpu().numpy().ravel().astype(int)
            open_sc = pr.cpu().numpy().ravel()
            auroc = float(roc_auc_score(open_gt, open_sc))
            cos_v = float(F.cosine_similarity(pr + 1e-8, yt + 1e-8, dim=-1).mean().item())
        o1d_metrics[m_name] = {
            "censored_joint_nll": nll_v,
            "zero_peak_ece": abs(pz - emp_zero_rate),
            "open_chromatin_auroc": auroc,
            "cosine_sim": cos_v,
            "empirical_zero_rate": emp_zero_rate,
        }

    # Bidirectional ATAC -> RNA cell matching on unseen Site 4 (M = 200 cells)
    m_mat = 100 if smoke else 200
    x_qm, y_qm = x_te[:m_mat].to(device), y_te[:m_mat].to(device)
    enc_mse, hd_mse = models_m["mlp_mse"]
    enc_it, hd_it = models_m["indep_tobit"]
    enc_ct, hd_ct = models_m["coupled_poma_tobit"]
    assert isinstance(hd_it, CoupledTobitSpectralHead) and isinstance(hd_ct, CoupledTobitSpectralHead)

    with torch.no_grad():
        pr_mse = F.relu(hd_mse(enc_mse(x_qm)).squeeze(-1))
        sc_cos = F.normalize(y_qm + 1e-8, dim=-1) @ F.normalize(pr_mse + 1e-8, dim=-1).T

        h_it_m = enc_it(x_qm)
        h_ct_m = enc_ct(x_qm)
        sc_it = torch.zeros((m_mat, m_mat), device=device)
        sc_ct = torch.zeros((m_mat, m_mat), device=device)
        for qi in range(m_mat):
            sc_it[qi] = hd_it.score_candidates_pmi(h_it_m, y_qm[qi], alpha_marg=0.30)
            sc_ct[qi] = hd_ct.score_candidates_pmi(h_ct_m, y_qm[qi], alpha_marg=0.30)

        def _ms(sc: torch.Tensor) -> dict[str, float]:
            ranks = torch.argsort(sc, dim=-1, descending=True)
            gt = torch.arange(m_mat, device=device).unsqueeze(-1)
            pos = (ranks == gt).nonzero(as_tuple=False)[:, 1].float()
            return {
                "hit_at_5": float((pos < 5).float().mean().item()),
                "hit_at_20": float((pos < 20).float().mean().item()),
                "foscttm": float((pos / float(m_mat - 1)).mean().item()),
            }

        atac_match = {
            "n_cells_matched": m_mat,
            "cosine_mse_match": _ms(sc_cos),
            "indep_tobit_pmi": _ms(sc_it),
            "coupled_poma_tobit_pmi": _ms(sc_ct),
        }

    return {
        "n_train_cells": len(x_tr),
        "n_val_cells": len(x_va),
        "n_test_site4_cells": len(x_te),
        "k_atac_peaks": k_atac,
        "empirical_zero_rate": emp_zero_rate,
        "exp_o1d_forward_sparse_atac": o1d_metrics,
        "exp_o1d_atac_to_rna_matching": atac_match,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Multi-Omics Track 1: OpenProblems BMMC CITE-seq & 10x Multiome")
    parser.add_argument("--smoke-test", action="store_true", help="Fast verification pass")
    parser.add_argument("--device", type=str, default="cuda" if torch.cuda.is_available() else "cpu")
    args = parser.parse_args()

    t0 = time.time()
    device = torch.device(args.device)
    mo_dir = download_multiomics(RAW_DATA_DIR)

    cite_res = run_cite_seq(mo_dir, device=device, smoke=args.smoke_test)
    multiome_res = run_multiome_atac(mo_dir, device=device, smoke=args.smoke_test)

    final_out = {
        "config": {
            "smoke_test": args.smoke_test,
            "device": str(device),
            "elapsed_sec": time.time() - t0,
        },
        "part1_cite_seq_bmmc": cite_res,
        "part2_multiome_atac_bmmc": multiome_res,
    }
    out_p = RESULTS_DIR / (
        "multiomics_track1_smoke.json" if args.smoke_test else "multiomics_track1_singlecell_cite_multiome.json"
    )
    out_p.parent.mkdir(parents=True, exist_ok=True)
    out_p.write_text(json.dumps(final_out, indent=2), encoding="utf-8")
    print(f"[Multi-Omics Track 1] Saved results to {out_p} in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
