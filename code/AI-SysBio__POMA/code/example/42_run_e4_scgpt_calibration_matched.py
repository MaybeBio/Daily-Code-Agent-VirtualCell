#!/usr/bin/env python3
"""E4: Calibration-Matched Frozen `scGPT` Mean Reconstruction (B0-B7) & Conditional Inference.

Tests whether POMA's large NLL / CRPS / calibration gains over the original `scGPT` MSE head
(`Table S70`, `4.336 -> -0.069` J-NLL) stem merely from an unfavorable reference variance or from
jointly learning the predictive mean and coupled covariance.

Evaluates 8 controlled configurations across 3 seeds (`42, 43, 44`) on unseen Site 4 BMMC CITE-seq
(`96 context -> 32 masked genes`, frozen 12-layer whole-human `tdc/scGPT`, 159/159 weights):
  - B0: Original frozen `scGPT` mean + uncalibrated unit reference variance (sigma == 1)
  - B1: Original frozen `scGPT` mean + validation-calibrated global scalar variance
  - B2: Original frozen `scGPT` mean + validation-calibrated per-gene residual variance
  - B3: Original frozen `scGPT` mean + learned heteroscedastic variance head (trained on training residuals)
  - B4: Original frozen `scGPT` mean + learned low-rank residual covariance head (trained on training residuals)
  - B5: Jointly trained POMA mean + Independent heteroscedastic NLL
  - B6: Jointly trained POMA mean + Coupled low-rank MVN NLL
  - B7: Jointly trained POMA mean + Coupled low-rank MVN NLL + SoftRank

Also evaluates zero-retraining conditional inference on B4, B6, and B7 across observation fractions
`{0%, 25%, 50%, 75%}` of the first 24 masked genes, measured on the EXACT SAME 8 held-out target genes
(J-NLL, CRPS, MAE, Pearson r, Cov95, 95% interval width, and Energy Score).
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

os.environ.setdefault("OMP_NUM_THREADS", "8")
os.environ.setdefault("MKL_NUM_THREADS", "8")

import anndata as ad
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
from scipy import sparse
from scipy.stats import pearsonr

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import RAW_DATA_DIR, RESULTS_DIR
from poma.data.download import download_multiomics
from poma.models.biofm_alignment import PretrainedScGPTBackbone
from poma.models.heads import GaussianDensityHead, LowRankMVNDensityHead
from poma.models.losses import anchored_output_ranking_loss


def _set_seed(seed: int) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def _gaussian_crps(mu: np.ndarray, sd: np.ndarray, y: np.ndarray) -> float:
    sd_c = np.clip(sd, 1e-5, None)
    z = (y - mu) / sd_c
    pdf = np.exp(-0.5 * z ** 2) / math.sqrt(2.0 * math.pi)
    cdf = 0.5 * (1.0 + np.vectorize(math.erf)(z / math.sqrt(2.0)))
    return float(np.mean(sd_c * (z * (2.0 * cdf - 1.0) + 2.0 * pdf - 1.0 / math.sqrt(math.pi))))


def _energy_score_mc(mu: torch.Tensor, dv: torch.Tensor, u: torch.Tensor | None, y: torch.Tensor, n_mc: int = 64) -> float:
    """Proper multivariate Energy Score: E||X - y|| - 0.5 E||X - X'||."""
    gen = torch.Generator(device=mu.device).manual_seed(12345)
    bsz, k_dim = mu.shape
    eps1 = torch.randn((n_mc, bsz, k_dim), generator=gen, device=mu.device)
    eps2 = torch.randn((n_mc, bsz, k_dim), generator=gen, device=mu.device)
    x1 = mu.unsqueeze(0) + dv.clamp(min=1e-6).sqrt().unsqueeze(0) * eps1
    x2 = mu.unsqueeze(0) + dv.clamp(min=1e-6).sqrt().unsqueeze(0) * eps2
    if u is not None and u.shape[-1] > 0:
        r_dim = u.shape[-1]
        eta1 = torch.randn((n_mc, bsz, r_dim), generator=gen, device=mu.device)
        eta2 = torch.randn((n_mc, bsz, r_dim), generator=gen, device=mu.device)
        x1 = x1 + torch.einsum("bkr,sbr->sbk", u, eta1)
        x2 = x2 + torch.einsum("bkr,sbr->sbk", u, eta2)
    t1 = torch.linalg.norm(x1 - y.unsqueeze(0), dim=-1).mean(dim=0)
    t2 = torch.linalg.norm(x1 - x2, dim=-1).mean(dim=0)
    return float((t1 - 0.5 * t2).mean().item())


def _softrank_loss_batch(mu: torch.Tensor, var: torch.Tensor, y: torch.Tensor) -> torch.Tensor:
    bsz, k_dim = mu.shape
    if bsz < 6:
        return torch.zeros((), device=mu.device)
    idx_k = torch.randperm(k_dim, device=mu.device)[: min(8, k_dim)]
    losses = []
    for k in idx_k:
        mk, yk = mu[:, k], y[:, k]
        vk = torch.clamp(var[:, k].detach(), min=0.20, max=3.0).unsqueeze(1)
        log_p_mat = -0.5 * (math.log(2.0 * math.pi) + torch.log(vk) + (yk.unsqueeze(0) - mk.unsqueeze(1)).pow(2) / vk)
        losses.append(anchored_output_ranking_loss(log_p_mat, temperature=0.25))
    return torch.stack(losses).mean()


class FrozenMeanResidualVarHead(nn.Module):
    """Learns heteroscedastic variance around a FROZEN mean predictor (B3)."""

    def __init__(self, hidden_dim: int, min_var: float = 2e-2, max_var: float = 12.0) -> None:
        super().__init__()
        self.net = nn.Sequential(
            nn.LayerNorm(hidden_dim),
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.GELU(),
            nn.Linear(hidden_dim // 2, 1),
        )
        self.min_var = min_var
        self.max_var = max_var

    def forward(self, h: torch.Tensor) -> torch.Tensor:
        return torch.clamp(F.softplus(self.net(h).squeeze(-1)) + self.min_var, min=self.min_var, max=self.max_var)


class FrozenMeanResidualLowRankHead(nn.Module):
    """Learns low-rank residual covariance D + U U^T around a FROZEN mean predictor (B4)."""

    def __init__(self, hidden_dim: int, rank: int = 8, min_var: float = 2e-2, max_var: float = 12.0) -> None:
        super().__init__()
        self.inner = LowRankMVNDensityHead(hidden_dim=hidden_dim, rank=rank, min_var=min_var, max_var=max_var)

    def forward_cov(self, h: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        _, dv, u = self.inner(h)
        return dv, u

    def log_prob_residual(self, h: torch.Tensor, resid: torch.Tensor, mask: torch.Tensor | None = None, normalize_by_count: bool = True) -> torch.Tensor:
        # Force mean == 0 on residual by passing target = resid + mu_inner (equivalently zero-mean MVN on resid)
        mu_i, _, _ = self.inner(h)
        return self.inner.log_prob_masked(h, resid + mu_i.detach(), mask, normalize_by_count=normalize_by_count)


def run_e4(device: torch.device, smoke: bool = False) -> dict[str, Any]:
    t0 = time.time()
    mo_dir = download_multiomics(RAW_DATA_DIR)
    _set_seed(42)

    scgpt, vocab = PretrainedScGPTBackbone.from_pretrained_hf(device=device)
    for p in scgpt.parameters():
        p.requires_grad_(False)

    cite_h5 = mo_dir / "bmmc_cite_processed.h5ad"
    if not cite_h5.exists() and (mo_dir / "bmmc_cite_processed.h5ad.gz").exists():
        with gzip.open(mo_dir / "bmmc_cite_processed.h5ad.gz", "rb") as fin, open(cite_h5, "wb") as fout:
            shutil.copyfileobj(fin, fout)

    adata = ad.read_h5ad(cite_h5, backed="r")
    sites = adata.obs["Site"].astype(str).to_numpy()
    ftypes = adata.var["feature_types"].astype(str).to_numpy()
    gex_cols_all = np.where(ftypes == "GEX")[0]
    gex_names_all = adata.var_names[gex_cols_all].astype(str).tolist()
    in_v = np.array([g in vocab for g in gex_names_all], dtype=bool)
    gex_cols_v = gex_cols_all[in_v]
    gex_names_v = [g for g, ok in zip(gex_names_all, in_v) if ok]

    rng = np.random.default_rng(42)
    n_tr = 96 if smoke else 1500
    n_va = 32 if smoke else 350
    n_te = 48 if smoke else 450
    idx_tr = np.sort(rng.choice(np.where(np.isin(sites, ["site1", "site2"]))[0], size=n_tr, replace=False))
    idx_va = np.sort(rng.choice(np.where(sites == "site3")[0], size=n_va, replace=False))
    idx_te = np.sort(rng.choice(np.where(sites == "site4")[0], size=n_te, replace=False))

    def _dense(m: Any) -> np.ndarray:
        return m.toarray().astype(np.float32) if sparse.issparse(m) else np.asarray(m, dtype=np.float32)

    gex_tr_v = _dense(adata[idx_tr, gex_cols_v].X)
    n_genes, n_mask = (64, 16) if smoke else (128, 32)
    top_rel = np.argsort(gex_tr_v.var(axis=0))[::-1][:n_genes]
    sel_cols = gex_cols_v[top_rel]
    sel_names = [gex_names_v[i] for i in top_rel]
    sel_ids = torch.tensor([vocab[g] for g in sel_names], dtype=torch.long)

    gex_tr = gex_tr_v[:, top_rel]
    gex_va = _dense(adata[idx_va, sel_cols].X)
    gex_te = _dense(adata[idx_te, sel_cols].X)
    adata.file.close()

    gm, gs = gex_tr.mean(axis=0, keepdims=True), np.clip(gex_tr.std(axis=0, keepdims=True), 1e-4, None)
    yg_tr = torch.from_numpy(((gex_tr - gm) / gs)[:, -n_mask:].astype(np.float32))
    yg_va = torch.from_numpy(((gex_va - gm) / gs)[:, -n_mask:].astype(np.float32))
    yg_te = torch.from_numpy(((gex_te - gm) / gs)[:, -n_mask:].astype(np.float32))

    def _encode_masked(raw_mat: np.ndarray) -> torch.Tensor:
        vals = raw_mat.copy()
        vals[:, -n_mask:] = -2.0
        outs = []
        gids_d = sel_ids.to(device)
        with torch.no_grad():
            for i in range(0, len(vals), 32):
                vb = torch.from_numpy(vals[i : i + 32]).to(device)
                gb = gids_d.unsqueeze(0).expand(vb.shape[0], -1)
                outs.append(scgpt.encode_tokens(gb, vb)[:, -n_mask:, :].cpu())
        return torch.cat(outs, dim=0)

    print("[E4] Encoding frozen pretrained scGPT tokens...")
    hm_tr, hm_va, hm_te = _encode_masked(gex_tr), _encode_masked(gex_va), _encode_masked(gex_te)

    seeds = [42] if smoke else [42, 43, 44]
    n_ep = 6 if smoke else 32
    methods_all = ["B0_mse_unit_var", "B1_mse_global_var", "B2_mse_pergene_var", "B3_mse_heterosc_var", "B4_mse_lowrank_cov", "B5_poma_indep_nll", "B6_poma_coupled_nll", "B7_poma_coupled_softrank"]
    per_seed_main: dict[str, list[dict[str, float]]] = {m: [] for m in methods_all}
    cond_fracs = [0.0, 0.25, 0.50, 0.75]
    per_seed_cond: dict[str, dict[str, list[dict[str, float]]]] = {
        m: {f"obs_{int(f*100)}": [] for f in cond_fracs} for m in ("B4_mse_lowrank_cov", "B6_poma_coupled_nll", "B7_poma_coupled_softrank")
    }

    # Target evaluation slice for conditional inference: last 25% of masked genes (8 genes in full run)
    n_eval_tgt = n_mask // 4
    n_cond_pool = n_mask - n_eval_tgt  # 24 genes available to observe at 0%, 25%, 50%, 75%

    def _eval_full(mu: torch.Tensor, dv: torch.Tensor, u: torch.Tensor | None, y: torch.Tensor, jnll_val: float) -> dict[str, float]:
        tot_var = dv + (u.pow(2).sum(dim=-1) if u is not None else 0.0)
        sd = tot_var.clamp(min=1e-6).sqrt()
        mu_np, sd_np, y_np = mu.cpu().numpy(), sd.cpu().numpy(), y.cpu().numpy()
        mae = float(np.abs(mu_np - y_np).mean())
        pear = float(np.nanmean([pearsonr(mu_np[:, j], y_np[:, j]).statistic for j in range(y_np.shape[1])]))
        crps = _gaussian_crps(mu_np, sd_np, y_np)
        cov95 = float(np.mean(np.abs(y_np - mu_np) <= 1.96 * sd_np))
        width95 = float(np.mean(2.0 * 1.96 * sd_np))
        es = _energy_score_mc(mu, dv, u, y, n_mc=64)
        return {"joint_nll": jnll_val, "crps": crps, "mae": mae, "pearson": pear, "cov95": cov95, "width95": width95, "energy_score": es}

    yt_d = yg_te.to(device)
    yv_d = yg_va.to(device)

    for sd in seeds:
        # 1) Fit original scGPT MSE head (starting from pretrained scgpt.expr_decoder)
        _set_seed(sd)
        mse_hd = copy.deepcopy(scgpt.expr_decoder).to(device)
        for p in mse_hd.parameters():
            p.requires_grad_(True)
        op_m = torch.optim.AdamW(mse_hd.parameters(), lr=1.5e-3, weight_decay=2e-4)
        bv, bst = float("inf"), None
        for ep in range(n_ep):
            mse_hd.train()
            perm = torch.randperm(len(hm_tr))
            for i in range(0, len(hm_tr), 128):
                b = perm[i : i + 128]
                loss = F.mse_loss(mse_hd(hm_tr[b].to(device)), yg_tr[b].to(device))
                op_m.zero_grad()
                loss.backward()
                torch.nn.utils.clip_grad_norm_(mse_hd.parameters(), 2.0)
                op_m.step()
            if (ep + 1) % 5 == 0 or ep == n_ep - 1:
                mse_hd.eval()
                with torch.no_grad():
                    vl = float(F.mse_loss(mse_hd(hm_va.to(device)), yv_d).item())
                if vl < bv:
                    bv, bst = vl, copy.deepcopy(mse_hd.state_dict())
        assert bst is not None
        mse_hd.load_state_dict(bst)
        mse_hd.eval()
        for p in mse_hd.parameters():
            p.requires_grad_(False)

        with torch.no_grad():
            mu_tr_mse = mse_hd(hm_tr.to(device))
            mu_va_mse = mse_hd(hm_va.to(device))
            mu_te_mse = mse_hd(hm_te.to(device))
            res_tr = yg_tr.to(device) - mu_tr_mse
            res_va = yv_d - mu_va_mse
            res_te = yt_d - mu_te_mse

            # B0: Uncalibrated unit variance (sigma^2 == 1.0)
            v0 = torch.ones_like(mu_te_mse)
            jnll0 = float((0.5 * (res_te.pow(2) / v0 + v0.log() + math.log(2.0 * math.pi))).mean().item())
            per_seed_main["B0_mse_unit_var"].append(_eval_full(mu_te_mse, v0, None, yt_d, jnll0))

            # B1: Validation-calibrated global scalar variance
            v1_sc = torch.clamp(res_va.pow(2).mean(), min=2e-2)
            v1 = v1_sc.expand_as(mu_te_mse)
            jnll1 = float((0.5 * (res_te.pow(2) / v1 + v1.log() + math.log(2.0 * math.pi))).mean().item())
            per_seed_main["B1_mse_global_var"].append(_eval_full(mu_te_mse, v1, None, yt_d, jnll1))

            # B2: Validation-calibrated per-gene residual variance
            v2_pg = torch.clamp(res_va.pow(2).mean(dim=0, keepdim=True), min=2e-2)
            v2 = v2_pg.expand_as(mu_te_mse)
            jnll2 = float((0.5 * (res_te.pow(2) / v2 + v2.log() + math.log(2.0 * math.pi))).mean().item())
            per_seed_main["B2_mse_pergene_var"].append(_eval_full(mu_te_mse, v2, None, yt_d, jnll2))

        # B3: Frozen MSE mean + learned heteroscedastic residual variance (matched capacity)
        _set_seed(sd)
        proj3 = nn.Sequential(nn.LayerNorm(512), nn.Linear(512, 128), nn.GELU()).to(device)
        vh3 = FrozenMeanResidualVarHead(128, min_var=2e-2, max_var=12.0).to(device)
        ps3 = list(proj3.parameters()) + list(vh3.parameters())
        op3 = torch.optim.AdamW(ps3, lr=1.5e-3, weight_decay=2e-4)
        bv3, bst3 = float("inf"), None
        for ep in range(n_ep):
            proj3.train()
            vh3.train()
            perm = torch.randperm(len(hm_tr))
            for i in range(0, len(hm_tr), 128):
                b = perm[i : i + 128]
                vb = vh3(proj3(hm_tr[b].to(device)))
                loss = (0.5 * (res_tr[b].pow(2) / vb + vb.log() + math.log(2.0 * math.pi))).mean()
                op3.zero_grad()
                loss.backward()
                torch.nn.utils.clip_grad_norm_(ps3, 2.0)
                op3.step()
            if (ep + 1) % 5 == 0 or ep == n_ep - 1:
                proj3.eval()
                vh3.eval()
                with torch.no_grad():
                    vv = vh3(proj3(hm_va.to(device)))
                    vl = float((0.5 * (res_va.pow(2) / vv + vv.log() + math.log(2.0 * math.pi))).mean().item())
                if vl < bv3:
                    bv3, bst3 = vl, (copy.deepcopy(proj3.state_dict()), copy.deepcopy(vh3.state_dict()))
        assert bst3 is not None
        proj3.load_state_dict(bst3[0])
        vh3.load_state_dict(bst3[1])
        proj3.eval()
        vh3.eval()
        with torch.no_grad():
            v3 = vh3(proj3(hm_te.to(device)))
            jnll3 = float((0.5 * (res_te.pow(2) / v3 + v3.log() + math.log(2.0 * math.pi))).mean().item())
            per_seed_main["B3_mse_heterosc_var"].append(_eval_full(mu_te_mse, v3, None, yt_d, jnll3))

        # B4: Frozen MSE mean + learned low-rank residual covariance (matched capacity)
        _set_seed(sd)
        proj4 = nn.Sequential(nn.LayerNorm(512), nn.Linear(512, 128), nn.GELU()).to(device)
        hd4 = LowRankMVNDensityHead(128, rank=8, min_var=2e-2, max_var=12.0).to(device)
        ps4 = list(proj4.parameters()) + list(hd4.parameters())
        op4 = torch.optim.AdamW(ps4, lr=1.5e-3, weight_decay=2e-4)
        bv4, bst4 = float("inf"), None
        for ep in range(n_ep):
            proj4.train()
            hd4.train()
            perm = torch.randperm(len(hm_tr))
            for i in range(0, len(hm_tr), 128):
                b = perm[i : i + 128]
                hb = proj4(hm_tr[b].to(device))
                mu_i, _, _ = hd4(hb)
                # Zero-mean MVN on residual: target = res_tr + mu_i.detach() so residual diff == res_tr
                loss = -hd4.log_prob_masked(hb, res_tr[b] + mu_i.detach(), normalize_by_count=True).mean()
                op4.zero_grad()
                loss.backward()
                torch.nn.utils.clip_grad_norm_(ps4, 2.0)
                op4.step()
            if (ep + 1) % 5 == 0 or ep == n_ep - 1:
                proj4.eval()
                hd4.eval()
                with torch.no_grad():
                    hv = proj4(hm_va.to(device))
                    mu_iv, _, _ = hd4(hv)
                    vl = float((-hd4.log_prob_masked(hv, res_va + mu_iv, normalize_by_count=True).mean()).item())
                if vl < bv4:
                    bv4, bst4 = vl, (copy.deepcopy(proj4.state_dict()), copy.deepcopy(hd4.state_dict()))
        assert bst4 is not None
        proj4.load_state_dict(bst4[0])
        hd4.load_state_dict(bst4[1])
        proj4.eval()
        hd4.eval()
        with torch.no_grad():
            ht4 = proj4(hm_te.to(device))
            mu_i4, dv4, u4 = hd4(ht4)
            jnll4 = float((-hd4.log_prob_masked(ht4, res_te + mu_i4, normalize_by_count=True).mean()).item())
            per_seed_main["B4_mse_lowrank_cov"].append(_eval_full(mu_te_mse, dv4, u4, yt_d, jnll4))

        # B5, B6, B7: Jointly trained POMA mean + uncertainty heads
        joint_models: dict[str, tuple[nn.Module, nn.Module]] = {}
        for m_name, mode, use_sr in [
            ("B5_poma_indep_nll", "indep", False),
            ("B6_poma_coupled_nll", "coupled", False),
            ("B7_poma_coupled_softrank", "coupled", True),
        ]:
            _set_seed(sd)
            proj = nn.Sequential(nn.LayerNorm(512), nn.Linear(512, 128), nn.GELU()).to(device)
            hd: nn.Module = GaussianDensityHead(128, min_var=2e-2, max_var=12.0).to(device) if mode == "indep" else LowRankMVNDensityHead(128, rank=8, min_var=2e-2, max_var=12.0).to(device)
            ps = list(proj.parameters()) + list(hd.parameters())
            op = torch.optim.AdamW(ps, lr=1.5e-3, weight_decay=2e-4)
            bvj, bstj = float("inf"), None
            for ep in range(n_ep):
                proj.train()
                hd.train()
                perm = torch.randperm(len(hm_tr))
                for i in range(0, len(hm_tr), 128):
                    b = perm[i : i + 128]
                    hb = proj(hm_tr[b].to(device))
                    yb = yg_tr[b].to(device)
                    if mode == "indep":
                        loss = -hd.log_prob(hb, yb).mean()
                    else:
                        loss = -hd.log_prob_masked(hb, yb, normalize_by_count=True).mean()
                        if use_sr:
                            mu_b, dv_b, u_b = hd(hb)
                            loss = loss + 0.25 * _softrank_loss_batch(mu_b, dv_b + u_b.pow(2).sum(dim=-1), yb)
                    op.zero_grad()
                    loss.backward()
                    torch.nn.utils.clip_grad_norm_(ps, 2.0)
                    op.step()
                if (ep + 1) % 5 == 0 or ep == n_ep - 1:
                    proj.eval()
                    hd.eval()
                    with torch.no_grad():
                        hv = proj(hm_va.to(device))
                        vl = float((-hd.log_prob(hv, yv_d).mean()).item()) if mode == "indep" else float((-hd.log_prob_masked(hv, yv_d, normalize_by_count=True).mean()).item())
                    if vl < bvj:
                        bvj, bstj = vl, (copy.deepcopy(proj.state_dict()), copy.deepcopy(hd.state_dict()))
            assert bstj is not None
            proj.load_state_dict(bstj[0])
            hd.load_state_dict(bstj[1])
            proj.eval()
            hd.eval()
            joint_models[m_name] = (proj, hd)

            with torch.no_grad():
                ht = proj(hm_te.to(device))
                if mode == "indep":
                    mu_t, dv_t = hd(ht)
                    jnll_t = float((-hd.log_prob(ht, yt_d).mean()).item())
                    per_seed_main[m_name].append(_eval_full(mu_t, dv_t, None, yt_d, jnll_t))
                else:
                    mu_t, dv_t, u_t = hd(ht)
                    jnll_t = float((-hd.log_prob_masked(ht, yt_d, normalize_by_count=True).mean()).item())
                    per_seed_main[m_name].append(_eval_full(mu_t, dv_t, u_t, yt_d, jnll_t))

        # Conditional inference sweep across {0%, 25%, 50%, 75%} observed of first 24 genes -> evaluate on EXACT SAME 8 target genes!
        tgt_slice = slice(n_cond_pool, n_mask)
        tgt_mask_full = torch.zeros((len(yt_d), n_mask), dtype=torch.bool, device=device)
        tgt_mask_full[:, tgt_slice] = True

        with torch.no_grad():
            for frac in cond_fracs:
                n_obs = int(round(n_cond_pool * frac))
                obs_m = torch.zeros((len(yt_d), n_mask), dtype=torch.bool, device=device)
                if n_obs > 0:
                    obs_m[:, :n_obs] = True
                union_m = obs_m | tgt_mask_full

                # B4 (frozen MSE mean + learned residual low-rank cov)
                ht4 = proj4(hm_te.to(device))
                mu_i4, dv4, u4 = hd4(ht4)
                y_eff4 = res_te + mu_i4
                if n_obs == 0:
                    pm4 = mu_te_mse[:, tgt_slice]
                    pv4 = (dv4 + u4.pow(2).sum(dim=-1))[:, tgt_slice]
                    lp_t4 = hd4.log_prob_masked(ht4, y_eff4, tgt_mask_full, normalize_by_count=True)
                else:
                    pm_r, pv_r = hd4.conditional_posterior(ht4, y_eff4, obs_m)
                    pm4 = (mu_te_mse + (pm_r - mu_i4))[:, tgt_slice]
                    pv4 = pv_r[:, tgt_slice]
                    lp_u4 = hd4.log_prob_masked(ht4, y_eff4, union_m, normalize_by_count=False)
                    lp_o4 = hd4.log_prob_masked(ht4, y_eff4, obs_m, normalize_by_count=False)
                    lp_t4 = (lp_u4 - lp_o4) / float(n_eval_tgt)
                per_seed_cond["B4_mse_lowrank_cov"][f"obs_{int(frac*100)}"].append(
                    _eval_full(pm4, pv4, None, yt_d[:, tgt_slice], float((-lp_t4.mean()).item()))
                )

                # B6 & B7 (joint POMA coupled MVN)
                for m_name in ("B6_poma_coupled_nll", "B7_poma_coupled_softrank"):
                    pj, hdj = joint_models[m_name]
                    assert isinstance(hdj, LowRankMVNDensityHead)
                    htj = pj(hm_te.to(device))
                    mu_j, dv_j, u_j = hdj(htj)
                    if n_obs == 0:
                        pmj = mu_j[:, tgt_slice]
                        pvj = (dv_j + u_j.pow(2).sum(dim=-1))[:, tgt_slice]
                        lp_tj = hdj.log_prob_masked(htj, yt_d, tgt_mask_full, normalize_by_count=True)
                    else:
                        pm_f, pv_f = hdj.conditional_posterior(htj, yt_d, obs_m)
                        pmj = pm_f[:, tgt_slice]
                        pvj = pv_f[:, tgt_slice]
                        lp_uj = hdj.log_prob_masked(htj, yt_d, union_m, normalize_by_count=False)
                        lp_oj = hdj.log_prob_masked(htj, yt_d, obs_m, normalize_by_count=False)
                        lp_tj = (lp_uj - lp_oj) / float(n_eval_tgt)
                    per_seed_cond[m_name][f"obs_{int(frac*100)}"].append(
                        _eval_full(pmj, pvj, None, yt_d[:, tgt_slice], float((-lp_tj.mean()).item()))
                    )

    # Aggregate
    def _agg(recs: list[dict[str, float]]) -> dict[str, dict[str, float]]:
        return {
            k: {
                "mean": float(np.mean([r[k] for r in recs])),
                "se": float(np.std([r[k] for r in recs], ddof=1) / math.sqrt(len(recs))) if len(recs) > 1 else 0.0,
            }
            for k in recs[0]
        }

    main_agg = {m: _agg(per_seed_main[m]) for m in methods_all}
    cond_agg = {m: {fk: _agg(per_seed_cond[m][fk]) for fk in per_seed_cond[m]} for m in per_seed_cond}

    print("\n=== E4 Main Results (B0-B7, 3 seeds) ===")
    for m in methods_all:
        a = main_agg[m]
        print(
            f"  {m:26s} | J-NLL={a['joint_nll']['mean']:+.3f} CRPS={a['crps']['mean']:.3f} "
            f"MAE={a['mae']['mean']:.3f} r={a['pearson']['mean']:.3f} "
            f"Cov95={a['cov95']['mean']*100:5.1f}% W95={a['width95']['mean']:.2f} ES={a['energy_score']['mean']:.3f}"
        )
    print("\n=== E4 Conditional Sweep on Shared 8 Target Genes ===")
    for m in ("B4_mse_lowrank_cov", "B6_poma_coupled_nll", "B7_poma_coupled_softrank"):
        line = f"  {m:26s} |"
        for fk in ("obs_0", "obs_25", "obs_50", "obs_75"):
            a = cond_agg[m][fk]
            line += f" {fk}: NLL={a['joint_nll']['mean']:+.3f}/MAE={a['mae']['mean']:.3f}"
        print(line)

    return {
        "config": {"smoke_test": smoke, "device": str(device), "seeds": seeds, "n_genes": n_genes, "n_masked": n_mask, "n_eval_target_cond": n_eval_tgt, "elapsed_sec": time.time() - t0},
        "main_b0_to_b7": main_agg,
        "conditional_sweep": cond_agg,
        "per_seed_raw": {"main": per_seed_main, "conditional": per_seed_cond},
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--smoke-test", action="store_true")
    parser.add_argument("--out", type=str, default=str(RESULTS_DIR / "e4_scgpt_calibration_matched.json"))
    args = parser.parse_args()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    res = run_e4(device=device, smoke=args.smoke_test)
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(res, indent=2), encoding="utf-8")
    print(f"\nSaved E4 results to {out_path} in {res['config']['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()
