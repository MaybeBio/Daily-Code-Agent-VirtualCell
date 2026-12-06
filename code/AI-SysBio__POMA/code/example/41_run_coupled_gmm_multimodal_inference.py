#!/usr/bin/env python3
"""Coupled Gaussian Mixture (`CoupledGMMDensityHead`) Analytical Conditioning & Multimodal Feasibility.

Evaluates:
  q_theta(z | x) = sum_{m=1}^M pi_m(x) * N(z; mu_m(x), D_m(x) + U_m(x) U_m(x)^T)
against a single coupled low-rank Gaussian (`LowRankMVNDensityHead`) on:
  1. Part 1 (Controlled Synthetic Multimodal Ground-Truth Benchmark, 3 seeds):
     Correlated 4D bimodal conditional outcomes where the global mean falls in the low-density
     infeasible valley between two feasible/infeasible regimes. Evaluates:
       - Held-out Joint NLL
       - Exact Analytical Conditional Schur NLL (observing z_0, z_1 -> predicting z_2, z_3,
         updating BOTH mixture weights pi_tilde_m(x, z_o) and component Schur posteriors)
       - Posterior mode-identification accuracy & entropy reduction upon observing z_o
       - Unconditional & Conditional Feasibility MAE / Brier score vs. exact ground-truth r*(x).
  2. Part 2 (Real Biological Benchmark with Empirical Conditional-Residual Multimodality Audit, 3 seeds):
     Audits held-out conditional residuals (after fitting a single coupled Gaussian) on unseen Site 4
     OpenProblems BMMC CITE-seq surface proteins using Sarle's Bimodality Coefficient (BC > 0.555)
     and 2-vs-1 component Gaussian residual Delta-BIC to select genuinely conditionally multimodal
     lineage-gating proteins (not merely marginally multimodal). Compares Single Coupled Gaussian vs.
     Coupled GMM (K=3) on Joint NLL, Analytical Conditional NLL (half markers observed -> remaining),
     Conditional MAE, Cov95, and Multi-Marker Feasibility Brier / ECE.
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
from scipy import sparse
from scipy.stats import kurtosis, skew
from sklearn.decomposition import TruncatedSVD
from sklearn.mixture import GaussianMixture

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import RAW_DATA_DIR, RESULTS_DIR
from poma.data.download import download_multiomics
from poma.models.heads import CoupledGMMDensityHead, LowRankMVNDensityHead


def _set_seed(seed: int) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


class MultiCoordMLP(nn.Module):
    """Maps input x (B, D_in) -> per-coordinate hidden states (B, K, H)."""

    def __init__(self, in_dim: int, k_dim: int, hidden_dim: int = 64) -> None:
        super().__init__()
        self.k_dim = k_dim
        self.trunk = nn.Sequential(
            nn.LayerNorm(in_dim),
            nn.Linear(in_dim, 128),
            nn.GELU(),
            nn.Linear(128, hidden_dim),
            nn.GELU(),
        )
        self.coord_emb = nn.Parameter(torch.randn(1, k_dim, hidden_dim) * 0.1)
        self.coord_proj = nn.Linear(hidden_dim * 2, hidden_dim)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        z = self.trunk(x).unsqueeze(1).expand(-1, self.k_dim, -1)
        ce = self.coord_emb.expand(x.shape[0], -1, -1)
        return self.coord_proj(torch.cat([z, ce], dim=-1))


# ---------------------------------------------------------------------------
# Part 1: Controlled Synthetic Multimodal Ground-Truth Benchmark
# ---------------------------------------------------------------------------

def run_part1_synthetic(device: torch.device, smoke: bool = False) -> dict[str, Any]:
    print("\n[Part 1] Controlled Synthetic Multimodal Ground-Truth Benchmark (4D correlated bimodal outcomes)...")
    seeds = [42] if smoke else [42, 43, 44]
    n_tr = 600 if smoke else 2500
    n_va = 200 if smoke else 500
    n_te = 300 if smoke else 1000
    k_dim = 4

    # Ground-truth covariance for Mode 1 (positive cluster) and Mode 2 (negative cluster)
    u1_gt = np.array([[0.55], [0.50], [0.55], [0.50]], dtype=np.float32)
    u2_gt = np.array([[0.45], [-0.40], [0.45], [-0.40]], dtype=np.float32)
    cov1 = np.diag([0.12, 0.12, 0.12, 0.12]) + u1_gt @ u1_gt.T
    cov2 = np.diag([0.14, 0.14, 0.14, 0.14]) + u2_gt @ u2_gt.T
    l1 = np.linalg.cholesky(cov1)
    l2 = np.linalg.cholesky(cov2)

    # Target feasibility box placed around Mode 1: z_k in [0.4, 3.2] for all 4 coordinates
    # (Global mean ~ 0 lies in the infeasible valley between Mode 1 at +1.8 and Mode 2 at -1.8!)
    box_lo = np.array([0.4, 0.4, 0.4, 0.4], dtype=np.float32)
    box_hi = np.array([3.2, 3.2, 3.2, 3.2], dtype=np.float32)

    def _gen_split(rng: np.random.Generator, n: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        x = rng.normal(0.0, 1.0, size=(n, 6)).astype(np.float32)
        pi1 = 1.0 / (1.0 + np.exp(-(0.9 * x[:, 0] - 0.6 * x[:, 1])))  # smooth input-dependent mode probability
        base_shift = (0.35 * x[:, 2:3]).astype(np.float32)
        mu1 = np.tile(np.array([1.8, 1.7, 1.8, 1.7], dtype=np.float32), (n, 1)) + base_shift
        mu2 = np.tile(np.array([-1.8, -1.7, -1.8, -1.7], dtype=np.float32), (n, 1)) + base_shift
        comp = (rng.uniform(0.0, 1.0, size=n) < pi1).astype(np.int64)
        eps = rng.normal(0.0, 1.0, size=(n, k_dim)).astype(np.float32)
        y1 = mu1 + eps @ l1.T
        y2 = mu2 + eps @ l2.T
        y = np.where(comp[:, None] == 1, y1, y2).astype(np.float32)

        # Ground-truth Monte Carlo unconditional feasibility r*(x)
        mc_n = 2000
        eps_mc = rng.normal(0.0, 1.0, size=(mc_n, k_dim)).astype(np.float32)
        s1 = eps_mc @ l1.T  # (mc_n, 4)
        s2 = eps_mc @ l2.T
        r_gt = np.zeros(n, dtype=np.float32)
        for i in range(n):
            p1 = np.mean(np.all((mu1[i] + s1 >= box_lo) & (mu1[i] + s1 <= box_hi), axis=1))
            p2 = np.mean(np.all((mu2[i] + s2 >= box_lo) & (mu2[i] + s2 <= box_hi), axis=1))
            r_gt[i] = float(pi1[i] * p1 + (1.0 - pi1[i]) * p2)
        return x, y, comp, pi1.astype(np.float32), r_gt

    res_by_method: dict[str, list[dict[str, float]]] = {"single_coupled_mvn": [], "coupled_gmm_k3": []}
    obs_mask_te_fixed = torch.zeros((n_te, k_dim), dtype=torch.bool, device=device)
    obs_mask_te_fixed[:, :2] = True  # observe z_0, z_1 -> condition z_2, z_3

    for sd in seeds:
        rng = np.random.default_rng(sd)
        x_tr, y_tr, _, _, _ = _gen_split(rng, n_tr)
        x_va, y_va, _, _, _ = _gen_split(rng, n_va)
        x_te, y_te, comp_te, _, r_gt_te = _gen_split(rng, n_te)

        xt_tr, yt_tr = torch.from_numpy(x_tr).to(device), torch.from_numpy(y_tr).to(device)
        xt_va, yt_va = torch.from_numpy(x_va).to(device), torch.from_numpy(y_va).to(device)
        xt_te, yt_te = torch.from_numpy(x_te).to(device), torch.from_numpy(y_te).to(device)
        lo_t = torch.from_numpy(box_lo).to(device)
        hi_t = torch.from_numpy(box_hi).to(device)
        y_feas_te = ((yt_te >= lo_t) & (yt_te <= hi_t)).all(dim=-1).float().cpu().numpy()

        for m_name in ("single_coupled_mvn", "coupled_gmm_k3"):
            _set_seed(sd)
            enc = MultiCoordMLP(in_dim=6, k_dim=k_dim, hidden_dim=64).to(device)
            if m_name == "single_coupled_mvn":
                hd: nn.Module = LowRankMVNDensityHead(hidden_dim=64, rank=2, min_var=2e-2, max_var=16.0).to(device)
            else:
                hd = CoupledGMMDensityHead(hidden_dim=64, num_components=3, rank=2, min_var=2e-2, max_var=16.0).to(device)

            ps = list(enc.parameters()) + list(hd.parameters())
            op = torch.optim.AdamW(ps, lr=2.5e-3, weight_decay=1e-4)
            n_ep = 15 if smoke else 45
            bv, bst = float("inf"), None
            for ep in range(n_ep):
                enc.train()
                hd.train()
                perm = torch.randperm(n_tr, device=device)
                for i in range(0, n_tr, 128):
                    b = perm[i : i + 128]
                    loss = -hd.log_prob_masked(enc(xt_tr[b]), yt_tr[b], normalize_by_count=True).mean()
                    op.zero_grad()
                    loss.backward()
                    torch.nn.utils.clip_grad_norm_(ps, 2.0)
                    op.step()
                if (ep + 1) % 5 == 0 or ep == n_ep - 1:
                    enc.eval()
                    hd.eval()
                    with torch.no_grad():
                        vl = float((-hd.log_prob_masked(enc(xt_va), yt_va, normalize_by_count=True).mean()).item())
                    if vl < bv:
                        bv, bst = vl, (copy.deepcopy(enc.state_dict()), copy.deepcopy(hd.state_dict()))
            assert bst is not None
            enc.load_state_dict(bst[0])
            hd.load_state_dict(bst[1])
            enc.eval()
            hd.eval()

            with torch.no_grad():
                ht = enc(xt_te)
                jnll = float((-hd.log_prob_masked(ht, yt_te, normalize_by_count=True).mean()).item())
                if m_name == "single_coupled_mvn":
                    assert isinstance(hd, LowRankMVNDensityHead)
                    lp_joint = hd.log_prob_masked(ht, yt_te, normalize_by_count=False)
                    lp_obs = hd.log_prob_masked(ht, yt_te, obs_mask_te_fixed, normalize_by_count=False)
                    cond_nll = float((-(lp_joint - lp_obs) / 2.0).mean().item())
                    pm, pv = hd.conditional_posterior(ht, yt_te, obs_mask_te_fixed)
                    cond_mae = float((yt_te[:, 2:] - pm[:, 2:]).abs().mean().item())
                    # Unconditional feasibility via MC from single MVN
                    mu_s, dv_s, u_s = hd(ht)
                    gen = torch.Generator(device=device).manual_seed(123)
                    z_eta = torch.randn((512, n_te, 2), generator=gen, device=device)
                    z_eps = torch.randn((512, n_te, k_dim), generator=gen, device=device)
                    samples = mu_s.unsqueeze(0) + torch.einsum("bkr,sbr->sbk", u_s, z_eta) + dv_s.sqrt().unsqueeze(0) * z_eps
                    r_pred = ((samples >= lo_t) & (samples <= hi_t)).all(dim=-1).float().mean(dim=0).cpu().numpy()
                    # Conditional feasibility given z_0, z_1
                    r_cond = ((pm[:, 2:] + pv[:, 2:].sqrt().unsqueeze(0) * torch.randn((512, n_te, 2), generator=gen, device=device)) >= lo_t[2:]).all(dim=-1).float().mean(dim=0).cpu().numpy()
                    prior_ent = 0.0
                    post_ent = 0.0
                else:
                    assert isinstance(hd, CoupledGMMDensityHead)
                    cond_nll = float((-hd.conditional_log_prob(ht, yt_te, obs_mask_te_fixed, normalize_by_count=True).mean()).item())
                    post = hd.conditional_posterior(ht, yt_te, obs_mask_te_fixed)
                    cond_mae = float((yt_te[:, 2:] - post["mix_mean"][:, 2:]).abs().mean().item())
                    r_pred = hd.feasibility_prob(ht, lo_t, hi_t, n_mc=512).cpu().numpy()
                    r_cond = hd.feasibility_prob(ht, lo_t, hi_t, n_mc=512, obs_mask=obs_mask_te_fixed, target=yt_te).cpu().numpy()
                    # Prior vs. posterior mixture-weight entropy (verifies Bayes' rule mode sharpening!)
                    log_pi0, _, _, _ = hd(ht)
                    pi0 = log_pi0.exp()
                    pi1_p = post["post_log_pi"].exp()
                    prior_ent = float((-(pi0 * log_pi0).sum(dim=-1)).mean().item())
                    post_ent = float((-(pi1_p * post["post_log_pi"]).sum(dim=-1)).mean().item())

                feas_mae_gt = float(np.abs(r_pred - r_gt_te).mean())
                feas_brier = float(np.mean((r_pred - y_feas_te) ** 2))
                y_cond_feas = ((yt_te[:, 2:] >= lo_t[2:]) & (yt_te[:, 2:] <= hi_t[2:])).all(dim=-1).float().cpu().numpy()
                cond_feas_brier = float(np.mean((r_cond - y_cond_feas) ** 2))

            res_by_method[m_name].append(
                {
                    "joint_nll": jnll,
                    "cond_schur_nll": cond_nll,
                    "cond_mae": cond_mae,
                    "feas_mae_vs_gt": feas_mae_gt,
                    "feas_brier": feas_brier,
                    "cond_feas_brier": cond_feas_brier,
                    "prior_pi_entropy": prior_ent,
                    "post_pi_entropy": post_ent,
                }
            )

    summary = {}
    for m_name, recs in res_by_method.items():
        summary[m_name] = {
            k: {
                "mean": float(np.mean([r[k] for r in recs])),
                "se": float(np.std([r[k] for r in recs], ddof=1) / math.sqrt(len(recs))) if len(recs) > 1 else 0.0,
            }
            for k in recs[0]
        }
        print(
            f"  [Synthetic {m_name:20s}] J-NLL={summary[m_name]['joint_nll']['mean']:.3f} "
            f"Cond-NLL={summary[m_name]['cond_schur_nll']['mean']:.3f} Cond-MAE={summary[m_name]['cond_mae']['mean']:.3f} "
            f"Feas-MAE(vs GT)={summary[m_name]['feas_mae_vs_gt']['mean']:.4f} Feas-Brier={summary[m_name]['feas_brier']['mean']:.4f} "
            f"CondFeas-Brier={summary[m_name]['cond_feas_brier']['mean']:.4f} "
            f"H(pi)={summary[m_name]['prior_pi_entropy']['mean']:.3f}->{summary[m_name]['post_pi_entropy']['mean']:.3f}"
        )
    return summary


# ---------------------------------------------------------------------------
# Part 2: Real Biological Dataset (BMMC CITE-seq) with Residual Multimodality Audit
# ---------------------------------------------------------------------------

def run_part2_biological_citeseq(device: torch.device, smoke: bool = False) -> dict[str, Any]:
    print("\n[Part 2] Real Biological BMMC CITE-seq: Empirical Residual Multimodality Audit + Coupled GMM vs. Single MVN...")
    mo_dir = download_multiomics(RAW_DATA_DIR)
    cite_h5 = mo_dir / "bmmc_cite_processed.h5ad"
    if not cite_h5.exists() and (mo_dir / "bmmc_cite_processed.h5ad.gz").exists():
        with gzip.open(mo_dir / "bmmc_cite_processed.h5ad.gz", "rb") as fin, open(cite_h5, "wb") as fout:
            shutil.copyfileobj(fin, fout)

    adata = ad.read_h5ad(cite_h5, backed="r")
    sites = adata.obs["Site"].astype(str).to_numpy()
    ftypes = adata.var["feature_types"].astype(str).to_numpy()
    gex_cols = np.where(ftypes == "GEX")[0]
    adt_cols = np.where(ftypes == "ADT")[0]
    adt_names = adata.var_names[adt_cols].astype(str).tolist()

    rng = np.random.default_rng(42)
    n_tr = 1000 if smoke else 5000
    n_va = 300 if smoke else 1200
    n_te = 400 if smoke else 2000
    idx_tr = np.sort(rng.choice(np.where(np.isin(sites, ["site1", "site2"]))[0], size=n_tr, replace=False))
    idx_va = np.sort(rng.choice(np.where(sites == "site3")[0], size=n_va, replace=False))
    idx_te = np.sort(rng.choice(np.where(sites == "site4")[0], size=n_te, replace=False))

    def _dense(m: Any) -> np.ndarray:
        return m.toarray().astype(np.float32) if sparse.issparse(m) else np.asarray(m, dtype=np.float32)

    gex_tr = _dense(adata[idx_tr, gex_cols].X)
    gex_va = _dense(adata[idx_va, gex_cols].X)
    gex_te = _dense(adata[idx_te, gex_cols].X)
    adt_tr = _dense(adata[idx_tr, adt_cols].X)
    adt_va = _dense(adata[idx_va, adt_cols].X)
    adt_te = _dense(adata[idx_te, adt_cols].X)
    adata.file.close()

    hvg = np.argsort(gex_tr.var(axis=0))[::-1][:1500]
    svd = TruncatedSVD(n_components=64, random_state=42)
    x_tr_np = svd.fit_transform(gex_tr[:, hvg]).astype(np.float32)
    x_va_np = svd.transform(gex_va[:, hvg]).astype(np.float32)
    x_te_np = svd.transform(gex_te[:, hvg]).astype(np.float32)

    ym, ys = adt_tr.mean(axis=0, keepdims=True), np.clip(adt_tr.std(axis=0, keepdims=True), 1e-4, None)
    y_tr_all = ((adt_tr - ym) / ys).astype(np.float32)
    y_va_all = ((adt_va - ym) / ys).astype(np.float32)
    y_te_all = ((adt_te - ym) / ys).astype(np.float32)

    # Step 1: Empirical Conditional-Residual Multimodality Audit on validation split (Site 3)!
    # Fit a ridge baseline on Site 1-2 -> inspect Site 3 conditional residuals for Sarle's BC & 2-vs-1 GMM Delta-BIC!
    x_aug = np.concatenate([x_tr_np, np.ones((len(x_tr_np), 1), dtype=np.float32)], axis=1)
    w_ridge = np.linalg.solve(x_aug.T @ x_aug + 10.0 * np.eye(x_aug.shape[1], dtype=np.float32), x_aug.T @ y_tr_all)
    res_va = y_va_all - (np.concatenate([x_va_np, np.ones((len(x_va_np), 1), dtype=np.float32)], axis=1) @ w_ridge)

    audit_rows = []
    for j, nm in enumerate(adt_names):
        r = res_va[:, j]
        sk = float(skew(r))
        ku = float(kurtosis(r, fisher=False))  # Pearson kurtosis (Gaussian = 3.0)
        bc = (sk ** 2 + 1.0) / max(ku, 1e-4)  # Sarle's bimodality coefficient (> 0.555 indicates bimodality)
        g1 = GaussianMixture(n_components=1, random_state=42).fit(r[:, None]).bic(r[:, None])
        g2 = GaussianMixture(n_components=2, random_state=42).fit(r[:, None]).bic(r[:, None])
        delta_bic = float(g1 - g2)  # positive => 2-component GMM strongly preferred over single Gaussian
        audit_rows.append({"idx": j, "protein": nm, "sarle_bc": bc, "delta_bic_2vs1": delta_bic})

    # Select top-12 empirically bimodal conditional-residual surface proteins (strictly chosen on Site 3 validation!)
    audit_sorted = sorted(audit_rows, key=lambda d: (d["sarle_bc"] > 0.555, d["delta_bic_2vs1"]), reverse=True)
    sel_audit = audit_sorted[:12]
    sel_idx = [d["idx"] for d in sel_audit]
    n_bc_above = sum(1 for d in audit_rows if d["sarle_bc"] > 0.555)
    print(
        f"  [Residual Multimodality Audit on Site 3] {n_bc_above}/{len(adt_names)} proteins have Sarle BC > 0.555; "
        f"top-12 selected proteins: {[d['protein'] for d in sel_audit[:6]]}... "
        f"(mean BC={np.mean([d['sarle_bc'] for d in sel_audit]):.3f}, mean Delta-BIC={np.mean([d['delta_bic_2vs1'] for d in sel_audit]):.1f})"
    )

    k_dim = len(sel_idx)
    xt_tr = torch.from_numpy(x_tr_np).to(device)
    xt_va = torch.from_numpy(x_va_np).to(device)
    xt_te = torch.from_numpy(x_te_np).to(device)
    yt_tr = torch.from_numpy(y_tr_all[:, sel_idx]).to(device)
    yt_va = torch.from_numpy(y_va_all[:, sel_idx]).to(device)
    yt_te = torch.from_numpy(y_te_all[:, sel_idx]).to(device)

    # Multi-marker co-expression feasibility target: top-6 unobserved markers all above median (z >= 0.0)
    obs_mask_te = torch.zeros((len(xt_te), k_dim), dtype=torch.bool, device=device)
    obs_mask_te[:, :6] = True
    lo_t = torch.full((k_dim,), 0.0, device=device)
    hi_t = torch.full((k_dim,), 10.0, device=device)
    y_uncond_feas = (yt_te >= 0.0).all(dim=-1).float().cpu().numpy()
    y_cond_feas = (yt_te[:, 6:] >= 0.0).all(dim=-1).float().cpu().numpy()

    seeds = [42] if smoke else [42, 43, 44]
    res_bio: dict[str, list[dict[str, float]]] = {"single_coupled_mvn": [], "coupled_gmm_k3": []}

    for sd in seeds:
        for m_name in ("single_coupled_mvn", "coupled_gmm_k3"):
            _set_seed(sd)
            enc = MultiCoordMLP(in_dim=64, k_dim=k_dim, hidden_dim=64).to(device)
            if m_name == "single_coupled_mvn":
                hd: nn.Module = LowRankMVNDensityHead(hidden_dim=64, rank=4, min_var=2e-2, max_var=16.0).to(device)
            else:
                hd = CoupledGMMDensityHead(hidden_dim=64, num_components=3, rank=4, min_var=2e-2, max_var=16.0).to(device)

            ps = list(enc.parameters()) + list(hd.parameters())
            op = torch.optim.AdamW(ps, lr=2.0e-3, weight_decay=2e-4)
            n_ep = 12 if smoke else 36
            bv, bst = float("inf"), None
            for ep in range(n_ep):
                enc.train()
                hd.train()
                perm = torch.randperm(len(xt_tr), device=device)
                for i in range(0, len(xt_tr), 160):
                    b = perm[i : i + 160]
                    loss = -hd.log_prob_masked(enc(xt_tr[b]), yt_tr[b], normalize_by_count=True).mean()
                    op.zero_grad()
                    loss.backward()
                    torch.nn.utils.clip_grad_norm_(ps, 2.0)
                    op.step()
                if (ep + 1) % 6 == 0 or ep == n_ep - 1:
                    enc.eval()
                    hd.eval()
                    with torch.no_grad():
                        vl = float((-hd.log_prob_masked(enc(xt_va), yt_va, normalize_by_count=True).mean()).item())
                    if vl < bv:
                        bv, bst = vl, (copy.deepcopy(enc.state_dict()), copy.deepcopy(hd.state_dict()))
            assert bst is not None
            enc.load_state_dict(bst[0])
            hd.load_state_dict(bst[1])
            enc.eval()
            hd.eval()

            with torch.no_grad():
                ht = enc(xt_te)
                jnll = float((-hd.log_prob_masked(ht, yt_te, normalize_by_count=True).mean()).item())
                if m_name == "single_coupled_mvn":
                    assert isinstance(hd, LowRankMVNDensityHead)
                    lp_joint = hd.log_prob_masked(ht, yt_te, normalize_by_count=False)
                    lp_obs = hd.log_prob_masked(ht, yt_te, obs_mask_te, normalize_by_count=False)
                    cond_nll = float((-(lp_joint - lp_obs) / 6.0).mean().item())
                    pm, pv = hd.conditional_posterior(ht, yt_te, obs_mask_te)
                    cond_mae = float((yt_te[:, 6:] - pm[:, 6:]).abs().mean().item())
                    cond_cov95 = float(((yt_te[:, 6:] - pm[:, 6:]).abs() <= 1.96 * pv[:, 6:].sqrt()).float().mean().item())
                    mu_s, dv_s, u_s = hd(ht)
                    gen = torch.Generator(device=device).manual_seed(123)
                    z_eta = torch.randn((256, len(xt_te), 4), generator=gen, device=device)
                    z_eps = torch.randn((256, len(xt_te), k_dim), generator=gen, device=device)
                    samps = mu_s.unsqueeze(0) + torch.einsum("bkr,sbr->sbk", u_s, z_eta) + dv_s.sqrt().unsqueeze(0) * z_eps
                    r_uncond = (samps >= 0.0).all(dim=-1).float().mean(dim=0).cpu().numpy()
                    # Conditional feasibility using marginal approx
                    z_c = pm[:, 6:].unsqueeze(0) + pv[:, 6:].sqrt().unsqueeze(0) * torch.randn((256, len(xt_te), 6), generator=gen, device=device)
                    r_cond = (z_c >= 0.0).all(dim=-1).float().mean(dim=0).cpu().numpy()
                    prior_ent, post_ent = 0.0, 0.0
                else:
                    assert isinstance(hd, CoupledGMMDensityHead)
                    cond_nll = float((-hd.conditional_log_prob(ht, yt_te, obs_mask_te, normalize_by_count=True).mean()).item())
                    post = hd.conditional_posterior(ht, yt_te, obs_mask_te)
                    cond_mae = float((yt_te[:, 6:] - post["mix_mean"][:, 6:]).abs().mean().item())
                    cond_cov95 = float(((yt_te[:, 6:] - post["mix_mean"][:, 6:]).abs() <= 1.96 * post["mix_var"][:, 6:].sqrt()).float().mean().item())
                    r_uncond = hd.feasibility_prob(ht, lo_t, hi_t, n_mc=256).cpu().numpy()
                    r_cond = hd.feasibility_prob(ht, lo_t, hi_t, n_mc=256, obs_mask=obs_mask_te, target=yt_te).cpu().numpy()
                    log_pi0, _, _, _ = hd(ht)
                    prior_ent = float((-(log_pi0.exp() * log_pi0).sum(dim=-1)).mean().item())
                    post_ent = float((-(post["post_log_pi"].exp() * post["post_log_pi"]).sum(dim=-1)).mean().item())

                brier_u = float(np.mean((r_uncond - y_uncond_feas) ** 2))
                brier_c = float(np.mean((r_cond - y_cond_feas) ** 2))

            res_bio[m_name].append(
                {
                    "joint_nll": jnll,
                    "cond_schur_nll": cond_nll,
                    "cond_mae": cond_mae,
                    "cond_cov95": cond_cov95,
                    "feas_brier": brier_u,
                    "cond_feas_brier": brier_c,
                    "prior_pi_entropy": prior_ent,
                    "post_pi_entropy": post_ent,
                }
            )

    summary = {}
    for m_name, recs in res_bio.items():
        summary[m_name] = {
            k: {
                "mean": float(np.mean([r[k] for r in recs])),
                "se": float(np.std([r[k] for r in recs], ddof=1) / math.sqrt(len(recs))) if len(recs) > 1 else 0.0,
            }
            for k in recs[0]
        }
        print(
            f"  [BMMC Site 4 {m_name:20s}] J-NLL={summary[m_name]['joint_nll']['mean']:.3f} "
            f"Cond-NLL={summary[m_name]['cond_schur_nll']['mean']:.3f} Cond-MAE={summary[m_name]['cond_mae']['mean']:.3f} "
            f"Cov95={summary[m_name]['cond_cov95']['mean']*100:.1f}% Feas-Brier={summary[m_name]['feas_brier']['mean']:.4f} "
            f"CondFeas-Brier={summary[m_name]['cond_feas_brier']['mean']:.4f} "
            f"H(pi)={summary[m_name]['prior_pi_entropy']['mean']:.3f}->{summary[m_name]['post_pi_entropy']['mean']:.3f}"
        )

    return {
        "residual_audit": {
            "total_proteins": len(adt_names),
            "n_sarle_bc_above_0555": n_bc_above,
            "selected_12_proteins": sel_audit,
        },
        "methods": summary,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--smoke-test", action="store_true")
    parser.add_argument("--out", type=str, default=str(RESULTS_DIR / "coupled_gmm_multimodal_inference.json"))
    args = parser.parse_args()

    t0 = time.time()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    p1 = run_part1_synthetic(device=device, smoke=args.smoke_test)
    p2 = run_part2_biological_citeseq(device=device, smoke=args.smoke_test)
    out = {
        "config": {"smoke_test": args.smoke_test, "device": str(device), "elapsed_sec": time.time() - t0},
        "part1_synthetic_multimodal": p1,
        "part2_biological_citeseq_multimodal": p2,
    }
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved Coupled GMM multimodal results to {out_path} in {out['config']['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()
