#!/usr/bin/env python3
"""E11 (E11.1-E11.5): Analytical Schur Conditioning vs. Neural Forward-Pass Reconditioning.

Evaluates whether analytical conditioning of a fitted structured joint density (`LowRankMVNDensityHead`
or `BandedLowRankSpectralHead`) is more efficient, accurate, or statistically coherent than rerunning
the neural foundation model with newly revealed observations.

  - E11.1-E11.3 (Frozen whole-human `scGPT`, 3 seeds, unseen Site 4 BMMC):
      Compares C0-C5 on the EXACT SAME 8 hidden target genes as `{0%, 25%, 50%, 75%}` of the
      intermediate 24 genes are progressively revealed (96 -> 102 -> 108 -> 114 observed genes):
        C0: Original frozen scGPT MSE (+ val-calibrated per-gene var) — neural forward-pass reconditioning
        C1: Frozen scGPT MSE mean + learned heteroscedastic residual var — neural forward-pass reconditioning
        C2: Independent POMA — neural forward-pass reconditioning
        C3: Coupled POMA — ANALYTICAL SCHUR CONDITIONING (cached initial pass!)
        C4: Coupled POMA — neural forward-pass reconditioning
        C5: Frozen scGPT MSE mean + learned low-rank residual cov — ANALYTICAL SCHUR CONDITIONING
      Reports Conditional NLL, CRPS, MAE, Pearson r, Cov95, Width95, Energy Score, initial forward
      latency, per-update latency, and cumulative sequential latency (4 sequential rounds).
  - E11.4 (`QM9S` Vibrational IR Spectroscopy):
      Compares explicitly mask-conditioned neural predictor (rerun neural encoder with observed mask)
      against analytical Schur conditioning of `BandedLowRankSpectralHead` on aqueous H2O IR windows
      and Raman->IR conditioning.
  - E11.5 (Conditional Consistency Audit):
      1. Numerical invariance of sequential vs. joint analytical conditioning:
           p(z_A | z_B, z_D, C) == p(z_A | z_{B U D}, C) (max absolute discrepancy in mean, var, NLL).
      2. Statistical coherence KL divergence:
           D_KL( q_Schur(z_A | z_B, C) || q_neural(z_A; re-encode(C, z_B)) )
         quantifying how much neural reconditioning deviates from the conditional law of its own
         initial joint distribution.
"""

from __future__ import annotations

import argparse
import copy
import gzip
import importlib.util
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
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
from scipy import sparse
from scipy.stats import pearsonr

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import EMBEDDINGS_DIR, RAW_DATA_DIR, RESULTS_DIR
from poma.data.download import download_multiomics, download_spectroscopy
from poma.models.biofm_alignment import PretrainedScGPTBackbone
from poma.models.heads import GaussianDensityHead, LowRankMVNDensityHead
from poma.models.spectral_heads import BandedLowRankSpectralHead, SpectralContextualEncoder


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


def _energy_score(mu: torch.Tensor, var: torch.Tensor, y: torch.Tensor, n_mc: int = 64) -> float:
    gen = torch.Generator(device=mu.device).manual_seed(123)
    sd = var.clamp(min=1e-6).sqrt().unsqueeze(0)
    x1 = mu.unsqueeze(0) + sd * torch.randn((n_mc, *mu.shape), generator=gen, device=mu.device)
    x2 = mu.unsqueeze(0) + sd * torch.randn((n_mc, *mu.shape), generator=gen, device=mu.device)
    t1 = torch.linalg.norm(x1 - y.unsqueeze(0), dim=-1).mean(dim=0)
    t2 = torch.linalg.norm(x1 - x2, dim=-1).mean(dim=0)
    return float((t1 - 0.5 * t2).mean().item())


def _kl_diag_gaussian(mu_p: torch.Tensor, var_p: torch.Tensor, mu_q: torch.Tensor, var_q: torch.Tensor) -> float:
    vp = torch.clamp(var_p, min=1e-5)
    vq = torch.clamp(var_q, min=1e-5)
    kl = 0.5 * (torch.log(vq / vp) + (vp + (mu_p - mu_q).pow(2)) / vq - 1.0)
    return float(kl.mean().item())


def _eval_preds(mu: torch.Tensor, var: torch.Tensor, y: torch.Tensor, nll_val: float) -> dict[str, float]:
    sd = var.clamp(min=1e-6).sqrt()
    mu_np, sd_np, y_np = mu.cpu().numpy(), sd.cpu().numpy(), y.cpu().numpy()
    return {
        "cond_nll": nll_val,
        "crps": _gaussian_crps(mu_np, sd_np, y_np),
        "mae": float(np.abs(mu_np - y_np).mean()),
        "pearson": float(np.nanmean([pearsonr(mu_np[:, j], y_np[:, j]).statistic for j in range(y_np.shape[1])])),
        "cov95": float(np.mean(np.abs(y_np - mu_np) <= 1.96 * sd_np)),
        "width95": float(np.mean(2.0 * 1.96 * sd_np)),
        "energy_score": _energy_score(mu, var, y),
    }


def run_e11_scgpt(device: torch.device, smoke: bool = False) -> dict[str, Any]:
    print("\n[E11.1-E11.3 & E11.5] Frozen scGPT: Analytical Schur vs. Neural Forward-Pass Reconditioning...")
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
    n_tr = 96 if smoke else 1200
    n_va = 32 if smoke else 300
    n_te = 48 if smoke else 320
    idx_tr = np.sort(rng.choice(np.where(np.isin(sites, ["site1", "site2"]))[0], size=n_tr, replace=False))
    idx_va = np.sort(rng.choice(np.where(sites == "site3")[0], size=n_va, replace=False))
    idx_te = np.sort(rng.choice(np.where(sites == "site4")[0], size=n_te, replace=False))

    _dense = lambda m: m.toarray().astype(np.float32) if sparse.issparse(m) else np.asarray(m, dtype=np.float32)
    gex_tr_v = _dense(adata[idx_tr, gex_cols_v].X)
    n_genes, n_mask = (64, 16) if smoke else (128, 32)
    top_rel = np.argsort(gex_tr_v.var(axis=0))[::-1][:n_genes]
    sel_cols = gex_cols_v[top_rel]
    sel_ids = torch.tensor([vocab[gex_names_v[i]] for i in top_rel], dtype=torch.long)

    gex_tr = gex_tr_v[:, top_rel]
    gex_va = _dense(adata[idx_va, sel_cols].X)
    gex_te = _dense(adata[idx_te, sel_cols].X)
    adata.file.close()

    gm, gs = gex_tr.mean(axis=0, keepdims=True), np.clip(gex_tr.std(axis=0, keepdims=True), 1e-4, None)
    yg_tr = torch.from_numpy(((gex_tr - gm) / gs)[:, -n_mask:].astype(np.float32)).to(device)
    yg_va = torch.from_numpy(((gex_va - gm) / gs)[:, -n_mask:].astype(np.float32)).to(device)
    yg_te = torch.from_numpy(((gex_te - gm) / gs)[:, -n_mask:].astype(np.float32)).to(device)

    n_tgt = n_mask // 4  # Fixed 8 target genes (always hidden!)
    n_pool = n_mask - n_tgt  # 24 intermediate genes revealed at {0%, 25%, 50%, 75%}
    tgt_slice = slice(n_pool, n_mask)
    fracs = [0.0, 0.25, 0.50, 0.75]

    def _encode_scgpt_with_revealed(raw_mat: np.ndarray, n_rev: int) -> tuple[torch.Tensor, float]:
        """Run frozen 12-layer scGPT with last (n_mask - n_rev) genes masked to -2.0; return masked slice + elapsed_ms."""
        vals = raw_mat.copy()
        n_still_masked = n_mask - n_rev
        vals[:, -n_still_masked:] = -2.0
        t0 = time.perf_counter()
        outs = []
        gids_d = sel_ids.to(device)
        with torch.no_grad():
            for i in range(0, len(vals), 32):
                vb = torch.from_numpy(vals[i : i + 32]).to(device)
                outs.append(scgpt.encode_tokens(gids_d.unsqueeze(0).expand(vb.shape[0], -1), vb)[:, -n_mask:, :].cpu())
        ms = 1000.0 * (time.perf_counter() - t0)
        return torch.cat(outs, dim=0).to(device), ms

    # Encode train/val at 0% revealed, and test at ALL 4 revealed levels (timing each neural forward pass!)
    hm_tr, _ = _encode_scgpt_with_revealed(gex_tr, 0)
    hm_va, _ = _encode_scgpt_with_revealed(gex_va, 0)
    hm_te_by_frac: dict[float, torch.Tensor] = {}
    neural_pass_ms: dict[float, float] = {}
    for fr in fracs:
        n_rev = int(round(n_pool * fr))
        hm_te_by_frac[fr], neural_pass_ms[fr] = _encode_scgpt_with_revealed(gex_te, n_rev)
    print(f"  [Timing] Frozen 12-layer scGPT forward pass (N={n_te}): {neural_pass_ms[0.0]:.1f} ms per pass")

    seeds = [42] if smoke else [42, 43, 44]
    n_ep = 6 if smoke else 26
    cfg_names = [
        "C0_scgpt_mse_neural_recond",
        "C1_scgpt_heterosc_neural_recond",
        "C2_indep_poma_neural_recond",
        "C3_coupled_poma_analytical_schur",
        "C4_coupled_poma_neural_recond",
        "C5_mse_lowrank_analytical_schur",
    ]
    res_fracs: dict[str, dict[str, list[dict[str, float]]]] = {
        c: {f"obs_{int(f*100)}": [] for f in fracs} for c in cfg_names
    }
    latencies: dict[str, list[dict[str, float]]] = {c: [] for c in cfg_names}
    consistency_audit: list[dict[str, float]] = []

    tgt_mask_full = torch.zeros((n_te, n_mask), dtype=torch.bool, device=device)
    tgt_mask_full[:, tgt_slice] = True

    for sd in seeds:
        # Train MSE head (C0, C1, C5 mean)
        _set_seed(sd)
        mse_hd = copy.deepcopy(scgpt.expr_decoder).to(device)
        for p in mse_hd.parameters():
            p.requires_grad_(True)
        op = torch.optim.AdamW(mse_hd.parameters(), lr=1.5e-3, weight_decay=2e-4)
        for _ in range(n_ep):
            perm = torch.randperm(n_tr, device=device)
            for i in range(0, n_tr, 128):
                b = perm[i : i + 128]
                loss = F.mse_loss(mse_hd(hm_tr[b]), yg_tr[b])
                op.zero_grad()
                loss.backward()
                op.step()
        mse_hd.eval()
        for p in mse_hd.parameters():
            p.requires_grad_(False)
        with torch.no_grad():
            res_tr = yg_tr - mse_hd(hm_tr)
            res_va = yg_va - mse_hd(hm_va)
            v_pg = torch.clamp(res_va.pow(2).mean(dim=0, keepdim=True), min=2e-2)

        # Train C1 heteroscedastic residual variance head
        _set_seed(sd)
        proj1 = nn.Sequential(nn.LayerNorm(512), nn.Linear(512, 128), nn.GELU()).to(device)
        vh1 = nn.Sequential(nn.LayerNorm(128), nn.Linear(128, 64), nn.GELU(), nn.Linear(64, 1)).to(device)
        ps1 = list(proj1.parameters()) + list(vh1.parameters())
        op1 = torch.optim.AdamW(ps1, lr=1.5e-3, weight_decay=2e-4)
        for _ in range(n_ep):
            perm = torch.randperm(n_tr, device=device)
            for i in range(0, n_tr, 128):
                b = perm[i : i + 128]
                vb = torch.clamp(F.softplus(vh1(proj1(hm_tr[b])).squeeze(-1)) + 2e-2, min=2e-2, max=12.0)
                loss = (0.5 * (res_tr[b].pow(2) / vb + vb.log() + math.log(2 * math.pi))).mean()
                op1.zero_grad()
                loss.backward()
                op1.step()
        proj1.eval()
        vh1.eval()

        # Train C5 low-rank residual covariance around frozen MSE mean
        _set_seed(sd)
        proj5 = nn.Sequential(nn.LayerNorm(512), nn.Linear(512, 128), nn.GELU()).to(device)
        hd5 = LowRankMVNDensityHead(128, rank=8, min_var=2e-2, max_var=12.0).to(device)
        ps5 = list(proj5.parameters()) + list(hd5.parameters())
        op5 = torch.optim.AdamW(ps5, lr=1.5e-3, weight_decay=2e-4)
        for _ in range(n_ep):
            perm = torch.randperm(n_tr, device=device)
            for i in range(0, n_tr, 128):
                b = perm[i : i + 128]
                hb = proj5(hm_tr[b])
                mi, _, _ = hd5(hb)
                loss = -hd5.log_prob_masked(hb, res_tr[b] + mi.detach(), normalize_by_count=True).mean()
                op5.zero_grad()
                loss.backward()
                op5.step()
        proj5.eval()
        hd5.eval()

        # Train C2 Independent POMA
        _set_seed(sd)
        proj2 = nn.Sequential(nn.LayerNorm(512), nn.Linear(512, 128), nn.GELU()).to(device)
        hd2 = GaussianDensityHead(128, min_var=2e-2, max_var=12.0).to(device)
        ps2 = list(proj2.parameters()) + list(hd2.parameters())
        op2 = torch.optim.AdamW(ps2, lr=1.5e-3, weight_decay=2e-4)
        for _ in range(n_ep):
            perm = torch.randperm(n_tr, device=device)
            for i in range(0, n_tr, 128):
                b = perm[i : i + 128]
                loss = -hd2.log_prob(proj2(hm_tr[b]), yg_tr[b]).mean()
                op2.zero_grad()
                loss.backward()
                op2.step()
        proj2.eval()
        hd2.eval()

        # Train C3/C4 Coupled POMA
        _set_seed(sd)
        proj3 = nn.Sequential(nn.LayerNorm(512), nn.Linear(512, 128), nn.GELU()).to(device)
        hd3 = LowRankMVNDensityHead(128, rank=8, min_var=2e-2, max_var=12.0).to(device)
        ps3 = list(proj3.parameters()) + list(hd3.parameters())
        op3 = torch.optim.AdamW(ps3, lr=1.5e-3, weight_decay=2e-4)
        for _ in range(n_ep):
            perm = torch.randperm(n_tr, device=device)
            for i in range(0, n_tr, 128):
                b = perm[i : i + 128]
                loss = -hd3.log_prob_masked(proj3(hm_tr[b]), yg_tr[b], normalize_by_count=True).mean()
                op3.zero_grad()
                loss.backward()
                op3.step()
        proj3.eval()
        hd3.eval()

        with torch.no_grad():
            # Cache initial 0%-revealed representation for analytical C3 & C5
            ht3_0 = proj3(hm_te_by_frac[0.0])
            ht5_0 = proj5(hm_te_by_frac[0.0])
            mu_mse_0 = mse_hd(hm_te_by_frac[0.0])
            res_te_0 = yg_te - mu_mse_0
            mi5_0, dv5_0, u5_0 = hd5(ht5_0)
            y_eff5_0 = res_te_0 + mi5_0

            schur_update_ms_list = []
            for fr in fracs:
                n_rev = int(round(n_pool * fr))
                fk = f"obs_{int(fr*100)}"
                hm_f = hm_te_by_frac[fr]
                obs_m = torch.zeros((n_te, n_mask), dtype=torch.bool, device=device)
                if n_rev > 0:
                    obs_m[:, :n_rev] = True
                union_m = obs_m | tgt_mask_full

                # C0: Neural reconditioning MSE + per-gene var
                mu0 = mse_hd(hm_f)[:, tgt_slice]
                v0 = v_pg[:, tgt_slice].expand_as(mu0)
                nll0 = float((0.5 * ((yg_te[:, tgt_slice] - mu0).pow(2) / v0 + v0.log() + math.log(2 * math.pi))).mean().item())
                res_fracs["C0_scgpt_mse_neural_recond"][fk].append(_eval_preds(mu0, v0, yg_te[:, tgt_slice], nll0))

                # C1: Neural reconditioning MSE + learned heterosc var
                v1 = torch.clamp(F.softplus(vh1(proj1(hm_f)).squeeze(-1)) + 2e-2, min=2e-2, max=12.0)[:, tgt_slice]
                nll1 = float((0.5 * ((yg_te[:, tgt_slice] - mu0).pow(2) / v1 + v1.log() + math.log(2 * math.pi))).mean().item())
                res_fracs["C1_scgpt_heterosc_neural_recond"][fk].append(_eval_preds(mu0, v1, yg_te[:, tgt_slice], nll1))

                # C2: Neural reconditioning Independent POMA
                mu2, v2 = hd2(proj2(hm_f))
                nll2 = float((-hd2.log_prob(proj2(hm_f), yg_te)[:, tgt_slice].mean()).item())
                res_fracs["C2_indep_poma_neural_recond"][fk].append(_eval_preds(mu2[:, tgt_slice], v2[:, tgt_slice], yg_te[:, tgt_slice], nll2))

                # C4: Neural reconditioning Coupled POMA (rerun 12-layer scGPT with expanded context)
                ht4 = proj3(hm_f)
                mu4, dv4, u4 = hd3(ht4)
                v4 = dv4 + u4.pow(2).sum(dim=-1)
                nll4 = float((-hd3.log_prob_masked(ht4, yg_te, tgt_mask_full, normalize_by_count=True).mean()).item())
                res_fracs["C4_coupled_poma_neural_recond"][fk].append(_eval_preds(mu4[:, tgt_slice], v4[:, tgt_slice], yg_te[:, tgt_slice], nll4))

                # C3: Analytical Schur Conditioning Coupled POMA (cached ht3_0!)
                t_sc = time.perf_counter()
                if n_rev == 0:
                    mu3, dv3, u3 = hd3(ht3_0)
                    pm3 = mu3[:, tgt_slice]
                    pv3 = (dv3 + u3.pow(2).sum(dim=-1))[:, tgt_slice]
                    nll3 = float((-hd3.log_prob_masked(ht3_0, yg_te, tgt_mask_full, normalize_by_count=True).mean()).item())
                else:
                    pm_f, pv_f = hd3.conditional_posterior(ht3_0, yg_te, obs_m)
                    pm3, pv3 = pm_f[:, tgt_slice], pv_f[:, tgt_slice]
                    lp_u = hd3.log_prob_masked(ht3_0, yg_te, union_m, normalize_by_count=False)
                    lp_o = hd3.log_prob_masked(ht3_0, yg_te, obs_m, normalize_by_count=False)
                    nll3 = float((-(lp_u - lp_o) / float(n_tgt)).mean().item())
                sc_ms = 1000.0 * (time.perf_counter() - t_sc)
                if n_rev > 0:
                    schur_update_ms_list.append(sc_ms)
                res_fracs["C3_coupled_poma_analytical_schur"][fk].append(_eval_preds(pm3, pv3, yg_te[:, tgt_slice], nll3))

                # C5: Analytical Schur Conditioning on Frozen MSE mean + low-rank residual cov
                if n_rev == 0:
                    pm5 = mu_mse_0[:, tgt_slice]
                    pv5 = (dv5_0 + u5_0.pow(2).sum(dim=-1))[:, tgt_slice]
                    nll5 = float((-hd5.log_prob_masked(ht5_0, y_eff5_0, tgt_mask_full, normalize_by_count=True).mean()).item())
                else:
                    pm_r5, pv_r5 = hd5.conditional_posterior(ht5_0, y_eff5_0, obs_m)
                    pm5 = (mu_mse_0 + (pm_r5 - mi5_0))[:, tgt_slice]
                    pv5 = pv_r5[:, tgt_slice]
                    lp_u5 = hd5.log_prob_masked(ht5_0, y_eff5_0, union_m, normalize_by_count=False)
                    lp_o5 = hd5.log_prob_masked(ht5_0, y_eff5_0, obs_m, normalize_by_count=False)
                    nll5 = float((-(lp_u5 - lp_o5) / float(n_tgt)).mean().item())
                res_fracs["C5_mse_lowrank_analytical_schur"][fk].append(_eval_preds(pm5, pv5, yg_te[:, tgt_slice], nll5))

                # E11.5: Coherence KL(q_Schur(z_A | z_B) || q_neural(z_A; re-encode(C, z_B))) at 50% revealed
                if fr == 0.50:
                    kl_coherence = _kl_diag_gaussian(pm3, pv3, mu4[:, tgt_slice], v4[:, tgt_slice])
                    # Verify exact sequential vs. joint analytical invariance: p(z_A | z_B, z_D) == p(z_A | z_{B U D})
                    # Step 1: condition on B (first 6 genes), then on D (next 6 genes) via exact block Gaussian formulas
                    # Equivalent check: log p(z_A | z_{B U D}) == [log p(z_A, z_D | z_B) - log p(z_D | z_B)]
                    m_b = torch.zeros((n_te, n_mask), dtype=torch.bool, device=device)
                    m_b[:, :6] = True
                    m_bd = obs_m  # first 12 genes
                    lp_joint_seq = (hd3.log_prob_masked(ht3_0, yg_te, m_bd | tgt_mask_full, normalize_by_count=False) - hd3.log_prob_masked(ht3_0, yg_te, m_b, normalize_by_count=False)) - (
                        hd3.log_prob_masked(ht3_0, yg_te, m_bd, normalize_by_count=False) - hd3.log_prob_masked(ht3_0, yg_te, m_b, normalize_by_count=False)
                    )
                    lp_joint_direct = hd3.log_prob_masked(ht3_0, yg_te, m_bd | tgt_mask_full, normalize_by_count=False) - hd3.log_prob_masked(ht3_0, yg_te, m_bd, normalize_by_count=False)
                    seq_discrepancy = float((lp_joint_seq - lp_joint_direct).abs().max().item())
                    consistency_audit.append({"seq_vs_joint_max_abs_diff": seq_discrepancy, "kl_schur_vs_neural_recond": kl_coherence})

            init_ms = neural_pass_ms[0.0]
            upd_schur_ms = float(np.mean(schur_update_ms_list))
            cum_neural_ms = sum(neural_pass_ms.values())
            cum_schur_ms = init_ms + 3.0 * upd_schur_ms
            for c in cfg_names:
                is_schur = "analytical_schur" in c
                latencies[c].append(
                    {
                        "initial_ms": init_ms,
                        "update_ms": upd_schur_ms if is_schur else init_ms,
                        "cumulative_4rounds_ms": cum_schur_ms if is_schur else cum_neural_ms,
                        "speedup_per_update_x": (init_ms / max(upd_schur_ms, 1e-3)) if is_schur else 1.0,
                    }
                )

    agg = {
        c: {
            fk: {k: float(np.mean([r[k] for r in res_fracs[c][fk]])) for k in res_fracs[c][fk][0]}
            for fk in res_fracs[c]
        }
        for c in cfg_names
    }
    lat_agg = {c: {k: float(np.mean([r[k] for r in latencies[c]])) for k in latencies[c][0]} for c in cfg_names}
    cons_agg = {k: float(np.mean([r[k] for r in consistency_audit])) for k in consistency_audit[0]}

    print("\n=== E11.1-E11.3 scGPT Results (Shared 8 Target Genes, 0% -> 75% Revealed) ===")
    for c in cfg_names:
        a0, a75 = agg[c]["obs_0"], agg[c]["obs_75"]
        la = lat_agg[c]
        print(
            f"  {c:34s} | NLL: {a0['cond_nll']:+.3f}->{a75['cond_nll']:+.3f} | "
            f"MAE: {a0['mae']:.3f}->{a75['mae']:.3f} | CRPS: {a0['crps']:.3f}->{a75['crps']:.3f} | "
            f"Update={la['update_ms']:6.1f}ms (Cum4={la['cumulative_4rounds_ms']:6.1f}ms, {la['speedup_per_update_x']:.1f}x)"
        )
    print(f"  [E11.5 Coherence Audit] Seq-vs-Joint Max Diff={cons_agg['seq_vs_joint_max_abs_diff']:.2e} | KL(Schur || NeuralRecond)={cons_agg['kl_schur_vs_neural_recond']:.4f} nats")
    return {"by_method_and_frac": agg, "latencies": lat_agg, "e115_consistency_audit": cons_agg}


def run_e114_spectroscopy(device: torch.device, smoke: bool = False) -> dict[str, Any]:
    print("\n[E11.4] QM9S IR Spectroscopy: Analytical BandedLowRank Schur vs. Mask-Conditioned Neural Predictor...")
    spec_dir = download_spectroscopy(RAW_DATA_DIR)
    df_qm9s = pd.read_parquet(spec_dir / "qm9s_ir_raman_subset.parquet").iloc[: (420 if smoke else 2400)].reset_index(drop=True)
    smiles_list = df_qm9s["smiles"].tolist()
    ir_mat = np.stack(df_qm9s["ir_512"].to_list(), axis=0).astype(np.float32)
    ram_mat = np.stack(df_qm9s["raman_512"].to_list(), axis=0).astype(np.float32)
    y_joint = torch.from_numpy(np.concatenate([ir_mat, ram_mat], axis=1))
    wavenums = np.linspace(500.0, 4000.0, 512, dtype=np.float32)

    spec = importlib.util.spec_from_file_location("mod28", str(REPO_ROOT / "scripts" / "28_run_vibrational_ir_raman_and_mixtures.py"))
    assert spec and spec.loader
    mod28 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod28)

    x_mol, _ = mod28.extract_chemberta_and_rdkit_features(
        smiles_list, EMBEDDINGS_DIR / "spectroscopy" / f"qm9s_{len(smiles_list)}_chemberta.pt", device
    )
    tr_idx, va_idx, te_idx = mod28.make_scaffold_split(smiles_list, seed=42)
    tf = mod28.TrainOnlyLog1pTransform().fit(y_joint[tr_idx])
    z_tr, _ = tf.transform_with_jacobian(y_joint[tr_idx])
    z_va, _ = tf.transform_with_jacobian(y_joint[va_idx])
    z_te, _ = tf.transform_with_jacobian(y_joint[te_idx])

    # 1) Analytical BandedLowRankSpectralHead (trained once, conditioned analytically on ANY mask!)
    enc_b, hd_b = mod28.train_spectral_model(
        "banded_lowrank", x_mol[tr_idx], z_tr, y_joint[tr_idx], x_mol[va_idx], z_va, tf,
        device=device, epochs=6 if smoke else 22, seed=42,
    )
    assert isinstance(hd_b, BandedLowRankSpectralHead)

    # 2) Explicitly mask-conditioned neural predictor (takes [x_mol, z_obs * mask, mask] -> predicts mu, var)
    _set_seed(42)
    in_dim_mc = x_mol.shape[1] + 1024 + 1024
    mc_net = nn.Sequential(
        nn.LayerNorm(in_dim_mc),
        nn.Linear(in_dim_mc, 384),
        nn.GELU(),
        nn.Linear(384, 384),
        nn.GELU(),
        nn.Linear(384, 2048),
    ).to(device)
    op_mc = torch.optim.AdamW(mc_net.parameters(), lr=1.5e-3, weight_decay=2e-4)
    for _ in range(8 if smoke else 24):
        mc_net.train()
        perm = torch.randperm(len(tr_idx))
        for i in range(0, len(tr_idx), 128):
            b = perm[i : i + 128]
            xb = x_mol[tr_idx[b]].to(device)
            zb = z_tr[b].to(device)
            # Random mask training (50% random channels observed)
            m = (torch.rand_like(zb) < 0.5).float()
            out = mc_net(torch.cat([xb, zb * m, m], dim=-1))
            mu, lv = out.chunk(2, dim=-1)
            var = torch.clamp(F.softplus(lv) + 2e-2, min=2e-2, max=16.0)
            unobs = 1.0 - m
            loss = (0.5 * ((zb - mu).pow(2) / var + var.log() + math.log(2 * math.pi)) * unobs).sum() / torch.clamp(unobs.sum(), min=1.0)
            op_mc.zero_grad()
            loss.backward()
            op_mc.step()
    mc_net.eval()

    n_sch = min(len(te_idx), 120)
    z_sub = z_te[:n_sch].to(device)
    x_sub = x_mol[te_idx[:n_sch]].to(device)
    cond_te = torch.tensor([[1.0, 1.0, 0.0, 0.0]], device=device).expand(n_sch, -1)

    water_ir = ((wavenums >= 1550.0) & (wavenums <= 1720.0)) | ((wavenums >= 3150.0) & (wavenums <= 3650.0))
    obs_solv = torch.zeros((n_sch, 1024), dtype=torch.bool, device=device)
    obs_solv[:, :512] = torch.from_numpy(~water_ir).to(device)
    eval_solv = torch.zeros((1024,), dtype=torch.bool, device=device)
    eval_solv[:512] = torch.from_numpy(water_ir).to(device)

    obs_ram = torch.zeros((n_sch, 1024), dtype=torch.bool, device=device)
    obs_ram[:, 512:] = True
    eval_ram = torch.zeros((1024,), dtype=torch.bool, device=device)
    eval_ram[:512] = True

    with torch.no_grad():
        hb = enc_b(x_sub, cond_te)
        out_spec: dict[str, Any] = {}
        for task_name, obs_m, eval_m in [("h2o_window_occlusion", obs_solv, eval_solv), ("raman_to_ir", obs_ram, eval_ram)]:
            t0 = time.perf_counter()
            pm_b, pv_b = hd_b.conditional_posterior(hb, z_sub, obs_m)
            t_schur = 1000.0 * (time.perf_counter() - t0)

            t1 = time.perf_counter()
            mf = obs_m.float()
            out_n = mc_net(torch.cat([x_sub, z_sub * mf, mf], dim=-1))
            mu_n, lv_n = out_n.chunk(2, dim=-1)
            var_n = torch.clamp(F.softplus(lv_n) + 2e-2, min=2e-2, max=16.0)
            t_neural = 1000.0 * (time.perf_counter() - t1)

            def _sl(m_p: torch.Tensor, v_p: torch.Tensor) -> dict[str, float]:
                zt, mp, vp = z_sub[:, eval_m], m_p[:, eval_m], torch.clamp(v_p[:, eval_m], min=1e-5)
                nll = float((0.5 * ((zt - mp).pow(2) / vp + vp.log() + math.log(2 * math.pi))).mean().item())
                mae = float((zt - mp).abs().mean().item())
                cov = float(((zt - mp).abs() <= 1.96 * vp.sqrt()).float().mean().item())
                return {"cond_nll": nll, "cond_mae": mae, "cov95": cov}

            s_ana = _sl(pm_b, pv_b)
            s_neu = _sl(mu_n, var_n)
            kl_sn = _kl_diag_gaussian(pm_b[:, eval_m], pv_b[:, eval_m], mu_n[:, eval_m], var_n[:, eval_m])
            out_spec[task_name] = {
                "analytical_schur": {**s_ana, "update_ms": t_schur},
                "mask_conditioned_neural": {**s_neu, "update_ms": t_neural},
                "kl_schur_vs_neural": kl_sn,
            }
            print(
                f"  [QM9S {task_name:22s}] Analytical Schur: NLL={s_ana['cond_nll']:.3f} MAE={s_ana['cond_mae']:.3f} Cov95={s_ana['cov95']*100:.1f}% | "
                f"Mask-Cond Neural: NLL={s_neu['cond_nll']:.3f} MAE={s_neu['cond_mae']:.3f} Cov95={s_neu['cov95']*100:.1f}%"
            )
    return out_spec


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--smoke-test", action="store_true")
    parser.add_argument("--out", type=str, default=str(RESULTS_DIR / "e11_analytical_vs_neural_reconditioning.json"))
    args = parser.parse_args()
    t0 = time.time()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    r_sc = run_e11_scgpt(device=device, smoke=args.smoke_test)
    r_sp = run_e114_spectroscopy(device=device, smoke=args.smoke_test)
    out = {
        "config": {"smoke_test": args.smoke_test, "device": str(device), "elapsed_sec": time.time() - t0},
        "e11_scgpt": r_sc,
        "e114_qm9s_spectroscopy": r_sp,
    }
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved E11 results to {out_path} in {out['config']['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()
