#!/usr/bin/env python3
"""Reverse `scGPT | (ESM-2 + ADT)` Alignment Symmetry: Balanced Value-Embedding + Unfrozen POMA Head + InfoNCE.

Diagnoses and closes the reverse `scGPT | ADT` cell-matching gap observed in `scripts/36` / `scripts/37`
(where `Rev(scGPT | ADT)` improved masked-mRNA J-NLL but stayed at `FOSCTTM = 0.500`):
  1. Replaces the signal-diluted `[320-dim constant ESM-2 || 1-dim scalar ADT]` concatenation with
     balanced `scGPT`-style additive protein-identity + continuous-value embeddings:
       `tok = LN(Linear_id(ESM2) + MLP_val(ADT))` -> 16 protein-program tokens.
  2. Compares a **4-way controlled ablation** on the exact same unseen Site 4 BMMC CITE-seq split
     (12-layer pretrained `scGPT` backbone 100% frozen throughout; `N = 256` unseen Site 4 cells):
       (A) Balanced ADT + Frozen `scGPT` POMA head (`lam = 0.0`)
       (B) Balanced ADT + Frozen `scGPT` POMA head (`lam = 0.3` symmetric output-space InfoNCE)
       (C) Balanced ADT + Unfrozen `scGPT` POMA head (`lam = 0.0`)
       (D) Balanced ADT + Unfrozen `scGPT` POMA head (`lam = 0.3` symmetric output-space InfoNCE)
  3. Evaluates Step-0 `tanh(3*gate) == 0` bit-exact identity, Step-1 gradient flow on `gate`,
     cross-attention, and (when unfrozen) the `scGPT` POMA head, Reverse `scGPT | ADT` masked-mRNA
     J-NLL / Pearson / Cov95 / FOSCTTM / Hit@1 / Hit@5 / Hit@20, and **Bidirectional Two-BioFM PMI**
     combining Forward `ADT | scGPT` + Reverse `scGPT | ADT` on the exact same 256 unseen Site 4 cells.
"""

from __future__ import annotations

import argparse
import copy
import gzip
import json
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

from poma.config import EMBEDDINGS_DIR, RAW_DATA_DIR, RESULTS_DIR
from poma.data.download import download_multiomics
from poma.models.biofm_alignment import LogiCAPOMACrossModalBlock, PretrainedScGPTBackbone
from poma.models.heads import LowRankMVNDensityHead


def _set_seed(seed: int) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def _eval_foscttm_and_hits(sim_mat: np.ndarray) -> dict[str, float]:
    n = sim_mat.shape[0]
    ranks, fos = [], []
    for i in range(n):
        s_i = sim_mat[i]
        gt = s_i[i]
        better = float(np.sum(s_i > gt) + 0.5 * (np.sum(s_i == gt) - 1))
        ranks.append(better + 1.0)
        fos.append(better / max(n - 1, 1))
    r_arr = np.asarray(ranks, dtype=np.float64)
    return {
        "foscttm": float(np.mean(fos)),
        "hit1": float(np.mean(r_arr <= 1.0)),
        "hit5": float(np.mean(r_arr <= 5.0)),
        "hit20": float(np.mean(r_arr <= 20.0)),
        "median_rank": float(np.median(r_arr)),
    }


class BalancedESM2ADTEncoder(nn.Module):
    """Balanced `scGPT`-style protein-identity + continuous-abundance token encoder.

    Avoids the 320:1 dimensionality imbalance of concatenating a constant 320-dim ESM-2 embedding
    with a single scalar abundance before LayerNorm. Each protein token combines a 128-dim ESM-2
    sequence embedding with a 128-dim nonlinear abundance embedding (additive + FiLM gating),
    then pools into 16 protein-program tokens for fast cross-attention.
    """

    def __init__(self, esm_dim: int = 320, hidden_dim: int = 128, n_pool: int = 16) -> None:
        super().__init__()
        self.n_pool = n_pool
        self.id_proj = nn.Sequential(nn.LayerNorm(esm_dim), nn.Linear(esm_dim, hidden_dim))
        self.val_proj = nn.Sequential(
            nn.Linear(1, hidden_dim),
            nn.GELU(),
            nn.Linear(hidden_dim, hidden_dim),
        )
        self.film_scale = nn.Linear(1, hidden_dim)
        self.out_norm = nn.LayerNorm(hidden_dim)

    def forward(self, esm_emb: torch.Tensor, za_batch: torch.Tensor) -> torch.Tensor:
        # esm_emb: (K_adt, 320), za_batch: (B, K_adt) -> (B, n_pool, hidden_dim)
        bsz = za_batch.shape[0]
        p_id = self.id_proj(esm_emb).unsqueeze(0).expand(bsz, -1, -1)  # (B, K, H)
        v_in = za_batch.unsqueeze(-1)  # (B, K, 1)
        v_emb = self.val_proj(v_in)  # (B, K, H)
        scale = 1.0 + 0.5 * torch.tanh(self.film_scale(v_in))
        tok = self.out_norm(p_id * scale + v_emb)
        k_use = (tok.shape[1] // self.n_pool) * self.n_pool
        return tok[:, :k_use, :].view(bsz, self.n_pool, k_use // self.n_pool, tok.shape[-1]).mean(dim=2)


def _symmetric_infonce(pmi_mat: torch.Tensor, temperature: float = 0.25) -> torch.Tensor:
    m = pmi_mat.shape[0]
    lbl = torch.arange(m, device=pmi_mat.device)
    l_r = F.cross_entropy(pmi_mat / temperature, lbl)
    l_c = F.cross_entropy(pmi_mat.T / temperature, lbl)
    return 0.5 * (l_r + l_c)


def run_experiment(device: torch.device, smoke: bool = False) -> dict[str, Any]:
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
    adt_cols = np.where(ftypes == "ADT")[0]
    gex_names_all = adata.var_names[gex_cols_all].astype(str).tolist()
    adt_names = adata.var_names[adt_cols].astype(str).tolist()

    in_v = np.array([g in vocab for g in gex_names_all], dtype=bool)
    gex_cols_v = gex_cols_all[in_v]
    gex_names_v = [g for g, ok in zip(gex_names_all, in_v) if ok]

    # Exact same split & seed as scripts/36 (Table S71)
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
    n_genes = 64 if smoke else 128
    n_mask = n_genes // 4  # Exact same 25% (32/128) mask as scripts/36 Table S71
    top_rel = np.argsort(gex_tr_v.var(axis=0))[::-1][:n_genes]
    sel_cols = gex_cols_v[top_rel]
    sel_names = [gex_names_v[i] for i in top_rel]
    sel_ids = torch.tensor([vocab[g] for g in sel_names], dtype=torch.long)

    gex_tr = gex_tr_v[:, top_rel]
    gex_va = _dense(adata[idx_va, sel_cols].X)
    gex_te = _dense(adata[idx_te, sel_cols].X)
    adt_tr = _dense(adata[idx_tr, adt_cols].X)
    adt_va = _dense(adata[idx_va, adt_cols].X)
    adt_te = _dense(adata[idx_te, adt_cols].X)
    adata.file.close()

    gm, gs = gex_tr.mean(axis=0, keepdims=True), np.clip(gex_tr.std(axis=0, keepdims=True), 1e-4, None)
    zg_tr = torch.from_numpy(((gex_tr - gm) / gs).astype(np.float32))
    zg_va = torch.from_numpy(((gex_va - gm) / gs).astype(np.float32))
    zg_te = torch.from_numpy(((gex_te - gm) / gs).astype(np.float32))
    yg_tr, yg_va, yg_te = zg_tr[:, -n_mask:], zg_va[:, -n_mask:], zg_te[:, -n_mask:]

    am, as_ = adt_tr.mean(axis=0, keepdims=True), np.clip(adt_tr.std(axis=0, keepdims=True), 1e-4, None)
    za_tr = torch.from_numpy(((adt_tr - am) / as_).astype(np.float32))
    za_va = torch.from_numpy(((adt_va - am) / as_).astype(np.float32))
    za_te = torch.from_numpy(((adt_te - am) / as_).astype(np.float32))

    esm_cache = EMBEDDINGS_DIR / "multiomics" / f"bmmc_adt_{len(adt_names)}_esm2.pt"
    assert esm_cache.exists(), f"Missing {esm_cache}; run scripts/36 first."
    esm_dev = torch.load(esm_cache, map_location="cpu", weights_only=False)["emb"].float().to(device)

    def _encode_scgpt(raw_mat: np.ndarray) -> torch.Tensor:
        vals = raw_mat.copy()
        vals[:, -n_mask:] = -2.0
        outs = []
        bsz = 64 if device.type == "cuda" else 32
        gids_d = sel_ids.to(device)
        with torch.no_grad():
            for i in range(0, len(vals), bsz):
                vb = torch.from_numpy(vals[i : i + bsz]).to(device)
                gb = gids_d.unsqueeze(0).expand(vb.shape[0], -1)
                outs.append(scgpt.encode_tokens(gb, vb).cpu())
        return torch.cat(outs, dim=0)

    print("Encoding frozen pretrained scGPT tokens...")
    h_tr_full = _encode_scgpt(gex_tr)
    h_va_full = _encode_scgpt(gex_va)
    h_te_full = _encode_scgpt(gex_te)
    hm_tr, hm_va, hm_te = h_tr_full[:, -n_mask:, :], h_va_full[:, -n_mask:, :], h_te_full[:, -n_mask:, :]

    # 1) Fit base scGPT native coupled POMA head (frozen 12-layer scGPT backbone)
    _set_seed(42)
    base_proj = nn.Sequential(nn.LayerNorm(512), nn.Linear(512, 128), nn.GELU()).to(device)
    base_hd = LowRankMVNDensityHead(128, rank=8, min_var=2e-2, max_var=12.0).to(device)
    ps_b = list(base_proj.parameters()) + list(base_hd.parameters())
    op_b = torch.optim.AdamW(ps_b, lr=1.5e-3, weight_decay=2e-4)
    n_ep_base = 6 if smoke else 26
    bv, bst = float("inf"), None
    for ep in range(n_ep_base):
        base_proj.train()
        base_hd.train()
        perm = torch.randperm(len(hm_tr))
        for i in range(0, len(hm_tr), 128):
            b = perm[i : i + 128]
            loss = -base_hd.log_prob_masked(base_proj(hm_tr[b].to(device)), yg_tr[b].to(device), normalize_by_count=True).mean()
            op_b.zero_grad()
            loss.backward()
            torch.nn.utils.clip_grad_norm_(ps_b, 2.0)
            op_b.step()
        if (ep + 1) % 4 == 0 or ep == n_ep_base - 1:
            base_proj.eval()
            base_hd.eval()
            with torch.no_grad():
                vl = float((-base_hd.log_prob_masked(base_proj(hm_va.to(device)), yg_va.to(device), normalize_by_count=True).mean()).item())
            if vl < bv:
                bv, bst = vl, (copy.deepcopy(base_proj.state_dict()), copy.deepcopy(base_hd.state_dict()))
    assert bst is not None
    base_proj.load_state_dict(bst[0])
    base_hd.load_state_dict(bst[1])
    base_proj.eval()
    base_hd.eval()
    with torch.no_grad():
        h_te_base_0 = base_proj(hm_te.to(device))
        unaligned_jnll = float((-base_hd.log_prob_masked(h_te_base_0, yg_te.to(device), normalize_by_count=True).mean()).item())
    print(f"Base unaligned frozen-scGPT coupled POMA J-NLL = {unaligned_jnll:.4f}")

    # 2) Fit exact Forward `scGPT -> ESM-2` head (same as scripts/36) for Bidirectional PMI evaluation
    def _pool_scgpt_ctx(h_full: torch.Tensor) -> torch.Tensor:
        bsz, l_dim, d_m = h_full.shape
        g = 16
        return h_full[:, : (l_dim // g) * g, :].view(bsz, g, l_dim // g, d_m).mean(dim=2)

    ctx_rna_tr = _pool_scgpt_ctx(h_tr_full)
    ctx_rna_va = _pool_scgpt_ctx(h_va_full)
    ctx_rna_te = _pool_scgpt_ctx(h_te_full)

    _set_seed(42)
    pq_fwd = nn.Sequential(nn.LayerNorm(320), nn.Linear(320, 128), nn.GELU()).to(device)
    ca_fwd = LogiCAPOMACrossModalBlock(query_dim=128, ctx_dim=512, hidden_dim=128, num_heads=4, dropout=0.10).to(device)
    with torch.no_grad():
        ca_fwd.gate.fill_(0.25)
    hd_fwd = LowRankMVNDensityHead(128, rank=12, min_var=2e-2, max_var=12.0).to(device)
    ps_f = list(pq_fwd.parameters()) + list(ca_fwd.parameters()) + list(hd_fwd.parameters())
    op_f = torch.optim.AdamW(ps_f, lr=1.5e-3, weight_decay=2e-4)
    n_ep_fwd = 6 if smoke else 26
    bvf, bstf = float("inf"), None
    for ep in range(n_ep_fwd):
        pq_fwd.train()
        ca_fwd.train()
        hd_fwd.train()
        perm = torch.randperm(len(ctx_rna_tr))
        for i in range(0, len(ctx_rna_tr), 128):
            b = perm[i : i + 128]
            qp = pq_fwd(esm_dev).unsqueeze(0).expand(len(b), -1, -1)
            loss = -hd_fwd.log_prob_masked(ca_fwd(qp, ctx_rna_tr[b].to(device)), za_tr[b].to(device), normalize_by_count=True).mean()
            op_f.zero_grad()
            loss.backward()
            torch.nn.utils.clip_grad_norm_(ps_f, 2.0)
            op_f.step()
        if (ep + 1) % 5 == 0 or ep == n_ep_fwd - 1:
            pq_fwd.eval()
            ca_fwd.eval()
            hd_fwd.eval()
            with torch.no_grad():
                qv = pq_fwd(esm_dev).unsqueeze(0).expand(len(ctx_rna_va), -1, -1)
                vl = float((-hd_fwd.log_prob_masked(ca_fwd(qv, ctx_rna_va.to(device)), za_va.to(device), normalize_by_count=True).mean()).item())
            if vl < bvf:
                bvf, bstf = vl, (copy.deepcopy(pq_fwd.state_dict()), copy.deepcopy(ca_fwd.state_dict()), copy.deepcopy(hd_fwd.state_dict()))
    assert bstf is not None
    pq_fwd.load_state_dict(bstf[0])
    ca_fwd.load_state_dict(bstf[1])
    hd_fwd.load_state_dict(bstf[2])
    pq_fwd.eval()
    ca_fwd.eval()
    hd_fwd.eval()

    n_match = min(48 if smoke else 256, len(ctx_rna_te))
    with torch.no_grad():
        q_m = pq_fwd(esm_dev).unsqueeze(0).expand(n_match, -1, -1)
        h_adt_m = ca_fwd(q_m, ctx_rna_te[:n_match].to(device))
        za_m = za_te[:n_match].to(device)
        sim_fwd = np.zeros((n_match, n_match), dtype=np.float32)
        for i in range(n_match):
            sim_fwd[i] = hd_fwd.log_prob_masked(h_adt_m, za_m[i].unsqueeze(0).expand(n_match, -1), normalize_by_count=True).cpu().numpy()
        sim_fwd_pmi = sim_fwd - sim_fwd.mean(axis=1, keepdims=True)
    m_fwd = _eval_foscttm_and_hits(sim_fwd_pmi)
    print(f"Forward (ADT | scGPT) N={n_match}: FOSCTTM={m_fwd['foscttm']:.4f} H@1={m_fwd['hit1']*100:.1f}% H@5={m_fwd['hit5']*100:.1f}% H@20={m_fwd['hit20']*100:.1f}%")

    def _rz(m: np.ndarray) -> np.ndarray:
        return (m - m.mean(axis=1, keepdims=True)) / np.clip(m.std(axis=1, keepdims=True), 1e-4, None)

    # 3) 4-way controlled Reverse `scGPT | (ESM-2 + ADT)` comparison
    def _run_reverse_variant(name: str, unfreeze_head: bool, lam_nce: float) -> dict[str, Any]:
        _set_seed(42)
        adt_enc = BalancedESM2ADTEncoder(esm_dim=320, hidden_dim=128, n_pool=16).to(device)
        cross = LogiCAPOMACrossModalBlock(query_dim=128, ctx_dim=128, hidden_dim=128, num_heads=4, dropout=0.10).to(device)
        proj = copy.deepcopy(base_proj).to(device)
        hd = copy.deepcopy(base_hd).to(device)

        # Keep 12-layer scGPT backbone 100% frozen; optionally unfreeze only the lightweight POMA head (+proj)
        for p in proj.parameters():
            p.requires_grad_(False)
        for p in hd.parameters():
            p.requires_grad_(unfreeze_head)

        # Pre-compute frozen proj(hm)
        with torch.no_grad():
            h_tr_b = proj(hm_tr.to(device))
            h_va_b = proj(hm_va.to(device))
            h_te_b = proj(hm_te.to(device))
            # Step-0 bit-exact identity check
            h_step0 = cross(h_te_b, adt_enc(esm_dev, za_te.to(device)))
            step0_diff = float((h_step0 - h_te_b).abs().max().item())
            assert step0_diff < 1e-6, f"Step-0 identity failed: {step0_diff}"

        ps = list(adt_enc.parameters()) + list(cross.parameters())
        if unfreeze_head:
            ps += list(hd.parameters())
        op = torch.optim.AdamW(ps, lr=2.5e-3, weight_decay=2e-4)
        n_ep = 6 if smoke else 26
        m_sub = 12 if smoke else 16
        grad_audited = False
        head_grad_audited = not unfreeze_head

        for ep in range(n_ep):
            adt_enc.train()
            cross.train()
            if unfreeze_head:
                hd.train()
            else:
                hd.eval()
            perm = torch.randperm(len(h_tr_b))
            for i in range(0, len(h_tr_b), 64):
                b = perm[i : i + 64]
                hb = h_tr_b[b]
                yb = yg_tr[b].to(device)
                ctx_b = adt_enc(esm_dev, za_tr[b].to(device))
                h_al = cross(hb, ctx_b)
                loss_gen = -hd.log_prob_masked(h_al, yb, normalize_by_count=True).mean()

                if lam_nce > 0.0 and len(b) >= m_sub:
                    h_m = hb[:m_sub]
                    y_m = yb[:m_sub]
                    c_m = ctx_b[:m_sub]
                    # Baseline empty-context log-prob (computed with current head so PMI is exact)
                    e_m = hd.log_prob_masked(h_m, y_m, normalize_by_count=True)
                    h_rep = h_m.unsqueeze(1).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, h_m.shape[1], h_m.shape[2])
                    c_rep = c_m.unsqueeze(0).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, c_m.shape[1], c_m.shape[2])
                    y_rep = y_m.unsqueeze(1).expand(m_sub, m_sub, -1).reshape(m_sub * m_sub, y_m.shape[1])
                    lp_pair = hd.log_prob_masked(cross(h_rep, c_rep), y_rep, normalize_by_count=True).view(m_sub, m_sub)
                    pmi_mat = lp_pair - e_m.unsqueeze(1)
                    loss_nce = _symmetric_infonce(pmi_mat, temperature=0.25)
                    loss = loss_gen + lam_nce * loss_nce
                else:
                    loss = loss_gen

                op.zero_grad()
                loss.backward()
                if not grad_audited and ep >= 1:
                    g_n = float(cross.gate.grad.abs().sum().item())
                    a_n = sum(float(p.grad.abs().sum().item()) for p in cross.cross_attn.parameters() if p.grad is not None)
                    assert g_n > 0.0 and a_n > 0.0, f"Zero grad: gate={g_n}, attn={a_n}"
                    grad_audited = True
                if not head_grad_audited and ep >= 1:
                    h_n = sum(float(p.grad.abs().sum().item()) for p in hd.parameters() if p.grad is not None)
                    assert h_n > 0.0, f"Zero head grad: {h_n}"
                    head_grad_audited = True
                torch.nn.utils.clip_grad_norm_(ps, 2.0)
                op.step()

        adt_enc.eval()
        cross.eval()
        hd.eval()
        with torch.no_grad():
            yt = yg_te.to(device)
            h_cond = cross(h_te_b, adt_enc(esm_dev, za_te.to(device)))
            jnll = float((-hd.log_prob_masked(h_cond, yt, normalize_by_count=True).mean()).item())
            mu_c, dv_c, u_c = hd(h_cond)
            sd_c = (dv_c + u_c.pow(2).sum(dim=-1)).sqrt()
            cov95 = float(((yt - mu_c).abs() <= 1.96 * sd_c).float().mean().item())
            pear = float(np.nanmean([pearsonr(mu_c[:, j].cpu().numpy(), yg_te[:, j].numpy()).statistic for j in range(yt.shape[1])]))
            gate_v = float(torch.tanh(3.0 * cross.gate).item())

            # Reverse PMI on exact same N=256 unseen Site 4 cells
            hb_m = h_te_b[:n_match]
            yg_m = yt[:n_match]
            em_m = hd.log_prob_masked(hb_m, yg_m, normalize_by_count=True).cpu().numpy()
            ctx_m = adt_enc(esm_dev, za_m)
            sim_rev = np.zeros((n_match, n_match), dtype=np.float32)
            for i in range(n_match):
                h_ci = cross(hb_m, ctx_m[i].unsqueeze(0).expand(n_match, -1, -1))
                lp_ci = hd.log_prob_masked(h_ci, yg_m, normalize_by_count=True).cpu().numpy()
                sim_rev[i] = lp_ci - em_m

            m_rev = _eval_foscttm_and_hits(sim_rev)
            # Bidirectional PMI combining Forward (ADT|scGPT) + Reverse (scGPT|ADT)
            best_alpha, best_bi = 0.35, None
            for alpha in (0.20, 0.35, 0.50):
                sim_bi = (1.0 - alpha) * _rz(sim_fwd_pmi) + alpha * _rz(sim_rev)
                cand = _eval_foscttm_and_hits(sim_bi)
                if best_bi is None or cand["foscttm"] < best_bi["foscttm"]:
                    best_alpha, best_bi = alpha, cand
            # Also record fixed alpha=0.35 (same as Table S71)
            sim_bi_35 = 0.65 * _rz(sim_fwd_pmi) + 0.35 * _rz(sim_rev)
            m_bi_35 = _eval_foscttm_and_hits(sim_bi_35)

        print(
            f"  [{name:28s}] J-NLL={jnll:.3f} (r={pear:.3f} Cov95={cov95*100:.1f}%) tanh(3g)={gate_v:+.3f} | "
            f"Rev FOS={m_rev['foscttm']:.4f} H@1={m_rev['hit1']*100:.1f}% H@5={m_rev['hit5']*100:.1f}% H@20={m_rev['hit20']*100:.1f}% | "
            f"Bidir(a=.35) FOS={m_bi_35['foscttm']:.4f} H@1={m_bi_35['hit1']*100:.1f}% H@5={m_bi_35['hit5']*100:.1f}% H@20={m_bi_35['hit20']*100:.1f}%"
        )
        return {
            "unfreeze_head": unfreeze_head,
            "lam_nce": lam_nce,
            "step0_max_diff": step0_diff,
            "grad_audited": grad_audited and head_grad_audited,
            "masked_mrna_jnll": jnll,
            "delta_jnll_vs_unaligned": jnll - unaligned_jnll,
            "pearson": pear,
            "cov95": cov95,
            "learned_tanh_gate": gate_v,
            "matching_reverse": m_rev,
            "matching_bidirectional_alpha035": m_bi_35,
            "matching_bidirectional_best_alpha": {"alpha": best_alpha, **best_bi},
        }

    variants = {}
    for name, unf, lam in [
        ("A_balanced_frozen_gen", False, 0.0),
        ("B_balanced_frozen_nce03", False, 0.3),
        ("C_balanced_unfrozen_gen", True, 0.0),
        ("D_balanced_unfrozen_nce03", True, 0.3),
    ]:
        variants[name] = _run_reverse_variant(name, unfreeze_head=unf, lam_nce=lam)

    # 4) True Symmetric Reverse `scGPT(100%-masked genes | ESM-2 + ADT)`:
    # Because 75% unmasked RNA screens off almost all cell-state MI (I(RNA_25%; ADT | RNA_75%) ~ 0),
    # true symmetric cross-modal generation masks 100% of RNA values (matching Forward's 100%-masked ADT):
    # scGPT provides the pretrained gene-program token scaffold (gene IDs + masked value -2.0), and
    # ESM-2 + ADT cross-attention supplies the cell state.
    print("\nRunning True Symmetric Reverse `scGPT(100%-masked RNA | ESM-2 + ADT)` (mirrors Forward 100%-masked ADT)...")
    with torch.no_grad():
        gids_d = sel_ids.to(device)
        vals_all_mask = torch.full((1, n_genes), -2.0, dtype=torch.float32, device=device)
        # Pretrained scGPT gene-program scaffold (1, L, 512) — 100% frozen 12-layer scGPT backbone
        h_scgpt_scaffold = scgpt.encode_tokens(gids_d.unsqueeze(0), vals_all_mask)  # (1, L, 512)

    def _run_symmetric_full_mask_reverse(name: str, lam_nce: float) -> dict[str, Any]:
        _set_seed(42)
        adt_enc = BalancedESM2ADTEncoder(esm_dim=320, hidden_dim=128, n_pool=16).to(device)
        gene_q_proj = nn.Sequential(nn.LayerNorm(512), nn.Linear(512, 128), nn.GELU()).to(device)
        cross = LogiCAPOMACrossModalBlock(query_dim=128, ctx_dim=128, hidden_dim=128, num_heads=4, dropout=0.10).to(device)
        with torch.no_grad():
            # Same initial gate=0.25 as Forward `scGPT -> ESM-2` (no pre-existing 100%-masked head)
            cross.gate.fill_(0.25)
        hd_full = LowRankMVNDensityHead(128, rank=12, min_var=2e-2, max_var=12.0).to(device)

        ps = list(adt_enc.parameters()) + list(gene_q_proj.parameters()) + list(cross.parameters()) + list(hd_full.parameters())
        op = torch.optim.AdamW(ps, lr=1.5e-3, weight_decay=2e-4)
        n_ep = 6 if smoke else 26
        m_sub = 12 if smoke else 16
        bv_s, bst_s = float("inf"), None

        for ep in range(n_ep):
            adt_enc.train()
            gene_q_proj.train()
            cross.train()
            hd_full.train()
            perm = torch.randperm(len(zg_tr))
            for i in range(0, len(zg_tr), 64):
                b = perm[i : i + 64]
                yb = zg_tr[b].to(device)  # (B, L) all 128 genes
                q_g = gene_q_proj(h_scgpt_scaffold).expand(len(b), -1, -1)  # (B, L, 128)
                ctx_b = adt_enc(esm_dev, za_tr[b].to(device))  # (B, 16, 128)
                h_al = cross(q_g, ctx_b)
                loss_gen = -hd_full.log_prob_masked(h_al, yb, normalize_by_count=True).mean()

                if lam_nce > 0.0 and len(b) >= m_sub:
                    # Pairwise M x M output-space PMI: log p(RNA_r | ADT_c) - log p(RNA_r)
                    # lp_mat[r, c] = log p(RNA_r | ADT_c); marginal log p(RNA_r) is mean over c (dim=1)!
                    q_m = gene_q_proj(h_scgpt_scaffold).expand(m_sub, -1, -1)
                    h_m = cross(q_m, ctx_b[:m_sub])  # (M, L, 128) — ADT_c conditioned densities
                    y_m = yb[:m_sub]  # (M, L) — RNA_r targets
                    # Evaluate RNA_r under ADT_c: index (r, c)
                    h_rep = h_m.unsqueeze(0).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, n_genes, 128)
                    y_rep = y_m.unsqueeze(1).expand(m_sub, m_sub, -1).reshape(m_sub * m_sub, n_genes)
                    lp_mat = hd_full.log_prob_masked(h_rep, y_rep, normalize_by_count=True).view(m_sub, m_sub)
                    # Subtract marginal log p(RNA_r) across ADT_c (dim=1) so every row & col is true PMI!
                    pmi_mat = lp_mat - lp_mat.mean(dim=1, keepdim=True)
                    loss = loss_gen + lam_nce * _symmetric_infonce(pmi_mat, temperature=0.25)
                else:
                    loss = loss_gen

                op.zero_grad()
                loss.backward()
                torch.nn.utils.clip_grad_norm_(ps, 2.0)
                op.step()

            if (ep + 1) % 5 == 0 or ep == n_ep - 1:
                adt_enc.eval()
                gene_q_proj.eval()
                cross.eval()
                hd_full.eval()
                with torch.no_grad():
                    qv = gene_q_proj(h_scgpt_scaffold).expand(len(zg_va), -1, -1)
                    hv = cross(qv, adt_enc(esm_dev, za_va.to(device)))
                    vl = float((-hd_full.log_prob_masked(hv, zg_va.to(device), normalize_by_count=True).mean()).item())
                if vl < bv_s:
                    bv_s = vl
                    bst_s = (
                        copy.deepcopy(adt_enc.state_dict()),
                        copy.deepcopy(gene_q_proj.state_dict()),
                        copy.deepcopy(cross.state_dict()),
                        copy.deepcopy(hd_full.state_dict()),
                    )

        assert bst_s is not None
        adt_enc.load_state_dict(bst_s[0])
        gene_q_proj.load_state_dict(bst_s[1])
        cross.load_state_dict(bst_s[2])
        hd_full.load_state_dict(bst_s[3])
        adt_enc.eval()
        gene_q_proj.eval()
        cross.eval()
        hd_full.eval()

        with torch.no_grad():
            yt_all = zg_te.to(device)
            qt = gene_q_proj(h_scgpt_scaffold).expand(len(yt_all), -1, -1)
            ht_al = cross(qt, adt_enc(esm_dev, za_te.to(device)))
            jnll = float((-hd_full.log_prob_masked(ht_al, yt_all, normalize_by_count=True).mean()).item())
            mu_c, dv_c, u_c = hd_full(ht_al)
            sd_c = (dv_c + u_c.pow(2).sum(dim=-1)).sqrt()
            cov95 = float(((yt_all - mu_c).abs() <= 1.96 * sd_c).float().mean().item())
            pear = float(np.nanmean([pearsonr(mu_c[:, j].cpu().numpy(), zg_te[:, j].numpy()).statistic for j in range(n_genes)]))
            gate_v = float(torch.tanh(3.0 * cross.gate).item())

            # Reverse PMI on exact same N=256 unseen Site 4 cells:
            # sim_rev[i, j] = log p(RNA_j | ADT_i).
            # True PMI subtracts marginal log p(RNA_j) across ADT_i (axis=0!), NOT axis=1!
            h_rev_m = ht_al[:n_match]  # (N, L, 128) — ADT_i conditioned scGPT density
            y_rev_m = yt_all[:n_match]  # (N, L)
            sim_rev = np.zeros((n_match, n_match), dtype=np.float32)
            for i in range(n_match):
                # Density from ADT_i evaluated on all N cells' RNA_j
                sim_rev[i] = hd_full.log_prob_masked(
                    h_rev_m[i].unsqueeze(0).expand(n_match, -1, -1),
                    y_rev_m,
                    normalize_by_count=True,
                ).cpu().numpy()
            sim_rev_pmi = sim_rev - sim_rev.mean(axis=0, keepdims=True)
            m_rev = _eval_foscttm_and_hits(sim_rev_pmi)
            m_rev_rna_query = _eval_foscttm_and_hits(sim_rev_pmi.T)

            # Bidirectional Two-BioFM PMI: combine Forward (ADT | scGPT) + Reverse (scGPT | ADT)
            sim_bi_50 = 0.50 * _rz(sim_fwd_pmi) + 0.50 * _rz(sim_rev_pmi)
            m_bi_50 = _eval_foscttm_and_hits(sim_bi_50)
            sim_bi_35 = 0.65 * _rz(sim_fwd_pmi) + 0.35 * _rz(sim_rev_pmi)
            m_bi_35 = _eval_foscttm_and_hits(sim_bi_35)

        print(
            f"  [{name:28s}] J-NLL={jnll:.3f} (r={pear:.3f} Cov95={cov95*100:.1f}%) tanh(3g)={gate_v:+.3f} | "
            f"Rev(ADT->RNA) FOS={m_rev['foscttm']:.4f} H@1={m_rev['hit1']*100:.1f}% H@5={m_rev['hit5']*100:.1f}% H@20={m_rev['hit20']*100:.1f}% | "
            f"Rev(RNA->ADT) FOS={m_rev_rna_query['foscttm']:.4f} H@20={m_rev_rna_query['hit20']*100:.1f}% | "
            f"Bidir(50/50) FOS={m_bi_50['foscttm']:.4f} H@1={m_bi_50['hit1']*100:.1f}% H@5={m_bi_50['hit5']*100:.1f}% H@20={m_bi_50['hit20']*100:.1f}%"
        )
        return {
            "mask_pct": 100,
            "lam_nce": lam_nce,
            "all_mrna_jnll": jnll,
            "pearson": pear,
            "cov95": cov95,
            "learned_tanh_gate": gate_v,
            "matching_reverse_adt_to_rna": m_rev,
            "matching_reverse_rna_to_adt": m_rev_rna_query,
            "matching_bidirectional_50_50": m_bi_50,
            "matching_bidirectional_65_35": m_bi_35,
        }

    variants["E_symmetric_100pct_mask_gen"] = _run_symmetric_full_mask_reverse("E_symmetric_100pct_mask_gen", lam_nce=0.0)
    variants["F_symmetric_100pct_mask_nce03"] = _run_symmetric_full_mask_reverse("F_symmetric_100pct_mask_nce03", lam_nce=0.3)

    return {
        "config": {
            "smoke_test": smoke,
            "device": str(device),
            "n_train": n_tr,
            "n_val": n_va,
            "n_test": n_te,
            "n_match": n_match,
            "n_genes": n_genes,
            "n_masked_genes": n_mask,
            "elapsed_sec": time.time() - t0,
        },
        "base_unaligned_scgpt_jnll": unaligned_jnll,
        "forward_adt_given_scgpt": m_fwd,
        "reverse_variants": variants,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--smoke-test", action="store_true")
    parser.add_argument("--out", type=str, default=str(RESULTS_DIR / "scgpt_reverse_alignment_symmetry.json"))
    args = parser.parse_args()

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    res = run_experiment(device=device, smoke=args.smoke_test)
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved results to {out_path} in {res['config']['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()
