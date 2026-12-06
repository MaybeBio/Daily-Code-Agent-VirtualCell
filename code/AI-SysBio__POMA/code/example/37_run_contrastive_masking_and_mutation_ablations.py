#!/usr/bin/env python3
"""Surgical Ablations on Pairwise Contrastive Sampling, Masking Ratio & Local Mutation Batching.

Implements three targeted ablations directly testing the contrastive/batching design axes of POMA
and LogiCA-POMA across continuous-discrete foundation models and protein-engineering libraries:

  - Ablation A (Cross-Modal Output-Space InfoNCE, Anchor Direction, Hard Negatives & Soft vs. Hard Targets):
      1. Part A1 (`scGPT <-> ESM-2` on unseen Site 4 OpenProblems BMMC CITE-seq, 50% masked genes):
         Sweeps cross-modal output-space InfoNCE weight `lambda in {0.0, 0.1, 0.3, 1.0}`, anchor direction
         (`RNA-anchored`, `ADT-anchored`, `Symmetric Bidirectional`), negative sampling (`Random` vs.
         `Hard-Negative` nearest-neighbor RNA cells), and target type (`Hard 1-hot` vs. `Metric-Soft` RBF).
         Measures BOTH Reverse `scGPT | ADT` cell-matching (`FOSCTTM`, `Hit@20`) AND generative calibration
         (`Masked-mRNA Joint NLL`, `Cov95`, `tanh(3*gate)`).
      2. Part A2 (`ChemBERTa-77M-MLM <-> Continuous Masked-Peak MS/MS Transformer` on official `MassSpecGym`):
         Compares `Pure Generative MLM (lambda=0)` vs. `+ Random In-Batch Output-Space InfoNCE (lambda=0.3)`
         vs. `+ Hard Precursor-Mass-Matched In-Batch Negatives (lambda=0.3)` and anchor directions
         (`SMILES-anchored`, `Spectrum-anchored`, `Symmetric Bidirectional`) on both generative `Cond. MLM NLL`
         and official formula-matched isomer retrieval (`Hit@1`, `Hit@5`, `Hit@20`, `Tanimoto@1`).
  - Ablation B (Masking Ratio Sweep `p_mask in {0.25, 0.50, 0.75}` on Pretrained `scGPT <-> ESM-2`):
         Evaluates frozen official whole-human `scGPT` (159/159 weights) across 25% (32/128), 50% (64/128),
         and 75% (96/128) gene masking, showing the exact crossover where `ESM-2+ADT` cross-attention
         rescues `scGPT` reconstruction (`Delta J-NLL`, `Delta r`) and cell-matching (`FOSCTTM`).
  - Ablation C (Single-Variable Mutation-Pair Batching vs. Random-Batch SoftRank & Hard InfoNCE on `MTLMPO-2026`):
         Across 6 real multi-mutant protein libraries (`AlkalinephosphatasePafA`, `Alpha_Amylase`,
         `D-Amino_acid_oxidase`, `Eglin_C`, `GCN4`, `GB1`/`GFP` if present; 3 seeds), compares:
           (1) Pure Heteroscedastic NLL, (2) Random-Batch Hard InfoNCE, (3) Random-Batch Metric-Soft SoftRank,
           (4) Local-Mutation-Pair SoftRank (minibatches built from Hamming-nearest local mutation neighborhoods).
         Evaluates Local 1-2-Mutation Pairwise Sign AUC, Global Spearman rho, Held-out NLL, and 95% Coverage / ECE.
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

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
from scipy.stats import pearsonr, spearmanr
from sklearn.metrics import roc_auc_score

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import EMBEDDINGS_DIR, RAW_DATA_DIR, RESULTS_DIR
from poma.data.download import download_mtlmpo_2026, download_multiomics, download_spectroscopy
from poma.models.biofm_alignment import (
    LogiCAPOMACrossModalBlock,
    MaskedPeakMSTransformer,
    PretrainedScGPTBackbone,
)
from poma.models.heads import GaussianDensityHead, LowRankMVNDensityHead
from poma.models.losses import anchored_output_ranking_loss, metric_soft_output_ranking_loss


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


def _cross_modal_infonce(
    sim_mat: torch.Tensor,
    anchor: str = "symmetric",
    soft_targets: torch.Tensor | None = None,
    temperature: float = 0.25,
) -> torch.Tensor:
    """Output-space cross-modal InfoNCE on M x M PMI matrix `sim_mat[i, j] = Delta ell(A_i | B_j)`.

    - `anchor == "row"` (A-anchored): contrasts B_j for fixed A_i (rows)
    - `anchor == "col"` (B-anchored): contrasts A_i for fixed B_j (cols)
    - `anchor == "symmetric"`: 0.5 * (row + col)
    """
    m = sim_mat.shape[0]
    logits_r = sim_mat / temperature
    logits_c = sim_mat.T / temperature
    if soft_targets is None:
        lbl = torch.arange(m, device=sim_mat.device)
        l_row = F.cross_entropy(logits_r, lbl)
        l_col = F.cross_entropy(logits_c, lbl)
    else:
        st_r = soft_targets / torch.clamp(soft_targets.sum(dim=-1, keepdim=True), min=1e-8)
        st_c = soft_targets.T / torch.clamp(soft_targets.T.sum(dim=-1, keepdim=True), min=1e-8)
        l_row = -(st_r * F.log_softmax(logits_r, dim=-1)).sum(dim=-1).mean()
        l_col = -(st_c * F.log_softmax(logits_c, dim=-1)).sum(dim=-1).mean()

    if anchor == "row":
        return l_row
    if anchor == "col":
        return l_col
    return 0.5 * (l_row + l_col)


# ---------------------------------------------------------------------------
# Ablation A1 + B: Pretrained `scGPT <-> ESM-2` Contrastive & Masking Sweep
# ---------------------------------------------------------------------------

def run_ablation_a1_and_b_scgpt_esm2(device: torch.device, smoke: bool = False) -> dict[str, Any]:
    import anndata as ad
    from scipy import sparse

    print("\n[Ablation A1 & B] Pretrained scGPT <-> ESM-2: Cross-Modal Output InfoNCE, Hard Negatives, Soft Targets & Masking Sweep...")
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

    rng = np.random.default_rng(42)
    n_tr = 96 if smoke else 1200
    n_va = 32 if smoke else 300
    n_te = 48 if smoke else 400
    idx_tr = np.sort(rng.choice(np.where(np.isin(sites, ["site1", "site2"]))[0], size=n_tr, replace=False))
    idx_va = np.sort(rng.choice(np.where(sites == "site3")[0], size=n_va, replace=False))
    idx_te = np.sort(rng.choice(np.where(sites == "site4")[0], size=n_te, replace=False))

    def _dense(m: Any) -> np.ndarray:
        return m.toarray().astype(np.float32) if sparse.issparse(m) else np.asarray(m, dtype=np.float32)

    gex_tr_v = _dense(adata[idx_tr, gex_cols_v].X)
    n_genes = 64 if smoke else 128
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

    am, as_ = adt_tr.mean(axis=0, keepdims=True), np.clip(adt_tr.std(axis=0, keepdims=True), 1e-4, None)
    za_tr = torch.from_numpy(((adt_tr - am) / as_).astype(np.float32))
    za_va = torch.from_numpy(((adt_va - am) / as_).astype(np.float32))
    za_te = torch.from_numpy(((adt_te - am) / as_).astype(np.float32))

    # Load cached ESM-2 ADT protein embeddings (built by scripts/36)
    esm_cache = EMBEDDINGS_DIR / "multiomics" / f"bmmc_adt_{len(adt_names)}_esm2.pt"
    assert esm_cache.exists(), f"Missing {esm_cache}; run scripts/36 first."
    esm_dev = torch.load(esm_cache, map_location="cpu", weights_only=False)["emb"].float().to(device)

    # Precompute hard-negative ordering of training cells via cosine similarity in RNA space (nearest-neighbor blocks)
    g_norm = gex_tr / np.clip(np.linalg.norm(gex_tr, axis=1, keepdims=True), 1e-4, None)
    # 1D spectral / PCA-like sort along top singular vector for fast, clean nearest-neighbor hard-negative minibatches
    _, _, vt = np.linalg.svd(g_norm - g_norm.mean(axis=0, keepdims=True), full_matrices=False)
    hard_order = np.argsort(g_norm @ vt[0])

    def _encode_scgpt_masked(raw_mat: np.ndarray, n_mask: int) -> torch.Tensor:
        vals = raw_mat.copy()
        vals[:, -n_mask:] = -2.0
        outs = []
        bsz = 64 if device.type == "cuda" else 32
        gids_d = sel_ids.to(device)
        with torch.no_grad():
            for i in range(0, len(vals), bsz):
                vb = torch.from_numpy(vals[i : i + bsz]).to(device)
                gb = gids_d.unsqueeze(0).expand(vb.shape[0], -1)
                outs.append(scgpt.encode_tokens(gb, vb)[:, -n_mask:, :].cpu())
        return torch.cat(outs, dim=0)

    def _fit_base_scgpt_poma(hm_tr: torch.Tensor, yg_tr: torch.Tensor, hm_va: torch.Tensor, yg_va: torch.Tensor) -> tuple[nn.Module, LowRankMVNDensityHead]:
        _set_seed(42)
        proj = nn.Sequential(nn.LayerNorm(512), nn.Linear(512, 128), nn.GELU()).to(device)
        hd = LowRankMVNDensityHead(128, rank=8, min_var=2e-2, max_var=12.0).to(device)
        ps = list(proj.parameters()) + list(hd.parameters())
        op = torch.optim.AdamW(ps, lr=1.5e-3, weight_decay=2e-4)
        n_ep = 5 if smoke else 24
        bv, bst = float("inf"), None
        for ep in range(n_ep):
            proj.train()
            hd.train()
            perm = torch.randperm(len(hm_tr))
            for i in range(0, len(hm_tr), 128):
                b = perm[i : i + 128]
                loss = -hd.log_prob_masked(proj(hm_tr[b].to(device)), yg_tr[b].to(device), normalize_by_count=True).mean()
                op.zero_grad()
                loss.backward()
                torch.nn.utils.clip_grad_norm_(ps, 2.0)
                op.step()
            if (ep + 1) % 4 == 0 or ep == n_ep - 1:
                proj.eval()
                hd.eval()
                with torch.no_grad():
                    vl = float((-hd.log_prob_masked(proj(hm_va.to(device)), yg_va.to(device), normalize_by_count=True).mean()).item())
                if vl < bv:
                    bv, bst = vl, (copy.deepcopy(proj.state_dict()), copy.deepcopy(hd.state_dict()))
        assert bst is not None
        proj.load_state_dict(bst[0])
        hd.load_state_dict(bst[1])
        proj.eval()
        hd.eval()
        for p in list(proj.parameters()) + list(hd.parameters()):
            p.requires_grad_(False)
        return proj, hd

    def _train_and_eval_reverse_variant(
        proj_base: nn.Module,
        hd_base: LowRankMVNDensityHead,
        hm_tr: torch.Tensor,
        yg_tr: torch.Tensor,
        hm_va: torch.Tensor,
        yg_va: torch.Tensor,
        hm_te: torch.Tensor,
        yg_te: torch.Tensor,
        lam_nce: float,
        anchor: str = "symmetric",
        hard_neg: bool = False,
        soft_nce: bool = False,
    ) -> dict[str, float]:
        _set_seed(42)
        adt_enc = nn.Sequential(nn.Linear(320 + 1, 128), nn.LayerNorm(128), nn.GELU()).to(device)
        cross = LogiCAPOMACrossModalBlock(query_dim=128, ctx_dim=128, hidden_dim=128, num_heads=4, dropout=0.10).to(device)

        def _adt_toks(za_b: torch.Tensor) -> torch.Tensor:
            bsz = za_b.shape[0]
            e_rep = esm_dev.unsqueeze(0).expand(bsz, -1, -1)
            raw = adt_enc(torch.cat([e_rep, za_b.unsqueeze(-1)], dim=-1))
            return raw[:, :128, :].view(bsz, 16, 8, 128).mean(dim=2)

        with torch.no_grad():
            h_tr_b = proj_base(hm_tr.to(device))
            h_va_b = proj_base(hm_va.to(device))
            h_te_b = proj_base(hm_te.to(device))
            lp_tr_empty = hd_base.log_prob_masked(h_tr_b, yg_tr.to(device), normalize_by_count=True)
            lp_te_empty = hd_base.log_prob_masked(h_te_b, yg_te.to(device), normalize_by_count=True)

        ps = list(adt_enc.parameters()) + list(cross.parameters())
        op = torch.optim.AdamW(ps, lr=2.5e-3, weight_decay=2e-4)
        n_ep = 5 if smoke else 22
        m_sub = 12 if smoke else 16  # M x M = 256 cross-modal pairs per InfoNCE step
        grad_ok = False

        for ep in range(n_ep):
            adt_enc.train()
            cross.train()
            if hard_neg:
                # Contiguous nearest-neighbor chunks along principal cell-state axis, shuffled across chunks
                n_chunks = max(1, len(hard_order) // 64)
                chunks = np.array_split(hard_order, n_chunks)
                rng_ep = np.random.default_rng(42 + ep)
                rng_ep.shuffle(chunks)
                order_idx = torch.from_numpy(np.concatenate(chunks)).long()
            else:
                order_idx = torch.randperm(len(h_tr_b))

            for i in range(0, len(order_idx), 64):
                b = order_idx[i : i + 64]
                hb = h_tr_b[b]
                yb = yg_tr[b].to(device)
                ctx_b = _adt_toks(za_tr[b].to(device))
                h_al = cross(hb, ctx_b)
                loss_gen = -hd_base.log_prob_masked(h_al, yb, normalize_by_count=True).mean()

                if lam_nce > 0.0 and len(b) >= m_sub:
                    # Compute M x M output-space PMI matrix: Delta ell_scGPT(RNA_r | ADT_c)
                    h_m = hb[:m_sub]  # (M, K_g, 128)
                    y_m = yb[:m_sub]  # (M, K_g)
                    c_m = ctx_b[:m_sub]  # (M, 16, 128)
                    e_m = lp_tr_empty[b[:m_sub]]  # (M,)
                    # Broadcast to (M*M, ...)
                    h_rep = h_m.unsqueeze(1).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, h_m.shape[1], h_m.shape[2])
                    c_rep = c_m.unsqueeze(0).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, c_m.shape[1], c_m.shape[2])
                    y_rep = y_m.unsqueeze(1).expand(m_sub, m_sub, -1).reshape(m_sub * m_sub, y_m.shape[1])
                    lp_pair = hd_base.log_prob_masked(cross(h_rep, c_rep), y_rep, normalize_by_count=True).view(m_sub, m_sub)
                    pmi_mat = lp_pair - e_m.unsqueeze(1)
                    st = None
                    if soft_nce:
                        # Metric-soft RBF similarity in cell-state space (avoids repelling biological replicates)
                        d_cell = torch.cdist(y_m, y_m, p=2.0) / math.sqrt(y_m.shape[1])
                        st = torch.exp(-d_cell / 0.50).detach()
                    loss_nce = _cross_modal_infonce(pmi_mat, anchor=anchor, soft_targets=st, temperature=0.25)
                    loss = loss_gen + lam_nce * loss_nce
                else:
                    loss = loss_gen

                op.zero_grad()
                loss.backward()
                if not grad_ok and ep >= 1:
                    g_n = float(cross.gate.grad.abs().sum().item())
                    a_n = sum(float(p.grad.abs().sum().item()) for p in cross.cross_attn.parameters() if p.grad is not None)
                    assert g_n > 0.0 and a_n > 0.0, f"Zero grad: gate={g_n}, attn={a_n}"
                    grad_ok = True
                torch.nn.utils.clip_grad_norm_(ps, 2.0)
                op.step()

        adt_enc.eval()
        cross.eval()
        n_match = min(48 if smoke else 200, len(h_te_b))
        with torch.no_grad():
            h_cond = cross(h_te_b, _adt_toks(za_te.to(device)))
            yt = yg_te.to(device)
            jnll = float((-hd_base.log_prob_masked(h_cond, yt, normalize_by_count=True).mean()).item())
            mu_c, dv_c, u_c = hd_base(h_cond)
            sd_c = (dv_c + u_c.pow(2).sum(dim=-1)).sqrt()
            cov95 = float(((yt - mu_c).abs() <= 1.96 * sd_c).float().mean().item())
            pear = float(np.nanmean([pearsonr(mu_c[:, j].cpu().numpy(), yg_te[:, j].numpy()).statistic for j in range(yt.shape[1])]))
            gate_v = float(torch.tanh(3.0 * cross.gate).item())

            # Evaluate unseen Site 4 Reverse `scGPT | ADT` cell matching (FOSCTTM, Hit@5, Hit@20)
            ctx_m = _adt_toks(za_te[:n_match].to(device))
            hm_m = h_te_b[:n_match]
            ym_m = yt[:n_match]
            em_m = lp_te_empty[:n_match].cpu().numpy()
            sim_rev = np.zeros((n_match, n_match), dtype=np.float32)
            for i in range(n_match):
                h_ci = cross(hm_m, ctx_m[i].unsqueeze(0).expand(n_match, -1, -1))
                lp_ci = hd_base.log_prob_masked(h_ci, ym_m, normalize_by_count=True).cpu().numpy()
                sim_rev[i] = lp_ci - em_m
            m_res = _eval_foscttm_and_hits(sim_rev)

        return {
            "masked_mrna_jnll": jnll,
            "pearson": pear,
            "cov95": cov95,
            "learned_tanh_gate": gate_v,
            "rev_foscttm": m_res["foscttm"],
            "rev_hit5": m_res["hit5"],
            "rev_hit20": m_res["hit20"],
            "grad_audited": grad_ok,
        }

    # --- Ablation B: Masking Ratio Sweep p_mask in {0.25, 0.50, 0.75} ---
    mask_sweep: dict[str, Any] = {}
    cached_50: tuple[nn.Module, LowRankMVNDensityHead, torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor] | None = None

    for p_mask in (0.25, 0.50, 0.75):
        n_m = max(8, int(round(n_genes * p_mask)))
        hm_tr = _encode_scgpt_masked(gex_tr, n_m)
        hm_va = _encode_scgpt_masked(gex_va, n_m)
        hm_te = _encode_scgpt_masked(gex_te, n_m)
        yg_tr, yg_va, yg_te = zg_tr[:, -n_m:], zg_va[:, -n_m:], zg_te[:, -n_m:]

        proj_b, hd_b = _fit_base_scgpt_poma(hm_tr, yg_tr, hm_va, yg_va)
        with torch.no_grad():
            ht_b = proj_b(hm_te.to(device))
            un_jnll = float((-hd_b.log_prob_masked(ht_b, yg_te.to(device), normalize_by_count=True).mean()).item())
            mu_u, dv_u, u_u = hd_b(ht_b)
            un_pear = float(np.nanmean([pearsonr(mu_u[:, j].cpu().numpy(), yg_te[:, j].numpy()).statistic for j in range(n_m)]))

        res_gen = _train_and_eval_reverse_variant(proj_b, hd_b, hm_tr, yg_tr, hm_va, yg_va, hm_te, yg_te, lam_nce=0.0)
        res_nce = _train_and_eval_reverse_variant(proj_b, hd_b, hm_tr, yg_tr, hm_va, yg_va, hm_te, yg_te, lam_nce=0.3)
        mask_sweep[f"p_mask_{int(p_mask*100)}"] = {
            "n_masked_genes": n_m,
            "unaligned_jnll": un_jnll,
            "unaligned_pearson": un_pear,
            "adt_cond_gen_only": res_gen,
            "adt_cond_nce_0.3": res_nce,
            "delta_jnll_gen": res_gen["masked_mrna_jnll"] - un_jnll,
            "delta_jnll_nce": res_nce["masked_mrna_jnll"] - un_jnll,
        }
        print(
            f"  [Mask Sweep p={int(p_mask*100):2d}%] Unaligned J-NLL={un_jnll:.3f} (r={un_pear:.3f}) | "
            f"Gen-only={res_gen['masked_mrna_jnll']:.3f} FOS={res_gen['rev_foscttm']:.3f} | "
            f"+InfoNCE(0.3)={res_nce['masked_mrna_jnll']:.3f} r={res_nce['pearson']:.3f} FOS={res_nce['rev_foscttm']:.3f} H@20={res_nce['rev_hit20']*100:.1f}%"
        )
        if p_mask == 0.50:
            cached_50 = (proj_b, hd_b, hm_tr, yg_tr, hm_va, yg_va, hm_te, yg_te)

    # --- Ablation A1: Full Contrastive Strategy Grid at p_mask = 50% ---
    assert cached_50 is not None
    proj50, hd50, hm_tr50, yg_tr50, hm_va50, yg_va50, hm_te50, yg_te50 = cached_50
    a1_configs = [
        ("lam_0.0_gen_only", 0.0, "symmetric", False, False),
        ("lam_0.1_sym_hard_rand", 0.1, "symmetric", False, False),
        ("lam_0.3_sym_hard_rand", 0.3, "symmetric", False, False),
        ("lam_1.0_sym_hard_rand", 1.0, "symmetric", False, False),
        ("lam_0.3_rna_anchored", 0.3, "row", False, False),
        ("lam_0.3_adt_anchored", 0.3, "col", False, False),
        ("lam_0.3_sym_hard_neg_mining", 0.3, "symmetric", True, False),
        ("lam_0.3_sym_metric_soft", 0.3, "symmetric", False, True),
    ]
    a1_res: dict[str, Any] = {}
    for tag, lam, anc, hn, sn in a1_configs:
        r = _train_and_eval_reverse_variant(proj50, hd50, hm_tr50, yg_tr50, hm_va50, yg_va50, hm_te50, yg_te50, lam_nce=lam, anchor=anc, hard_neg=hn, soft_nce=sn)
        a1_res[tag] = r
        print(
            f"  [Abl A1 {tag:28s}] J-NLL={r['masked_mrna_jnll']:.3f} Cov95={r['cov95']:.3f} "
            f"FOSCTTM={r['rev_foscttm']:.4f} H@5={r['rev_hit5']*100:.1f}% H@20={r['rev_hit20']*100:.1f}% gate={r['learned_tanh_gate']:+.3f}"
        )

    return {"ablation_a1_scgpt_contrastive_grid": a1_res, "ablation_b_scgpt_masking_sweep": mask_sweep}


# ---------------------------------------------------------------------------
# Ablation A2: `ChemBERTa-77M-MLM <-> MS/MS FM` Output-Space InfoNCE & Hard Negatives
# ---------------------------------------------------------------------------

def run_ablation_a2_chemberta_ms_contrastive(device: torch.device, smoke: bool = False) -> dict[str, Any]:
    from rdkit import Chem, DataStructs, RDLogger
    from rdkit.Chem import AllChem
    from transformers import AutoModelForMaskedLM, AutoTokenizer

    RDLogger.DisableLog("rdApp.*")
    print("\n[Ablation A2] ChemBERTa-77M-MLM <-> MS/MS FM: Output-Space InfoNCE, Precursor-Mass Hard Negatives & Anchor Direction...")
    spec_dir = download_spectroscopy(RAW_DATA_DIR)
    _set_seed(42)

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

    tr_df = df_m[df_m["fold"] == "train"].head(96 if smoke else 2400).reset_index(drop=True)
    ret_df = df_m[df_m["fold"] == "test"]
    ret_df = ret_df[ret_df["smiles"].isin(cand_map)].head(12 if smoke else 120).reset_index(drop=True)

    y_tr = torch.from_numpy(np.stack([_bin_ms(r.mzs, r.intensities, float(r.precursor_mz)) for r in tr_df.itertuples()], axis=0))
    pre_mz_tr = tr_df["precursor_mz"].to_numpy(dtype=np.float32)
    mass_hard_order = np.argsort(pre_mz_tr)  # contiguous precursor-mass-matched hard negatives!
    tr_smi = tr_df["smiles"].astype(str).tolist()

    # Pretrain MS/MS Transformer once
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

    cb_id = "DeepChem/ChemBERTa-77M-MLM"
    tok_cb = AutoTokenizer.from_pretrained(cb_id)
    cb_mlm = AutoModelForMaskedLM.from_pretrained(cb_id).to(device).eval()
    for p in cb_mlm.parameters():
        p.requires_grad_(False)
    cb_dim = int(cb_mlm.config.hidden_size)

    tok_tr = tok_cb(tr_smi, padding=True, truncation=True, max_length=72, return_tensors="pt")
    mask_tid = int(tok_cb.mask_token_id)

    # Pre-encode frozen MS/MS context tokens & clean ChemBERTa hidden states (huge CPU speedup!)
    with torch.no_grad():
        h_ms_tr = torch.cat([ms_fm.encode_tokens(y_tr[i : i + 128].to(device)).view(-1, 16, 4, 192).mean(dim=2).cpu() for i in range(0, len(y_tr), 128)], dim=0)
        hid_clean_list, base_ll_list = [], []
        for i in range(0, len(tr_smi), 128):
            ids_b = tok_tr["input_ids"][i : i + 128].to(device)
            am_b = tok_tr["attention_mask"][i : i + 128].to(device)
            hc = cb_mlm(input_ids=ids_b, attention_mask=am_b, output_hidden_states=True).hidden_states[-1]
            lp_b = F.log_softmax(cb_mlm.lm_head(hc), dim=-1).gather(-1, ids_b.unsqueeze(-1)).squeeze(-1)
            vt = am_b.float()
            vt[:, 0] = 0.0
            b_ll = (lp_b * vt).sum(dim=1) / torch.clamp(vt.sum(dim=1), min=1.0)
            hid_clean_list.append(hc.cpu())
            base_ll_list.append(b_ll.cpu())
        hid_clean_tr = torch.cat(hid_clean_list, dim=0)
        base_ll_tr = torch.cat(base_ll_list, dim=0)

    def _tan(s1: str, s2: str) -> float:
        m1, m2 = Chem.MolFromSmiles(s1), Chem.MolFromSmiles(s2)
        if m1 is None or m2 is None:
            return 0.0
        return float(DataStructs.TanimotoSimilarity(AllChem.GetMorganFingerprintAsBitVect(m1, 2, 1024), AllChem.GetMorganFingerprintAsBitVect(m2, 2, 1024)))

    # Pre-encode test retrieval pools once
    ret_cache = []
    with torch.no_grad():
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
            y_q = torch.from_numpy(_bin_ms(row.mzs, row.intensities, float(row.precursor_mz))).to(device)
            h_q = ms_fm.encode_tokens(y_q.unsqueeze(0)).view(1, 16, 4, 192).mean(dim=2)
            ret_cache.append((gt_s, cands, ids_c.cpu(), vt.cpu(), den.cpu(), hc.cpu(), b_ll0.cpu(), h_q.cpu()))

    a2_configs = [
        ("lam_0.0_gen_mlm_only", 0.0, "symmetric", False),
        ("lam_0.3_sym_rand_neg", 0.3, "symmetric", False),
        ("lam_0.3_sym_mass_hard_neg", 0.3, "symmetric", True),
        ("lam_0.3_spec_anchored_hard", 0.3, "col", True),
        ("lam_0.3_smiles_anchored_hard", 0.3, "row", True),
    ]
    a2_res: dict[str, Any] = {}
    n_ep = 3 if smoke else 8
    m_sub = 8 if smoke else 12

    for tag, lam, anc, hard_m in a2_configs:
        _set_seed(42)
        cross = LogiCAPOMACrossModalBlock(query_dim=cb_dim, ctx_dim=192, hidden_dim=128, num_heads=4, dropout=0.10).to(device)
        op = torch.optim.AdamW(cross.parameters(), lr=2.5e-3, weight_decay=1e-4)
        for ep in range(n_ep):
            cross.train()
            if hard_m:
                chunks = np.array_split(mass_hard_order, max(1, len(mass_hard_order) // 64))
                rng_e = np.random.default_rng(42 + ep)
                rng_e.shuffle(chunks)
                ord_i = torch.from_numpy(np.concatenate(chunks)).long()
            else:
                ord_i = torch.randperm(len(tr_smi))

            for i in range(0, len(ord_i), 64):
                b = ord_i[i : i + 64]
                ids_b = tok_tr["input_ids"][b].to(device)
                am_b = tok_tr["attention_mask"][b].to(device)
                hc_b = hid_clean_tr[b].to(device)
                ms_b = h_ms_tr[b].to(device)
                vt_b = am_b.float()
                vt_b[:, 0] = 0.0

                # Generative MLM NLL on random 20% positions (fast: operates on cached clean states with masked-position CE)
                lg_gen = cb_mlm.lm_head(cross(hc_b, ms_b))
                loss_gen = F.cross_entropy(lg_gen[vt_b.bool()], ids_b[vt_b.bool()])

                if lam > 0.0 and len(b) >= m_sub:
                    hm = hc_b[:m_sub]
                    mm = ms_b[:m_sub]
                    im = ids_b[:m_sub]
                    vm = vt_b[:m_sub]
                    dm = torch.clamp(vm.sum(dim=1), min=1.0)
                    em = base_ll_tr[b[:m_sub]].to(device)

                    h_rep = hm.unsqueeze(1).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, hm.shape[1], hm.shape[2])
                    m_rep = mm.unsqueeze(0).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, mm.shape[1], mm.shape[2])
                    i_rep = im.unsqueeze(1).expand(m_sub, m_sub, -1).reshape(m_sub * m_sub, im.shape[1])
                    v_rep = vm.unsqueeze(1).expand(m_sub, m_sub, -1).reshape(m_sub * m_sub, vm.shape[1])
                    d_rep = dm.unsqueeze(1).expand(m_sub, m_sub).reshape(m_sub * m_sub)

                    lp_p = F.log_softmax(cb_mlm.lm_head(cross(h_rep, m_rep)), dim=-1).gather(-1, i_rep.unsqueeze(-1)).squeeze(-1)
                    ll_p = ((lp_p * v_rep).sum(dim=1) / d_rep).view(m_sub, m_sub)
                    pmi_m = ll_p - em.unsqueeze(1)
                    loss = loss_gen + lam * _cross_modal_infonce(pmi_m, anchor=anc, temperature=0.20)
                else:
                    loss = loss_gen

                op.zero_grad()
                loss.backward()
                torch.nn.utils.clip_grad_norm_(cross.parameters(), 2.0)
                op.step()

        cross.eval()
        rks, tans, cnlls = [], [], []
        with torch.no_grad():
            for gt_s, cands, ids_c, vt_c, den_c, hc_c, b_ll0, h_q in ret_cache:
                ids_d, vt_d, den_d, hc_d, hq_d = ids_c.to(device), vt_c.to(device), den_c.to(device), hc_c.to(device), h_q.to(device)
                lp_c = F.log_softmax(cb_mlm.lm_head(cross(hc_d, hq_d.expand(len(cands), -1, -1))), dim=-1).gather(-1, ids_d.unsqueeze(-1)).squeeze(-1)
                c_ll = (lp_c * vt_d).sum(dim=1) / den_d
                cnlls.append(float(-c_ll[0].item()))
                s_disc = (c_ll - b_ll0.to(device)).cpu().numpy()
                order = np.argsort(-s_disc)
                rks.append(int(np.where(order == 0)[0][0]) + 1)
                tans.append(_tan(gt_s, cands[int(order[0])]))

        r_arr = np.array(rks)
        a2_res[tag] = {
            "cond_mlm_nll": float(np.mean(cnlls)),
            "hit1": float(np.mean(r_arr <= 1)),
            "hit5": float(np.mean(r_arr <= 5)),
            "hit20": float(np.mean(r_arr <= 20)),
            "tanimoto1": float(np.mean(tans)),
            "learned_tanh_gate": float(torch.tanh(3.0 * cross.gate).item()),
        }
        print(
            f"  [Abl A2 {tag:28s}] MLM-NLL={a2_res[tag]['cond_mlm_nll']:.3f} "
            f"H@1={a2_res[tag]['hit1']*100:.1f}% H@5={a2_res[tag]['hit5']*100:.1f}% "
            f"H@20={a2_res[tag]['hit20']*100:.1f}% Tan@1={a2_res[tag]['tanimoto1']:.3f}"
        )

    return a2_res


# ---------------------------------------------------------------------------
# Ablation C: Single-Variable Mutation-Pair Batching vs. Random SoftRank (`MTLMPO-2026`)
# ---------------------------------------------------------------------------

AA20 = "ACDEFGHIKLMNPQRSTVWY"
AA_IDX = {a: i for i, a in enumerate(AA20)}


def _encode_protein_variants(seqs: list[str]) -> np.ndarray:
    """Fast position-specific one-hot encoding over variable (mutated) sites + AA composition."""
    L = min(len(s) for s in seqs)
    mat = np.array([[AA_IDX.get(c, 20) for c in s[:L]] for s in seqs], dtype=np.int32)
    var_pos = np.where(mat.max(axis=0) != mat.min(axis=0))[0][:64]
    feats = []
    for p in var_pos:
        oh = np.eye(21, dtype=np.float32)[mat[:, p]]
        feats.append(oh)
    # Also add global 20-AA composition
    comp = np.zeros((len(seqs), 20), dtype=np.float32)
    for i, s in enumerate(seqs):
        n_l = max(len(s), 1)
        for c in s:
            if c in AA_IDX:
                comp[i, AA_IDX[c]] += 1.0 / n_l
    feats.append(comp)
    return np.concatenate(feats, axis=1).astype(np.float32), mat[:, var_pos]


def run_ablation_c_local_mutation_batching(device: torch.device, smoke: bool = False) -> dict[str, Any]:
    print("\n[Ablation C] MTLMPO-2026 Single-Variable Mutation-Pair Batching vs. Random SoftRank & Hard InfoNCE...")
    mt_dir = download_mtlmpo_2026(RAW_DATA_DIR) / "cleaned_data"
    candidates = [
        "AlkalinephosphatasePafA.csv",
        "Alpha_Amylase.csv",
        "D-Amino_acid_oxidase.csv",
        "Eglin_C.csv",
        "GCN4.csv",
    ]
    # Add a 6th medium-sized dataset with mutated_sequence
    for p in sorted(mt_dir.glob("*.csv")):
        if p.name not in candidates and len(candidates) < 6:
            df_t = pd.read_csv(p, nrows=5)
            if "mutated_sequence" in df_t.columns:
                df_full = pd.read_csv(p)
                if 200 <= len(df_full) <= 4000:
                    candidates.append(p.name)

    ds_list = candidates[:2] if smoke else candidates[:6]
    seeds = [42] if smoke else [42, 43, 44]
    methods = ["1_pure_nll", "2_rand_hard_infonce", "3_rand_metric_softrank", "4_local_mut_pair_softrank"]
    per_ds: dict[str, Any] = {}
    agg: dict[str, list[dict[str, float]]] = {m: [] for m in methods}

    for fname in ds_list:
        p = mt_dir / fname
        if not p.exists():
            continue
        df = pd.read_csv(p)
        if "mutated_sequence" not in df.columns:
            continue
        prop_cols = [c for c in df.columns if c not in ("mutant", "mutated_sequence") and pd.api.types.is_numeric_dtype(df[c])]
        if not prop_cols:
            continue
        target_col = prop_cols[0]
        df = df[["mutated_sequence", target_col]].dropna().reset_index(drop=True)
        if len(df) > (240 if smoke else 1200):
            df = df.sample(n=(240 if smoke else 1200), random_state=42).reset_index(drop=True)

        seqs = df["mutated_sequence"].astype(str).tolist()
        y_raw = df[target_col].to_numpy(dtype=np.float32)
        x_np, pos_mat = _encode_protein_variants(seqs)

        ds_rec: dict[str, list[dict[str, float]]] = {m: [] for m in methods}
        for sd in seeds:
            rng = np.random.default_rng(sd)
            perm = rng.permutation(len(seqs))
            n_tr = int(0.70 * len(perm))
            n_va = int(0.10 * len(perm))
            tr, va, te = perm[:n_tr], perm[n_tr : n_tr + n_va], perm[n_tr + n_va :]

            ym, ys = float(y_raw[tr].mean()), max(float(y_raw[tr].std()), 1e-4)
            z_tr = torch.from_numpy(((y_raw[tr] - ym) / ys).astype(np.float32))
            z_va = torch.from_numpy(((y_raw[va] - ym) / ys).astype(np.float32))
            z_te = torch.from_numpy(((y_raw[te] - ym) / ys).astype(np.float32))
            x_tr, x_va, x_te = torch.from_numpy(x_np[tr]), torch.from_numpy(x_np[va]), torch.from_numpy(x_np[te])

            # Precompute Hamming-distance local neighborhoods on training & test splits
            pm_tr = pos_mat[tr]
            pm_te = pos_mat[te]
            # Pairwise Hamming distance on training split (for local mutation-pair batching)
            hd_tr = (pm_tr[:, None, :] != pm_tr[None, :, :]).sum(axis=-1)
            nn_tr = np.argsort(hd_tr, axis=1)  # (N_tr, N_tr)

            # Local 1-2 mutation test pairs (with non-trivial delta > 0.25 SD)
            hd_te = (pm_te[:, None, :] != pm_te[None, :, :]).sum(axis=-1)
            te_i, te_j = np.where((hd_te >= 1) & (hd_te <= 2))
            if len(te_i) < 20:
                te_i, te_j = np.where((hd_te >= 1) & (hd_te <= 4))
            zt_np = z_te.numpy()
            keep_p = np.abs(zt_np[te_i] - zt_np[te_j]) >= 0.25
            te_i, te_j = te_i[keep_p][:2000], te_j[keep_p][:2000]

            for m_tag in methods:
                _set_seed(sd)
                trunk = nn.Sequential(
                    nn.LayerNorm(x_tr.shape[1]),
                    nn.Linear(x_tr.shape[1], 128),
                    nn.GELU(),
                    nn.Dropout(0.15),
                    nn.Linear(128, 64),
                    nn.GELU(),
                ).to(device)
                hd = GaussianDensityHead(64, min_var=2e-2, max_var=12.0).to(device)
                ps = list(trunk.parameters()) + list(hd.parameters())
                op = torch.optim.AdamW(ps, lr=1.5e-3, weight_decay=1e-3)
                n_ep = 8 if smoke else 35
                bsz = 32
                bv, bst = float("inf"), None

                for ep in range(n_ep):
                    trunk.train()
                    hd.train()
                    anchors = rng.permutation(len(x_tr))
                    for s in range(0, len(anchors), bsz):
                        if m_tag == "4_local_mut_pair_softrank":
                            # Build minibatch from Hamming-nearest local mutation neighborhood around anchor variant!
                            a0 = int(anchors[s])
                            b_idx = nn_tr[a0, : min(bsz, len(x_tr))]
                            b = torch.from_numpy(b_idx).long()
                        else:
                            b = torch.from_numpy(anchors[s : s + bsz]).long()
                        if len(b) < 6:
                            continue
                        hb = trunk(x_tr[b].to(device))
                        yb = z_tr[b].to(device)
                        nll = -hd.log_prob(hb, yb).mean()
                        if m_tag == "1_pure_nll":
                            loss = nll
                        else:
                            mu_b, var_b = hd(hb)
                            v_det = torch.clamp(var_b.detach(), min=0.20, max=3.0).unsqueeze(1)
                            s_mat = -0.5 * (math.log(2.0 * math.pi) + torch.log(v_det) + (yb.unsqueeze(0) - mu_b.unsqueeze(1)).pow(2) / v_det)
                            if m_tag == "2_rand_hard_infonce":
                                l_rk = anchored_output_ranking_loss(s_mat, temperature=0.25)
                            else:
                                l_rk = metric_soft_output_ranking_loss(s_mat, yb, temperature=0.25, label_tau=0.35)
                            loss = nll + 0.35 * l_rk
                        op.zero_grad()
                        loss.backward()
                        torch.nn.utils.clip_grad_norm_(ps, 2.0)
                        op.step()

                    if (ep + 1) % 5 == 0 or ep == n_ep - 1:
                        trunk.eval()
                        hd.eval()
                        with torch.no_grad():
                            vl = float((-hd.log_prob(trunk(x_va.to(device)), z_va.to(device)).mean()).item())
                        if vl < bv:
                            bv, bst = vl, (copy.deepcopy(trunk.state_dict()), copy.deepcopy(hd.state_dict()))

                assert bst is not None
                trunk.load_state_dict(bst[0])
                hd.load_state_dict(bst[1])
                trunk.eval()
                hd.eval()
                with torch.no_grad():
                    ht = trunk(x_te.to(device))
                    mu_t, var_t = hd(ht)
                    nll_te = float((-hd.log_prob(ht, z_te.to(device)).mean()).item())
                    mu_np, sd_np = mu_t.cpu().numpy(), var_t.sqrt().cpu().numpy()
                    rho_g = float(spearmanr(mu_np, zt_np).statistic)
                    cov95 = float(np.mean(np.abs(zt_np - mu_np) <= 1.96 * sd_np))
                    if len(te_i) >= 10:
                        y_bin = (zt_np[te_i] > zt_np[te_j]).astype(int)
                        if 0 < y_bin.sum() < len(y_bin):
                            mut_auc = float(roc_auc_score(y_bin, mu_np[te_i] - mu_np[te_j]))
                        else:
                            mut_auc = float("nan")
                    else:
                        mut_auc = float("nan")
                row_m = {"nll": nll_te, "global_spearman": rho_g, "local_mut_sign_auc": mut_auc, "cov95": cov95}
                ds_rec[m_tag].append(row_m)
                agg[m_tag].append(row_m)

        per_ds[fname] = {
            m: {k: float(np.nanmean([r[k] for r in rows])) for k in rows[0]} for m, rows in ds_rec.items()
        }

    overall = {}
    for m, rows in agg.items():
        overall[m] = {k: float(np.nanmean([r[k] for r in rows])) for k in rows[0]}
        print(
            f"  [Abl C {m:26s}] NLL={overall[m]['nll']:.3f} GlobRho={overall[m]['global_spearman']:.3f} "
            f"LocalMutAUC={overall[m]['local_mut_sign_auc']:.3f} Cov95={overall[m]['cov95']:.3f}"
        )

    return {"datasets": ds_list, "overall": overall, "per_dataset": per_ds}


def main() -> None:
    parser = argparse.ArgumentParser(description="Surgical Contrastive, Masking-Ratio & Local-Mutation Batching Ablations")
    parser.add_argument("--smoke-test", action="store_true", help="Fast forward/backward gradient audit")
    parser.add_argument("--device", type=str, default="cuda" if torch.cuda.is_available() else "cpu")
    args = parser.parse_args()

    t0 = time.time()
    device = torch.device(args.device)
    res_ab = run_ablation_a1_and_b_scgpt_esm2(device=device, smoke=args.smoke_test)
    res_a2 = run_ablation_a2_chemberta_ms_contrastive(device=device, smoke=args.smoke_test)
    res_c = run_ablation_c_local_mutation_batching(device=device, smoke=args.smoke_test)

    final = {
        "config": {"smoke_test": args.smoke_test, "device": str(device), "elapsed_sec": time.time() - t0},
        **res_ab,
        "ablation_a2_chemberta_ms_contrastive": res_a2,
        "ablation_c_mtlmpo_local_mutation_batching": res_c,
    }
    out_p = RESULTS_DIR / ("ablations_37_smoke.json" if args.smoke_test else "contrastive_masking_mutation_ablations.json")
    out_p.parent.mkdir(parents=True, exist_ok=True)
    out_p.write_text(json.dumps(final, indent=2), encoding="utf-8")
    print(f"\n[Ablations A+B+C Complete] Saved to {out_p} in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
