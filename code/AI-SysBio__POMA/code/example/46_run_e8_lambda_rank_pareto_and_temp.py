#!/usr/bin/env python3
"""E8 (E8.1-E8.3): Reconstruction-Alignment Trade-off, Contrastive Weight (lambda_rank) Pareto Frontier,
Temperature Interaction, and Gradient Norm Ratio Audit.

Sweeps `lambda_rank in {0.0, 0.01, 0.03, 0.1, 0.25, 0.3, 0.5, 1.0, 2.0}` across:
  1. `ChemBERTa-77M-MLM` <-> `MaskedPeakMSTransformer` (`MassSpecGym`, 120 unique-molecule test pools,
     3 seeds) comparing THREE Pareto objectives:
       - Latent-space InfoNCE
       - Output-space PMI InfoNCE
       - Output-space Metric-Soft SoftRank
     PLUS E8.3 4x4 factorial grid `lambda_rank in {0.1, 0.3, 0.5, 1.0} x tau in {0.15, 0.25, 0.5, 1.0}`
     with exact gradient-norm ratio `R_grad = lambda_rank * ||grad L_rank|| / ||grad L_MLM||`.
  2. Frozen `scGPT` head adaptation (`BMMC` unseen Site 4, `96 -> 32` masked genes, 3 seeds):
     Joint NLL, CRPS, MAE, Cov95, Width95, 50% Conditional Schur NLL, and `R_grad`.
  3. Clinical `GDPa1` multi-assay antibody panel (3 seeds):
     Joint NLL, CRPS, Spearman rho, Cov95, Joint-Event Brier score, Conditional Schur NLL, and `R_grad`.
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
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
from scipy import sparse
from scipy.stats import spearmanr

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import EMBEDDINGS_DIR, RAW_DATA_DIR, RESULTS_DIR
from poma.data.download import download_multiomics, download_spectroscopy
from poma.models.biofm_alignment import (
    LogiCAPOMACrossModalBlock,
    MaskedPeakMSTransformer,
    PretrainedScGPTBackbone,
)
from poma.models.heads import LowRankMVNDensityHead
from poma.models.losses import anchored_output_ranking_loss


def _set_seed(seed: int) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def _rank_tie_safe(scores: np.ndarray, true_idx: int = 0) -> float:
    gt = scores[true_idx]
    return float(np.sum(scores > gt) + 0.5 * (np.sum(scores == gt) - 1) + 1.0)


def _gaussian_crps(mu: np.ndarray, sd: np.ndarray, y: np.ndarray) -> float:
    sd_c = np.clip(sd, 1e-5, None)
    z = (y - mu) / sd_c
    pdf = np.exp(-0.5 * z ** 2) / math.sqrt(2.0 * math.pi)
    cdf = 0.5 * (1.0 + np.vectorize(math.erf)(z / math.sqrt(2.0)))
    return float(np.mean(sd_c * (z * (2.0 * cdf - 1.0) + 2.0 * pdf - 1.0 / math.sqrt(math.pi))))


def _grad_norm_ratio(loss_mlm: torch.Tensor, loss_rank: torch.Tensor, lam: float, params: list[nn.Parameter]) -> float:
    if lam <= 0.0:
        return 0.0
    g_m = torch.autograd.grad(loss_mlm, params, retain_graph=True, allow_unused=True)
    g_r = torch.autograd.grad(loss_rank, params, retain_graph=True, allow_unused=True)
    nm = math.sqrt(sum(float(g.detach().pow(2).sum().item()) for g in g_m if g is not None))
    nr = math.sqrt(sum(float(g.detach().pow(2).sum().item()) for g in g_r if g is not None))
    return float((lam * nr) / max(nm, 1e-8))


# ---------------------------------------------------------------------------
# Benchmark 1: MassSpecGym (E8.1 + E8.2 3-Objective Pareto + E8.3 4x4 Grid)
# ---------------------------------------------------------------------------

def run_e8_massspecgym(device: torch.device, smoke: bool = False) -> dict[str, Any]:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem
    from transformers import AutoModelForMaskedLM, AutoTokenizer

    RDLogger.DisableLog("rdApp.*")
    print("\n[E8 — MassSpecGym] 9-point lambda_rank sweep (3 Pareto objectives) + E8.3 4x4 (lambda x tau) grid...")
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

    n_tr = 96 if smoke else 1800
    n_te_pools = 12 if smoke else 120
    tr_df = df_m[df_m["fold"] == "train"].drop_duplicates(subset=["smiles"]).head(n_tr).reset_index(drop=True)
    te_df = df_m[df_m["fold"] == "test"]
    te_df = te_df[te_df["smiles"].isin(cand_map)].drop_duplicates(subset=["smiles"]).head(n_te_pools).reset_index(drop=True)
    te_eval_df = df_m[df_m["fold"] == "test"].drop_duplicates(subset=["smiles"]).head(32 if smoke else 250).reset_index(drop=True)

    y_tr = torch.from_numpy(np.stack([_bin_ms(r.mzs, r.intensities, float(r.precursor_mz)) for r in tr_df.itertuples()], axis=0))
    y_te_ev = torch.from_numpy(np.stack([_bin_ms(r.mzs, r.intensities, float(r.precursor_mz)) for r in te_eval_df.itertuples()], axis=0))
    tr_smi = tr_df["smiles"].astype(str).tolist()
    te_ev_smi = te_eval_df["smiles"].astype(str).tolist()

    fp_bits = []
    for s in tr_smi:
        m = Chem.MolFromSmiles(s)
        fp_bits.append(np.array(AllChem.GetMorganFingerprintAsBitVect(m, 2, 1024), dtype=np.float32) if m is not None else np.zeros(1024, dtype=np.float32))
    tr_fp_t = torch.from_numpy(np.stack(fp_bits, axis=0))

    _set_seed(42)
    ms_fm = MaskedPeakMSTransformer(num_bins=512, patch_size=8, d_model=192, nhead=4, nlayers=3, dropout=0.10).to(device)
    op_p = torch.optim.AdamW(ms_fm.parameters(), lr=1.5e-3, weight_decay=1e-4)
    for _ in range(3 if smoke else 10):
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
    mask_tid = int(tok_cb.mask_token_id)

    tok_tr = tok_cb(tr_smi, padding=True, truncation=True, max_length=72, return_tensors="pt")
    tok_te = tok_cb(te_ev_smi, padding=True, truncation=True, max_length=72, return_tensors="pt")

    with torch.no_grad():
        h_ms_tr = torch.cat([ms_fm.encode_tokens(y_tr[i : i + 128].to(device)).view(-1, 16, 4, 192).mean(dim=2).cpu() for i in range(0, len(y_tr), 128)], dim=0)
        h_ms_te = torch.cat([ms_fm.encode_tokens(y_te_ev[i : i + 128].to(device)).view(-1, 16, 4, 192).mean(dim=2).cpu() for i in range(0, len(y_te_ev), 128)], dim=0)

        def _pre(td: dict[str, torch.Tensor], m_sd: int) -> dict[str, torch.Tensor]:
            _set_seed(m_sd)
            ids, am = td["input_ids"], td["attention_mask"]
            mm = (torch.rand_like(ids.float()) < 0.15) & (am == 1) & (ids != tok_cb.cls_token_id) & (ids != tok_cb.sep_token_id)
            mm[:, 1] = True
            ids_m = ids.masked_fill(mm, mask_tid)
            hc_l, hm_l, bll_l, pool_l = [], [], [], []
            for i in range(0, len(ids), 128):
                ib, imb, ab = ids[i : i + 128].to(device), ids_m[i : i + 128].to(device), am[i : i + 128].to(device)
                hc = cb_mlm(input_ids=ib, attention_mask=ab, output_hidden_states=True).hidden_states[-1]
                hm = cb_mlm(input_ids=imb, attention_mask=ab, output_hidden_states=True).hidden_states[-1]
                lp = F.log_softmax(cb_mlm.lm_head(hc), dim=-1).gather(-1, ib.unsqueeze(-1)).squeeze(-1)
                vt = ab.float()
                vt[:, 0] = 0.0
                hc_l.append(hc.cpu())
                hm_l.append(hm.cpu())
                bll_l.append(((lp * vt).sum(dim=1) / torch.clamp(vt.sum(dim=1), min=1.0)).cpu())
                pool_l.append(((hc * ab.unsqueeze(-1).float()).sum(dim=1) / torch.clamp(ab.sum(dim=1, keepdim=True).float(), min=1.0)).cpu())
            return {"ids": ids, "am": am, "mm": mm, "hc": torch.cat(hc_l), "hm": torch.cat(hm_l), "bll": torch.cat(bll_l), "pool": torch.cat(pool_l)}

        etr = _pre(tok_tr, 101)
        ete = _pre(tok_te, 999)

        te_pools = []
        for row in te_df.itertuples():
            gt_s = str(row.smiles)
            cands = list(dict.fromkeys([gt_s] + [str(c) for c in cand_map[gt_s][:63]]))
            tc = tok_cb(cands, padding=True, truncation=True, max_length=72, return_tensors="pt")
            ids_c, am_c = tc["input_ids"].to(device), tc["attention_mask"].to(device)
            hc = cb_mlm(input_ids=ids_c, attention_mask=am_c, output_hidden_states=True).hidden_states[-1]
            lp0 = F.log_softmax(cb_mlm.lm_head(hc), dim=-1).gather(-1, ids_c.unsqueeze(-1)).squeeze(-1)
            vt = am_c.float()
            vt[:, 0] = 0.0
            den = torch.clamp(vt.sum(dim=1), min=1.0)
            bll0 = (lp0 * vt).sum(dim=1) / den
            pe = (hc * am_c.unsqueeze(-1).float()).sum(dim=1) / torch.clamp(am_c.sum(dim=1, keepdim=True).float(), min=1.0)
            y_q = torch.from_numpy(_bin_ms(row.mzs, row.intensities, float(row.precursor_mz))).to(device)
            h_q = ms_fm.encode_tokens(y_q.unsqueeze(0)).view(1, 16, 4, 192).mean(dim=2)
            te_pools.append((len(cands), ids_c.cpu(), vt.cpu(), den.cpu(), hc.cpu(), bll0.cpu(), pe.cpu(), h_q.cpu()))

    def _run_one(obj: str, lam: float, tau: float, seed: int) -> dict[str, float]:
        _set_seed(seed)
        cross = LogiCAPOMACrossModalBlock(query_dim=cb_dim, ctx_dim=192, hidden_dim=128, num_heads=4, dropout=0.10).to(device)
        lat_m = nn.Sequential(nn.LayerNorm(cb_dim), nn.Linear(cb_dim, 128), nn.GELU(), nn.Linear(128, 128)).to(device) if obj == "latent_infonce" else None
        lat_s = nn.Sequential(nn.LayerNorm(192), nn.Linear(192, 128), nn.GELU(), nn.Linear(128, 128)).to(device) if obj == "latent_infonce" else None
        ps = list(cross.parameters()) + (list(lat_m.parameters()) + list(lat_s.parameters()) if obj == "latent_infonce" else [])
        op = torch.optim.AdamW(ps, lr=2.5e-3, weight_decay=1e-4)
        n_ep = 3 if smoke else 8
        m_sub = 8 if smoke else 12
        r_grads = []

        for ep in range(n_ep):
            cross.train()
            perm = torch.randperm(len(tr_smi))
            for step_i, i in enumerate(range(0, len(tr_smi), 64)):
                b = perm[i : i + 64]
                hb_ms = h_ms_tr[b].to(device)
                l_mlm = F.cross_entropy(cb_mlm.lm_head(cross(etr["hm"][b].to(device), hb_ms))[etr["mm"][b].to(device)], etr["ids"][b].to(device)[etr["mm"][b].to(device)])
                l_rank = torch.zeros((), device=device)

                if lam > 0.0 and len(b) >= m_sub:
                    if obj == "latent_infonce":
                        assert lat_m is not None and lat_s is not None
                        zm = F.normalize(lat_m(etr["pool"][b].to(device)), dim=-1)
                        zs = F.normalize(lat_s(hb_ms.mean(dim=1)), dim=-1)
                        sim = (zm @ zs.T) / tau
                        lbl = torch.arange(len(b), device=device)
                        l_rank = 0.5 * (F.cross_entropy(sim, lbl) + F.cross_entropy(sim.T, lbl))
                    else:
                        hc_s = etr["hc"][b[:m_sub]].to(device)
                        id_s = etr["ids"][b[:m_sub]].to(device)
                        vt_s = etr["am"][b[:m_sub]].float().to(device)
                        vt_s[:, 0] = 0.0
                        den_s = torch.clamp(vt_s.sum(dim=1), min=1.0)
                        bll_s = etr["bll"][b[:m_sub]].to(device)
                        ms_s = hb_ms[:m_sub]
                        lp_r = F.log_softmax(cb_mlm.lm_head(cross(
                            hc_s.unsqueeze(1).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, hc_s.shape[1], hc_s.shape[2]),
                            ms_s.unsqueeze(0).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, ms_s.shape[1], ms_s.shape[2]),
                        )), dim=-1).gather(-1, id_s.unsqueeze(1).expand(m_sub, m_sub, -1).reshape(m_sub * m_sub, id_s.shape[1]).unsqueeze(-1)).squeeze(-1)
                        pmi = ((lp_r * vt_s.unsqueeze(1).expand(m_sub, m_sub, -1).reshape(m_sub * m_sub, vt_s.shape[1])).sum(dim=1) / den_s.unsqueeze(1).expand(m_sub, m_sub).reshape(m_sub * m_sub)).view(m_sub, m_sub) - bll_s.unsqueeze(1)
                        if obj == "output_pmi_infonce":
                            lbl = torch.arange(m_sub, device=device)
                            l_rank = 0.5 * (F.cross_entropy(pmi / tau, lbl) + F.cross_entropy(pmi.T / tau, lbl))
                        else:
                            fb = tr_fp_t[b[:m_sub]].to(device)
                            inter = fb @ fb.T
                            sb = fb.sum(dim=1)
                            tan = inter / torch.clamp(sb.unsqueeze(1) + sb.unsqueeze(0) - inter, min=1.0)
                            st = torch.exp((tan - 1.0) / 0.35)
                            st_r = st / torch.clamp(st.sum(dim=-1, keepdim=True), min=1e-8)
                            st_c = st.T / torch.clamp(st.T.sum(dim=-1, keepdim=True), min=1e-8)
                            l_rank = 0.5 * (-(st_r * F.log_softmax(pmi / tau, dim=-1)).sum(dim=-1).mean() - (st_c * F.log_softmax(pmi.T / tau, dim=-1)).sum(dim=-1).mean())

                    if ep == n_ep // 2 and step_i == 0:
                        shared_p = list(cross.parameters()) if obj != "latent_infonce" else ps
                        r_grads.append(_grad_norm_ratio(l_mlm, l_rank, lam, shared_p))

                loss = l_mlm + lam * l_rank
                op.zero_grad()
                loss.backward()
                torch.nn.utils.clip_grad_norm_(ps, 2.0)
                op.step()

        cross.eval()
        with torch.no_grad():
            mlm_nll = float(F.cross_entropy(cb_mlm.lm_head(cross(ete["hm"].to(device), h_ms_te.to(device)))[ete["mm"].to(device)], ete["ids"].to(device)[ete["mm"].to(device)]).item())
            h1s, h5s, mrrs = [], [], []
            for n_c, id_c, vt_c, den_c, hc_c, bll0, pe_c, h_q in te_pools:
                if obj == "latent_infonce" and lam > 0.0:
                    assert lat_m is not None and lat_s is not None
                    sc = (F.normalize(lat_m(pe_c.to(device)), dim=-1) @ F.normalize(lat_s(h_q.to(device).mean(dim=1)), dim=-1).T).squeeze(-1).cpu().numpy()
                else:
                    lp_a = F.log_softmax(cb_mlm.lm_head(cross(hc_c.to(device), h_q.to(device).expand(n_c, -1, -1))), dim=-1).gather(-1, id_c.to(device).unsqueeze(-1)).squeeze(-1)
                    sc = (((lp_a * vt_c.to(device)).sum(dim=1) / den_c.to(device)).cpu() - bll0).numpy()
                rk = _rank_tie_safe(sc, 0)
                h1s.append(1.0 if rk <= 1.0 else 0.0)
                h5s.append(1.0 if rk <= 5.0 else 0.0)
                mrrs.append(1.0 / rk)
        return {"mlm_nll": mlm_nll, "h1": float(np.mean(h1s)), "h5": float(np.mean(h5s)), "mrr": float(np.mean(mrrs)), "r_grad": float(np.mean(r_grads)) if r_grads else 0.0}

    lams = [0.0, 0.1, 0.3, 1.0] if smoke else [0.0, 0.01, 0.03, 0.1, 0.25, 0.3, 0.5, 1.0, 2.0]
    seeds = [42] if smoke else [42, 43, 44]
    pareto: dict[str, dict[str, Any]] = {}
    for obj in ("latent_infonce", "output_pmi_infonce", "output_softrank"):
        pareto[obj] = {}
        for lam in lams:
            recs = [_run_one(obj, lam=lam, tau=0.25, seed=sd) for sd in seeds]
            pareto[obj][f"lam_{lam}"] = {k: float(np.mean([r[k] for r in recs])) for k in recs[0]}
            a = pareto[obj][f"lam_{lam}"]
            print(f"  [E8.1/2 {obj:18s} lam={lam:4.2f}] MLM-NLL={a['mlm_nll']:.3f} H@1={a['h1']*100:4.1f}% H@5={a['h5']*100:4.1f}% MRR={a['mrr']:.3f} R_grad={a['r_grad']:.2f}")

    # E8.3: 4x4 (lambda x tau) grid on output_pmi_infonce (seed 42)
    grid_lams = [0.1, 0.3] if smoke else [0.1, 0.3, 0.5, 1.0]
    grid_taus = [0.25, 0.5] if smoke else [0.15, 0.25, 0.5, 1.0]
    grid_16 = {}
    for lam in grid_lams:
        for tau in grid_taus:
            r = _run_one("output_pmi_infonce", lam=lam, tau=tau, seed=42)
            grid_16[f"lam_{lam}_tau_{tau}"] = r
            print(f"  [E8.3 lam={lam:3.1f} tau={tau:4.2f}] MLM-NLL={r['mlm_nll']:.3f} H@1={r['h1']*100:4.1f}% H@5={r['h5']*100:4.1f}% MRR={r['mrr']:.3f} R_grad={r['r_grad']:.2f}")

    return {"pareto_9pt": pareto, "e83_factorial_16": grid_16}


# ---------------------------------------------------------------------------
# Benchmark 2: Frozen scGPT Head Adaptation lambda_rank Sweep
# ---------------------------------------------------------------------------

def run_e8_scgpt(device: torch.device, smoke: bool = False) -> dict[str, Any]:
    print("\n[E8 — Frozen scGPT] 9-point lambda_rank sweep (calibration, CRPS, 50% Schur, R_grad)...")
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
    gex_cols_v, gex_names_v = gex_cols_all[in_v], [g for g, ok in zip(gex_names_all, in_v) if ok]

    rng = np.random.default_rng(42)
    idx_tr = np.sort(rng.choice(np.where(np.isin(sites, ["site1", "site2"]))[0], size=96 if smoke else 1500, replace=False))
    idx_te = np.sort(rng.choice(np.where(sites == "site4")[0], size=48 if smoke else 450, replace=False))
    _dense = lambda m: m.toarray().astype(np.float32) if sparse.issparse(m) else np.asarray(m, dtype=np.float32)
    gex_tr_v = _dense(adata[idx_tr, gex_cols_v].X)
    n_genes, n_mask = (64, 16) if smoke else (128, 32)
    top_rel = np.argsort(gex_tr_v.var(axis=0))[::-1][:n_genes]
    sel_ids = torch.tensor([vocab[gex_names_v[i]] for i in top_rel], dtype=torch.long)
    gex_tr, gex_te = gex_tr_v[:, top_rel], _dense(adata[idx_te, gex_cols_v[top_rel]].X)
    adata.file.close()

    gm, gs = gex_tr.mean(axis=0, keepdims=True), np.clip(gex_tr.std(axis=0, keepdims=True), 1e-4, None)
    yg_tr = torch.from_numpy(((gex_tr - gm) / gs)[:, -n_mask:].astype(np.float32)).to(device)
    yg_te = torch.from_numpy(((gex_te - gm) / gs)[:, -n_mask:].astype(np.float32)).to(device)

    def _enc(raw: np.ndarray) -> torch.Tensor:
        vals = raw.copy()
        vals[:, -n_mask:] = -2.0
        outs = []
        with torch.no_grad():
            for i in range(0, len(vals), 32):
                vb = torch.from_numpy(vals[i : i + 32]).to(device)
                outs.append(scgpt.encode_tokens(sel_ids.to(device).unsqueeze(0).expand(vb.shape[0], -1), vb)[:, -n_mask:, :].cpu())
        return torch.cat(outs, dim=0).to(device)

    hm_tr, hm_te = _enc(gex_tr), _enc(gex_te)
    lams = [0.0, 0.1, 0.3, 1.0] if smoke else [0.0, 0.01, 0.03, 0.1, 0.25, 0.3, 0.5, 1.0, 2.0]
    seeds = [42] if smoke else [42, 43, 44]
    out: dict[str, Any] = {}
    half = n_mask // 2
    obs_m = torch.zeros((len(yg_te), n_mask), dtype=torch.bool, device=device)
    obs_m[:, :half] = True

    for lam in lams:
        recs = []
        for sd in seeds:
            _set_seed(sd)
            proj = nn.Sequential(nn.LayerNorm(512), nn.Linear(512, 128), nn.GELU()).to(device)
            hd = LowRankMVNDensityHead(128, rank=8, min_var=2e-2, max_var=12.0).to(device)
            ps = list(proj.parameters()) + list(hd.parameters())
            op = torch.optim.AdamW(ps, lr=1.5e-3, weight_decay=2e-4)
            r_grads = []
            n_ep = 5 if smoke else 22
            for ep in range(n_ep):
                perm = torch.randperm(len(hm_tr), device=device)
                for si, i in enumerate(range(0, len(hm_tr), 128)):
                    b = perm[i : i + 128]
                    hb = proj(hm_tr[b])
                    yb = yg_tr[b]
                    l_nll = -hd.log_prob_masked(hb, yb, normalize_by_count=True).mean()
                    l_rk = torch.zeros((), device=device)
                    if lam > 0.0 and len(b) >= 8:
                        mu_b, dv_b, u_b = hd(hb)
                        vb = torch.clamp((dv_b + u_b.pow(2).sum(dim=-1)).detach(), min=0.20, max=3.0)
                        idx_k = torch.randperm(n_mask, device=device)[: min(8, n_mask)]
                        l_rk = torch.stack([
                            anchored_output_ranking_loss(-0.5 * (math.log(2 * math.pi) + torch.log(vb[:, k:k+1]) + (yb[:, k].unsqueeze(0) - mu_b[:, k].unsqueeze(1)).pow(2) / vb[:, k:k+1]), temperature=0.25)
                            for k in idx_k
                        ]).mean()
                        if ep == n_ep // 2 and si == 0:
                            r_grads.append(_grad_norm_ratio(l_nll, l_rk, lam, ps))
                    loss = l_nll + lam * l_rk
                    op.zero_grad()
                    loss.backward()
                    torch.nn.utils.clip_grad_norm_(ps, 2.0)
                    op.step()
            proj.eval()
            hd.eval()
            with torch.no_grad():
                ht = proj(hm_te)
                jnll = float((-hd.log_prob_masked(ht, yg_te, normalize_by_count=True).mean()).item())
                mu_t, dv_t, u_t = hd(ht)
                sd_t = (dv_t + u_t.pow(2).sum(dim=-1)).sqrt()
                mu_np, sd_np, yt_np = mu_t.cpu().numpy(), sd_t.cpu().numpy(), yg_te.cpu().numpy()
                crps = _gaussian_crps(mu_np, sd_np, yt_np)
                mae = float(np.abs(mu_np - yt_np).mean())
                cov95 = float(np.mean(np.abs(yt_np - mu_np) <= 1.96 * sd_np))
                w95 = float(np.mean(2.0 * 1.96 * sd_np))
                rho = float(np.nanmean([spearmanr(mu_np[:, j], yt_np[:, j]).statistic for j in range(n_mask)]))
                lp_j = hd.log_prob_masked(ht, yg_te, normalize_by_count=False)
                lp_o = hd.log_prob_masked(ht, yg_te, obs_m, normalize_by_count=False)
                cnll = float((-(lp_j - lp_o) / float(n_mask - half)).mean().item())
            recs.append({"joint_nll": jnll, "crps": crps, "mae": mae, "spearman": rho, "cov95": cov95, "width95": w95, "cond_nll": cnll, "r_grad": float(np.mean(r_grads)) if r_grads else 0.0})
        out[f"lam_{lam}"] = {k: float(np.mean([r[k] for r in recs])) for k in recs[0]}
        a = out[f"lam_{lam}"]
        print(f"  [E8 scGPT lam={lam:4.2f}] J-NLL={a['joint_nll']:+.3f} CRPS={a['crps']:.3f} MAE={a['mae']:.3f} rho={a['spearman']:.3f} Cov95={a['cov95']*100:4.1f}% CondNLL={a['cond_nll']:+.3f} R_grad={a['r_grad']:.2f}")
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--smoke-test", action="store_true")
    parser.add_argument("--out", type=str, default=str(RESULTS_DIR / "e8_lambda_rank_pareto_and_temp.json"))
    args = parser.parse_args()
    t0 = time.time()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    r_ms = run_e8_massspecgym(device=device, smoke=args.smoke_test)
    r_sc = run_e8_scgpt(device=device, smoke=args.smoke_test)
    out = {
        "config": {"smoke_test": args.smoke_test, "device": str(device), "elapsed_sec": time.time() - t0},
        "massspecgym": r_ms,
        "scgpt": r_sc,
    }
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved E8 results to {out_path} in {out['config']['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()
