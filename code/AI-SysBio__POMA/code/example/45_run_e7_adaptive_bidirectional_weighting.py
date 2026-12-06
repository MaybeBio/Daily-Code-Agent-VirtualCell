#!/usr/bin/env python3
"""E7 (E7.1-E7.5): Directional Reliability & Adaptive Bidirectional Likelihood Weighting.

Evaluates directional reliability, generalized covariance-aware optimal mixing:
    alpha* = clip_{[0,1]}((nu_Y^2 - c_XY) / (nu_X^2 + nu_Y^2 - 2 c_XY)),
query-adaptive weighting, asymmetric modality degradation, training-vs-inference mixing, and
uncertainty-aware learned gating on BOTH pretrained model pairs:
  1. `ChemBERTa-77M-MLM` <-> `MaskedPeakMSTransformer` (`MassSpecGym`, 120 unique-molecule test pools,
     40 validation pools)
  2. `scGPT` <-> `ESM-2` (`OpenProblems` BMMC CITE-seq, unseen Site 4 `N=256` cells + Site 3 val,
     including the revised 100%-masked symmetric reverse protocol and within-cell-type retrieval)

Crucially, directional score variances (nu_X^2, nu_Y^2) and error covariance (c_XY) are estimated
strictly from repeated random masks (R=5 independent masks per query), NEVER from across-candidate
biological variance.
"""

from __future__ import annotations

import argparse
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
from sklearn.linear_model import LogisticRegression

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
from poma.models.spectral_heads import CoupledTobitSpectralHead, SpectralContextualEncoder


def _set_seed(seed: int) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def _zscore_1d(a: np.ndarray) -> np.ndarray:
    return (a - float(np.mean(a))) / max(float(np.std(a)), 1e-4)


def _zscore_rows(m: np.ndarray) -> np.ndarray:
    return (m - m.mean(axis=1, keepdims=True)) / np.clip(m.std(axis=1, keepdims=True), 1e-4, None)


def _rank_tie_safe(scores: np.ndarray, true_idx: int = 0) -> float:
    gt = scores[true_idx]
    return float(np.sum(scores > gt) + 0.5 * (np.sum(scores == gt) - 1) + 1.0)


def _cov_aware_alpha(nu_x2: float, nu_y2: float, c_xy: float) -> float:
    denom = nu_x2 + nu_y2 - 2.0 * c_xy
    if denom <= 1e-8:
        return 0.5
    return float(np.clip((nu_y2 - c_xy) / denom, 0.0, 1.0))


def _inv_var_alpha(nu_x2: float, nu_y2: float) -> float:
    denom = nu_x2 + nu_y2
    if denom <= 1e-8:
        return 0.5
    return float(np.clip(nu_y2 / denom, 0.0, 1.0))


def _paired_ci95(diffs: np.ndarray) -> dict[str, float]:
    n = len(diffs)
    m = float(np.mean(diffs))
    se = float(np.std(diffs, ddof=1) / math.sqrt(max(n, 1))) if n > 1 else 0.0
    return {"mean": m, "se": se, "ci95_low": m - 1.96 * se, "ci95_high": m + 1.96 * se}


# ---------------------------------------------------------------------------
# Pair 1: ChemBERTa-77M-MLM <-> MaskedPeakMSTransformer on MassSpecGym
# ---------------------------------------------------------------------------

def run_e7_massspecgym(device: torch.device, smoke: bool = False) -> dict[str, Any]:
    from rdkit import Chem, DataStructs, RDLogger
    from rdkit.Chem import AllChem
    from transformers import AutoModelForMaskedLM, AutoTokenizer

    RDLogger.DisableLog("rdApp.*")
    print("\n[E7 — Pair 1] ChemBERTa-77M-MLM <-> MS/MS Transformer (E7.1-E7.5)...")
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

    def _fp(s: str) -> Any:
        m = Chem.MolFromSmiles(s)
        return AllChem.GetMorganFingerprintAsBitVect(m, 2, 1024) if m is not None else None

    def _tan(fp1: Any, fp2: Any) -> float:
        return float(DataStructs.TanimotoSimilarity(fp1, fp2)) if (fp1 is not None and fp2 is not None) else 0.0

    n_tr = 120 if smoke else 2400
    n_va = 8 if smoke else 40
    n_te = 12 if smoke else 120
    tr_df = df_m[df_m["fold"] == "train"].drop_duplicates(subset=["smiles"]).head(n_tr).reset_index(drop=True)
    va_df = df_m[df_m["fold"] == "val"]
    va_df = va_df[va_df["smiles"].isin(cand_map)].drop_duplicates(subset=["smiles"]).head(n_va).reset_index(drop=True)
    te_df = df_m[df_m["fold"] == "test"]
    te_df = te_df[te_df["smiles"].isin(cand_map)].drop_duplicates(subset=["smiles"]).head(n_te).reset_index(drop=True)

    y_tr = torch.from_numpy(np.stack([_bin_ms(r.mzs, r.intensities, float(r.precursor_mz)) for r in tr_df.itertuples()], axis=0))
    tr_smi = tr_df["smiles"].astype(str).tolist()

    # Pretrain frozen MS/MS Transformer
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

    cb_id = "DeepChem/ChemBERTa-77M-MLM"
    tok_cb = AutoTokenizer.from_pretrained(cb_id)
    cb_mlm = AutoModelForMaskedLM.from_pretrained(cb_id).to(device).eval()
    for p in cb_mlm.parameters():
        p.requires_grad_(False)
    cb_dim = int(cb_mlm.config.hidden_size)
    mask_tid = int(tok_cb.mask_token_id)

    tok_tr = tok_cb(tr_smi, padding=True, truncation=True, max_length=72, return_tensors="pt")
    with torch.no_grad():
        h_ms_tr = torch.cat([ms_fm.encode_tokens(y_tr[i : i + 128].to(device)).view(-1, 16, 4, 192).mean(dim=2).cpu() for i in range(0, len(y_tr), 128)], dim=0)
        _set_seed(101)
        ids_all, am_all = tok_tr["input_ids"], tok_tr["attention_mask"]
        m_mask_tr = (torch.rand_like(ids_all.float()) < 0.15) & (am_all == 1) & (ids_all != tok_cb.cls_token_id) & (ids_all != tok_cb.sep_token_id)
        m_mask_tr[:, 1] = True
        ids_m_tr = ids_all.masked_fill(m_mask_tr, mask_tid)
        hc_l, hm_l, bll_l, pool_l = [], [], [], []
        for i in range(0, len(ids_all), 128):
            ib, imb, ab = ids_all[i : i + 128].to(device), ids_m_tr[i : i + 128].to(device), am_all[i : i + 128].to(device)
            hc = cb_mlm(input_ids=ib, attention_mask=ab, output_hidden_states=True).hidden_states[-1]
            hm = cb_mlm(input_ids=imb, attention_mask=ab, output_hidden_states=True).hidden_states[-1]
            lp = F.log_softmax(cb_mlm.lm_head(hc), dim=-1).gather(-1, ib.unsqueeze(-1)).squeeze(-1)
            vt = ab.float()
            vt[:, 0] = 0.0
            hc_l.append(hc.cpu())
            hm_l.append(hm.cpu())
            bll_l.append(((lp * vt).sum(dim=1) / torch.clamp(vt.sum(dim=1), min=1.0)).cpu())
            pool_l.append(((hc * ab.unsqueeze(-1).float()).sum(dim=1) / torch.clamp(ab.sum(dim=1, keepdim=True).float(), min=1.0)).cpu())
        h_clean_tr, h_masked_tr, base_ll_tr, pool_emb_tr = torch.cat(hc_l), torch.cat(hm_l), torch.cat(bll_l), torch.cat(pool_l)

    # Helper: jointly train discrete cross-attention + continuous Coupled Tobit with training weight alpha_train
    def _train_pair(seed: int, alpha_train: float = 0.5) -> tuple[LogiCAPOMACrossModalBlock, SpectralContextualEncoder, CoupledTobitSpectralHead]:
        _set_seed(seed)
        cross = LogiCAPOMACrossModalBlock(query_dim=cb_dim, ctx_dim=192, hidden_dim=128, num_heads=4, dropout=0.10).to(device)
        sp_enc = SpectralContextualEncoder(bio_dim=cb_dim, num_channels=512, cond_dim=0, hidden_dim=64, num_band_queries=32).to(device)
        sp_enc.bio_std.fit_tensor(pool_emb_tr.to(device), freeze=True)
        hd_tobit = CoupledTobitSpectralHead(hidden_dim=64, rank=12, min_var=1e-2, max_var=4.0).to(device)
        ps = list(cross.parameters()) + list(sp_enc.parameters()) + list(hd_tobit.parameters())
        op = torch.optim.AdamW(ps, lr=2.0e-3, weight_decay=2e-4)
        n_ep = 4 if smoke else 10
        m_sub = 8 if smoke else 12
        for _ in range(n_ep):
            cross.train()
            sp_enc.train()
            hd_tobit.train()
            perm = torch.randperm(len(tr_smi))
            for i in range(0, len(tr_smi), 64):
                b = perm[i : i + 64]
                hb_ms = h_ms_tr[b].to(device)
                yb = y_tr[b].to(device)
                loss_disc = F.cross_entropy(cb_mlm.lm_head(cross(h_masked_tr[b].to(device), hb_ms))[m_mask_tr[b].to(device)], ids_all[b].to(device)[m_mask_tr[b].to(device)])
                hs_b = sp_enc(pool_emb_tr[b].to(device))
                loss_cont = -hd_tobit.log_prob_masked(hs_b, yb, normalize_by_count=True).mean()
                loss = loss_disc + loss_cont

                if len(b) >= m_sub:
                    # Directional contrastive losses weighted by alpha_train (X=disc, Y=cont)
                    if alpha_train > 0.0:
                        hc_s = h_clean_tr[b[:m_sub]].to(device)
                        id_s = ids_all[b[:m_sub]].to(device)
                        vt_s = am_all[b[:m_sub]].float().to(device)
                        vt_s[:, 0] = 0.0
                        den_s = torch.clamp(vt_s.sum(dim=1), min=1.0)
                        bll_s = base_ll_tr[b[:m_sub]].to(device)
                        ms_s = hb_ms[:m_sub]
                        lp_r = F.log_softmax(cb_mlm.lm_head(cross(
                            hc_s.unsqueeze(1).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, hc_s.shape[1], hc_s.shape[2]),
                            ms_s.unsqueeze(0).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, ms_s.shape[1], ms_s.shape[2]),
                        )), dim=-1).gather(-1, id_s.unsqueeze(1).expand(m_sub, m_sub, -1).reshape(m_sub * m_sub, id_s.shape[1]).unsqueeze(-1)).squeeze(-1)
                        pmi_x = ((lp_r * vt_s.unsqueeze(1).expand(m_sub, m_sub, -1).reshape(m_sub * m_sub, vt_s.shape[1])).sum(dim=1) / den_s.unsqueeze(1).expand(m_sub, m_sub).reshape(m_sub * m_sub)).view(m_sub, m_sub) - bll_s.unsqueeze(1)
                        lbl = torch.arange(m_sub, device=device)
                        loss = loss + 0.3 * alpha_train * 0.5 * (F.cross_entropy(pmi_x / 0.25, lbl) + F.cross_entropy(pmi_x.T / 0.25, lbl))
                    if alpha_train < 1.0:
                        hm_c = hs_b[:m_sub]
                        ym_c = yb[:m_sub]
                        lp_y = hd_tobit.log_prob_masked(
                            hm_c.unsqueeze(0).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, 512, 64),
                            ym_c.unsqueeze(1).expand(m_sub, m_sub, -1).reshape(m_sub * m_sub, 512),
                            normalize_by_count=True,
                        ).view(m_sub, m_sub)
                        pmi_y = lp_y - lp_y.mean(dim=1, keepdim=True)
                        lbl = torch.arange(m_sub, device=device)
                        loss = loss + 0.3 * (1.0 - alpha_train) * 0.5 * (F.cross_entropy(pmi_y / 0.25, lbl) + F.cross_entropy(pmi_y.T / 0.25, lbl))

                op.zero_grad()
                loss.backward()
                torch.nn.utils.clip_grad_norm_(ps, 2.0)
                op.step()
        cross.eval()
        sp_enc.eval()
        hd_tobit.eval()
        return cross, sp_enc, hd_tobit

    # Pre-encode candidate pools (val & test)
    with torch.no_grad():
        def _prep_pools(df_p: pd.DataFrame) -> list[dict[str, Any]]:
            out = []
            for row in df_p.itertuples():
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
                y_q = _bin_ms(row.mzs, row.intensities, float(row.precursor_mz))
                out.append(
                    {
                        "gt_fp": _fp(gt_s),
                        "cand_fps": [_fp(c) for c in cands],
                        "n_c": len(cands),
                        "ids_c": ids_c.cpu(),
                        "vt": vt.cpu(),
                        "den": den.cpu(),
                        "hc": hc.cpu(),
                        "b_ll0": b_ll0.cpu(),
                        "p_emb": p_emb.cpu(),
                        "y_q": y_q,
                    }
                )
            return out

        va_pools = _prep_pools(va_df)
        te_pools = _prep_pools(te_df)

    # Train primary bidirectional pair (alpha_train=0.5, seed=42) for E7.1, E7.2, E7.3, E7.5
    cross0, sp_enc0, hd_tobit0 = _train_pair(seed=42, alpha_train=0.5)

    @torch.no_grad()
    def _extract_scores_and_mask_variability(
        cross_m: LogiCAPOMACrossModalBlock,
        sp_m: SpectralContextualEncoder,
        hd_m: CoupledTobitSpectralHead,
        pools: list[dict[str, Any]],
        peak_drop_p: float = 0.0,
        peak_noise_std: float = 0.0,
        n_rep_masks: int = 5,
    ) -> list[dict[str, Any]]:
        """Compute directional PMI scores (S_X, S_Y) AND repeated-mask score variances (nu_X^2, nu_Y^2, c_XY)."""
        rng_deg = np.random.default_rng(1234)
        out = []
        for p in pools:
            y_deg = p["y_q"].copy()
            if peak_drop_p > 0.0:
                nz = np.where(y_deg > 1e-5)[0]
                if len(nz) > 0:
                    drop = rng_deg.uniform(0.0, 1.0, size=len(nz)) < peak_drop_p
                    y_deg[nz[drop]] = 0.0
            if peak_noise_std > 0.0:
                nz = y_deg > 1e-5
                y_deg[nz] = np.clip(y_deg[nz] + rng_deg.normal(0.0, peak_noise_std, size=int(nz.sum())), 0.0, None)

            y_t = torch.from_numpy(y_deg).unsqueeze(0).to(device)
            h_q = ms_fm.encode_tokens(y_t).view(1, 16, 4, 192).mean(dim=2)
            hc_d, id_d, vt_d, den_d = p["hc"].to(device), p["ids_c"].to(device), p["vt"].to(device), p["den"].to(device)
            lp_al = F.log_softmax(cb_mlm.lm_head(cross_m(hc_d, h_q.expand(p["n_c"], -1, -1))), dim=-1).gather(-1, id_d.unsqueeze(-1)).squeeze(-1)
            sx = _zscore_1d((((lp_al * vt_d).sum(dim=1) / den_d).cpu() - p["b_ll0"]).numpy())

            hc_sp = sp_m(p["p_emb"].to(device))
            sy_raw = hd_m.log_prob_masked(hc_sp, y_t.expand(p["n_c"], -1), normalize_by_count=True).cpu().numpy()
            sy = _zscore_1d(sy_raw)

            # Estimate estimation-noise variance nu_X^2, nu_Y^2 and covariance c_XY via R repeated random masks!
            sx_reps, sy_reps = [], []
            for rep in range(n_rep_masks):
                # Random 20% token/bin subsample mask (estimation variability, NOT biological variance!)
                m_tok = (torch.rand_like(vt_d) > 0.20).float() * vt_d
                m_den = torch.clamp(m_tok.sum(dim=1), min=1.0)
                sx_r = _zscore_1d((((lp_al * m_tok).sum(dim=1) / m_den).cpu() - p["b_ll0"]).numpy())
                m_bin = (torch.rand((p["n_c"], 512), device=device) > 0.20)
                sy_r = _zscore_1d(hd_m.log_prob_masked(hc_sp, y_t.expand(p["n_c"], -1), m_bin, normalize_by_count=True).cpu().numpy())
                sx_reps.append(sx_r)
                sy_reps.append(sy_r)
            sx_arr = np.stack(sx_reps, axis=0)  # (R, C)
            sy_arr = np.stack(sy_reps, axis=0)  # (R, C)
            dx = sx_arr - sx_arr.mean(axis=0, keepdims=True)
            dy = sy_arr - sy_arr.mean(axis=0, keepdims=True)
            nu_x2 = float(np.mean(dx ** 2))
            nu_y2 = float(np.mean(dy ** 2))
            c_xy = float(np.mean(dx * dy))

            out.append(
                {
                    "sx": sx,
                    "sy": sy,
                    "nu_x2": nu_x2,
                    "nu_y2": nu_y2,
                    "c_xy": c_xy,
                    "n_peaks": int((y_deg > 1e-5).sum()),
                    "peak_energy": float(y_deg.sum()),
                    "gt_fp": p["gt_fp"],
                    "cand_fps": p["cand_fps"],
                }
            )
        return out

    def _eval_alpha_list(scored: list[dict[str, Any]], alphas: list[float]) -> dict[str, float]:
        h1, h5, h20, mrr, tan1 = [], [], [], [], []
        for item, a in zip(scored, alphas):
            sc = a * item["sx"] + (1.0 - a) * item["sy"]
            rk = _rank_tie_safe(sc, 0)
            h1.append(1.0 if rk <= 1.0 else 0.0)
            h5.append(1.0 if rk <= 5.0 else 0.0)
            h20.append(1.0 if rk <= 20.0 else 0.0)
            mrr.append(1.0 / rk)
            tan1.append(_tan(item["gt_fp"], item["cand_fps"][int(np.argmax(sc))]))
        return {
            "h1": float(np.mean(h1)),
            "h5": float(np.mean(h5)),
            "h20": float(np.mean(h20)),
            "mrr": float(np.mean(mrr)),
            "tan1": float(np.mean(tan1)),
            "mean_alpha": float(np.mean(alphas)),
        }

    va_scored = _extract_scores_and_mask_variability(cross0, sp_enc0, hd_tobit0, va_pools)
    te_scored = _extract_scores_and_mask_variability(cross0, sp_enc0, hd_tobit0, te_pools)

    # E7.1: Full 41-point alpha sweep
    alpha_grid = [round(0.025 * k, 4) for k in range(41)]
    sweep_41 = []
    best_va_mrr, alpha_val_star = -1.0, 0.5
    for a in alpha_grid:
        mv = _eval_alpha_list(va_scored, [a] * len(va_scored))
        mt = _eval_alpha_list(te_scored, [a] * len(te_scored))
        if mv["mrr"] > best_va_mrr:
            best_va_mrr, alpha_val_star = mv["mrr"], a
        sweep_41.append({"alpha": a, "test": mt, "val_mrr": mv["mrr"]})

    # E7.2 + E7.5: All 8 fixed vs. adaptive strategies + learned query gating
    t_adapt0 = time.time()
    g_nu_x2 = float(np.mean([x["nu_x2"] for x in va_scored]))
    g_nu_y2 = float(np.mean([x["nu_y2"] for x in va_scored]))
    g_c_xy = float(np.mean([x["c_xy"] for x in va_scored]))
    a_inv_var = _inv_var_alpha(g_nu_x2, g_nu_y2)
    a_cov_aware = _cov_aware_alpha(g_nu_x2, g_nu_y2, g_c_xy)

    # Validation-trained logistic score fusion on (S_X, S_Y)
    x_lr_va = np.concatenate([np.stack([it["sx"], it["sy"]], axis=1) for it in va_scored], axis=0)
    y_lr_va = np.concatenate([np.array([1] + [0] * (len(it["sx"]) - 1)) for it in va_scored], axis=0)
    lr_fus = LogisticRegression(C=1.0).fit(x_lr_va, y_lr_va)
    w_lr = lr_fus.coef_[0]
    a_lr_eff = float(np.clip(w_lr[0] / max(abs(w_lr[0]) + abs(w_lr[1]), 1e-6), 0.0, 1.0))

    # E7.5: Lightweight query-adaptive learned gating alpha_phi(q) = sigmoid(w^T f(q) + b) trained on val pools
    def _q_feats(it: dict[str, Any]) -> np.ndarray:
        return np.array([math.log(it["nu_x2"] + 1e-5), math.log(it["nu_y2"] + 1e-5), it["c_xy"], math.log1p(it["n_peaks"])], dtype=np.float32)

    qf_va = np.stack([_q_feats(it) for it in va_scored], axis=0)
    qf_m, qf_s = qf_va.mean(axis=0), np.clip(qf_va.std(axis=0), 1e-4, None)
    gate_net = nn.Linear(4, 1)
    op_g = torch.optim.Adam(gate_net.parameters(), lr=5e-2, weight_decay=1e-2)
    for _ in range(80):
        lg_sum = torch.zeros(())
        for it, f_v in zip(va_scored, (qf_va - qf_m) / qf_s):
            a_q = torch.sigmoid(gate_net(torch.from_numpy(f_v)))
            sc_q = a_q * torch.from_numpy(it["sx"]) + (1.0 - a_q) * torch.from_numpy(it["sy"])
            lg_sum = lg_sum + F.cross_entropy(sc_q.unsqueeze(0) / 0.25, torch.tensor([0]))
        op_g.zero_grad()
        (lg_sum / len(va_scored)).backward()
        op_g.step()

    def _pred_learned_alphas(scored: list[dict[str, Any]]) -> list[float]:
        with torch.no_grad():
            return [float(torch.sigmoid(gate_net(torch.from_numpy((_q_feats(it) - qf_m) / qf_s))).item()) for it in scored]

    q_adapt_alphas = [_cov_aware_alpha(it["nu_x2"], it["nu_y2"], it["c_xy"]) for it in te_scored]
    learned_gate_alphas = _pred_learned_alphas(te_scored)
    adapt_ms = 1000.0 * (time.time() - t_adapt0) / max(len(te_scored), 1)

    e72_strategies = {
        "discrete_only_a1": _eval_alpha_list(te_scored, [1.0] * len(te_scored)),
        "continuous_only_a0": _eval_alpha_list(te_scored, [0.0] * len(te_scored)),
        "uniform_a05": _eval_alpha_list(te_scored, [0.5] * len(te_scored)),
        "val_optimized_global": _eval_alpha_list(te_scored, [alpha_val_star] * len(te_scored)),
        "inverse_variance": _eval_alpha_list(te_scored, [a_inv_var] * len(te_scored)),
        "covariance_aware": _eval_alpha_list(te_scored, [a_cov_aware] * len(te_scored)),
        "query_adaptive_cov": _eval_alpha_list(te_scored, q_adapt_alphas),
        "learned_logistic_fusion": _eval_alpha_list(te_scored, [a_lr_eff] * len(te_scored)),
        "e75_learned_query_gate": _eval_alpha_list(te_scored, learned_gate_alphas),
    }
    print(f"  [E7.1/E7.2 MassSpecGym] val_alpha*={alpha_val_star:.3f} inv_var={a_inv_var:.3f} cov_aware={a_cov_aware:.3f} (nu_x2={g_nu_x2:.4f}, nu_y2={g_nu_y2:.4f}, c_xy={g_c_xy:+.4f})")
    for k, v in e72_strategies.items():
        print(f"    {k:26s}: H@1={v['h1']*100:5.1f}% H@5={v['h5']*100:5.1f}% MRR={v['mrr']:.3f} Tan@1={v['tan1']:.3f} (alpha={v['mean_alpha']:.3f})")

    # E7.3: Asymmetric Modality Degradation (Peak Dropout & Intensity Noise at 0%, 10%, 25%, 50%, 75%)
    e73_deg: dict[str, Any] = {"peak_dropout": {}, "peak_noise": {}}
    deg_levels = [0.0, 0.25, 0.75] if smoke else [0.0, 0.10, 0.25, 0.50, 0.75]
    for mode_d in ("peak_dropout", "peak_noise"):
        for lv in deg_levels:
            sc_d = _extract_scores_and_mask_variability(
                cross0, sp_enc0, hd_tobit0, te_pools,
                peak_drop_p=lv if mode_d == "peak_dropout" else 0.0,
                peak_noise_std=lv if mode_d == "peak_noise" else 0.0,
            )
            e73_deg[mode_d][f"lvl_{int(lv*100):02d}"] = {
                "uniform_a05": _eval_alpha_list(sc_d, [0.5] * len(sc_d)),
                "clean_val_alpha": _eval_alpha_list(sc_d, [alpha_val_star] * len(sc_d)),
                "inverse_variance": _eval_alpha_list(sc_d, [_inv_var_alpha(float(np.mean([x["nu_x2"] for x in sc_d])), float(np.mean([x["nu_y2"] for x in sc_d])))] * len(sc_d)),
                "query_adaptive": _eval_alpha_list(sc_d, [_cov_aware_alpha(x["nu_x2"], x["nu_y2"], x["c_xy"]) for x in sc_d]),
                "learned_gate": _eval_alpha_list(sc_d, _pred_learned_alphas(sc_d)),
            }

    # E7.4: Training-time vs. Inference-time mixing matrix (3 seeds)
    e74_seeds = [42] if smoke else [42, 43, 44]
    a_train_grid = [0.0, 0.5, 1.0] if smoke else [0.0, 0.25, 0.5, 0.75, 1.0]
    e74_mat: dict[str, Any] = {}
    for at in a_train_grid:
        seed_rows = []
        for sd in e74_seeds:
            cm, sm, hm = _train_pair(seed=sd, alpha_train=at)
            sc_te = _extract_scores_and_mask_variability(cm, sm, hm, te_pools, n_rep_masks=2)
            row_d = {}
            for ai in (0.0, 0.25, 0.5, 0.75, 1.0):
                row_d[f"infer_{int(ai*100):03d}"] = _eval_alpha_list(sc_te, [ai] * len(sc_te))
            seed_rows.append(row_d)
        e74_mat[f"train_{int(at*100):03d}"] = {
            ik: {
                m: float(np.mean([r[ik][m] for r in seed_rows]))
                for m in ("h1", "h5", "mrr", "tan1")
            }
            for ik in seed_rows[0]
        }

    return {
        "e71_sweep_41": sweep_41,
        "e72_strategies": e72_strategies,
        "reliability_stats": {"nu_x2": g_nu_x2, "nu_y2": g_nu_y2, "c_xy": g_c_xy, "adapt_overhead_ms": adapt_ms},
        "e73_asymmetric_degradation": e73_deg,
        "e74_train_vs_infer_matrix": e74_mat,
    }


# ---------------------------------------------------------------------------
# Pair 2: scGPT <-> ESM-2 on BMMC CITE-seq (incl. Within-Cell-Type & Degradation)
# ---------------------------------------------------------------------------

def run_e7_citeseq(device: torch.device, smoke: bool = False) -> dict[str, Any]:
    print("\n[E7 — Pair 2] Pretrained scGPT <-> ESM-2 on unseen Site 4 BMMC CITE-seq...")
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
    cell_types = adata.obs["cell_type"].astype(str).to_numpy() if "cell_type" in adata.obs.columns else np.array(["all"] * len(sites))
    ftypes = adata.var["feature_types"].astype(str).to_numpy()
    gex_cols_all = np.where(ftypes == "GEX")[0]
    adt_cols = np.where(ftypes == "ADT")[0]
    gex_names_all = adata.var_names[gex_cols_all].astype(str).tolist()
    adt_names = adata.var_names[adt_cols].astype(str).tolist()
    in_v = np.array([g in vocab for g in gex_names_all], dtype=bool)
    gex_cols_v = gex_cols_all[in_v]
    gex_names_v = [g for g, ok in zip(gex_names_all, in_v) if ok]

    rng = np.random.default_rng(42)
    n_tr = 96 if smoke else 1500
    n_va = 48 if smoke else 256
    n_te = 48 if smoke else 256
    idx_tr = np.sort(rng.choice(np.where(np.isin(sites, ["site1", "site2"]))[0], size=n_tr, replace=False))
    idx_va = np.sort(rng.choice(np.where(sites == "site3")[0], size=n_va, replace=False))
    idx_te = np.sort(rng.choice(np.where(sites == "site4")[0], size=n_te, replace=False))
    ct_te = cell_types[idx_te]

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

    esm_dev = torch.load(EMBEDDINGS_DIR / "multiomics" / f"bmmc_adt_{len(adt_names)}_esm2.pt", map_location="cpu", weights_only=False)["emb"].float().to(device)

    def _enc_scgpt_pool(raw_mat: np.ndarray) -> torch.Tensor:
        outs = []
        gids_d = sel_ids.to(device)
        with torch.no_grad():
            for i in range(0, len(raw_mat), 32):
                vb = torch.from_numpy(raw_mat[i : i + 32]).to(device)
                h = scgpt.encode_tokens(gids_d.unsqueeze(0).expand(vb.shape[0], -1), vb)
                outs.append(h.view(h.shape[0], 16, n_genes // 16, 512).mean(dim=2).cpu())
        return torch.cat(outs, dim=0)

    ctx_rna_tr = _enc_scgpt_pool(gex_tr)
    ctx_rna_va = _enc_scgpt_pool(gex_va)
    ctx_rna_te = _enc_scgpt_pool(gex_te)

    # Forward (X): ADT | scGPT
    _set_seed(42)
    pq_f = nn.Sequential(nn.LayerNorm(320), nn.Linear(320, 128), nn.GELU()).to(device)
    ca_f = LogiCAPOMACrossModalBlock(query_dim=128, ctx_dim=512, hidden_dim=128, num_heads=4, dropout=0.10).to(device)
    with torch.no_grad():
        ca_f.gate.fill_(0.25)
    hd_f = LowRankMVNDensityHead(128, rank=12, min_var=2e-2, max_var=12.0).to(device)
    ps_f = list(pq_f.parameters()) + list(ca_f.parameters()) + list(hd_f.parameters())
    op_f = torch.optim.AdamW(ps_f, lr=1.5e-3, weight_decay=2e-4)
    for _ in range(5 if smoke else 22):
        perm = torch.randperm(len(ctx_rna_tr))
        for i in range(0, len(ctx_rna_tr), 128):
            b = perm[i : i + 128]
            q = pq_f(esm_dev).unsqueeze(0).expand(len(b), -1, -1)
            loss = -hd_f.log_prob_masked(ca_f(q, ctx_rna_tr[b].to(device)), za_tr[b].to(device), normalize_by_count=True).mean()
            op_f.zero_grad()
            loss.backward()
            op_f.step()
    pq_f.eval()
    ca_f.eval()
    hd_f.eval()

    # Reverse (Y): Revised 100%-masked scGPT gene-scaffold | balanced ESM-2 + ADT
    with torch.no_grad():
        h_scaf = scgpt.encode_tokens(sel_ids.to(device).unsqueeze(0), torch.full((1, n_genes), -2.0, device=device))

    _set_seed(42)
    id_p = nn.Sequential(nn.LayerNorm(320), nn.Linear(320, 128)).to(device)
    val_p = nn.Sequential(nn.Linear(1, 128), nn.GELU(), nn.Linear(128, 128)).to(device)
    norm_a = nn.LayerNorm(128).to(device)
    gq_r = nn.Sequential(nn.LayerNorm(512), nn.Linear(512, 128), nn.GELU()).to(device)
    ca_r = LogiCAPOMACrossModalBlock(query_dim=128, ctx_dim=128, hidden_dim=128, num_heads=4, dropout=0.10).to(device)
    with torch.no_grad():
        ca_r.gate.fill_(0.25)
    hd_r = LowRankMVNDensityHead(128, rank=12, min_var=2e-2, max_var=12.0).to(device)

    def _adt_ctx(za_b: torch.Tensor) -> torch.Tensor:
        tok = norm_a(id_p(esm_dev).unsqueeze(0) + val_p(za_b.unsqueeze(-1)))
        return tok[:, :128, :].view(za_b.shape[0], 16, 8, 128).mean(dim=2)

    ps_r = list(id_p.parameters()) + list(val_p.parameters()) + list(norm_a.parameters()) + list(gq_r.parameters()) + list(ca_r.parameters()) + list(hd_r.parameters())
    op_r = torch.optim.AdamW(ps_r, lr=1.5e-3, weight_decay=2e-4)
    for _ in range(5 if smoke else 22):
        perm = torch.randperm(len(zg_tr))
        for i in range(0, len(zg_tr), 128):
            b = perm[i : i + 128]
            q = gq_r(h_scaf).expand(len(b), -1, -1)
            loss = -hd_r.log_prob_masked(ca_r(q, _adt_ctx(za_tr[b].to(device))), zg_tr[b].to(device), normalize_by_count=True).mean()
            op_r.zero_grad()
            loss.backward()
            op_r.step()
    for m in (id_p, val_p, norm_a, gq_r, ca_r, hd_r):
        m.eval()

    @torch.no_grad()
    def _compute_cite_matrices(ctx_rna: torch.Tensor, zg: torch.Tensor, za: torch.Tensor, adt_drop: float = 0.0, adt_noise: float = 0.0) -> tuple[np.ndarray, np.ndarray, float, float, float]:
        n = len(zg)
        rng_d = np.random.default_rng(77)
        za_d = za.clone()
        adt_obs_mask = torch.ones_like(za_d, dtype=torch.bool)
        if adt_drop > 0.0:
            drop_m = torch.from_numpy(rng_d.uniform(0.0, 1.0, size=za_d.shape) < adt_drop)
            za_d[drop_m] = 0.0
            adt_obs_mask = ~drop_m
        if adt_noise > 0.0:
            za_d = za_d + torch.from_numpy(rng_d.normal(0.0, adt_noise, size=za_d.shape).astype(np.float32))

        za_dev = za_d.to(device)
        zg_dev = zg.to(device)
        obs_dev = adt_obs_mask.to(device)

        h_f = ca_f(pq_f(esm_dev).unsqueeze(0).expand(n, -1, -1), ctx_rna.to(device))
        h_r = ca_r(gq_r(h_scaf).expand(n, -1, -1), _adt_ctx(za_dev))

        sim_x = np.zeros((n, n), dtype=np.float32)
        sim_y = np.zeros((n, n), dtype=np.float32)
        for i in range(n):
            sim_x[i] = hd_f.log_prob_masked(h_f, za_dev[i].unsqueeze(0).expand(n, -1), obs_dev[i].unsqueeze(0).expand(n, -1), normalize_by_count=True).cpu().numpy()
            sim_y[i] = hd_r.log_prob_masked(h_r[i].unsqueeze(0).expand(n, -1, -1), zg_dev, normalize_by_count=True).cpu().numpy()
        sx = _zscore_rows(sim_x - sim_x.mean(axis=1, keepdims=True))
        sy = _zscore_rows(sim_y - sim_y.mean(axis=0, keepdims=True))

        # Repeated-mask estimation noise on a 32-cell subset for speed
        m_est = min(32, n)
        sx_rs, sy_rs = [], []
        for _ in range(4):
            ma = (torch.rand((m_est, za.shape[1]), device=device) > 0.25) & obs_dev[:m_est]
            mg = (torch.rand((m_est, zg.shape[1]), device=device) > 0.25)
            rx = np.zeros((m_est, m_est), dtype=np.float32)
            ry = np.zeros((m_est, m_est), dtype=np.float32)
            for i in range(m_est):
                rx[i] = hd_f.log_prob_masked(h_f[:m_est], za_dev[i].unsqueeze(0).expand(m_est, -1), ma[i].unsqueeze(0).expand(m_est, -1), normalize_by_count=True).cpu().numpy()
                ry[i] = hd_r.log_prob_masked(h_r[i].unsqueeze(0).expand(m_est, -1, -1), zg_dev[:m_est], mg, normalize_by_count=True).cpu().numpy()
            sx_rs.append(_zscore_rows(rx - rx.mean(axis=1, keepdims=True)))
            sy_rs.append(_zscore_rows(ry - ry.mean(axis=0, keepdims=True)))
        dx = np.stack(sx_rs) - np.mean(sx_rs, axis=0, keepdims=True)
        dy = np.stack(sy_rs) - np.mean(sy_rs, axis=0, keepdims=True)
        return sx, sy, float(np.mean(dx ** 2)), float(np.mean(dy ** 2)), float(np.mean(dx * dy))

    def _eval_cite_mat(sim: np.ndarray, cts: np.ndarray | None = None) -> dict[str, float]:
        n = sim.shape[0]
        fos, mrr, h20, within_fos = [], [], [], []
        for i in range(n):
            rk = _rank_tie_safe(sim[i], i)
            fos.append((rk - 1.0) / max(n - 1, 1))
            mrr.append(1.0 / rk)
            h20.append(1.0 if rk <= 20.0 else 0.0)
            if cts is not None:
                same = np.where(cts == cts[i])[0]
                if len(same) >= 5:
                    pos_i = int(np.where(same == i)[0][0])
                    rk_w = _rank_tie_safe(sim[i, same], pos_i)
                    within_fos.append((rk_w - 1.0) / max(len(same) - 1, 1))
        return {
            "foscttm": float(np.mean(fos)),
            "mrr": float(np.mean(mrr)),
            "hit20": float(np.mean(h20)),
            "within_celltype_foscttm": float(np.mean(within_fos)) if within_fos else float("nan"),
        }

    sx_va, sy_va, nux_v, nuy_v, cxy_v = _compute_cite_matrices(ctx_rna_va, zg_va, za_va)
    sx_te, sy_te, nux_t, nuy_t, cxy_t = _compute_cite_matrices(ctx_rna_te, zg_te, za_te)

    # E7.1: 41-point sweep
    alpha_grid = [round(0.025 * k, 4) for k in range(41)]
    sweep_41 = []
    best_va_fos, alpha_val_star = 1.0, 0.5
    for a in alpha_grid:
        mv = _eval_cite_mat(a * sx_va + (1.0 - a) * sy_va)
        mt = _eval_cite_mat(a * sx_te + (1.0 - a) * sy_te, cts=ct_te)
        if mv["foscttm"] < best_va_fos:
            best_va_fos, alpha_val_star = mv["foscttm"], a
        sweep_41.append({"alpha": a, "test": mt, "val_foscttm": mv["foscttm"]})

    a_inv = _inv_var_alpha(nux_v, nuy_v)
    a_cov = _cov_aware_alpha(nux_v, nuy_v, cxy_v)
    e72_cite = {
        "fwd_only_a1": _eval_cite_mat(sx_te, cts=ct_te),
        "rev_only_a0": _eval_cite_mat(sy_te, cts=ct_te),
        "uniform_a05": _eval_cite_mat(0.5 * sx_te + 0.5 * sy_te, cts=ct_te),
        "val_optimized_global": {**_eval_cite_mat(alpha_val_star * sx_te + (1.0 - alpha_val_star) * sy_te, cts=ct_te), "alpha": alpha_val_star},
        "inverse_variance": {**_eval_cite_mat(a_inv * sx_te + (1.0 - a_inv) * sy_te, cts=ct_te), "alpha": a_inv},
        "covariance_aware": {**_eval_cite_mat(a_cov * sx_te + (1.0 - a_cov) * sy_te, cts=ct_te), "alpha": a_cov},
    }
    print(f"  [E7.1/E7.2 CITE-seq] val_alpha*={alpha_val_star:.3f} inv_var={a_inv:.3f} cov_aware={a_cov:.3f}")
    for k, v in e72_cite.items():
        print(f"    {k:24s}: FOS={v['foscttm']:.4f} WithinCT-FOS={v['within_celltype_foscttm']:.4f} H@20={v['hit20']*100:5.1f}%")

    # E7.3: Asymmetric ADT Channel Dropout & Measurement Noise
    e73_cite: dict[str, Any] = {"adt_dropout": {}, "adt_noise": {}}
    deg_lvs = [0.0, 0.25, 0.75] if smoke else [0.0, 0.10, 0.25, 0.50, 0.75]
    for mode_d in ("adt_dropout", "adt_noise"):
        for lv in deg_lvs:
            sx_d, sy_d, nx, ny, cxy = _compute_cite_matrices(
                ctx_rna_te, zg_te, za_te,
                adt_drop=lv if mode_d == "adt_dropout" else 0.0,
                adt_noise=(lv * 2.0) if mode_d == "adt_noise" else 0.0,
            )
            a_iv_d = _inv_var_alpha(nx, ny)
            a_cv_d = _cov_aware_alpha(nx, ny, cxy)
            e73_cite[mode_d][f"lvl_{int(lv*100):02d}"] = {
                "uniform_a05": _eval_cite_mat(0.5 * sx_d + 0.5 * sy_d, cts=ct_te),
                "clean_val_alpha": _eval_cite_mat(alpha_val_star * sx_d + (1.0 - alpha_val_star) * sy_d, cts=ct_te),
                "inverse_variance": {**_eval_cite_mat(a_iv_d * sx_d + (1.0 - a_iv_d) * sy_d, cts=ct_te), "alpha": a_iv_d},
                "covariance_aware": {**_eval_cite_mat(a_cv_d * sx_d + (1.0 - a_cv_d) * sy_d, cts=ct_te), "alpha": a_cv_d},
            }

    return {
        "e71_sweep_41": sweep_41,
        "e72_strategies": e72_cite,
        "reliability_stats": {"nu_x2": nux_v, "nu_y2": nuy_v, "c_xy": cxy_v},
        "e73_asymmetric_degradation": e73_cite,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--smoke-test", action="store_true")
    parser.add_argument("--out", type=str, default=str(RESULTS_DIR / "e7_adaptive_bidirectional_weighting.json"))
    args = parser.parse_args()
    t0 = time.time()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    res_ms = run_e7_massspecgym(device=device, smoke=args.smoke_test)
    res_cite = run_e7_citeseq(device=device, smoke=args.smoke_test)
    out = {
        "config": {"smoke_test": args.smoke_test, "device": str(device), "elapsed_sec": time.time() - t0},
        "pair1_massspecgym": res_ms,
        "pair2_citeseq": res_cite,
    }
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved E7 results to {out_path} in {out['config']['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()
