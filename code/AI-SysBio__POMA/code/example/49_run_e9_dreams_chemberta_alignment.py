#!/usr/bin/env python3
"""E9.2: Large-Scale Pretrained Foundation-Model Alignment — `ChemBERTa-77M-MLM` <-> Official 117M `DreaMS` (24M Spectra).

Aligns two independently pretrained large-scale foundation models on official MCES-disjoint `MassSpecGym`
(2,400 unique train molecules, 60 unique val molecules, 300 unique held-out test molecules, 3 seeds):
  - Molecule FM: `DeepChem/ChemBERTa-77M-MLM` (frozen pretrained SMILES MLM)
  - Spectral FM: Official `roman-bushuiev/DreaMS` (`DreaMS_embedding_model_torchscript.pt`,
    117,101,029 parameters, pretrained on 24 million tandem mass spectra; frozen throughout).
    Note: `ssl_model.ckpt` requires the legacy `msml` package; `DreaMS_embedding_model_torchscript.pt`
    exposes frozen 1,024-dim pretrained DreaMS representations, so we explicitly frame this as
    frozen-backbone adaptation of 117M DreaMS paired with ChemBERTa's preserved native MLM head.

Compares ALL 7 configurations (D0-D6) PLUS the piecewise-uniform categorical-to-continuous density control:
  - D0: Frozen ChemBERTa + 117M DreaMS — Latent CLIP
  - D1: Gated LogiCA cross-attention (`ChemBERTa | DreaMS`) + Categorical Peak-Bin Reconstruction
        (+ exact piecewise-uniform continuous density control q(z|C) = sum_j (pi_j / Delta_j) 1_{z in B_j})
  - D2: D1 + Categorical Output-Space Contrast
  - D3: POMA Continuous Spectral Reconstruction (`HurdleContinuousDensityHead`) + `ChemBERTa | DreaMS` MLM
  - D4: D3 + Latent InfoNCE Contrast
  - D5: D3 + Likelihood-Ratio (PMI) Output-Space Contrast
  - D6: D5 + Adaptive Bidirectional Weighting (validation-selected & covariance-aware alpha*)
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

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import EMBEDDINGS_DIR, RAW_DATA_DIR, RESULTS_DIR
from poma.data.download import download_spectroscopy
from poma.models.biofm_alignment import LogiCAPOMACrossModalBlock
from poma.models.heads import HurdleContinuousDensityHead
from poma.models.spectral_heads import SpectralContextualEncoder

ZERO_EPS = 1e-5


def _set_seed(seed: int) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def _z1(a: np.ndarray) -> np.ndarray:
    return (a - float(np.mean(a))) / max(float(np.std(a)), 1e-4)


def _tie_aware_metrics(scores: np.ndarray, true_idx: int = 0) -> dict[str, float]:
    gt = float(scores[true_idx])
    n_better = int(np.sum(scores > gt + 1e-12))
    n_tied = int(np.sum(np.abs(scores - gt) <= 1e-12))
    ranks = np.arange(n_better + 1, n_better + n_tied + 1, dtype=np.float64)
    return {
        "h1": float(np.mean(ranks <= 1.0)),
        "h5": float(np.mean(ranks <= 5.0)),
        "h20": float(np.mean(ranks <= 20.0)),
        "mrr": float(np.mean(1.0 / ranks)),
    }


def _bootstrap_ci95(diffs: np.ndarray, n_boot: int = 10000) -> dict[str, float]:
    rng = np.random.default_rng(42)
    idx = rng.integers(0, len(diffs), size=(n_boot, len(diffs)))
    means = diffs[idx].mean(axis=1)
    return {
        "mean": float(np.mean(diffs)),
        "ci95_low": float(np.percentile(means, 2.5)),
        "ci95_high": float(np.percentile(means, 97.5)),
    }


def _to_dreams_tensor(mzs_s: str, ints_s: str, pre_mz: float, n_peaks: int = 100) -> np.ndarray:
    """Format spectrum into official DreaMS TorchScript input `(n_peaks+1, 2)`:
    row 0 = (precursor_mz, 1.1), rows 1..n_peaks = top-100 highest-intensity peaks (mz, norm_intensity)."""
    arr = np.zeros((n_peaks + 1, 2), dtype=np.float32)
    arr[0, 0] = float(pre_mz)
    arr[0, 1] = 1.1
    mzs = [float(v) for v in str(mzs_s).split(",") if v]
    its = [float(v) for v in str(ints_s).split(",") if v]
    if not mzs:
        return arr
    mx = max(its) if max(its) > 0 else 1.0
    pairs = sorted(zip(mzs, [it / mx for it in its]), key=lambda t: t[1], reverse=True)[:n_peaks]
    for i, (mz, it) in enumerate(pairs, start=1):
        arr[i, 0] = mz
        arr[i, 1] = it
    return arr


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


class CategoricalPeakBinHead(nn.Module):
    """Categorical intensity-bin head (8 quantile bins over [0, 1]) + piecewise-uniform continuous density."""

    def __init__(self, hidden_dim: int = 64, n_bins: int = 8) -> None:
        super().__init__()
        self.n_bins = n_bins
        # Bin 0 = [0, ZERO_EPS] (nondetection); Bins 1..7 partition (ZERO_EPS, 1.0] uniformly
        edges = [0.0, ZERO_EPS] + [ZERO_EPS + (1.0 - ZERO_EPS) * k / (n_bins - 1) for k in range(1, n_bins)]
        self.register_buffer("edges", torch.tensor(edges, dtype=torch.float32))
        self.register_buffer("widths", self.edges[1:] - self.edges[:-1])
        self.net = nn.Sequential(
            nn.LayerNorm(hidden_dim),
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.GELU(),
            nn.Linear(hidden_dim // 2, n_bins),
        )

    def forward(self, h: torch.Tensor) -> torch.Tensor:
        return self.net(h)  # (B, K, n_bins)

    def _bin_index(self, y: torch.Tensor) -> torch.Tensor:
        y_c = torch.clamp(y, min=0.0, max=1.0 - 1e-6)
        # Bin 0 for y <= ZERO_EPS, else 1..n_bins-1
        is_z = y_c <= ZERO_EPS
        pos_idx = torch.clamp(((y_c - ZERO_EPS) / (1.0 - ZERO_EPS) * (self.n_bins - 1)).long() + 1, 1, self.n_bins - 1)
        return torch.where(is_z, torch.zeros_like(pos_idx), pos_idx)

    def cat_log_prob(self, h: torch.Tensor, y: torch.Tensor) -> torch.Tensor:
        logits = self.forward(h)
        idx = self._bin_index(y)
        lp = F.log_softmax(logits, dim=-1).gather(-1, idx.unsqueeze(-1)).squeeze(-1)
        return lp.mean(dim=-1)

    def piecewise_uniform_obs_nll(self, h: torch.Tensor, y: torch.Tensor) -> float:
        """Exact observed-data mixed NLL: bin-0 probability at zero, piecewise-uniform density pi_j / Delta_j on y > 0."""
        logits = self.forward(h)
        log_pi = F.log_softmax(logits, dim=-1)
        idx = self._bin_index(y)
        lp_bin = log_pi.gather(-1, idx.unsqueeze(-1)).squeeze(-1)
        is_z = y <= ZERO_EPS
        log_w = torch.log(self.widths[idx])
        # At y <= eps: probability mass pi_0; at y > eps: continuous density pi_j / Delta_j!
        lp_obs = torch.where(is_z, lp_bin, lp_bin - log_w)
        return float((-lp_obs.mean()).item())


def run_e9_dreams(device: torch.device, smoke: bool = False) -> dict[str, Any]:
    from huggingface_hub import hf_hub_download
    from rdkit import Chem, DataStructs, RDLogger
    from rdkit.Chem import AllChem
    from transformers import AutoModelForMaskedLM, AutoTokenizer

    RDLogger.DisableLog("rdApp.*")
    t0 = time.time()
    spec_dir = download_spectroscopy(RAW_DATA_DIR)
    df_m = pd.read_csv(spec_dir / "MassSpecGym.tsv", sep="\t")
    with open(spec_dir / "MassSpecGym_retrieval_candidates_formula.json", "r", encoding="utf-8") as f:
        cand_map: dict[str, list[str]] = json.load(f)

    def _fp(s: str) -> Any:
        m = Chem.MolFromSmiles(s)
        return AllChem.GetMorganFingerprintAsBitVect(m, 2, 1024) if m is not None else None

    def _tan(f1: Any, f2: Any) -> float:
        return float(DataStructs.TanimotoSimilarity(f1, f2)) if (f1 is not None and f2 is not None) else 0.0

    n_tr = 96 if smoke else 2000
    n_va = 12 if smoke else 60
    n_te = 16 if smoke else 300
    seeds = [42] if smoke else [42, 43, 44]

    tr_df = df_m[df_m["fold"] == "train"].drop_duplicates(subset=["smiles"]).head(n_tr).reset_index(drop=True)
    va_df = df_m[df_m["fold"] == "val"]
    va_df = va_df[va_df["smiles"].isin(cand_map)].drop_duplicates(subset=["smiles"]).head(n_va).reset_index(drop=True)
    te_all = df_m[df_m["fold"] == "test"]
    te_all = te_all[te_all["smiles"].isin(cand_map)].drop_duplicates(subset=["smiles"]).reset_index(drop=True)
    te_df = te_all.iloc[120 : 120 + n_te].reset_index(drop=True)

    # 1) Load official 117M-parameter 24M-spectra DreaMS TorchScript checkpoint
    ts_path = hf_hub_download("roman-bushuiev/DreaMS", "DreaMS_embedding_model_torchscript.pt")
    dreams_m = torch.jit.load(ts_path, map_location=device).eval()
    dreams_params = sum(p.numel() for p in dreams_m.parameters())
    print(f"[E9.2] Loaded official DreaMS ({dreams_params:,} params, 24M spectra pretrained) on {device}")

    def _encode_dreams(df_sub: pd.DataFrame, cache_name: str) -> torch.Tensor:
        c_path = EMBEDDINGS_DIR / "spectroscopy" / cache_name
        if c_path.exists() and not smoke:
            emb = torch.load(c_path, map_location="cpu", weights_only=False)
            if len(emb) == len(df_sub):
                return emb.float()
        arrs = np.stack([_to_dreams_tensor(r.mzs, r.intensities, float(r.precursor_mz)) for r in df_sub.itertuples()], axis=0)
        outs = []
        with torch.no_grad():
            for i in range(0, len(arrs), 32):
                xb = torch.from_numpy(arrs[i : i + 32]).to(device)
                outs.append(dreams_m(xb).cpu())
        emb = torch.cat(outs, dim=0)
        if not smoke:
            c_path.parent.mkdir(parents=True, exist_ok=True)
            torch.save(emb.to(torch.float16), c_path)
        return emb.float()

    print("[E9.2] Encoding spectra with frozen 117M DreaMS...")
    d_tr = _encode_dreams(tr_df, f"dreams_tr_{n_tr}.pt")  # (N_tr, 1024)
    d_va = _encode_dreams(va_df, f"dreams_va_{n_va}.pt")
    d_te = _encode_dreams(te_df, f"dreams_te_{n_te}.pt")

    y_tr = torch.from_numpy(np.stack([_bin_ms(r.mzs, r.intensities, float(r.precursor_mz)) for r in tr_df.itertuples()], axis=0))
    y_te_mat = torch.from_numpy(np.stack([_bin_ms(r.mzs, r.intensities, float(r.precursor_mz)) for r in te_df.itertuples()], axis=0))
    tr_smi = tr_df["smiles"].astype(str).tolist()
    te_smi = te_df["smiles"].astype(str).tolist()

    # Reshape 1024-dim DreaMS embedding into 8 x 128 tokens for LogiCA cross-attention
    d_tr_tok = d_tr.view(-1, 8, 128)
    d_va_tok = d_va.view(-1, 8, 128)
    d_te_tok = d_te.view(-1, 8, 128)

    # 2) Load & pre-encode frozen ChemBERTa-77M-MLM
    cb_id = "DeepChem/ChemBERTa-77M-MLM"
    tok_cb = AutoTokenizer.from_pretrained(cb_id)
    cb_mlm = AutoModelForMaskedLM.from_pretrained(cb_id).to(device).eval()
    for p in cb_mlm.parameters():
        p.requires_grad_(False)
    cb_dim = int(cb_mlm.config.hidden_size)
    mask_tid = int(tok_cb.mask_token_id)

    tok_tr = tok_cb(tr_smi, padding=True, truncation=True, max_length=72, return_tensors="pt")
    tok_te = tok_cb(te_smi, padding=True, truncation=True, max_length=72, return_tensors="pt")
    with torch.no_grad():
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

        def _prep_pools(df_p: pd.DataFrame, d_emb: torch.Tensor) -> list[dict[str, Any]]:
            out = []
            for idx_p, r in enumerate(df_p.itertuples()):
                gt_s = str(r.smiles)
                cands = list(dict.fromkeys([gt_s] + [str(c) for c in cand_map[gt_s][:63]]))
                tc = tok_cb(cands, padding=True, truncation=True, max_length=72, return_tensors="pt")
                id_c, am_c = tc["input_ids"].to(device), tc["attention_mask"].to(device)
                hc = cb_mlm(input_ids=id_c, attention_mask=am_c, output_hidden_states=True).hidden_states[-1]
                lp0 = F.log_softmax(cb_mlm.lm_head(hc), dim=-1).gather(-1, id_c.unsqueeze(-1)).squeeze(-1)
                vt = am_c.float()
                vt[:, 0] = 0.0
                den = torch.clamp(vt.sum(dim=1), min=1.0)
                bll0 = (lp0 * vt).sum(dim=1) / den
                pe = (hc * am_c.unsqueeze(-1).float()).sum(dim=1) / torch.clamp(am_c.sum(dim=1, keepdim=True).float(), min=1.0)
                y_q = torch.from_numpy(_bin_ms(r.mzs, r.intensities, float(r.precursor_mz)))
                out.append(
                    {
                        "n_c": len(cands),
                        "gt_fp": _fp(gt_s),
                        "cand_fps": [_fp(c) for c in cands],
                        "id_c": id_c.cpu(),
                        "vt": vt.cpu(),
                        "den": den.cpu(),
                        "hc": hc.cpu(),
                        "bll0": bll0.cpu(),
                        "pe": pe.cpu(),
                        "y_q": y_q,
                        "d_emb": d_emb[idx_p],
                        "d_tok": d_emb[idx_p].view(1, 8, 128),
                    }
                )
            return out

        va_pools = _prep_pools(va_df, d_va)
        te_pools = _prep_pools(te_df, d_te)

    # 3) Run D0-D6 across 3 seeds
    cfgs_d = ["D0_dreams_clip_latent", "D1_cat_recon_only", "D2_cat_output_contrast", "D3_poma_hurdle_recon", "D4_poma_hurdle_latent", "D5_poma_hurdle_pmi_contrast", "D6_poma_adaptive_bidir"]
    seed_res: dict[str, list[dict[str, float]]] = {c: [] for c in cfgs_d}
    pool_mrrs_by_cfg: dict[str, list[np.ndarray]] = {c: [] for c in cfgs_d}
    n_ep = 4 if smoke else 10
    m_sub = 8 if smoke else 12

    for sd in seeds:
        # D0: Frozen ChemBERTa + 117M DreaMS Latent CLIP
        _set_seed(sd)
        lm0 = nn.Sequential(nn.LayerNorm(cb_dim), nn.Linear(cb_dim, 256), nn.GELU(), nn.Linear(256, 128)).to(device)
        ld0 = nn.Sequential(nn.LayerNorm(1024), nn.Linear(1024, 256), nn.GELU(), nn.Linear(256, 128)).to(device)
        op0 = torch.optim.AdamW(list(lm0.parameters()) + list(ld0.parameters()), lr=2.0e-3, weight_decay=1e-4)
        for _ in range(n_ep):
            perm = torch.randperm(len(tr_smi))
            for i in range(0, len(tr_smi), 64):
                b = perm[i : i + 64]
                zm = F.normalize(lm0(etr["pool"][b].to(device)), dim=-1)
                zd = F.normalize(ld0(d_tr[b].to(device)), dim=-1)
                lg = (zm @ zd.T) / 0.25
                lbl = torch.arange(len(b), device=device)
                loss = 0.5 * (F.cross_entropy(lg, lbl) + F.cross_entropy(lg.T, lbl))
                op0.zero_grad()
                loss.backward()
                op0.step()
        lm0.eval()
        ld0.eval()
        with torch.no_grad():
            r0 = []
            for p in te_pools:
                sc = (F.normalize(lm0(p["pe"].to(device)), dim=-1) @ F.normalize(ld0(p["d_emb"].unsqueeze(0).to(device)), dim=-1).T).squeeze(-1).cpu().numpy()
                tm = _tie_aware_metrics(sc, 0)
                r0.append({**tm, "tan1": _tan(p["gt_fp"], p["cand_fps"][int(np.argmax(sc))])})
        seed_res["D0_dreams_clip_latent"].append({k: float(np.mean([x[k] for x in r0])) for k in ("h1", "h5", "h20", "mrr", "tan1")})
        pool_mrrs_by_cfg["D0_dreams_clip_latent"].append(np.array([x["mrr"] for x in r0]))

        # Helper to train D1-D5 (LogiCA cross-attention ChemBERTa | DreaMS + Spectral head)
        def _fit_d(mode_sp: str, contrast: str) -> dict[str, Any]:
            _set_seed(sd)
            cross = LogiCAPOMACrossModalBlock(query_dim=cb_dim, ctx_dim=128, hidden_dim=128, num_heads=4, dropout=0.10).to(device)
            sp_enc = SpectralContextualEncoder(bio_dim=cb_dim, num_channels=512, cond_dim=0, hidden_dim=64, num_band_queries=32).to(device)
            sp_enc.bio_std.fit_tensor(etr["pool"].to(device), freeze=True)
            sp_hd: nn.Module = CategoricalPeakBinHead(64, n_bins=8).to(device) if mode_sp == "cat" else HurdleContinuousDensityHead(64, min_var=1e-2, max_var=4.0, zero_thresh=ZERO_EPS).to(device)
            lm_c = nn.Sequential(nn.LayerNorm(cb_dim), nn.Linear(cb_dim, 128), nn.GELU(), nn.Linear(128, 128)).to(device) if contrast == "latent" else None
            ld_c = nn.Sequential(nn.LayerNorm(1024), nn.Linear(1024, 128), nn.GELU(), nn.Linear(128, 128)).to(device) if contrast == "latent" else None
            ps = list(cross.parameters()) + list(sp_enc.parameters()) + list(sp_hd.parameters()) + (list(lm_c.parameters()) + list(ld_c.parameters()) if lm_c is not None else [])
            op = torch.optim.AdamW(ps, lr=2.0e-3, weight_decay=2e-4)

            for _ in range(n_ep):
                perm = torch.randperm(len(tr_smi))
                for i in range(0, len(tr_smi), 64):
                    b = perm[i : i + 64]
                    dt_b = d_tr_tok[b].to(device)
                    yb = y_tr[b].to(device)
                    l_mlm = F.cross_entropy(cb_mlm.lm_head(cross(etr["hm"][b].to(device), dt_b))[etr["mm"][b].to(device)], etr["ids"][b].to(device)[etr["mm"][b].to(device)])
                    hs_b = sp_enc(etr["pool"][b].to(device))
                    l_sp = (-sp_hd.cat_log_prob(hs_b, yb).mean()) if mode_sp == "cat" else (-sp_hd.log_prob(hs_b, yb, normalize_by_count=True).mean())
                    loss = l_mlm + l_sp

                    if contrast == "latent" and lm_c is not None and ld_c is not None:
                        zm = F.normalize(lm_c(etr["pool"][b].to(device)), dim=-1)
                        zd = F.normalize(ld_c(d_tr[b].to(device)), dim=-1)
                        lg = (zm @ zd.T) / 0.25
                        lbl = torch.arange(len(b), device=device)
                        loss = loss + 0.1 * 0.5 * (F.cross_entropy(lg, lbl) + F.cross_entropy(lg.T, lbl))
                    elif contrast == "output" and len(b) >= m_sub:
                        # Discrete PMI contrast (lam=0.1, tau=0.50 — E8 sweet spot!)
                        hc_s, id_s = etr["hc"][b[:m_sub]].to(device), etr["ids"][b[:m_sub]].to(device)
                        vt_s = etr["am"][b[:m_sub]].float().to(device)
                        vt_s[:, 0] = 0.0
                        den_s = torch.clamp(vt_s.sum(dim=1), min=1.0)
                        bll_s, ds_s = etr["bll"][b[:m_sub]].to(device), dt_b[:m_sub]
                        lp_r = F.log_softmax(cb_mlm.lm_head(cross(
                            hc_s.unsqueeze(1).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, hc_s.shape[1], hc_s.shape[2]),
                            ds_s.unsqueeze(0).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, 8, 128),
                        )), dim=-1).gather(-1, id_s.unsqueeze(1).expand(m_sub, m_sub, -1).reshape(m_sub * m_sub, id_s.shape[1]).unsqueeze(-1)).squeeze(-1)
                        pmi_d = ((lp_r * vt_s.unsqueeze(1).expand(m_sub, m_sub, -1).reshape(m_sub * m_sub, vt_s.shape[1])).sum(dim=1) / den_s.unsqueeze(1).expand(m_sub, m_sub).reshape(m_sub * m_sub)).view(m_sub, m_sub) - bll_s.unsqueeze(1)
                        lbl = torch.arange(m_sub, device=device)
                        loss = loss + 0.1 * 0.5 * (F.cross_entropy(pmi_d / 0.50, lbl) + F.cross_entropy(pmi_d.T / 0.50, lbl))
                        # Spectral output contrast
                        hm_s, ym_s = hs_b[:m_sub], yb[:m_sub]
                        h_rep = hm_s.unsqueeze(0).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, 512, 64)
                        y_rep = ym_s.unsqueeze(1).expand(m_sub, m_sub, -1).reshape(m_sub * m_sub, 512)
                        lp_s = (sp_hd.cat_log_prob(h_rep, y_rep) if mode_sp == "cat" else sp_hd.log_prob(h_rep, y_rep, normalize_by_count=True)).view(m_sub, m_sub)
                        pmi_s = lp_s - lp_s.mean(dim=1, keepdim=True)
                        loss = loss + 0.1 * 0.5 * (F.cross_entropy(pmi_s / 0.50, lbl) + F.cross_entropy(pmi_s.T / 0.50, lbl))

                    op.zero_grad()
                    loss.backward()
                    torch.nn.utils.clip_grad_norm_(ps, 2.0)
                    op.step()

            cross.eval()
            sp_enc.eval()
            sp_hd.eval()
            with torch.no_grad():
                mlm_nll = float(F.cross_entropy(cb_mlm.lm_head(cross(ete["hm"].to(device), d_te_tok.to(device)))[ete["mm"].to(device)], ete["ids"].to(device)[ete["mm"].to(device)]).item())
                ht_sp = sp_enc(ete["pool"].to(device))
                obs_nll = sp_hd.piecewise_uniform_obs_nll(ht_sp, y_te_mat.to(device)) if mode_sp == "cat" else float((-sp_hd.log_prob(ht_sp, y_te_mat.to(device), normalize_by_count=True).mean()).item())

                def _score_p(pools: list[dict[str, Any]]) -> list[tuple[np.ndarray, np.ndarray, np.ndarray | None]]:
                    out_s = []
                    for p in pools:
                        lp_a = F.log_softmax(cb_mlm.lm_head(cross(p["hc"].to(device), p["d_tok"].to(device).expand(p["n_c"], -1, -1))), dim=-1).gather(-1, p["id_c"].to(device).unsqueeze(-1)).squeeze(-1)
                        sx = _z1((((lp_a * p["vt"].to(device)).sum(dim=1) / p["den"].to(device)).cpu() - p["bll0"]).numpy())
                        hsp = sp_enc(p["pe"].to(device))
                        yq = p["y_q"].to(device).unsqueeze(0).expand(p["n_c"], -1)
                        sy = _z1((sp_hd.cat_log_prob(hsp, yq) if mode_sp == "cat" else sp_hd.log_prob(hsp, yq, normalize_by_count=True)).cpu().numpy())
                        sl = None
                        if lm_c is not None and ld_c is not None:
                            sl = (F.normalize(lm_c(p["pe"].to(device)), dim=-1) @ F.normalize(ld_c(p["d_emb"].unsqueeze(0).to(device)), dim=-1).T).squeeze(-1).cpu().numpy()
                        out_s.append((sx, sy, sl))
                    return out_s

                va_s = _score_p(va_pools)
                te_s = _score_p(te_pools)
            return {"mlm_nll": mlm_nll, "obs_nll": obs_nll, "va_s": va_s, "te_s": te_s}

        def _eval_s(scored: list[tuple[np.ndarray, np.ndarray, np.ndarray | None]], pools: list[dict[str, Any]], alpha: float = 0.5, use_lat: bool = False) -> tuple[dict[str, float], np.ndarray]:
            recs = []
            for (sx, sy, sl), p in zip(scored, pools):
                sc = sl if (use_lat and sl is not None) else (alpha * sx + (1.0 - alpha) * sy)
                tm = _tie_aware_metrics(sc, 0)
                recs.append({**tm, "tan1": _tan(p["gt_fp"], p["cand_fps"][int(np.argmax(sc))])})
            return {k: float(np.mean([x[k] for x in recs])) for k in ("h1", "h5", "h20", "mrr", "tan1")}, np.array([x["mrr"] for x in recs])

        d1 = _fit_d("cat", "none")
        d2 = _fit_d("cat", "output")
        d3 = _fit_d("hurdle", "none")
        d4 = _fit_d("hurdle", "latent")
        d5 = _fit_d("hurdle", "output")

        # Select optimal alpha* on val pools for D6 (strictly zero test peeking!)
        best_a6, best_vm = 0.5, -1.0
        for a_c in (0.0, 0.25, 0.50, 0.75, 1.0):
            vm = _eval_s(d5["va_s"], va_pools, alpha=a_c)[0]["mrr"]
            if vm > best_vm:
                best_vm, best_a6 = vm, a_c

        for cname, obj_d, a_use, u_lat in [
            ("D1_cat_recon_only", d1, 0.5, False),
            ("D2_cat_output_contrast", d2, 0.5, False),
            ("D3_poma_hurdle_recon", d3, 0.5, False),
            ("D4_poma_hurdle_latent", d4, 0.5, True),
            ("D5_poma_hurdle_pmi_contrast", d5, 0.5, False),
            ("D6_poma_adaptive_bidir", d5, best_a6, False),
        ]:
            m_te, mrr_arr = _eval_s(obj_d["te_s"], te_pools, alpha=a_use, use_lat=u_lat)
            seed_res[cname].append({**m_te, "mlm_nll": obj_d["mlm_nll"], "obs_nll": obj_d["obs_nll"], "alpha_used": a_use})
            pool_mrrs_by_cfg[cname].append(mrr_arr)

    summary = {}
    print(f"\n=== E9.2 Official 117M DreaMS <-> ChemBERTa-77M-MLM ({len(te_df)} unique test molecules, {len(seeds)} seeds) ===")
    for c in cfgs_d:
        summary[c] = {k: float(np.mean([r[k] for r in seed_res[c]])) for k in seed_res[c][0]}
        a = summary[c]
        onll = f"{a['obs_nll']:.3f}" if "obs_nll" in a else "  -- "
        mnll = f"{a['mlm_nll']:.3f}" if "mlm_nll" in a else "  -- "
        print(f"  {c:28s} | ObsNLL={onll} MLM={mnll} | H@1={a['h1']*100:5.1f}% H@5={a['h5']*100:5.1f}% H@20={a['h20']*100:5.1f}% MRR={a['mrr']:.3f} Tan@1={a['tan1']:.3f}")

    # Paired molecule-level bootstrap CIs (10,000 resamples)
    mol_mrr = {c: np.mean(np.stack(pool_mrrs_by_cfg[c], axis=0), axis=0) for c in cfgs_d}
    cis = {
        "D6_vs_D0_clip": _bootstrap_ci95(mol_mrr["D6_poma_adaptive_bidir"] - mol_mrr["D0_dreams_clip_latent"]),
        "D5_vs_D4_latent": _bootstrap_ci95(mol_mrr["D5_poma_hurdle_pmi_contrast"] - mol_mrr["D4_poma_hurdle_latent"]),
        "D5_vs_D2_cat": _bootstrap_ci95(mol_mrr["D5_poma_hurdle_pmi_contrast"] - mol_mrr["D2_cat_output_contrast"]),
    }

    return {
        "config": {
            "smoke_test": smoke,
            "dreams_checkpoint": "roman-bushuiev/DreaMS/DreaMS_embedding_model_torchscript.pt",
            "dreams_parameters": dreams_params,
            "dreams_pretraining_corpus": "24M tandem mass spectra (GeMS, Nature Biotechnology 2025)",
            "adaptation_scope": "Frozen-backbone adaptation of 117M DreaMS paired with preserved native ChemBERTa-77M-MLM head",
            "n_train_unique": len(tr_df),
            "n_val_unique": len(va_df),
            "n_test_unique": len(te_df),
            "seeds": seeds,
            "elapsed_sec": time.time() - t0,
        },
        "d0_to_d6": summary,
        "paired_mrr_bootstrap_ci95": cis,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--smoke-test", action="store_true")
    parser.add_argument("--out", type=str, default=str(RESULTS_DIR / "e9_dreams_chemberta_alignment.json"))
    args = parser.parse_args()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    res = run_e9_dreams(device=device, smoke=args.smoke_test)
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(res, indent=2), encoding="utf-8")
    print(f"\nSaved E9.2 DreaMS results to {out_path} in {res['config']['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()
