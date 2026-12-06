#!/usr/bin/env python3
"""E15: Unified Single-Checkpoint Evaluation on Leak-Free `ChemBERTa-77M-MLM` <-> `117M DreaMS`.

Demonstrates the central thesis of POMA: ONE trained checkpoint with a shared structured density head
(`LowRankMVNDensityHead` over 64 spectral bands + `LogiCAPOMACrossModalBlock` over `ChemBERTa-77M-MLM`)
simultaneously supports ALL 6 downstream capabilities WITHOUT task-specific retraining:

  1. Cross-modal alignment: Molecular retrieval (Hit@1, Hit@5, Hit@20, MRR, Tan@1, and pair-specific G_pair)
  2. Probabilistic reconstruction: Masked spectral NLL & CRPS (strictly leak-free, verified by E13!)
  3. Uncertainty calibration: 95% predictive interval coverage & width
  4. Analytical conditional inference: Reconstruction of fixed 16 target spectral bands as {0%, 25%, 50%, 75%}
     of the remaining 48 bands are progressively revealed via exact Schur conditioning
  5. Robustness under peak dropout: Retrieval (Hit@1, MRR) and reconstruction (NLL, CRPS) as {0%, 25%, 50%, 75%}
     of observed spectrum peaks are dropped BEFORE re-encoding with 117M DreaMS
  6. Computational efficiency: Analytical Schur update latency vs. neural 117M DreaMS re-encoding latency

Compares three training objectives on the exact same architecture (3 seeds, 200 untouched unique molecules):
  - `U0_masked_ll_only`: Masked likelihood only (MLM + Coupled Low-Rank spectral NLL)
  - `U1_latent_contrastive`: U0 + latent InfoNCE contrastive loss
  - `U2_output_context_matched_contrastive`: U0 + context-matched output-space PMI contrastive loss (E12)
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

os.environ.setdefault("OMP_NUM_THREADS", "16")
os.environ.setdefault("MKL_NUM_THREADS", "16")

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
from poma.models.heads import LowRankMVNDensityHead


def _set_seed(seed: int) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)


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


def _gaussian_crps(mu: np.ndarray, sd: np.ndarray, y: np.ndarray) -> float:
    sd_c = np.clip(sd, 1e-5, None)
    z = (y - mu) / sd_c
    pdf = np.exp(-0.5 * z ** 2) / math.sqrt(2.0 * math.pi)
    cdf = 0.5 * (1.0 + np.vectorize(math.erf)(z / math.sqrt(2.0)))
    return float(np.mean(sd_c * (z * (2.0 * cdf - 1.0) + 2.0 * pdf - 1.0 / math.sqrt(math.pi))))


def _log_mean_exp(x: torch.Tensor, dim: int = -1) -> torch.Tensor:
    return torch.logsumexp(x, dim=dim) - math.log(x.shape[dim])


def _bin_ms_64(mzs_s: str, ints_s: str, pre_mz: float) -> np.ndarray:
    """64-band continuous spectral representation (48 m/z bands 0-800 Da + 16 neutral-loss bands 0-400 Da),
    log1p-transformed sqrt-normalized intensities for coupled low-rank Gaussian modeling."""
    vec = np.zeros(64, dtype=np.float32)
    mzs = [float(v) for v in str(mzs_s).split(",") if v]
    its = [float(v) for v in str(ints_s).split(",") if v]
    if not mzs:
        return vec
    mx = max(its) if max(its) > 0 else 1.0
    for mz, it in zip(mzs, its):
        val = math.log1p(4.0 * math.sqrt(max(it / mx, 0.0)))
        b1 = int(min(47, max(0, mz / 800.0 * 48)))
        vec[b1] = max(vec[b1], val)
        nl = pre_mz - mz
        if 0.0 <= nl <= 400.0:
            b2 = 48 + int(min(15, max(0, nl / 400.0 * 16)))
            vec[b2] = max(vec[b2], val)
    return vec


def _to_dreams_tensor_dropout(mzs_s: str, ints_s: str, pre_mz: float, drop_frac: float = 0.0, seed: int = 42, n_peaks: int = 100) -> np.ndarray:
    """Strictly leak-free DreaMS input with optional peak dropout AND observed-only intensity renormalization."""
    arr = np.zeros((n_peaks + 1, 2), dtype=np.float32)
    arr[0, 0] = float(pre_mz)
    arr[0, 1] = 1.1
    mzs = [float(v) for v in str(mzs_s).split(",") if v]
    its = [float(v) for v in str(ints_s).split(",") if v]
    if not mzs:
        return arr
    pairs = list(zip(mzs, its))
    if drop_frac > 0.0 and len(pairs) > 1:
        rng = np.random.default_rng(seed)
        keep_n = max(1, int(round(len(pairs) * (1.0 - drop_frac))))
        idx = rng.choice(len(pairs), size=keep_n, replace=False)
        pairs = [pairs[i] for i in idx]
    mx = max(it for _, it in pairs) if pairs else 1.0
    mx = mx if mx > 0 else 1.0
    pairs = sorted([(mz, it / mx) for mz, it in pairs], key=lambda t: t[1], reverse=True)[:n_peaks]
    for i, (mz, it) in enumerate(pairs, start=1):
        arr[i, 0] = mz
        arr[i, 1] = it
    return arr


def run_e15(device: torch.device, smoke: bool = False) -> dict[str, Any]:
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
    n_te = 20 if smoke else 200
    seeds = [42] if smoke else [42, 43, 44]

    tr_df = df_m[df_m["fold"] == "train"].drop_duplicates(subset=["smiles"]).head(n_tr).reset_index(drop=True)
    te_all = df_m[df_m["fold"] == "test"]
    te_all = te_all[te_all["smiles"].isin(cand_map)].drop_duplicates(subset=["smiles"]).reset_index(drop=True)
    te_df = te_all.iloc[620 : 620 + n_te].reset_index(drop=True)  # Fresh untouched test slice!
    tr_smi = tr_df["smiles"].astype(str).tolist()
    te_smi = te_df["smiles"].astype(str).tolist()

    y_tr_raw = np.stack([_bin_ms_64(r.mzs, r.intensities, float(r.precursor_mz)) for r in tr_df.itertuples()], axis=0)
    y_te_raw = np.stack([_bin_ms_64(r.mzs, r.intensities, float(r.precursor_mz)) for r in te_df.itertuples()], axis=0)
    # Keep bounded log1p(4*sqrt(norm_int)) scale in [0, 1.61] (avoid dividing sparse high-m/z bands by tiny std!)
    y_tr = torch.from_numpy(y_tr_raw.astype(np.float32))
    y_te = torch.from_numpy(y_te_raw.astype(np.float32))

    # Load frozen 117M DreaMS & encode train + test at peak dropout levels {0%, 25%, 50%, 75%}
    ts_path = hf_hub_download("roman-bushuiev/DreaMS", "DreaMS_embedding_model_torchscript.pt")
    dreams_m = torch.jit.load(ts_path, map_location=device).eval()

    def _enc_d(df_sub: pd.DataFrame, drop_frac: float, cache_name: str | None = None) -> tuple[torch.Tensor, float]:
        if cache_name and not smoke and drop_frac == 0.0:
            c_path = EMBEDDINGS_DIR / "spectroscopy" / cache_name
            if c_path.exists():
                emb = torch.load(c_path, map_location="cpu", weights_only=False)
                if len(emb) == len(df_sub):
                    return emb.float(), 0.0
        arrs = np.stack(
            [_to_dreams_tensor_dropout(r.mzs, r.intensities, float(r.precursor_mz), drop_frac=drop_frac, seed=100 + idx) for idx, r in enumerate(df_sub.itertuples())],
            axis=0,
        )
        t_s = time.perf_counter()
        outs = []
        with torch.no_grad():
            for i in range(0, len(arrs), 32):
                outs.append(dreams_m(torch.from_numpy(arrs[i : i + 32]).to(device)).cpu())
        ms = 1000.0 * (time.perf_counter() - t_s)
        emb = torch.cat(outs, dim=0)
        return emb.float(), ms

    print("[E15] Encoding train and test spectra with 117M DreaMS across peak dropout levels {0%, 25%, 50%, 75%}...")
    d_tr, _ = _enc_d(tr_df, 0.0, f"dreams_tr_{n_tr}.pt")
    d_tr_tok = d_tr.view(-1, 8, 128)
    drop_levels = [0.0, 0.25, 0.50, 0.75]
    d_te_by_drop: dict[float, torch.Tensor] = {}
    dreams_pass_ms = 0.0
    for df_r in drop_levels:
        emb_d, ms_d = _enc_d(te_df, df_r)
        d_te_by_drop[df_r] = emb_d
        if df_r == 0.25:
            dreams_pass_ms = ms_d  # Uncached fresh DreaMS forward pass time on N=n_te!
    print(f"  [Timing] 117M DreaMS full re-encoding pass (N={n_te}): {dreams_pass_ms:.1f} ms")

    # Load frozen ChemBERTa-77M-MLM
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
            hc_l, hm_l, pool_l = [], [], []
            for i in range(0, len(ids), 128):
                ib, imb, ab = ids[i : i + 128].to(device), ids_m[i : i + 128].to(device), am[i : i + 128].to(device)
                hc = cb_mlm(input_ids=ib, attention_mask=ab, output_hidden_states=True).hidden_states[-1]
                hm = cb_mlm(input_ids=imb, attention_mask=ab, output_hidden_states=True).hidden_states[-1]
                hc_l.append(hc.cpu())
                hm_l.append(hm.cpu())
                pool_l.append(((hc * ab.unsqueeze(-1).float()).sum(dim=1) / torch.clamp(ab.sum(dim=1, keepdim=True).float(), min=1.0)).cpu())
            return {"ids": ids, "am": am, "mm": mm, "hc": torch.cat(hc_l), "hm": torch.cat(hm_l), "pool": torch.cat(pool_l)}

        etr = _pre(tok_tr, 101)
        ete = _pre(tok_te, 999)

        te_pools = []
        for idx_p, r in enumerate(te_df.itertuples()):
            gt_s = str(r.smiles)
            cands = list(dict.fromkeys([gt_s] + [str(c) for c in cand_map[gt_s][:63]]))
            tc = tok_cb(cands, padding=True, truncation=True, max_length=72, return_tensors="pt")
            id_c, am_c = tc["input_ids"].to(device), tc["attention_mask"].to(device)
            hc = cb_mlm(input_ids=id_c, attention_mask=am_c, output_hidden_states=True).hidden_states[-1]
            vt = am_c.float()
            vt[:, 0] = 0.0
            den = torch.clamp(vt.sum(dim=1), min=1.0)
            pe = (hc * am_c.unsqueeze(-1).float()).sum(dim=1) / torch.clamp(am_c.sum(dim=1, keepdim=True).float(), min=1.0)
            te_pools.append(
                {
                    "n_c": len(cands),
                    "gt_fp": _fp(gt_s),
                    "cand_fps": [_fp(c) for c in cands],
                    "id_c": id_c.cpu(),
                    "vt": vt.cpu(),
                    "den": den.cpu(),
                    "hc": hc.cpu(),
                    "pe": pe.cpu(),
                    "y_q": y_te[idx_p],
                }
            )

    # Fixed 16 target spectral bands (bands 32..47, high-m/z diagnostic region!) for analytical conditional inference
    tgt_slice = slice(32, 48)
    obs_pool_idx = [i for i in range(64) if not (32 <= i < 48)]  # 48 intermediate bands
    tgt_mask_full = torch.zeros((n_te, 64), dtype=torch.bool, device=device)
    tgt_mask_full[:, tgt_slice] = True
    null_tok = d_tr_tok.mean(dim=0, keepdim=True)

    obj_names = ["U0_masked_ll_only", "U1_latent_contrastive", "U2_output_context_matched_contrastive"]
    seed_results: dict[str, list[dict[str, Any]]] = {o: [] for o in obj_names}
    n_ep = 4 if smoke else 12
    m_sub = 8 if smoke else 12

    for sd in seeds:
        for oname in obj_names:
            _set_seed(sd)
            # Unified checkpoint: shared cross-modal block + shared coupled LowRankMVN spectral head!
            cross = LogiCAPOMACrossModalBlock(query_dim=cb_dim, ctx_dim=128, hidden_dim=128, num_heads=4, dropout=0.10).to(device)
            sp_dec = nn.Sequential(
                nn.LayerNorm(cb_dim),
                nn.Linear(cb_dim, 256),
                nn.GELU(),
                nn.Linear(256, 64 * 48),
            ).to(device)
            sp_hd = LowRankMVNDensityHead(48, rank=10, min_var=5e-2, max_var=4.0).to(device)
            lm_c = nn.Sequential(nn.LayerNorm(cb_dim), nn.Linear(cb_dim, 128), nn.GELU(), nn.Linear(128, 128)).to(device) if oname == "U1_latent_contrastive" else None
            ld_c = nn.Sequential(nn.LayerNorm(1024), nn.Linear(1024, 128), nn.GELU(), nn.Linear(128, 128)).to(device) if oname == "U1_latent_contrastive" else None

            ps = list(cross.parameters()) + list(sp_dec.parameters()) + list(sp_hd.parameters())
            if lm_c is not None and ld_c is not None:
                ps += list(lm_c.parameters()) + list(ld_c.parameters())
            op = torch.optim.AdamW(ps, lr=2.0e-3, weight_decay=2e-4)

            for _ in range(n_ep):
                perm = torch.randperm(len(tr_smi))
                for i in range(0, len(tr_smi), 64):
                    b = perm[i : i + 64]
                    if len(b) < m_sub:
                        continue
                    dt_b = d_tr_tok[b].to(device)
                    yb = y_tr[b].to(device)
                    pe_b = etr["pool"][b].to(device)

                    l_mlm = F.cross_entropy(
                        cb_mlm.lm_head(cross(etr["hm"][b].to(device), dt_b))[etr["mm"][b].to(device)],
                        etr["ids"][b].to(device)[etr["mm"][b].to(device)],
                    )
                    hs_b = sp_dec(pe_b).view(-1, 64, 48)
                    l_sp = -sp_hd.log_prob_masked(hs_b, yb, normalize_by_count=True).mean()
                    loss = l_mlm + l_sp

                    if oname == "U1_latent_contrastive" and lm_c is not None and ld_c is not None:
                        zm = F.normalize(lm_c(pe_b), dim=-1)
                        zd = F.normalize(ld_c(d_tr[b].to(device)), dim=-1)
                        lg = (zm @ zd.T) / 0.25
                        lbl = torch.arange(len(b), device=device)
                        loss = loss + 0.10 * 0.5 * (F.cross_entropy(lg, lbl) + F.cross_entropy(lg.T, lbl))
                    elif oname == "U2_output_context_matched_contrastive":
                        hc_s, id_s = etr["hc"][b[:m_sub]].to(device), etr["ids"][b[:m_sub]].to(device)
                        vt_s = etr["am"][b[:m_sub]].float().to(device)
                        vt_s[:, 0] = 0.0
                        den_s = torch.clamp(vt_s.sum(dim=1), min=1.0)
                        ds_s = dt_b[:m_sub]
                        lp_r = F.log_softmax(
                            cb_mlm.lm_head(
                                cross(
                                    hc_s.unsqueeze(1).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, hc_s.shape[1], hc_s.shape[2]),
                                    ds_s.unsqueeze(0).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, 8, 128),
                                )
                            ),
                            dim=-1,
                        ).gather(-1, id_s.unsqueeze(1).expand(m_sub, m_sub, -1).reshape(m_sub * m_sub, id_s.shape[1]).unsqueeze(-1)).squeeze(-1)
                        ll_d = ((lp_r * vt_s.unsqueeze(1).expand(m_sub, m_sub, -1).reshape(m_sub * m_sub, vt_s.shape[1])).sum(dim=1) / den_s.unsqueeze(1).expand(m_sub, m_sub).reshape(m_sub * m_sub)).view(m_sub, m_sub)
                        sc_d = ll_d - _log_mean_exp(ll_d, dim=1).unsqueeze(1)

                        hm_s, ym_s = hs_b[:m_sub], yb[:m_sub]
                        h_rep = hm_s.unsqueeze(0).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, 64, 48)
                        y_rep = ym_s.unsqueeze(1).expand(m_sub, m_sub, -1).reshape(m_sub * m_sub, 64)
                        ll_s = sp_hd.log_prob_masked(h_rep, y_rep, normalize_by_count=True).view(m_sub, m_sub)
                        sc_s = ll_s - _log_mean_exp(ll_s, dim=1).unsqueeze(1)
                        lbl = torch.arange(m_sub, device=device)
                        loss = loss + 0.30 * 0.5 * (F.cross_entropy(sc_d / 0.15, lbl) + F.cross_entropy(sc_d.T / 0.15, lbl))
                        loss = loss + 0.30 * 0.5 * (F.cross_entropy(sc_s / 0.15, lbl) + F.cross_entropy(sc_s.T / 0.15, lbl))

                    op.zero_grad()
                    loss.backward()
                    torch.nn.utils.clip_grad_norm_(ps, 2.0)
                    op.step()

            cross.eval()
            sp_dec.eval()
            sp_hd.eval()
            if lm_c is not None and ld_c is not None:
                lm_c.eval()
                ld_c.eval()

            # Evaluate ALL 6 capabilities on this EXACT SAME checkpoint!
            with torch.no_grad():
                def _disc_ll(p: dict[str, Any], ctx_1: torch.Tensor) -> torch.Tensor:
                    lp = F.log_softmax(cb_mlm.lm_head(cross(p["hc"].to(device), ctx_1.to(device).expand(p["n_c"], -1, -1))), dim=-1).gather(-1, p["id_c"].to(device).unsqueeze(-1)).squeeze(-1)
                    return (lp * p["vt"].to(device)).sum(dim=1) / p["den"].to(device)

                # Capability 1 & 5 (Retrieval at 0%, 25%, 50%, 75% peak dropout + shuffled G_pair!)
                ret_by_drop: dict[str, dict[str, float]] = {}
                for df_r in drop_levels:
                    d_mat = d_te_by_drop[df_r]
                    r_corr, r_shuf, tan_l = [], [], []
                    for idx_p, p in enumerate(te_pools):
                        j_gl = (idx_p + n_te // 2) % n_te
                        ref_d = _disc_ll(p, null_tok)
                        sx_c = _z1((_disc_ll(p, d_mat[idx_p].view(1, 8, 128)) - ref_d).cpu().numpy())
                        sx_g = _z1((_disc_ll(p, d_mat[j_gl].view(1, 8, 128)) - ref_d).cpu().numpy())
                        hsp_c = sp_dec(p["pe"].to(device)).view(p["n_c"], 64, 48)
                        sy_c = _z1(sp_hd.log_prob_masked(hsp_c, p["y_q"].to(device).unsqueeze(0).expand(p["n_c"], -1), normalize_by_count=True).cpu().numpy())
                        sy_g = _z1(sp_hd.log_prob_masked(hsp_c, te_pools[j_gl]["y_q"].to(device).unsqueeze(0).expand(p["n_c"], -1), normalize_by_count=True).cpu().numpy())
                        if oname == "U1_latent_contrastive" and lm_c is not None and ld_c is not None:
                            sl_c = _z1((F.normalize(lm_c(p["pe"].to(device)), dim=-1) @ F.normalize(ld_c(d_mat[idx_p : idx_p + 1].to(device)), dim=-1).T).squeeze(-1).cpu().numpy())
                            sl_g = _z1((F.normalize(lm_c(p["pe"].to(device)), dim=-1) @ F.normalize(ld_c(d_mat[j_gl : j_gl + 1].to(device)), dim=-1).T).squeeze(-1).cpu().numpy())
                            sc_c, sc_g = 0.5 * sl_c + 0.5 * sy_c, 0.5 * sl_g + 0.5 * sy_g
                        else:
                            sc_c, sc_g = 0.5 * sx_c + 0.5 * sy_c, 0.5 * sx_g + 0.5 * sy_g
                        r_corr.append(_tie_aware_metrics(sc_c, 0))
                        r_shuf.append(_tie_aware_metrics(sc_g, 0))
                        tan_l.append(_tan(p["gt_fp"], p["cand_fps"][int(np.argmax(sc_c))]))
                    ret_by_drop[f"drop_{int(df_r*100)}"] = {
                        "h1": float(np.mean([x["h1"] for x in r_corr])),
                        "h5": float(np.mean([x["h5"] for x in r_corr])),
                        "h20": float(np.mean([x["h20"] for x in r_corr])),
                        "mrr": float(np.mean([x["mrr"] for x in r_corr])),
                        "tan1": float(np.mean(tan_l)),
                        "G_pair_gl": float(np.mean([x["mrr"] for x in r_corr]) - np.mean([x["mrr"] for x in r_shuf])),
                    }

                # Capability 2 & 3 (Probabilistic Reconstruction & Calibration on full 64 bands + MLM NLL)
                mlm_nll = float(F.cross_entropy(cb_mlm.lm_head(cross(ete["hm"].to(device), d_te_by_drop[0.0].view(-1, 8, 128).to(device)))[ete["mm"].to(device)], ete["ids"].to(device)[ete["mm"].to(device)]).item())
                hs_te = sp_dec(ete["pool"].to(device)).view(-1, 64, 48)
                y_te_d = y_te.to(device)
                full_nll = float((-sp_hd.log_prob_masked(hs_te, y_te_d, normalize_by_count=True).mean()).item())
                mu_f, dv_f, u_f = sp_hd(hs_te)
                var_f = dv_f + u_f.pow(2).sum(dim=-1)
                sd_f = var_f.clamp(min=1e-5).sqrt()
                full_crps = _gaussian_crps(mu_f.cpu().numpy(), sd_f.cpu().numpy(), y_te.numpy())
                full_cov95 = float(((y_te_d - mu_f).abs() <= 1.96 * sd_f).float().mean().item())
                full_w95 = float((2.0 * 1.96 * sd_f).mean().item())

                # Capability 4 & 6 (Analytical Schur Conditional Inference on fixed 16 target bands + latency!)
                cond_by_frac: dict[str, dict[str, float]] = {}
                schur_ms_l = []
                for fr in (0.0, 0.25, 0.50, 0.75):
                    n_rev = int(round(len(obs_pool_idx) * fr))
                    obs_m = torch.zeros((n_te, 64), dtype=torch.bool, device=device)
                    if n_rev > 0:
                        obs_m[:, obs_pool_idx[:n_rev]] = True
                        t_s0 = time.perf_counter()
                        pm, pv = sp_hd.conditional_posterior(hs_te, y_te_d, obs_m)
                        schur_ms_l.append(1000.0 * (time.perf_counter() - t_s0))
                        lp_all = sp_hd.log_prob_masked(hs_te, y_te_d, obs_m | tgt_mask_full, normalize_by_count=False)
                        lp_obs = sp_hd.log_prob_masked(hs_te, y_te_d, obs_m, normalize_by_count=False)
                        cnll = float((-((lp_all - lp_obs) / 16.0).mean()).item())
                    else:
                        pm, pv = mu_f, var_f
                        cnll = float((-sp_hd.log_prob_masked(hs_te, y_te_d, tgt_mask_full, normalize_by_count=True).mean()).item())
                    pm_t, pv_t, yt = pm[:, tgt_slice], pv[:, tgt_slice].clamp(min=1e-5), y_te_d[:, tgt_slice]
                    sd_t = pv_t.sqrt()
                    cond_by_frac[f"rev_{int(fr*100)}"] = {
                        "cond_nll": cnll,
                        "mae": float((pm_t - yt).abs().mean().item()),
                        "crps": _gaussian_crps(pm_t.cpu().numpy(), sd_t.cpu().numpy(), yt.cpu().numpy()),
                        "cov95": float(((yt - pm_t).abs() <= 1.96 * sd_t).float().mean().item()),
                        "width95": float((2.0 * 1.96 * sd_t).mean().item()),
                    }

                schur_ms = float(np.mean(schur_ms_l))
                seed_results[oname].append(
                    {
                        "alignment_and_robustness": ret_by_drop,
                        "reconstruction_and_calibration": {
                            "mlm_nll": mlm_nll,
                            "spec_joint_nll": full_nll,
                            "spec_crps": full_crps,
                            "spec_cov95": full_cov95,
                            "spec_width95": full_w95,
                        },
                        "conditional_inference": cond_by_frac,
                        "efficiency": {
                            "schur_update_ms": schur_ms,
                            "dreams_reencode_ms": dreams_pass_ms,
                            "speedup_vs_dreams_reencode_x": dreams_pass_ms / max(schur_ms, 1e-4),
                        },
                    }
                )

    def _mean_nested(items: list[dict[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in items[0].items():
            if isinstance(v, dict):
                out[k] = _mean_nested([x[k] for x in items])
            else:
                out[k] = float(np.mean([x[k] for x in items]))
        return out

    summary = {o: _mean_nested(seed_results[o]) for o in obj_names}
    print("\n=== E15 Unified Single-Checkpoint Summary (Same Checkpoint Across All 6 Capabilities) ===")
    for o in obj_names:
        s = summary[o]
        r0, r50 = s["alignment_and_robustness"]["drop_0"], s["alignment_and_robustness"]["drop_50"]
        rc = s["reconstruction_and_calibration"]
        c0, c75 = s["conditional_inference"]["rev_0"], s["conditional_inference"]["rev_75"]
        ef = s["efficiency"]
        print(
            f"  {o:38s} | Ret(0%): H1={r0['h1']*100:4.1f}% H5={r0['h5']*100:4.1f}% MRR={r0['mrr']:.3f} G={r0['G_pair_gl']:+.3f} (50%drop MRR={r50['mrr']:.3f}) | "
            f"Recon: NLL={rc['spec_joint_nll']:.3f} Cov95={rc['spec_cov95']*100:.1f}% | "
            f"Schur(0->75%): NLL {c0['cond_nll']:.3f}->{c75['cond_nll']:.3f} ({ef['speedup_vs_dreams_reencode_x']:.0f}x faster)"
        )
    return {
        "config": {
            "smoke_test": smoke,
            "device": str(device),
            "n_train": n_tr,
            "n_test_fresh": n_te,
            "seeds": seeds,
            "elapsed_sec": time.time() - t0,
        },
        "by_objective": summary,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--smoke-test", action="store_true")
    parser.add_argument("--out", type=str, default=str(RESULTS_DIR / "e15_unified_checkpoint.json"))
    args = parser.parse_args()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    res = run_e15(device=device, smoke=args.smoke_test)
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(res, indent=2), encoding="utf-8")
    print(f"\nSaved E15 results to {out_path} in {res['config']['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()
