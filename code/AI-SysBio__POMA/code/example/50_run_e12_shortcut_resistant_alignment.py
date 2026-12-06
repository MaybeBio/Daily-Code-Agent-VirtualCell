#!/usr/bin/env python3
"""E12 (E12.1-E12.3): Shortcut-Resistant Output-Space Alignment.

Directly resolves the discrete-direction spectrum-agnostic prior-shift shortcut identified in E10.3:

  - E12.1 (Complete 6-Condition Directional Falsification):
      Evaluates Discrete, Continuous, and Bidirectional scoring on BOTH:
        (a) ChemBERTa-77M-MLM <-> Official 117M DreaMS
        (b) ChemBERTa-77M-MLM <-> MaskedPeakMSTransformer
      across 6 conditions:
        1. Correct paired spectrum
        2. Within-formula / tight-precursor-mass shuffled spectrum
        3. Globally shuffled spectrum
        4. Spectrum removed (context-free, exact tie-aware)
        5. Precursor metadata only (zero fragment peaks)
        6. Average spectral context (mean training representation)
      Reports Hit@1, Hit@5, MRR, and pair-specific alignment gain:
        G_pair = MRR_correct - MRR_shuffled
      with 10,000 paired molecule-level bootstrap 95% CIs.

  - E12.2 (Context-Matched Reference Likelihoods):
      Replaces the context-free reference s_X(x,y) = l_X(x|y) - l_X(x|empty) with context-matched
      references that remove spectrum-agnostic domain-shift priors:
        R0: Context-free (no partner modality)
        R1: Population-matched (random training spectra, M in {4, 16, 64})
        R2: Metadata-matched (nearest precursor-m/z training spectra, NO test labels, M in {4, 16, 64})
        R3: Formula-matched (training spectra matched by exact formula / tight precursor m/z, M in {4, 16, 64})
        R4: Learned null context (average training partner-domain representation, M=1 cost!)
      Compares BOTH log-mean-exp mixture reference log(q(z|c) / E[q(z|c')]) and mean-log reference
      log q(z|c) - E[log q(z|c')] on both discrete (X|Y) and continuous (Y|X) directions, reporting
      Hit@1, Hit@5, MRR, G_pair (correct vs within-formula & globally shuffled), and query latency.

  - E12.3 (Shortcut-Resistant Contrastive Training on a FRESH Untouched Test Slice):
      Compares T0-T4 on a completely fresh untouched held-out slice of MassSpecGym
      (iloc[620:920], 300 unique test molecules never used in E1-E10, 3 seeds):
        T0: Masked likelihood only
        T1: Original random-negative InfoNCE (context-free reference)
        T2: Within-formula / mass-hard negative InfoNCE
        T3: Context-matched likelihood-ratio InfoNCE (cancels prior shift during training!)
        T4: Mixed random + within-formula/mass-hard negatives with context-matched references
      Reports standard retrieval (Hit@1, Hit@5, Hit@20, MRR, Tan@1) AND G_pair (correct vs.
      within-formula & globally shuffled) with 10,000-resample paired bootstrap 95% CIs.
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
from poma.models.biofm_alignment import LogiCAPOMACrossModalBlock, MaskedPeakMSTransformer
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


def _bootstrap_ci95(vals: np.ndarray, n_boot: int = 10000, seed: int = 12345) -> dict[str, float]:
    rng = np.random.default_rng(seed)
    n = len(vals)
    idx = rng.integers(0, n, size=(n_boot, n))
    means = vals[idx].mean(axis=1)
    return {
        "mean": float(np.mean(vals)),
        "ci95_low": float(np.percentile(means, 2.5)),
        "ci95_high": float(np.percentile(means, 97.5)),
        "p_two_sided": float(2.0 * min(np.mean(means <= 0.0), np.mean(means >= 0.0))),
    }


def _to_dreams_tensor(mzs_s: str, ints_s: str, pre_mz: float, n_peaks: int = 100, zero_peaks: bool = False) -> np.ndarray:
    arr = np.zeros((n_peaks + 1, 2), dtype=np.float32)
    arr[0, 0] = float(pre_mz)
    arr[0, 1] = 1.1
    if zero_peaks:
        return arr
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


def _bin_ms(mzs_s: str, ints_s: str, pre_mz: float, zero_peaks: bool = False) -> np.ndarray:
    vec = np.zeros(512, dtype=np.float32)
    if zero_peaks:
        b_pre = int(min(383, max(0, pre_mz / 800.0 * 384)))
        vec[b_pre] = 0.05
        return vec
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


def _log_mean_exp(x: torch.Tensor, dim: int = -1) -> torch.Tensor:
    return torch.logsumexp(x, dim=dim) - math.log(x.shape[dim])


def run_e12(device: torch.device, smoke: bool = False) -> dict[str, Any]:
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

    # Splits:
    # - Train: 2000 unique train molecules
    # - E12.1/E12.2 diagnostic test: 200 unique test molecules from E10 slice [120:320]
    # - E12.3 FRESH untouched confirmation test: 300 unique test molecules from [620:920] (NEVER seen in E1-E10!)
    n_tr = 96 if smoke else 2000
    n_diag = 16 if smoke else 200
    n_fresh = 20 if smoke else 300
    seeds_e123 = [42] if smoke else [42, 43, 44]

    tr_df = df_m[df_m["fold"] == "train"].drop_duplicates(subset=["smiles"]).head(n_tr).reset_index(drop=True)
    te_all = df_m[df_m["fold"] == "test"]
    te_all = te_all[te_all["smiles"].isin(cand_map)].drop_duplicates(subset=["smiles"]).reset_index(drop=True)
    diag_df = te_all.iloc[120 : 120 + n_diag].reset_index(drop=True)
    fresh_df = te_all.iloc[620 : 620 + n_fresh].reset_index(drop=True)

    assert len(set(tr_df["smiles"]) & set(fresh_df["smiles"])) == 0
    assert len(set(diag_df["smiles"]) & set(fresh_df["smiles"])) == 0
    print(f"[E12] Splits: train={len(tr_df)}, diag_test={len(diag_df)}, FRESH_test={len(fresh_df)} (0 overlap)")

    y_tr = torch.from_numpy(np.stack([_bin_ms(r.mzs, r.intensities, float(r.precursor_mz)) for r in tr_df.itertuples()], axis=0))
    tr_pre = tr_df["precursor_mz"].astype(float).to_numpy()
    tr_form = tr_df["formula"].astype(str).to_numpy() if "formula" in tr_df.columns else np.array([""] * len(tr_df))
    tr_smi = tr_df["smiles"].astype(str).tolist()

    # Load frozen 117M DreaMS
    ts_path = hf_hub_download("roman-bushuiev/DreaMS", "DreaMS_embedding_model_torchscript.pt")
    dreams_m = torch.jit.load(ts_path, map_location=device).eval()

    def _encode_dreams(df_sub: pd.DataFrame, cache_name: str | None = None, zero_peaks: bool = False) -> torch.Tensor:
        if cache_name and not smoke and not zero_peaks:
            c_path = EMBEDDINGS_DIR / "spectroscopy" / cache_name
            if c_path.exists():
                emb = torch.load(c_path, map_location="cpu", weights_only=False)
                if len(emb) == len(df_sub):
                    return emb.float()
        arrs = np.stack([_to_dreams_tensor(r.mzs, r.intensities, float(r.precursor_mz), zero_peaks=zero_peaks) for r in df_sub.itertuples()], axis=0)
        outs = []
        with torch.no_grad():
            for i in range(0, len(arrs), 32):
                outs.append(dreams_m(torch.from_numpy(arrs[i : i + 32]).to(device)).cpu())
        emb = torch.cat(outs, dim=0)
        if cache_name and not smoke and not zero_peaks:
            c_path = EMBEDDINGS_DIR / "spectroscopy" / cache_name
            c_path.parent.mkdir(parents=True, exist_ok=True)
            torch.save(emb.to(torch.float16), c_path)
        return emb.float()

    print("[E12] Encoding spectra with 117M DreaMS and pretraining MaskedPeakMSTransformer...")
    d_tr = _encode_dreams(tr_df, f"dreams_tr_{n_tr}.pt")
    d_diag = _encode_dreams(diag_df, f"dreams_e12_diag_{n_diag}.pt")
    d_diag_meta = _encode_dreams(diag_df, None, zero_peaks=True)
    d_fresh = _encode_dreams(fresh_df, f"dreams_e12_fresh_{n_fresh}.pt")

    d_tr_tok = d_tr.view(-1, 8, 128)
    d_diag_tok = d_diag.view(-1, 8, 128)
    d_diag_meta_tok = d_diag_meta.view(-1, 8, 128)
    d_fresh_tok = d_fresh.view(-1, 8, 128)

    # Pretrain MaskedPeakMSTransformer on train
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

    with torch.no_grad():
        m_tr_tok = torch.cat([ms_fm.encode_tokens(y_tr[i : i + 128].to(device)).view(-1, 16, 4, 192).mean(dim=2).cpu() for i in range(0, len(y_tr), 128)], dim=0)

    # Load frozen ChemBERTa-77M-MLM
    cb_id = "DeepChem/ChemBERTa-77M-MLM"
    tok_cb = AutoTokenizer.from_pretrained(cb_id)
    cb_mlm = AutoModelForMaskedLM.from_pretrained(cb_id).to(device).eval()
    for p in cb_mlm.parameters():
        p.requires_grad_(False)
    cb_dim = int(cb_mlm.config.hidden_size)
    mask_tid = int(tok_cb.mask_token_id)

    tok_tr = tok_cb(tr_smi, padding=True, truncation=True, max_length=72, return_tensors="pt")
    with torch.no_grad():
        _set_seed(101)
        ids, am = tok_tr["input_ids"], tok_tr["attention_mask"]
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
        etr = {"ids": ids, "am": am, "mm": mm, "hc": torch.cat(hc_l), "hm": torch.cat(hm_l), "bll": torch.cat(bll_l), "pool": torch.cat(pool_l)}

    def _prep_pools(df_p: pd.DataFrame, d_tok_mat: torch.Tensor, d_meta_mat: torch.Tensor | None = None) -> list[dict[str, Any]]:
        out = []
        with torch.no_grad():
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
                y_meta = torch.from_numpy(_bin_ms(r.mzs, r.intensities, float(r.precursor_mz), zero_peaks=True))
                m_tok = ms_fm.encode_tokens(y_q.unsqueeze(0).to(device)).view(1, 16, 4, 192).mean(dim=2).cpu()
                m_meta_tok = ms_fm.encode_tokens(y_meta.unsqueeze(0).to(device)).view(1, 16, 4, 192).mean(dim=2).cpu()
                out.append(
                    {
                        "smiles": gt_s,
                        "formula": str(getattr(r, "formula", "")),
                        "precursor_mz": float(r.precursor_mz),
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
                        "y_meta": y_meta,
                        "d_tok": d_tok_mat[idx_p : idx_p + 1],
                        "d_meta_tok": d_meta_mat[idx_p : idx_p + 1] if d_meta_mat is not None else d_tok_mat[idx_p : idx_p + 1],
                        "m_tok": m_tok,
                        "m_meta_tok": m_meta_tok,
                    }
                )
        return out

    print("[E12] Preparing diagnostic (200) and FRESH confirmation (300) unique-molecule pools...")
    diag_pools = _prep_pools(diag_df, d_diag_tok, d_diag_meta_tok)
    fresh_pools = _prep_pools(fresh_df, d_fresh_tok)

    # Helper: find within-formula / tight-precursor-mass shuffled index in a pool list
    def _within_formula_partner_idx(pools: list[dict[str, Any]]) -> list[int]:
        out_idx = []
        pre_arr = np.array([p["precursor_mz"] for p in pools])
        for i, p in enumerate(pools):
            same_f = [j for j, q in enumerate(pools) if j != i and p["formula"] and q["formula"] == p["formula"]]
            if same_f:
                out_idx.append(same_f[0])
            else:
                diffs = np.abs(pre_arr - p["precursor_mz"])
                diffs[i] = 1e9
                out_idx.append(int(np.argmin(diffs)))
        return out_idx

    diag_wf_idx = _within_formula_partner_idx(diag_pools)
    fresh_wf_idx = _within_formula_partner_idx(fresh_pools)

    # Helper: fit a ChemBERTa <-> Spectral pair (ctx_dim = 128 for DreaMS, 192 for MaskedPeakMSTransformer)
    def _train_pair(
        ctx_tr: torch.Tensor,
        ctx_dim: int,
        objective: str,
        seed: int = 42,
        epochs: int | None = None,
    ) -> tuple[LogiCAPOMACrossModalBlock, SpectralContextualEncoder, HurdleContinuousDensityHead]:
        _set_seed(seed)
        n_ep = (3 if smoke else 10) if epochs is None else epochs
        m_sub = 8 if smoke else 12
        cross = LogiCAPOMACrossModalBlock(query_dim=cb_dim, ctx_dim=ctx_dim, hidden_dim=128, num_heads=4, dropout=0.10).to(device)
        sp_enc = SpectralContextualEncoder(bio_dim=cb_dim, num_channels=512, cond_dim=0, hidden_dim=64, num_band_queries=32).to(device)
        sp_enc.bio_std.fit_tensor(etr["pool"].to(device), freeze=True)
        sp_hd = HurdleContinuousDensityHead(64, min_var=1e-2, max_var=4.0, zero_thresh=ZERO_EPS).to(device)
        ps = list(cross.parameters()) + list(sp_enc.parameters()) + list(sp_hd.parameters())
        op = torch.optim.AdamW(ps, lr=2.0e-3, weight_decay=2e-4)

        # Precompute mass-sorted order for within-formula/mass-hard batches
        mass_order = torch.from_numpy(np.argsort(tr_pre))

        for ep in range(n_ep):
            if objective in ("T2_within_formula_infonce",):
                # Contiguous mass-sorted chunks (within-formula / mass-hard negatives!)
                n_chunks = max(1, len(tr_smi) // 64)
                chunk_perm = torch.randperm(n_chunks)
                order = torch.cat([mass_order[c * 64 : (c + 1) * 64] for c in chunk_perm])
            elif objective == "T4_mixed_neg_matched_ref":
                # Alternate/mix random and mass-sorted batches (50% random, 50% mass-hard)
                if ep % 2 == 0:
                    order = torch.randperm(len(tr_smi))
                else:
                    n_chunks = max(1, len(tr_smi) // 64)
                    chunk_perm = torch.randperm(n_chunks)
                    order = torch.cat([mass_order[c * 64 : (c + 1) * 64] for c in chunk_perm])
            else:
                order = torch.randperm(len(tr_smi))

            for i in range(0, len(order), 64):
                b = order[i : i + 64]
                if len(b) < m_sub:
                    continue
                ct_b = ctx_tr[b].to(device)
                yb = y_tr[b].to(device)
                l_mlm = F.cross_entropy(
                    cb_mlm.lm_head(cross(etr["hm"][b].to(device), ct_b))[etr["mm"][b].to(device)],
                    etr["ids"][b].to(device)[etr["mm"][b].to(device)],
                )
                hs_b = sp_enc(etr["pool"][b].to(device))
                l_sp = -sp_hd.log_prob(hs_b, yb, normalize_by_count=True).mean()
                loss = l_mlm + l_sp

                if objective != "T0_mlm_only":
                    hc_s = etr["hc"][b[:m_sub]].to(device)
                    id_s = etr["ids"][b[:m_sub]].to(device)
                    vt_s = etr["am"][b[:m_sub]].float().to(device)
                    vt_s[:, 0] = 0.0
                    den_s = torch.clamp(vt_s.sum(dim=1), min=1.0)
                    bll_s = etr["bll"][b[:m_sub]].to(device)
                    cs_s = ct_b[:m_sub]

                    n_tok_ctx = cs_s.shape[1]
                    lp_r = F.log_softmax(
                        cb_mlm.lm_head(
                            cross(
                                hc_s.unsqueeze(1).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, hc_s.shape[1], hc_s.shape[2]),
                                cs_s.unsqueeze(0).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, n_tok_ctx, ctx_dim),
                            )
                        ),
                        dim=-1,
                    ).gather(-1, id_s.unsqueeze(1).expand(m_sub, m_sub, -1).reshape(m_sub * m_sub, id_s.shape[1]).unsqueeze(-1)).squeeze(-1)
                    ll_mat = (
                        (lp_r * vt_s.unsqueeze(1).expand(m_sub, m_sub, -1).reshape(m_sub * m_sub, vt_s.shape[1])).sum(dim=1)
                        / den_s.unsqueeze(1).expand(m_sub, m_sub).reshape(m_sub * m_sub)
                    ).view(m_sub, m_sub)

                    if objective in ("T3_context_matched_infonce", "T4_mixed_neg_matched_ref"):
                        # Context-matched reference: subtract in-batch log-mean-exp over partner contexts!
                        # Cancels any spectrum-agnostic SMILES prior shift during training.
                        # Because the constant offset is removed, use established grid (lam=0.30, tau=0.15).
                        ref_x = _log_mean_exp(ll_mat, dim=1).unsqueeze(1)
                        score_d = ll_mat - ref_x
                        lam_c, tau_c = 0.30, 0.15
                    else:
                        # Original context-free reference: subtract base unconditioned SMILES LL
                        score_d = ll_mat - bll_s.unsqueeze(1)
                        lam_c, tau_c = 0.10, 0.50

                    lbl = torch.arange(m_sub, device=device)
                    loss = loss + lam_c * 0.5 * (F.cross_entropy(score_d / tau_c, lbl) + F.cross_entropy(score_d.T / tau_c, lbl))

                    # Continuous spectral direction with context-matched mixture reference
                    hm_s, ym_s = hs_b[:m_sub], yb[:m_sub]
                    h_rep = hm_s.unsqueeze(0).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, 512, 64)
                    y_rep = ym_s.unsqueeze(1).expand(m_sub, m_sub, -1).reshape(m_sub * m_sub, 512)
                    lp_s = sp_hd.log_prob(h_rep, y_rep, normalize_by_count=True).view(m_sub, m_sub)
                    if objective in ("T3_context_matched_infonce", "T4_mixed_neg_matched_ref"):
                        score_s = lp_s - _log_mean_exp(lp_s, dim=1).unsqueeze(1)
                    else:
                        score_s = lp_s - lp_s.mean(dim=1, keepdim=True)
                    loss = loss + lam_c * 0.5 * (F.cross_entropy(score_s / tau_c, lbl) + F.cross_entropy(score_s.T / tau_c, lbl))

                op.zero_grad()
                loss.backward()
                torch.nn.utils.clip_grad_norm_(ps, 2.0)
                op.step()

        cross.eval()
        sp_enc.eval()
        sp_hd.eval()
        return cross, sp_enc, sp_hd

    def _disc_ll(cross: LogiCAPOMACrossModalBlock, p: dict[str, Any], ctx_1: torch.Tensor) -> torch.Tensor:
        """Compute per-candidate conditional token log-likelihood l_X(x_k | ctx_1)."""
        lp = F.log_softmax(
            cb_mlm.lm_head(cross(p["hc"].to(device), ctx_1.to(device).expand(p["n_c"], -1, -1))),
            dim=-1,
        ).gather(-1, p["id_c"].to(device).unsqueeze(-1)).squeeze(-1)
        return ((lp * p["vt"].to(device)).sum(dim=1) / p["den"].to(device))

    # =========================================================================
    # E12.1: Complete 6-Condition Directional Falsification (DreaMS + MaskedPeakMS)
    # =========================================================================
    print("\n[E12.1] Running complete 6-condition directional falsification on BOTH model pairs...")
    e121_out: dict[str, Any] = {}
    trained_diag_models: dict[str, tuple[LogiCAPOMACrossModalBlock, SpectralContextualEncoder, HurdleContinuousDensityHead]] = {}

    for pair_name, ctx_tr, ctx_dim, tok_key, meta_key in [
        ("ChemBERTa_DreaMS_117M", d_tr_tok, 128, "d_tok", "d_meta_tok"),
        ("ChemBERTa_MaskedPeakMS", m_tr_tok, 192, "m_tok", "m_meta_tok"),
    ]:
        cross, sp_enc, sp_hd = _train_pair(ctx_tr, ctx_dim, objective="T1_original_random_infonce", seed=42)
        trained_diag_models[pair_name] = (cross, sp_enc, sp_hd)

        avg_ctx = ctx_tr.mean(dim=0, keepdim=True)  # (1, T, D)
        avg_y = y_tr.mean(dim=0)  # (512,)

        cond_list = [
            "1_correct_paired",
            "2_within_formula_shuffled",
            "3_globally_shuffled",
            "4_spectrum_removed",
            "5_precursor_metadata_only",
            "6_average_spectral_context",
        ]
        mrr_per_cond: dict[str, dict[str, list[float]]] = {c: {"discrete": [], "continuous": [], "bidirectional": []} for c in cond_list}
        h1_per_cond: dict[str, dict[str, list[float]]] = {c: {"discrete": [], "continuous": [], "bidirectional": []} for c in cond_list}
        h5_per_cond: dict[str, dict[str, list[float]]] = {c: {"discrete": [], "continuous": [], "bidirectional": []} for c in cond_list}

        with torch.no_grad():
            for i, p in enumerate(diag_pools):
                j_wf = diag_wf_idx[i]
                j_gl = (i + len(diag_pools) // 2) % len(diag_pools)
                hsp_c = sp_enc(p["pe"].to(device))
                bll0 = p["bll0"].to(device)

                cond_inputs = {
                    "1_correct_paired": (p[tok_key], p["y_q"]),
                    "2_within_formula_shuffled": (diag_pools[j_wf][tok_key], diag_pools[j_wf]["y_q"]),
                    "3_globally_shuffled": (diag_pools[j_gl][tok_key], diag_pools[j_gl]["y_q"]),
                    "4_spectrum_removed": (None, None),
                    "5_precursor_metadata_only": (p[meta_key], p["y_meta"]),
                    "6_average_spectral_context": (avg_ctx, avg_y),
                }
                for cname, (c_tok, y_use) in cond_inputs.items():
                    if c_tok is None or y_use is None:
                        sx = np.zeros(p["n_c"], dtype=np.float64)
                        sy = np.zeros(p["n_c"], dtype=np.float64)
                        sb = np.zeros(p["n_c"], dtype=np.float64)
                    else:
                        sx_raw = (_disc_ll(cross, p, c_tok) - bll0).cpu().numpy()
                        sy_raw = sp_hd.log_prob(hsp_c, y_use.to(device).unsqueeze(0).expand(p["n_c"], -1), normalize_by_count=True).cpu().numpy()
                        sx = _z1(sx_raw)
                        sy = _z1(sy_raw)
                        sb = 0.5 * sx + 0.5 * sy
                    for d_name, sc in [("discrete", sx), ("continuous", sy), ("bidirectional", sb)]:
                        tm = _tie_aware_metrics(sc, 0)
                        h1_per_cond[cname][d_name].append(tm["h1"])
                        h5_per_cond[cname][d_name].append(tm["h5"])
                        mrr_per_cond[cname][d_name].append(tm["mrr"])

        pair_summary: dict[str, Any] = {"conditions": {}, "pair_specific_gain_G_pair": {}}
        for cname in cond_list:
            pair_summary["conditions"][cname] = {}
            for d_name in ("discrete", "continuous", "bidirectional"):
                pair_summary["conditions"][cname][d_name] = {
                    "h1": float(np.mean(h1_per_cond[cname][d_name])),
                    "h5": float(np.mean(h5_per_cond[cname][d_name])),
                    "mrr": float(np.mean(mrr_per_cond[cname][d_name])),
                }
        for shuf_key in ("2_within_formula_shuffled", "3_globally_shuffled", "6_average_spectral_context"):
            pair_summary["pair_specific_gain_G_pair"][f"correct_minus_{shuf_key}"] = {
                d_name: _bootstrap_ci95(
                    np.array(mrr_per_cond["1_correct_paired"][d_name]) - np.array(mrr_per_cond[shuf_key][d_name])
                )
                for d_name in ("discrete", "continuous", "bidirectional")
            }
        e121_out[pair_name] = pair_summary
        print(f"  [{pair_name}]")
        for cname in cond_list:
            cd = pair_summary["conditions"][cname]
            print(
                f"    {cname:28s} | Disc MRR={cd['discrete']['mrr']:.3f} (H1={cd['discrete']['h1']*100:4.1f}%) | "
                f"Cont MRR={cd['continuous']['mrr']:.3f} (H1={cd['continuous']['h1']*100:4.1f}%) | "
                f"Bidir MRR={cd['bidirectional']['mrr']:.3f} (H1={cd['bidirectional']['h1']*100:4.1f}%)"
            )
        g_wf = pair_summary["pair_specific_gain_G_pair"]["correct_minus_2_within_formula_shuffled"]
        print(
            f"    G_pair (Correct - WithinFormula): Disc={g_wf['discrete']['mean']:+.3f} [{g_wf['discrete']['ci95_low']:+.3f},{g_wf['discrete']['ci95_high']:+.3f}] | "
            f"Cont={g_wf['continuous']['mean']:+.3f} [{g_wf['continuous']['ci95_low']:+.3f},{g_wf['continuous']['ci95_high']:+.3f}] | "
            f"Bidir={g_wf['bidirectional']['mean']:+.3f}"
        )

    # =========================================================================
    # E12.2: Context-Matched Reference Likelihoods (R0-R4, log-mean-exp vs mean-log, M in {4,16,64})
    # =========================================================================
    print("\n[E12.2] Evaluating context-matched reference likelihoods (R0-R4, M in {4, 16, 64})...")
    e122_out: dict[str, Any] = {}
    cross_d, sp_enc_d, sp_hd_d = trained_diag_models["ChemBERTa_DreaMS_117M"]
    avg_d_tok = d_tr_tok.mean(dim=0, keepdim=True)
    # Precompute training candidate representations for continuous mixture reference E_{x'~Q_m}[q(y|x')]
    with torch.no_grad():
        hsp_tr_all = torch.cat([sp_enc_d(etr["pool"][i : i + 128].to(device)).cpu() for i in range(0, len(tr_smi), 128)], dim=0)

    rng_ref = np.random.default_rng(777)
    n_e122 = len(diag_pools) if smoke else min(100, len(diag_pools))
    sub_pools = diag_pools[:n_e122]
    sub_wf_idx = [diag_wf_idx[i] for i in range(n_e122)]

    # Precompute reference index lists per query (strictly from TRAINING set, ZERO test labels!)
    ref_indices: dict[str, list[np.ndarray]] = {"R1_population_matched": [], "R2_metadata_matched": [], "R3_formula_matched": []}
    for p in sub_pools:
        ref_indices["R1_population_matched"].append(rng_ref.choice(len(tr_smi), size=64, replace=False))
        # Nearest precursor m/z in training set
        order_meta = np.argsort(np.abs(tr_pre - p["precursor_mz"]))
        ref_indices["R2_metadata_matched"].append(order_meta[:64])
        # Exact formula match in train if available, padded by tightest precursor m/z in train
        exact_f = np.where(tr_form == p["formula"])[0] if p["formula"] else np.array([], dtype=int)
        if len(exact_f) >= 64:
            ref_indices["R3_formula_matched"].append(exact_f[:64])
        else:
            pad = [idx for idx in order_meta[:128] if idx not in set(exact_f.tolist())]
            ref_indices["R3_formula_matched"].append(np.concatenate([exact_f, np.array(pad[: 64 - len(exact_f)], dtype=int)]))

    # Evaluate R0, R4, and R1/R2/R3 x M in {4, 16, 64} x {log_mean_exp, mean_log}
    ref_configs: list[tuple[str, int, str]] = [
        ("R0_context_free", 0, "none"),
        ("R4_learned_null_context", 1, "mean_log"),
    ]
    for rname in ("R1_population_matched", "R2_metadata_matched", "R3_formula_matched"):
        for M in (4, 16, 64):
            for agg_mode in ("log_mean_exp", "mean_log"):
                ref_configs.append((rname, M, agg_mode))

    # Cache per-query base LLs to make M sweep fast and exact!
    # For each query i, precompute discrete LL for correct, wf-shuffled, gl-shuffled, null, and 64 R1/R2/R3 refs
    print(f"  [E12.2] Precomputing reference likelihood tables for {n_e122} queries...")
    with torch.no_grad():
        q_cache = []
        for i, p in enumerate(sub_pools):
            j_wf = sub_wf_idx[i]
            j_gl = (i + len(diag_pools) // 2) % len(diag_pools)
            hsp_c = sp_enc_d(p["pe"].to(device))

            ll_x_corr = _disc_ll(cross_d, p, p["d_tok"]).cpu()
            ll_x_wf = _disc_ll(cross_d, p, diag_pools[j_wf]["d_tok"]).cpu()
            ll_x_gl = _disc_ll(cross_d, p, diag_pools[j_gl]["d_tok"]).cpu()
            ll_x_null = _disc_ll(cross_d, p, avg_d_tok).cpu()

            ll_y_corr = sp_hd_d.log_prob(hsp_c, p["y_q"].to(device).unsqueeze(0).expand(p["n_c"], -1), normalize_by_count=True).cpu()
            ll_y_wf = sp_hd_d.log_prob(hsp_c, diag_pools[j_wf]["y_q"].to(device).unsqueeze(0).expand(p["n_c"], -1), normalize_by_count=True).cpu()
            ll_y_gl = sp_hd_d.log_prob(hsp_c, diag_pools[j_gl]["y_q"].to(device).unsqueeze(0).expand(p["n_c"], -1), normalize_by_count=True).cpu()

            refs_x: dict[str, torch.Tensor] = {}
            refs_y: dict[str, torch.Tensor] = {}
            refs_ms: dict[str, float] = {}
            for rname in ("R1_population_matched", "R2_metadata_matched", "R3_formula_matched"):
                r_idx = ref_indices[rname][i]
                t_r0 = time.perf_counter()
                # Discrete: score candidates against each of 64 reference spectra
                rx_list = [_disc_ll(cross_d, p, d_tr_tok[int(k) : int(k) + 1]).cpu() for k in r_idx]
                refs_x[rname] = torch.stack(rx_list, dim=1)  # (n_c, 64)
                # Continuous: score query spectrum y_q against 64 reference molecules (scalar per ref!)
                h_ref = hsp_tr_all[r_idx].to(device)
                ry_corr = sp_hd_d.log_prob(h_ref, p["y_q"].to(device).unsqueeze(0).expand(64, -1), normalize_by_count=True).cpu()
                refs_y[rname] = ry_corr  # (64,)
                refs_ms[rname] = 1000.0 * (time.perf_counter() - t_r0)
            q_cache.append(
                {
                    "bll0": p["bll0"],
                    "ll_x_corr": ll_x_corr,
                    "ll_x_wf": ll_x_wf,
                    "ll_x_gl": ll_x_gl,
                    "ll_x_null": ll_x_null,
                    "ll_y_corr": ll_y_corr,
                    "ll_y_wf": ll_y_wf,
                    "ll_y_gl": ll_y_gl,
                    "refs_x": refs_x,
                    "refs_y": refs_y,
                    "refs_ms_64": refs_ms,
                }
            )

    for rname, M, agg_mode in ref_configs:
        key = f"{rname}_M{M}_{agg_mode}"
        m_corr_d, m_wf_d, m_gl_d = [], [], []
        h1_corr_d, h5_corr_d = [], []
        m_corr_b, m_wf_b, m_gl_b = [], [], []
        h1_corr_b, h5_corr_b = [], []
        ms_list = []

        for qc in q_cache:
            if rname == "R0_context_free":
                ref_d = qc["bll0"]
                ref_y_shift = 0.0
                ms_list.append(0.0)
            elif rname == "R4_learned_null_context":
                ref_d = qc["ll_x_null"]
                ref_y_shift = 0.0
                ms_list.append(float(qc["refs_ms_64"]["R1_population_matched"]) / 64.0)
            else:
                rx_m = qc["refs_x"][rname][:, :M]
                ry_m = qc["refs_y"][rname][:M]
                if agg_mode == "log_mean_exp":
                    ref_d = _log_mean_exp(rx_m, dim=1)
                    ref_y_shift = float(_log_mean_exp(ry_m, dim=0).item())
                else:
                    ref_d = rx_m.mean(dim=1)
                    ref_y_shift = float(ry_m.mean().item())
                ms_list.append(float(qc["refs_ms_64"][rname]) * (M / 64.0))

            sx_c = (qc["ll_x_corr"] - ref_d).numpy()
            sx_w = (qc["ll_x_wf"] - ref_d).numpy()
            sx_g = (qc["ll_x_gl"] - ref_d).numpy()

            sy_c = _z1((qc["ll_y_corr"] - ref_y_shift).numpy())
            sy_w = _z1((qc["ll_y_wf"] - ref_y_shift).numpy())
            sy_g = _z1((qc["ll_y_gl"] - ref_y_shift).numpy())

            sb_c = 0.5 * _z1(sx_c) + 0.5 * sy_c
            sb_w = 0.5 * _z1(sx_w) + 0.5 * sy_w
            sb_g = 0.5 * _z1(sx_g) + 0.5 * sy_g

            tc_d, tw_d, tg_d = _tie_aware_metrics(sx_c, 0), _tie_aware_metrics(sx_w, 0), _tie_aware_metrics(sx_g, 0)
            tc_b, tw_b, tg_b = _tie_aware_metrics(sb_c, 0), _tie_aware_metrics(sb_w, 0), _tie_aware_metrics(sb_g, 0)

            h1_corr_d.append(tc_d["h1"])
            h5_corr_d.append(tc_d["h5"])
            m_corr_d.append(tc_d["mrr"])
            m_wf_d.append(tw_d["mrr"])
            m_gl_d.append(tg_d["mrr"])

            h1_corr_b.append(tc_b["h1"])
            h5_corr_b.append(tc_b["h5"])
            m_corr_b.append(tc_b["mrr"])
            m_wf_b.append(tw_b["mrr"])
            m_gl_b.append(tg_b["mrr"])

        e122_out[key] = {
            "reference": rname,
            "M": M,
            "aggregation": agg_mode,
            "ref_overhead_ms_per_query": float(np.mean(ms_list)),
            "discrete": {
                "h1": float(np.mean(h1_corr_d)),
                "h5": float(np.mean(h5_corr_d)),
                "mrr_correct": float(np.mean(m_corr_d)),
                "mrr_wf_shuffled": float(np.mean(m_wf_d)),
                "mrr_gl_shuffled": float(np.mean(m_gl_d)),
                "G_pair_wf": _bootstrap_ci95(np.array(m_corr_d) - np.array(m_wf_d)),
                "G_pair_gl": _bootstrap_ci95(np.array(m_corr_d) - np.array(m_gl_d)),
            },
            "bidirectional": {
                "h1": float(np.mean(h1_corr_b)),
                "h5": float(np.mean(h5_corr_b)),
                "mrr_correct": float(np.mean(m_corr_b)),
                "mrr_wf_shuffled": float(np.mean(m_wf_b)),
                "mrr_gl_shuffled": float(np.mean(m_gl_b)),
                "G_pair_wf": _bootstrap_ci95(np.array(m_corr_b) - np.array(m_wf_b)),
                "G_pair_gl": _bootstrap_ci95(np.array(m_corr_b) - np.array(m_gl_b)),
            },
        }
        ed = e122_out[key]["discrete"]
        eb = e122_out[key]["bidirectional"]
        print(
            f"  {key:40s} | Disc: H1={ed['h1']*100:4.1f}% MRR={ed['mrr_correct']:.3f} (WFshuf={ed['mrr_wf_shuffled']:.3f}, G_wf={ed['G_pair_wf']['mean']:+.3f}) | "
            f"Bidir: H1={eb['h1']*100:4.1f}% MRR={eb['mrr_correct']:.3f} (G_wf={eb['G_pair_wf']['mean']:+.3f}) | +{e122_out[key]['ref_overhead_ms_per_query']:.1f}ms"
        )

    # =========================================================================
    # E12.3: Shortcut-Resistant Contrastive Training (T0-T4) on FRESH 300-Molecule Test Slice
    # =========================================================================
    print(f"\n[E12.3] Running T0-T4 shortcut-resistant training on FRESH untouched {len(fresh_pools)}-molecule test slice ({len(seeds_e123)} seeds)...")
    t_cfgs = [
        "T0_mlm_only",
        "T1_original_random_infonce",
        "T2_within_formula_infonce",
        "T3_context_matched_infonce",
        "T4_mixed_neg_matched_ref",
    ]
    e123_seed: dict[str, list[dict[str, Any]]] = {t: [] for t in t_cfgs}
    e123_per_mol_mrr_corr: dict[str, dict[str, list[np.ndarray]]] = {t: {"discrete": [], "bidirectional": []} for t in t_cfgs}
    e123_per_mol_mrr_wf: dict[str, dict[str, list[np.ndarray]]] = {t: {"discrete": [], "bidirectional": []} for t in t_cfgs}
    e123_per_mol_mrr_gl: dict[str, dict[str, list[np.ndarray]]] = {t: {"discrete": [], "bidirectional": []} for t in t_cfgs}

    for sd in seeds_e123:
        for tname in t_cfgs:
            cross_t, sp_enc_t, sp_hd_t = _train_pair(d_tr_tok, 128, objective=tname, seed=sd)
            use_matched_ref = tname in ("T3_context_matched_infonce", "T4_mixed_neg_matched_ref")
            # Learned/average partner-domain null context (O(1) reference cost!)
            null_tok = d_tr_tok.mean(dim=0, keepdim=True)

            with torch.no_grad():
                res_d_c, res_d_w, res_d_g = [], [], []
                res_b_c, res_b_w, res_b_g = [], [], []
                tan1_b = []
                for i, p in enumerate(fresh_pools):
                    j_wf = fresh_wf_idx[i]
                    j_gl = (i + len(fresh_pools) // 2) % len(fresh_pools)
                    hsp_c = sp_enc_t(p["pe"].to(device))
                    ref_d = _disc_ll(cross_t, p, null_tok) if use_matched_ref else p["bll0"].to(device)

                    sx_c = (_disc_ll(cross_t, p, p["d_tok"]) - ref_d).cpu().numpy()
                    sx_w = (_disc_ll(cross_t, p, fresh_pools[j_wf]["d_tok"]) - ref_d).cpu().numpy()
                    sx_g = (_disc_ll(cross_t, p, fresh_pools[j_gl]["d_tok"]) - ref_d).cpu().numpy()

                    sy_c = _z1(sp_hd_t.log_prob(hsp_c, p["y_q"].to(device).unsqueeze(0).expand(p["n_c"], -1), normalize_by_count=True).cpu().numpy())
                    sy_w = _z1(sp_hd_t.log_prob(hsp_c, fresh_pools[j_wf]["y_q"].to(device).unsqueeze(0).expand(p["n_c"], -1), normalize_by_count=True).cpu().numpy())
                    sy_g = _z1(sp_hd_t.log_prob(hsp_c, fresh_pools[j_gl]["y_q"].to(device).unsqueeze(0).expand(p["n_c"], -1), normalize_by_count=True).cpu().numpy())

                    sb_c = 0.5 * _z1(sx_c) + 0.5 * sy_c
                    sb_w = 0.5 * _z1(sx_w) + 0.5 * sy_w
                    sb_g = 0.5 * _z1(sx_g) + 0.5 * sy_g

                    res_d_c.append(_tie_aware_metrics(sx_c, 0))
                    res_d_w.append(_tie_aware_metrics(sx_w, 0))
                    res_d_g.append(_tie_aware_metrics(sx_g, 0))
                    res_b_c.append(_tie_aware_metrics(sb_c, 0))
                    res_b_w.append(_tie_aware_metrics(sb_w, 0))
                    res_b_g.append(_tie_aware_metrics(sb_g, 0))
                    tan1_b.append(_tan(p["gt_fp"], p["cand_fps"][int(np.argmax(sb_c))]))

            e123_per_mol_mrr_corr[tname]["discrete"].append(np.array([x["mrr"] for x in res_d_c]))
            e123_per_mol_mrr_wf[tname]["discrete"].append(np.array([x["mrr"] for x in res_d_w]))
            e123_per_mol_mrr_gl[tname]["discrete"].append(np.array([x["mrr"] for x in res_d_g]))
            e123_per_mol_mrr_corr[tname]["bidirectional"].append(np.array([x["mrr"] for x in res_b_c]))
            e123_per_mol_mrr_wf[tname]["bidirectional"].append(np.array([x["mrr"] for x in res_b_w]))
            e123_per_mol_mrr_gl[tname]["bidirectional"].append(np.array([x["mrr"] for x in res_b_g]))

            e123_seed[tname].append(
                {
                    "disc_h1": float(np.mean([x["h1"] for x in res_d_c])),
                    "disc_h5": float(np.mean([x["h5"] for x in res_d_c])),
                    "disc_mrr": float(np.mean([x["mrr"] for x in res_d_c])),
                    "disc_mrr_wf": float(np.mean([x["mrr"] for x in res_d_w])),
                    "disc_mrr_gl": float(np.mean([x["mrr"] for x in res_d_g])),
                    "bidir_h1": float(np.mean([x["h1"] for x in res_b_c])),
                    "bidir_h5": float(np.mean([x["h5"] for x in res_b_c])),
                    "bidir_h20": float(np.mean([x["h20"] for x in res_b_c])),
                    "bidir_mrr": float(np.mean([x["mrr"] for x in res_b_c])),
                    "bidir_tan1": float(np.mean(tan1_b)),
                    "bidir_mrr_wf": float(np.mean([x["mrr"] for x in res_b_w])),
                    "bidir_mrr_gl": float(np.mean([x["mrr"] for x in res_b_g])),
                }
            )

    e123_summary: dict[str, Any] = {}
    for tname in t_cfgs:
        rows = e123_seed[tname]
        agg = {k: float(np.mean([r[k] for r in rows])) for k in rows[0]}
        agg_sd = {f"{k}_sd": float(np.std([r[k] for r in rows])) for k in rows[0]}
        mc_d = np.mean(e123_per_mol_mrr_corr[tname]["discrete"], axis=0)
        mw_d = np.mean(e123_per_mol_mrr_wf[tname]["discrete"], axis=0)
        mg_d = np.mean(e123_per_mol_mrr_gl[tname]["discrete"], axis=0)
        mc_b = np.mean(e123_per_mol_mrr_corr[tname]["bidirectional"], axis=0)
        mw_b = np.mean(e123_per_mol_mrr_wf[tname]["bidirectional"], axis=0)
        mg_b = np.mean(e123_per_mol_mrr_gl[tname]["bidirectional"], axis=0)
        e123_summary[tname] = {
            **agg,
            **agg_sd,
            "G_pair_disc_wf": _bootstrap_ci95(mc_d - mw_d),
            "G_pair_disc_gl": _bootstrap_ci95(mc_d - mg_d),
            "G_pair_bidir_wf": _bootstrap_ci95(mc_b - mw_b),
            "G_pair_bidir_gl": _bootstrap_ci95(mc_b - mg_b),
        }
        s = e123_summary[tname]
        print(
            f"  {tname:28s} | Disc: H1={s['disc_h1']*100:4.1f}% MRR={s['disc_mrr']:.3f} (G_wf={s['G_pair_disc_wf']['mean']:+.3f}, G_gl={s['G_pair_disc_gl']['mean']:+.3f}) | "
            f"Bidir: H1={s['bidir_h1']*100:4.1f}% H5={s['bidir_h5']*100:4.1f}% MRR={s['bidir_mrr']:.3f} Tan1={s['bidir_tan1']:.3f} (G_wf={s['G_pair_bidir_wf']['mean']:+.3f})"
        )

    return {
        "config": {
            "smoke_test": smoke,
            "device": str(device),
            "n_train": len(tr_df),
            "n_diag": len(diag_df),
            "n_fresh_untouched_test": len(fresh_df),
            "fresh_slice": "MassSpecGym_test_unique[620:920]",
            "seeds_e123": seeds_e123,
            "elapsed_sec": time.time() - t0,
        },
        "e121_directional_falsification": e121_out,
        "e122_context_matched_references": e122_out,
        "e123_shortcut_resistant_training": e123_summary,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--smoke-test", action="store_true")
    parser.add_argument("--out", type=str, default=str(RESULTS_DIR / "e12_shortcut_resistant_alignment.json"))
    args = parser.parse_args()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    res = run_e12(device=device, smoke=args.smoke_test)
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(res, indent=2), encoding="utf-8")
    print(f"\nSaved E12 results to {out_path} in {res['config']['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()
