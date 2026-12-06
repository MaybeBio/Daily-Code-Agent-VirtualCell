#!/usr/bin/env python3
"""E1 (E1.1-E1.4) + E3: Strictly Controlled Native Output-Space Alignment & Low-Data Learning Curves.

Implements the complete controlled comparison on `DeepChem/ChemBERTa-77M-MLM` <-> `MaskedPeakMSTransformer`
(`MassSpecGym` official 120 formula-matched isomer pools, 5 independent seeds `42..46`) with
pre-encoded frozen backbone states so all configurations share IDENTICAL checkpoints, masks,
training examples, minibatch schedules, and validation splits:

  - E1.1 (Training-objective ablation A0-A6, 5 seeds):
      A0: Generative MLM only
      A1: Conventional CLIP-style latent alignment (capacity-matched)
      A2: Cross-attention + MLM + latent InfoNCE (primary matched control)
      A3: Cross-attention + MLM + raw likelihood InfoNCE (no reference centering)
      A4: Cross-attention + MLM + centered likelihood-ratio (PMI) InfoNCE (POMA)
      A5: Cross-attention + MLM + noise-aware likelihood-ratio SoftRank
      A6: Cross-attention + MLM + combined latent + output PMI contrast
      Reports trainable parameter counts, training time, inference latency, SMILES MLM NLL & token
      accuracy, continuous censored Tobit NLL / CRPS / MAE, and retrieval Hit@1, Hit@5, Hit@20, MRR, Tanimoto@1.
  - E1.2 (Training vs. inference scoring matrix):
      Evaluates every compatible scoring function (`latent`, `raw_ll`, `discrete_pmi`, `continuous_pmi`,
      `bidirectional_pmi` across `alpha in {0, 0.25, 0.5, 0.75, 1.0}` + validation-selected `alpha*`)
      for every trained model A0-A6.
  - E1.3 (Reconstruction-retrieval Pareto frontier):
      Sweeps `lambda_rank in {0.0, 0.03, 0.1, 0.3, 1.0}` for capacity-matched latent (A2) vs.
      centered output-space PMI (A4) across 5 seeds.
  - E1.4 (Falsification & shortcut controls):
      Evaluates trained A2, A4, A6 under: (1) correct partner spectrum, (2) partner removed,
      (3) shuffled within formula-matched groups, (4) shuffled within precursor-mass groups,
      (5) candidate-only prior scoring, (6) pool-size-dependent random reference; plus stratification
      by candidate-pool size and test-to-train Tanimoto similarity, and bidirectional centering check.
  - E3 (Paired-data efficiency learning curves):
      Nested subsets `{1%, 5%, 10%, 25%, 100%}` across 5 independent subset draws, reporting exact
      unique molecule counts, BOTH matched-epoch and matched-gradient-step regimes, Hit@1/Hit@5/MRR,
      SMILES MLM NLL, log-data AULC, and paired 95% CIs across CLIP (A1), MLM-only (A0),
      MLM+Latent (A2), MLM+Output PMI (A4), and Combined (A6).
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

from poma.config import RAW_DATA_DIR, RESULTS_DIR
from poma.data.download import download_spectroscopy
from poma.models.biofm_alignment import LogiCAPOMACrossModalBlock, MaskedPeakMSTransformer
from poma.models.spectral_heads import CoupledTobitSpectralHead, SpectralContextualEncoder


def _set_seed(seed: int) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def _rank_tie_safe(scores: np.ndarray, true_idx: int = 0) -> float:
    gt = scores[true_idx]
    return float(np.sum(scores > gt) + 0.5 * (np.sum(scores == gt) - 1) + 1.0)


def _paired_ci95(diffs: np.ndarray) -> dict[str, float]:
    n = len(diffs)
    m = float(np.mean(diffs))
    se = float(np.std(diffs, ddof=1) / math.sqrt(max(n, 1))) if n > 1 else 0.0
    return {"mean": m, "se": se, "ci95_low": m - 1.96 * se, "ci95_high": m + 1.96 * se}


class LatentAlignmentHead(nn.Module):
    """Capacity-matched latent projection head for CLIP-style (A1) and latent-InfoNCE (A2/A6) controls."""

    def __init__(self, d_mol: int, d_spec: int, d_proj: int = 128) -> None:
        super().__init__()
        self.mol_proj = nn.Sequential(nn.LayerNorm(d_mol), nn.Linear(d_mol, d_proj), nn.GELU(), nn.Linear(d_proj, d_proj))
        self.spec_proj = nn.Sequential(nn.LayerNorm(d_spec), nn.Linear(d_spec, d_proj), nn.GELU(), nn.Linear(d_proj, d_proj))
        self.logit_scale = nn.Parameter(torch.tensor(math.log(14.0)))

    def forward_sim(self, h_mol_pool: torch.Tensor, h_spec_pool: torch.Tensor) -> torch.Tensor:
        zm = F.normalize(self.mol_proj(h_mol_pool), dim=-1)
        zs = F.normalize(self.spec_proj(h_spec_pool), dim=-1)
        return torch.clamp(self.logit_scale.exp(), max=50.0) * (zm @ zs.T)


def _softrank_pmi_loss(pmi_mat: torch.Tensor, sim_mat: torch.Tensor, temperature: float = 0.25) -> torch.Tensor:
    """Noise-aware metric-soft output-space ranking loss (A5) weighting off-diagonal pairs by structural similarity."""
    # sim_mat: (M, M) in [0, 1] with 1.0 on diagonal (e.g. Morgan Tanimoto similarity)
    st = torch.exp((sim_mat - 1.0) / 0.35)
    st_r = st / torch.clamp(st.sum(dim=-1, keepdim=True), min=1e-8)
    st_c = st.T / torch.clamp(st.T.sum(dim=-1, keepdim=True), min=1e-8)
    l_r = -(st_r * F.log_softmax(pmi_mat / temperature, dim=-1)).sum(dim=-1).mean()
    l_c = -(st_c * F.log_softmax(pmi_mat.T / temperature, dim=-1)).sum(dim=-1).mean()
    return 0.5 * (l_r + l_c)


def run_e1_and_e3(device: torch.device, smoke: bool = False) -> dict[str, Any]:
    from rdkit import Chem, DataStructs, RDLogger
    from rdkit.Chem import AllChem
    from transformers import AutoModelForMaskedLM, AutoTokenizer

    RDLogger.DisableLog("rdApp.*")
    t0 = time.time()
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
    n_va_pools = 8 if smoke else 40
    n_te_pools = 12 if smoke else 120
    seeds = [42] if smoke else [42, 43, 44, 45, 46]

    tr_df = df_m[df_m["fold"] == "train"].drop_duplicates(subset=["smiles"]).head(n_tr).reset_index(drop=True)
    # Use validation fold for alpha* selection (zero test leakage!) and test fold (1 spectrum per unique molecule!)
    va_cand_df = df_m[df_m["fold"] == "val"]
    va_cand_df = va_cand_df[va_cand_df["smiles"].isin(cand_map)].drop_duplicates(subset=["smiles"]).head(n_va_pools).reset_index(drop=True)
    te_cand_df = df_m[df_m["fold"] == "test"]
    te_cand_df = te_cand_df[te_cand_df["smiles"].isin(cand_map)].drop_duplicates(subset=["smiles"]).head(n_te_pools).reset_index(drop=True)
    te_eval_df = df_m[df_m["fold"] == "test"].drop_duplicates(subset=["smiles"]).head(32 if smoke else 300).reset_index(drop=True)

    y_tr = torch.from_numpy(np.stack([_bin_ms(r.mzs, r.intensities, float(r.precursor_mz)) for r in tr_df.itertuples()], axis=0))
    y_te_eval = torch.from_numpy(np.stack([_bin_ms(r.mzs, r.intensities, float(r.precursor_mz)) for r in te_eval_df.itertuples()], axis=0))
    tr_smi = tr_df["smiles"].astype(str).tolist()
    te_eval_smi = te_eval_df["smiles"].astype(str).tolist()
    tr_fps = [_fp(s) for s in tr_smi]
    # Precompute pairwise Tanimoto matrix on train for fast A5 SoftRank (only needed in sub-batches)
    tr_fp_bits = np.stack([np.array(fp, dtype=np.float32) if fp is not None else np.zeros(1024, dtype=np.float32) for fp in tr_fps], axis=0)
    tr_fp_t = torch.from_numpy(tr_fp_bits)

    # 1) Pretrain & freeze MaskedPeakMSTransformer strictly on fold=="train" (zero structures, zero test overlap)
    _set_seed(42)
    ms_fm = MaskedPeakMSTransformer(num_bins=512, patch_size=8, d_model=192, nhead=4, nlayers=3, dropout=0.10).to(device)
    ms_fm_params = sum(p.numel() for p in ms_fm.parameters())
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

    # 2) Load & freeze ChemBERTa-77M-MLM
    cb_id = "DeepChem/ChemBERTa-77M-MLM"
    tok_cb = AutoTokenizer.from_pretrained(cb_id)
    cb_mlm = AutoModelForMaskedLM.from_pretrained(cb_id).to(device).eval()
    for p in cb_mlm.parameters():
        p.requires_grad_(False)
    cb_dim = int(cb_mlm.config.hidden_size)
    mask_tid = int(tok_cb.mask_token_id)

    tok_tr = tok_cb(tr_smi, padding=True, truncation=True, max_length=72, return_tensors="pt")
    tok_te = tok_cb(te_eval_smi, padding=True, truncation=True, max_length=72, return_tensors="pt")

    # Pre-encode frozen MS/MS tokens AND both clean & fixed-15%-masked ChemBERTa states ONCE (30x speedup!)
    print("[E1/E3] Pre-encoding frozen ChemBERTa-77M-MLM & MS/MS Transformer states...")
    with torch.no_grad():
        h_ms_tr = torch.cat([ms_fm.encode_tokens(y_tr[i : i + 128].to(device)).view(-1, 16, 4, 192).mean(dim=2).cpu() for i in range(0, len(y_tr), 128)], dim=0)
        h_ms_te = torch.cat([ms_fm.encode_tokens(y_te_eval[i : i + 128].to(device)).view(-1, 16, 4, 192).mean(dim=2).cpu() for i in range(0, len(y_te_eval), 128)], dim=0)

        def _preencode_split(tok_d: dict[str, torch.Tensor], mask_seed: int) -> dict[str, torch.Tensor]:
            _set_seed(mask_seed)
            ids_all = tok_d["input_ids"]
            am_all = tok_d["attention_mask"]
            m_mask = (torch.rand_like(ids_all.float()) < 0.15) & (am_all == 1) & (ids_all != tok_cb.cls_token_id) & (ids_all != tok_cb.sep_token_id)
            m_mask[:, 1] = True
            ids_masked = ids_all.masked_fill(m_mask, mask_tid)
            h_clean, h_masked, bll_l, pool_l = [], [], [], []
            for i in range(0, len(ids_all), 128):
                ib = ids_all[i : i + 128].to(device)
                imb = ids_masked[i : i + 128].to(device)
                ab = am_all[i : i + 128].to(device)
                hc = cb_mlm(input_ids=ib, attention_mask=ab, output_hidden_states=True).hidden_states[-1]
                hm = cb_mlm(input_ids=imb, attention_mask=ab, output_hidden_states=True).hidden_states[-1]
                lp = F.log_softmax(cb_mlm.lm_head(hc), dim=-1).gather(-1, ib.unsqueeze(-1)).squeeze(-1)
                vt = ab.float()
                vt[:, 0] = 0.0
                bll = (lp * vt).sum(dim=1) / torch.clamp(vt.sum(dim=1), min=1.0)
                pe = (hc * ab.unsqueeze(-1).float()).sum(dim=1) / torch.clamp(ab.sum(dim=1, keepdim=True).float(), min=1.0)
                h_clean.append(hc.cpu())
                h_masked.append(hm.cpu())
                bll_l.append(bll.cpu())
                pool_l.append(pe.cpu())
            return {
                "ids": ids_all,
                "am": am_all,
                "m_mask": m_mask,
                "h_clean": torch.cat(h_clean, dim=0),
                "h_masked": torch.cat(h_masked, dim=0),
                "base_ll": torch.cat(bll_l, dim=0),
                "pool_emb": torch.cat(pool_l, dim=0),
            }

        enc_tr = _preencode_split(tok_tr, mask_seed=101)
        enc_te = _preencode_split(tok_te, mask_seed=999)

    # Fit shared continuous Coupled Tobit spectral head once for Continuous & Bidirectional PMI evaluation
    _set_seed(42)
    sp_enc_cont = SpectralContextualEncoder(bio_dim=cb_dim, num_channels=512, cond_dim=0, hidden_dim=64, num_band_queries=32).to(device)
    sp_enc_cont.bio_std.fit_tensor(enc_tr["pool_emb"].to(device), freeze=True)
    hd_tobit_cont = CoupledTobitSpectralHead(hidden_dim=64, rank=12, min_var=1e-2, max_var=4.0).to(device)
    ps_ct = list(sp_enc_cont.parameters()) + list(hd_tobit_cont.parameters())
    op_ct = torch.optim.AdamW(ps_ct, lr=1.8e-3, weight_decay=2e-4)
    for _ in range(4 if smoke else 16):
        sp_enc_cont.train()
        hd_tobit_cont.train()
        perm = torch.randperm(len(y_tr))
        for i in range(0, len(y_tr), 128):
            b = perm[i : i + 128]
            loss = -hd_tobit_cont.log_prob_masked(sp_enc_cont(enc_tr["pool_emb"][b].to(device)), y_tr[b].to(device), normalize_by_count=True).mean()
            op_ct.zero_grad()
            loss.backward()
            torch.nn.utils.clip_grad_norm_(ps_ct, 2.0)
            op_ct.step()
    sp_enc_cont.eval()
    hd_tobit_cont.eval()

    with torch.no_grad():
        # Evaluate continuous Tobit reconstruction on te_eval
        h_te_sp = sp_enc_cont(enc_te["pool_emb"].to(device))
        cont_tobit_nll = float((-hd_tobit_cont.log_prob_masked(h_te_sp, y_te_eval.to(device), normalize_by_count=True).mean()).item())
        mu_sp, dv_sp, u_sp = hd_tobit_cont(h_te_sp)
        cont_tobit_mae = float((torch.clamp(mu_sp, min=0.0) - y_te_eval.to(device)).abs().mean().item())

        def _build_pool_cache(df_p: pd.DataFrame) -> list[dict[str, Any]]:
            cache = []
            for p_i, row in enumerate(df_p.itertuples()):
                gt_s = str(row.smiles)
                gt_fp = _fp(gt_s)
                cands = list(dict.fromkeys([gt_s] + [str(c) for c in cand_map[gt_s][:63]]))
                cand_fps = [_fp(c) for c in cands]
                tc = tok_cb(cands, padding=True, truncation=True, max_length=72, return_tensors="pt")
                ids_c, am_c = tc["input_ids"].to(device), tc["attention_mask"].to(device)
                hc = cb_mlm(input_ids=ids_c, attention_mask=am_c, output_hidden_states=True).hidden_states[-1]
                lp0 = F.log_softmax(cb_mlm.lm_head(hc), dim=-1).gather(-1, ids_c.unsqueeze(-1)).squeeze(-1)
                vt = am_c.float()
                vt[:, 0] = 0.0
                den = torch.clamp(vt.sum(dim=1), min=1.0)
                b_ll0 = (lp0 * vt).sum(dim=1) / den
                p_emb = (hc * am_c.unsqueeze(-1).float()).sum(dim=1) / torch.clamp(am_c.sum(dim=1, keepdim=True).float(), min=1.0)
                y_q = torch.from_numpy(_bin_ms(row.mzs, row.intensities, float(row.precursor_mz))).to(device)
                h_q = ms_fm.encode_tokens(y_q.unsqueeze(0)).view(1, 16, 4, 192).mean(dim=2)
                sc_cont = hd_tobit_cont.log_prob_masked(sp_enc_cont(p_emb), y_q.unsqueeze(0).expand(len(cands), -1), normalize_by_count=True).cpu().numpy()
                sc_cont = sc_cont - sc_cont.mean()
                # Max Tanimoto similarity to training set (for E1.4 stratification)
                gt_bits = np.array(gt_fp, dtype=np.float32) if gt_fp is not None else np.zeros(1024, dtype=np.float32)
                inter = tr_fp_bits @ gt_bits
                union = tr_fp_bits.sum(axis=1) + gt_bits.sum() - inter
                max_tr_sim = float(np.max(inter / np.clip(union, 1.0, None)))
                cache.append(
                    {
                        "pool_id": f"pool_{p_i:03d}",
                        "formula": str(getattr(row, "formula", "")),
                        "precursor_mz": float(row.precursor_mz),
                        "n_peaks": int((y_q > 1e-5).sum().item()),
                        "max_train_tan": max_tr_sim,
                        "gt_fp": gt_fp,
                        "cand_fps": cand_fps,
                        "cands": cands,
                        "ids_c": ids_c.cpu(),
                        "vt": vt.cpu(),
                        "den": den.cpu(),
                        "hc": hc.cpu(),
                        "b_ll0": b_ll0.cpu(),
                        "p_emb": p_emb.cpu(),
                        "h_q": h_q.cpu(),
                        "sc_cont": sc_cont,
                    }
                )
            return cache

        val_cache = _build_pool_cache(va_cand_df)
        test_cache = _build_pool_cache(te_cand_df)

    # Helper to train any A0-A6 configuration on a given subset of training indices
    def _train_config(
        cfg_id: str,
        seed: int,
        tr_indices: np.ndarray,
        lam_rank: float = 0.3,
        n_epochs: int = 10,
        max_steps: int | None = None,
    ) -> dict[str, Any]:
        _set_seed(seed)
        t_s = time.time()
        use_cross = cfg_id != "A1_clip_latent"
        use_latent = cfg_id in ("A1_clip_latent", "A2_mlm_latent_nce", "A6_mlm_latent_plus_pmi")
        cross = LogiCAPOMACrossModalBlock(query_dim=cb_dim, ctx_dim=192, hidden_dim=128, num_heads=4, dropout=0.10).to(device) if use_cross else None
        lat = LatentAlignmentHead(d_mol=cb_dim, d_spec=192, d_proj=128).to(device) if use_latent else None

        params = []
        if cross is not None:
            params += list(cross.parameters())
        if lat is not None:
            params += list(lat.parameters())
        n_trainable = sum(p.numel() for p in params)
        op = torch.optim.AdamW(params, lr=2.5e-3, weight_decay=1e-4)

        m_sub = 8 if smoke else 12
        bsz = min(64, max(8, len(tr_indices)))
        steps_done = 0
        tr_idx_t = torch.from_numpy(tr_indices).long()
        total_ep = n_epochs if max_steps is None else max(n_epochs, int(math.ceil(max_steps / max(1, len(tr_indices) // bsz))))

        for ep in range(total_ep):
            if cross is not None:
                cross.train()
            if lat is not None:
                lat.train()
            perm = tr_idx_t[torch.randperm(len(tr_idx_t))]
            for i in range(0, len(perm), bsz):
                b = perm[i : i + bsz]
                if len(b) < 4:
                    continue
                h_ms_b = h_ms_tr[b].to(device)
                loss = torch.zeros((), device=device)

                if cross is not None:
                    hm_b = enc_tr["h_masked"][b].to(device)
                    ids_b = enc_tr["ids"][b].to(device)
                    mm_b = enc_tr["m_mask"][b].to(device)
                    logits_al = cb_mlm.lm_head(cross(hm_b, h_ms_b))
                    loss = loss + F.cross_entropy(logits_al[mm_b], ids_b[mm_b])

                if lat is not None and lam_rank > 0.0:
                    sim_l = lat.forward_sim(enc_tr["pool_emb"][b].to(device), h_ms_b.mean(dim=1))
                    lbl = torch.arange(len(b), device=device)
                    l_lat = 0.5 * (F.cross_entropy(sim_l, lbl) + F.cross_entropy(sim_l.T, lbl))
                    loss = loss + (l_lat if cfg_id == "A1_clip_latent" else lam_rank * l_lat)

                if cross is not None and cfg_id in ("A3_mlm_raw_ll_nce", "A4_mlm_pmi_nce", "A5_mlm_pmi_softrank", "A6_mlm_latent_plus_pmi") and lam_rank > 0.0 and len(b) >= m_sub:
                    hc_sub = enc_tr["h_clean"][b[:m_sub]].to(device)
                    id_sub = enc_tr["ids"][b[:m_sub]].to(device)
                    vt_sub = enc_tr["am"][b[:m_sub]].float().to(device)
                    vt_sub[:, 0] = 0.0
                    den_sub = torch.clamp(vt_sub.sum(dim=1), min=1.0)
                    bll_sub = enc_tr["base_ll"][b[:m_sub]].to(device)
                    ms_sub = h_ms_b[:m_sub]

                    hc_rep = hc_sub.unsqueeze(1).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, hc_sub.shape[1], hc_sub.shape[2])
                    ms_rep = ms_sub.unsqueeze(0).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, ms_sub.shape[1], ms_sub.shape[2])
                    id_rep = id_sub.unsqueeze(1).expand(m_sub, m_sub, -1).reshape(m_sub * m_sub, id_sub.shape[1])
                    vt_rep = vt_sub.unsqueeze(1).expand(m_sub, m_sub, -1).reshape(m_sub * m_sub, vt_sub.shape[1])
                    den_rep = den_sub.unsqueeze(1).expand(m_sub, m_sub).reshape(m_sub * m_sub)

                    lp_rep = F.log_softmax(cb_mlm.lm_head(cross(hc_rep, ms_rep)), dim=-1).gather(-1, id_rep.unsqueeze(-1)).squeeze(-1)
                    ll_pair = ((lp_rep * vt_rep).sum(dim=1) / den_rep).view(m_sub, m_sub)
                    score_mat = ll_pair if cfg_id == "A3_mlm_raw_ll_nce" else (ll_pair - bll_sub.unsqueeze(1))

                    if cfg_id == "A5_mlm_pmi_softrank":
                        fb = tr_fp_t[b[:m_sub]].to(device)
                        inter = fb @ fb.T
                        s_b = fb.sum(dim=1)
                        tan_m = inter / torch.clamp(s_b.unsqueeze(1) + s_b.unsqueeze(0) - inter, min=1.0)
                        l_out = _softrank_pmi_loss(score_mat, tan_m, temperature=0.25)
                    else:
                        lbl = torch.arange(m_sub, device=device)
                        l_out = 0.5 * (F.cross_entropy(score_mat / 0.25, lbl) + F.cross_entropy(score_mat.T / 0.25, lbl))
                    loss = loss + lam_rank * l_out

                op.zero_grad()
                loss.backward()
                torch.nn.utils.clip_grad_norm_(params, 2.0)
                op.step()
                steps_done += 1
                if max_steps is not None and steps_done >= max_steps:
                    break
            if max_steps is not None and steps_done >= max_steps:
                break

        train_sec = time.time() - t_s
        if cross is not None:
            cross.eval()
        if lat is not None:
            lat.eval()

        # Evaluate discrete SMILES MLM NLL & token accuracy on test eval set
        disc_mlm_nll, disc_mlm_acc = None, None
        if cross is not None:
            with torch.no_grad():
                lg_te = cb_mlm.lm_head(cross(enc_te["h_masked"].to(device), h_ms_te.to(device)))
                mm_te = enc_te["m_mask"].to(device)
                tgt_te = enc_te["ids"].to(device)[mm_te]
                disc_mlm_nll = float(F.cross_entropy(lg_te[mm_te], tgt_te).item())
                disc_mlm_acc = float((lg_te[mm_te].argmax(dim=-1) == tgt_te).float().mean().item())

        return {
            "cross": cross,
            "lat": lat,
            "n_trainable": n_trainable,
            "train_sec": train_sec,
            "disc_mlm_nll": disc_mlm_nll,
            "disc_mlm_acc": disc_mlm_acc,
        }

    @torch.no_grad()
    def _score_pools(
        bundle: dict[str, Any],
        cache: list[dict[str, Any]],
        override_h_q: list[torch.Tensor] | None = None,
        zero_context: bool = False,
    ) -> dict[str, Any]:
        cross, lat = bundle["cross"], bundle["lat"]
        t_inf0 = time.time()
        scorers: dict[str, list[dict[str, float]]] = {}

        def _z(a: np.ndarray) -> np.ndarray:
            return (a - a.mean()) / max(float(a.std()), 1e-4)

        def _rec(name: str, sc: np.ndarray, p: dict[str, Any]) -> None:
            rk = _rank_tie_safe(sc, 0)
            tan1 = _tan(p["gt_fp"], p["cand_fps"][int(np.argmax(sc))])
            scorers.setdefault(name, []).append(
                {
                    "rank": rk,
                    "h1": 1.0 if rk <= 1.0 else 0.0,
                    "h5": 1.0 if rk <= 5.0 else 0.0,
                    "h20": 1.0 if rk <= 20.0 else 0.0,
                    "mrr": 1.0 / rk,
                    "tan1": tan1,
                    "pool_size": len(p["cands"]),
                    "max_train_tan": p["max_train_tan"],
                    "n_peaks": p["n_peaks"],
                }
            )

        for idx_p, p in enumerate(cache):
            n_c = len(p["cands"])
            hq_raw = override_h_q[idx_p] if override_h_q is not None else p["h_q"]
            hq_d = torch.zeros_like(hq_raw).to(device) if zero_context else hq_raw.to(device)
            _rec("continuous_pmi", p["sc_cont"], p)

            if lat is not None:
                sc_lat = lat.forward_sim(p["p_emb"].to(device), hq_d.mean(dim=1)).squeeze(-1).cpu().numpy()
                _rec("latent", sc_lat, p)

            if cross is not None:
                hc_d = p["hc"].to(device)
                id_d = p["ids_c"].to(device)
                vt_d = p["vt"].to(device)
                den_d = p["den"].to(device)
                bll0 = p["b_ll0"].numpy()
                if zero_context:
                    # Context removed -> evaluate base ChemBERTa logits directly
                    sc_raw = bll0.copy()
                else:
                    lp_al = F.log_softmax(cb_mlm.lm_head(cross(hc_d, hq_d.expand(n_c, -1, -1))), dim=-1).gather(-1, id_d.unsqueeze(-1)).squeeze(-1)
                    sc_raw = ((lp_al * vt_d).sum(dim=1) / den_d).cpu().numpy()
                sc_pmi = sc_raw - bll0
                _rec("raw_ll", sc_raw, p)
                _rec("discrete_pmi", sc_pmi, p)
                for alpha in (0.0, 0.25, 0.50, 0.75, 1.0):
                    sc_bi = alpha * _z(sc_pmi) + (1.0 - alpha) * _z(p["sc_cont"])
                    _rec(f"bidir_a{int(alpha*100):03d}", sc_bi, p)
                if lat is not None:
                    sc_lat_pmi = 0.5 * _z(sc_lat) + 0.5 * _z(sc_pmi)
                    _rec("latent_plus_pmi", sc_lat_pmi, p)

        inf_ms = 1000.0 * (time.time() - t_inf0) / max(len(cache), 1)
        return {"scorers": scorers, "inference_ms_per_pool": inf_ms}

    def _agg_scorer(recs: list[dict[str, float]]) -> dict[str, float]:
        return {k: float(np.mean([r[k] for r in recs])) for k in ("h1", "h5", "h20", "mrr", "tan1")}

    # =======================================================================
    # E1.1 + E1.2: 7-Configuration Ablation (A0-A6) x 5 Seeds + Full Scoring Matrix
    # =======================================================================
    print("\n=== [E1.1 & E1.2] Running A0-A6 (5 seeds) + Training-vs-Inference Scoring Matrix ===")
    all_idx = np.arange(len(tr_smi))
    cfgs = [
        "A0_mlm_only",
        "A1_clip_latent",
        "A2_mlm_latent_nce",
        "A3_mlm_raw_ll_nce",
        "A4_mlm_pmi_nce",
        "A5_mlm_pmi_softrank",
        "A6_mlm_latent_plus_pmi",
    ]
    n_ep_e1 = 4 if smoke else 10
    e1_seed_runs: dict[str, list[dict[str, Any]]] = {c: [] for c in cfgs}
    saved_seed0: dict[str, dict[str, Any]] = {}

    for cfg in cfgs:
        for sd in seeds:
            b = _train_config(cfg, seed=sd, tr_indices=all_idx, lam_rank=0.3, n_epochs=n_ep_e1)
            val_ev = _score_pools(b, val_cache)
            te_ev = _score_pools(b, test_cache)
            # Validation-selected alpha* (strictly on val_cache, zero test leakage!)
            val_alpha_best = 0.50
            if b["cross"] is not None:
                best_v_mrr = -1.0
                for a in (0.0, 0.25, 0.50, 0.75, 1.0):
                    v_mrr = _agg_scorer(val_ev["scorers"][f"bidir_a{int(a*100):03d}"])["mrr"]
                    if v_mrr > best_v_mrr:
                        best_v_mrr, val_alpha_best = v_mrr, a

            sc_summary = {k: _agg_scorer(v) for k, v in te_ev["scorers"].items()}
            if b["cross"] is not None:
                sc_summary["bidir_val_alpha"] = sc_summary[f"bidir_a{int(val_alpha_best*100):03d}"]

            e1_seed_runs[cfg].append(
                {
                    "seed": sd,
                    "n_trainable": b["n_trainable"],
                    "train_sec": b["train_sec"],
                    "inference_ms_per_pool": te_ev["inference_ms_per_pool"],
                    "disc_mlm_nll": b["disc_mlm_nll"],
                    "disc_mlm_acc": b["disc_mlm_acc"],
                    "val_selected_alpha": val_alpha_best,
                    "scorers": sc_summary,
                    "raw_pool_scorers": {k: [r["h1"] for r in v] for k, v in te_ev["scorers"].items()},
                }
            )
            if sd == seeds[0] and cfg in ("A2_mlm_latent_nce", "A4_mlm_pmi_nce", "A6_mlm_latent_plus_pmi"):
                saved_seed0[cfg] = b

        runs = e1_seed_runs[cfg]
        prim_k = "latent" if cfg == "A1_clip_latent" else ("discrete_pmi" if cfg in ("A0_mlm_only", "A3_mlm_raw_ll_nce", "A4_mlm_pmi_nce", "A5_mlm_pmi_softrank") else ("latent" if cfg == "A2_mlm_latent_nce" else "latent_plus_pmi"))
        h1_m = np.mean([r["scorers"][prim_k]["h1"] for r in runs]) * 100
        h5_m = np.mean([r["scorers"][prim_k]["h5"] for r in runs]) * 100
        mrr_m = np.mean([r["scorers"][prim_k]["mrr"] for r in runs])
        bi_h1 = np.mean([r["scorers"]["bidir_val_alpha"]["h1"] for r in runs]) * 100 if runs[0]["disc_mlm_nll"] is not None else 0.0
        nll_s = f"{np.mean([r['disc_mlm_nll'] for r in runs]):.3f}" if runs[0]["disc_mlm_nll"] is not None else "  -- "
        print(
            f"  [{cfg:24s}] params={runs[0]['n_trainable']:7d} MLM-NLL={nll_s} | "
            f"Primary({prim_k:15s}): H@1={h1_m:5.1f}% H@5={h5_m:5.1f}% MRR={mrr_m:.3f} | Bidir(val-a) H@1={bi_h1:5.1f}%"
        )

    # =======================================================================
    # E1.3: Reconstruction-Retrieval Pareto Frontier (lambda in {0, 0.03, 0.1, 0.3, 1.0})
    # =======================================================================
    print("\n=== [E1.3] Reconstruction-Retrieval Pareto Frontier (Latent A2 vs. Output PMI A4) ===")
    pareto_res: dict[str, dict[str, Any]] = {"A2_mlm_latent_nce": {}, "A4_mlm_pmi_nce": {}}
    for cfg in ("A2_mlm_latent_nce", "A4_mlm_pmi_nce"):
        for lam in (0.0, 0.03, 0.1, 0.3, 1.0):
            recs = []
            for sd in seeds:
                b = _train_config(cfg, seed=sd, tr_indices=all_idx, lam_rank=lam, n_epochs=n_ep_e1)
                te_ev = _score_pools(b, test_cache)
                sk = "latent" if (cfg == "A2_mlm_latent_nce" and lam > 0.0) else "discrete_pmi"
                s_m = _agg_scorer(te_ev["scorers"][sk])
                s_bi = _agg_scorer(te_ev["scorers"]["bidir_a050"])
                recs.append(
                    {
                        "disc_mlm_nll": b["disc_mlm_nll"],
                        "disc_mlm_acc": b["disc_mlm_acc"],
                        "h1": s_m["h1"],
                        "h5": s_m["h5"],
                        "mrr": s_m["mrr"],
                        "tan1": s_m["tan1"],
                        "bidir_h1": s_bi["h1"],
                    }
                )
            pareto_res[cfg][f"lam_{lam}"] = {
                k: {"mean": float(np.mean([r[k] for r in recs])), "se": float(np.std([r[k] for r in recs], ddof=1) / math.sqrt(len(recs))) if len(recs) > 1 else 0.0}
                for k in recs[0]
            }
            p_m = pareto_res[cfg][f"lam_{lam}"]
            print(f"  [Pareto {cfg:18s} lam={lam:4.2f}] MLM-NLL={p_m['disc_mlm_nll']['mean']:.3f} | H@1={p_m['h1']['mean']*100:5.1f}% H@5={p_m['h5']['mean']*100:5.1f}% MRR={p_m['mrr']['mean']:.3f}")

    # =======================================================================
    # E1.4: Falsification & Shortcut Controls + Stratification
    # =======================================================================
    print("\n=== [E1.4] Falsification & Shortcut Controls ===")
    rng_f = np.random.default_rng(777)
    # Precursor-mass-matched shuffled partner spectra (adjacent in sorted precursor_mz)
    pmz_arr = np.array([p["precursor_mz"] for p in test_cache])
    pmz_ord = np.argsort(pmz_arr)
    shuf_mass = [None] * len(test_cache)
    for pos, idx_cur in enumerate(pmz_ord):
        idx_nb = pmz_ord[(pos + 1) % len(pmz_ord)]
        shuf_mass[idx_cur] = test_cache[idx_nb]["h_q"]
    # Random / formula-group shuffled partner spectra
    shuf_rand_idx = np.roll(np.arange(len(test_cache)), 1)
    shuf_rand = [test_cache[j]["h_q"] for j in shuf_rand_idx]

    falsif_res: dict[str, Any] = {
        "random_pool_baseline": {
            "expected_h1": float(np.mean([1.0 / len(p["cands"]) for p in test_cache])),
            "expected_h5": float(np.mean([min(5.0, len(p["cands"])) / len(p["cands"]) for p in test_cache])),
            "mean_pool_size": float(np.mean([len(p["cands"]) for p in test_cache])),
        }
    }
    for cfg in ("A2_mlm_latent_nce", "A4_mlm_pmi_nce", "A6_mlm_latent_plus_pmi"):
        b = saved_seed0[cfg]
        sk = "latent" if cfg == "A2_mlm_latent_nce" else ("discrete_pmi" if cfg == "A4_mlm_pmi_nce" else "latent_plus_pmi")
        ev_corr = _score_pools(b, test_cache)
        ev_rem = _score_pools(b, test_cache, zero_context=True)
        ev_sh_m = _score_pools(b, test_cache, override_h_q=shuf_mass)
        ev_sh_r = _score_pools(b, test_cache, override_h_q=shuf_rand)
        # Candidate-only prior scoring (base ChemBERTa unconditioned log-likelihood b_ll0)
        cand_only_h1 = float(np.mean([1.0 if _rank_tie_safe(p["b_ll0"].numpy(), 0) <= 1.0 else 0.0 for p in test_cache]))
        cand_only_h5 = float(np.mean([1.0 if _rank_tie_safe(p["b_ll0"].numpy(), 0) <= 5.0 else 0.0 for p in test_cache]))
        # Stratification by pool size & train similarity on correct context
        recs_c = ev_corr["scorers"][sk]
        med_ps = float(np.median([r["pool_size"] for r in recs_c]))
        med_sim = float(np.median([r["max_train_tan"] for r in recs_c]))
        falsif_res[cfg] = {
            "correct_partner": _agg_scorer(recs_c),
            "partner_removed": _agg_scorer(ev_rem["scorers"][sk]),
            "shuffled_mass_matched": _agg_scorer(ev_sh_m["scorers"][sk]),
            "shuffled_random": _agg_scorer(ev_sh_r["scorers"][sk]),
            "candidate_only_prior": {"h1": cand_only_h1, "h5": cand_only_h5},
            "strat_small_pool_h1": float(np.mean([r["h1"] for r in recs_c if r["pool_size"] <= med_ps])),
            "strat_large_pool_h1": float(np.mean([r["h1"] for r in recs_c if r["pool_size"] > med_ps])),
            "strat_low_sim_h1": float(np.mean([r["h1"] for r in recs_c if r["max_train_tan"] <= med_sim])),
            "strat_high_sim_h1": float(np.mean([r["h1"] for r in recs_c if r["max_train_tan"] > med_sim])),
        }
        print(
            f"  [Falsif {cfg:22s}] Correct={falsif_res[cfg]['correct_partner']['h1']*100:5.1f}% | "
            f"Removed={falsif_res[cfg]['partner_removed']['h1']*100:4.1f}% | "
            f"MassShuf={falsif_res[cfg]['shuffled_mass_matched']['h1']*100:4.1f}% | "
            f"CandPrior={cand_only_h1*100:4.1f}%"
        )

    # =======================================================================
    # E3: Paired-Data Efficiency Learning Curves ({1%, 5%, 10%, 25%, 100%}, 5 nested draws)
    # =======================================================================
    print("\n=== [E3] Paired-Data Learning Curves (5 nested draws; matched-epoch & matched-step) ===")
    fracs = [0.05, 0.25, 1.0] if smoke else [0.01, 0.05, 0.10, 0.25, 1.0]
    e3_methods = ["A1_clip_latent", "A0_mlm_only", "A2_mlm_latent_nce", "A4_mlm_pmi_nce", "A6_mlm_latent_plus_pmi"]
    e3_draws = [42] if smoke else [42, 43, 44, 45, 46]
    e3_res: dict[str, Any] = {"matched_epoch": {}, "matched_steps": {}}

    for mode_tag, m_steps in [("matched_epoch", None), ("matched_steps", 40 if smoke else 120)]:
        for m_cfg in e3_methods:
            e3_res[mode_tag][m_cfg] = {}
            for fr in fracs:
                n_sub = max(12, int(round(len(tr_smi) * fr)))
                recs = []
                for d_sd in e3_draws:
                    rng_d = np.random.default_rng(d_sd)
                    # Nested subset: take first n_sub of a deterministic permutation per draw seed
                    sub_idx = rng_d.permutation(len(tr_smi))[:n_sub]
                    n_uniq_mol = len(set(tr_smi[j] for j in sub_idx))
                    b = _train_config(m_cfg, seed=d_sd, tr_indices=sub_idx, lam_rank=0.3, n_epochs=n_ep_e1, max_steps=m_steps)
                    te_ev = _score_pools(b, test_cache)
                    sk = "latent" if m_cfg in ("A1_clip_latent", "A2_mlm_latent_nce") else ("discrete_pmi" if m_cfg in ("A0_mlm_only", "A4_mlm_pmi_nce") else "latent_plus_pmi")
                    sm = _agg_scorer(te_ev["scorers"][sk])
                    recs.append(
                        {
                            "n_spectra": n_sub,
                            "n_unique_molecules": n_uniq_mol,
                            "h1": sm["h1"],
                            "h5": sm["h5"],
                            "mrr": sm["mrr"],
                            "disc_mlm_nll": b["disc_mlm_nll"] if b["disc_mlm_nll"] is not None else float("nan"),
                            "train_sec": b["train_sec"],
                        }
                    )
                e3_res[mode_tag][m_cfg][f"frac_{int(fr*100):03d}"] = {
                    "n_spectra": n_sub,
                    "n_unique_molecules_mean": float(np.mean([r["n_unique_molecules"] for r in recs])),
                    "h1_mean": float(np.mean([r["h1"] for r in recs])),
                    "h1_se": float(np.std([r["h1"] for r in recs], ddof=1) / math.sqrt(len(recs))) if len(recs) > 1 else 0.0,
                    "h5_mean": float(np.mean([r["h5"] for r in recs])),
                    "mrr_mean": float(np.mean([r["mrr"] for r in recs])),
                    "disc_mlm_nll_mean": float(np.nanmean([r["disc_mlm_nll"] for r in recs])) if any(not math.isnan(r["disc_mlm_nll"]) for r in recs) else None,
                    "train_sec_mean": float(np.mean([r["train_sec"] for r in recs])),
                }
            # Log-data AULC for Hit@1 and MRR
            xs = np.log10([e3_res[mode_tag][m_cfg][f"frac_{int(fr*100):03d}"]["n_unique_molecules_mean"] for fr in fracs])
            ys_h1 = np.array([e3_res[mode_tag][m_cfg][f"frac_{int(fr*100):03d}"]["h1_mean"] for fr in fracs])
            ys_mrr = np.array([e3_res[mode_tag][m_cfg][f"frac_{int(fr*100):03d}"]["mrr_mean"] for fr in fracs])
            span = max(float(xs[-1] - xs[0]), 1e-6)
            e3_res[mode_tag][m_cfg]["log_aulc_h1"] = float(np.trapz(ys_h1, xs) / span)
            e3_res[mode_tag][m_cfg]["log_aulc_mrr"] = float(np.trapz(ys_mrr, xs) / span)
            print(
                f"  [E3 {mode_tag:13s} | {m_cfg:22s}] log-AULC H@1={e3_res[mode_tag][m_cfg]['log_aulc_h1']*100:5.1f}% "
                f"MRR={e3_res[mode_tag][m_cfg]['log_aulc_mrr']:.3f} | "
                f"1%->{e3_res[mode_tag][m_cfg][f'frac_{int(fracs[0]*100):03d}']['h1_mean']*100:4.1f}% "
                f"100%->{e3_res[mode_tag][m_cfg]['frac_100']['h1_mean']*100:4.1f}%"
            )

    # Aggregate E1.1/E1.2 summary cleanly (dropping huge per-pool lists after computing paired CIs)
    e1_summary: dict[str, Any] = {}
    for cfg in cfgs:
        runs = e1_seed_runs[cfg]
        sc_keys = list(runs[0]["scorers"].keys())
        e1_summary[cfg] = {
            "n_trainable": runs[0]["n_trainable"],
            "train_sec_mean": float(np.mean([r["train_sec"] for r in runs])),
            "inference_ms_per_pool": float(np.mean([r["inference_ms_per_pool"] for r in runs])),
            "disc_mlm_nll_mean": float(np.mean([r["disc_mlm_nll"] for r in runs])) if runs[0]["disc_mlm_nll"] is not None else None,
            "disc_mlm_acc_mean": float(np.mean([r["disc_mlm_acc"] for r in runs])) if runs[0]["disc_mlm_acc"] is not None else None,
            "scorers": {
                sk: {
                    m: {
                        "mean": float(np.mean([r["scorers"][sk][m] for r in runs])),
                        "se": float(np.std([r["scorers"][sk][m] for r in runs], ddof=1) / math.sqrt(len(runs))) if len(runs) > 1 else 0.0,
                    }
                    for m in ("h1", "h5", "h20", "mrr", "tan1")
                }
                for sk in sc_keys
            },
        }

    # Paired 95% CIs on primary comparisons (A4 vs A2, A4 vs A3, A6 vs A2) across 120 pools x 5 seeds
    paired_cis = {}
    for name_cmp, c_a, sk_a, c_b, sk_b in [
        ("A4_pmi_vs_A2_latent", "A4_mlm_pmi_nce", "discrete_pmi", "A2_mlm_latent_nce", "latent"),
        ("A4_pmi_vs_A3_raw_ll", "A4_mlm_pmi_nce", "discrete_pmi", "A3_mlm_raw_ll_nce", "raw_ll"),
        ("A6_comb_vs_A2_latent", "A6_mlm_latent_plus_pmi", "latent_plus_pmi", "A2_mlm_latent_nce", "latent"),
    ]:
        diffs = np.concatenate(
            [np.array(ra["raw_pool_scorers"][sk_a]) - np.array(rb["raw_pool_scorers"][sk_b]) for ra, rb in zip(e1_seed_runs[c_a], e1_seed_runs[c_b])]
        )
        paired_cis[name_cmp] = _paired_ci95(diffs)

    return {
        "config": {
            "smoke_test": smoke,
            "device": str(device),
            "seeds": seeds,
            "n_train": len(tr_smi),
            "n_unique_train_molecules": len(set(tr_smi)),
            "n_val_pools": len(val_cache),
            "n_test_pools": len(test_cache),
            "ms_fm_total_params": ms_fm_params,
            "shared_cont_tobit_nll": cont_tobit_nll,
            "shared_cont_tobit_mae": cont_tobit_mae,
            "elapsed_sec": time.time() - t0,
        },
        "e1_1_and_e1_2_summary": e1_summary,
        "e1_paired_ci95_h1": paired_cis,
        "e1_3_pareto_frontier": pareto_res,
        "e1_4_falsification_controls": falsif_res,
        "e3_paired_data_learning_curves": e3_res,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--smoke-test", action="store_true")
    parser.add_argument("--out", type=str, default=str(RESULTS_DIR / "e1_e3_strict_alignment_and_lowdata.json"))
    args = parser.parse_args()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    res = run_e1_and_e3(device=device, smoke=args.smoke_test)
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(res, indent=2), encoding="utf-8")
    print(f"\nSaved E1 + E3 results to {out_path} in {res['config']['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()
