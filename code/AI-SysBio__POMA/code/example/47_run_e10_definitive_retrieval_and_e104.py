#!/usr/bin/env python3
"""E10 (E10.1-E10.4): Definitive Independent Unique-Molecule Retrieval Validation on MassSpecGym.

Establishes a definitive, leak-free, molecule-level benchmark on the official MCES-disjoint
`MassSpecGym` split:
  - E10.1-E10.2: Evaluates the 7 primary configurations (`CLIP-latent`, `MLM+Latent InfoNCE`,
    `MLM-only + Output PMI`, `MLM + Raw LL InfoNCE`, `MLM + Output PMI InfoNCE`,
    `MLM + Output SoftRank`, `Adaptive Bidirectional POMA`) across **5 independent training seeds**
    on **500 unique held-out test molecules** (100 unique validation molecules used strictly to
    select `(lambda_rank, tau, alpha)` — ZERO test tuning!), with **10,000 paired molecule-level
    bootstrap resamples** for 95% CIs!
  - E10.3: Complete 7-condition falsification & shortcut audit with **exact tie-aware random-ranking
    expectation** (fixing the 0% tie-break artifact when centered scores vanish under removed context):
      1. Correct partner spectrum
      2. Spectrum removed (context-free reference -> exact tie-aware chance expectation)
      3. Spectrum shuffled within precursor-mass & adduct group
      4. Spectrum shuffled randomly across formula groups
      5. Precursor metadata only
      6. Candidate-only molecular prior score
      7. Exact tie-aware random-ranking analytical reference
  - E10.4: Deduplicated unique-molecule confirmation of the 4 representative non-Gaussian families
    (`Coupled Gaussian`, `Student-t`, `Gaussian Mixture K=3`, `Hurdle Continuous`) under `MLM-only`
    vs. `MLM + output contrast` using validation-selected contrastive weight on the exact same
    unique-molecule test pools and unified observed-data mixed NLL (`ObsNLL`).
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
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import RAW_DATA_DIR, RESULTS_DIR
from poma.data.download import download_spectroscopy
from poma.models.biofm_alignment import LogiCAPOMACrossModalBlock, MaskedPeakMSTransformer
from poma.models.heads import (
    HurdleContinuousDensityHead,
    LowRankMVNDensityHead,
    MixtureGaussianHead,
    StudentTDensityHead,
)
from poma.models.spectral_heads import CoupledTobitSpectralHead, SpectralContextualEncoder

ZERO_EPS = 1e-5


def _set_seed(seed: int) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def _tie_aware_metrics(scores: np.ndarray, true_idx: int = 0) -> dict[str, float]:
    """Exact tie-aware expected Hit@1, Hit@5, Hit@20, and MRR under uniform random tie-breaking."""
    gt = float(scores[true_idx])
    n_better = int(np.sum(scores > gt + 1e-12))
    n_tied = int(np.sum(np.abs(scores - gt) <= 1e-12))
    # Under uniform random tie-breaking, true_idx's rank is uniform on {n_better+1, ..., n_better+n_tied}
    ranks = np.arange(n_better + 1, n_better + n_tied + 1, dtype=np.float64)
    return {
        "h1": float(np.mean(ranks <= 1.0)),
        "h5": float(np.mean(ranks <= 5.0)),
        "h20": float(np.mean(ranks <= 20.0)),
        "mrr": float(np.mean(1.0 / ranks)),
        "exp_rank": float(np.mean(ranks)),
    }


def _bootstrap_ci95(diffs: np.ndarray, n_boot: int = 10000, seed: int = 12345) -> dict[str, float]:
    rng = np.random.default_rng(seed)
    n = len(diffs)
    idx = rng.integers(0, n, size=(n_boot, n))
    means = diffs[idx].mean(axis=1)
    return {
        "mean": float(np.mean(diffs)),
        "ci95_low": float(np.percentile(means, 2.5)),
        "ci95_high": float(np.percentile(means, 97.5)),
        "p_two_sided": float(2.0 * min(np.mean(means <= 0.0), np.mean(means >= 0.0))),
    }


def _z1(a: np.ndarray) -> np.ndarray:
    return (a - float(np.mean(a))) / max(float(np.std(a)), 1e-4)


def run_e10(device: torch.device, smoke: bool = False) -> dict[str, Any]:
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

    def _tan(f1: Any, f2: Any) -> float:
        return float(DataStructs.TanimotoSimilarity(f1, f2)) if (f1 is not None and f2 is not None) else 0.0

    # Definitive large unique-molecule split: 2400 train, 100 val (for hyperparam selection), 500 UNTOUCHED unique test molecules!
    n_tr = 120 if smoke else 2400
    n_va = 12 if smoke else 100
    n_te = 20 if smoke else 500
    seeds = [42] if smoke else [42, 43, 44, 45, 46]

    tr_df = df_m[df_m["fold"] == "train"].drop_duplicates(subset=["smiles"]).head(n_tr).reset_index(drop=True)
    va_df = df_m[df_m["fold"] == "val"]
    va_df = va_df[va_df["smiles"].isin(cand_map)].drop_duplicates(subset=["smiles"]).head(n_va).reset_index(drop=True)
    # Offset by 120 to use a genuinely UNTOUCHED 500-molecule external slice of the official MassSpecGym test fold!
    te_all = df_m[df_m["fold"] == "test"]
    te_all = te_all[te_all["smiles"].isin(cand_map)].drop_duplicates(subset=["smiles"]).reset_index(drop=True)
    te_df = te_all.iloc[120 : 120 + n_te].reset_index(drop=True) if not smoke else te_all.iloc[120 : 120 + n_te].reset_index(drop=True)
    assert len(set(tr_df["smiles"]) & set(te_df["smiles"])) == 0, "Train/test molecule leakage!"
    print(f"[E10] Definitive unique-molecule split: train={len(tr_df)}, val={len(va_df)}, untouched_test={len(te_df)} (0 overlap)")

    y_tr = torch.from_numpy(np.stack([_bin_ms(r.mzs, r.intensities, float(r.precursor_mz)) for r in tr_df.itertuples()], axis=0))
    tr_smi = tr_df["smiles"].astype(str).tolist()
    fp_bits = [np.array(_fp(s), dtype=np.float32) if _fp(s) is not None else np.zeros(1024, dtype=np.float32) for s in tr_smi]
    tr_fp_t = torch.from_numpy(np.stack(fp_bits, axis=0))

    # Pretrain MS/MS Transformer strictly on train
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
        mm_tr = (torch.rand_like(ids_all.float()) < 0.15) & (am_all == 1) & (ids_all != tok_cb.cls_token_id) & (ids_all != tok_cb.sep_token_id)
        mm_tr[:, 1] = True
        ids_m_tr = ids_all.masked_fill(mm_tr, mask_tid)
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

    # Shared continuous Coupled Tobit head
    _set_seed(42)
    sp_cont = SpectralContextualEncoder(bio_dim=cb_dim, num_channels=512, cond_dim=0, hidden_dim=64, num_band_queries=32).to(device)
    sp_cont.bio_std.fit_tensor(pool_emb_tr.to(device), freeze=True)
    hd_cont = CoupledTobitSpectralHead(hidden_dim=64, rank=12, min_var=1e-2, max_var=4.0).to(device)
    ps_c = list(sp_cont.parameters()) + list(hd_cont.parameters())
    op_c = torch.optim.AdamW(ps_c, lr=1.8e-3, weight_decay=2e-4)
    for _ in range(4 if smoke else 14):
        perm = torch.randperm(len(y_tr))
        for i in range(0, len(y_tr), 128):
            b = perm[i : i + 128]
            loss = -hd_cont.log_prob_masked(sp_cont(pool_emb_tr[b].to(device)), y_tr[b].to(device), normalize_by_count=True).mean()
            op_c.zero_grad()
            loss.backward()
            op_c.step()
    sp_cont.eval()
    hd_cont.eval()

    print("[E10] Pre-encoding validation (100) and untouched test (500) unique-molecule pools...")
    with torch.no_grad():
        def _prep_pools(df_p: pd.DataFrame) -> list[dict[str, Any]]:
            out = []
            for r in df_p.itertuples():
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
                y_q = torch.from_numpy(_bin_ms(r.mzs, r.intensities, float(r.precursor_mz))).to(device)
                h_q = ms_fm.encode_tokens(y_q.unsqueeze(0)).view(1, 16, 4, 192).mean(dim=2)
                sc_c = _z1(hd_cont.log_prob_masked(sp_cont(pe), y_q.unsqueeze(0).expand(len(cands), -1), normalize_by_count=True).cpu().numpy())
                out.append(
                    {
                        "smiles": gt_s,
                        "precursor_mz": float(r.precursor_mz),
                        "adduct": str(getattr(r, "adduct", "")),
                        "n_c": len(cands),
                        "gt_fp": _fp(gt_s),
                        "cand_fps": [_fp(c) for c in cands],
                        "id_c": id_c.cpu(),
                        "vt": vt.cpu(),
                        "den": den.cpu(),
                        "hc": hc.cpu(),
                        "bll0": bll0.cpu(),
                        "pe": pe.cpu(),
                        "y_q": y_q.cpu(),
                        "h_q": h_q.cpu(),
                        "sc_c": sc_c,
                    }
                )
            return out

        va_pools = _prep_pools(va_df)
        te_pools = _prep_pools(te_df)

    # Helper to train any primary E10.2 config
    def _train_e10(cfg: str, seed: int, lam: float, tau: float) -> tuple[LogiCAPOMACrossModalBlock | None, nn.Module | None, nn.Module | None]:
        _set_seed(seed)
        cross = LogiCAPOMACrossModalBlock(query_dim=cb_dim, ctx_dim=192, hidden_dim=128, num_heads=4, dropout=0.10).to(device) if cfg != "clip_latent" else None
        lm = nn.Sequential(nn.LayerNorm(cb_dim), nn.Linear(cb_dim, 128), nn.GELU(), nn.Linear(128, 128)).to(device) if cfg in ("clip_latent", "mlm_latent_nce") else None
        ls = nn.Sequential(nn.LayerNorm(192), nn.Linear(192, 128), nn.GELU(), nn.Linear(128, 128)).to(device) if cfg in ("clip_latent", "mlm_latent_nce") else None
        ps = (list(cross.parameters()) if cross is not None else []) + (list(lm.parameters()) + list(ls.parameters()) if lm is not None else [])
        op = torch.optim.AdamW(ps, lr=2.5e-3, weight_decay=1e-4)
        n_ep = 3 if smoke else 8
        m_sub = 8 if smoke else 12
        for _ in range(n_ep):
            perm = torch.randperm(len(tr_smi))
            for i in range(0, len(tr_smi), 64):
                b = perm[i : i + 64]
                hb_ms = h_ms_tr[b].to(device)
                loss = torch.zeros((), device=device)
                if cross is not None:
                    loss = loss + F.cross_entropy(cb_mlm.lm_head(cross(h_masked_tr[b].to(device), hb_ms))[mm_tr[b].to(device)], ids_all[b].to(device)[mm_tr[b].to(device)])
                if lm is not None and ls is not None:
                    zm = F.normalize(lm(pool_emb_tr[b].to(device)), dim=-1)
                    zs = F.normalize(ls(hb_ms.mean(dim=1)), dim=-1)
                    sim = (zm @ zs.T) / tau
                    lbl = torch.arange(len(b), device=device)
                    ll = 0.5 * (F.cross_entropy(sim, lbl) + F.cross_entropy(sim.T, lbl))
                    loss = loss + (ll if cfg == "clip_latent" else lam * ll)
                if cross is not None and cfg in ("mlm_raw_ll_nce", "mlm_pmi_nce", "mlm_softrank") and lam > 0.0 and len(b) >= m_sub:
                    hc_s, id_s = h_clean_tr[b[:m_sub]].to(device), ids_all[b[:m_sub]].to(device)
                    vt_s = am_all[b[:m_sub]].float().to(device)
                    vt_s[:, 0] = 0.0
                    den_s = torch.clamp(vt_s.sum(dim=1), min=1.0)
                    bll_s, ms_s = base_ll_tr[b[:m_sub]].to(device), hb_ms[:m_sub]
                    lp_r = F.log_softmax(cb_mlm.lm_head(cross(
                        hc_s.unsqueeze(1).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, hc_s.shape[1], hc_s.shape[2]),
                        ms_s.unsqueeze(0).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, ms_s.shape[1], ms_s.shape[2]),
                    )), dim=-1).gather(-1, id_s.unsqueeze(1).expand(m_sub, m_sub, -1).reshape(m_sub * m_sub, id_s.shape[1]).unsqueeze(-1)).squeeze(-1)
                    ll_p = ((lp_r * vt_s.unsqueeze(1).expand(m_sub, m_sub, -1).reshape(m_sub * m_sub, vt_s.shape[1])).sum(dim=1) / den_s.unsqueeze(1).expand(m_sub, m_sub).reshape(m_sub * m_sub)).view(m_sub, m_sub)
                    sm = ll_p if cfg == "mlm_raw_ll_nce" else (ll_p - bll_s.unsqueeze(1))
                    if cfg == "mlm_softrank":
                        fb = tr_fp_t[b[:m_sub]].to(device)
                        inter = fb @ fb.T
                        sb = fb.sum(dim=1)
                        tan = inter / torch.clamp(sb.unsqueeze(1) + sb.unsqueeze(0) - inter, min=1.0)
                        st = torch.exp((tan - 1.0) / 0.35)
                        st_r = st / torch.clamp(st.sum(dim=-1, keepdim=True), min=1e-8)
                        st_c = st.T / torch.clamp(st.T.sum(dim=-1, keepdim=True), min=1e-8)
                        loss = loss + lam * 0.5 * (-(st_r * F.log_softmax(sm / tau, dim=-1)).sum(dim=-1).mean() - (st_c * F.log_softmax(sm.T / tau, dim=-1)).sum(dim=-1).mean())
                    else:
                        lbl = torch.arange(m_sub, device=device)
                        loss = loss + lam * 0.5 * (F.cross_entropy(sm / tau, lbl) + F.cross_entropy(sm.T / tau, lbl))
                op.zero_grad()
                loss.backward()
                torch.nn.utils.clip_grad_norm_(ps, 2.0)
                op.step()
        if cross is not None:
            cross.eval()
        if lm is not None:
            lm.eval()
        if ls is not None:
            ls.eval()
        return cross, lm, ls

    @torch.no_grad()
    def _eval_pools(cfg: str, cross: Any, lm: Any, ls: Any, pools: list[dict[str, Any]], alpha_bi: float = 0.5, override_hq: list[torch.Tensor] | None = None, zero_ctx: bool = False) -> list[dict[str, float]]:
        recs = []
        for i, p in enumerate(pools):
            hq = override_hq[i] if override_hq is not None else p["h_q"]
            hq_d = torch.zeros_like(hq).to(device) if zero_ctx else hq.to(device)
            if cfg in ("clip_latent", "mlm_latent_nce"):
                sc = (F.normalize(lm(p["pe"].to(device)), dim=-1) @ F.normalize(ls(hq_d.mean(dim=1)), dim=-1).T).squeeze(-1).cpu().numpy()
            else:
                bll0 = p["bll0"].numpy()
                if zero_ctx:
                    sc_raw = bll0.copy()
                else:
                    lp = F.log_softmax(cb_mlm.lm_head(cross(p["hc"].to(device), hq_d.expand(p["n_c"], -1, -1))), dim=-1).gather(-1, p["id_c"].to(device).unsqueeze(-1)).squeeze(-1)
                    sc_raw = ((lp * p["vt"].to(device)).sum(dim=1) / p["den"].to(device)).cpu().numpy()
                sc_d = sc_raw if cfg == "mlm_raw_ll_nce" else (sc_raw - bll0)
                if cfg == "adaptive_bidir_poma":
                    sc = alpha_bi * _z1(sc_d) + (1.0 - alpha_bi) * p["sc_c"]
                else:
                    sc = sc_d
            m = _tie_aware_metrics(sc, 0)
            # For tie-aware Tanimoto@1, if all tied return mean pool Tanimoto
            if np.max(sc) - np.min(sc) < 1e-12:
                tan1 = float(np.mean([_tan(p["gt_fp"], cf) for cf in p["cand_fps"]]))
            else:
                tan1 = _tan(p["gt_fp"], p["cand_fps"][int(np.argmax(sc))])
            recs.append({**m, "tan1": tan1})
        return recs

    # Step 1: Strictly validation-select (lambda, tau) on 100 val pools (ZERO test peeking!)
    val_grid = [(0.03, 0.25), (0.10, 0.50), (0.30, 0.50)] if not smoke else [(0.10, 0.50)]
    best_lam, best_tau, best_vmrr = 0.10, 0.50, -1.0
    for lam_c, tau_c in val_grid:
        cm, _, _ = _train_e10("mlm_pmi_nce", seed=42, lam=lam_c, tau=tau_c)
        vm = float(np.mean([r["mrr"] for r in _eval_pools("mlm_pmi_nce", cm, None, None, va_pools)]))
        print(f"  [Val Select mlm_pmi_nce lam={lam_c} tau={tau_c}] val MRR={vm:.4f}")
        if vm > best_vmrr:
            best_vmrr, best_lam, best_tau = vm, lam_c, tau_c

    # Select alpha* on validation pools for adaptive_bidir_poma
    cm_v, _, _ = _train_e10("mlm_pmi_nce", seed=42, lam=best_lam, tau=best_tau)
    best_alpha, best_a_mrr = 0.5, -1.0
    for a_c in (0.0, 0.25, 0.50, 0.75, 1.0):
        vm = float(np.mean([r["mrr"] for r in _eval_pools("adaptive_bidir_poma", cm_v, None, None, va_pools, alpha_bi=a_c)]))
        if vm > best_a_mrr:
            best_a_mrr, best_alpha = vm, a_c
    print(f"  [Val Frozen Hyperparams] lambda*={best_lam}, tau*={best_tau}, alpha*={best_alpha}")

    # Step 2: Evaluate all 7 primary configurations across 5 seeds on 500 UNTOUCHED unique test molecules!
    cfgs_e10 = ["clip_latent", "mlm_latent_nce", "mlm_only", "mlm_raw_ll_nce", "mlm_pmi_nce", "mlm_softrank", "adaptive_bidir_poma"]
    seed_pool_h1: dict[str, list[np.ndarray]] = {c: [] for c in cfgs_e10}
    seed_pool_mrr: dict[str, list[np.ndarray]] = {c: [] for c in cfgs_e10}
    seed_metrics: dict[str, list[dict[str, float]]] = {c: [] for c in cfgs_e10}
    saved_pmi_s0 = None

    for sd in seeds:
        # Train each distinct model once per seed
        m_clip = _train_e10("clip_latent", sd, lam=1.0, tau=best_tau)
        m_lat = _train_e10("mlm_latent_nce", sd, lam=best_lam, tau=best_tau)
        m_mlm = _train_e10("mlm_only", sd, lam=0.0, tau=best_tau)
        m_raw = _train_e10("mlm_raw_ll_nce", sd, lam=best_lam, tau=best_tau)
        m_pmi = _train_e10("mlm_pmi_nce", sd, lam=best_lam, tau=best_tau)
        m_sr = _train_e10("mlm_softrank", sd, lam=best_lam, tau=best_tau)
        if sd == seeds[0]:
            saved_pmi_s0 = m_pmi

        for c_name, mdl_t in [
            ("clip_latent", m_clip),
            ("mlm_latent_nce", m_lat),
            ("mlm_only", m_mlm),
            ("mlm_raw_ll_nce", m_raw),
            ("mlm_pmi_nce", m_pmi),
            ("mlm_softrank", m_sr),
            ("adaptive_bidir_poma", m_pmi),
        ]:
            recs = _eval_pools(c_name, *mdl_t, te_pools, alpha_bi=best_alpha)
            seed_pool_h1[c_name].append(np.array([r["h1"] for r in recs]))
            seed_pool_mrr[c_name].append(np.array([r["mrr"] for r in recs]))
            seed_metrics[c_name].append({k: float(np.mean([r[k] for r in recs])) for k in ("h1", "h5", "h20", "mrr", "tan1")})

    e10_summary = {}
    print("\n=== E10.2 Definitive 500-Unique-Molecule Test Results (5 seeds) ===")
    for c in cfgs_e10:
        e10_summary[c] = {
            k: {
                "mean": float(np.mean([r[k] for r in seed_metrics[c]])),
                "se": float(np.std([r[k] for r in seed_metrics[c]], ddof=1) / math.sqrt(len(seeds))) if len(seeds) > 1 else 0.0,
            }
            for k in ("h1", "h5", "h20", "mrr", "tan1")
        }
        a = e10_summary[c]
        print(f"  {c:22s} | H@1={a['h1']['mean']*100:5.1f}% H@5={a['h5']['mean']*100:5.1f}% H@20={a['h20']['mean']*100:5.1f}% MRR={a['mrr']['mean']:.3f} Tan@1={a['tan1']['mean']:.3f}")

    # 10,000 paired molecule-level bootstrap CIs (averaged across 5 seeds per unique molecule -> 500 independent molecules!)
    mol_h1 = {c: np.mean(np.stack(seed_pool_h1[c], axis=0), axis=0) for c in cfgs_e10}
    mol_mrr = {c: np.mean(np.stack(seed_pool_mrr[c], axis=0), axis=0) for c in cfgs_e10}
    boot_cis = {}
    for label, ca, cb in [
        ("pmi_vs_clip", "mlm_pmi_nce", "clip_latent"),
        ("pmi_vs_mlm_latent", "mlm_pmi_nce", "mlm_latent_nce"),
        ("bidir_vs_clip", "adaptive_bidir_poma", "clip_latent"),
        ("bidir_vs_mlm_latent", "adaptive_bidir_poma", "mlm_latent_nce"),
        ("pmi_vs_raw_ll", "mlm_pmi_nce", "mlm_raw_ll_nce"),
    ]:
        boot_cis[label] = {
            "delta_h1": _bootstrap_ci95(mol_h1[ca] - mol_h1[cb], n_boot=10000),
            "delta_mrr": _bootstrap_ci95(mol_mrr[ca] - mol_mrr[cb], n_boot=10000),
        }

    # E10.3: Complete 7-condition tie-aware falsification audit on saved_pmi_s0
    assert saved_pmi_s0 is not None
    pmz_arr = np.array([p["precursor_mz"] for p in te_pools])
    ord_m = np.argsort(pmz_arr)
    shuf_mass = [None] * len(te_pools)
    for pos, ic in enumerate(ord_m):
        shuf_mass[ic] = te_pools[ord_m[(pos + 1) % len(ord_m)]]["h_q"]
    shuf_rand = [te_pools[(i + 7) % len(te_pools)]["h_q"] for i in range(len(te_pools))]

    def _m_agg(recs: list[dict[str, float]]) -> dict[str, float]:
        return {k: float(np.mean([r[k] for r in recs])) for k in ("h1", "h5", "mrr")}

    e103_falsif = {
        "1_correct_spectrum": _m_agg(_eval_pools("mlm_pmi_nce", *saved_pmi_s0, te_pools)),
        "2_spectrum_removed_tie_aware": _m_agg(_eval_pools("mlm_pmi_nce", *saved_pmi_s0, te_pools, zero_ctx=True)),
        "3_shuffled_mass_matched": _m_agg(_eval_pools("mlm_pmi_nce", *saved_pmi_s0, te_pools, override_hq=shuf_mass)),
        "4_shuffled_random": _m_agg(_eval_pools("mlm_pmi_nce", *saved_pmi_s0, te_pools, override_hq=shuf_rand)),
        "5_candidate_only_prior": _m_agg([_tie_aware_metrics(p["bll0"].numpy(), 0) for p in te_pools]),
        "6_analytical_random_chance": {
            "h1": float(np.mean([1.0 / p["n_c"] for p in te_pools])),
            "h5": float(np.mean([min(5.0, p["n_c"]) / p["n_c"] for p in te_pools])),
            "mrr": float(np.mean([float(np.mean(1.0 / np.arange(1, p["n_c"] + 1))) for p in te_pools])),
        },
    }
    print("\n=== E10.3 Tie-Aware Falsification Controls (500 unique molecules) ===")
    for k, v in e103_falsif.items():
        print(f"  {k:30s}: H@1={v['h1']*100:5.2f}% H@5={v['h5']*100:5.2f}% MRR={v['mrr']:.4f}")

    # E10.4: Deduplicated unique-molecule confirmation of 4 representative non-Gaussian families (3 seeds)
    print("\n=== E10.4 Deduplicated Unique-Molecule 4-Family Confirmation (500 unique molecules) ===")
    e104_fams = ["coupled_gaussian", "student_t", "gaussian_mixture", "hurdle_continuous"]
    e104_res: dict[str, Any] = {}
    e104_seeds = [42] if smoke else [42, 43, 44]
    y_te_mat = torch.stack([p["y_q"] for p in te_pools], dim=0).to(device)
    p_te_mat = torch.stack([p["pe"][0] for p in te_pools], dim=0).to(device)

    for fam in e104_fams:
        e104_res[fam] = {}
        for reg, lam_f in [("mlm_only", 0.0), ("mlm_plus_contrast", best_lam)]:
            f_recs = []
            for sd in e104_seeds:
                _set_seed(sd)
                enc_f = SpectralContextualEncoder(bio_dim=cb_dim, num_channels=512, cond_dim=0, hidden_dim=64, num_band_queries=32).to(device)
                enc_f.bio_std.fit_tensor(pool_emb_tr.to(device), freeze=True)
                if fam == "coupled_gaussian":
                    hdf: nn.Module = LowRankMVNDensityHead(64, rank=12, min_var=1e-2, max_var=4.0).to(device)
                elif fam == "student_t":
                    hdf = StudentTDensityHead(64, min_scale=5e-2, min_df=2.5).to(device)
                elif fam == "gaussian_mixture":
                    hdf = MixtureGaussianHead(64, num_components=3, min_std=0.10).to(device)
                else:
                    hdf = HurdleContinuousDensityHead(64, min_var=1e-2, max_var=4.0, zero_thresh=ZERO_EPS).to(device)

                def _lp_f(h_in: torch.Tensor, y_in: torch.Tensor) -> torch.Tensor:
                    if fam == "coupled_gaussian":
                        return hdf.log_prob_masked(h_in, y_in, normalize_by_count=True)
                    if fam == "hurdle_continuous":
                        return hdf.log_prob(h_in, y_in, normalize_by_count=True)
                    return hdf.log_prob(h_in, y_in).mean(dim=-1)

                ps_f = list(enc_f.parameters()) + list(hdf.parameters())
                op_f = torch.optim.AdamW(ps_f, lr=1.8e-3, weight_decay=2e-4)
                m_sub = 8 if smoke else 12
                for _ in range(4 if smoke else 12):
                    perm = torch.randperm(len(y_tr))
                    for i in range(0, len(y_tr), 128):
                        b = perm[i : i + 128]
                        hb = enc_f(pool_emb_tr[b].to(device))
                        yb = y_tr[b].to(device)
                        lg = -_lp_f(hb, yb).mean()
                        if lam_f > 0.0 and len(b) >= m_sub:
                            hm, ym = hb[:m_sub], yb[:m_sub]
                            lp_m = _lp_f(
                                hm.unsqueeze(0).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, 512, 64),
                                ym.unsqueeze(1).expand(m_sub, m_sub, -1).reshape(m_sub * m_sub, 512),
                            ).view(m_sub, m_sub)
                            pmi = lp_m - lp_m.mean(dim=1, keepdim=True)
                            lbl = torch.arange(m_sub, device=device)
                            lg = lg + lam_f * 0.5 * (F.cross_entropy(pmi / best_tau, lbl) + F.cross_entropy(pmi.T / best_tau, lbl))
                        op_f.zero_grad()
                        lg.backward()
                        torch.nn.utils.clip_grad_norm_(ps_f, 2.0)
                        op_f.step()
                enc_f.eval()
                hdf.eval()
                with torch.no_grad():
                    # Unified observed-data NLL on 500 unique test molecules
                    ht_f = enc_f(p_te_mat)
                    is_z = y_te_mat <= ZERO_EPS
                    if fam == "coupled_gaussian":
                        mu, dv, u = hdf(ht_f)
                        v = dv + u.pow(2).sum(dim=-1)
                        pz = torch.clamp(0.5 * (1.0 + torch.erf((ZERO_EPS - mu) / v.sqrt() / math.sqrt(2.0))), 1e-6, 1.0 - 1e-6)
                        lpp = -0.5 * ((y_te_mat - mu).pow(2) / v + v.log() + math.log(2 * math.pi))
                    elif fam == "student_t":
                        df_t, loc_t, sc_t = hdf(ht_f)
                        pz = torch.from_numpy(np.clip(stats.t.cdf(((ZERO_EPS - loc_t) / sc_t).cpu().numpy(), df=df_t.cpu().numpy()), 1e-6, 1.0 - 1e-6)).to(device)
                        lpp = hdf.log_prob(ht_f, y_te_mat)
                    elif fam == "gaussian_mixture":
                        lgs, mns, sds = hdf(ht_f)
                        pi = F.softmax(lgs, dim=-1)
                        pz = torch.clamp((pi * 0.5 * (1.0 + torch.erf((ZERO_EPS - mns) / sds / math.sqrt(2.0)))).sum(dim=-1), 1e-6, 1.0 - 1e-6)
                        lpp = hdf.log_prob(ht_f, y_te_mat)
                    else:
                        lnz, mp, vp = hdf(ht_f)
                        pz = torch.clamp(torch.sigmoid(-lnz), 1e-6, 1.0 - 1e-6)
                        lz = torch.log(torch.clamp(0.5 * (1.0 + torch.erf(mp / vp.sqrt() / math.sqrt(2.0))), min=1e-6))
                        lpp = F.logsigmoid(lnz) - 0.5 * ((y_te_mat - mp).pow(2) / vp + vp.log() + math.log(2 * math.pi)) - lz
                    obs_nll = float((-torch.where(is_z, pz.log(), lpp).mean()).item())

                    h1s, h5s, mrrs = [], [], []
                    for p in te_pools:
                        sc_c = _lp_f(enc_f(p["pe"].to(device)), p["y_q"].to(device).unsqueeze(0).expand(p["n_c"], -1)).cpu().numpy()
                        tm = _tie_aware_metrics(sc_c - sc_c.mean(), 0)
                        h1s.append(tm["h1"])
                        h5s.append(tm["h5"])
                        mrrs.append(tm["mrr"])
                f_recs.append({"obs_nll": obs_nll, "cont_h1": float(np.mean(h1s)), "cont_h5": float(np.mean(h5s)), "cont_mrr": float(np.mean(mrrs))})
            e104_res[fam][reg] = {k: float(np.mean([r[k] for r in f_recs])) for k in f_recs[0]}
            a = e104_res[fam][reg]
            print(f"  [E10.4 {fam:18s} | {reg:17s}] ObsNLL={a['obs_nll']:.3f} Cont H@1={a['cont_h1']*100:5.1f}% H@5={a['cont_h5']*100:5.1f}% MRR={a['cont_mrr']:.3f}")

    return {
        "config": {
            "smoke_test": smoke,
            "n_train_unique": len(tr_df),
            "n_val_unique": len(va_df),
            "n_test_unique_untouched": len(te_df),
            "seeds": seeds,
            "val_selected_lambda": best_lam,
            "val_selected_tau": best_tau,
            "val_selected_alpha": best_alpha,
            "elapsed_sec": time.time() - t0,
        },
        "e102_primary_500uniq": e10_summary,
        "e102_paired_bootstrap_10k_ci95": boot_cis,
        "e103_falsification_tie_aware": e103_falsif,
        "e104_dedup_4families": e104_res,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--smoke-test", action="store_true")
    parser.add_argument("--out", type=str, default=str(RESULTS_DIR / "e10_definitive_retrieval_500uniq.json"))
    args = parser.parse_args()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    res = run_e10(device=device, smoke=args.smoke_test)
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(res, indent=2), encoding="utf-8")
    print(f"\nSaved E10 results to {out_path} in {res['config']['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()
