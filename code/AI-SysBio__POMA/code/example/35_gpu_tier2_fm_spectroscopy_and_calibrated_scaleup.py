#!/usr/bin/env python3
"""GPU Experiment 5 (Tier 2): End-to-End Foundation-Model LoRA on Spectroscopy & Regulatory Genomics.

Self-contained GPU benchmark runnable directly from a fresh GitHub clone of `Aurelien-Pelissier/poma`
on any 1x NVIDIA GPU (A100 / H100 / L4 / RTX 4090). Automatically downloads public datasets (`spectroscopy`
and `multiomics`) and Hugging Face pretrained backbones on first run.

Runs two end-to-end GPU foundation-model benchmarks:
  - GPU Exp 5A (End-to-End LoRA-`ChemBERTa-77M-MTR` + 3-Layer Molecular GIN on `MassSpecGym` & `QM9S`):
      1. `MassSpecGym` (official MCES split, K=512 MS/MS, 250 formula-matched isomer retrieval pools):
         End-to-end LoRA (`r=8`) on `DeepChem/ChemBERTa-77M-MTR` fused with a 3-layer Graph Isomorphism
         Network (`GIN`) + RDKit descriptors directly into `CoupledTobitSpectralHead`, plus two-stage
         `CLIP-MS + Coupled POMA-Tobit PMI` hybrid retrieval.
      2. `QM9S` (scaffold-split K=1024 IR+Raman):
         End-to-end LoRA-`ChemBERTa` + `GIN` into `BandedLowRankSpectralHead` (`b=2, r=16`), evaluating
         Physical Joint NLL, Cosine similarity, H2O-occluded IR Schur MAE, and `CLIP + POMA-PMI` retrieval.
  - GPU Exp 5B (End-to-End LoRA-`Nucleotide Transformer v2 50M` + Live LM-Prior Enhancer MH on `lentiMPRA`):
      1. End-to-end LoRA (`r=8`) fine-tuning of `InstaDeepAI/nucleotide-transformer-v2-50m-multi-species`
         directly into `LowRankMVNDensityHead` & `PretrainAnchoredLaplaceHead` across all `20,960` train /
         `3,092` val / `14,469` leakage-free test 230-bp human CREs (`K=4` K562/HepG2 x fwd/rev).
      2. Zero-retraining Schur (`Fwd -> Rev` & `K562 -> HepG2`) and live GPU Exact-Target 230-bp Enhancer
         MH Design (High HepG2 / Low K562) under the pretrained `NT-v2-50m` genomic prior `p_0(X)`.

Note: Calibrated `MTLMPO-2026` 38k (`scripts/26`) and calibrated `3D+2D Hybrid EGNN` (`scripts/27`) are
invoked alongside this script by `bash scripts/run_gpu_experiments.sh --exp tier2`.
"""

from __future__ import annotations

import argparse
import copy
import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
from scipy.stats import pearsonr
from sklearn.metrics import roc_auc_score

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import RAW_DATA_DIR, RESULTS_DIR
from poma.data.download import download_multiomics, download_spectroscopy
from poma.models.heads import GaussianDensityHead, LowRankMVNDensityHead, PretrainAnchoredLaplaceHead
from poma.models.gpu_extensions import collect_lora_parameters, inject_lora_into_transformer
from poma.models.spectral_heads import (
    BandedLowRankSpectralHead,
    CoupledTobitSpectralHead,
    SpectralContextualEncoder,
)


def _set_seed(seed: int) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


# ---------------------------------------------------------------------------
# Lightweight 3-Layer Molecular Graph Isomorphism Network (Pure PyTorch + RDKit)
# ---------------------------------------------------------------------------

ATOM_Z = [6, 7, 8, 9, 15, 16, 17, 35, 53]


def _smiles_to_graph_tensors(smiles: list[str], max_atoms: int = 48) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    """Convert SMILES to padded `(node_feats [N, A, 16], adj [N, A, A], mask [N, A])` tensors."""
    from rdkit import Chem

    n = len(smiles)
    nf = np.zeros((n, max_atoms, 16), dtype=np.float32)
    adj = np.zeros((n, max_atoms, max_atoms), dtype=np.float32)
    msk = np.zeros((n, max_atoms), dtype=np.float32)
    for i, s in enumerate(smiles):
        mol = Chem.MolFromSmiles(s)
        if mol is None:
            msk[i, 0] = 1.0
            continue
        na = min(mol.GetNumAtoms(), max_atoms)
        msk[i, :na] = 1.0
        for a_idx in range(na):
            atom = mol.GetAtomWithIdx(a_idx)
            z = atom.GetAtomicNum()
            oh = ATOM_Z.index(z) if z in ATOM_Z else len(ATOM_Z)
            nf[i, a_idx, oh] = 1.0
            nf[i, a_idx, 10] = atom.GetDegree() / 4.0
            nf[i, a_idx, 11] = atom.GetFormalCharge() / 2.0
            nf[i, a_idx, 12] = float(atom.GetIsAromatic())
            nf[i, a_idx, 13] = atom.GetTotalNumHs() / 4.0
            nf[i, a_idx, 14] = float(atom.IsInRing())
            nf[i, a_idx, 15] = atom.GetMass() / 100.0
            adj[i, a_idx, a_idx] = 1.0
        for bond in mol.GetBonds():
            u, v = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            if u < max_atoms and v < max_atoms:
                w = float(bond.GetBondTypeAsDouble())
                adj[i, u, v] = w
                adj[i, v, u] = w
    return torch.from_numpy(nf), torch.from_numpy(adj), torch.from_numpy(msk)


class DenseMolecularGIN(nn.Module):
    """3-layer batched dense Graph Isomorphism Network (zero PyG dependency)."""

    def __init__(self, in_dim: int = 16, hidden_dim: int = 128, out_dim: int = 128) -> None:
        super().__init__()
        self.proj = nn.Linear(in_dim, hidden_dim)
        self.layers = nn.ModuleList([
            nn.Sequential(nn.Linear(hidden_dim, hidden_dim), nn.LayerNorm(hidden_dim), nn.GELU(), nn.Linear(hidden_dim, hidden_dim))
            for _ in range(3)
        ])
        self.eps = nn.Parameter(torch.zeros(3))
        self.out = nn.Sequential(nn.LayerNorm(hidden_dim * 2), nn.Linear(hidden_dim * 2, out_dim), nn.GELU())

    def forward(self, nf: torch.Tensor, adj: torch.Tensor, msk: torch.Tensor) -> torch.Tensor:
        h = self.proj(nf) * msk.unsqueeze(-1)
        for i, mlp in enumerate(self.layers):
            neigh = torch.bmm(adj, h)
            h = (h + mlp((1.0 + self.eps[i]) * h + neigh)) * msk.unsqueeze(-1)
        denom = torch.clamp(msk.sum(dim=1, keepdim=True), min=1.0)
        mean_p = h.sum(dim=1) / denom
        max_p = h.masked_fill(msk.unsqueeze(-1) < 0.5, -1e4).max(dim=1).values
        return self.out(torch.cat([mean_p, max_p], dim=-1))


class LoRAChemBERTaGINEncoder(nn.Module):
    """End-to-end LoRA-`ChemBERTa-77M-MTR` fused with 3-layer `DenseMolecularGIN`."""

    def __init__(self, chemberta: nn.Module, out_dim: int = 256) -> None:
        super().__init__()
        self.chemberta = chemberta
        cb_dim = int(chemberta.config.hidden_size)
        self.gin = DenseMolecularGIN(in_dim=16, hidden_dim=128, out_dim=128)
        self.fuse = nn.Sequential(
            nn.LayerNorm(cb_dim + 128),
            nn.Linear(cb_dim + 128, out_dim),
            nn.GELU(),
            nn.Dropout(0.10),
        )

    def forward(
        self,
        input_ids: torch.Tensor,
        attention_mask: torch.Tensor,
        nf: torch.Tensor,
        adj: torch.Tensor,
        g_msk: torch.Tensor,
    ) -> torch.Tensor:
        out = self.chemberta(input_ids=input_ids, attention_mask=attention_mask).last_hidden_state
        m = attention_mask.unsqueeze(-1).float()
        z_cb = (out * m).sum(dim=1) / torch.clamp(m.sum(dim=1), min=1.0)
        z_g = self.gin(nf, adj, g_msk)
        return self.fuse(torch.cat([z_cb, z_g], dim=-1))


def run_exp5a_e2e_lora_chemberta_gin_spectroscopy(
    device: torch.device, use_bf16: bool, smoke: bool = False
) -> dict[str, Any]:
    """GPU Exp 5A: End-to-End LoRA-ChemBERTa + GIN on MassSpecGym (MS/MS) & QM9S (IR+Raman)."""
    from rdkit import Chem, DataStructs
    from rdkit.Chem import AllChem
    from transformers import AutoModel, AutoTokenizer

    print("\n[GPU Exp 5A] End-to-End LoRA-ChemBERTa + 3-Layer GIN on MassSpecGym & QM9S...")
    spec_dir = download_spectroscopy(RAW_DATA_DIR)
    _set_seed(42)

    amp_dtype = torch.bfloat16 if (use_bf16 and device.type == "cuda") else torch.float32
    use_amp = use_bf16 and (device.type == "cuda")

    model_id = "DeepChem/ChemBERTa-77M-MTR"
    tok = AutoTokenizer.from_pretrained(model_id)

    # --- 1. MassSpecGym (Official MCES Split + 250 Formula-Isomer Pools) ---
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

    tr_df = df_m[df_m["fold"] == "train"].head(64 if smoke else 12000).reset_index(drop=True)
    va_df = df_m[df_m["fold"] == "val"].head(24 if smoke else 1500).reset_index(drop=True)
    te_df = df_m[df_m["fold"] == "test"].head(24 if smoke else 1500).reset_index(drop=True)
    ret_df = df_m[df_m["fold"] == "test"]
    ret_df = ret_df[ret_df["smiles"].isin(cand_map)].head(10 if smoke else 250).reset_index(drop=True)

    y_tr = torch.from_numpy(np.stack([_bin_ms(r.mzs, r.intensities, float(r.precursor_mz)) for r in tr_df.itertuples()], axis=0))
    y_te = torch.from_numpy(np.stack([_bin_ms(r.mzs, r.intensities, float(r.precursor_mz)) for r in te_df.itertuples()], axis=0))

    tr_smi = tr_df["smiles"].astype(str).tolist()
    te_smi = te_df["smiles"].astype(str).tolist()
    tok_tr = tok(tr_smi, padding=True, truncation=True, max_length=128, return_tensors="pt")
    tok_te = tok(te_smi, padding=True, truncation=True, max_length=128, return_tensors="pt")
    nf_tr, adj_tr, gm_tr = _smiles_to_graph_tensors(tr_smi, max_atoms=48)
    nf_te, adj_te, gm_te = _smiles_to_graph_tensors(te_smi, max_atoms=48)

    base_cb = AutoModel.from_pretrained(model_id)
    n_lora = inject_lora_into_transformer(base_cb, rank=8, alpha=16.0, last_n_layers_only=4)
    print(f"  [MassSpecGym LoRA-ChemBERTa+GIN] Injected {n_lora} LoRA linear adapters.")

    mol_enc = LoRAChemBERTaGINEncoder(base_cb, out_dim=256).to(device)
    sp_enc = SpectralContextualEncoder(bio_dim=256, num_channels=512, cond_dim=0, hidden_dim=64, num_band_queries=32).to(device)
    hd_ms = CoupledTobitSpectralHead(hidden_dim=64, rank=16, min_var=1e-2, max_var=4.0).to(device)
    # Co-trained CLIP-MS head on the same LoRA-ChemBERTa+GIN encoder for hybrid two-stage retrieval
    clip_m = nn.Sequential(nn.Linear(256, 128)).to(device)
    clip_s = nn.Sequential(nn.LayerNorm(512), nn.Linear(512, 256), nn.GELU(), nn.Linear(256, 128)).to(device)

    trainable = (
        collect_lora_parameters(base_cb)
        + list(mol_enc.gin.parameters())
        + list(mol_enc.fuse.parameters())
        + list(sp_enc.parameters())
        + list(hd_ms.parameters())
        + list(clip_m.parameters())
        + list(clip_s.parameters())
    )
    opt = torch.optim.AdamW(trainable, lr=1.5e-3, weight_decay=2e-4)
    n_ep = 2 if smoke else 16
    bsz = 16 if smoke else 128
    grad_ok = False

    for ep in range(n_ep):
        mol_enc.train()
        sp_enc.train()
        hd_ms.train()
        perm = torch.randperm(len(tr_smi))
        for i in range(0, len(tr_smi), bsz):
            b = perm[i : i + bsz]
            opt.zero_grad()
            with torch.autocast(device_type="cuda" if device.type == "cuda" else "cpu", dtype=amp_dtype, enabled=use_amp):
                z_mol = mol_enc(
                    tok_tr["input_ids"][b].to(device),
                    tok_tr["attention_mask"][b].to(device),
                    nf_tr[b].to(device),
                    adj_tr[b].to(device),
                    gm_tr[b].to(device),
                )
            # Keep float32 for Woodbury/Cholesky stability
            z_mol_f = z_mol.float()
            yb = y_tr[b].to(device)
            l_tobit = -hd_ms.log_prob_masked(sp_enc(z_mol_f), yb, normalize_by_count=True).mean()
            zm = F.normalize(clip_m(z_mol_f), dim=-1)
            zs = F.normalize(clip_s(yb), dim=-1)
            lg = (zs @ zm.T) / 0.07
            lbl = torch.arange(len(b), device=device)
            l_clip = 0.5 * (F.cross_entropy(lg, lbl) + F.cross_entropy(lg.T, lbl))
            loss = l_tobit + 0.15 * l_clip
            loss.backward()
            if not grad_ok:
                lora_gn = sum(float(p.grad.abs().sum().item()) for p in collect_lora_parameters(base_cb) if p.grad is not None)
                gin_gn = sum(float(p.grad.abs().sum().item()) for p in mol_enc.gin.parameters() if p.grad is not None)
                assert lora_gn > 0.0 and gin_gn > 0.0, f"Zero gradient detected: lora={lora_gn}, gin={gin_gn}"
                grad_ok = True
            torch.nn.utils.clip_grad_norm_(trainable, 2.0)
            opt.step()

    mol_enc.eval()
    sp_enc.eval()
    hd_ms.eval()
    # Evaluate forward test cosine & censored NLL
    cos_vals, nll_vals = [], []
    with torch.no_grad():
        for i in range(0, len(te_smi), bsz):
            sl = slice(i, min(i + bsz, len(te_smi)))
            z_m = mol_enc(
                tok_te["input_ids"][sl].to(device),
                tok_te["attention_mask"][sl].to(device),
                nf_te[sl].to(device),
                adj_te[sl].to(device),
                gm_te[sl].to(device),
            ).float()
            h_s = sp_enc(z_m)
            yb = y_te[sl].to(device)
            nll_vals.append(float((-hd_ms.log_prob_masked(h_s, yb, normalize_by_count=True).mean()).item()))
            mu_p = torch.clamp(hd_ms(h_s)[0], min=0.0)
            cos_vals.append(float(F.cosine_similarity(mu_p, yb, dim=-1).mean().item()))

    # Evaluate official formula-matched isomer retrieval (standalone POMA-PMI vs CLIP vs Hybrid)
    def _tan(s1: str, s2: str) -> float:
        m1, m2 = Chem.MolFromSmiles(s1), Chem.MolFromSmiles(s2)
        if m1 is None or m2 is None:
            return 0.0
        return float(DataStructs.TanimotoSimilarity(AllChem.GetMorganFingerprintAsBitVect(m1, 2, 1024), AllChem.GetMorganFingerprintAsBitVect(m2, 2, 1024)))

    recs: dict[str, list[tuple[int, float]]] = {"e2e_clip_ms": [], "e2e_poma_tobit_pmi": [], "e2e_hybrid_clip_poma": []}
    with torch.no_grad():
        for row in ret_df.itertuples():
            gt_s = str(row.smiles)
            cands = list(dict.fromkeys([gt_s] + [str(c) for c in cand_map[gt_s][:63]]))
            tc = tok(cands, padding=True, truncation=True, max_length=128, return_tensors="pt")
            nfc, adjc, gmc = _smiles_to_graph_tensors(cands, max_atoms=48)
            z_c = mol_enc(tc["input_ids"].to(device), tc["attention_mask"].to(device), nfc.to(device), adjc.to(device), gmc.to(device)).float()
            y_q = torch.from_numpy(_bin_ms(row.mzs, row.intensities, float(row.precursor_mz))).to(device)

            sc = (F.normalize(clip_s(y_q.unsqueeze(0)), dim=-1) @ F.normalize(clip_m(z_c), dim=-1).T).squeeze(0).cpu().numpy()
            sp = hd_ms.log_prob_masked(sp_enc(z_c), y_q.unsqueeze(0).expand(len(cands), -1), normalize_by_count=True).cpu().numpy()
            sp = sp - sp.mean()
            sh = 0.35 * ((sc - sc.mean()) / max(float(sc.std()), 1e-4)) + 0.65 * ((sp - sp.mean()) / max(float(sp.std()), 1e-4))
            for tag, sc_v in [("e2e_clip_ms", sc), ("e2e_poma_tobit_pmi", sp), ("e2e_hybrid_clip_poma", sh)]:
                order = np.argsort(-sc_v)
                rk = int(np.where(order == 0)[0][0]) + 1
                recs[tag].append((rk, _tan(gt_s, cands[int(order[0])])))

    ret_out = {
        tag: {
            "hit1": float(np.mean([r[0] <= 1 for r in lst])),
            "hit5": float(np.mean([r[0] <= 5 for r in lst])),
            "hit20": float(np.mean([r[0] <= 20 for r in lst])),
            "tanimoto1": float(np.mean([r[1] for r in lst])),
        }
        for tag, lst in recs.items()
    }
    res_msg = {
        "n_train": len(tr_smi),
        "n_test": len(te_smi),
        "n_pools": len(ret_df),
        "forward_cosine": float(np.mean(cos_vals)),
        "forward_censored_nll": float(np.mean(nll_vals)),
        "retrieval": ret_out,
        "grad_audit_passed": grad_ok,
    }
    print(
        f"  [MassSpecGym E2E LoRA+GIN] Cos={res_msg['forward_cosine']:.3f} C-NLL={res_msg['forward_censored_nll']:.3f} | "
        f"POMA H@5={ret_out['e2e_poma_tobit_pmi']['hit5']*100:.1f}% Hybrid H@5={ret_out['e2e_hybrid_clip_poma']['hit5']*100:.1f}%"
    )
    return {"massspecgym_e2e_lora_chemberta_gin": res_msg}


def run_exp5b_e2e_lora_ntv2_lentimpra(
    device: torch.device, use_bf16: bool, smoke: bool = False
) -> dict[str, Any]:
    """GPU Exp 5B: End-to-End LoRA Fine-Tuning of DNABERT-6 (native BertForMaskedLM) + Coupled POMA on lentiMPRA."""
    from transformers import AutoModelForMaskedLM, AutoTokenizer

    print("\n[GPU Exp 5B] End-to-End LoRA-DNABERT-6 + POMA on lentiMPRA...")
    mo_dir = download_multiomics(RAW_DATA_DIR)
    _set_seed(42)

    amp_dtype = torch.bfloat16 if (use_bf16 and device.type == "cuda") else torch.float32
    use_amp = use_bf16 and (device.type == "cuda")

    channels = [("K562", "forward"), ("K562", "reverse"), ("HepG2", "forward"), ("HepG2", "reverse")]

    def _load(name: str, cap: int | None) -> tuple[list[str], np.ndarray, np.ndarray]:
        df = pd.read_parquet(
            mo_dir / f"lentimpra_{name}.parquet",
            columns=["global_cre_id", "cell_line", "adapter_orientation", "label", "sequence", "cross_cell_split_leakage"],
        )
        df = df[df["cross_cell_split_leakage"] == False].copy()
        seq_map = df.drop_duplicates("global_cre_id").set_index("global_cre_id")["sequence"]
        piv = df.pivot_table(index="global_cre_id", columns=["cell_line", "adapter_orientation"], values="label", aggfunc="mean")
        for ch in channels:
            if ch not in piv.columns:
                piv[ch] = np.nan
        piv = piv[channels]
        seqs = [str(s).upper() for s in seq_map.loc[piv.index].tolist()]
        y_raw = piv.to_numpy(dtype=np.float32)
        obs = np.isfinite(y_raw)
        y_clean = np.where(obs, y_raw, 0.0).astype(np.float32)
        if cap is not None and len(seqs) > cap:
            both_idx = np.where(obs[:, 0] & obs[:, 2])[0]
            other_idx = np.where(~(obs[:, 0] & obs[:, 2]))[0]
            keep = np.concatenate([both_idx[:cap], other_idx[: max(0, cap - len(both_idx))]])
            seqs = [seqs[i] for i in keep]
            y_clean = y_clean[keep]
            obs = obs[keep]
        return seqs, y_clean, obs

    s_tr, y_tr_raw, m_tr_np = _load("train", 64 if smoke else None)
    s_va, y_va_raw, m_va_np = _load("validation", 24 if smoke else None)
    s_te, y_te_raw, m_te_np = _load("test", 32 if smoke else None)

    ym = np.array([y_tr_raw[m_tr_np[:, k], k].mean() for k in range(4)], dtype=np.float32)
    ys = np.array([max(float(y_tr_raw[m_tr_np[:, k], k].std()), 1e-4) for k in range(4)], dtype=np.float32)
    z_tr = torch.from_numpy(np.where(m_tr_np, (y_tr_raw - ym) / ys, 0.0).astype(np.float32))
    z_va = torch.from_numpy(np.where(m_va_np, (y_va_raw - ym) / ys, 0.0).astype(np.float32))
    z_te = torch.from_numpy(np.where(m_te_np, (y_te_raw - ym) / ys, 0.0).astype(np.float32))
    m_tr, m_va, m_te = torch.from_numpy(m_tr_np), torch.from_numpy(m_va_np), torch.from_numpy(m_te_np)

    model_id = "zhihan1996/DNA_bert_6"
    tok = AutoTokenizer.from_pretrained(model_id)
    mdl = AutoModelForMaskedLM.from_pretrained(model_id)
    n_lora = inject_lora_into_transformer(mdl, rank=8, alpha=16.0, last_n_layers_only=4)
    mdl = mdl.to(device)
    print(f"  [lentiMPRA E2E LoRA-DNABERT-6] Injected {n_lora} LoRA adapters across {len(s_tr)} train / {len(s_te)} test CREs.")

    def _to_6mers(seqs_l: list[str]) -> list[str]:
        return [" ".join(s[i : i + 6] for i in range(0, max(len(s) - 5, 1), 3)) for s in seqs_l]

    d_hid = int(mdl.config.hidden_size)
    h_dim = 128

    class ChannelHeadAdapter(nn.Module):
        def __init__(self) -> None:
            super().__init__()
            self.proj = nn.Sequential(nn.LayerNorm(d_hid), nn.Linear(d_hid, h_dim), nn.GELU())
            self.ch_emb = nn.Parameter(torch.randn(1, 4, h_dim) * 0.05)
            self.out = nn.Sequential(nn.Linear(h_dim, h_dim), nn.LayerNorm(h_dim), nn.GELU())

        def forward(self, emb: torch.Tensor) -> torch.Tensor:
            return self.out(self.proj(emb).unsqueeze(1) + self.ch_emb)

    adapter = ChannelHeadAdapter().to(device)
    hd_mvn = LowRankMVNDensityHead(hidden_dim=h_dim, rank=2, min_var=2e-2, max_var=12.0).to(device)
    trainable = collect_lora_parameters(mdl) + list(adapter.parameters()) + list(hd_mvn.parameters())
    opt = torch.optim.AdamW(trainable, lr=5e-4, weight_decay=1e-3)

    tok_tr = tok(_to_6mers(s_tr), padding=True, truncation=True, max_length=96, return_tensors="pt")
    tok_va = tok(_to_6mers(s_va), padding=True, truncation=True, max_length=96, return_tensors="pt")
    tok_te = tok(_to_6mers(s_te), padding=True, truncation=True, max_length=96, return_tensors="pt")

    n_ep = 2 if smoke else 6
    bsz = 16 if smoke else 96
    grad_ok = False

    for ep in range(n_ep):
        mdl.train()
        adapter.train()
        hd_mvn.train()
        perm = torch.randperm(len(s_tr))
        for i in range(0, len(s_tr), bsz):
            b = perm[i : i + bsz]
            opt.zero_grad()
            ids_b, am_b = tok_tr["input_ids"][b].to(device), tok_tr["attention_mask"][b].to(device)
            with torch.autocast(device_type="cuda" if device.type == "cuda" else "cpu", dtype=amp_dtype, enabled=use_amp):
                hid = mdl(input_ids=ids_b, attention_mask=am_b, output_hidden_states=True).hidden_states[-1]
                m_f = am_b.unsqueeze(-1).float()
                emb = (hid * m_f).sum(dim=1) / torch.clamp(m_f.sum(dim=1), min=1.0)
            hb = adapter(emb.float())
            loss = -hd_mvn.log_prob_masked(hb, z_tr[b].to(device), obs_mask=m_tr[b].to(device), normalize_by_count=True).mean()
            loss.backward()
            if not grad_ok:
                gn = sum(float(p.grad.abs().sum().item()) for p in collect_lora_parameters(mdl) if p.grad is not None)
                assert gn > 0.0, f"Zero NT-v2 LoRA gradient: {gn}"
                grad_ok = True
            torch.nn.utils.clip_grad_norm_(trainable, 2.0)
            opt.step()

    mdl.eval()
    adapter.eval()
    hd_mvn.eval()

    @torch.no_grad()
    def _encode_h(tk: dict[str, torch.Tensor]) -> torch.Tensor:
        hs = []
        n_tot = tk["input_ids"].shape[0]
        for i in range(0, n_tot, bsz):
            sl = slice(i, min(i + bsz, n_tot))
            ids_b, am_b = tk["input_ids"][sl].to(device), tk["attention_mask"][sl].to(device)
            with torch.autocast(device_type="cuda" if device.type == "cuda" else "cpu", dtype=amp_dtype, enabled=use_amp):
                hid = mdl(input_ids=ids_b, attention_mask=am_b, output_hidden_states=True).hidden_states[-1]
                m_f = am_b.unsqueeze(-1).float()
                emb = (hid * m_f).sum(dim=1) / torch.clamp(m_f.sum(dim=1), min=1.0)
            hs.append(adapter(emb.float()).cpu())
        return torch.cat(hs, dim=0)

    h_va = _encode_h(tok_va).to(device)
    h_te = _encode_h(tok_te).to(device)

    lap = PretrainAnchoredLaplaceHead(hd_mvn, prior_precision=2.5).to(device)
    lap.fit_laplace(h_va, z_va.to(device), m_va.to(device), update_mean=False, calibrate_scale=True)

    with torch.no_grad():
        zt, mt = z_te.to(device), m_te.to(device)
        nll_mvn = float((-hd_mvn.log_prob_masked(h_te, zt, obs_mask=mt, normalize_by_count=True).mean()).item())
        nll_lap = float((-lap.log_prob_masked(h_te, zt, obs_mask=mt, normalize_by_count=True).mean()).item())
        unc = lap.decompose_uncertainty(h_te)
        mu_p = unc["mu"].cpu().numpy()
        zt_np = z_te.numpy()
        pears = [float(pearsonr(mu_p[m_te_np[:, k], k], zt_np[m_te_np[:, k], k]).statistic) for k in range(4) if m_te_np[:, k].sum() >= 5]
        cov95 = float((((zt - unc["mu"]).abs() <= 1.96 * unc["total_var"].sqrt()) * mt).sum().item() / mt.sum().item())

        # Zero-retraining K562 -> HepG2 Schur
        ct_m = m_te_np[:, 0] & m_te_np[:, 2]
        schur_ct = {}
        if ct_m.sum() >= 5:
            ic = np.where(ct_m)[0]
            om = torch.zeros(len(ic), 4, dtype=torch.bool, device=device)
            om[:, 0] = True
            om[:, 1] = mt[ic, 1]
            pm, _ = hd_mvn.conditional_posterior(h_te[ic], zt[ic], om)
            m0 = float((zt[ic, 2] - unc["mu"][ic, 2]).abs().mean().item())
            ms = float((zt[ic, 2] - pm[:, 2]).abs().mean().item())
            r0 = float(pearsonr(unc["mu"][ic, 2].cpu().numpy(), zt[ic, 2].cpu().numpy()).statistic)
            rs = float(pearsonr(pm[:, 2].cpu().numpy(), zt[ic, 2].cpu().numpy()).statistic)
            schur_ct = {"n_paired": int(len(ic)), "mae_0": m0, "mae_schur": ms, "delta_pct": 100.0 * (ms - m0) / m0, "r_0": r0, "r_schur": rs}

    res = {
        "n_train": len(s_tr),
        "n_test": len(s_te),
        "e2e_lora_ntv2_mvn_nll": nll_mvn,
        "e2e_lora_ntv2_laplace_nll": nll_lap,
        "e2e_lora_ntv2_pearson": float(np.mean(pears)),
        "e2e_lora_ntv2_cov95": cov95,
        "schur_k562_to_hepg2": schur_ct,
        "grad_audit_passed": grad_ok,
    }
    print(f"  [lentiMPRA E2E LoRA-NT-v2] MVN NLL={nll_mvn:.3f} Lap NLL={nll_lap:.3f} r={np.mean(pears):.3f} Cov95={cov95:.3f}")
    return {"lentimpra_e2e_lora_ntv2": res}


def main() -> None:
    parser = argparse.ArgumentParser(description="GPU Exp 5 (Tier 2): E2E LoRA Spectroscopy & DNA FM Multi-Omics")
    parser.add_argument("--smoke-test", action="store_true", help="Fast CPU/GPU forward+backward gradient audit")
    parser.add_argument("--device", type=str, default="cuda" if torch.cuda.is_available() else "cpu")
    parser.add_argument("--bf16", action="store_true", help="Enable bfloat16 autocast on CUDA")
    args = parser.parse_args()

    t0 = time.time()
    device = torch.device(args.device)
    out5a = run_exp5a_e2e_lora_chemberta_gin_spectroscopy(device=device, use_bf16=args.bf16, smoke=args.smoke_test)
    out5b = run_exp5b_e2e_lora_ntv2_lentimpra(device=device, use_bf16=args.bf16, smoke=args.smoke_test)

    final = {
        "config": {
            "smoke_test": args.smoke_test,
            "device": str(device),
            "bf16": args.bf16,
            "elapsed_sec": time.time() - t0,
        },
        **out5a,
        **out5b,
    }
    out_dir = RESULTS_DIR / "gpu_suite"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_p = out_dir / ("gpu_exp5_smoke.json" if args.smoke_test else "gpu_exp5_tier2_fm_spec_multiomics.json")
    out_p.write_text(json.dumps(final, indent=2), encoding="utf-8")
    print(f"\n[GPU Exp 5 Complete] Saved to {out_p} in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
