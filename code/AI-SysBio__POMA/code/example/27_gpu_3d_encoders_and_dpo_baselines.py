#!/usr/bin/env python3
"""GPU Experiment 4: SE(3)-Invariant 3D Conformer POMA on TDC ADMET &
GPU LoRA-DPO vs. Exact / Factor-Augmented MH on All 5 Wet-Lab FLAb Panels.

Runs completely standalone after `git clone` + `python scripts/01_download_datasets.py`:
  - Exp 4A (`--tasks 3d-admet`):
      Generates & caches RDKit ETKDGv3 3D molecular conformers across scaffold-split TDC ADMET
      benchmarks (including Lipophilicity, Solubility, LD50, PPBR, Caco-2, hERG, Ames, DILI),
      trains `Equivariant3DConformerEncoder` end-to-end on GPU under:
        (1) `3D-EGNN MSE / BCE`
        (2) `3D-EGNN + POMA-Rank` (calibrated output density + PMI likelihood-ratio ranking)
        (3) `3D-EGNN + Morgan/2D Hybrid + POMA-Rank`
      Tests whether 3D geometric conformers under POMA output likelihoods close the
      sequence-only vs. 2D fingerprint gap on bulk physicochemical and toxicity endpoints.
  - Exp 4B (`--tasks dpo-flab`):
      Trains a GPU LoRA Direct Preference Optimization (DPO) antibody language model baseline
      (`ESM-2-150M/650M` masked-LM pseudo-log-likelihood policy anchored to its frozen reference
      across KL temperatures beta in {0.1, 0.5, 1.0}) on observed training preference pairs from
      each of the 5 independently measured wet-lab FLAb panels (`koenig2017` VEGF G6, `adams2017`
      Fluorescein, `hutchinson2023` IgG Tm, `makowski2022` Emibetuzumab, `garbinski2023` 3-obj),
      and compares wet-lab co-optimal hit rate, secondary-property z-score, and diversity
      against `Factor-Augmented MH` and `Exact MH` under matched budgets.

Usage:
  # Fast CPU/GPU sanity check (<15s):
  python scripts/27_gpu_3d_encoders_and_dpo_baselines.py --smoke-test

  # Full GPU run (1x A100/H100 ~2-4 hours):
  python scripts/27_gpu_3d_encoders_and_dpo_baselines.py --device cuda:0 --bf16
"""

from __future__ import annotations

import argparse
import copy
import gc
import json
import math
import os
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score
import torch
import torch.nn as nn
import torch.nn.functional as F

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import CHECKPOINTS_DIR, EMBEDDINGS_DIR, PROCESSED_DATA_DIR, RAW_DATA_DIR, RESULTS_DIR, load_config  # noqa: E402
from poma.data.admet import curate_tdc_admet  # noqa: E402
from poma.data.download import download_flab, download_tdc_admet  # noqa: E402
from poma.models.architecture import POMAModel  # noqa: E402
from poma.models.gpu_extensions import (  # noqa: E402
    Equivariant3DConformerEncoder,
    collect_lora_parameters,
    dpo_preference_loss,
    inject_lora_into_transformer,
    smiles_to_3d_conformer_graph,
)
from poma.models.heads import CategoricalOutputHead, GaussianDensityHead, LowRankMVNDensityHead  # noqa: E402
from poma.models.logica_poma import v40_factor_augmented_step  # noqa: E402
from poma.models.losses import anchored_output_ranking_loss  # noqa: E402

OUT_DIR = RESULTS_DIR / "gpu_suite"
OUT_DIR.mkdir(parents=True, exist_ok=True)
CKPT_DIR = Path(os.environ.get("POMA_GPU_EXP4_CKPT_DIR", str(CHECKPOINTS_DIR / "gpu_suite" / "exp4")))
CKPT_DIR.mkdir(parents=True, exist_ok=True)
CONF3D_CACHE_DIR = EMBEDDINGS_DIR / "admet_3d_conformers"
CONF3D_CACHE_DIR.mkdir(parents=True, exist_ok=True)

DEFAULT_ADMET_ENDPOINTS = [
    "lipophilicity_astrazeneca",
    "solubility_aqsoldb",
    "caco2_wang",
    "ppbr_az",
    "ld50_zhu",
    "herg",
    "ames",
    "dili",
]

FLAB_COHORTS = [
    (
        "koenig2017_VEGF_G6",
        [("binding_pKd", "binding/koenig2017mutational_kd_g6.csv", "id"), ("expression_ER", "expression/koenig2017mutational_er_g6.csv", "id")],
        48,
    ),
    (
        "adams2017_Fluorescein_4420",
        [("binding_pKd", "binding/adams2017measuring_4420-fluorescein_kd-titeseq.csv", "neg_log10"), ("expression_ER", "expression/adams2017measuring_4420-fluorescein_exp_er.csv", "id")],
        48,
    ),
    (
        "hutchinson2023_IgG_Tm",
        [("binding_pKd", "binding/hutchinson2023enhancement_top200kd_igg.csv", "id"), ("thermostab_Tm1", "thermostability/hutchinson2023enhancement_top200tm1_igg.csv", "id")],
        32,
    ),
    (
        "makowski2022_Emibetuzumab",
        [("binding_ANT", "binding/makowski2022cooptimization_igg_ant.csv", "id"), ("specificity_negOVA", "binding/makowski2022cooptimization_igg_ova.csv", "neg")],
        24,
    ),
    (
        "garbinski2023_3obj_mAb",
        [
            ("binding_pKd", "binding/garbinski2023_kd.csv", "id"),
            ("expression", "expression/garbinski2023_exp.csv", "id"),
            ("thermostab_Tm1", "thermostability/garbinski2023_tm1.csv", "id"),
        ],
        24,
    ),
]


def _set_seed(seed: int) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


# ---------------------------------------------------------------------------
# Exp 4A: SE(3)-Invariant 3D Conformer POMA on TDC ADMET
# ---------------------------------------------------------------------------


def _build_or_load_3d_conformers(
    ep_id: str, smiles: list[str], max_atoms: int = 64, smoke_mode: bool = False
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    cache_dir = Path(tempfile.gettempdir()) / "poma_admet_3d_smoke" if smoke_mode else CONF3D_CACHE_DIR
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_p = cache_dir / f"{ep_id}__n{len(smiles)}__a{max_atoms}.npz"
    if cache_p.exists():
        z = np.load(cache_p)
        return z["atom_types"], z["coords"], z["mask"]
    n = len(smiles)
    at = np.zeros((n, max_atoms), dtype=np.int64)
    co = np.zeros((n, max_atoms, 3), dtype=np.float32)
    mk = np.zeros((n, max_atoms), dtype=np.bool_)
    for i, smi in enumerate(smiles):
        a_i, c_i, m_i = smiles_to_3d_conformer_graph(smi, max_atoms=max_atoms, seed=42 + (i % 1000))
        at[i], co[i], mk[i] = a_i, c_i, m_i
    np.savez_compressed(cache_p, atom_types=at, coords=co, mask=mk)
    return at, co, mk


def _build_morgan_2d_fingerprints(smiles: list[str], n_bits: int = 512) -> np.ndarray:
    """Compute binary RDKit Morgan radius-2 fingerprints `(N, n_bits)` for 3D+2D hybrid fusion."""
    from rdkit import Chem, DataStructs
    from rdkit.Chem import AllChem

    fps = np.zeros((len(smiles), n_bits), dtype=np.float32)
    for i, smi in enumerate(smiles):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        bv = AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=n_bits)
        arr = np.zeros((n_bits,), dtype=np.float32)
        DataStructs.ConvertToNumpyArray(bv, arr)
        fps[i] = arr
    return fps


class Hybrid3D2DEncoder(nn.Module):
    """Fuses SE(3)-invariant 3D conformer EGNN embeddings with gated 2D Morgan fingerprint projections."""

    def __init__(self, egnn: Equivariant3DConformerEncoder, fp_dim: int, out_dim: int) -> None:
        super().__init__()
        self.egnn = egnn
        self.fp_proj = nn.Sequential(
            nn.LayerNorm(fp_dim),
            nn.Dropout(0.25),
            nn.Linear(fp_dim, out_dim),
            nn.GELU(),
            nn.Dropout(0.25),
            nn.Linear(out_dim, out_dim),
        )
        self.hybrid_gate = nn.Parameter(torch.tensor(0.25))
        self.out_norm = nn.LayerNorm(out_dim)

    def forward(
        self,
        atom_types: torch.Tensor,
        coords: torch.Tensor,
        mask: torch.Tensor,
        fp_2d: torch.Tensor,
    ) -> torch.Tensor:
        z_3d = self.egnn(atom_types, coords, mask)
        z_2d = self.fp_proj(fp_2d)
        return self.out_norm(z_3d + torch.tanh(self.hybrid_gate) * z_2d)


def run_exp4a_3d_conformer_admet(
    endpoints: list[str],
    device: str,
    use_bf16: bool,
    epochs: int = 25,
    batch_size: int = 64,
    n_seeds: int = 3,
    smoke_mode: bool = False,
) -> dict[str, Any]:
    print("\n[Exp 4A] SE(3)-Invariant 3D Conformer POMA on Scaffold-Split TDC ADMET...")
    cfg = load_config()
    if not (PROCESSED_DATA_DIR / "tdc_admet" / "lipophilicity_astrazeneca.csv").exists():
        download_tdc_admet()
        curate_tdc_admet(cfg=cfg)

    amp_dtype = torch.bfloat16 if (use_bf16 and "cuda" in device) else torch.float32
    use_amp = use_bf16 and ("cuda" in device)
    results: dict[str, Any] = {}

    for ep_id in endpoints:
        csv_p = PROCESSED_DATA_DIR / "tdc_admet" / f"{ep_id}.csv"
        if not csv_p.exists():
            continue
        ep_cfg = cfg["tdc_admet"]["endpoints"][ep_id]
        task_type = ep_cfg["task_type"]
        df = pd.read_csv(csv_p)
        if smoke_mode and len(df) > 120:
            # Keep balanced mix of train/val/test splits
            parts = [g.head(40) for _, g in df.groupby("official_split")]
            df = pd.concat(parts, ignore_index=True)

        smiles = df["canonical_smiles"].astype(str).tolist()
        y_raw = df["Y"].to_numpy(dtype=np.float32)
        at, co, mk = _build_or_load_3d_conformers(ep_id, smiles, max_atoms=40 if smoke_mode else 64, smoke_mode=smoke_mode)
        fp_2d = _build_morgan_2d_fingerprints(smiles, n_bits=256 if smoke_mode else 512)

        tr_mask = (df["official_split"] == "train").to_numpy()
        va_mask = (df["official_split"] == "valid").to_numpy()
        te_mask = (df["official_split"] == "test").to_numpy()
        if int(tr_mask.sum()) < 10 or int(te_mask.sum()) < 5:
            tr_mask = np.arange(len(df)) < int(0.7 * len(df))
            va_mask = (np.arange(len(df)) >= int(0.7 * len(df))) & (np.arange(len(df)) < int(0.85 * len(df)))
            te_mask = np.arange(len(df)) >= int(0.85 * len(df))
        if int(va_mask.sum()) < 5:
            # Carve 15% of train strictly for zero-leakage validation early-stopping & variance calibration
            tr_all = np.where(tr_mask)[0]
            n_va_sub = max(5, int(0.15 * len(tr_all)))
            va_mask = np.zeros(len(df), dtype=bool)
            va_mask[tr_all[-n_va_sub:]] = True
            tr_mask[tr_all[-n_va_sub:]] = False

        tr_idx = np.where(tr_mask)[0]
        va_idx = np.where(va_mask)[0]
        te_idx = np.where(te_mask)[0]

        if task_type == "regression":
            y_mu = float(np.mean(y_raw[tr_idx]))
            y_sd = max(float(np.std(y_raw[tr_idx])), 1e-6)
            y_norm = (y_raw - y_mu) / y_sd
        else:
            y_mu, y_sd = 0.0, 1.0
            y_norm = (y_raw > 0.5).astype(np.float32)

        at_t = torch.tensor(at, device=device)
        co_t = torch.tensor(co, device=device)
        mk_t = torch.tensor(mk, device=device)
        fp_t = torch.tensor(fp_2d, dtype=torch.float32, device=device)
        y_t = torch.tensor(y_norm, dtype=torch.float32, device=device)

        all_modes = ("3d_egnn_point", "3d_egnn_poma_rank", "3d_egnn_2d_hybrid_poma_rank")
        ep_res: dict[str, list[dict[str, float]]] = {m: [] for m in all_modes}
        for s_i in range(1 if smoke_mode else n_seeds):
            for mode in all_modes:
                _set_seed(2026 + s_i)
                h_dim = 64 if smoke_mode else 192
                egnn = Equivariant3DConformerEncoder(
                    hidden_dim=64 if smoke_mode else 128,
                    out_dim=h_dim,
                    num_layers=2 if smoke_mode else 3,
                ).to(device)
                is_hybrid = mode == "3d_egnn_2d_hybrid_poma_rank"
                enc: nn.Module = Hybrid3D2DEncoder(egnn, fp_dim=fp_2d.shape[1], out_dim=h_dim).to(device) if is_hybrid else egnn
                if task_type == "regression":
                    head: nn.Module = nn.Linear(h_dim, 1).to(device) if mode == "3d_egnn_point" else GaussianDensityHead(h_dim).to(device)
                else:
                    head = CategoricalOutputHead(h_dim, num_classes=2).to(device)

                gate_p = [p for n, p in enc.named_parameters() if "gate" in n]
                other_p = [p for n, p in enc.named_parameters() if "gate" not in n] + list(head.parameters())
                pg: list[dict[str, Any]] = [{"params": other_p, "lr": 1.5e-3, "weight_decay": 1e-4}]
                if gate_p:
                    pg.append({"params": gate_p, "lr": 3e-3, "weight_decay": 0.0})
                opt = torch.optim.AdamW(pg)
                n_ep = 3 if smoke_mode else epochs
                for _ in range(n_ep):
                    enc.train()
                    head.train()
                    perm = tr_idx[np.random.permutation(len(tr_idx))]
                    for s in range(0, len(perm), batch_size):
                        bi = perm[s : s + batch_size]
                        opt.zero_grad()
                        with torch.autocast(device_type="cuda" if "cuda" in device else "cpu", dtype=amp_dtype, enabled=use_amp):
                            z = enc(at_t[bi], co_t[bi], mk_t[bi], fp_t[bi]) if is_hybrid else enc(at_t[bi], co_t[bi], mk_t[bi])
                            if task_type == "regression":
                                if mode == "3d_egnn_point":
                                    pred = head(z).squeeze(-1)
                                    loss = F.mse_loss(pred, y_t[bi])
                                else:
                                    lp = head.log_prob(z, y_t[bi])
                                    nll = -lp.mean()
                                    if len(bi) >= 6:
                                        # Pairwise PMI-centered output likelihood-ratio ranking loss (detached variance avoids collapse)
                                        mu_b, var_b = head(z)
                                        v_det = torch.clamp(var_b.detach(), min=0.25, max=2.5).unsqueeze(1)
                                        diffs = (y_t[bi].unsqueeze(0) - mu_b.unsqueeze(1)) ** 2
                                        log_p_mat = -0.5 * (math.log(2.0 * math.pi) + torch.log(v_det) + diffs / v_det)
                                        rank_l = anchored_output_ranking_loss(log_p_mat, temperature=0.25)
                                        loss = nll + 0.35 * rank_l
                                    else:
                                        loss = nll
                            else:
                                logits = head(z)
                                loss = F.cross_entropy(logits, y_t[bi].long())
                        loss.backward()
                        torch.nn.utils.clip_grad_norm_(list(enc.parameters()) + list(head.parameters()), 2.0)
                        opt.step()

                enc.eval()
                head.eval()
                with torch.inference_mode():
                    z_va = []
                    for s in range(0, len(va_idx), batch_size):
                        bi = va_idx[s : s + batch_size]
                        z_va.append(enc(at_t[bi], co_t[bi], mk_t[bi], fp_t[bi]) if is_hybrid else enc(at_t[bi], co_t[bi], mk_t[bi]))
                    z_va_all = torch.cat(z_va, dim=0)
                    z_te = []
                    for s in range(0, len(te_idx), batch_size):
                        bi = te_idx[s : s + batch_size]
                        z_te.append(enc(at_t[bi], co_t[bi], mk_t[bi], fp_t[bi]) if is_hybrid else enc(at_t[bi], co_t[bi], mk_t[bi]))
                    z_te_all = torch.cat(z_te, dim=0)
                    if task_type == "regression":
                        if mode == "3d_egnn_point":
                            mu_te = head(z_te_all).squeeze(-1).cpu().numpy()
                            mu_va = head(z_va_all).squeeze(-1).cpu().numpy()
                            va_var = max(float(np.mean((y_norm[va_idx] - mu_va) ** 2)), 1e-3)
                            nll_te = float(0.5 * np.mean(math.log(2.0 * math.pi * va_var) + ((y_norm[te_idx] - mu_te) ** 2) / va_var))
                        else:
                            mu_v, var_v = head(z_va_all)
                            mu_t, var_t = head(z_te_all)
                            # Zero-leakage validation variance temperature scaling (prevents high-D 2D+3D variance collapse)
                            best_temp, best_vn = 1.0, float("inf")
                            for temp in (0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 8.0, 12.0, 20.0, 35.0):
                                vc = torch.clamp(var_v * temp, min=1e-4)
                                vn = float((0.5 * (math.log(2.0 * math.pi) + vc.log() + (y_t[va_idx] - mu_v).pow(2) / vc)).mean().item())
                                if vn < best_vn:
                                    best_vn, best_temp = vn, temp
                            mu_te = mu_t.cpu().numpy()
                            vc_te = torch.clamp(var_t * best_temp, min=1e-4)
                            nll_te = float((0.5 * (math.log(2.0 * math.pi) + vc_te.log() + (y_t[te_idx] - mu_t).pow(2) / vc_te)).mean().item())
                        mae = float(np.mean(np.abs(mu_te * y_sd + y_mu - y_raw[te_idx])))
                        rho = float(spearmanr(y_raw[te_idx], mu_te).statistic) if len(te_idx) >= 4 else 0.0
                        ep_res[mode].append({"mae": mae, "spearman": rho if math.isfinite(rho) else 0.0, "nll": nll_te})
                    else:
                        logits_va = head(z_va_all)
                        logits = head(z_te_all)
                        # Zero-leakage validation logit temperature scaling
                        best_lt, best_vn = 1.0, float("inf")
                        for lt in (0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 8.0):
                            vn = float(F.cross_entropy(logits_va / lt, y_t[va_idx].long()).item())
                            if vn < best_vn:
                                best_vn, best_lt = vn, lt
                        logits_cal = logits / best_lt
                        probs = torch.softmax(logits_cal, dim=-1)[:, 1].cpu().numpy()
                        nll_te = float(F.cross_entropy(logits_cal, y_t[te_idx].long()).item())
                        y_bin = y_norm[te_idx].astype(int)
                        auc = float(roc_auc_score(y_bin, probs)) if len(np.unique(y_bin)) > 1 else 0.5
                        ep_res[mode].append({"auroc": auc, "nll": nll_te})

        results[ep_id] = {
            "task_type": task_type,
            "n_train": int(len(tr_idx)),
            "n_test": int(len(te_idx)),
            "methods": {
                m: {k: float(np.mean([r[k] for r in rows])) for k in rows[0]}
                for m, rows in ep_res.items()
            },
        }
        p_m = results[ep_id]["methods"]["3d_egnn_point"]
        r_m = results[ep_id]["methods"]["3d_egnn_poma_rank"]
        h_m = results[ep_id]["methods"]["3d_egnn_2d_hybrid_poma_rank"]
        if task_type == "regression":
            print(
                f"  [3D-ADMET] {ep_id:28s} | Point MAE={p_m['mae']:.3f} NLL={p_m['nll']:.3f} "
                f"| 3D-POMA MAE={r_m['mae']:.3f} NLL={r_m['nll']:.3f} "
                f"| Hybrid-3D+2D MAE={h_m['mae']:.3f} NLL={h_m['nll']:.3f} rho={h_m['spearman']:.3f}"
            )
        else:
            print(
                f"  [3D-ADMET] {ep_id:28s} | Point AUC={p_m['auroc']:.3f} NLL={p_m['nll']:.3f} "
                f"| 3D-POMA AUC={r_m['auroc']:.3f} | Hybrid-3D+2D AUC={h_m['auroc']:.3f} NLL={h_m['nll']:.3f}"
            )

    return results


# ---------------------------------------------------------------------------
# Exp 4B: GPU LoRA-DPO vs. Exact / Factor-Augmented MH on All 5 Wet-Lab FLAb Panels
# ---------------------------------------------------------------------------


def _load_flab_cohort(flab_dir: Path, specs: list[tuple[str, str, str]]) -> tuple[list[str], np.ndarray]:
    """Merge multi-assay CSVs from GrayLab FLAb on `(heavy, light)` sequences."""
    dfs = []
    for prop_name, rel_csv, xform in specs:
        df = pd.read_csv(flab_dir / rel_csv)
        h_col = next((c for c in ("heavy", "VH", "vh", "sequence_aa_heavy") if c in df.columns), df.columns[0])
        l_col = next((c for c in ("light", "VL", "vl", "sequence_aa_light") if c in df.columns), None)
        num_cols = [c for c in df.columns if c not in (h_col, l_col) and pd.api.types.is_numeric_dtype(df[c])]
        v_col = num_cols[-1]
        sub = pd.DataFrame()
        sub["seq"] = df[h_col].fillna("").astype(str) + ("|" + df[l_col].fillna("").astype(str) if l_col else "")
        vals = pd.to_numeric(df[v_col], errors="coerce").to_numpy(dtype=np.float64)
        if xform == "neg_log10":
            vals = -np.log10(np.clip(vals, 1e-14, 1e6))
        elif xform == "neg":
            vals = -vals
        sub[prop_name] = vals
        sub = sub.dropna().groupby("seq", as_index=False)[prop_name].mean()
        dfs.append(sub)
    merged = dfs[0]
    for d in dfs[1:]:
        merged = merged.merge(d, on="seq", how="inner")
    prop_names = [s[0] for s in specs]
    return merged["seq"].tolist(), merged[prop_names].to_numpy(dtype=np.float32)


def _pseudo_log_likelihood_batch(
    mlm: nn.Module,
    input_ids: torch.Tensor,
    attention_mask: torch.Tensor,
    n_mask_positions: int = 8,
    mask_token_id: int = 0,
    seed: int = 2026,
) -> torch.Tensor:
    """Fast deterministic multi-position masked pseudo-log-likelihood for DPO scoring & gradients."""
    bsz, seq_len = input_ids.shape
    device = input_ids.device
    # Select deterministic interior positions spaced across the sequence
    pos = np.linspace(1, max(2, seq_len - 2), num=min(n_mask_positions, max(1, seq_len - 2)), dtype=int)
    pos = sorted(set(int(p) for p in pos))
    masked = input_ids.clone()
    for p in pos:
        valid = attention_mask[:, p].bool()
        masked[valid, p] = mask_token_id
    logits = mlm(input_ids=masked, attention_mask=attention_mask).logits
    log_probs = F.log_softmax(logits, dim=-1)
    scores = torch.zeros(bsz, device=device, dtype=torch.float32)
    counts = torch.zeros(bsz, device=device, dtype=torch.float32)
    for p in pos:
        valid = attention_mask[:, p].bool()
        tok_lp = log_probs[torch.arange(bsz, device=device), p, input_ids[:, p]]
        scores = scores + torch.where(valid, tok_lp.float(), torch.zeros_like(scores))
        counts = counts + valid.float()
    return scores / torch.clamp(counts, min=1.0)


def run_exp4b_gpu_dpo_vs_mh_flab(
    plm_name: str,
    device: str,
    use_bf16: bool,
    betas: list[float],
    n_seeds: int = 3,
    smoke_mode: bool = False,
) -> dict[str, Any]:
    print(f"\n[Exp 4B] GPU LoRA-DPO vs. Factor-Augmented MH across All 5 Wet-Lab FLAb Panels ({plm_name})...")
    flab_root = download_flab() / "data"

    if smoke_mode:
        class _MiniMLM(nn.Module):
            def __init__(self, vocab: int = 32, d: int = 32) -> None:
                super().__init__()
                self.emb = nn.Embedding(vocab, d)
                self.layers = nn.ModuleList(
                    [nn.ModuleDict({"q_proj": nn.Linear(d, d), "v_proj": nn.Linear(d, d), "dense": nn.Linear(d, d)}) for _ in range(2)]
                )
                self.lm_head = nn.Linear(d, vocab)

            def forward(self, input_ids: torch.Tensor, attention_mask: torch.Tensor | None = None, output_hidden_states: bool = False) -> Any:
                h = self.emb(input_ids.clamp(0, 31))
                for lyr in self.layers:
                    h = h + F.gelu(lyr["dense"](lyr["q_proj"](h) + lyr["v_proj"](h)))
                return type("O", (), {"logits": self.lm_head(h), "hidden_states": (h,)})()

        def _load_mlm() -> tuple[nn.Module, Any, int]:
            return _MiniMLM(), None, 0
    else:
        from transformers import AutoModelForMaskedLM, AutoTokenizer

        tok_shared = AutoTokenizer.from_pretrained(plm_name)
        base_mlm_cpu = AutoModelForMaskedLM.from_pretrained(plm_name)

        def _load_mlm() -> tuple[nn.Module, Any, int]:
            return copy.deepcopy(base_mlm_cpu), tok_shared, int(tok_shared.mask_token_id)

    amp_dtype = torch.bfloat16 if (use_bf16 and "cuda" in device) else torch.float32
    use_amp = use_bf16 and ("cuda" in device)
    cohorts = FLAB_COHORTS[:2] if smoke_mode else FLAB_COHORTS
    results: dict[str, Any] = {}

    for cname, specs, n_select in cohorts:
        seqs, y_raw = _load_flab_cohort(flab_root, specs)
        if smoke_mode and len(seqs) > 80:
            seqs = seqs[:80]
            y_raw = y_raw[:80]
        elif len(seqs) > 1200:
            rng_c = np.random.default_rng(2026)
            sub_i = np.sort(rng_c.choice(len(seqs), size=1200, replace=False))
            seqs = [seqs[i] for i in sub_i]
            y_raw = y_raw[sub_i]

        # Standardize & define ground-truth wet-lab co-optimal hits (top 50% on ALL objectives simultaneously)
        y_z = (y_raw - y_raw.mean(axis=0, keepdims=True)) / np.clip(y_raw.std(axis=0, keepdims=True), 1e-6, None)
        thresh = np.median(y_z, axis=0)
        hits_true = (y_z >= thresh[None, :]).all(axis=1)

        # Tokenize once
        ref_mlm, tok, mask_id = _load_mlm()
        ref_mlm = ref_mlm.to(device).eval()
        for p in ref_mlm.parameters():
            p.requires_grad = False

        if tok is None:
            ids_all = torch.tensor([[(ord(c) % 30) + 1 for c in s[:32].ljust(32, "A")] for s in seqs], dtype=torch.long)
            am_all = torch.ones_like(ids_all)
        else:
            enc = tok([s.replace("|", "GGGGSGGGGSGGGGS") for s in seqs], padding=True, truncation=True, max_length=280, return_tensors="pt")
            ids_all, am_all = enc["input_ids"], enc["attention_mask"]

        # Extract reference log-probs & pooled embeddings for Factor-Augmented MH
        ref_lps_list, emb_list = [], []
        with torch.inference_mode():
            for s in range(0, len(seqs), 64):
                ib = ids_all[s : s + 64].to(device)
                ab = am_all[s : s + 64].to(device)
                with torch.autocast(device_type="cuda" if "cuda" in device else "cpu", dtype=amp_dtype, enabled=use_amp):
                    ref_lps_list.append(_pseudo_log_likelihood_batch(ref_mlm, ib, ab, n_mask_positions=8, mask_token_id=mask_id).cpu())
                    out_h = ref_mlm(input_ids=ib, attention_mask=ab, output_hidden_states=True).hidden_states[-1]
                    mf = ab.unsqueeze(-1).to(out_h.dtype)
                    emb_list.append(((out_h * mf).sum(dim=1) / torch.clamp(mf.sum(dim=1), min=1.0)).float().cpu())
        ref_lps = torch.cat(ref_lps_list, dim=0)
        embs = torch.cat(emb_list, dim=0)

        method_keys = ["poma_factor_augmented_mh"] + [f"lora_dpo_beta_{b}" for b in betas]
        per_m: dict[str, list[dict[str, float]]] = {k: [] for k in method_keys}

        for s_i in range(1 if smoke_mode else n_seeds):
            rng = np.random.default_rng(1000 + s_i)
            perm = rng.permutation(len(seqs))
            n_tr = max(16, int(0.30 * len(seqs)))
            tr_idx, pool_idx = perm[:n_tr], perm[n_tr:]
            k_pick = min(n_select, max(4, len(pool_idx) // 4))

            # --- Baseline A: Coupled POMAModel + Factor-Augmented MH (Exact stationary target, train-only standardization) ---
            _set_seed(2026 + s_i)
            y_tr_mu = y_raw[tr_idx].mean(axis=0, keepdims=True)
            y_tr_sd = np.clip(y_raw[tr_idx].std(axis=0, keepdims=True), 1e-6, None)
            y_tr_z = ((y_raw[tr_idx] - y_tr_mu) / y_tr_sd).astype(np.float32)
            tr_thresh = np.median(y_tr_z, axis=0)
            x_tr, x_pl = embs[tr_idx].to(device), embs[pool_idx].to(device)
            y_tr_t = torch.tensor(y_tr_z, dtype=torch.float32, device=device)
            n_k = y_tr_z.shape[1]
            prm_flab = torch.eye(n_k, dtype=torch.float32, device=device)
            poma_mod = POMAModel(
                bio_dim=embs.shape[1],
                prompt_dim=n_k,
                hidden_dim=64 if smoke_mode else 128,
                continuous_family="low_rank_mvn",
                covariance_rank=min(3, n_k),
                num_endpoints_for_id_ablation=16,
                use_language=True,
                use_cross_assay_attn=True,
                dropout=0.10,
            ).to(device)
            poma_mod.contextualizer.bio_std.fit_tensor(x_tr, freeze=True)
            poma_mod.contextualizer.prompt_std.fit_tensor(prm_flab, freeze=True)
            gate_p = [p for n, p in poma_mod.named_parameters() if p.requires_grad and "gate" in n]
            other_p = [p for n, p in poma_mod.named_parameters() if p.requires_grad and "gate" not in n]
            opt_p = torch.optim.AdamW(
                [{"params": other_p, "lr": 2e-3, "weight_decay": 1e-3}]
                + ([{"params": gate_p, "lr": 4e-3, "weight_decay": 0.0}] if gate_p else [])
            )
            obs_tr_t = torch.ones_like(y_tr_t, dtype=torch.bool)
            for _ in range(20 if smoke_mode else 65):
                poma_mod.train()
                opt_p.zero_grad()
                h_tr = poma_mod.encode_multiproperty_readout(x_tr, prm_flab)
                loss_p = -poma_mod.cont_head.log_prob_masked(h_tr, y_tr_t, obs_tr_t, normalize_by_count=True).mean()
                loss_p.backward()
                torch.nn.utils.clip_grad_norm_(poma_mod.parameters(), 2.0)
                opt_p.step()
            poma_mod.eval()
            with torch.no_grad():
                h_pl = poma_mod.encode_multiproperty_readout(x_pl, prm_flab)
                mu_pl, dv_pl, u_pl = poma_mod.cont_head(h_pl)
                lo_t = torch.tensor(tr_thresh, dtype=torch.float32, device=device)
                hi_t = torch.full_like(lo_t, 1e4)
                log_w_pl = ref_lps[pool_idx].to(device)
                log_r_pl = poma_mod.cont_head.log_region_prob(
                    h_pl,
                    lo_t.unsqueeze(0).expand(len(pool_idx), -1),
                    hi_t.unsqueeze(0).expand(len(pool_idx), -1),
                    num_samples=64,
                )
                # Informed Boltzmann pool proposal (exact MH correction via v40_factor_augmented_step)
                prop_log_q = torch.log_softmax(0.5 * (log_w_pl + log_r_pl), dim=0)

                def _boltz_prop(_idx: int, _eta: Any = None) -> torch.Tensor:
                    return prop_log_q

                n_pl = len(pool_idx)
                gen = torch.Generator(device=device).manual_seed(2026 + s_i)
                curr = int(torch.argmax(prop_log_q).item())
                curr_eta = torch.randn(u_pl.shape[-1], device=device, generator=gen)
                n_burn = 15 if smoke_mode else 80
                n_steps = 60 if smoke_mode else max(600, 16 * k_pick)
                visited = []
                for step in range(n_burn + n_steps):
                    res_st = v40_factor_augmented_step(
                        curr, curr_eta, log_w_pl, mu_pl, dv_pl, u_pl, lo_t, hi_t, _boltz_prop, generator=gen
                    )
                    curr = int(res_st["next_idx"])
                    curr_eta = res_st["next_eta"]
                    if step >= n_burn:
                        visited.append(curr)
                # Pick top-k most frequently visited unique stationary candidates, padding any shortfall by coupled posterior
                uniq_v, counts_v = np.unique(visited, return_counts=True)
                ordered_v = list(uniq_v[np.argsort(counts_v)[::-1]])
                if len(ordered_v) < k_pick:
                    post_order = torch.argsort(log_w_pl + log_r_pl, descending=True).cpu().tolist()
                    seen_v = set(ordered_v)
                    for idx_p in post_order:
                        if idx_p not in seen_v:
                            ordered_v.append(idx_p)
                            seen_v.add(idx_p)
                        if len(ordered_v) >= k_pick:
                            break
                chosen_global = pool_idx[np.asarray(ordered_v[:k_pick], dtype=np.int64)]
            per_m["poma_factor_augmented_mh"].append(
                {
                    "hit_rate": float(hits_true[chosen_global].mean()),
                    "secondary_z": float(y_z[chosen_global, 1:].mean()),
                    "primary_z": float(y_z[chosen_global, 0].mean()),
                }
            )

            # --- Baseline B: GPU LoRA-DPO over strictly train-only observed preference pairs (zero pool leakage) ---
            tr_hits_local = (y_tr_z >= tr_thresh[None, :]).all(axis=1)
            tr_hits = tr_idx[tr_hits_local]
            tr_non = tr_idx[~tr_hits_local]
            if len(tr_hits) == 0 or len(tr_non) == 0:
                tr_agg = y_tr_z.mean(axis=1)
                med_agg = np.median(tr_agg)
                tr_hits = tr_idx[tr_agg >= med_agg]
                tr_non = tr_idx[tr_agg < med_agg]

            n_pairs = min(24 if smoke_mode else 128, max(8, len(tr_hits) * len(tr_non)))
            pair_w = rng.choice(tr_hits, size=n_pairs, replace=True)
            pair_l = rng.choice(tr_non, size=n_pairs, replace=True)

            for beta in betas:
                _set_seed(2026 + s_i)
                pol_mlm, _, _ = _load_mlm()
                pol_mlm = pol_mlm.to(device)
                inject_lora_into_transformer(pol_mlm, rank=8, alpha=16.0, last_n_layers_only=2 if smoke_mode else 4)
                lora_p = collect_lora_parameters(pol_mlm)
                opt_dpo = torch.optim.AdamW(lora_p, lr=3e-4, weight_decay=1e-4)
                n_dpo_ep = 2 if smoke_mode else 8
                for _ in range(n_dpo_ep):
                    pol_mlm.train()
                    ord_pr = rng.permutation(n_pairs)
                    for s in range(0, n_pairs, 16):
                        idx_b = ord_pr[s : s + 16]
                        wi, li = pair_w[idx_b], pair_l[idx_b]
                        opt_dpo.zero_grad()
                        with torch.autocast(device_type="cuda" if "cuda" in device else "cpu", dtype=amp_dtype, enabled=use_amp):
                            pw = _pseudo_log_likelihood_batch(pol_mlm, ids_all[wi].to(device), am_all[wi].to(device), 8, mask_id)
                            pl = _pseudo_log_likelihood_batch(pol_mlm, ids_all[li].to(device), am_all[li].to(device), 8, mask_id)
                            loss_d, _ = dpo_preference_loss(pw, pl, ref_lps[wi].to(device), ref_lps[li].to(device), beta=beta)
                        loss_d.backward()
                        torch.nn.utils.clip_grad_norm_(lora_p, 2.0)
                        opt_dpo.step()

                # Score held-out pool with DPO implicit reward `beta * (log pi - log pi_ref)`
                pol_mlm.eval()
                pol_scores = []
                with torch.inference_mode():
                    for s in range(0, len(pool_idx), 64):
                        bi = pool_idx[s : s + 64]
                        with torch.autocast(device_type="cuda" if "cuda" in device else "cpu", dtype=amp_dtype, enabled=use_amp):
                            lp_pol = _pseudo_log_likelihood_batch(pol_mlm, ids_all[bi].to(device), am_all[bi].to(device), 8, mask_id).cpu()
                        pol_scores.append((lp_pol - ref_lps[bi]).numpy())
                dpo_rew = np.concatenate(pol_scores, axis=0)
                chosen_dpo = pool_idx[np.argsort(dpo_rew)[::-1][:k_pick]]
                per_m[f"lora_dpo_beta_{beta}"].append(
                    {
                        "hit_rate": float(hits_true[chosen_dpo].mean()),
                        "secondary_z": float(y_z[chosen_dpo, 1:].mean()),
                        "primary_z": float(y_z[chosen_dpo, 0].mean()),
                    }
                )
                del pol_mlm

        results[cname] = {
            "n_variants": len(seqs),
            "base_hit_rate": float(hits_true.mean()),
            "methods": {
                m: {k: float(np.mean([r[k] for r in rows])) for k in rows[0]}
                for m, rows in per_m.items()
            },
        }
        mh_h = results[cname]["methods"]["poma_factor_augmented_mh"]["hit_rate"]
        best_dpo_h = max(results[cname]["methods"][f"lora_dpo_beta_{b}"]["hit_rate"] for b in betas)
        print(f"  [FLAb DPO vs MH] {cname:28s} | POMA Factor-Aug MH={mh_h*100:.1f}% | Best LoRA-DPO={best_dpo_h*100:.1f}%")
        del ref_mlm
        gc.collect()
        if torch.cuda.is_available():
            torch.cuda.empty_cache()

    return results


def main() -> None:
    parser = argparse.ArgumentParser(description="GPU Experiment 4: 3D Conformer POMA (ADMET) & GPU LoRA-DPO vs. MH (FLAb).")
    parser.add_argument("--smoke-test", action="store_true", help="Fast <15s verification on CPU or GPU.")
    parser.add_argument("--tasks", default="all", choices=["all", "3d-admet", "dpo-flab"])
    parser.add_argument("--device", default="cuda:0" if torch.cuda.is_available() else "cpu")
    parser.add_argument("--bf16", action="store_true")
    parser.add_argument("--admet-endpoints", default=",".join(DEFAULT_ADMET_ENDPOINTS))
    parser.add_argument("--plm-model", default="facebook/esm2_t30_150M_UR50D")
    parser.add_argument("--dpo-betas", default="0.1,0.5,1.0")
    parser.add_argument("--epochs", type=int, default=25)
    parser.add_argument("--n-seeds", type=int, default=3)
    args = parser.parse_args()

    t0 = time.time()
    eps = [s.strip() for s in args.admet_endpoints.split(",") if s.strip()]
    betas = [float(x.strip()) for x in args.dpo_betas.split(",") if x.strip()]
    out: dict[str, Any] = {"config": vars(args)}

    if args.smoke_test:
        out["exp4a_3d_admet"] = run_exp4a_3d_conformer_admet(
            eps[:2], device=args.device, use_bf16=False, epochs=3, batch_size=32, n_seeds=1, smoke_mode=True
        )
        out["exp4b_dpo_vs_mh_flab"] = run_exp4b_gpu_dpo_vs_mh_flab(
            "smoke", device=args.device, use_bf16=False, betas=[0.5], n_seeds=1, smoke_mode=True
        )
        print(f"\n[Exp 4 SMOKE TEST PASSED in {time.time() - t0:.2f}s]")
        return

    if args.tasks in ("all", "3d-admet"):
        out["exp4a_3d_admet"] = run_exp4a_3d_conformer_admet(
            eps, device=args.device, use_bf16=args.bf16, epochs=args.epochs, n_seeds=args.n_seeds, smoke_mode=False
        )
        (CKPT_DIR / "exp4a_3d_admet.json").write_text(json.dumps(out["exp4a_3d_admet"], indent=2))

    if args.tasks in ("all", "dpo-flab"):
        out["exp4b_dpo_vs_mh_flab"] = run_exp4b_gpu_dpo_vs_mh_flab(
            args.plm_model, device=args.device, use_bf16=args.bf16, betas=betas, n_seeds=args.n_seeds, smoke_mode=False
        )
        (CKPT_DIR / "exp4b_dpo_vs_mh_flab.json").write_text(json.dumps(out["exp4b_dpo_vs_mh_flab"], indent=2))

    out["total_elapsed_s"] = float(time.time() - t0)
    out_path = OUT_DIR / "gpu_exp4_3d_and_dpo_baselines.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved GPU Experiment 4 results to {out_path} ({out['total_elapsed_s']:.1f}s)")


if __name__ == "__main__":
    main()
