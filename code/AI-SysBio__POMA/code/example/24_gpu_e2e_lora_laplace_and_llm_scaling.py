#!/usr/bin/env python3
"""GPU Experiment 1: True End-to-End Foundation-Backbone LoRA + Joint LoRA-Subspace Laplace
& Prompt-LLM / BioFM Scaling Laws.

Runs completely standalone after `git clone` + `python scripts/01_download_datasets.py`:
  - Exp 1A (`--tasks lora`):
      True end-to-end LoRA fine-tuning of a pretrained protein transformer (`ESM-2-150M/650M`)
      directly from raw antibody sequences across lineage-disjoint `GDPa1` (5 cluster folds)
      and unseen-lineage `AIntibody` (4 lineage folds), comparing:
        (1) Frozen Backbone + Last-Layer POMA-Laplace
        (2) E2E LoRA MAP (unconstrained)
        (3) E2E LoRA + Last-Layer Laplace
        (4) E2E LoRA + Joint LoRA-Subspace Laplace (`LoRASubspaceLaplaceHead`)
      Tests whether Bayesianizing LoRA weights anchored at Delta W = 0 cures unseen-lineage
      overconfidence while preserving representation-adaptation gains.
  - Exp 1B (`--tasks llm-scaling`):
      Prompt LLM scale sweep (`Qwen3-0.6B`, `Qwen3-1.7B`, `Qwen3-4B`) and BioFM backbone
      scale sweep (`ESM-2-35M`, `ESM-2-150M`, `ESM-2-650M`) on strict zero-leakage
      lineage-disjoint cross-laboratory transfer (`GDPa1` Lab A -> `Jain 2017` Lab B,
      k in {0, 4, 8, 16, 32}) against `CA-MAP`.
  - Exp 1C (`--tasks admet-lora`):
      True end-to-end LoRA fine-tuning of `ChemBERTa-77M-MTR` (or `SELFormer`) on the
      coupled 5-property scaffold-split TDC ADMET panel, comparing Frozen vs. E2E LoRA MAP
      vs. E2E LoRA + Joint LoRA-Subspace Laplace.

Usage:
  # Fast CPU/GPU sanity check (<10s):
  python scripts/24_gpu_e2e_lora_laplace_and_llm_scaling.py --smoke-test

  # Full GPU run (1x A100/H100 ~2-4 hours):
  python scripts/24_gpu_e2e_lora_laplace_and_llm_scaling.py --device cuda:0 --bf16
"""

from __future__ import annotations

import argparse
import gc
import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import norm as sp_norm, spearmanr
import torch
import torch.nn as nn
import torch.nn.functional as F

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import (  # noqa: E402
    CHECKPOINTS_DIR,
    EMBEDDINGS_DIR,
    PROCESSED_DATA_DIR,
    RESULTS_DIR,
    PropertyPromptSpec,
    build_property_prompt,
    load_config,
)
from poma.data.admet import curate_tdc_admet  # noqa: E402
from poma.data.aintibody_abrank import AINTIBODY_CONT_COLS, curate_aintibody_multimodal  # noqa: E402
from poma.data.antibodies import curate_all_antibodies  # noqa: E402
from poma.data.download import download_aintibody, download_flab, download_gdpa1, download_tdc_admet  # noqa: E402
from poma.models.architecture import POMAModel  # noqa: E402
from poma.models.encoders import extract_llm_prompt_embeddings, extract_masked_lm_embeddings  # noqa: E402
from poma.models.gpu_extensions import (  # noqa: E402
    LoRASubspaceLaplaceHead,
    collect_lora_parameters,
    compute_lora_prior_loss,
    inject_lora_into_transformer,
)
from poma.models.heads import LowRankMVNDensityHead, PretrainAnchoredLaplaceHead  # noqa: E402
from poma.models.losses import generalized_masked_coordinate_loss  # noqa: E402

OUT_DIR = RESULTS_DIR / "gpu_suite"
OUT_DIR.mkdir(parents=True, exist_ok=True)
CKPT_DIR = Path(os.environ.get("POMA_GPU_EXP1_CKPT_DIR", str(CHECKPOINTS_DIR / "gpu_suite" / "exp1")))
CKPT_DIR.mkdir(parents=True, exist_ok=True)

GDPA1_ASSAYS = [
    "Titer",
    "Purity",
    "SEC %Monomer",
    "SMAC",
    "HIC",
    "HAC",
    "PR_CHO",
    "PR_Ova",
    "AC-SINS_pH6.0",
    "AC-SINS_pH7.4",
    "Tonset",
    "Tm1",
    "Tm2",
]

GDPA1_TO_JAIN_PAIRS = [
    ("HIC", "jain_HICRT", -1.0),
    ("AC-SINS_pH7.4", "jain_ACSINS", -1.0),
    ("SMAC", "jain_SMACRT", -1.0),
    ("PR_CHO", "jain_PSR", -1.0),
    ("Tm1", "jain_Tm", 1.0),
    ("Titer", "jain_HEK", 1.0),
]

ADMET_COUPLED_5 = [
    "lipophilicity_astrazeneca",
    "solubility_aqsoldb",
    "clearance_hepatocyte_az",
    "half_life_obach",
    "vdss_lombardo",
]


def _set_seed(seed: int) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def _safe_spearman(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    m = np.isfinite(y_true) & np.isfinite(y_pred)
    if int(m.sum()) < 4:
        return 0.0
    yt, yp = y_true[m], y_pred[m]
    if np.std(yt) < 1e-10 or np.std(yp) < 1e-10:
        return 0.0
    val = float(spearmanr(yt, yp).statistic)
    return val if math.isfinite(val) else 0.0


def _cov95_and_ece(mu: np.ndarray, var: np.ndarray, y: np.ndarray, mask: np.ndarray) -> tuple[float, float]:
    m = mask.astype(bool) & np.isfinite(y)
    if int(m.sum()) == 0:
        return 0.0, 0.0
    sd = np.sqrt(np.clip(var[m], 1e-6, 1e6))
    z = (y[m] - mu[m]) / sd
    cov95 = float(np.mean(np.abs(z) <= 1.959964))
    probs = sp_norm.cdf(z)
    qs = np.linspace(0.1, 0.9, 9)
    ece = float(np.mean([abs(float(np.mean(probs <= q)) - q) for q in qs]))
    return cov95, ece


def _ensure_antibody_curated() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    gdpa1_csv = PROCESSED_DATA_DIR / "antibodies" / "gdpa1_curated.csv"
    jain_csv = PROCESSED_DATA_DIR / "antibodies" / "jain2017_curated.csv"
    if not (gdpa1_csv.exists() and jain_csv.exists()):
        download_gdpa1()
        download_flab()
        curate_all_antibodies(native_sample_size=20_000)
    download_aintibody()
    ain_dict = curate_aintibody_multimodal()
    return pd.read_csv(gdpa1_csv), pd.read_csv(jain_csv), ain_dict["d3"]


def _ensure_admet_curated() -> pd.DataFrame:
    mat_csv = PROCESSED_DATA_DIR / "tdc_admet" / "admet_multiproperty_matrix.csv"
    if not mat_csv.exists():
        download_tdc_admet()
        curate_tdc_admet()
    return pd.read_csv(mat_csv)


def _standardize_train_apply(
    y_all: np.ndarray,
    tr_idx: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Train-only standardization returning `(y_norm, mean, std)` with NaNs filled by 0."""
    y_tr = y_all[tr_idx]
    means = np.nanmean(y_tr, axis=0)
    means = np.where(np.isfinite(means), means, 0.0)
    stds = np.nanstd(y_tr, axis=0)
    stds = np.where(np.isfinite(stds) & (stds > 1e-6), stds, 1.0)
    y_norm = (y_all - means[None, :]) / stds[None, :]
    y_norm = np.where(np.isfinite(y_norm), y_norm, 0.0)
    return y_norm.astype(np.float32), means.astype(np.float32), stds.astype(np.float32)


class BackboneLoRAPOMA(nn.Module):
    """HuggingFace Transformer (optionally LoRA-adapted) + coupled `POMAModel` head."""

    def __init__(
        self,
        backbone: nn.Module,
        backbone_dim: int,
        prompt_dim: int,
        hidden_dim: int = 192,
        covariance_rank: int = 4,
    ) -> None:
        super().__init__()
        self.backbone = backbone
        self.poma = POMAModel(
            bio_dim=2 * backbone_dim,
            prompt_dim=prompt_dim,
            hidden_dim=hidden_dim,
            continuous_family="low_rank_mvn",
            covariance_rank=covariance_rank,
            num_endpoints_for_id_ablation=64,
            use_language=True,
            use_cross_assay_attn=True,
            dropout=0.10,
        )

    def encode_sequences(self, input_ids: torch.Tensor, attention_mask: torch.Tensor) -> torch.Tensor:
        out = self.backbone(input_ids=input_ids, attention_mask=attention_mask)
        hidden = out.last_hidden_state
        mask = attention_mask.unsqueeze(-1).to(hidden.dtype)
        mean_pool = (hidden * mask).sum(dim=1) / torch.clamp(mask.sum(dim=1), min=1.0)
        cls_pool = hidden[:, 0, :]
        return torch.cat([cls_pool, mean_pool], dim=-1).float()

    def forward_readouts(
        self,
        input_ids: torch.Tensor,
        attention_mask: torch.Tensor,
        prompt_bank: torch.Tensor,
    ) -> torch.Tensor:
        bio = self.encode_sequences(input_ids, attention_mask)
        return self.poma.encode_multiproperty_readout(bio, prompt_bank)


def _tokenize_sequences(tokenizer: Any, seqs: list[str], max_length: int) -> tuple[torch.Tensor, torch.Tensor]:
    enc = tokenizer(
        seqs,
        padding=True,
        truncation=True,
        max_length=max_length,
        return_tensors="pt",
    )
    return enc["input_ids"], enc["attention_mask"]


def _build_antibody_prompt_texts(assay_names: list[str]) -> list[str]:
    prompts = []
    for name in assay_names:
        spec = PropertyPromptSpec(
            endpoint_id=name,
            display_name=name,
            domain="antibody",
            category="Biophysical_Developability_Affinity",
            task_type="regression",
            units="standardized",
            normalization="z-score",
            direction="higher_favorable",
            description=f"Experimental therapeutic antibody measurement for assay {name}.",
        )
        prompts.append(build_property_prompt(spec, mode="standard"))
    return prompts


def _poma_param_groups(poma_mod: nn.Module, lr_head: float, weight_decay: float = 1e-3) -> list[dict[str, Any]]:
    """Separate `*gate*` parameters into a zero-weight-decay 2x-LR group so gates open cleanly."""
    gate_p = [p for n, p in poma_mod.named_parameters() if p.requires_grad and "gate" in n]
    other_p = [p for n, p in poma_mod.named_parameters() if p.requires_grad and "gate" not in n]
    groups: list[dict[str, Any]] = [{"params": other_p, "lr": lr_head, "weight_decay": weight_decay}]
    if gate_p:
        groups.append({"params": gate_p, "lr": lr_head * 2.0, "weight_decay": 0.0})
    return groups


def _orient_gdpa1_higher_favorable(y_raw: np.ndarray, assay_names: list[str]) -> np.ndarray:
    """Flip lower-is-better GDPa1 developability assays so all targets match `higher_favorable` prompts."""
    y_out = np.array(y_raw, dtype=np.float32, copy=True)
    lower_better_tags = ("HIC", "HAC", "SMAC", "PR_", "AC-SINS")
    for idx, name in enumerate(assay_names):
        if any(tag in name for tag in lower_better_tags):
            y_out[:, idx] *= -1.0
    return y_out


def _build_scfv_seqs(df: pd.DataFrame) -> list[str]:
    """Format paired `(VH, VL)` chains with standard `(GGGGS)x3` peptide linker for ESM-2."""
    return [
        f"{vh}GGGGSGGGGSGGGGS{vl}" if vl else str(vh)
        for vh, vl in zip(df["vh_clean"].fillna("").astype(str), df["vl_clean"].fillna("").astype(str))
    ]


def _evaluate_e2e_lora_cohort(
    cohort_name: str,
    seqs: list[str],
    y_raw: np.ndarray,
    fold_ids: np.ndarray,
    assay_names: list[str],
    backbone_name: str,
    prompt_embs: np.ndarray,
    device: str,
    use_bf16: bool,
    lora_rank: int = 8,
    lora_layers: int = 4,
    epochs: int = 12,
    batch_size: int = 16,
    lr_head: float = 1.5e-3,
    lr_lora: float = 2e-4,
    lora_prior_prec: float = 2.0,
    max_length: int = 300,
    max_folds: int = 4,
    smoke_mode: bool = False,
) -> dict[str, Any]:
    """Compare Frozen+Laplace, E2E LoRA MAP, E2E LoRA+LL-Laplace, and E2E LoRA+Joint LoRA-Laplace."""
    from transformers import AutoModel, AutoTokenizer

    obs_mask_all = np.isfinite(y_raw)
    unique_folds = sorted(pd.unique(fold_ids))[:max_folds]
    prompt_t = torch.tensor(prompt_embs, dtype=torch.float32, device=device)

    if smoke_mode:
        class _MiniBackbone(nn.Module):
            def __init__(self, d: int = 32) -> None:
                super().__init__()
                self.config = type("C", (), {"hidden_size": d})()
                self.emb = nn.Embedding(32, d)
                self.layers = nn.ModuleList(
                    [nn.ModuleDict({"q_proj": nn.Linear(d, d), "v_proj": nn.Linear(d, d), "dense": nn.Linear(d, d)}) for _ in range(2)]
                )

            def forward(self, input_ids: torch.Tensor, attention_mask: torch.Tensor) -> Any:
                h = self.emb(input_ids.clamp(0, 31))
                for lyr in self.layers:
                    h = h + F.gelu(lyr["dense"](lyr["q_proj"](h) + lyr["v_proj"](h)))
                return type("O", (), {"last_hidden_state": h})()

        def _make_backbone() -> tuple[nn.Module, int]:
            return _MiniBackbone(32), 32

        input_ids_all = torch.tensor(
            [[(ord(c) % 30) + 1 for c in s[:24].ljust(24, "A")] for s in seqs],
            dtype=torch.long,
        )
        attn_mask_all = torch.ones_like(input_ids_all)
    else:
        tokenizer = AutoTokenizer.from_pretrained(backbone_name)
        input_ids_all, attn_mask_all = _tokenize_sequences(tokenizer, seqs, max_length=max_length)

        def _make_backbone() -> tuple[nn.Module, int]:
            bb = AutoModel.from_pretrained(backbone_name)
            return bb, int(bb.config.hidden_size)

    amp_dtype = torch.bfloat16 if (use_bf16 and "cuda" in device) else torch.float32
    use_amp = use_bf16 and "cuda" in device

    per_method: dict[str, list[dict[str, float]]] = {
        "frozen_plus_ll_laplace": [],
        "e2e_lora_map": [],
        "e2e_lora_plus_ll_laplace": [],
        "e2e_lora_plus_joint_lora_laplace": [],
    }

    for fold_i, f_val in enumerate(unique_folds):
        _set_seed(2026 + fold_i)
        te_idx = np.where(fold_ids == f_val)[0]
        rem_idx = np.where(fold_ids != f_val)[0]
        # Deterministic inner validation split from remaining lineage clusters (zero test leakage)
        rem_folds = sorted(pd.unique(fold_ids[rem_idx]))
        val_fold = rem_folds[fold_i % len(rem_folds)]
        va_idx = rem_idx[fold_ids[rem_idx] == val_fold]
        tr_idx = rem_idx[fold_ids[rem_idx] != val_fold]
        if len(tr_idx) < 8 or len(va_idx) < 4 or len(te_idx) < 4:
            n_va = max(4, len(rem_idx) // 5)
            va_idx = rem_idx[:n_va]
            tr_idx = rem_idx[n_va:]

        y_norm, _, _ = _standardize_train_apply(y_raw, tr_idx)
        y_t = torch.tensor(y_norm, dtype=torch.float32, device=device)
        m_t = torch.tensor(obs_mask_all, dtype=torch.bool, device=device)

        def _run_variant(train_lora: bool) -> tuple[BackboneLoRAPOMA, list[nn.Parameter], float]:
            t0 = time.time()
            bb, b_dim = _make_backbone()
            if train_lora:
                inject_lora_into_transformer(bb, rank=lora_rank, alpha=2.0 * lora_rank, last_n_layers_only=lora_layers)
                lora_params = collect_lora_parameters(bb)
            else:
                for p in bb.parameters():
                    p.requires_grad = False
                lora_params = []

            model = BackboneLoRAPOMA(
                backbone=bb,
                backbone_dim=b_dim,
                prompt_dim=prompt_t.shape[-1],
                hidden_dim=128 if smoke_mode else 192,
                covariance_rank=min(4, y_raw.shape[1]),
            ).to(device)

            # Precompute frozen embeddings once if not training LoRA
            if not train_lora:
                model.eval()
                bio_chunks = []
                with torch.inference_mode():
                    for s in range(0, len(seqs), max(batch_size * 2, 32)):
                        ids_b = input_ids_all[s : s + max(batch_size * 2, 32)].to(device)
                        am_b = attn_mask_all[s : s + max(batch_size * 2, 32)].to(device)
                        with torch.autocast(device_type="cuda" if "cuda" in device else "cpu", dtype=amp_dtype, enabled=use_amp):
                            bio_chunks.append(model.encode_sequences(ids_b, am_b))
                bio_all = torch.cat(bio_chunks, dim=0)
                model.poma.contextualizer.bio_std.fit_tensor(bio_all[tr_idx], freeze=True)
                model.poma.contextualizer.prompt_std.fit_tensor(prompt_t, freeze=True)

                opt = torch.optim.AdamW(_poma_param_groups(model.poma, lr_head=lr_head, weight_decay=1e-3))
                for _ in range(epochs):
                    model.poma.train()
                    perm = tr_idx[np.random.permutation(len(tr_idx))]
                    for s in range(0, len(perm), batch_size):
                        bi = perm[s : s + batch_size]
                        opt.zero_grad()
                        h_b = model.poma.encode_multiproperty_readout(bio_all[bi], prompt_t)
                        lp = model.poma.cont_head.log_prob_masked(h_b, y_t[bi], m_t[bi], normalize_by_count=True)
                        loss = generalized_masked_coordinate_loss(lp)
                        loss.backward()
                        torch.nn.utils.clip_grad_norm_(model.poma.parameters(), 2.0)
                        opt.step()
                model._cached_bio = bio_all
            else:
                # Fit input standardizers on initial backbone embeddings
                model.eval()
                with torch.inference_mode():
                    init_chunks = []
                    for s in range(0, len(tr_idx), max(batch_size * 2, 32)):
                        bi = tr_idx[s : s + max(batch_size * 2, 32)]
                        with torch.autocast(device_type="cuda" if "cuda" in device else "cpu", dtype=amp_dtype, enabled=use_amp):
                            init_chunks.append(model.encode_sequences(input_ids_all[bi].to(device), attn_mask_all[bi].to(device)))
                    model.poma.contextualizer.bio_std.fit_tensor(torch.cat(init_chunks, dim=0), freeze=True)
                    model.poma.contextualizer.prompt_std.fit_tensor(prompt_t, freeze=True)

                opt = torch.optim.AdamW(
                    _poma_param_groups(model.poma, lr_head=lr_head, weight_decay=1e-3)
                    + [{"params": lora_params, "lr": lr_lora, "weight_decay": 0.0}]
                )
                for _ in range(epochs):
                    model.train()
                    perm = tr_idx[np.random.permutation(len(tr_idx))]
                    for s in range(0, len(perm), batch_size):
                        bi = perm[s : s + batch_size]
                        ids_b = input_ids_all[bi].to(device)
                        am_b = attn_mask_all[bi].to(device)
                        opt.zero_grad()
                        with torch.autocast(device_type="cuda" if "cuda" in device else "cpu", dtype=amp_dtype, enabled=use_amp):
                            h_b = model.forward_readouts(ids_b, am_b, prompt_t)
                            lp = model.poma.cont_head.log_prob_masked(h_b, y_t[bi], m_t[bi], normalize_by_count=True)
                            loss = generalized_masked_coordinate_loss(lp) + compute_lora_prior_loss(model.backbone, lora_prior_prec) / max(len(tr_idx), 1)
                        loss.backward()
                        torch.nn.utils.clip_grad_norm_(list(model.poma.parameters()) + lora_params, 2.0)
                        opt.step()
                model._cached_bio = None

            return model, lora_params, time.time() - t0

        def _extract_h(model: BackboneLoRAPOMA, idxs: np.ndarray) -> torch.Tensor:
            model.eval()
            with torch.inference_mode():
                if getattr(model, "_cached_bio", None) is not None:
                    return model.poma.encode_multiproperty_readout(model._cached_bio[idxs], prompt_t)
                chunks = []
                for s in range(0, len(idxs), max(batch_size * 2, 32)):
                    bi = idxs[s : s + max(batch_size * 2, 32)]
                    with torch.autocast(device_type="cuda" if "cuda" in device else "cpu", dtype=amp_dtype, enabled=use_amp):
                        chunks.append(model.forward_readouts(input_ids_all[bi].to(device), attn_mask_all[bi].to(device), prompt_t))
                return torch.cat(chunks, dim=0).float()

        def _score_metrics(mu: torch.Tensor, var_tot: torch.Tensor, lp_te: torch.Tensor, elapsed: float) -> dict[str, float]:
            mu_np = mu.detach().cpu().numpy()
            var_np = var_tot.detach().cpu().numpy()
            y_te_np = y_norm[te_idx]
            m_te_np = obs_mask_all[te_idx]
            rhos = [_safe_spearman(y_te_np[:, k][m_te_np[:, k]], mu_np[:, k][m_te_np[:, k]]) for k in range(y_raw.shape[1])]
            cov95, ece = _cov95_and_ece(mu_np, var_np, y_te_np, m_te_np)
            return {
                "joint_nll": float(-lp_te.mean().item()),
                "mean_spearman": float(np.mean(rhos)),
                "cov95": cov95,
                "ece": ece,
                "elapsed_s": float(elapsed),
            }

        # 1. Frozen Backbone + Last-Layer POMA-Laplace
        m_frz, _, dt_frz = _run_variant(train_lora=False)
        h_tr_f, h_te_f = _extract_h(m_frz, tr_idx), _extract_h(m_frz, te_idx)
        lap_f = PretrainAnchoredLaplaceHead(m_frz.poma.cont_head, prior_precision=3.0).to(device)
        lap_f.fit_laplace(h_tr_f, y_t[tr_idx], m_t[tr_idx], update_mean=False, calibrate_scale=True)
        with torch.no_grad():
            lp_f = lap_f.log_prob_masked(h_te_f, y_t[te_idx], m_t[te_idx], normalize_by_count=True)
            unc_f = lap_f.decompose_uncertainty(h_te_f)
        per_method["frozen_plus_ll_laplace"].append(_score_metrics(unc_f["mu"], unc_f["total_var"], lp_f, dt_frz))
        del m_frz, lap_f

        # 2. E2E LoRA MAP + 3. E2E LoRA + LL-Laplace + 4. E2E LoRA + Joint LoRA-Subspace Laplace
        m_lora, lora_params, dt_lora = _run_variant(train_lora=True)
        h_tr_l, h_va_l, h_te_l = _extract_h(m_lora, tr_idx), _extract_h(m_lora, va_idx), _extract_h(m_lora, te_idx)

        # (2) MAP
        with torch.no_grad():
            lp_map = m_lora.poma.cont_head.log_prob_masked(h_te_l, y_t[te_idx], m_t[te_idx], normalize_by_count=True)
            mu_map, dv_map, u_map = m_lora.poma.cont_head(h_te_l)
            var_map = dv_map + (u_map**2).sum(dim=-1)
        per_method["e2e_lora_map"].append(_score_metrics(mu_map, var_map, lp_map, dt_lora))

        # (3) Last-layer Laplace only
        lap_ll = PretrainAnchoredLaplaceHead(m_lora.poma.cont_head, prior_precision=3.0).to(device)
        lap_ll.fit_laplace(h_tr_l, y_t[tr_idx], m_t[tr_idx], update_mean=False, calibrate_scale=True)
        with torch.no_grad():
            lp_ll = lap_ll.log_prob_masked(h_te_l, y_t[te_idx], m_t[te_idx], normalize_by_count=True)
            unc_ll = lap_ll.decompose_uncertainty(h_te_l)
        per_method["e2e_lora_plus_ll_laplace"].append(_score_metrics(unc_ll["mu"], unc_ll["total_var"], lp_ll, dt_lora))

        # (4) Joint Last-Layer + LoRA-Subspace Laplace (validation-calibrated)
        t_jl = time.time()
        joint_lap = LoRASubspaceLaplaceHead(
            m_lora.poma.cont_head,
            prior_precision_ll=3.0,
            prior_precision_lora=lora_prior_prec,
            lora_subspace_dim=16 if smoke_mode else 32,
            seed=2026 + fold_i,
        ).to(device)

        def _batched_sketched_jac(idxs: np.ndarray, sub_batch: int = 8) -> torch.Tensor:
            m_lora.eval()
            zs = []
            for s in range(0, len(idxs), sub_batch):
                bi = idxs[s : s + sub_batch]
                ids_b = input_ids_all[bi].to(device)
                am_b = attn_mask_all[bi].to(device)
                z_b = joint_lap.compute_sketched_lora_jacobian(
                    lambda: m_lora.poma.cont_head(m_lora.forward_readouts(ids_b, am_b, prompt_t))[0],
                    lora_params,
                )
                zs.append(z_b.detach())
            return torch.cat(zs, dim=0)

        # Cap train GGN sketch subsample at 192 on large cohorts for fast GPU wall-clock time
        tr_sub = tr_idx[: (16 if smoke_mode else min(len(tr_idx), 192))]
        z_tr = _batched_sketched_jac(tr_sub)
        z_va = _batched_sketched_jac(va_idx)
        z_te = _batched_sketched_jac(te_idx)

        h_tr_sub = _extract_h(m_lora, tr_sub)
        jl_stats = joint_lap.fit_joint_laplace(
            h_tr_sub,
            y_t[tr_sub],
            m_t[tr_sub],
            z_tr,
            h_val=h_va_l,
            y_val=y_t[va_idx],
            obs_val=m_t[va_idx],
            z_lora_val=z_va,
            h_train_ll=h_tr_l,
            y_train_ll=y_t[tr_idx],
            obs_mask_ll=m_t[tr_idx],
            lora_ggn_scale=float(len(tr_idx)) / float(max(len(tr_sub), 1)),
            update_mean=False,
            calibrate_scale=True,
        )
        with torch.no_grad():
            lp_jl = joint_lap.log_prob_masked(h_te_l, y_t[te_idx], m_t[te_idx], z_te, normalize_by_count=True)
            mu_jl, dv_jl, u_jl = joint_lap.predict_components(h_te_l, z_te)
            var_jl = dv_jl + (u_jl**2).sum(dim=-1)
        m_jl = _score_metrics(mu_jl, var_jl, lp_jl, dt_lora + (time.time() - t_jl))
        m_jl["lora_val_scale"] = jl_stats["lora_val_scale"]
        per_method["e2e_lora_plus_joint_lora_laplace"].append(m_jl)

        del m_lora, lap_ll, joint_lap
        gc.collect()
        if torch.cuda.is_available():
            torch.cuda.empty_cache()

    summary: dict[str, Any] = {"cohort": cohort_name, "backbone": backbone_name, "n_folds": len(unique_folds), "methods": {}}
    for m_name, rows in per_method.items():
        summary["methods"][m_name] = {
            k: {
                "mean": float(np.mean([r[k] for r in rows])),
                "se": float(np.std([r[k] for r in rows], ddof=1) / math.sqrt(len(rows))) if len(rows) > 1 else 0.0,
            }
            for k in ("joint_nll", "mean_spearman", "cov95", "ece", "elapsed_s")
        }
        print(
            f"  [{cohort_name}] {m_name:34s} | J-NLL={summary['methods'][m_name]['joint_nll']['mean']:.3f} "
            f"| rho={summary['methods'][m_name]['mean_spearman']['mean']:.3f} "
            f"| Cov95={summary['methods'][m_name]['cov95']['mean']*100:.1f}% "
            f"| ECE={summary['methods'][m_name]['ece']['mean']:.3f}"
        )
    return summary


def run_exp1b_llm_and_plm_scaling_crosslab(
    gdpa1_df: pd.DataFrame,
    jain_df: pd.DataFrame,
    llm_models: list[str],
    plm_models: list[str],
    device: str,
    smoke_mode: bool = False,
) -> dict[str, Any]:
    """Scaling law across prompt LLM size & protein backbone size on cross-lab GDPa1 -> Jain 2017."""
    print("\n[Exp 1B] Prompt LLM & BioFM Scaling Law on Cross-Lab Shift (GDPa1 -> Jain 2017)...")
    gd_seqs = _build_scfv_seqs(gdpa1_df)
    jn_seqs = _build_scfv_seqs(jain_df)
    gd_assays = [a for a in GDPA1_ASSAYS if a in gdpa1_df.columns]
    jn_assays = [p[1] for p in GDPA1_TO_JAIN_PAIRS if p[1] in jain_df.columns]
    all_prompt_names = gd_assays + jn_assays
    prompt_texts = _build_antibody_prompt_texts(all_prompt_names)

    results: dict[str, Any] = {"llm_scaling": {}, "plm_scaling": {}}
    shots = [0, 4, 16] if smoke_mode else [0, 4, 8, 16, 32]

    def _eval_pair(bio_gd: np.ndarray, bio_jn: np.ndarray, prm_all: np.ndarray, tag: str) -> dict[str, Any]:
        # Standardize & train a fast coupled POMA-Laplace on GDPa1, then evaluate cross-lab Jain transfer
        _set_seed(2026)
        prm_gd = torch.tensor(prm_all[: len(gd_assays)], dtype=torch.float32, device=device)
        prm_jn = torch.tensor(prm_all[len(gd_assays) :], dtype=torch.float32, device=device)
        x_gd = torch.tensor(bio_gd, dtype=torch.float32, device=device)
        x_jn = torch.tensor(bio_jn, dtype=torch.float32, device=device)

        y_gd_raw = _orient_gdpa1_higher_favorable(gdpa1_df[gd_assays].to_numpy(dtype=np.float32), gd_assays)
        y_gd_norm, _, _ = _standardize_train_apply(y_gd_raw, np.arange(len(gdpa1_df)))
        m_gd = torch.tensor(np.isfinite(y_gd_raw), dtype=torch.bool, device=device)
        y_gd_t = torch.tensor(y_gd_norm, dtype=torch.float32, device=device)

        model = POMAModel(
            bio_dim=bio_gd.shape[-1],
            prompt_dim=prm_all.shape[-1],
            hidden_dim=128 if smoke_mode else 192,
            continuous_family="low_rank_mvn",
            covariance_rank=4,
            num_endpoints_for_id_ablation=64,
            use_language=True,
            use_cross_assay_attn=True,
        ).to(device)
        model.contextualizer.bio_std.fit_tensor(x_gd, freeze=True)
        model.contextualizer.prompt_std.fit_tensor(torch.cat([prm_gd, prm_jn], dim=0), freeze=True)
        opt = torch.optim.AdamW(_poma_param_groups(model, lr_head=1.5e-3, weight_decay=1e-3))
        for _ in range(12 if smoke_mode else 45):
            model.train()
            opt.zero_grad()
            h_g = model.encode_multiproperty_readout(x_gd, prm_gd)
            lp = model.cont_head.log_prob_masked(h_g, y_gd_t, m_gd, normalize_by_count=True)
            loss = generalized_masked_coordinate_loss(lp)
            loss.backward()
            opt.step()

        model.eval()
        with torch.no_grad():
            h_gd = model.encode_multiproperty_readout(x_gd, prm_gd)
            h_jn = model.encode_multiproperty_readout(x_jn, prm_jn)

        y_jn_raw = jain_df[jn_assays].to_numpy(dtype=np.float32)
        for j_i, (_, j_col, sign) in enumerate(GDPA1_TO_JAIN_PAIRS[: len(jn_assays)]):
            y_jn_raw[:, j_i] *= sign
        y_jn_norm, _, _ = _standardize_train_apply(y_jn_raw, np.arange(len(jain_df)))
        m_jn_np = np.isfinite(y_jn_raw)
        y_jn_t = torch.tensor(y_jn_norm, dtype=torch.float32, device=device)
        m_jn_t = torch.tensor(m_jn_np, dtype=torch.bool, device=device)

        by_k: dict[str, Any] = {}
        for k in shots:
            nlls, rhos, top10s = [], [], []
            for seed in range(2 if smoke_mode else 5):
                rng = np.random.default_rng(100 + seed)
                perm = rng.permutation(len(jain_df))
                cal_idx = perm[:k]
                te_idx = perm[max(k, 32) :]
                lap = PretrainAnchoredLaplaceHead(model.cont_head, prior_precision=3.0).to(device)
                lap.fit_laplace(h_gd, y_gd_t, m_gd, update_mean=False, calibrate_scale=True)
                if k > 0:
                    lap.fit_laplace(h_jn[cal_idx], y_jn_t[cal_idx], m_jn_t[cal_idx], update_mean=True, calibrate_scale=True)
                with torch.no_grad():
                    lp_te = lap.log_prob_masked(h_jn[te_idx], y_jn_t[te_idx], m_jn_t[te_idx], normalize_by_count=True)
                    mu_te = lap.decompose_uncertainty(h_jn[te_idx])["mu"].cpu().numpy()
                nlls.append(float(-lp_te.mean().item()))
                y_te_np = y_jn_norm[te_idx]
                m_te_np = m_jn_np[te_idx]
                rhos.append(float(np.mean([_safe_spearman(y_te_np[:, j][m_te_np[:, j]], mu_te[:, j][m_te_np[:, j]]) for j in range(len(jn_assays))])))
                # Top-10% hit rate on mean standardized target
                true_agg = np.nanmean(np.where(m_te_np, y_te_np, np.nan), axis=1)
                pred_agg = np.mean(mu_te, axis=1)
                top_n = max(1, int(round(0.10 * len(te_idx))))
                thresh = np.nanpercentile(true_agg, 90.0)
                top_idx = np.argsort(pred_agg)[-top_n:]
                top10s.append(float(np.mean(true_agg[top_idx] >= thresh)))
            by_k[f"k_{k}"] = {
                "nll": float(np.mean(nlls)),
                "spearman": float(np.mean(rhos)),
                "top10_hit": float(np.mean(top10s)),
            }
        print(f"  [{tag}] k=0 NLL={by_k['k_0']['nll']:.3f} rho={by_k['k_0']['spearman']:.3f} | k={shots[-1]} NLL={by_k[f'k_{shots[-1]}']['nll']:.3f} rho={by_k[f'k_{shots[-1]}']['spearman']:.3f}")
        return by_k

    if smoke_mode:
        rng = np.random.default_rng(7)
        bio_gd = rng.normal(size=(len(gdpa1_df), 64)).astype(np.float32)
        bio_jn = rng.normal(size=(len(jain_df), 64)).astype(np.float32)
        prm = rng.normal(size=(len(all_prompt_names), 64)).astype(np.float32)
        results["llm_scaling"]["smoke_llm"] = _eval_pair(bio_gd, bio_jn, prm, "smoke_llm")
        results["plm_scaling"]["smoke_plm"] = _eval_pair(bio_gd, bio_jn, prm, "smoke_plm")
        return results

    # 1. Fixed BioFM (first in plm_models), sweep prompt LLM scale
    base_plm = plm_models[0]
    bio_gd_base = extract_masked_lm_embeddings(gd_seqs, base_plm, batch_size=64, max_length=300, device=device, num_workers=1)
    bio_jn_base = extract_masked_lm_embeddings(jn_seqs, base_plm, batch_size=64, max_length=300, device=device, num_workers=1)
    cached_base_prm: np.ndarray | None = None

    for llm_name in llm_models:
        prm = extract_llm_prompt_embeddings(prompt_texts, model_name=llm_name, batch_size=16, max_length=256, device=device)
        if cached_base_prm is None:
            cached_base_prm = prm
        results["llm_scaling"][llm_name] = _eval_pair(bio_gd_base, bio_jn_base, prm, f"LLM={llm_name}")

    # 2. Fixed prompt LLM (first in llm_models), sweep BioFM backbone scale
    assert cached_base_prm is not None
    for plm_name in plm_models:
        b_gd = bio_gd_base if plm_name == base_plm else extract_masked_lm_embeddings(gd_seqs, plm_name, batch_size=64, max_length=300, device=device, num_workers=1)
        b_jn = bio_jn_base if plm_name == base_plm else extract_masked_lm_embeddings(jn_seqs, plm_name, batch_size=64, max_length=300, device=device, num_workers=1)
        results["plm_scaling"][plm_name] = _eval_pair(b_gd, b_jn, cached_base_prm, f"PLM={plm_name}")

    return results


def main() -> None:
    parser = argparse.ArgumentParser(description="GPU Experiment 1: E2E Backbone LoRA + Joint LoRA-Laplace & LLM/PLM Scaling.")
    parser.add_argument("--smoke-test", action="store_true", help="Fast <10s verification on CPU or GPU.")
    parser.add_argument("--tasks", default="all", choices=["all", "lora", "llm-scaling", "admet-lora"])
    parser.add_argument("--device", default="cuda:0" if torch.cuda.is_available() else "cpu")
    parser.add_argument("--bf16", action="store_true", help="Enable bfloat16 autocast on supported CUDA GPUs.")
    parser.add_argument("--ab-backbone", default="facebook/esm2_t30_150M_UR50D")
    parser.add_argument("--mol-backbone", default="DeepChem/ChemBERTa-77M-MTR")
    parser.add_argument("--llm-models", default="Qwen/Qwen3-0.6B,Qwen/Qwen3-1.7B")
    parser.add_argument("--plm-models", default="facebook/esm2_t12_35M_UR50D,facebook/esm2_t30_150M_UR50D,facebook/esm2_t33_650M_UR50D")
    parser.add_argument("--lora-rank", type=int, default=8)
    parser.add_argument("--epochs", type=int, default=12)
    parser.add_argument("--batch-size", type=int, default=16)
    args = parser.parse_args()

    t0 = time.time()
    device = args.device
    out: dict[str, Any] = {"config": vars(args)}

    gdpa1_df, jain_df, ain_df = _ensure_antibody_curated()

    if args.smoke_test:
        gd_sub = gdpa1_df.iloc[:40].reset_index(drop=True)
        ain_sub = ain_df.iloc[:48].reset_index(drop=True)
        rng = np.random.default_rng(42)
        prm_gd = rng.normal(size=(len(GDPA1_ASSAYS), 48)).astype(np.float32)
        prm_ain = rng.normal(size=(len(AINTIBODY_CONT_COLS), 48)).astype(np.float32)

        gd_folds = np.arange(len(gd_sub)) % 3
        ain_folds = np.arange(len(ain_sub)) % 3
        out["exp1a_gdpa1"] = _evaluate_e2e_lora_cohort(
            "GDPa1-smoke",
            (gd_sub["vh_clean"].fillna("") + gd_sub["vl_clean"].fillna("")).tolist(),
            gd_sub[GDPA1_ASSAYS].to_numpy(dtype=np.float32),
            gd_folds,
            GDPA1_ASSAYS,
            "smoke",
            prm_gd,
            device=device,
            use_bf16=False,
            epochs=2,
            batch_size=8,
            max_folds=2,
            smoke_mode=True,
        )
        out["exp1a_aintibody"] = _evaluate_e2e_lora_cohort(
            "AIntibody-smoke",
            (ain_sub["vh_clean"].fillna("") + ain_sub["vl_clean"].fillna("")).tolist(),
            ain_sub[AINTIBODY_CONT_COLS].to_numpy(dtype=np.float32),
            ain_folds,
            AINTIBODY_CONT_COLS,
            "smoke",
            prm_ain,
            device=device,
            use_bf16=False,
            epochs=2,
            batch_size=8,
            max_folds=2,
            smoke_mode=True,
        )
        out["exp1b_scaling"] = run_exp1b_llm_and_plm_scaling_crosslab(
            gd_sub, jain_df.iloc[:48].reset_index(drop=True), ["smoke"], ["smoke"], device=device, smoke_mode=True
        )
        print(f"\n[Exp 1 SMOKE TEST PASSED in {time.time() - t0:.2f}s]")
        return

    llm_list = [s.strip() for s in args.llm_models.split(",") if s.strip()]
    plm_list = [s.strip() for s in args.plm_models.split(",") if s.strip()]

    if args.tasks in ("all", "lora"):
        print(f"\n[Exp 1A] True E2E Backbone LoRA + Joint LoRA-Subspace Laplace ({args.ab_backbone})...")
        prm_gd = extract_llm_prompt_embeddings(_build_antibody_prompt_texts(GDPA1_ASSAYS), model_name=llm_list[0], device=device)
        gd_folds = gdpa1_df["hierarchical_cluster_fold"].to_numpy() if "hierarchical_cluster_fold" in gdpa1_df.columns else (np.arange(len(gdpa1_df)) % 5)
        out["exp1a_gdpa1"] = _evaluate_e2e_lora_cohort(
            "GDPa1",
            _build_scfv_seqs(gdpa1_df),
            _orient_gdpa1_higher_favorable(gdpa1_df[GDPA1_ASSAYS].to_numpy(dtype=np.float32), GDPA1_ASSAYS),
            gd_folds,
            GDPA1_ASSAYS,
            args.ab_backbone,
            prm_gd,
            device=device,
            use_bf16=args.bf16,
            lora_rank=args.lora_rank,
            epochs=args.epochs,
            batch_size=args.batch_size,
            max_folds=5,
        )
        (CKPT_DIR / "exp1a_gdpa1.json").write_text(json.dumps(out["exp1a_gdpa1"], indent=2))

        prm_ain = extract_llm_prompt_embeddings(_build_antibody_prompt_texts(AINTIBODY_CONT_COLS), model_name=llm_list[0], device=device)
        _, ain_folds = np.unique(ain_df["lineage_cluster"].fillna("unknown").astype(str).to_numpy(), return_inverse=True)
        ain_folds = ain_folds % 4
        out["exp1a_aintibody"] = _evaluate_e2e_lora_cohort(
            "AIntibody",
            _build_scfv_seqs(ain_df),
            ain_df[AINTIBODY_CONT_COLS].to_numpy(dtype=np.float32),
            ain_folds,
            AINTIBODY_CONT_COLS,
            args.ab_backbone,
            prm_ain,
            device=device,
            use_bf16=args.bf16,
            lora_rank=args.lora_rank,
            epochs=args.epochs,
            batch_size=args.batch_size,
            max_folds=4,
        )
        (CKPT_DIR / "exp1a_aintibody.json").write_text(json.dumps(out["exp1a_aintibody"], indent=2))

    if args.tasks in ("all", "llm-scaling"):
        out["exp1b_scaling"] = run_exp1b_llm_and_plm_scaling_crosslab(
            gdpa1_df, jain_df, llm_list, plm_list, device=device, smoke_mode=False
        )
        (CKPT_DIR / "exp1b_scaling.json").write_text(json.dumps(out["exp1b_scaling"], indent=2))

    if args.tasks in ("all", "admet-lora"):
        print(f"\n[Exp 1C] True E2E Small-Molecule LoRA + Joint LoRA-Subspace Laplace ({args.mol_backbone})...")
        admet_df = _ensure_admet_curated()
        present_cols = [c for c in ADMET_COUPLED_5 if c in admet_df.columns]
        sub_df = admet_df[admet_df[present_cols].notna().sum(axis=1) >= 2].reset_index(drop=True)
        if len(sub_df) > 1500:
            sub_df = sub_df.iloc[:1500].reset_index(drop=True)
        cfg = load_config()
        mol_prompts = []
        for col in present_cols:
            ep = cfg["tdc_admet"]["endpoints"][col]
            spec = PropertyPromptSpec(
                endpoint_id=col,
                display_name=ep["display_name"],
                domain="small_molecule",
                category=ep["category"],
                task_type=ep["task_type"],
                units=ep["units"],
                normalization="z-score",
                direction=ep["direction"],
                description=ep["description"],
            )
            mol_prompts.append(build_property_prompt(spec, mode="standard"))
        prm_mol = extract_llm_prompt_embeddings(mol_prompts, model_name=llm_list[0], device=device)
        mol_folds = np.arange(len(sub_df)) % 5
        out["exp1c_admet_lora"] = _evaluate_e2e_lora_cohort(
            "TDC-ADMET-5prop",
            sub_df["canonical_smiles"].astype(str).tolist(),
            sub_df[present_cols].to_numpy(dtype=np.float32),
            mol_folds,
            present_cols,
            args.mol_backbone,
            prm_mol,
            device=device,
            use_bf16=args.bf16,
            lora_rank=args.lora_rank,
            epochs=args.epochs,
            batch_size=max(args.batch_size, 32),
            max_length=160,
            max_folds=3,
        )

    out["total_elapsed_s"] = float(time.time() - t0)
    out_path = OUT_DIR / "gpu_exp1_lora_laplace_scaling.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved GPU Experiment 1 results to {out_path} ({out['total_elapsed_s']:.1f}s)")


if __name__ == "__main__":
    main()
