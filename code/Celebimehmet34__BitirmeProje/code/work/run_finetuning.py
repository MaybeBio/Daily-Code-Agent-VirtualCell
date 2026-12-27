"""Leak-free Leave-One-Group-Out (LOGO) LoRA fine-tuning pipeline for three foundation models:
  - Geneformer V1 (10M)  [work/geneformer_v1_30m/Geneformer-V1-10M, 30M dictionaries]
  - Geneformer V2 (104M) [work/geneformer_v2_104m/Geneformer-V2-104M, 104M dictionaries]
  - CellPLM (85M)        [work/cellplm_assets/ckpt/ckpt/20231027_85M.best.ckpt]

Evaluates across the three core 2,000-cell tissues (Kang PBMC, Human Pancreas, Human Lung)
using identical LOGO folds to the zero-shot benchmark, pure PyTorch LoRA (r=8, alpha=16,
Kaiming-uniform A, zero B), safe stratified inner-validation early stopping with best-epoch
weight restoration, fold-level resume caching, McNemar significance testing vs. zero-shot,
and OOF penultimate-layer scIB integration evaluation.
"""

from __future__ import annotations

import argparse
import gc
import json
import math
import pickle
import sys
import time
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch
import torch.nn as nn
import torch.nn.functional as F
from sklearn.metrics import (
    accuracy_score,
    balanced_accuracy_score,
    confusion_matrix,
    f1_score,
    roc_auc_score,
)
from sklearn.model_selection import LeaveOneGroupOut
from sklearn.preprocessing import LabelEncoder

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "work"
DATA = ROOT / "data"
FT_DIR = WORK / "finetuning"
FOLDS_DIR = FT_DIR / "folds"
FT_DIR.mkdir(parents=True, exist_ok=True)
FOLDS_DIR.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(WORK))
import evaluate_benchmark as eb
import stat_significance as ss

DATASET_SPECS = {
    "kang": {
        "tag": "kang_2000",
        "label": "Kang PBMC (2k, 8 donors)",
        "file": DATA / "kang_benchmark_2000.h5ad",
        "label_key": "cell_type",
        "batch_key": "replicate",
        "condition_key": "label",
    },
    "pancreas": {
        "tag": "pancreas_2000",
        "label": "Human Pancreas (2k, 9 tech)",
        "file": DATA / "pancreas_benchmark_2000.h5ad",
        "label_key": "cell_type",
        "batch_key": "batch",
        "condition_key": None,
    },
    "lung": {
        "tag": "lung_2000",
        "label": "Human Lung (2k, 12 donors)",
        "file": DATA / "lung_benchmark_2000.h5ad",
        "label_key": "cell_type",
        "batch_key": "batch",
        "condition_key": "smoking",
    },
}

MODEL_DISPLAY = {
    "geneformer_v1": "Geneformer V1 10M",
    "geneformer_v2": "Geneformer V2 104M",
    "cellplm": "CellPLM",
}

CLASSIFIERS = ["kNN-5", "LogReg", "SVM-RBF", "MLP"]


# ======================================================================
# Pure PyTorch LoRA (Standard Init: Kaiming A, Zero B)
# ======================================================================

class LoRALinear(nn.Module):
    """Low-Rank Adaptation wrapper around a frozen nn.Linear layer."""

    def __init__(self, base: nn.Linear, r: int = 8, alpha: int = 16, dropout: float = 0.1):
        super().__init__()
        self.base = base
        self.base.weight.requires_grad_(False)
        if self.base.bias is not None:
            self.base.bias.requires_grad_(False)
        self.r = r
        self.alpha = alpha
        self.scaling = float(alpha) / float(r)
        self.dropout = nn.Dropout(dropout) if dropout > 0 else nn.Identity()

        # Standard LoRA initialization: Kaiming uniform for A, zeros for B
        self.lora_A = nn.Parameter(torch.empty(r, base.in_features, dtype=base.weight.dtype, device=base.weight.device))
        self.lora_B = nn.Parameter(torch.zeros(base.out_features, r, dtype=base.weight.dtype, device=base.weight.device))
        nn.init.kaiming_uniform_(self.lora_A, a=math.sqrt(5))

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        base_out = self.base(x)
        lora_delta = F.linear(F.linear(self.dropout(x), self.lora_A), self.lora_B) * self.scaling
        return base_out + lora_delta


def _set_submodule(root: nn.Module, path: str, new_module: nn.Module):
    parts = path.split(".")
    parent = root
    for p in parts[:-1]:
        parent = getattr(parent, p)
    setattr(parent, parts[-1], new_module)


def inject_lora(
    model: nn.Module,
    target_suffixes: tuple[str, ...],
    r: int = 8,
    alpha: int = 16,
    dropout: float = 0.1,
) -> int:
    """Freeze all parameters and wrap matching nn.Linear modules with LoRALinear."""
    for p in model.parameters():
        p.requires_grad_(False)
    targets = []
    for name, mod in model.named_modules():
        if isinstance(mod, nn.Linear) and any(name.endswith(sfx) for sfx in target_suffixes):
            targets.append((name, mod))
    for name, mod in targets:
        _set_submodule(model, name, LoRALinear(mod, r=r, alpha=alpha, dropout=dropout))
    return len(targets)


def count_params(model: nn.Module) -> tuple[int, int]:
    total = sum(p.numel() for p in model.parameters())
    trainable = sum(p.numel() for p in model.parameters() if p.requires_grad)
    return int(total), int(trainable)


def trainable_state_dict(model: nn.Module) -> dict[str, torch.Tensor]:
    t_names = {n for n, p in model.named_parameters() if p.requires_grad}
    return {k: v.detach().cpu().clone() for k, v in model.state_dict().items() if k in t_names}


# ======================================================================
# Safe Stratified Inner-Validation Split
# ======================================================================

def safe_stratified_split(
    train_idx: np.ndarray,
    y_int: np.ndarray,
    val_frac: float = 0.15,
    seed: int = 42,
) -> tuple[np.ndarray, np.ndarray]:
    """Stratified split of train_idx into (inner_train, inner_val).

    Classes with < 2 samples in train_idx remain in inner_train to prevent crashes.
    """
    rng = np.random.default_rng(seed)
    tr_list, val_list = [], []
    y_tr = y_int[train_idx]
    for cls in np.unique(y_tr):
        c_idx = train_idx[y_tr == cls]
        if len(c_idx) < 2:
            tr_list.append(c_idx)
            continue
        perm = rng.permutation(c_idx)
        n_val = max(1, min(len(c_idx) - 1, int(round(len(c_idx) * val_frac))))
        val_list.append(perm[:n_val])
        tr_list.append(perm[n_val:])
    inner_tr = np.sort(np.concatenate(tr_list)).astype(np.int64)
    inner_val = np.sort(np.concatenate(val_list)).astype(np.int64) if val_list else inner_tr[:1].copy()
    return inner_tr, inner_val


def set_seeds(seed: int):
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


# ======================================================================
# Geneformer V1 & V2 Tokenization (Strict Version-Specific Dictionaries!)
# ======================================================================

def _resolve_ensembl_ids(adata: ad.AnnData, name_to_id: dict) -> list[str | None]:
    sample = [str(g) for g in adata.var_names[:50]]
    if sum(g.startswith("ENSG") for g in sample) > 25:
        return [str(g).split(".")[0] for g in adata.var_names]
    for col in ("ensembl_id", "feature_id", "gene_ids", "ensembl_gene_id", "gene_id"):
        if col in adata.var.columns:
            vals = ["" if v is None or (isinstance(v, float) and np.isnan(v)) else str(v) for v in adata.var[col].tolist()]
            if sum(v.startswith("ENSG") for v in vals[:50]) > 25:
                return [v.split(".")[0] if v.startswith("ENSG") else None for v in vals]
    upper_map = {str(k).upper(): v for k, v in name_to_id.items()}
    return [name_to_id.get(str(g)) or upper_map.get(str(g).upper()) for g in adata.var_names]


def tokenize_geneformer(adata: ad.AnnData, version: str, max_len: int = 2048) -> tuple[list[np.ndarray], int, dict]:
    if version == "v1":
        dict_dir = WORK / "geneformer_v1_30m" / "geneformer" / "gene_dictionaries_30m"
        tok_file = "token_dictionary_gc30M.pkl"
        med_file = "gene_median_dictionary_gc30M.pkl"
        map_file = "ensembl_mapping_dict_gc30M.pkl"
        name_file = "gene_name_id_dict_gc30M.pkl"
    elif version == "v2":
        dict_dir = WORK / "geneformer_v2_104m" / "geneformer"
        tok_file = "token_dictionary_gc104M.pkl"
        med_file = "gene_median_dictionary_gc104M.pkl"
        map_file = "ensembl_mapping_dict_gc104M.pkl"
        name_file = "gene_name_id_dict_gc104M.pkl"
    else:
        raise ValueError(f"Unknown Geneformer version: {version}")

    with (dict_dir / tok_file).open("rb") as f:
        tokens = pickle.load(f)
    with (dict_dir / med_file).open("rb") as f:
        medians = pickle.load(f)
    with (dict_dir / map_file).open("rb") as f:
        mapping = pickle.load(f)
    with (dict_dir / name_file).open("rb") as f:
        name_to_id = pickle.load(f)

    original_ids = _resolve_ensembl_ids(adata, name_to_id)
    canonical = [mapping.get(g, g) if isinstance(g, str) else None for g in original_ids]
    selected = [i for i, g in enumerate(canonical) if g in tokens and g in medians]
    unique_ids = list(dict.fromkeys(canonical[i] for i in selected))
    new_index = {g: i for i, g in enumerate(unique_ids)}
    old_to_new = np.full(adata.n_vars, -1, dtype=np.int32)
    for i in selected:
        old_to_new[i] = new_index[canonical[i]]

    X = adata.X.tocoo() if sp.issparse(adata.X) else sp.coo_matrix(adata.X)
    keep = old_to_new[X.col] >= 0
    collapsed = sp.coo_matrix(
        (X.data[keep], (X.row[keep], old_to_new[X.col[keep]])),
        shape=(adata.n_obs, len(unique_ids)),
    ).tocsr()
    collapsed.sum_duplicates()

    token_ids = np.asarray([tokens[g] for g in unique_ids], dtype=np.int64)
    median_values = np.asarray([medians[g] for g in unique_ids], dtype=np.float64)
    if "n_counts" in adata.obs.columns:
        total_counts = adata.obs["n_counts"].to_numpy(dtype=np.float64)
    else:
        total_counts = np.asarray(X.tocsr().sum(axis=1)).ravel().astype(np.float64)
    total_counts = np.where(total_counts > 0, total_counts, 1.0)

    pad_id = int(tokens["<pad>"])
    sequences = []
    for i in range(adata.n_obs):
        row = collapsed.getrow(i)
        if row.nnz == 0:
            if version == "v2":
                sequences.append(np.array([tokens["<cls>"], tokens["<eos>"]], dtype=np.int64))
            else:
                sequences.append(np.array([pad_id], dtype=np.int64))
            continue
        values = row.data / total_counts[i] * 10_000.0 / median_values[row.indices]
        if version == "v2":
            ranked = token_ids[row.indices[np.argsort(-values)]][: max_len - 2]
            seq = np.concatenate(([tokens["<cls>"]], ranked, [tokens["<eos>"]]))
        else:
            seq = token_ids[row.indices[np.argsort(-values)]][:max_len]
        sequences.append(seq)

    stats = {
        "version": version,
        "vocab_size": len(tokens),
        "matched_genes": len(unique_ids),
        "max_len_cap": max_len,
        "median_seq_len": int(np.median([len(s) for s in sequences])),
        "max_seq_len": int(max(len(s) for s in sequences)),
    }
    return sequences, pad_id, stats


# ======================================================================
# Geneformer LoRA Classifier (V1 & V2)
# ======================================================================

class GeneformerLoRAClassifier(nn.Module):
    def __init__(
        self,
        model_dir: Path,
        version: str,
        num_classes: int,
        r: int = 8,
        alpha: int = 16,
        dropout: float = 0.1,
        use_grad_ckpt: bool = True,
    ):
        super().__init__()
        from transformers import BertForMaskedLM

        base = BertForMaskedLM.from_pretrained(
            model_dir,
            output_hidden_states=(version == "v1"),
            attn_implementation="sdpa",
        )
        self.bert = base.bert
        self.version = version
        self.hidden_size = int(self.bert.config.hidden_size)
        if use_grad_ckpt:
            # Enable gradient checkpointing for lower VRAM usage
            if hasattr(self.bert, "activation_checkpointing_enable"):
                self.bert.activation_checkpointing_enable()
            else:
                self.bert.gradient_checkpointing_enable(gradient_checkpointing_kwargs={"use_reentrant": False})

        # Same LoRA strategy for both V1 and V2: all attention projections
        self.n_lora_layers = inject_lora(
            self.bert,
            target_suffixes=("attention.self.query", "attention.self.key", "attention.self.value", "attention.output.dense"),
            r=r,
            alpha=alpha,
            dropout=dropout,
        )
        self.head_norm = nn.LayerNorm(self.hidden_size)
        self.head_drop = nn.Dropout(dropout)
        self.classifier = nn.Linear(self.hidden_size, num_classes)

    def encode(self, input_ids: torch.Tensor, attention_mask: torch.Tensor) -> torch.Tensor:
        out = self.bert(
            input_ids=input_ids,
            attention_mask=attention_mask,
            output_hidden_states=(self.version == "v1"),
            return_dict=True,
        )
        if self.version == "v2":
            pooled = out.last_hidden_state[:, 0, :]
        else:
            h = out.hidden_states[-2]
            m = attention_mask.unsqueeze(-1).to(h.dtype)
            pooled = (h * m).sum(dim=1) / m.sum(dim=1).clamp(min=1.0)
        return self.head_norm(pooled)

    def forward(self, input_ids: torch.Tensor, attention_mask: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        emb = self.encode(input_ids, attention_mask)
        logits = self.classifier(self.head_drop(emb))
        return logits, emb


def _make_length_batches(
    indices: np.ndarray,
    sequences: list[np.ndarray],
    batch_size: int,
    shuffle: bool,
    rng: np.random.Generator,
) -> list[np.ndarray]:
    # Sort by sequence length to minimize padding waste; shuffle batch order for SGD
    order = sorted(indices.tolist(), key=lambda i: len(sequences[i]))
    batches = [np.asarray(order[s : s + batch_size], dtype=np.int64) for s in range(0, len(order), batch_size)]
    if shuffle:
        perm = rng.permutation(len(batches))
        batches = [batches[i] for i in perm]
    return batches


def _collate_gf(batch_idx: np.ndarray, sequences: list[np.ndarray], pad_id: int, device: torch.device):
    max_len = max(len(sequences[int(i)]) for i in batch_idx)
    b_ids = np.full((len(batch_idx), max_len), pad_id, dtype=np.int64)
    b_mask = np.zeros((len(batch_idx), max_len), dtype=np.int64)
    for r, idx in enumerate(batch_idx):
        s = sequences[int(idx)]
        b_ids[r, : len(s)] = s
        b_mask[r, : len(s)] = 1
    return (
        torch.as_tensor(b_ids, dtype=torch.long, device=device),
        torch.as_tensor(b_mask, dtype=torch.long, device=device),
    )


def _eval_geneformer(
    model: GeneformerLoRAClassifier,
    indices: np.ndarray,
    sequences: list[np.ndarray],
    pad_id: int,
    y_int: np.ndarray,
    n_classes: int,
    eval_bs: int,
    device: torch.device,
    amp_dtype: torch.dtype | None,
) -> tuple[np.ndarray, np.ndarray, float, float]:
    model.eval()
    probs_out = np.zeros((len(indices), n_classes), dtype=np.float32)
    embs_out = np.zeros((len(indices), model.hidden_size), dtype=np.float32)
    pos_map = {int(idx): p for p, idx in enumerate(indices)}
    batches = _make_length_batches(indices, sequences, eval_bs, shuffle=False, rng=np.random.default_rng(0))
    total_loss = 0.0
    total_n = 0
    with torch.inference_mode():
        for b_idx in batches:
            ids_t, mask_t = _collate_gf(b_idx, sequences, pad_id, device)
            y_t = torch.as_tensor(y_int[b_idx], dtype=torch.long, device=device)
            if amp_dtype is not None:
                with torch.amp.autocast("cuda", dtype=amp_dtype):
                    logits, emb = model(ids_t, mask_t)
                    loss = F.cross_entropy(logits.float(), y_t)
            else:
                logits, emb = model(ids_t, mask_t)
                loss = F.cross_entropy(logits.float(), y_t)
            total_loss += float(loss.item()) * len(b_idx)
            total_n += len(b_idx)
            p_np = torch.softmax(logits.float(), dim=1).cpu().numpy()
            e_np = emb.float().cpu().numpy()
            for r, orig_i in enumerate(b_idx):
                p_loc = pos_map[int(orig_i)]
                probs_out[p_loc] = p_np[r]
                embs_out[p_loc] = e_np[r]
    preds_int = np.argmax(probs_out, axis=1)
    y_sub = y_int[indices]
    val_f1 = float(f1_score(y_sub, preds_int, labels=np.unique(y_sub), average="macro", zero_division=0))
    return probs_out, embs_out, val_f1, total_loss / max(1, total_n)


def train_fold_geneformer(
    version: str,
    sequences: list[np.ndarray],
    pad_id: int,
    y_int: np.ndarray,
    n_classes: int,
    train_idx: np.ndarray,
    test_idx: np.ndarray,
    seed: int,
    max_epochs: int,
    patience: int,
    lora_r: int = 8,
    lora_alpha: int = 16,
    use_grad_ckpt: bool = True,
    micro_bs_override: int | None = None,
) -> dict[str, Any]:
    set_seeds(seed)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    amp_dtype = torch.bfloat16 if (device.type == "cuda" and torch.cuda.is_bf16_supported()) else (torch.float16 if device.type == "cuda" else None)

    inner_tr, inner_val = safe_stratified_split(train_idx, y_int, val_frac=0.15, seed=seed)
    assert len(set(train_idx) & set(test_idx)) == 0
    assert len(set(inner_tr) & set(test_idx)) == 0
    assert len(set(inner_val) & set(test_idx)) == 0

    model_dir = (WORK / "geneformer_v1_30m" / "Geneformer-V1-10M") if version == "v1" else (WORK / "geneformer_v2_104m" / "Geneformer-V2-104M")
    model = GeneformerLoRAClassifier(
        model_dir, version=version, num_classes=n_classes, r=lora_r, alpha=lora_alpha, dropout=0.1, use_grad_ckpt=use_grad_ckpt
    ).to(device)
    total_p, train_p = count_params(model)

    micro_bs = micro_bs_override if micro_bs_override is not None else (16 if version == "v1" else 8)
    grad_accum = max(1, 32 // micro_bs)
    eval_bs = max(16, micro_bs * 2)
    lr = 1e-3 if version == "v1" else 5e-4

    opt = torch.optim.AdamW([p for p in model.parameters() if p.requires_grad], lr=lr, weight_decay=1e-2)
    steps_per_epoch = max(1, math.ceil(math.ceil(len(inner_tr) / micro_bs) / grad_accum))
    total_steps = max(1, steps_per_epoch * max_epochs)
    warmup_steps = max(1, int(0.1 * total_steps))

    def lr_lambda(step: int) -> float:
        if step < warmup_steps:
            return float(step + 1) / float(warmup_steps)
        prog = float(step - warmup_steps) / float(max(1, total_steps - warmup_steps))
        return max(0.05, 0.5 * (1.0 + math.cos(math.pi * prog)))

    sched = torch.optim.lr_scheduler.LambdaLR(opt, lr_lambda)
    scaler = torch.amp.GradScaler("cuda", enabled=(amp_dtype == torch.float16))

    if device.type == "cuda":
        torch.cuda.reset_peak_memory_stats()
    t0 = time.perf_counter()

    best_val_f1 = -1.0
    best_val_loss = float("inf")
    best_epoch = 0
    best_state = trainable_state_dict(model)
    no_improve = 0
    rng = np.random.default_rng(seed)

    for epoch in range(1, max_epochs + 1):
        model.train()
        batches = _make_length_batches(inner_tr, sequences, micro_bs, shuffle=True, rng=rng)
        opt.zero_grad(set_to_none=True)
        for bi, b_idx in enumerate(batches):
            ids_t, mask_t = _collate_gf(b_idx, sequences, pad_id, device)
            y_t = torch.as_tensor(y_int[b_idx], dtype=torch.long, device=device)
            if amp_dtype is not None:
                with torch.amp.autocast("cuda", dtype=amp_dtype):
                    logits, _ = model(ids_t, mask_t)
                    loss = F.cross_entropy(logits.float(), y_t) / float(grad_accum)
            else:
                logits, _ = model(ids_t, mask_t)
                loss = F.cross_entropy(logits.float(), y_t) / float(grad_accum)

            if scaler.is_enabled():
                scaler.scale(loss).backward()
            else:
                loss.backward()

            if ((bi + 1) % grad_accum == 0) or (bi + 1 == len(batches)):
                if scaler.is_enabled():
                    scaler.unscale_(opt)
                    nn.utils.clip_grad_norm_([p for p in model.parameters() if p.requires_grad], 1.0)
                    scaler.step(opt)
                    scaler.update()
                else:
                    nn.utils.clip_grad_norm_([p for p in model.parameters() if p.requires_grad], 1.0)
                    opt.step()
                opt.zero_grad(set_to_none=True)
                sched.step()

        _, _, val_f1, val_loss = _eval_geneformer(model, inner_val, sequences, pad_id, y_int, n_classes, eval_bs, device, amp_dtype)
        improved = (val_f1 > best_val_f1 + 1e-4) or (abs(val_f1 - best_val_f1) <= 1e-4 and val_loss < best_val_loss - 1e-4)
        if improved:
            best_val_f1 = val_f1
            best_val_loss = val_loss
            best_epoch = epoch
            best_state = trainable_state_dict(model)
            no_improve = 0
        else:
            no_improve += 1
            if no_improve >= patience:
                break

    # Restore exact best validation epoch trainable weights before test evaluation
    model.load_state_dict(best_state, strict=False)
    te_probs, te_embs, te_f1, _ = _eval_geneformer(model, test_idx, sequences, pad_id, y_int, n_classes, eval_bs, device, amp_dtype)
    elapsed = round(time.perf_counter() - t0, 2)
    peak_vram_mb = round(torch.cuda.max_memory_allocated() / (1024 ** 2), 1) if device.type == "cuda" else 0.0

    del model, opt, sched, best_state
    gc.collect()
    if device.type == "cuda":
        torch.cuda.empty_cache()

    return {
        "probs": te_probs,
        "embeddings": te_embs,
        "meta": {
            "best_epoch": int(best_epoch),
            "best_val_f1": round(float(best_val_f1), 4),
            "test_fold_f1": round(float(te_f1), 4),
            "seconds": elapsed,
            "peak_vram_mb": peak_vram_mb,
            "total_params": total_p,
            "trainable_params": train_p,
        },
    }


# ======================================================================
# CellPLM LoRA Classifier (Strictly Leak-Free Inductive LOGO)
# ======================================================================

class CellPLMLoRAClassifier(nn.Module):
    def __init__(self, pretrain_dir: Path, num_classes: int, r: int = 8, alpha: int = 16, dropout: float = 0.1):
        super().__init__()
        sys.path.insert(0, str(WORK / "CellPLM_source"))
        from CellPLM.pipeline import load_pretrain

        _orig_load = torch.load
        def _safe_load(*a, **kw):
            kw.setdefault("map_location", "cpu")
            kw.setdefault("weights_only", False)
            return _orig_load(*a, **kw)

        torch.load = _safe_load
        try:
            self.backbone = load_pretrain(
                "20231027_85M",
                overwrite_config={
                    "head_type": "embedder",
                    "mask_node_rate": 0.0,
                    "mask_feature_rate": 0.0,
                    "drop_node_rate": 0.0,
                    "model_dropout": dropout,
                },
                pretrain_directory=str(pretrain_dir),
            )
        finally:
            torch.load = _orig_load

        self.gene_set = self.backbone.gene_set
        self.hidden_size = 512
        self.n_lora_layers = inject_lora(
            self.backbone,
            target_suffixes=(
                "query_projection",
                "key_projection",
                "value_projection",
                "out_projection",
                "extra_linear.0",
                "hid_2mu",
            ),
            r=r,
            alpha=alpha,
            dropout=dropout,
        )
        self.head_norm = nn.LayerNorm(self.hidden_size)
        self.head_drop = nn.Dropout(dropout)
        self.classifier = nn.Linear(self.hidden_size, num_classes)

    def encode(self, x_sparse: torch.Tensor, gene_list: list[str]) -> torch.Tensor:
        from CellPLM.utils.data import XDict

        n = x_sparse.shape[0]
        x_dict = XDict({
            "x_seq": x_sparse,
            "coord": torch.full((n, 2), -1.0, dtype=torch.float32, device=x_sparse.device),
        })
        out_dict, _ = self.backbone(x_dict, gene_list)
        return self.head_norm(out_dict["pred"])

    def forward(self, x_sparse: torch.Tensor, gene_list: list[str]) -> tuple[torch.Tensor, torch.Tensor]:
        emb = self.encode(x_sparse, gene_list)
        logits = self.classifier(self.head_drop(emb))
        return logits, emb


def _prepare_cellplm_matrix(adata: ad.AnnData, gene_set: set[str]) -> tuple[sp.csr_matrix, list[str]]:
    from run_cellplm_local import prepare_for_cellplm

    adata_in, auto_conv = prepare_for_cellplm(adata)
    if auto_conv:
        raise RuntimeError("Core datasets already have ensembl_id; unexpected auto_conv.")
    keep_cols = [i for i, g in enumerate(adata_in.var_names.tolist()) if g in gene_set]
    gene_list = [adata_in.var_names[i] for i in keep_cols]
    X_sub = adata_in.X[:, keep_cols].tocsr().astype(np.float32)
    return X_sub, gene_list


def _csr_to_torch_sparse(csr: sp.csr_matrix, device: torch.device) -> torch.Tensor:
    coo = csr.tocoo()
    indices = torch.as_tensor(np.vstack((coo.row, coo.col)), dtype=torch.long, device=device)
    values = torch.as_tensor(coo.data, dtype=torch.float32, device=device)
    return torch.sparse_coo_tensor(indices, values, size=coo.shape, device=device).coalesce()


def _eval_cellplm(
    model: CellPLMLoRAClassifier,
    X_csr: sp.csr_matrix,
    gene_list: list[str],
    indices: np.ndarray,
    y_int: np.ndarray,
    n_classes: int,
    eval_bs: int,
    device: torch.device,
) -> tuple[np.ndarray, np.ndarray, float, float]:
    model.eval()
    probs_out = np.zeros((len(indices), n_classes), dtype=np.float32)
    embs_out = np.zeros((len(indices), model.hidden_size), dtype=np.float32)
    total_loss = 0.0
    total_n = 0
    with torch.inference_mode():
        for start in range(0, len(indices), eval_bs):
            b_idx = indices[start : start + eval_bs]
            x_t = _csr_to_torch_sparse(X_csr[b_idx], device)
            y_t = torch.as_tensor(y_int[b_idx], dtype=torch.long, device=device)
            logits, emb = model(x_t, gene_list)
            loss = F.cross_entropy(logits.float(), y_t)
            total_loss += float(loss.item()) * len(b_idx)
            total_n += len(b_idx)
            probs_out[start : start + len(b_idx)] = torch.softmax(logits.float(), dim=1).cpu().numpy()
            embs_out[start : start + len(b_idx)] = emb.float().cpu().numpy()
    preds_int = np.argmax(probs_out, axis=1)
    y_sub = y_int[indices]
    val_f1 = float(f1_score(y_sub, preds_int, labels=np.unique(y_sub), average="macro", zero_division=0))
    return probs_out, embs_out, val_f1, total_loss / max(1, total_n)


def train_fold_cellplm(
    X_csr: sp.csr_matrix,
    gene_list: list[str],
    y_int: np.ndarray,
    n_classes: int,
    train_idx: np.ndarray,
    test_idx: np.ndarray,
    seed: int,
    max_epochs: int,
    patience: int,
    lora_r: int = 8,
    lora_alpha: int = 16,
) -> dict[str, Any]:
    set_seeds(seed)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

    inner_tr, inner_val = safe_stratified_split(train_idx, y_int, val_frac=0.15, seed=seed)
    assert len(set(train_idx) & set(test_idx)) == 0
    assert len(set(inner_tr) & set(test_idx)) == 0
    assert len(set(inner_val) & set(test_idx)) == 0

    pretrain_dir = WORK / "cellplm_assets" / "ckpt" / "ckpt"
    model = CellPLMLoRAClassifier(pretrain_dir, num_classes=n_classes, r=lora_r, alpha=lora_alpha, dropout=0.15).to(device)
    total_p, train_p = count_params(model)

    batch_size = 256
    eval_bs = 512
    opt = torch.optim.AdamW([p for p in model.parameters() if p.requires_grad], lr=3e-3, weight_decay=1e-2)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=max(1, max_epochs), eta_min=1e-4)

    if device.type == "cuda":
        torch.cuda.reset_peak_memory_stats()
    t0 = time.perf_counter()

    best_val_f1 = -1.0
    best_val_loss = float("inf")
    best_epoch = 0
    best_state = trainable_state_dict(model)
    no_improve = 0
    rng = np.random.default_rng(seed)

    for epoch in range(1, max_epochs + 1):
        model.train()
        perm = rng.permutation(inner_tr)
        for start in range(0, len(perm), batch_size):
            b_idx = perm[start : start + batch_size]
            x_t = _csr_to_torch_sparse(X_csr[b_idx], device)
            y_t = torch.as_tensor(y_int[b_idx], dtype=torch.long, device=device)
            opt.zero_grad(set_to_none=True)
            logits, _ = model(x_t, gene_list)
            loss = F.cross_entropy(logits.float(), y_t)
            loss.backward()
            nn.utils.clip_grad_norm_([p for p in model.parameters() if p.requires_grad], 2.0)
            opt.step()
        sched.step()

        _, _, val_f1, val_loss = _eval_cellplm(model, X_csr, gene_list, inner_val, y_int, n_classes, eval_bs, device)
        improved = (val_f1 > best_val_f1 + 1e-4) or (abs(val_f1 - best_val_f1) <= 1e-4 and val_loss < best_val_loss - 1e-4)
        if improved:
            best_val_f1 = val_f1
            best_val_loss = val_loss
            best_epoch = epoch
            best_state = trainable_state_dict(model)
            no_improve = 0
        else:
            no_improve += 1
            if no_improve >= patience:
                break

    model.load_state_dict(best_state, strict=False)
    te_probs, te_embs, te_f1, _ = _eval_cellplm(model, X_csr, gene_list, test_idx, y_int, n_classes, eval_bs, device)
    elapsed = round(time.perf_counter() - t0, 2)
    peak_vram_mb = round(torch.cuda.max_memory_allocated() / (1024 ** 2), 1) if device.type == "cuda" else 0.0

    del model, opt, sched, best_state
    gc.collect()
    if device.type == "cuda":
        torch.cuda.empty_cache()

    return {
        "probs": te_probs,
        "embeddings": te_embs,
        "meta": {
            "best_epoch": int(best_epoch),
            "best_val_f1": round(float(best_val_f1), 4),
            "test_fold_f1": round(float(te_f1), 4),
            "seconds": elapsed,
            "peak_vram_mb": peak_vram_mb,
            "total_params": total_p,
            "trainable_params": train_p,
        },
    }


# ======================================================================
# Zero-Shot Comparison, McNemar, scIB & Full Aggregation
# ======================================================================

def _load_zero_shot_reference(ds_key: str, model_key: str) -> dict[str, Any]:
    spec = DATASET_SPECS[ds_key]
    tag = spec["tag"]
    disp = MODEL_DISPLAY[model_key]
    comp = json.loads((WORK / f"{tag}_comprehensive_results.json").read_text(encoding="utf-8"))
    sup = comp["supervised_metrics"][disp]["classifiers"]
    unsup = comp["unsupervised_and_bio_metrics"][disp]

    # Reference baselines for the tissue
    best_classic_name, best_classic_f1, best_classic_auc = None, -1.0, -1.0
    for cname in ("Log1p + SVD (50D)", "HVG + PCA (50D)"):
        if cname in comp["supervised_metrics"]:
            cf1 = max(v["macro_f1"] for v in comp["supervised_metrics"][cname]["classifiers"].values())
            cauc = max(v["roc_auc_macro_ovr"] for v in comp["supervised_metrics"][cname]["classifiers"].values() if v.get("roc_auc_macro_ovr") is not None)
            if cf1 > best_classic_f1:
                best_classic_name, best_classic_f1, best_classic_auc = cname, cf1, cauc

    best_zs_fm_name, best_zs_fm_f1, best_zs_fm_auc = None, -1.0, -1.0
    for mname, entry in comp["supervised_metrics"].items():
        if ss.infer_method_kind(mname) != "foundation":
            continue
        mf1 = max(v["macro_f1"] for v in entry["classifiers"].values())
        mauc = max(v["roc_auc_macro_ovr"] for v in entry["classifiers"].values() if v.get("roc_auc_macro_ovr") is not None)
        if mf1 > best_zs_fm_f1:
            best_zs_fm_name, best_zs_fm_f1, best_zs_fm_auc = mname, mf1, mauc

    # Load Zero-Shot OOF predictions per classifier
    oof_path = WORK / f"{tag}_oof_probs.npz"
    zs_preds_by_clf = {}
    for clf in CLASSIFIERS:
        lbl, pmap, _ = ss.load_oof_preds_from_npz(oof_path, clf, methods=[disp])
        if disp in pmap:
            zs_preds_by_clf[clf] = pmap[disp]

    # Zero-shot extraction time (from embedding .h5ad uns if available)
    emb_tag = "2000" if ds_key == "kang" else tag
    prefix = {"geneformer_v1": "geneformer_v1", "geneformer_v2": "geneformer", "cellplm": "cellplm"}[model_key]
    emb_p = WORK / f"{prefix}_local_{emb_tag}_embeddings.h5ad"
    zs_extract_sec = None
    if emb_p.exists():
        try:
            ea = ad.read_h5ad(emb_p, backed="r")
            for uk in ("geneformer_v1_meta", "cellplm_meta"):
                if uk in ea.uns:
                    zs_extract_sec = json.loads(str(ea.uns[uk])).get("elapsed_seconds")
            ea.file.close()
        except Exception:
            pass

    return {
        "supervised": sup,
        "unsupervised": unsup,
        "zs_preds_by_clf": zs_preds_by_clf,
        "zs_extract_seconds": zs_extract_sec,
        "tissue_refs": {
            "best_classic": {"name": best_classic_name, "macro_f1": round(best_classic_f1, 4), "roc_auc": round(best_classic_auc, 4)},
            "best_zs_fm": {"name": best_zs_fm_name, "macro_f1": round(best_zs_fm_f1, 4), "roc_auc": round(best_zs_fm_auc, 4)},
        },
    }


def evaluate_and_save_pair(ds_key: str, model_key: str, adata: ad.AnnData, folds: list, classes: list[str]) -> dict[str, Any]:
    spec = DATASET_SPECS[ds_key]
    labels = adata.obs[spec["label_key"]].astype(str).to_numpy()
    batches = adata.obs[spec["batch_key"]].astype(str).to_numpy()
    condition = adata.obs[spec["condition_key"]].astype(str).to_numpy() if spec["condition_key"] and spec["condition_key"] in adata.obs else None

    n_cells = len(labels)
    n_classes = len(classes)
    oof_probs = np.zeros((n_cells, n_classes), dtype=np.float32)
    oof_embs = None
    fold_metas = []

    for f_i in range(len(folds)):
        fp = FOLDS_DIR / f"{ds_key}_{model_key}_fold{f_i}.npz"
        if not fp.exists():
            raise FileNotFoundError(f"Missing fold cache: {fp}")
        z = np.load(fp, allow_pickle=False)
        te_idx = z["test_idx"]
        oof_probs[te_idx] = z["probs"]
        if oof_embs is None:
            oof_embs = np.zeros((n_cells, z["embeddings"].shape[1]), dtype=np.float32)
        oof_embs[te_idx] = z["embeddings"]
        fold_metas.append(json.loads(str(z["meta_json"][0])))

    oof_preds = np.asarray(classes, dtype=str)[np.argmax(oof_probs, axis=1)]

    # Save unified OOF npz
    oof_out = FT_DIR / f"{ds_key}_{model_key}_ft_oof_probs.npz"
    np.savez_compressed(
        oof_out,
        labels=labels,
        classes=np.asarray(classes, dtype=str),
        probs=oof_probs,
        preds=oof_preds,
        embeddings=oof_embs,
    )

    # Supervised FT metrics
    cls_to_i = {c: i for i, c in enumerate(classes)}
    y_idx = np.array([cls_to_i[c] for c in labels])
    per_cls_f1 = f1_score(labels, oof_preds, labels=classes, average=None, zero_division=0)
    per_cls_auc = {}
    for ci, cname in enumerate(classes):
        y_bin = (y_idx == ci).astype(int)
        if y_bin.sum() > 0 and y_bin.sum() < len(y_bin):
            per_cls_auc[cname] = round(float(roc_auc_score(y_bin, oof_probs[:, ci])), 4)
        else:
            per_cls_auc[cname] = None

    ft_macro_f1 = round(float(f1_score(labels, oof_preds, labels=classes, average="macro", zero_division=0)), 4)
    ft_weighted_f1 = round(float(f1_score(labels, oof_preds, labels=classes, average="weighted", zero_division=0)), 4)
    ft_acc = round(float(accuracy_score(labels, oof_preds)), 4)
    ft_bal_acc = round(float(balanced_accuracy_score(labels, oof_preds)), 4)
    ft_roc_auc = round(float(roc_auc_score(y_idx, oof_probs, multi_class="ovr", average="macro")), 4)
    ft_cm = confusion_matrix(labels, oof_preds, labels=classes).tolist()

    # Penultimate OOF representation scIB
    ft_scib = eb.evaluate_unsupervised_and_bio(oof_embs, labels, batches, condition=condition, seed=42)

    # Compare vs Zero-Shot
    zs = _load_zero_shot_reference(ds_key, model_key)
    zs_sup = zs["supervised"]
    best_zs_clf = max(zs_sup.items(), key=lambda kv: kv[1]["macro_f1"])[0]
    best_zs_f1 = round(float(zs_sup[best_zs_clf]["macro_f1"]), 4)
    best_zs_auc = round(float(max(v["roc_auc_macro_ovr"] for v in zs_sup.values() if v.get("roc_auc_macro_ovr") is not None)), 4)

    ft_corr = oof_preds == labels
    mcnemar_vs_clf = {}
    for clf in CLASSIFIERS:
        if clf in zs["zs_preds_by_clf"]:
            zs_corr = zs["zs_preds_by_clf"][clf] == labels
            mc = ss.mcnemar_pair(ft_corr, zs_corr)
            mc["stars"] = ss.sig_stars(mc["p_raw"])
            mc["acc_diff"] = round(float((mc["b"] - mc["c"]) / n_cells), 4)
            mcnemar_vs_clf[clf] = mc

    mc_best = mcnemar_vs_clf.get(best_zs_clf)

    # Per-class F1 delta vs best zero-shot classifier
    zs_per_cls = zs_sup[best_zs_clf].get("per_class") or {}
    per_class_delta = []
    for ci, cname in enumerate(classes):
        z_f1 = float((zs_per_cls.get(cname) or {}).get("f1", 0.0))
        f_f1 = round(float(per_cls_f1[ci]), 4)
        per_class_delta.append({
            "class": cname,
            "support": int(np.sum(labels == cname)),
            "zs_f1": round(z_f1, 4),
            "ft_f1": f_f1,
            "delta_f1": round(f_f1 - z_f1, 4),
            "ft_auc": per_cls_auc[cname],
        })

    total_sec = round(sum(m["seconds"] for m in fold_metas), 2)
    mean_fold_sec = round(total_sec / len(fold_metas), 2)
    peak_vram = round(max(m["peak_vram_mb"] for m in fold_metas), 1)
    total_params = fold_metas[0]["total_params"]
    trainable_params = fold_metas[0]["trainable_params"]

    zs_unsup = zs["unsupervised"]
    record = {
        "dataset": ds_key,
        "dataset_label": spec["label"],
        "model": model_key,
        "model_display": MODEL_DISPLAY[model_key],
        "n_cells": n_cells,
        "n_classes": n_classes,
        "n_folds": len(folds),
        "classes": classes,
        "finetuned": {
            "macro_f1": ft_macro_f1,
            "weighted_f1": ft_weighted_f1,
            "accuracy": ft_acc,
            "balanced_accuracy": ft_bal_acc,
            "roc_auc_macro_ovr": ft_roc_auc,
            "per_class_f1": {c: round(float(v), 4) for c, v in zip(classes, per_cls_f1)},
            "per_class_auc": per_cls_auc,
            "confusion": ft_cm,
            "scib": {
                "avg_bio": ft_scib["avg_bio"],
                "avg_batch": ft_scib["avg_batch"],
                "overall_scib": ft_scib["overall_scib"],
                "ari_kmeans": ft_scib["ari_kmeans"],
                "nmi_kmeans": ft_scib["nmi_kmeans"],
                "asw_cell": ft_scib["asw_cell"],
                "ilisi_norm": ft_scib["ilisi_norm"],
            },
        },
        "zero_shot": {
            "best_classifier": best_zs_clf,
            "best_macro_f1": best_zs_f1,
            "best_roc_auc": best_zs_auc,
            "classifiers": {
                c: {
                    "macro_f1": round(float(zs_sup[c]["macro_f1"]), 4),
                    "accuracy": round(float(zs_sup[c]["accuracy"]), 4),
                    "roc_auc_macro_ovr": round(float(zs_sup[c]["roc_auc_macro_ovr"]), 4) if zs_sup[c].get("roc_auc_macro_ovr") is not None else None,
                }
                for c in CLASSIFIERS if c in zs_sup
            },
            "scib": {
                "avg_bio": zs_unsup["avg_bio"],
                "avg_batch": zs_unsup["avg_batch"],
                "overall_scib": zs_unsup["overall_scib"],
                "ari_kmeans": zs_unsup["ari_kmeans"],
                "nmi_kmeans": zs_unsup["nmi_kmeans"],
                "asw_cell": zs_unsup["asw_cell"],
                "ilisi_norm": zs_unsup["ilisi_norm"],
            },
        },
        "comparison": {
            "delta_macro_f1": round(ft_macro_f1 - best_zs_f1, 4),
            "delta_roc_auc": round(ft_roc_auc - best_zs_auc, 4),
            "delta_avg_bio": round(ft_scib["avg_bio"] - zs_unsup["avg_bio"], 4),
            "delta_avg_batch": round(ft_scib["avg_batch"] - zs_unsup["avg_batch"], 4),
            "delta_overall_scib": round(ft_scib["overall_scib"] - zs_unsup["overall_scib"], 4),
            "mcnemar_vs_best_zs": mc_best,
            "mcnemar_vs_classifiers": mcnemar_vs_clf,
            "per_class": per_class_delta,
        },
        "cost": {
            "strategy": "LoRA (r=8, alpha=16) + Linear Head",
            "total_params": total_params,
            "trainable_params": trainable_params,
            "trainable_pct": round(100.0 * trainable_params / max(1, total_params), 3),
            "total_train_seconds": total_sec,
            "mean_fold_seconds": mean_fold_sec,
            "mean_best_epoch": round(float(np.mean([m["best_epoch"] for m in fold_metas])), 2),
            "peak_vram_mb": peak_vram,
            "zs_extract_seconds": zs["zs_extract_seconds"],
        },
        "tissue_refs": zs["tissue_refs"],
        "fold_details": fold_metas,
    }

    pair_json = FT_DIR / f"{ds_key}_{model_key}_result.json"
    pair_json.write_text(json.dumps(record, indent=2, ensure_ascii=False), encoding="utf-8")
    return record


def rebuild_master_summary():
    """Aggregate all completed pair JSONs into finetuning_summary.json and finetuning_summary.csv."""
    by_dataset: dict[str, dict[str, Any]] = {}
    csv_rows = []
    for ds_key, spec in DATASET_SPECS.items():
        models_dict = {}
        tissue_refs = None
        for m_key in ("geneformer_v1", "geneformer_v2", "cellplm"):
            p = FT_DIR / f"{ds_key}_{m_key}_result.json"
            if not p.exists():
                continue
            rec = json.loads(p.read_text(encoding="utf-8"))
            models_dict[m_key] = rec
            tissue_refs = rec.get("tissue_refs")
            mc = rec["comparison"].get("mcnemar_vs_best_zs") or {}
            csv_rows.append({
                "dataset": ds_key,
                "model": rec["model_display"],
                "zs_best_clf": rec["zero_shot"]["best_classifier"],
                "zs_macro_f1": rec["zero_shot"]["best_macro_f1"],
                "ft_macro_f1": rec["finetuned"]["macro_f1"],
                "delta_macro_f1": rec["comparison"]["delta_macro_f1"],
                "zs_roc_auc": rec["zero_shot"]["best_roc_auc"],
                "ft_roc_auc": rec["finetuned"]["roc_auc_macro_ovr"],
                "delta_roc_auc": rec["comparison"]["delta_roc_auc"],
                "mcnemar_b": mc.get("b"),
                "mcnemar_c": mc.get("c"),
                "mcnemar_p": round(mc["p_raw"], 6) if mc.get("p_raw") is not None else None,
                "mcnemar_stars": mc.get("stars"),
                "zs_scib": rec["zero_shot"]["scib"]["overall_scib"],
                "ft_scib": rec["finetuned"]["scib"]["overall_scib"],
                "delta_scib": rec["comparison"]["delta_overall_scib"],
                "zs_avg_bio": rec["zero_shot"]["scib"]["avg_bio"],
                "ft_avg_bio": rec["finetuned"]["scib"]["avg_bio"],
                "zs_avg_batch": rec["zero_shot"]["scib"]["avg_batch"],
                "ft_avg_batch": rec["finetuned"]["scib"]["avg_batch"],
                "total_params": rec["cost"]["total_params"],
                "trainable_params": rec["cost"]["trainable_params"],
                "trainable_pct": rec["cost"]["trainable_pct"],
                "total_train_sec": rec["cost"]["total_train_seconds"],
                "peak_vram_mb": rec["cost"]["peak_vram_mb"],
            })
        if models_dict:
            # Compute V1 vs V2 scale gap story when both are present
            scale_story = None
            if "geneformer_v1" in models_dict and "geneformer_v2" in models_dict:
                v1, v2 = models_dict["geneformer_v1"], models_dict["geneformer_v2"]
                zs_gap = round(v2["zero_shot"]["best_macro_f1"] - v1["zero_shot"]["best_macro_f1"], 4)
                ft_gap = round(v2["finetuned"]["macro_f1"] - v1["finetuned"]["macro_f1"], 4)
                scale_story = {
                    "v1_zs_f1": v1["zero_shot"]["best_macro_f1"],
                    "v2_zs_f1": v2["zero_shot"]["best_macro_f1"],
                    "v1_ft_f1": v1["finetuned"]["macro_f1"],
                    "v2_ft_f1": v2["finetuned"]["macro_f1"],
                    "zs_gap": zs_gap,
                    "ft_gap": ft_gap,
                    "gap_change": round(ft_gap - zs_gap, 4),
                    "v1_gain": v1["comparison"]["delta_macro_f1"],
                    "v2_gain": v2["comparison"]["delta_macro_f1"],
                }
            by_dataset[ds_key] = {
                "dataset": ds_key,
                "label": spec["label"],
                "tissue_refs": tissue_refs,
                "scale_story": scale_story,
                "models": models_dict,
            }

    master = {"datasets": by_dataset, "rows": csv_rows}
    (FT_DIR / "finetuning_summary.json").write_text(json.dumps(master, indent=2, ensure_ascii=False), encoding="utf-8")
    if csv_rows:
        pd.DataFrame(csv_rows).to_csv(FT_DIR / "finetuning_summary.csv", index=False)
    return master


# ======================================================================
# CLI Entry Point
# ======================================================================

def main():
    parser = argparse.ArgumentParser(description="Leak-free LOGO LoRA Fine-Tuning Benchmark")
    parser.add_argument("--datasets", nargs="+", default=["kang", "pancreas", "lung"], choices=list(DATASET_SPECS.keys()))
    parser.add_argument("--models", nargs="+", default=["cellplm", "geneformer_v1", "geneformer_v2"], choices=list(MODEL_DISPLAY.keys()))
    parser.add_argument("--max-epochs", type=int, default=None, help="Override max epochs (default: 10 for GF, 25 for CellPLM)")
    parser.add_argument("--patience", type=int, default=None, help="Override early stopping patience")
    parser.add_argument("--max-len", type=int, default=1024, help="Max token length for Geneformer V1/V2")
    parser.add_argument("--no-grad-ckpt", action="store_true", help="Disable activation checkpointing for faster training when VRAM allows")
    parser.add_argument("--micro-bs", type=int, default=None, help="Override micro batch size for Geneformer (effective batch size stays 32)")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--dry-run", action="store_true", help="Run only fold 0 with 2 epochs to verify speed/VRAM/no leakage")
    parser.add_argument("--force", action="store_true", help="Re-run folds even if cached on disk")
    parser.add_argument("--aggregate-only", action="store_true", help="Only rebuild master summary from cached results")
    args = parser.parse_args()

    if torch.cuda.is_available():
        torch.backends.cuda.matmul.allow_tf32 = True
        torch.backends.cudnn.allow_tf32 = True

    if args.aggregate_only:
        m = rebuild_master_summary()
        print(f"Rebuilt master summary: {len(m['rows'])} (dataset x model) rows.", flush=True)
        return

    print(
        f"[Fine-Tuning] Device: {'CUDA ' + torch.cuda.get_device_name(0) if torch.cuda.is_available() else 'CPU'} | "
        f"datasets={args.datasets} | models={args.models} | dry_run={args.dry_run}",
        flush=True,
    )

    for ds_key in args.datasets:
        spec = DATASET_SPECS[ds_key]
        adata = ad.read_h5ad(spec["file"])
        labels = adata.obs[spec["label_key"]].astype(str).to_numpy()
        batches = adata.obs[spec["batch_key"]].astype(str).to_numpy()
        le = LabelEncoder()
        y_int = le.fit_transform(labels)
        classes = [str(c) for c in le.classes_.tolist()]
        folds = list(LeaveOneGroupOut().split(np.zeros(len(labels)), labels, batches))
        print(f"\n=== Dataset: {spec['label']} ({adata.n_obs} cells, {len(classes)} classes, {len(folds)} LOGO folds) ===", flush=True)

        for model_key in args.models:
            default_epochs = 30 if model_key == "cellplm" else (10 if model_key == "geneformer_v1" else 8)
            default_patience = 6 if model_key == "cellplm" else 3
            max_ep = 2 if args.dry_run else (args.max_epochs or default_epochs)
            pat = 2 if args.dry_run else (args.patience or default_patience)

            print(f"\n--- Model: {MODEL_DISPLAY[model_key]} (max_epochs={max_ep}, patience={pat}) ---", flush=True)

            # Prepare model-specific input once per dataset (purely per-cell, zero cross-cell leakage)
            if model_key in ("geneformer_v1", "geneformer_v2"):
                ver = "v1" if model_key == "geneformer_v1" else "v2"
                seqs, pad_id, tok_stats = tokenize_geneformer(adata, version=ver, max_len=args.max_len)
                print(f"  Tokenization ({ver}): {tok_stats}", flush=True)
            else:
                # Inspect gene_set once via lightweight config read
                cfg_path = WORK / "cellplm_assets" / "ckpt" / "ckpt" / "20231027_85M.config.json"
                gene_set = set(json.loads(cfg_path.read_text(encoding="utf-8"))["gene_list"])
                X_cplm, gene_list = _prepare_cellplm_matrix(adata, gene_set)
                print(f"  CellPLM matched genes: {len(gene_list)} / {adata.n_vars}", flush=True)

            fold_indices = [0] if args.dry_run else list(range(len(folds)))
            for f_i in fold_indices:
                tr_idx, te_idx = folds[f_i]
                fold_cache = FOLDS_DIR / f"{ds_key}_{model_key}_fold{f_i}.npz"
                if not args.dry_run and not args.force and fold_cache.exists():
                    z = np.load(fold_cache, allow_pickle=False)
                    fm = json.loads(str(z["meta_json"][0]))
                    print(f"  Fold {f_i + 1}/{len(folds)} [CACHED] test_f1={fm['test_fold_f1']:.4f} ({fm['seconds']}s)", flush=True)
                    continue

                fold_seed = args.seed + f_i * 31
                if model_key in ("geneformer_v1", "geneformer_v2"):
                    ver = "v1" if model_key == "geneformer_v1" else "v2"
                    out = train_fold_geneformer(
                        ver, seqs, pad_id, y_int, len(classes), tr_idx, te_idx,
                        seed=fold_seed, max_epochs=max_ep, patience=pat,
                        use_grad_ckpt=(not args.no_grad_ckpt),
                        micro_bs_override=args.micro_bs,
                    )
                else:
                    out = train_fold_cellplm(
                        X_cplm, gene_list, y_int, len(classes), tr_idx, te_idx,
                        seed=fold_seed, max_epochs=max_ep, patience=pat,
                    )

                fm = out["meta"]
                print(
                    f"  Fold {f_i + 1}/{len(folds)} (test={len(te_idx)} cells): "
                    f"best_ep={fm['best_epoch']}/{max_ep}, val_f1={fm['best_val_f1']:.4f}, "
                    f"test_f1={fm['test_fold_f1']:.4f}, time={fm['seconds']}s, "
                    f"VRAM={fm['peak_vram_mb']}MB, trainable={fm['trainable_params']:,}/{fm['total_params']:,}",
                    flush=True,
                )
                if not args.dry_run:
                    preds_str = np.asarray(classes, dtype=str)[np.argmax(out["probs"], axis=1)]
                    np.savez_compressed(
                        fold_cache,
                        test_idx=te_idx.astype(np.int64),
                        probs=out["probs"].astype(np.float32),
                        preds=preds_str,
                        embeddings=out["embeddings"].astype(np.float32),
                        meta_json=np.array([json.dumps(fm, ensure_ascii=False)]),
                    )

            if not args.dry_run:
                rec = evaluate_and_save_pair(ds_key, model_key, adata, folds, classes)
                c = rec["comparison"]
                mc = c.get("mcnemar_vs_best_zs") or {}
                print(
                    f"  >>> DONE {ds_key} / {MODEL_DISPLAY[model_key]}: "
                    f"ZS F1={rec['zero_shot']['best_macro_f1']:.4f} -> FT F1={rec['finetuned']['macro_f1']:.4f} "
                    f"(Δ={c['delta_macro_f1']:+.4f}, McNemar p={mc.get('p_raw', 1.0):.4g} {mc.get('stars', '')}) | "
                    f"AUC={rec['finetuned']['roc_auc_macro_ovr']:.4f} | "
                    f"scIB {rec['zero_shot']['scib']['overall_scib']:.4f} -> {rec['finetuned']['scib']['overall_scib']:.4f} | "
                    f"total={rec['cost']['total_train_seconds']}s, peak VRAM={rec['cost']['peak_vram_mb']}MB",
                    flush=True,
                )
                rebuild_master_summary()


if __name__ == "__main__":
    main()
