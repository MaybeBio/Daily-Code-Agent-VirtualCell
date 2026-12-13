#!/usr/bin/env python3
"""
scGPT Whole-Human 6-Fold LODO Fine-Tuning on GSE163973 (8 fibroblast subtypes).

Highlights:
  - Pure PyTorch 2.x SDPA (native FlashAttention-2 / Memory-Efficient Attention)
    exact re-implementation of scGPT_human TransformerModel:
      * 100% exact state_dict key match for all 153 backbone tensors
        (`encoder`, `value_encoder`, `transformer_encoder.layers.0..11`).
      * ZERO dependency on `scgpt`, `torchtext`, or compiled `flash-attn`!
  - Automatic Ensembl -> Gene Symbol translation via `scGPT_human/gene_info.csv`
    (deduplicates multi-mapping symbols by highest total expression across cohort).
  - Official scGPT preprocessing: per-cell normalize_total(1e4) + log1p +
    per-cell 51-bin quantile binning (`n_bins=51`) + `<cls>` prepending.
  - Strict zero-leakage 6-fold Leave-One-Donor-Out (KF1..NF3); early stopping
    uses an inner validation donor (NEVER the held-out test donor).
"""

from __future__ import annotations

import argparse
import json
import os
import time
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.utils.data import DataLoader, Dataset
from transformers import get_cosine_schedule_with_warmup

from common_gse163973 import (
    CLASS_TO_IDX,
    CLASSES_8,
    FOLDS_6,
    IDX_TO_CLASS,
    compute_class_weights,
    compute_metrics,
    get_cuda_peak_mem_gb,
    load_gse163973_8class,
    reset_cuda_peak_mem,
    save_method_outputs,
    set_seed,
)


# ---------------------------------------------------------------------------
# Pure PyTorch 2.x SDPA Exact scGPT Backbone (100% weight-compatible)
# ---------------------------------------------------------------------------

class ScGPTGeneEncoder(nn.Module):
    def __init__(self, num_embeddings: int, embedding_dim: int, padding_idx: int):
        super().__init__()
        self.embedding = nn.Embedding(num_embeddings, embedding_dim, padding_idx=padding_idx)
        self.enc_norm = nn.LayerNorm(embedding_dim)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        return self.enc_norm(self.embedding(x))


class ScGPTContinuousValueEncoder(nn.Module):
    def __init__(self, d_model: int, dropout: float = 0.2, max_value: float = 512.0):
        super().__init__()
        self.dropout = nn.Dropout(dropout)
        self.linear1 = nn.Linear(1, d_model)
        self.activation = nn.ReLU()
        self.linear2 = nn.Linear(d_model, d_model)
        self.norm = nn.LayerNorm(d_model)
        self.max_value = max_value

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        x = x.unsqueeze(-1)
        x = torch.clamp(x, max=self.max_value)
        x = self.activation(self.linear1(x))
        x = self.linear2(x)
        x = self.norm(x)
        return self.dropout(x)


class ScGPTSDPAAttention(nn.Module):
    """Parameter names (`Wqkv`, `out_proj`) match scGPT FlashMHA 1:1."""

    def __init__(self, d_model: int, nhead: int, dropout: float = 0.2):
        super().__init__()
        assert d_model % nhead == 0
        self.d_model = d_model
        self.nhead = nhead
        self.head_dim = d_model // nhead
        self.dropout = dropout
        self.Wqkv = nn.Linear(d_model, 3 * d_model)
        self.out_proj = nn.Linear(d_model, d_model)

    def forward(
        self,
        x: torch.Tensor,
        src_key_padding_mask: Optional[torch.Tensor] = None,
    ) -> torch.Tensor:
        B, S, D = x.shape
        qkv = self.Wqkv(x).view(B, S, 3, self.nhead, self.head_dim)
        q = qkv[:, :, 0].transpose(1, 2)  # (B, H, S, head_dim)
        k = qkv[:, :, 1].transpose(1, 2)
        v = qkv[:, :, 2].transpose(1, 2)

        attn_mask = None
        if src_key_padding_mask is not None and src_key_padding_mask.any():
            # SDPA boolean mask: True means ATTEND, False means MASK OUT
            keep = ~src_key_padding_mask.bool()  # (B, S)
            attn_mask = keep[:, None, None, :]  # (B, 1, 1, S) broadcasts to (B, H, S, S)

        drop_p = self.dropout if self.training else 0.0
        out = F.scaled_dot_product_attention(q, k, v, attn_mask=attn_mask, dropout_p=drop_p)
        out = out.transpose(1, 2).contiguous().view(B, S, D)
        return self.out_proj(out)


class ScGPTBlock(nn.Module):
    """Exact Post-LN ReLU FlashTransformerEncoderLayer matching scGPT_human weights."""

    def __init__(self, d_model: int, nhead: int, d_hid: int, dropout: float = 0.2, norm_scheme: str = "post"):
        super().__init__()
        self.self_attn = ScGPTSDPAAttention(d_model, nhead, dropout=dropout)
        self.linear1 = nn.Linear(d_model, d_hid)
        self.dropout = nn.Dropout(dropout)
        self.linear2 = nn.Linear(d_hid, d_model)
        self.norm1 = nn.LayerNorm(d_model, eps=1e-5)
        self.norm2 = nn.LayerNorm(d_model, eps=1e-5)
        self.dropout1 = nn.Dropout(dropout)
        self.dropout2 = nn.Dropout(dropout)
        self.norm_scheme = norm_scheme

    def forward(self, src: torch.Tensor, src_key_padding_mask: Optional[torch.Tensor] = None) -> torch.Tensor:
        if self.norm_scheme == "pre":
            x = self.norm1(src)
            src = src + self.dropout1(self.self_attn(x, src_key_padding_mask))
            x = self.norm2(src)
            src = src + self.dropout2(self.linear2(self.dropout(F.relu(self.linear1(x)))))
            return src
        else:
            src = self.norm1(src + self.dropout1(self.self_attn(src, src_key_padding_mask)))
            src = self.norm2(src + self.dropout2(self.linear2(self.dropout(F.relu(self.linear1(src))))))
            return src


class ScGPTTransformerEncoder(nn.Module):
    def __init__(self, nlayers: int, d_model: int, nhead: int, d_hid: int, dropout: float, norm_scheme: str = "post"):
        super().__init__()
        self.layers = nn.ModuleList(
            [ScGPTBlock(d_model, nhead, d_hid, dropout=dropout, norm_scheme=norm_scheme) for _ in range(nlayers)]
        )

    def forward(self, x: torch.Tensor, src_key_padding_mask: Optional[torch.Tensor] = None) -> torch.Tensor:
        for layer in self.layers:
            x = layer(x, src_key_padding_mask=src_key_padding_mask)
        return x


class ScGPTClassifier(nn.Module):
    def __init__(
        self,
        ntokens: int,
        d_model: int,
        nhead: int,
        d_hid: int,
        nlayers: int,
        num_classes: int,
        pad_id: int,
        dropout: float = 0.2,
        n_layers_cls: int = 3,
        pool: str = "cls",
        norm_scheme: str = "post",
    ):
        super().__init__()
        self.d_model = d_model
        self.nlayers = nlayers
        self.pool = pool
        self.encoder = ScGPTGeneEncoder(ntokens, d_model, padding_idx=pad_id)
        self.value_encoder = ScGPTContinuousValueEncoder(d_model, dropout=dropout)
        self.transformer_encoder = ScGPTTransformerEncoder(
            nlayers=nlayers,
            d_model=d_model,
            nhead=nhead,
            d_hid=d_hid,
            dropout=dropout,
            norm_scheme=norm_scheme,
        )

        # Official scGPT ClsDecoder structure (3-layer MLP with ReLU + LayerNorm)
        cls_layers: List[nn.Module] = []
        for _ in range(max(1, n_layers_cls - 1)):
            cls_layers.extend([nn.Linear(d_model, d_model), nn.ReLU(), nn.LayerNorm(d_model), nn.Dropout(dropout)])
        cls_layers.append(nn.Linear(d_model, num_classes))
        self.cls_decoder = nn.Sequential(*cls_layers)

    def load_pretrained_backbone(self, ckpt_path: str) -> Dict:
        ckpt = torch.load(ckpt_path, map_location="cpu", weights_only=True)
        backbone_prefixes = ("encoder.", "value_encoder.", "transformer_encoder.")
        backbone_sd = {k: v for k, v in ckpt.items() if k.startswith(backbone_prefixes)}

        own_sd = self.state_dict()
        own_backbone_keys = {k for k in own_sd if k.startswith(backbone_prefixes)}
        missing_in_ckpt = sorted(own_backbone_keys - set(backbone_sd.keys()))
        unexpected_in_ckpt = sorted(set(backbone_sd.keys()) - own_backbone_keys)
        assert len(missing_in_ckpt) == 0, f"Missing backbone weights in scGPT ckpt: {missing_in_ckpt[:10]}"
        assert len(unexpected_in_ckpt) == 0, f"Unexpected backbone weights in scGPT ckpt: {unexpected_in_ckpt[:10]}"

        for k, v in backbone_sd.items():
            assert own_sd[k].shape == v.shape, f"Shape mismatch for {k}: {own_sd[k].shape} vs {v.shape}"

        self.load_state_dict(backbone_sd, strict=False)
        return {
            "loaded_backbone_tensors": len(backbone_sd),
            "total_ckpt_tensors": len(ckpt),
            "skipped_pretrain_head_tensors": len(ckpt) - len(backbone_sd),
        }

    def forward(
        self,
        gene_ids: torch.Tensor,
        values: torch.Tensor,
        src_key_padding_mask: torch.Tensor,
    ) -> torch.Tensor:
        h = self.encoder(gene_ids) + self.value_encoder(values)
        h = self.transformer_encoder(h, src_key_padding_mask=src_key_padding_mask)
        if self.pool == "cls":
            cell_emb = h[:, 0, :]
        else:
            keep = (~src_key_padding_mask).unsqueeze(-1).to(h.dtype)
            # exclude <cls> at pos 0 if mean pooling non-zero genes
            keep[:, 0, :] = 0.0
            cell_emb = (h * keep).sum(dim=1) / keep.sum(dim=1).clamp(min=1.0)
        return self.cls_decoder(cell_emb)


# ---------------------------------------------------------------------------
# Preprocessing: Ensembl -> Symbol + Per-cell 51-bin Quantile Binning
# ---------------------------------------------------------------------------

def prepare_scgpt_sequences(
    adata,
    vocab_path: str,
    gene_info_path: str,
    n_bins: int = 51,
    max_seq_len: int = 1200,
) -> Tuple[List[Tuple[np.ndarray, np.ndarray]], Dict]:
    """
    Map genes to scGPT vocab, apply per-cell normalize_total(1e4) + log1p +
    per-cell quantile binning into [1..n_bins], and store per-cell non-zero
    (gene_ids, binned_values) sorted descending by expression, capped at max_seq_len-1
    (reserving slot 0 for `<cls>`).
    """
    with open(vocab_path, "r", encoding="utf-8") as f:
        vocab: Dict[str, int] = json.load(f)

    pad_id = int(vocab["<pad>"])
    cls_id = int(vocab["<cls>"])

    X = adata.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    else:
        X = X.tocsr()

    gene_totals = np.asarray(X.sum(axis=0)).ravel().astype(np.float64)

    # Translate var_names (ENSG in fib.h5ad) -> Symbol via gene_info.csv
    gi = pd.read_csv(gene_info_path)
    ens_to_sym = dict(zip(gi["feature_id"].astype(str), gi["feature_name"].astype(str)))

    # Map each column to vocab_id; deduplicate duplicate vocab_ids by highest total expression
    best_for_tok: Dict[int, Tuple[float, int]] = {}
    n_direct_sym = 0
    n_via_ens = 0
    for j, g in enumerate(adata.var_names.astype(str)):
        sym = None
        if g in vocab:
            sym = g
            n_direct_sym += 1
        elif g in ens_to_sym and ens_to_sym[g] in vocab:
            sym = ens_to_sym[g]
            n_via_ens += 1
        if sym is not None:
            tid = int(vocab[sym])
            tot = float(gene_totals[j])
            if tid not in best_for_tok or tot > best_for_tok[tid][0]:
                best_for_tok[tid] = (tot, j)

    mapped_cols = np.array([v[1] for v in best_for_tok.values()], dtype=np.int64)
    mapped_tids = np.array(list(best_for_tok.keys()), dtype=np.int32)

    # Normalize total to 1e4 (over ALL genes) + log1p on mapped subset
    cell_totals = np.asarray(X.sum(axis=1)).ravel().astype(np.float32)
    cell_totals = np.maximum(cell_totals, 1.0)

    X_sub = X[:, mapped_cols].tocsr()
    indptr = X_sub.indptr
    indices = X_sub.indices
    data = X_sub.data.astype(np.float32, copy=False)

    max_genes = max_seq_len - 1  # slot 0 is <cls>
    cell_seqs: List[Tuple[np.ndarray, np.ndarray]] = []
    lengths = np.empty(X_sub.shape[0], dtype=np.int32)

    # Official scGPT quantile binning (per-cell non-zero values -> bins 1..n_bins-1)
    q_grid = np.linspace(0.0, 1.0, n_bins)

    for i in range(X_sub.shape[0]):
        s, e = indptr[i], indptr[i + 1]
        if s == e:
            gids = np.array([cls_id], dtype=np.int32)
            vals = np.array([0.0], dtype=np.float32)
        else:
            cols = indices[s:e]
            raw_v = data[s:e]
            nz = raw_v > 0
            cols = cols[nz]
            raw_v = raw_v[nz]
            if len(cols) == 0:
                gids = np.array([cls_id], dtype=np.int32)
                vals = np.array([0.0], dtype=np.float32)
            else:
                log_v = np.log1p(raw_v * (10000.0 / cell_totals[i]))
                # Quantile bin all non-zero expressed genes in this cell
                if len(log_v) > 1 and float(log_v.max()) > float(log_v.min()):
                    edges = np.quantile(log_v, q_grid)
                    # Digitize into 1 .. n_bins-1 (same convention as scGPT Preprocessor.binning)
                    binned = np.digitize(log_v, edges[1:-1], right=False).astype(np.float32) + 1.0
                else:
                    binned = np.full(len(log_v), float(n_bins // 2), dtype=np.float32)

                # Rank descending by expression and keep top max_genes
                order = np.argsort(-log_v, kind="mergesort")
                if len(order) > max_genes:
                    order = order[:max_genes]
                sel_tids = mapped_tids[cols[order]]
                sel_bins = binned[order]

                gids = np.empty(len(sel_tids) + 1, dtype=np.int32)
                vals = np.empty(len(sel_bins) + 1, dtype=np.float32)
                gids[0] = cls_id
                vals[0] = 0.0
                gids[1:] = sel_tids
                vals[1:] = sel_bins

        cell_seqs.append((gids, vals))
        lengths[i] = len(gids)

    stats = {
        "vocab_size": len(vocab),
        "pad_id": pad_id,
        "cls_id": cls_id,
        "n_genes_direct_symbol": n_direct_sym,
        "n_genes_via_ensembl": n_via_ens,
        "n_unique_mapped_vocab_genes": len(mapped_cols),
        "n_bins": n_bins,
        "max_seq_len": max_seq_len,
        "seq_len_median": int(np.median(lengths)),
        "seq_len_p95": int(np.percentile(lengths, 95)),
        "seq_len_max": int(lengths.max()),
    }
    return cell_seqs, stats


class ScGPTDataset(Dataset):
    def __init__(self, cell_seqs: List[Tuple[np.ndarray, np.ndarray]], indices: np.ndarray, labels: np.ndarray):
        self.cell_seqs = cell_seqs
        self.indices = indices
        self.labels = labels

    def __len__(self) -> int:
        return len(self.indices)

    def __getitem__(self, i: int):
        idx = int(self.indices[i])
        gids, vals = self.cell_seqs[idx]
        return gids, vals, int(self.labels[idx])


def make_collate_fn(pad_id: int, pad_value: float = -2.0):
    def collate(batch):
        gids_list, vals_list, labels = zip(*batch)
        max_l = max(len(g) for g in gids_list)
        bs = len(gids_list)
        gene_ids = torch.full((bs, max_l), pad_id, dtype=torch.long)
        values = torch.full((bs, max_l), pad_value, dtype=torch.float32)
        pad_mask = torch.ones((bs, max_l), dtype=torch.bool)  # True = padding
        for i, (g, v) in enumerate(zip(gids_list, vals_list)):
            l = len(g)
            gene_ids[i, :l] = torch.from_numpy(g)
            values[i, :l] = torch.from_numpy(v)
            pad_mask[i, :l] = False
        return gene_ids, values, pad_mask, torch.tensor(labels, dtype=torch.long)

    return collate


class LoRALinear(nn.Module):
    """Self-contained zero-dependency LoRA adapter wrapping an nn.Linear layer."""

    def __init__(self, base_linear: nn.Linear, r: int = 16, alpha: int = 32, dropout: float = 0.1):
        super().__init__()
        self.base = base_linear
        for p in self.base.parameters():
            p.requires_grad = False
        self.r = r
        self.scaling = float(alpha) / float(r)
        self.lora_drop = nn.Dropout(dropout)
        self.lora_A = nn.Parameter(torch.empty(r, base_linear.in_features))
        self.lora_B = nn.Parameter(torch.zeros(base_linear.out_features, r))
        nn.init.kaiming_uniform_(self.lora_A, a=np.sqrt(5))

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        out = self.base(x)
        delta = F.linear(F.linear(self.lora_drop(x), self.lora_A), self.lora_B)
        return out + delta * self.scaling


def configure_trainable_params(
    model: ScGPTClassifier,
    ft_mode: str,
    unfreeze_layers: int,
    lora_r: int,
    lora_alpha: int,
    lora_dropout: float,
) -> Tuple[nn.Module, int, int]:
    if ft_mode == "full":
        for p in model.parameters():
            p.requires_grad = True
    elif ft_mode == "top_layers":
        for p in model.parameters():
            p.requires_grad = False
        start_layer = max(0, model.nlayers - unfreeze_layers)
        for idx in range(start_layer, model.nlayers):
            for p in model.transformer_encoder.layers[idx].parameters():
                p.requires_grad = True
        for p in model.cls_decoder.parameters():
            p.requires_grad = True
    elif ft_mode == "head_only":
        for p in model.parameters():
            p.requires_grad = False
        for p in model.cls_decoder.parameters():
            p.requires_grad = True
    elif ft_mode == "lora":
        for p in model.parameters():
            p.requires_grad = False
        for block in model.transformer_encoder.layers:
            block.self_attn.Wqkv = LoRALinear(block.self_attn.Wqkv, r=lora_r, alpha=lora_alpha, dropout=lora_dropout)
            block.self_attn.out_proj = LoRALinear(block.self_attn.out_proj, r=lora_r, alpha=lora_alpha, dropout=lora_dropout)
        for p in model.cls_decoder.parameters():
            p.requires_grad = True
    else:
        raise ValueError(f"Unknown ft_mode: {ft_mode}")

    n_total = sum(p.numel() for p in model.parameters())
    n_train = sum(p.numel() for p in model.parameters() if p.requires_grad)
    return model, n_train, n_total


@torch.no_grad()
def evaluate_model(
    model: nn.Module,
    loader: DataLoader,
    device: torch.device,
    use_bf16: bool,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    model.eval()
    ys, preds, probs_list = [], [], []
    amp_dtype = torch.bfloat16 if use_bf16 else torch.float32
    for gene_ids, values, pad_mask, labels in loader:
        gene_ids = gene_ids.to(device, non_blocking=True)
        values = values.to(device, non_blocking=True)
        pad_mask = pad_mask.to(device, non_blocking=True)
        with torch.amp.autocast("cuda", enabled=(device.type == "cuda" and use_bf16), dtype=amp_dtype):
            logits = model(gene_ids, values, pad_mask)
        probs = torch.softmax(logits.float(), dim=-1).cpu().numpy()
        preds.append(probs.argmax(axis=1))
        probs_list.append(probs)
        ys.append(labels.numpy())
    return np.concatenate(ys), np.concatenate(preds), np.concatenate(probs_list, axis=0)


def parse_args():
    p = argparse.ArgumentParser(description="scGPT whole-human 6-fold LODO fine-tuning on GSE163973 (8 classes)")
    p.add_argument("--h5ad", required=True, help="Path to GSE163973 fib.h5ad")
    p.add_argument("--splits_json", default="splits_gse163973_8class_6fold.json", help="Frozen 8-class 6-fold splits JSON")
    p.add_argument("--model_dir", required=True, help="Path to scGPT_human dir (args.json, vocab.json, best_model.pt, gene_info.csv)")
    p.add_argument("--out_dir", default="outputs/scgpt_whole_ft", help="Output directory")
    p.add_argument("--ft_mode", choices=["top_layers", "lora", "full", "head_only"], default="top_layers")
    p.add_argument("--unfreeze_layers", type=int, default=4, help="Top N layers unfrozen when ft_mode=top_layers")
    p.add_argument("--lora_r", type=int, default=16)
    p.add_argument("--lora_alpha", type=int, default=32)
    p.add_argument("--lora_dropout", type=float, default=0.1)
    p.add_argument("--pool", choices=["cls", "mean"], default="cls")
    p.add_argument("--max_seq_len", type=int, default=1200)
    p.add_argument("--batch_size", type=int, default=32)
    p.add_argument("--eval_batch_size", type=int, default=64)
    p.add_argument("--grad_accum", type=int, default=1)
    p.add_argument("--epochs", type=int, default=15)
    p.add_argument("--patience", type=int, default=4)
    p.add_argument("--lr", type=float, default=1e-4, help="Backbone learning rate")
    p.add_argument("--head_lr", type=float, default=5e-4, help="Classifier head learning rate")
    p.add_argument("--weight_decay", type=float, default=0.01)
    p.add_argument("--warmup_ratio", type=float, default=0.1)
    p.add_argument("--no_bf16", action="store_true")
    p.add_argument("--no_class_weight", action="store_true")
    p.add_argument("--num_workers", type=int, default=4)
    p.add_argument("--seed", type=int, default=42)
    return p.parse_args()


def main():
    args = parse_args()
    set_seed(args.seed)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    use_bf16 = (not args.no_bf16) and (device.type == "cuda") and torch.cuda.is_bf16_supported()

    with open(os.path.join(args.model_dir, "args.json"), "r", encoding="utf-8") as f:
        mcfg = json.load(f)
    n_bins = int(mcfg.get("n_bins", 51))
    pad_value = float(mcfg.get("pad_value", -2))
    d_model = int(mcfg["embsize"])
    nhead = int(mcfg["nheads"])
    d_hid = int(mcfg["d_hid"])
    nlayers = int(mcfg["nlayers"])
    dropout = float(mcfg.get("dropout", 0.2))
    n_layers_cls = int(mcfg.get("n_layers_cls", 3))
    norm_scheme = "pre" if mcfg.get("pre_norm", False) else "post"

    print(
        f"[scGPT-whole-FT] device={device} | bf16={use_bf16} | ft_mode={args.ft_mode} | "
        f"nlayers={nlayers}, d_model={d_model}, nhead={nhead}, n_bins={n_bins}",
        flush=True,
    )

    adata, splits = load_gse163973_8class(args.h5ad, args.splits_json)
    y_all = np.array([CLASS_TO_IDX[c] for c in adata.obs["cluster"].astype(str)], dtype=np.int64)
    orig_cell_indices = adata.obs["orig_cell_idx"].to_numpy(dtype=np.int64)

    t_prep = time.time()
    cell_seqs, prep_stats = prepare_scgpt_sequences(
        adata,
        vocab_path=os.path.join(args.model_dir, "vocab.json"),
        gene_info_path=os.path.join(args.model_dir, "gene_info.csv"),
        n_bins=n_bins,
        max_seq_len=args.max_seq_len,
    )
    print(f"[Preprocess] Done in {time.time()-t_prep:.1f}s | {prep_stats}", flush=True)
    collate_fn = make_collate_fn(prep_stats["pad_id"], pad_value=pad_value)

    ckpt_path = os.path.join(args.model_dir, "best_model.pt")
    fold_rows = []
    oof_rows = []
    load_report = None
    n_train_params = None
    n_total_params = None

    for fold_idx, fold in enumerate(FOLDS_6):
        set_seed(args.seed + fold_idx)
        reset_cuda_peak_mem()
        t_fold = time.time()

        finfo = splits["folds"][fold]
        tr_idx = np.array(finfo["train_inner_subset_indices"], dtype=np.int64)
        val_idx = np.array(finfo["val_subset_indices"], dtype=np.int64)
        te_idx = np.array(finfo["test_subset_indices"], dtype=np.int64)
        val_donor = finfo["val_donor"]

        tr_loader = DataLoader(
            ScGPTDataset(cell_seqs, tr_idx, y_all),
            batch_size=args.batch_size,
            shuffle=True,
            num_workers=args.num_workers,
            pin_memory=(device.type == "cuda"),
            collate_fn=collate_fn,
        )
        val_loader = DataLoader(
            ScGPTDataset(cell_seqs, val_idx, y_all),
            batch_size=args.eval_batch_size,
            shuffle=False,
            num_workers=args.num_workers,
            pin_memory=(device.type == "cuda"),
            collate_fn=collate_fn,
        )
        te_loader = DataLoader(
            ScGPTDataset(cell_seqs, te_idx, y_all),
            batch_size=args.eval_batch_size,
            shuffle=False,
            num_workers=args.num_workers,
            pin_memory=(device.type == "cuda"),
            collate_fn=collate_fn,
        )

        model = ScGPTClassifier(
            ntokens=prep_stats["vocab_size"],
            d_model=d_model,
            nhead=nhead,
            d_hid=d_hid,
            nlayers=nlayers,
            num_classes=len(CLASSES_8),
            pad_id=prep_stats["pad_id"],
            dropout=dropout,
            n_layers_cls=n_layers_cls,
            pool=args.pool,
            norm_scheme=norm_scheme,
        )
        load_report = model.load_pretrained_backbone(ckpt_path)
        model, n_train_params, n_total_params = configure_trainable_params(
            model,
            ft_mode=args.ft_mode,
            unfreeze_layers=args.unfreeze_layers,
            lora_r=args.lora_r,
            lora_alpha=args.lora_alpha,
            lora_dropout=args.lora_dropout,
        )
        model.to(device)

        if fold_idx == 0:
            print(
                f"[Model] {load_report} | trainable={n_train_params:,} / {n_total_params:,} "
                f"({100.0*n_train_params/n_total_params:.2f}%)",
                flush=True,
            )

        backbone_params = [p for n, p in model.named_parameters() if p.requires_grad and not n.startswith("cls_decoder.")]
        head_params = [p for n, p in model.named_parameters() if p.requires_grad and n.startswith("cls_decoder.")]
        param_groups = []
        if backbone_params:
            param_groups.append({"params": backbone_params, "lr": args.lr})
        if head_params:
            param_groups.append({"params": head_params, "lr": args.head_lr})

        optimizer = torch.optim.AdamW(param_groups, weight_decay=args.weight_decay)
        steps_per_epoch = max(1, int(np.ceil(len(tr_loader) / args.grad_accum)))
        total_steps = steps_per_epoch * args.epochs
        scheduler = get_cosine_schedule_with_warmup(
            optimizer,
            num_warmup_steps=int(total_steps * args.warmup_ratio),
            num_training_steps=total_steps,
        )

        if args.no_class_weight:
            criterion = nn.CrossEntropyLoss()
        else:
            cw = torch.tensor(compute_class_weights(y_all[tr_idx], len(CLASSES_8)), device=device)
            criterion = nn.CrossEntropyLoss(weight=cw)

        best_val_f1 = -1.0
        best_epoch = 0
        best_state = None
        no_improve = 0
        amp_dtype = torch.bfloat16 if use_bf16 else torch.float32

        for epoch in range(1, args.epochs + 1):
            model.train()
            optimizer.zero_grad(set_to_none=True)
            running_loss = 0.0
            for step, (gene_ids, values, pad_mask, labels) in enumerate(tr_loader, start=1):
                gene_ids = gene_ids.to(device, non_blocking=True)
                values = values.to(device, non_blocking=True)
                pad_mask = pad_mask.to(device, non_blocking=True)
                labels = labels.to(device, non_blocking=True)
                with torch.amp.autocast("cuda", enabled=(device.type == "cuda" and use_bf16), dtype=amp_dtype):
                    logits = model(gene_ids, values, pad_mask)
                    loss = criterion(logits, labels) / args.grad_accum
                loss.backward()
                running_loss += float(loss.item()) * args.grad_accum

                if step % args.grad_accum == 0 or step == len(tr_loader):
                    torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
                    optimizer.step()
                    scheduler.step()
                    optimizer.zero_grad(set_to_none=True)

            vy, vp, _ = evaluate_model(model, val_loader, device, use_bf16)
            val_m = compute_metrics(vy, vp)
            val_f1 = val_m["macro_f1"]
            print(
                f"  [{fold}|val={val_donor}] ep {epoch:02d}/{args.epochs} "
                f"loss={running_loss/len(tr_loader):.4f} val_macro_f1={val_f1:.4f}",
                flush=True,
            )
            if val_f1 > best_val_f1 + 1e-4:
                best_val_f1 = val_f1
                best_epoch = epoch
                best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
                no_improve = 0
            else:
                no_improve += 1
                if no_improve >= args.patience:
                    print(f"  [{fold}] Early stopped at epoch {epoch} (best_epoch={best_epoch}, val_f1={best_val_f1:.4f})", flush=True)
                    break

        assert best_state is not None
        model.load_state_dict(best_state)
        ty, tp, tprobs = evaluate_model(model, te_loader, device, use_bf16)
        te_m = compute_metrics(ty, tp)
        fold_sec = round(time.time() - t_fold, 1)
        peak_gb = get_cuda_peak_mem_gb()

        row = {
            "fold": fold,
            "val_donor": val_donor,
            "n_train_inner": int(len(tr_idx)),
            "n_val": int(len(val_idx)),
            "n_test": int(len(te_idx)),
            "best_epoch": best_epoch,
            "stopped_epoch": epoch,
            "early_stopped": bool(epoch < args.epochs),
            "best_val_macro_f1": round(float(best_val_f1), 4),
            "macro_f1": te_m["macro_f1"],
            "weighted_f1": te_m["weighted_f1"],
            "balanced_acc": te_m["balanced_acc"],
            "accuracy": te_m["accuracy"],
            "fold_seconds": fold_sec,
            "peak_vram_gb": peak_gb,
        }
        for c, v in te_m["per_class_f1"].items():
            row[f"f1_{c}"] = v
        fold_rows.append(row)

        for local_i, sub_idx in enumerate(te_idx):
            rec = {
                "cell": int(orig_cell_indices[sub_idx]),
                "fold": fold,
                "y_true": IDX_TO_CLASS[int(ty[local_i])],
                "y_pred": IDX_TO_CLASS[int(tp[local_i])],
            }
            for ci, cname in enumerate(CLASSES_8):
                rec[f"prob_{cname}"] = round(float(tprobs[local_i, ci]), 5)
            oof_rows.append(rec)

        print(
            f"[DONE {fold}] test_macro_f1={te_m['macro_f1']:.4f} | bal_acc={te_m['balanced_acc']:.4f} | "
            f"best_ep={best_epoch} | time={fold_sec:.1f}s | peak_vram={peak_gb:.2f}GB",
            flush=True,
        )

        del model, optimizer, scheduler, best_state
        if device.type == "cuda":
            torch.cuda.empty_cache()

    res_csv, oof_csv, sum_json = save_method_outputs(
        out_dir=args.out_dir,
        method_tag=f"scgpt_whole_ft_{args.ft_mode}",
        fold_rows=fold_rows,
        oof_rows=oof_rows,
        extra_meta={
            "cli_args": vars(args),
            "model_args_json": mcfg,
            "preprocess": prep_stats,
            "backbone_load_report": load_report,
            "n_trainable_params": n_train_params,
            "n_total_params": n_total_params,
            "bf16": use_bf16,
        },
    )
    print(f"\n[SAVED] {res_csv}\n[SAVED] {oof_csv}\n[SAVED] {sum_json}", flush=True)


if __name__ == "__main__":
    main()
