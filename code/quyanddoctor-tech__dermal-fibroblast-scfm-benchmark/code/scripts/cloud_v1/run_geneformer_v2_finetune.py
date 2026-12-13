#!/usr/bin/env python3
"""
Geneformer V2-104M 6-Fold LODO Fine-Tuning on GSE163973 (8 fibroblast subtypes).

Highlights:
  - Self-contained rank-value encoder using official Geneformer V2 (gc104M)
    gene_median_dictionary_gc104M.pkl and token_dictionary_gc104M.pkl
    (NO `geneformer`, `datasets`, or `loompy` package dependency!).
  - Strict zero-leakage 6-fold Leave-One-Donor-Out (KF1..NF3); early stopping
    uses an inner validation donor (NEVER the held-out test donor).
  - Supports bf16 AMP on 24 GB Linux GPU (AutoDL RTX 4090) and 3 fine-tuning modes:
      * top_layers (default): unfreeze top N transformer layers + classifier head
      * lora: PEFT LoRA (requires `peft`) on query/key/value/dense + classifier head
      * full: full-parameter fine-tuning
  - Logs per-fold validation early-stopping epoch/F1, test metrics, wall time,
    peak VRAM, and OOF cell-level predictions aligned with oof_8.csv.
"""

from __future__ import annotations

import argparse
import copy
import os
import pickle
import time
from typing import Dict, List, Tuple

import numpy as np
import scipy.sparse as sp
import torch
import torch.nn as nn
from torch.utils.data import DataLoader, Dataset
from transformers import AutoConfig, AutoModel, get_cosine_schedule_with_warmup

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


def tokenize_cells_geneformer_v2(
    adata,
    token_dict_path: str,
    median_dict_path: str,
    max_len: int = 2048,
) -> Tuple[List[np.ndarray], Dict]:
    """
    Exact Geneformer V2 (gc104M) rank-value encoding from raw integer counts:
      1. Keep genes present in token_dictionary_gc104M & gene_median_dictionary_gc104M.
      2. For each cell: normalize non-zero counts by (10,000 / cell_total_umi) / gene_median.
      3. Rank descending, prepend <cls>, truncate to (max_len - 1), append <eos>.
    """
    with open(token_dict_path, "rb") as f:
        token_dict: Dict[str, int] = pickle.load(f)
    with open(median_dict_path, "rb") as f:
        median_dict: Dict[str, float] = pickle.load(f)

    pad_id = int(token_dict["<pad>"])
    cls_id = int(token_dict["<cls>"])
    eos_id = int(token_dict["<eos>"])

    # Determine Ensembl IDs from adata.var
    if "ensembl_id" in adata.var.columns:
        ens_ids = adata.var["ensembl_id"].astype(str).tolist()
    else:
        ens_ids = adata.var_names.astype(str).tolist()

    valid_col_idx = []
    valid_tok_ids = []
    valid_medians = []
    for j, eid in enumerate(ens_ids):
        if eid in token_dict and eid in median_dict and median_dict[eid] > 0:
            valid_col_idx.append(j)
            valid_tok_ids.append(int(token_dict[eid]))
            valid_medians.append(float(median_dict[eid]))

    valid_col_idx_arr = np.array(valid_col_idx, dtype=np.int64)
    valid_tok_arr = np.array(valid_tok_ids, dtype=np.int32)
    valid_inv_med = (1.0 / np.array(valid_medians, dtype=np.float32))

    X = adata.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    else:
        X = X.tocsr()

    # Cell total counts across ALL genes (official Geneformer n_counts denominator)
    if "n_counts" in adata.obs.columns:
        cell_totals = adata.obs["n_counts"].to_numpy(dtype=np.float32)
    else:
        cell_totals = np.asarray(X.sum(axis=1)).ravel().astype(np.float32)
    cell_totals = np.maximum(cell_totals, 1.0)

    X_sub = X[:, valid_col_idx_arr].tocsr()
    indptr = X_sub.indptr
    indices = X_sub.indices
    data = X_sub.data.astype(np.float32, copy=False)

    max_genes = max_len - 2  # reserve <cls> and <eos>
    seqs: List[np.ndarray] = []
    lengths = np.empty(X_sub.shape[0], dtype=np.int32)

    for i in range(X_sub.shape[0]):
        s, e = indptr[i], indptr[i + 1]
        if s == e:
            seq = np.array([cls_id, eos_id], dtype=np.int32)
        else:
            cols = indices[s:e]
            vals = data[s:e]
            nz = vals > 0
            cols = cols[nz]
            vals = vals[nz]
            if len(cols) == 0:
                seq = np.array([cls_id, eos_id], dtype=np.int32)
            else:
                norm_vals = (vals * (10000.0 / cell_totals[i])) * valid_inv_med[cols]
                order = np.argsort(-norm_vals, kind="mergesort")
                if len(order) > max_genes:
                    order = order[:max_genes]
                tok_seq = valid_tok_arr[cols[order]]
                seq = np.empty(len(tok_seq) + 2, dtype=np.int32)
                seq[0] = cls_id
                seq[1:-1] = tok_seq
                seq[-1] = eos_id
        seqs.append(seq)
        lengths[i] = len(seq)

    tok_stats = {
        "n_genes_total": int(adata.n_vars),
        "n_genes_mapped_gf_v2": int(len(valid_col_idx)),
        "pad_id": pad_id,
        "cls_id": cls_id,
        "eos_id": eos_id,
        "max_len": max_len,
        "seq_len_median": int(np.median(lengths)),
        "seq_len_p95": int(np.percentile(lengths, 95)),
        "seq_len_max": int(lengths.max()),
    }
    return seqs, tok_stats


class RankSeqDataset(Dataset):
    def __init__(self, seqs: List[np.ndarray], indices: np.ndarray, labels: np.ndarray):
        self.seqs = seqs
        self.indices = indices
        self.labels = labels

    def __len__(self) -> int:
        return len(self.indices)

    def __getitem__(self, i: int):
        idx = int(self.indices[i])
        return self.seqs[idx], int(self.labels[idx])


def make_collate_fn(pad_id: int):
    def collate(batch):
        seqs, labels = zip(*batch)
        max_l = max(len(s) for s in seqs)
        bs = len(seqs)
        input_ids = torch.full((bs, max_l), pad_id, dtype=torch.long)
        attn_mask = torch.zeros((bs, max_l), dtype=torch.long)
        for i, s in enumerate(seqs):
            l = len(s)
            input_ids[i, :l] = torch.from_numpy(s)
            attn_mask[i, :l] = 1
        return input_ids, attn_mask, torch.tensor(labels, dtype=torch.long)

    return collate


class GeneformerV2Classifier(nn.Module):
    def __init__(
        self,
        model_dir: str,
        num_classes: int = 8,
        pool: str = "mean",
        dropout: float = 0.1,
        grad_checkpoint: bool = False,
    ):
        super().__init__()
        self.config = AutoConfig.from_pretrained(model_dir, local_files_only=True)
        self.backbone = AutoModel.from_pretrained(
            model_dir, config=self.config, local_files_only=True
        )
        if grad_checkpoint and hasattr(self.backbone, "gradient_checkpointing_enable"):
            self.backbone.gradient_checkpointing_enable()
        self.pool = pool
        h = self.config.hidden_size
        self.classifier = nn.Sequential(
            nn.Dropout(dropout),
            nn.Linear(h, h),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(h, num_classes),
        )

    def forward(self, input_ids: torch.Tensor, attention_mask: torch.Tensor) -> torch.Tensor:
        out = self.backbone(input_ids=input_ids, attention_mask=attention_mask)
        hidden = out.last_hidden_state  # (B, L, H)
        if self.pool == "cls":
            pooled = hidden[:, 0, :]
        else:
            # Exclude <cls> and <eos>/<pad>? Mean over all valid non-pad tokens matches GF zero-shot emb_last_mean
            mask_f = attention_mask.unsqueeze(-1).to(hidden.dtype)
            pooled = (hidden * mask_f).sum(dim=1) / mask_f.sum(dim=1).clamp(min=1.0)
        return self.classifier(pooled)


def configure_trainable_params(
    model: GeneformerV2Classifier,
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
        for p in model.backbone.parameters():
            p.requires_grad = False
        n_layers = model.config.num_hidden_layers
        start_layer = max(0, n_layers - unfreeze_layers)
        for layer_idx in range(start_layer, n_layers):
            for p in model.backbone.encoder.layer[layer_idx].parameters():
                p.requires_grad = True
        for p in model.classifier.parameters():
            p.requires_grad = True
    elif ft_mode == "head_only":
        for p in model.backbone.parameters():
            p.requires_grad = False
        for p in model.classifier.parameters():
            p.requires_grad = True
    elif ft_mode == "lora":
        from peft import LoraConfig, get_peft_model

        for p in model.backbone.parameters():
            p.requires_grad = False
        lcfg = LoraConfig(
            r=lora_r,
            lora_alpha=lora_alpha,
            lora_dropout=lora_dropout,
            target_modules=["query", "key", "value", "dense"],
            bias="none",
        )
        model.backbone = get_peft_model(model.backbone, lcfg)
        for p in model.classifier.parameters():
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
    for input_ids, attn_mask, labels in loader:
        input_ids = input_ids.to(device, non_blocking=True)
        attn_mask = attn_mask.to(device, non_blocking=True)
        with torch.amp.autocast("cuda", enabled=(device.type == "cuda" and use_bf16), dtype=amp_dtype):
            logits = model(input_ids, attn_mask)
        probs = torch.softmax(logits.float(), dim=-1).cpu().numpy()
        preds.append(probs.argmax(axis=1))
        probs_list.append(probs)
        ys.append(labels.numpy())
    return np.concatenate(ys), np.concatenate(preds), np.concatenate(probs_list, axis=0)


def parse_args():
    p = argparse.ArgumentParser(description="Geneformer V2-104M 6-fold LODO fine-tuning on GSE163973 (8 classes)")
    p.add_argument("--h5ad", required=True, help="Path to GSE163973 fib.h5ad")
    p.add_argument("--splits_json", default="splits_gse163973_8class_6fold.json", help="Frozen 8-class 6-fold splits JSON")
    p.add_argument("--model_dir", required=True, help="Path to Geneformer-V2-104M directory (config.json + model.safetensors)")
    p.add_argument("--dict_dir", required=True, help="Directory with token_dictionary_gc104M.pkl & gene_median_dictionary_gc104M.pkl")
    p.add_argument("--out_dir", default="outputs/geneformer_v2_ft", help="Output directory")
    p.add_argument("--ft_mode", choices=["top_layers", "lora", "full", "head_only"], default="top_layers")
    p.add_argument("--unfreeze_layers", type=int, default=4, help="Top N layers unfrozen when ft_mode=top_layers")
    p.add_argument("--lora_r", type=int, default=16)
    p.add_argument("--lora_alpha", type=int, default=32)
    p.add_argument("--lora_dropout", type=float, default=0.1)
    p.add_argument("--pool", choices=["mean", "cls"], default="mean")
    p.add_argument("--max_len", type=int, default=2048, help="Max token sequence length (2048 or 4096)")
    p.add_argument("--batch_size", type=int, default=16)
    p.add_argument("--eval_batch_size", type=int, default=32)
    p.add_argument("--grad_accum", type=int, default=2, help="Effective batch = batch_size * grad_accum")
    p.add_argument("--epochs", type=int, default=10)
    p.add_argument("--patience", type=int, default=3, help="Early-stopping patience on inner val donor Macro-F1")
    p.add_argument("--lr", type=float, default=5e-5, help="Backbone learning rate")
    p.add_argument("--head_lr", type=float, default=3e-4, help="Classifier head learning rate")
    p.add_argument("--weight_decay", type=float, default=0.01)
    p.add_argument("--warmup_ratio", type=float, default=0.1)
    p.add_argument("--grad_checkpoint", action="store_true", help="Enable gradient checkpointing to cut VRAM")
    p.add_argument("--no_bf16", action="store_true", help="Disable bf16 AMP")
    p.add_argument("--no_class_weight", action="store_true", help="Disable balanced class weights in CE loss")
    p.add_argument("--num_workers", type=int, default=4)
    p.add_argument("--seed", type=int, default=42)
    return p.parse_args()


def main():
    args = parse_args()
    set_seed(args.seed)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    use_bf16 = (not args.no_bf16) and (device.type == "cuda") and torch.cuda.is_bf16_supported()
    print(f"[Geneformer-V2-FT] device={device} | bf16={use_bf16} | ft_mode={args.ft_mode} | max_len={args.max_len}", flush=True)

    adata, splits = load_gse163973_8class(args.h5ad, args.splits_json)
    y_all = np.array([CLASS_TO_IDX[c] for c in adata.obs["cluster"].astype(str)], dtype=np.int64)
    orig_cell_indices = adata.obs["orig_cell_idx"].to_numpy(dtype=np.int64)

    t_tok = time.time()
    seqs, tok_stats = tokenize_cells_geneformer_v2(
        adata,
        token_dict_path=os.path.join(args.dict_dir, "token_dictionary_gc104M.pkl"),
        median_dict_path=os.path.join(args.dict_dir, "gene_median_dictionary_gc104M.pkl"),
        max_len=args.max_len,
    )
    print(f"[Tokenize] Done in {time.time()-t_tok:.1f}s | {tok_stats}", flush=True)
    collate_fn = make_collate_fn(tok_stats["pad_id"])

    fold_rows = []
    oof_rows = []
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
            RankSeqDataset(seqs, tr_idx, y_all),
            batch_size=args.batch_size,
            shuffle=True,
            num_workers=args.num_workers,
            pin_memory=(device.type == "cuda"),
            collate_fn=collate_fn,
            drop_last=False,
        )
        val_loader = DataLoader(
            RankSeqDataset(seqs, val_idx, y_all),
            batch_size=args.eval_batch_size,
            shuffle=False,
            num_workers=args.num_workers,
            pin_memory=(device.type == "cuda"),
            collate_fn=collate_fn,
        )
        te_loader = DataLoader(
            RankSeqDataset(seqs, te_idx, y_all),
            batch_size=args.eval_batch_size,
            shuffle=False,
            num_workers=args.num_workers,
            pin_memory=(device.type == "cuda"),
            collate_fn=collate_fn,
        )

        model = GeneformerV2Classifier(
            model_dir=args.model_dir,
            num_classes=len(CLASSES_8),
            pool=args.pool,
            grad_checkpoint=args.grad_checkpoint,
        )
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
                f"[Model] trainable={n_train_params:,} / {n_total_params:,} "
                f"({100.0*n_train_params/n_total_params:.2f}%)",
                flush=True,
            )

        backbone_params = [p for n, p in model.named_parameters() if p.requires_grad and not n.startswith("classifier.")]
        head_params = [p for n, p in model.named_parameters() if p.requires_grad and n.startswith("classifier.")]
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
            for step, (input_ids, attn_mask, labels) in enumerate(tr_loader, start=1):
                input_ids = input_ids.to(device, non_blocking=True)
                attn_mask = attn_mask.to(device, non_blocking=True)
                labels = labels.to(device, non_blocking=True)
                with torch.amp.autocast("cuda", enabled=(device.type == "cuda" and use_bf16), dtype=amp_dtype):
                    logits = model(input_ids, attn_mask)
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
        method_tag=f"geneformer_v2_ft_{args.ft_mode}",
        fold_rows=fold_rows,
        oof_rows=oof_rows,
        extra_meta={
            "cli_args": vars(args),
            "tokenization": tok_stats,
            "n_trainable_params": n_train_params,
            "n_total_params": n_total_params,
            "bf16": use_bf16,
        },
    )
    print(f"\n[SAVED] {res_csv}\n[SAVED] {oof_csv}\n[SAVED] {sum_json}", flush=True)


if __name__ == "__main__":
    main()
