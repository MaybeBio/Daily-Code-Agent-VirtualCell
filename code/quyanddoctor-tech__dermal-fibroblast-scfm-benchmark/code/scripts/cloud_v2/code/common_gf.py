"""Shared utilities for the v2 cloud bundle (pure PyTorch SDPA, no flash-attn/torchtext)."""
import os, json, random
import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch
import torch.nn as nn
from sklearn.metrics import f1_score
from transformers import BertModel

PAD, MASK, CLS, EOS = 0, 1, 2, 3
IGNORE = -100


def set_seed(seed=42):
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    torch.cuda.manual_seed_all(seed)


def load_token_dict(path):
    import pickle
    with open(path, "rb") as f:
        d = pickle.load(f)
    return d


def tokenize_matrix(counts_csr, ensembl_ids, token_dict, max_len, log_every=5000):
    """Rank genes by expression per cell, map to Geneformer token ids.

    Returns (ids int32 [n, max_len], mask uint8 [n, max_len]).
    """
    n = counts_csr.shape[0]
    ids = np.zeros((n, max_len), dtype=np.int32)
    mask = np.zeros((n, max_len), dtype=np.uint8)
    ens = [str(e) for e in ensembl_ids]
    tok = np.array([token_dict.get(e, -1) for e in ens], dtype=np.int64)
    keep_len = max_len - 2
    X = counts_csr.tocsr()
    for i in range(n):
        s, e = X.indptr[i], X.indptr[i + 1]
        idx = X.indices[s:e]
        val = X.data[s:e]
        if len(idx) == 0:
            seq = []
        else:
            order = np.argsort(-val)[:keep_len]
            g = idx[order]
            t = tok[g]
            t = t[t >= 0]
            seq = t.tolist()
        L = min(len(seq), keep_len)
        ids[i, 0] = CLS
        ids[i, 1:1 + L] = seq[:L]
        ids[i, 1 + L] = EOS
        mask[i, :L + 2] = 1
        if log_every and (i + 1) % log_every == 0:
            print(f"  tokenized {i + 1}/{n}", flush=True)
    return ids, mask


class GFEncoder(nn.Module):
    """Geneformer BERT backbone with the last k layers + a small head trainable."""

    def __init__(self, model_dir, n_classes, n_train_layers=4, dropout=0.2):
        super().__init__()
        self.bert = BertModel.from_pretrained(model_dir, attn_implementation="sdpa")
        for p in self.bert.parameters():
            p.requires_grad = False
        n_layers = len(self.bert.encoder.layer)
        for layer in self.bert.encoder.layer[max(0, n_layers - n_train_layers):]:
            for p in layer.parameters():
                p.requires_grad = True
        self.head = nn.Sequential(
            nn.Linear(self.bert.config.hidden_size, 256),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(256, n_classes),
        )

    def forward(self, input_ids, attention_mask):
        out = self.bert(input_ids=input_ids, attention_mask=attention_mask)
        cls = out.last_hidden_state[:, 0, :]
        return self.head(cls)


def class_weights(labels, n_classes):
    counts = np.bincount(labels, minlength=n_classes).astype(np.float64)
    counts[counts == 0] = 1.0
    w = counts.sum() / (counts * n_classes)
    return torch.tensor(w, dtype=torch.float32)


def macro_f1(y_true, y_pred):
    return float(f1_score(y_true, y_pred, average="macro", labels=sorted(set(y_true))))


def run_epoch(model, ids, mask, y, idx, optimizer=None, criterion=None, batch=16, device="cuda", train=True):
    model.train(train)
    preds = []
    losses = []
    n = len(idx)
    order = np.array(idx)
    if train:
        np.random.shuffle(order)
    for s in range(0, n, batch):
        b = order[s:s + batch]
        xb = torch.from_numpy(ids[b].astype(np.int64)).to(device)
        mb = torch.from_numpy(mask[b].astype(np.int64)).to(device)
        yb = torch.from_numpy(y[b].astype(np.int64)).to(device)
        with torch.autocast("cuda", dtype=torch.bfloat16, enabled=(device == "cuda")):
            logits = model(xb, mb)
        if train:
            loss = criterion(logits.float(), yb)
            optimizer.zero_grad(set_to_none=True)
            loss.backward()
            torch.nn.utils.clip_grad_norm_([p for p in model.parameters() if p.requires_grad], 1.0)
            optimizer.step()
            losses.append(float(loss.detach()))
        preds.append(torch.argmax(logits.float(), dim=1).detach().cpu().numpy())
    pred = np.concatenate(preds) if preds else np.array([], dtype=np.int64)
    return pred, (float(np.mean(losses)) if losses else 0.0)


def peak_vram_mb():
    if torch.cuda.is_available():
        return round(torch.cuda.max_memory_allocated() / 1024 ** 2, 1)
    return 0.0
