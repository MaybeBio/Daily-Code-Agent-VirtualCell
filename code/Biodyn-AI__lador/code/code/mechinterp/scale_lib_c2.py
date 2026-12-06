"""Portable core for the RunPod data-scale run: model + tokenizer + batching.

Self-contained faithful port of route_a/scgpt/{32_pretrain_scratch.py, scgpt_io.py} so it runs on a fresh
GPU pod with only torch + numpy.  The model, the sqnorm quadratic attention, the bilinear FFN, the 51-bin
value tokenization, and the masked-value objective are byte-for-byte the same as the local 52M scaled run —
the ONLY thing that changes on RunPod is the training data (71k local cells -> ~1M CELLxGENE cells).
"""
import numpy as np
import torch
import torch.nn as nn
import math

N_BINS = 51
MAXLEN = 512
PAD_VALUE = -2.0


# ---------------- tokenizer (faithful to scgpt_io.tokenize_cell_scgpt) ----------------
def _digitize(x, bins, rng):
    left = np.digitize(x, bins)
    right = np.digitize(x, bins, right=True)
    rands = rng.random(len(x))
    return np.ceil(rands * (right - left) + left).astype(np.int64)


def bin_row(expr_nonzero, n_bins, rng):
    """Quantile-bin a cell's nonzero expression into 1..n_bins-1 (scGPT binning; 0 reserved for zeros)."""
    bins = np.quantile(expr_nonzero, np.linspace(0, 1, n_bins - 1))
    return _digitize(expr_nonzero, bins, rng)


def tokenize_csr_row(col_idx, values, col2vocab, rng, max_seq_len=MAXLEN, n_bins=N_BINS, pad_token=None):
    """Tokenize one cell given its sparse (col_idx, values). col2vocab maps gene-column -> vocab id (or -1).
    Returns (gene_ids[max_seq_len] int32, gene_values[max_seq_len] float32, n_genes) or None."""
    vids, expr = [], []
    for c, v in zip(col_idx, values):
        vid = col2vocab[c]
        if vid >= 0 and v > 0:
            vids.append(vid); expr.append(v)
    if not vids:
        return None
    vids = np.asarray(vids, dtype=np.int64); expr = np.asarray(expr, dtype=np.float32)
    order = np.argsort(-expr)                       # scGPT: sort by expression desc (truncation only)
    vids, expr = vids[order], expr[order]
    if len(vids) > max_seq_len:
        vids, expr = vids[:max_seq_len], expr[:max_seq_len]
    vals = bin_row(expr, n_bins, rng).astype(np.float32)
    n = len(vids); pad = max_seq_len - n
    gid = np.pad(vids, (0, pad), constant_values=pad_token).astype(np.int32)
    val = np.pad(vals, (0, pad), constant_values=PAD_VALUE).astype(np.float32)
    return gid, val, n


# ---------------- model (faithful to 32_pretrain_scratch.py) ----------------
class QuadAttn(nn.Module):
    """sqnorm quadratic attention: a = s^2 / sum s^2 (the Route-A attention)."""
    def __init__(self, d, h):
        super().__init__()
        self.h, self.dh, self.d = h, d // h, d
        self.Wq, self.Wk, self.Wv, self.Wo = (nn.Linear(d, d) for _ in range(4))

    def forward(self, x, pad):
        B, L, _ = x.shape
        q = self.Wq(x).view(B, L, self.h, self.dh).transpose(1, 2)
        k = self.Wk(x).view(B, L, self.h, self.dh).transpose(1, 2)
        v = self.Wv(x).view(B, L, self.h, self.dh).transpose(1, 2)
        s = (q @ k.transpose(-2, -1)) / math.sqrt(self.dh)
        s = s.masked_fill(pad[:, None, None, :], 0.0)
        a = s * s
        a = a / (a.sum(-1, keepdim=True) + 1e-6)
        return self.Wo((a @ v).transpose(1, 2).reshape(B, L, self.d))


class SoftmaxAttn(nn.Module):
    """Ordinary softmax attention, for the C2 2x2 control.

    Deliberately identical to QuadAttn everywhere except the normaliser: same four projections, so
    the parameter count matches exactly, same 1/sqrt(dh) scale, same head split. The ONLY difference
    is a = softmax(s) instead of a = s^2 / sum s^2.

    The padding mask has to change with it. QuadAttn fills padded scores with 0.0, which gives them
    zero weight because the numerator is s^2. Softmax must fill with -inf instead, since exp(0) = 1
    would give every padded position a real share of the attention.
    """
    def __init__(self, d, h):
        super().__init__()
        self.h, self.dh, self.d = h, d // h, d
        self.Wq, self.Wk, self.Wv, self.Wo = (nn.Linear(d, d) for _ in range(4))

    def forward(self, x, pad):
        B, L, _ = x.shape
        q = self.Wq(x).view(B, L, self.h, self.dh).transpose(1, 2)
        k = self.Wk(x).view(B, L, self.h, self.dh).transpose(1, 2)
        v = self.Wv(x).view(B, L, self.h, self.dh).transpose(1, 2)
        s = (q @ k.transpose(-2, -1)) / math.sqrt(self.dh)
        s = s.masked_fill(pad[:, None, None, :], float("-inf"))
        a = torch.softmax(s, dim=-1)
        a = torch.nan_to_num(a, nan=0.0)          # a row that is entirely padding
        return self.Wo((a @ v).transpose(1, 2).reshape(B, L, self.d))


class BilinearFFN(nn.Module):
    def __init__(self, d, dff):
        super().__init__()
        self.linear1a = nn.Linear(d, dff); self.linear1b = nn.Linear(d, dff)
        self.linear2 = nn.Linear(dff, d)

    def forward(self, x):
        return self.linear2(self.linear1a(x) * self.linear1b(x))


class GeluFFN(nn.Module):
    def __init__(self, d, dff):
        super().__init__()
        self.linear1 = nn.Linear(d, dff); self.linear2 = nn.Linear(dff, d)

    def forward(self, x):
        return self.linear2(nn.functional.gelu(self.linear1(x)))


class Block(nn.Module):
    def __init__(self, d, h, dff, kind, attn="sqnorm"):
        super().__init__()
        self.attn = QuadAttn(d, h) if attn == "sqnorm" else SoftmaxAttn(d, h)
        self.ffn = BilinearFFN(d, dff) if kind == "bilinear" else GeluFFN(d, dff)
        self.norm1 = nn.LayerNorm(d); self.norm2 = nn.LayerNorm(d)

    def forward(self, x, pad):
        x = self.norm1(x + self.attn(x, pad))
        return self.norm2(x + self.ffn(x))


class ScratchSCGPT(nn.Module):
    def __init__(self, V, kind="bilinear", d=512, nl=8, nh=4, dff=1024, n_bins=N_BINS,
                 attn="sqnorm"):
        super().__init__()
        self.kind, self.d, self.nl, self.nh, self.dff, self.n_bins = kind, d, nl, nh, dff, n_bins
        self.attn_kind = attn
        dff_eff = dff if kind == "bilinear" else int(dff * 1.5)
        self.gene_emb = nn.Embedding(V, d)
        self.val_emb = nn.Embedding(n_bins + 2, d)             # bins 0..n_bins-1 + mask + pad
        self.blocks = nn.ModuleList([Block(d, nh, dff_eff, kind, attn) for _ in range(nl)])
        self.dec = nn.Sequential(nn.Linear(d, d), nn.GELU(), nn.Linear(d, 1))

    def encode(self, gid, vbin, pad):
        x = self.gene_emb(gid) + self.val_emb(vbin)
        for b in self.blocks:
            x = b(x, pad)
        return x

    def forward(self, gid, vbin, pad):
        return self.dec(self.encode(gid, vbin, pad)).squeeze(-1)


def batch_of(data, idx, dev, rng, mask_ratio, n_bins=N_BINS):
    gid = data["gid"][idx].long().to(dev)
    val = data["val"][idx].to(dev)
    n = data["n"][idx].to(dev)
    L = gid.shape[1]
    ar = torch.arange(L, device=dev)[None, :]
    pad = ar >= n[:, None]
    vbin = val.clamp(0, n_bins - 1).long()
    vbin = torch.where(pad, torch.full_like(vbin, n_bins + 1), vbin)          # pad token
    r = torch.rand(gid.shape, device=dev, generator=rng)
    mask = (~pad) & (r < mask_ratio)
    vin = torch.where(mask, torch.full_like(vbin, n_bins), vbin)              # mask token
    return gid, vin, pad, mask, val
