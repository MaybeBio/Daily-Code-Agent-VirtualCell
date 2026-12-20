# Minimal vendored scGPT architecture (inference only).
#
# Adapted from scGPT (https://github.com/bowang-lab/scGPT), files
# scgpt/model/model.py, scgpt/model/flash_layers.py (dev-temp branch) and
# scgpt/preprocess.py.  Original work:
#
#   MIT License
#   Copyright (c) 2022 suber
#
#   Permission is hereby granted, free of charge, to any person obtaining a copy
#   of this software and associated documentation files (the "Software"), to deal
#   in the Software without restriction, including without limitation the rights
#   to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
#   copies of the Software, and to permit persons to whom the Software is
#   furnished to do so, subject to the following conditions:
#
#   The above copyright notice and this permission notice shall be included in all
#   copies or substantial portions of the Software.
#
#   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
#   IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
#   FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
#   AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
#   LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
#   OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
#   SOFTWARE.
#
# Changes relative to upstream:
#   * no torchtext / flash-attn dependency; attention is implemented with
#     torch.nn.functional.scaled_dot_product_attention but keeps the upstream
#     parameter names (self_attn.Wqkv / self_attn.out_proj), so the official
#     checkpoints load with strict=True and no key remapping;
#   * the transformer blocks are iterated manually (no nn.TransformerEncoder
#     fast path), which lets callers capture / edit the residual stream after
#     every block;
#   * only the modules present in the pretrained "whole-human" checkpoint are
#     kept: gene encoder, continuous value encoder, flag encoder, post-norm
#     transformer blocks, ExprDecoder (GEP) and inner-product MVCDecoder.
from __future__ import annotations

from typing import Callable, Dict, Optional, Sequence

import numpy as np
import torch
import torch.nn.functional as F
from torch import Tensor, nn


class GeneEncoder(nn.Module):
    def __init__(self, num_embeddings: int, embedding_dim: int, padding_idx: Optional[int] = None):
        super().__init__()
        self.embedding = nn.Embedding(num_embeddings, embedding_dim, padding_idx=padding_idx)
        self.enc_norm = nn.LayerNorm(embedding_dim)

    def forward(self, x: Tensor) -> Tensor:
        return self.enc_norm(self.embedding(x))


class ContinuousValueEncoder(nn.Module):
    """Encode real number values to a vector using neural nets projection."""

    def __init__(self, d_model: int, dropout: float = 0.1, max_value: int = 512):
        super().__init__()
        self.dropout = nn.Dropout(p=dropout)
        self.linear1 = nn.Linear(1, d_model)
        self.activation = nn.ReLU()
        self.linear2 = nn.Linear(d_model, d_model)
        self.norm = nn.LayerNorm(d_model)
        self.max_value = max_value

    def forward(self, x: Tensor) -> Tensor:
        x = x.unsqueeze(-1)
        x = torch.clamp(x, max=self.max_value)
        x = self.activation(self.linear1(x))
        x = self.linear2(x)
        x = self.norm(x)
        return self.dropout(x)


class FlashStyleAttention(nn.Module):
    """Self attention with the parameter layout of flash_attn's FlashMHA
    (``Wqkv``: Linear(d, 3d) packed as [q | k | v], ``out_proj``: Linear(d, d))."""

    def __init__(self, embed_dim: int, num_heads: int):
        super().__init__()
        assert embed_dim % num_heads == 0
        self.embed_dim = embed_dim
        self.num_heads = num_heads
        self.Wqkv = nn.Linear(embed_dim, 3 * embed_dim)
        self.out_proj = nn.Linear(embed_dim, embed_dim)

    def forward(self, x: Tensor, attn_mask: Optional[Tensor]) -> Tensor:
        # attn_mask: bool, True = may attend; broadcastable to [B, H, L, L]
        B, L, D = x.shape
        qkv = self.Wqkv(x).view(B, L, 3, self.num_heads, D // self.num_heads)
        q, k, v = qkv.permute(2, 0, 3, 1, 4)  # each [B, H, L, Dh]
        ctx = F.scaled_dot_product_attention(q, k, v, attn_mask=attn_mask)
        return self.out_proj(ctx.transpose(1, 2).reshape(B, L, D))


class ScGPTBlock(nn.Module):
    """Post-norm transformer encoder layer (FlashTransformerEncoderLayer, norm_scheme='post')."""

    def __init__(self, d_model: int, nhead: int, dim_feedforward: int, dropout: float = 0.0):
        super().__init__()
        self.self_attn = FlashStyleAttention(d_model, nhead)
        self.linear1 = nn.Linear(d_model, dim_feedforward)
        self.dropout = nn.Dropout(dropout)
        self.linear2 = nn.Linear(dim_feedforward, d_model)
        self.norm1 = nn.LayerNorm(d_model)
        self.norm2 = nn.LayerNorm(d_model)
        self.dropout1 = nn.Dropout(dropout)
        self.dropout2 = nn.Dropout(dropout)

    def forward(self, src: Tensor, attn_mask: Optional[Tensor]) -> Tensor:
        src2 = self.self_attn(src, attn_mask)
        src = self.norm1(src + self.dropout1(src2))
        src2 = self.linear2(self.dropout(F.relu(self.linear1(src))))
        src = self.norm2(src + self.dropout2(src2))
        return src


class _Encoder(nn.Module):
    """Container giving the upstream state-dict prefix ``transformer_encoder.layers.N``."""

    def __init__(self, layers: Sequence[nn.Module]):
        super().__init__()
        self.layers = nn.ModuleList(layers)


class ExprDecoder(nn.Module):
    def __init__(self, d_model: int):
        super().__init__()
        self.fc = nn.Sequential(
            nn.Linear(d_model, d_model),
            nn.LeakyReLU(),
            nn.Linear(d_model, d_model),
            nn.LeakyReLU(),
            nn.Linear(d_model, 1),
        )

    def forward(self, x: Tensor) -> Tensor:
        return self.fc(x).squeeze(-1)


class MVCDecoder(nn.Module):
    """Decoder for masked value prediction from the cell embedding
    (arch_style='inner product', no explicit zero prob)."""

    def __init__(self, d_model: int):
        super().__init__()
        self.gene2query = nn.Linear(d_model, d_model)
        self.query_activation = nn.Sigmoid()
        self.W = nn.Linear(d_model, d_model, bias=False)

    def forward(self, cell_emb: Tensor, gene_embs: Tensor) -> Tensor:
        # cell_emb [B, D]; gene_embs [B, L, D] (or [L, D], shared across cells)
        query_vecs = self.W(self.query_activation(self.gene2query(gene_embs)))
        if query_vecs.dim() == 2:
            return cell_emb @ query_vecs.T
        return torch.bmm(query_vecs, cell_emb.unsqueeze(2)).squeeze(2)


class ScGPTModel(nn.Module):
    """scGPT ``TransformerModel`` restricted to what the pretrained checkpoints use.

    State-dict keys are identical to the upstream checkpoint keys.
    """

    def __init__(
        self,
        ntoken: int,
        d_model: int,
        nhead: int,
        d_hid: int,
        nlayers: int,
        pad_id: int,
        dropout: float = 0.0,
    ):
        super().__init__()
        self.d_model = d_model
        self.nlayers = nlayers
        self.nhead = nhead
        self.encoder = GeneEncoder(ntoken, d_model, padding_idx=pad_id)
        self.flag_encoder = nn.Embedding(2, d_model)
        self.value_encoder = ContinuousValueEncoder(d_model, dropout)
        self.transformer_encoder = _Encoder(
            [ScGPTBlock(d_model, nhead, d_hid, dropout) for _ in range(nlayers)]
        )
        self.decoder = ExprDecoder(d_model)
        self.mvc_decoder = MVCDecoder(d_model)

    def embed(self, gene_ids: Tensor, values: Tensor, flag_mask: Optional[Tensor] = None) -> Tensor:
        """Input embedding. ``flag_mask`` marks "generative" positions which, as in
        scGPT's generative pretraining, get gene_emb + flag_emb[1] instead of
        gene_emb + value_emb."""
        g = self.encoder(gene_ids)
        v = self.value_encoder(values)
        if flag_mask is not None and bool(flag_mask.any()):
            v = torch.where(flag_mask.unsqueeze(-1), self.flag_encoder.weight[1].to(v.dtype), v)
        return g + v

    @staticmethod
    def build_attn_mask(padding_mask: Tensor, isolated: Optional[Tensor] = None) -> Optional[Tensor]:
        """Bool attention mask (True = may attend).

        padding_mask [B, L]: True = pad, never attended to.
        isolated [B, L]: True = "generative" position. Nobody attends to it except
        itself (it still attends to all ordinary tokens), reproducing the
        pcpt/gen attention pattern of scGPT's generative pretraining.
        """
        if isolated is not None and bool(isolated.any()):
            L = padding_mask.shape[1]
            key_ok = ~(padding_mask | isolated)  # [B, L]
            eye = torch.eye(L, dtype=torch.bool, device=padding_mask.device)
            return (key_ok[:, None, :] | eye[None]).unsqueeze(1)  # [B, 1, L, L]
        if not bool(padding_mask.any()):
            return None
        return (~padding_mask)[:, None, None, :]  # [B, 1, 1, L]

    def run_blocks(
        self,
        h: Tensor,
        attn_mask: Optional[Tensor],
        layer_callback: Optional[Callable[[int, Tensor], Tensor]] = None,
    ) -> Tensor:
        for i, layer in enumerate(self.transformer_encoder.layers):
            h = layer(h, attn_mask)
            if layer_callback is not None:
                h = layer_callback(i, h)
        return h


def digitize_both(x: np.ndarray, bins: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """scGPT's ``_digitize(side='both')``: ties across identical bin edges are
    spread uniformly at random (here with an explicit Generator)."""
    left = np.digitize(x, bins)
    right = np.digitize(x, bins, right=True)
    digits = rng.random(len(x)) * (right - left) + left
    return np.ceil(digits).astype(np.int64)


def binning(nonzero_values: np.ndarray, n_bins: int, rng: np.random.Generator) -> np.ndarray:
    """scGPT value binning for the non-zero entries of one cell: quantile edges
    over the cell's non-zero values, bins 1..n_bins-1 (0 is reserved for zeros)."""
    if len(nonzero_values) == 0:
        return np.zeros(0, dtype=np.int64)
    bins = np.quantile(nonzero_values, np.linspace(0, 1, n_bins - 1))
    return digitize_both(nonzero_values, bins, rng)
