# Minimal TranscriptFormer architecture, vendored from
#   https://github.com/czi-ai/transcriptformer  (commit 2ce3b4a, package version 0.6.1)
#   src/transcriptformer/model/{model.py,layers.py,losses.py,masks.py}
# so that the published checkpoints load with identical parameter names, without the
# pytorch-lightning / hydra / torch.compile(flex_attention) dependencies of the package.
#
# MIT License
#
# Copyright (c) 2025 Chan Zuckerberg Initiative
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.
#
# Changes relative to upstream (scsteer):
#   * ``flex_attention(q, k, v, score_mod, block_mask)`` is replaced by an explicit dense
#     implementation of the same computation (``MultiHeadSelfAttn.forward``):
#         score = (q . k) / sqrt(d_head) + log1p(count_kv + eps)      [count-aware bias]
#         score = softcap * tanh(score / softcap)                      [logit soft-cap]
#         score = -inf where kv is padding or kv > q                    [pad + causal mask]
#     (order of operations as in torch's reference ``math_attention``: scale, score_mod, mask);
#   * dropout layers are omitted (inference only; they hold no parameters);
#   * the encoder is NOT given a monolithic forward: the wrapper iterates the blocks itself.
from __future__ import annotations

import math

import torch
import torch.nn as nn
from torch import Tensor


class MLP(nn.Module):
    """upstream ``layers.MLP`` with the Dropout modules replaced by Identity (same Sequential indices)."""

    def __init__(self, input_dim, hidden_dim, output_dim, num_layers=2, use_layer_norm=True):
        super().__init__()
        layers = []
        for i in range(num_layers):
            if i == 0:
                layers.append(nn.Linear(input_dim, hidden_dim))
            elif i == num_layers - 1:
                layers.append(nn.Linear(hidden_dim, output_dim))
            else:
                layers.append(nn.Linear(hidden_dim, hidden_dim))
            if i < num_layers - 1:
                layers.append(nn.ReLU())
                if use_layer_norm:
                    layers.append(nn.LayerNorm(hidden_dim))
                layers.append(nn.Identity())  # Dropout upstream
        self.layers = nn.Sequential(*layers)

    def forward(self, x):
        return self.layers(x)


class PretrainedEmbeddings(nn.Module):
    """Frozen ESM-2 protein embedding per gene token -> 2-layer MLP -> model dimension."""

    def __init__(self, n_tokens: int, embedding_dim: int, output_dim: int):
        super().__init__()
        self.embedding_dim = embedding_dim
        self.embedding = nn.Embedding(n_tokens, embedding_dim)
        self.mlp = MLP(embedding_dim, output_dim, output_dim, num_layers=2, use_layer_norm=True)

    def forward(self, x):
        return self.mlp(self.embedding(x))


class MultiHeadSelfAttn(nn.Module):
    def __init__(self, d_model: int, nheads: int, bias: bool = False):
        super().__init__()
        assert d_model % nheads == 0
        self.d_k = d_model // nheads
        self.h = nheads
        self.linears = nn.ModuleList([nn.Linear(d_model, d_model, bias=bias) for _ in range(4)])

    def forward(self, x: Tensor, bias: Tensor, allowed: Tensor, softcap: float) -> Tensor:
        """x [B, L, D]; bias [B, L] additive score bias per KEY position (log1p count);
        allowed [B, 1, L, L] bool (True = query row may attend to key column)."""
        B, L, _ = x.shape
        q, k, v = (lin(x).view(B, L, self.h, self.d_k).transpose(1, 2) for lin in self.linears[:3])
        s = q @ k.transpose(-2, -1)
        b = bias[:, None, None, :].to(s.dtype)
        if s.requires_grad:
            s = s * (1.0 / math.sqrt(self.d_k)) + b
            if softcap > 0:
                s = torch.tanh(s / softcap) * softcap
            s = s.masked_fill(~allowed, float("-inf"))
        else:  # same arithmetic in place: s is [B, heads, L, L], the memory bottleneck
            s.mul_(1.0 / math.sqrt(self.d_k)).add_(b)
            if softcap > 0:
                s.div_(softcap).tanh_().mul_(softcap)
            s.masked_fill_(~allowed, float("-inf"))
        o = torch.softmax(s, dim=-1) @ v
        o = o.transpose(1, 2).contiguous().view(B, L, self.h * self.d_k)
        return self.linears[3](o)


class TransformerLayer(nn.Module):
    """upstream ``FlexAttnTransformerLayer``. NB: the residual branches are added to the
    NORMALISED stream (x = norm1(x); x = attn(x) + x; x = norm2(x); x = ff(x) + x), i.e. the
    output of a block is  norm2(.) + ff(norm2(.))  -- there is no un-normalised skip path."""

    def __init__(self, d_model, nhead, dim_fw, fw_bias=False, attn_bias=False, activation="gelu"):
        super().__init__()
        self.linear1 = nn.Linear(d_model, dim_fw, bias=fw_bias)
        self.linear2 = nn.Linear(dim_fw, d_model, bias=fw_bias)
        self.self_attn = MultiHeadSelfAttn(d_model, nhead, bias=attn_bias)
        self.norm1 = nn.LayerNorm(d_model)
        self.norm2 = nn.LayerNorm(d_model)
        self.activation = {"relu": nn.ReLU, "gelu": nn.GELU, "silu": nn.SiLU}[activation]()

    def forward(self, x, bias, allowed, softcap):
        x = self.norm1(x)
        x = self.self_attn(x, bias, allowed, softcap) + x
        x = self.norm2(x)
        x = self.linear2(self.activation(self.linear1(x))) + x
        return x


class TranscriptEncoder(nn.Module):
    def __init__(self, embed_dim, num_head, nlayers, model_dim, activation, attn_bias, fw_bias):
        super().__init__()
        self.encoder_layers = nn.ModuleList(
            [TransformerLayer(embed_dim, num_head, model_dim, fw_bias, attn_bias, activation) for _ in range(nlayers)]
        )


class CountDecoderHead(nn.Module):
    """upstream ``CountDecoderHead``: per-position logit = gene bias + MLP([h_i ; gene_emb_i])."""

    def __init__(self, model_dim: int, gene_bias_size: int):
        super().__init__()
        self.gene_embedding = nn.Embedding(gene_bias_size, 1)
        self.mlp = MLP(model_dim, model_dim // 4, 1, num_layers=2, use_layer_norm=True)

    def logits(self, conditioned: Tensor, gene_tokens: Tensor) -> Tensor:
        return (self.gene_embedding(gene_tokens) + self.mlp(conditioned)).squeeze(-1)


class TranscriptformerNet(nn.Module):
    """Parameter container with the upstream module names (gene_embeddings, aux_embeddings,
    transformer_encoder, mu, gene_id_head)."""

    def __init__(self, n_tokens: int, esm_dim: int, mc: dict, aux_sizes: dict | None = None,
                 gene_id_head: bool = True):
        super().__init__()
        d = mc["embed_dim"]
        self.softcap = float(mc.get("softcap", 0))
        self.log_counts_eps = float(mc["log_counts_eps"])
        self.mu_link_fn = mc["mu_link_fn"]
        self.gene_embeddings = PretrainedEmbeddings(n_tokens, esm_dim, d)
        if aux_sizes:
            self.aux_embeddings = nn.ModuleDict({k: nn.Embedding(n, d) for k, n in aux_sizes.items()})
        self.transformer_encoder = TranscriptEncoder(
            d, mc["num_heads"], mc["num_layers"], mc["model_dim"], mc["activation"], mc["attn_bias"], mc["fw_bias"]
        )
        self.mu = CountDecoderHead(2 * d, n_tokens)
        if gene_id_head:
            self.gene_id_head = MLP(d, mc.get("gene_head_hidden_dim", 2048), n_tokens)
