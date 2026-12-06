"""GPL scaffold on OUR tensor blocks: gene-token embedding -> N x {sqnorm-quadratic attention with
RoPE-on-rank + causal mask, bilinear FFN} -> tied full-vocab phi head -> depth shift.
Only the objective (GPL ranking, see gpl_loss.py) and the rank-positional encoding differ from our
masked-value model; the attention/FFN blocks are ours, so attention-GRN stays apples-to-apples.
"""
import math
import torch
import torch.nn as nn


def build_rope(dh, positions, base=10000.0):
    """positions:(B,L) expression ranks -> (cos,sin):(B,L,dh)."""
    inv_freq = 1.0 / (base ** (torch.arange(0, dh, 2, device=positions.device).float() / dh))  # (dh/2,)
    ang = positions.float()[..., None] * inv_freq                                               # (B,L,dh/2)
    emb = torch.cat([ang, ang], dim=-1)
    return emb.cos(), emb.sin()


def apply_rope(x, cos, sin):
    """x:(B,h,L,dh); cos,sin:(B,L,dh)."""
    cos = cos[:, None]; sin = sin[:, None]
    dh = x.shape[-1]
    x1, x2 = x[..., :dh // 2], x[..., dh // 2:]
    rot = torch.cat([-x2, x1], dim=-1)
    return x * cos + rot * sin


class RopeSqnormAttn(nn.Module):
    """Our sqnorm quadratic attention a=s^2/sum s^2, with RoPE-on-rank and a causal mask."""
    def __init__(self, d, h):
        super().__init__()
        self.h, self.dh, self.d = h, d // h, d
        self.Wq, self.Wk, self.Wv, self.Wo = (nn.Linear(d, d) for _ in range(4))

    def forward(self, x, cos, sin, pad):
        B, L, _ = x.shape
        q = self.Wq(x).view(B, L, self.h, self.dh).transpose(1, 2)
        k = self.Wk(x).view(B, L, self.h, self.dh).transpose(1, 2)
        v = self.Wv(x).view(B, L, self.h, self.dh).transpose(1, 2)
        q = apply_rope(q, cos, sin); k = apply_rope(k, cos, sin)
        s = (q @ k.transpose(-2, -1)) / math.sqrt(self.dh)                 # (B,h,L,L)
        causal = torch.triu(torch.ones(L, L, device=x.device, dtype=torch.bool), diagonal=1)  # future j>i
        block = causal[None, None] | pad[:, None, None, :]
        s = s.masked_fill(block, 0.0)                                     # sqnorm: masked entries contribute 0
        a = s * s
        a = a / (a.sum(-1, keepdim=True) + 1e-6)
        return self.Wo((a @ v).transpose(1, 2).reshape(B, L, self.d))


class BilinearFFN(nn.Module):
    def __init__(self, d, dff):
        super().__init__()
        self.linear1a = nn.Linear(d, dff); self.linear1b = nn.Linear(d, dff); self.linear2 = nn.Linear(dff, d)

    def forward(self, x):
        return self.linear2(self.linear1a(x) * self.linear1b(x))


class GPLBlock(nn.Module):
    def __init__(self, d, h, dff):
        super().__init__()
        self.attn = RopeSqnormAttn(d, h); self.ffn = BilinearFFN(d, dff)
        self.norm1 = nn.LayerNorm(d); self.norm2 = nn.LayerNorm(d)

    def forward(self, x, cos, sin, pad):
        x = self.norm1(x + self.attn(x, cos, sin, pad))
        return self.norm2(x + self.ffn(x))


class GPLTensor(nn.Module):
    def __init__(self, V, d=512, nl=8, nh=4, dff=1024):
        super().__init__()
        self.d, self.nl, self.nh, self.dff = d, nl, nh, dff
        self.gene_emb = nn.Embedding(V, d)
        nn.init.normal_(self.gene_emb.weight, mean=0.0, std=0.02)   # small init: tied head -> bounded logits
        self.blocks = nn.ModuleList([GPLBlock(d, nh, dff) for _ in range(nl)])
        self.norm_f = nn.LayerNorm(d)
        self.depth_scale = nn.Parameter(torch.tensor(1.0))     # GPL learned depth-shift scalar s0
        self.bias = nn.Parameter(torch.zeros(V))               # per-gene output bias

    def encode(self, gid, ranks, pad):
        """gid,(B,L) permuted gene ids; ranks,(B,L) expression rank for RoPE; pad,(B,L) bool."""
        x = self.gene_emb(gid)
        cos, sin = build_rope(self.d // self.nh, ranks)
        for blk in self.blocks:
            x = blk(x, cos, sin, pad)
        return self.norm_f(x)                                  # (B,L,d)

    def logits_at(self, hidden_sel):
        """hidden_sel,(B,P,d) -> full-vocab phi,(B,P,V) via tied head."""
        return hidden_sel @ self.gene_emb.weight.t() + self.bias
