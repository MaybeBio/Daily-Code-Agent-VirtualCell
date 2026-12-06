"""Anisotropic local boundary-gated attention and hierarchical global niche bridge."""

from __future__ import annotations

import torch
import torch.nn as nn
import torch.nn.functional as F

from .geometry import GaussianRadialBasis, SlideGraph


class MorphologyGatedLocalAttention(nn.Module):
    """E(2)- and scale-invariant local k-NN attention with anisotropic morphology gating.

    Combines scale-normalized distance RBFs, raw and projected visual cosine similarity,
    and low-dimensional state descriptors on edges ``(i, j)`` with a learnable per-head
    log-conductivity gate that attenuates message passing across histological boundaries.

    When ``neighbor_only_state=True``, spot ``i`` receives state information strictly from
    neighbors ``j != i`` (never its own noisy state), eliminating the high-``t`` self-copy
    shortcut in spatial flow matching.
    """

    def __init__(
        self,
        hidden_dim: int,
        num_heads: int = 4,
        num_rbf: int = 16,
        state_edge_dim: int = 32,
        attn_dropout: float = 0.2,
        proj_dropout: float = 0.2,
        neighbor_only_state: bool = True,
    ):
        super().__init__()
        if hidden_dim % num_heads != 0:
            raise ValueError(f"hidden_dim ({hidden_dim}) must be divisible by num_heads ({num_heads})")

        self.hidden_dim = hidden_dim
        self.num_heads = num_heads
        self.head_dim = hidden_dim // num_heads
        self.attn_scale = self.head_dim ** -0.5
        self.neighbor_only_state = neighbor_only_state

        self.qkv_proj = nn.Linear(hidden_dim, hidden_dim * 3)
        self.morph_metric_proj = nn.Linear(hidden_dim, hidden_dim)
        self.neighbor_state_value = (
            nn.Linear(state_edge_dim, hidden_dim) if neighbor_only_state else None
        )

        self.distance_rbf = GaussianRadialBasis(num_basis=num_rbf, d_min=0.0, d_max=6.0)
        edge_in_dim = num_rbf + 3 + state_edge_dim
        self.edge_logit_net = nn.Sequential(
            nn.Linear(edge_in_dim, hidden_dim),
            nn.SiLU(),
            nn.Linear(hidden_dim, num_heads),
        )
        self.edge_value_net = nn.Sequential(
            nn.Linear(edge_in_dim, hidden_dim),
            nn.SiLU(),
            nn.Linear(hidden_dim, hidden_dim),
        )

        # Per-head anisotropic conductivity parameters:
        # log g_ij = log_sigmoid(alpha_h * sim_ij - softplus(beta_h) * d_tilde_ij + bias_h)
        self.gate_morph_weight = nn.Parameter(torch.full((num_heads,), 2.0))
        self.gate_dist_weight = nn.Parameter(torch.full((num_heads,), 0.5))
        self.gate_bias = nn.Parameter(torch.zeros(num_heads))

        self.attn_drop = nn.Dropout(attn_dropout)
        self.out_proj = nn.Linear(hidden_dim, hidden_dim)
        self.out_drop = nn.Dropout(proj_dropout)

    def _build_edge_descriptors(
        self,
        tokens: torch.Tensor,
        unit_visual: torch.Tensor,
        state_edge: torch.Tensor,
        graph: SlideGraph,
    ) -> tuple[torch.Tensor, torch.Tensor]:
        nbr = graph.neighbor_indices
        d_norm = graph.normalized_dist

        raw_cos = (unit_visual.unsqueeze(1) * unit_visual[nbr]).sum(dim=-1).clamp(-1.0, 1.0)
        proj_unit = F.normalize(self.morph_metric_proj(tokens), dim=-1)
        proj_cos = (proj_unit.unsqueeze(1) * proj_unit[nbr]).sum(dim=-1).clamp(-1.0, 1.0)

        if self.neighbor_only_state:
            # Strictly exclude state_edge[i] so spot i cannot leak its own noisy state.
            edge_state = state_edge[nbr]
        else:
            edge_state = state_edge[nbr] - state_edge.unsqueeze(1)

        descriptors = torch.cat(
            [
                self.distance_rbf(d_norm),
                torch.log1p(d_norm).unsqueeze(-1),
                raw_cos.unsqueeze(-1),
                proj_cos.unsqueeze(-1),
                edge_state,
            ],
            dim=-1,
        )
        return descriptors, raw_cos

    def forward(
        self,
        tokens: torch.Tensor,
        unit_visual: torch.Tensor,
        state_edge: torch.Tensor,
        graph: SlideGraph,
    ) -> torch.Tensor:
        num_spots, dim = tokens.shape
        h, dh = self.num_heads, self.head_dim
        nbr = graph.neighbor_indices

        q, k, v = self.qkv_proj(tokens).chunk(3, dim=-1)
        q = q.view(num_spots, h, dh)
        k_nbr = k.view(num_spots, h, dh)[nbr]  # [N, k, H, Dh]
        v_nbr = v.view(num_spots, h, dh)[nbr]  # [N, k, H, Dh]

        if self.neighbor_state_value is not None:
            v_nbr = v_nbr + self.neighbor_state_value(state_edge[nbr]).view(num_spots, -1, h, dh)

        content_logits = (q.unsqueeze(1) * k_nbr).sum(dim=-1) * self.attn_scale  # [N, k, H]

        edge_desc, raw_cos = self._build_edge_descriptors(tokens, unit_visual, state_edge, graph)
        edge_bias = self.edge_logit_net(edge_desc)
        edge_val = self.edge_value_net(edge_desc).view(num_spots, -1, h, dh)

        conductivity_logit = (
            self.gate_morph_weight.view(1, 1, h) * raw_cos.unsqueeze(-1)
            - F.softplus(self.gate_dist_weight).view(1, 1, h) * graph.normalized_dist.unsqueeze(-1)
            + self.gate_bias.view(1, 1, h)
        )
        log_gate = F.logsigmoid(conductivity_logit)

        weights = self.attn_drop(F.softmax(content_logits + edge_bias + log_gate, dim=1))
        aggregated = (weights.unsqueeze(-1) * (v_nbr + edge_val)).sum(dim=1).reshape(num_spots, dim)
        return self.out_drop(self.out_proj(aggregated))


class NicheContextBridge(nn.Module):
    """O(N * R) strictly E(2)-invariant whole-slide macro-microenvironment coupling.

    Softly pools all ``N`` spots into ``R`` learnable tissue-niche latent tokens, exchanges
    long-range context across niches via ``R x R`` self-attention, and broadcasts the
    macro-environment summary back to every spot.
    """

    def __init__(
        self,
        hidden_dim: int,
        num_heads: int = 4,
        num_niches: int = 16,
        dropout: float = 0.2,
    ):
        super().__init__()
        if hidden_dim % num_heads != 0:
            raise ValueError(f"hidden_dim ({hidden_dim}) must be divisible by num_heads ({num_heads})")

        self.hidden_dim = hidden_dim
        self.num_heads = num_heads
        self.head_dim = hidden_dim // num_heads
        self.num_niches = num_niches

        self.niche_queries = nn.Parameter(torch.randn(num_niches, hidden_dim) * 0.02)
        self.radial_embed = nn.Sequential(
            nn.Linear(1, hidden_dim),
            nn.SiLU(),
            nn.Linear(hidden_dim, hidden_dim),
        )

        self.pool_q = nn.Linear(hidden_dim, hidden_dim)
        self.pool_kv = nn.Linear(hidden_dim, hidden_dim * 2)

        self.niche_norm = nn.LayerNorm(hidden_dim)
        self.niche_self_attn = nn.MultiheadAttention(
            hidden_dim, num_heads, dropout=dropout, batch_first=True
        )
        self.niche_mlp = nn.Sequential(
            nn.LayerNorm(hidden_dim),
            nn.Linear(hidden_dim, hidden_dim * 2),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim * 2, hidden_dim),
        )

        self.broadcast_q = nn.Linear(hidden_dim, hidden_dim)
        self.broadcast_kv = nn.Linear(hidden_dim, hidden_dim * 2)
        self.out_proj = nn.Linear(hidden_dim, hidden_dim)
        self.out_drop = nn.Dropout(dropout)

    def _multihead_cross_attention(
        self,
        q_in: torch.Tensor,
        kv_in: torch.Tensor,
        q_proj: nn.Linear,
        kv_proj: nn.Linear,
    ) -> torch.Tensor:
        q_len = q_in.size(0)
        kv_len = kv_in.size(0)
        h, dh = self.num_heads, self.head_dim

        q = q_proj(q_in).view(q_len, h, dh).permute(1, 0, 2).unsqueeze(0)
        k, v = kv_proj(kv_in).chunk(2, dim=-1)
        k = k.view(kv_len, h, dh).permute(1, 0, 2).unsqueeze(0)
        v = v.view(kv_len, h, dh).permute(1, 0, 2).unsqueeze(0)

        out = F.scaled_dot_product_attention(q, k, v)
        return out.squeeze(0).permute(1, 0, 2).reshape(q_len, self.hidden_dim)

    def forward(self, tokens: torch.Tensor, radial_norm: torch.Tensor) -> torch.Tensor:
        spot_pos = tokens + self.radial_embed(radial_norm)

        niches = self._multihead_cross_attention(
            self.niche_queries, spot_pos, self.pool_q, self.pool_kv
        )
        normed = self.niche_norm(niches).unsqueeze(0)
        niche_delta, _ = self.niche_self_attn(normed, normed, normed, need_weights=False)
        niches = niches + niche_delta.squeeze(0)
        niches = niches + self.niche_mlp(niches)

        broadcast = self._multihead_cross_attention(
            spot_pos, niches, self.broadcast_q, self.broadcast_kv
        )
        return self.out_drop(self.out_proj(broadcast))
