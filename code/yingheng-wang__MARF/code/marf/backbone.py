"""Two-stream anisotropic hierarchical tissue manifold backbone."""

from __future__ import annotations

import math
from typing import List, Optional, Tuple
import torch
import torch.nn as nn
import torch.nn.functional as F

from .attention import MorphologyGatedLocalAttention, NicheContextBridge
from .config import ModelConfig
from .geometry import SlideGraph, build_slide_graph


def affine_modulate(x: torch.Tensor, shift: torch.Tensor, scale: torch.Tensor) -> torch.Tensor:
    return x * (1.0 + scale) + shift


class SinusoidalTimeEncoder(nn.Module):
    """Sinusoidal Fourier projection followed by a 2-layer SiLU MLP for flow time ``t``."""

    def __init__(self, hidden_dim: int, freq_dim: int = 256, max_period: float = 10000.0):
        super().__init__()
        self.freq_dim = freq_dim
        self.max_period = max_period
        self.mlp = nn.Sequential(
            nn.Linear(freq_dim, hidden_dim),
            nn.SiLU(),
            nn.Linear(hidden_dim, hidden_dim),
        )

    def _sinusoidal_features(self, t: torch.Tensor) -> torch.Tensor:
        half = self.freq_dim // 2
        exponents = -math.log(self.max_period) * torch.arange(
            half, dtype=torch.float32, device=t.device
        ) / max(half, 1)
        freqs = torch.exp(exponents)
        angles = t.float().unsqueeze(-1) * freqs.unsqueeze(0)
        emb = torch.cat([torch.cos(angles), torch.sin(angles)], dim=-1)
        if self.freq_dim % 2 == 1:
            emb = F.pad(emb, (0, 1))
        return emb.to(dtype=t.dtype)

    def forward(self, t: torch.Tensor) -> torch.Tensor:
        return self.mlp(self._sinusoidal_features(t))


class ManifoldLayer(nn.Module):
    """AdaLN-modulated spatial layer combining local anisotropic attention, global niche coupling,
    feed-forward mixing, and a multi-scale per-layer gene readout head.
    """

    def __init__(
        self,
        hidden_dim: int,
        num_genes: int,
        num_heads: int = 4,
        num_rbf: int = 16,
        state_edge_dim: int = 32,
        num_niches: int = 16,
        use_niche_bridge: bool = True,
        dropout: float = 0.2,
        attn_dropout: float = 0.2,
        mlp_ratio: float = 2.5,
        zero_init_readout: bool = False,
        neighbor_only_state: bool = True,
    ):
        super().__init__()
        self.use_niche_bridge = use_niche_bridge

        self.norm_local = nn.LayerNorm(hidden_dim, elementwise_affine=False, eps=1e-6)
        self.local_attn = MorphologyGatedLocalAttention(
            hidden_dim=hidden_dim,
            num_heads=num_heads,
            num_rbf=num_rbf,
            state_edge_dim=state_edge_dim,
            attn_dropout=attn_dropout,
            proj_dropout=dropout,
            neighbor_only_state=neighbor_only_state,
        )

        if use_niche_bridge:
            self.norm_niche = nn.LayerNorm(hidden_dim, elementwise_affine=False, eps=1e-6)
            self.niche_bridge = NicheContextBridge(
                hidden_dim=hidden_dim,
                num_heads=num_heads,
                num_niches=num_niches,
                dropout=dropout,
            )
            num_chunks = 9
        else:
            self.norm_niche = None
            self.niche_bridge = None
            num_chunks = 6

        self.norm_ffn = nn.LayerNorm(hidden_dim, elementwise_affine=False, eps=1e-6)
        mlp_hidden = int(hidden_dim * mlp_ratio)
        self.ffn = nn.Sequential(
            nn.Linear(hidden_dim, mlp_hidden),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(mlp_hidden, hidden_dim),
            nn.Dropout(dropout),
        )

        # AdaLN modulation with non-zero initial residual gates to avoid a zero-init saddle point.
        self.ada_modulation = nn.Sequential(
            nn.SiLU(),
            nn.Linear(hidden_dim, num_chunks * hidden_dim),
        )
        nn.init.zeros_(self.ada_modulation[-1].weight)
        nn.init.zeros_(self.ada_modulation[-1].bias)
        with torch.no_grad():
            bias_view = self.ada_modulation[-1].bias.view(num_chunks, hidden_dim)
            if use_niche_bridge:
                bias_view[2].fill_(0.5)
                bias_view[5].fill_(0.3)
                bias_view[8].fill_(0.5)
            else:
                bias_view[2].fill_(0.5)
                bias_view[5].fill_(0.5)

        self.readout = nn.Sequential(
            nn.LayerNorm(hidden_dim),
            nn.Linear(hidden_dim, hidden_dim),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim, num_genes),
        )
        if zero_init_readout:
            nn.init.zeros_(self.readout[-1].weight)
            nn.init.zeros_(self.readout[-1].bias)

    def forward(
        self,
        tokens: torch.Tensor,
        cond: torch.Tensor,
        unit_visual: torch.Tensor,
        state_edge: torch.Tensor,
        graph: SlideGraph,
    ) -> Tuple[torch.Tensor, torch.Tensor]:
        if self.use_niche_bridge:
            s1, sc1, g1, sn, scn, gn, s2, sc2, g2 = self.ada_modulation(cond).chunk(9, dim=-1)
        else:
            s1, sc1, g1, s2, sc2, g2 = self.ada_modulation(cond).chunk(6, dim=-1)

        local_in = affine_modulate(self.norm_local(tokens), s1, sc1)
        tokens = tokens + g1 * self.local_attn(local_in, unit_visual, state_edge, graph)

        if self.use_niche_bridge and self.norm_niche is not None and self.niche_bridge is not None:
            niche_in = affine_modulate(self.norm_niche(tokens), sn, scn)
            tokens = tokens + gn * self.niche_bridge(niche_in, graph.radial_norm)

        ffn_in = affine_modulate(self.norm_ffn(tokens), s2, sc2)
        tokens = tokens + g2 * self.ffn(ffn_in)

        layer_pred = self.readout(tokens)
        return tokens, layer_pred


class TissueManifoldNetwork(nn.Module):
    """Two-stream anisotropic hierarchical transformer for whole-slide gene expression flow.

    Architecture highlights:
      - Noise-isolated visual stream + time-gated state projection (``t * StateProj(x_t)``).
      - Optional strict neighbor-only firewall (``neighbor_only_state=True``) preventing
        spot ``i`` from reading its own noisy state ``x_t[i]``.
      - Strictly E(2)- and scale-invariant local anisotropic attention and O(N*R) niche bridge.
      - Multi-scale deep layer readout averaged across hops + zero-initialized low-rank
        gene-gene co-expression residual refinement.
    """

    def __init__(self, cfg: ModelConfig, zero_init_readout: bool = False):
        super().__init__()
        self.cfg = cfg
        self.num_neighbors = cfg.num_neighbors
        self.hidden_dim = cfg.hidden_dim
        self.neighbor_only_state = cfg.neighbor_only_state

        self.visual_encoder = nn.Sequential(
            nn.LayerNorm(cfg.feature_dim),
            nn.Dropout(cfg.dropout),
            nn.Linear(cfg.feature_dim, cfg.hidden_dim),
            nn.GELU(),
            nn.Linear(cfg.hidden_dim, cfg.hidden_dim),
        )
        self.state_node_encoder = nn.Sequential(
            nn.Linear(cfg.num_genes, cfg.hidden_dim),
            nn.GELU(),
            nn.Dropout(cfg.dropout),
            nn.Linear(cfg.hidden_dim, cfg.hidden_dim),
        )
        self.state_edge_encoder = nn.Sequential(
            nn.Linear(cfg.num_genes, cfg.state_edge_dim),
            nn.LayerNorm(cfg.state_edge_dim),
        )
        self.anchor_encoder = nn.Sequential(
            nn.Linear(cfg.num_genes, cfg.hidden_dim),
            nn.GELU(),
            nn.Linear(cfg.hidden_dim, cfg.hidden_dim),
        )
        self.cond_visual_proj = nn.Linear(cfg.hidden_dim, cfg.hidden_dim)

        self.layers = nn.ModuleList(
            [
                ManifoldLayer(
                    hidden_dim=cfg.hidden_dim,
                    num_genes=cfg.num_genes,
                    num_heads=cfg.num_heads,
                    num_rbf=cfg.num_rbf,
                    state_edge_dim=cfg.state_edge_dim,
                    num_niches=cfg.num_niches,
                    use_niche_bridge=cfg.use_niche_bridge,
                    dropout=cfg.dropout,
                    attn_dropout=cfg.attn_dropout,
                    mlp_ratio=cfg.mlp_ratio,
                    zero_init_readout=zero_init_readout,
                    neighbor_only_state=cfg.neighbor_only_state,
                )
                for _ in range(cfg.num_layers)
            ]
        )

        coexp_rank = min(64, max(16, cfg.num_genes))
        self.coexpression_refiner = nn.Sequential(
            nn.LayerNorm(cfg.num_genes),
            nn.Linear(cfg.num_genes, coexp_rank),
            nn.GELU(),
            nn.Dropout(cfg.dropout),
            nn.Linear(coexp_rank, cfg.num_genes),
        )
        nn.init.zeros_(self.coexpression_refiner[-1].weight)
        nn.init.zeros_(self.coexpression_refiner[-1].bias)

    def precompute_graphs(
        self,
        coords: torch.Tensor,
        spot_mask: torch.Tensor,
    ) -> List[Optional[SlideGraph]]:
        graphs: List[Optional[SlideGraph]] = []
        for idx in range(coords.size(0)):
            valid = spot_mask[idx]
            if int(valid.sum().item()) == 0:
                graphs.append(None)
            else:
                graphs.append(build_slide_graph(coords[idx, valid], self.num_neighbors))
        return graphs

    def _forward_single_slide(
        self,
        visual: torch.Tensor,
        noisy_state: torch.Tensor,
        t_scalar: torch.Tensor,
        time_emb: torch.Tensor,
        graph: SlideGraph,
        anchor: Optional[torch.Tensor] = None,
    ) -> torch.Tensor:
        visual_h = self.visual_encoder(visual)
        if self.neighbor_only_state:
            tokens = visual_h
        else:
            tokens = visual_h + t_scalar * self.state_node_encoder(noisy_state)

        if anchor is not None:
            tokens = tokens + self.anchor_encoder(anchor)

        state_edge = t_scalar * self.state_edge_encoder(noisy_state)
        cond = time_emb.unsqueeze(0) + self.cond_visual_proj(visual_h)
        unit_visual = F.normalize(visual, dim=-1)

        multiscale_preds = []
        for layer in self.layers:
            tokens, layer_pred = layer(tokens, cond, unit_visual, state_edge, graph)
            multiscale_preds.append(layer_pred)
            state_edge = self.state_edge_encoder(layer_pred)

        pred = torch.stack(multiscale_preds, dim=0).mean(dim=0)
        return pred + self.coexpression_refiner(pred)

    def forward(
        self,
        noisy_state: torch.Tensor,
        visual: torch.Tensor,
        coords: torch.Tensor,
        t: torch.Tensor,
        time_emb: torch.Tensor,
        anchor: Optional[torch.Tensor] = None,
        spot_mask: Optional[torch.Tensor] = None,
        cached_graphs: Optional[List[Optional[SlideGraph]]] = None,
    ) -> Tuple[torch.Tensor, List[Optional[SlideGraph]]]:
        if spot_mask is None:
            spot_mask = visual.abs().sum(dim=-1) > 0

        batch_size = noisy_state.size(0)
        outputs = torch.zeros_like(noisy_state)
        graphs_out: List[Optional[SlideGraph]] = []

        for b in range(batch_size):
            valid = spot_mask[b]
            if int(valid.sum().item()) == 0:
                graphs_out.append(None)
                continue

            if cached_graphs is not None and cached_graphs[b] is not None:
                graph = cached_graphs[b]
            else:
                graph = build_slide_graph(coords[b, valid], self.num_neighbors)
            graphs_out.append(graph)

            anc_b = anchor[b, valid] if anchor is not None else None
            t_b = t[b].clamp(0.0, 1.0)

            outputs[b, valid] = self._forward_single_slide(
                visual=visual[b, valid],
                noisy_state=noisy_state[b, valid],
                t_scalar=t_b,
                time_emb=time_emb[b],
                graph=graph,
                anchor=anc_b,
            )

        return outputs, graphs_out
