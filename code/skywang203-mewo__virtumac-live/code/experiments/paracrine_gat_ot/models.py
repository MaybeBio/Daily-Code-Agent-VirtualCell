"""Models and losses for the paracrine-GAT / optimal-transport branch.

Components
----------
* ``SparseParacrineGATLayer`` : sparse multi-head attention whose logits decay
  exponentially with physical distance (learnable length scale lambda, in um).
* ``TimeSinusoidalEmbedding`` / ``VelocityFieldNet`` : continuous 2h -> 6h
  velocity field integrated with RK4 (conditional flow matching).
* ``ParacrineFateModel`` : full model (GAT encoder + flow + 18h molecular head +
  continuous fate head); ``use_edges=False`` gives the edge-cut ablation.
* ``MLPBaseline`` : single-cell MLP with no graph and no flow.
* Losses: unbalanced Sinkhorn OT plan, exact 1D OT (sorted L1), supervised
  contrastive loss.
"""

from __future__ import annotations

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F


class SparseParacrineGATLayer(nn.Module):
    """Paracrine graph attention layer: feature attention modulated by distance decay."""

    def __init__(self, in_dim: int, out_dim: int, num_heads: int = 4, dropout: float = 0.15, init_lambda_um: float = 45.0):
        super().__init__()
        assert out_dim % num_heads == 0
        self.num_heads = num_heads
        self.head_dim = out_dim // num_heads
        self.W = nn.Linear(in_dim, out_dim, bias=False)
        self.a_src = nn.Parameter(torch.empty(num_heads, self.head_dim))
        self.a_dst = nn.Parameter(torch.empty(num_heads, self.head_dim))
        nn.init.xavier_uniform_(self.a_src)
        nn.init.xavier_uniform_(self.a_dst)
        init_raw = np.log(np.expm1(max(init_lambda_um - 5.0, 1.0)))
        self.raw_lambda = nn.Parameter(torch.full((num_heads,), float(init_raw)))
        self.proj = nn.Linear(out_dim, out_dim)
        self.res_proj = nn.Linear(in_dim, out_dim) if in_dim != out_dim else nn.Identity()
        self.norm = nn.LayerNorm(out_dim)
        self.dropout = nn.Dropout(dropout)

    def forward(self, h, edge_src, edge_dst, edge_dist):
        n_nodes = h.shape[0]
        heads, dim = self.num_heads, self.head_dim
        wh = self.W(h).view(n_nodes, heads, dim)
        e_src = (wh * self.a_src.unsqueeze(0)).sum(dim=-1)
        e_dst = (wh * self.a_dst.unsqueeze(0)).sum(dim=-1)
        logits = F.leaky_relu(e_src[edge_src] + e_dst[edge_dst], 0.2)

        lam = F.softplus(self.raw_lambda) + 5.0
        logits = logits - edge_dist.unsqueeze(-1) / lam.unsqueeze(0)

        dst_idx = edge_dst.unsqueeze(-1).expand(-1, heads)
        max_per_dst = torch.full((n_nodes, heads), -1e9, device=h.device, dtype=h.dtype)
        max_per_dst.scatter_reduce_(0, dst_idx, logits.detach(), reduce="amax", include_self=True)

        exp_logits = torch.exp(logits - max_per_dst[edge_dst])
        sum_exp = torch.zeros((n_nodes, heads), device=h.device, dtype=h.dtype)
        sum_exp.index_add_(0, edge_dst, exp_logits)
        alpha = self.dropout(exp_logits / (sum_exp[edge_dst] + 1e-12))

        msg = alpha.unsqueeze(-1) * wh[edge_src]
        out = torch.zeros((n_nodes, heads, dim), device=h.device, dtype=h.dtype)
        out.index_add_(0, edge_dst, msg)
        out = self.proj(out.reshape(n_nodes, heads * dim))
        return self.norm(F.gelu(out + self.res_proj(h)))


class TimeSinusoidalEmbedding(nn.Module):
    def __init__(self, dim: int = 32):
        super().__init__()
        self.dim = dim

    def forward(self, tau: torch.Tensor) -> torch.Tensor:
        half = self.dim // 2
        freqs = torch.exp(torch.linspace(0, np.log(50.0), half, device=tau.device))
        args = tau * freqs.unsqueeze(0)
        return torch.cat([torch.sin(args), torch.cos(args)], dim=-1)


class VelocityFieldNet(nn.Module):
    """Continuous 2h -> 6h velocity field for the 12-dim cytoskeleton state."""

    def __init__(self, state_dim: int = 12, cond_dim: int = 64, time_dim: int = 32, hidden_dim: int = 128):
        super().__init__()
        self.time_emb = TimeSinusoidalEmbedding(time_dim)
        self.net = nn.Sequential(
            nn.Linear(state_dim + time_dim + cond_dim, hidden_dim),
            nn.LayerNorm(hidden_dim),
            nn.SiLU(),
            nn.Linear(hidden_dim, hidden_dim),
            nn.LayerNorm(hidden_dim),
            nn.SiLU(),
            nn.Linear(hidden_dim, state_dim),
        )

    def forward(self, x_tau: torch.Tensor, tau: torch.Tensor, cond: torch.Tensor) -> torch.Tensor:
        return self.net(torch.cat([x_tau, self.time_emb(tau), cond], dim=-1))


class ParacrineFateModel(nn.Module):
    """Full model and edge-cut ablation (``use_edges=False`` drops density + cross-cell messages)."""

    def __init__(self, node_in_dim: int = 13, state_dim: int = 12, cond_dim: int = 64, use_edges: bool = True):
        super().__init__()
        self.use_edges = use_edges
        self.gat1 = SparseParacrineGATLayer(node_in_dim, 64, num_heads=4, dropout=0.15)
        self.gat2 = SparseParacrineGATLayer(64, cond_dim, num_heads=4, dropout=0.15)
        self.velocity_net = VelocityFieldNet(state_dim=state_dim, cond_dim=cond_dim)
        # 18h dual-marker truth regression: [iNOS_logZ, ARG1_logZ]
        self.mol_head = nn.Sequential(
            nn.Linear(state_dim + cond_dim, 64),
            nn.LayerNorm(64),
            nn.SiLU(),
            nn.Dropout(0.15),
            nn.Linear(64, 32),
            nn.SiLU(),
            nn.Linear(32, 2),
        )
        # Continuous fate head: > 0 -> M2-like, < 0 -> M1-like
        self.fate_head = nn.Sequential(
            nn.Linear(state_dim + cond_dim + 2, 48),
            nn.LayerNorm(48),
            nn.SiLU(),
            nn.Dropout(0.15),
            nn.Linear(48, 1),
        )

    def encode(self, graph_bundle):
        if self.use_edges:
            feat = graph_bundle["node_feat"]
            src = graph_bundle["edge_src"]
            dst = graph_bundle["edge_dst"]
            dist = graph_bundle["edge_dist"]
        else:
            # Strict edge-cut ablation: self loops only and local density zeroed.
            feat = graph_bundle["node_feat"].clone()
            feat[:, -1] = 0.0
            n_nodes = feat.shape[0]
            src = torch.arange(n_nodes, dtype=torch.long, device=feat.device)
            dst = src
            dist = torch.zeros(n_nodes, dtype=torch.float32, device=feat.device)
        h = self.gat1(feat, src, dst, dist)
        return self.gat2(h, src, dst, dist)

    def integrate_2h_to_6h(self, x0: torch.Tensor, cond: torch.Tensor, steps: int = 12) -> torch.Tensor:
        dt = 1.0 / steps
        x = x0
        n_nodes = x.shape[0]
        for s in range(steps):
            t0 = torch.full((n_nodes, 1), s * dt, device=x.device)
            tm = torch.full((n_nodes, 1), (s + 0.5) * dt, device=x.device)
            t1 = torch.full((n_nodes, 1), (s + 1.0) * dt, device=x.device)
            k1 = self.velocity_net(x, t0, cond)
            k2 = self.velocity_net(x + 0.5 * dt * k1, tm, cond)
            k3 = self.velocity_net(x + 0.5 * dt * k2, tm, cond)
            k4 = self.velocity_net(x + dt * k3, t1, cond)
            x = x + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        return x

    def predict_fates(self, x_6h: torch.Tensor, cond: torch.Tensor):
        mol = self.mol_head(torch.cat([x_6h, cond], dim=-1))
        logit = self.fate_head(torch.cat([x_6h, cond, mol], dim=-1)).squeeze(-1)
        return mol, logit


class MLPBaseline(nn.Module):
    """Single-cell MLP baseline: no spatial graph, no flow."""

    def __init__(self, state_dim: int = 12, hidden_dim: int = 96):
        super().__init__()
        self.backbone = nn.Sequential(
            nn.Linear(state_dim, hidden_dim),
            nn.LayerNorm(hidden_dim),
            nn.SiLU(),
            nn.Dropout(0.15),
            nn.Linear(hidden_dim, hidden_dim),
            nn.LayerNorm(hidden_dim),
            nn.SiLU(),
        )
        self.head_6h = nn.Linear(hidden_dim, state_dim)
        self.head_mol = nn.Linear(hidden_dim, 2)
        self.head_fate = nn.Linear(hidden_dim + 2, 1)

    def forward(self, x_2h: torch.Tensor):
        h = self.backbone(x_2h)
        pred_6h = x_2h + self.head_6h(h)
        pred_mol = self.head_mol(h)
        fate_logit = self.head_fate(torch.cat([h, pred_mol], dim=-1)).squeeze(-1)
        return pred_6h, pred_mol, fate_logit


@torch.no_grad()
def unbalanced_sinkhorn_ot(x_src: torch.Tensor, x_tgt: torch.Tensor, eps: float = 0.08, rho: float = 0.6, n_iters: int = 20) -> torch.Tensor:
    """Unbalanced Sinkhorn transport plan used for 2h -> 6h stochastic pairing."""
    n_src, n_tgt = x_src.shape[0], x_tgt.shape[0]
    cost = torch.cdist(x_src, x_tgt, p=2) ** 2
    cost = cost / (cost.mean() + 1e-6)
    log_a = torch.full((n_src,), -np.log(n_src), device=x_src.device)
    log_b = torch.full((n_tgt,), -np.log(n_tgt), device=x_src.device)
    f = torch.zeros(n_src, device=x_src.device)
    g = torch.zeros(n_tgt, device=x_src.device)
    tau_uot = rho / (rho + eps)
    for _ in range(n_iters):
        f = -tau_uot * eps * torch.logsumexp((g.unsqueeze(0) - cost) / eps + log_b.unsqueeze(0), dim=1)
        g = -tau_uot * eps * torch.logsumexp((f.unsqueeze(1) - cost) / eps + log_a.unsqueeze(1), dim=0)
    log_pi = (f.unsqueeze(1) + g.unsqueeze(0) - cost) / eps + log_a.unsqueeze(1) + log_b.unsqueeze(0)
    pi = torch.exp(log_pi - log_pi.max())
    return pi / (pi.sum() + 1e-12)


def exact_1d_ot_loss(pred_1d: torch.Tensor, target_1d: torch.Tensor) -> torch.Tensor:
    """Exact 1D optimal transport loss (sorted smooth-L1)."""
    p_sorted, _ = torch.sort(pred_1d)
    t_sorted, _ = torch.sort(target_1d)
    return F.smooth_l1_loss(p_sorted, t_sorted)


def supervised_contrastive_loss(emb: torch.Tensor, labels: torch.Tensor, temperature: float = 0.18) -> torch.Tensor:
    """Supervised contrastive loss separating early M1 / M2 cytoskeleton embeddings."""
    z = F.normalize(emb, dim=-1)
    sim = torch.matmul(z, z.T) / temperature
    n = len(labels)
    mask_self = torch.eye(n, dtype=torch.bool, device=emb.device)
    sim_masked = sim.masked_fill(mask_self, -1e9)
    log_prob = sim_masked - torch.logsumexp(sim_masked, dim=1, keepdim=True)
    mask_pos = (labels.unsqueeze(0) == labels.unsqueeze(1)) & (~mask_self)
    pos_cnt = mask_pos.float().sum(dim=1).clamp(min=1.0)
    pos_log_prob = torch.where(mask_pos, log_prob, torch.zeros_like(log_prob))
    return -(pos_log_prob.sum(dim=1) / pos_cnt).mean()
