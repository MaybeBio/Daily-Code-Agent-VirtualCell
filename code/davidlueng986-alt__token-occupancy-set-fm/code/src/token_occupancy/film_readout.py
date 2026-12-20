"""Control-Set FiLM + James-Stein Scale-Shrinkage Universal Cross-Domain Readout.

Replaces dataset-specific per-assay decoder MLPs with a single universal readout head
conditioned purely on permutation-invariant unlabeled target control statistics c_assay,
enabling zero-shot transfer across unseen cell lines, platforms, and perturbation modalities.
"""
from __future__ import annotations

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F


def compute_control_context(ctrl_matrix: np.ndarray) -> np.ndarray:
    """Permutation-invariant 12-dim summary vector c_assay from UNLABELED control profiles."""
    x = np.asarray(ctrl_matrix, dtype=np.float64)
    nz = x[x > 0]
    if nz.size == 0:
        return np.zeros(12, dtype=np.float32)
    qs = np.percentile(nz, [10, 25, 50, 75, 90, 95, 99])
    sparsity = float(np.mean(x <= 0))
    return np.array(
        [*qs, sparsity, float(np.mean(x)), float(np.std(x)), float(np.mean(nz)), float(np.std(nz))],
        dtype=np.float32,
    )


def build_occupancy_features(
    p_plus: np.ndarray,
    p_minus: np.ndarray,
    logit_plus: np.ndarray,
    logit_minus: np.ndarray,
    ctrl_expr: np.ndarray,
    prior_delta: np.ndarray,
    pmi_center: bool = True,
    eps: float = 1e-8,
) -> np.ndarray:
    """Build per-condition, per-item multi-scale occupancy feature tensor (N, G, 26)."""
    N, M, _ = p_plus.shape
    pp = np.asarray(p_plus, dtype=np.float32)
    pm = np.asarray(p_minus, dtype=np.float32)
    lp = np.asarray(logit_plus, dtype=np.float32)
    lm = np.asarray(logit_minus, dtype=np.float32)

    feats = []
    for gamma in (0.5, 0.9, 1.0):
        disc = (gamma ** np.arange(M, dtype=np.float32))[None, :, None]
        w = disc / disc.sum()
        Op = np.sum(disc * pp, axis=1)
        Om = np.sum(disc * pm, axis=1)
        lr = np.log((Op + eps) / (Om + eps))
        lr_c = lr - lr.mean(axis=0, keepdims=True) if (pmi_center and N > 1) else lr
        ld = np.sum(w * (lp - lm), axis=1)
        ld_c = ld - ld.mean(axis=0, keepdims=True) if (pmi_center and N > 1) else ld
        lavg = np.sum(w * 0.5 * (lp + lm), axis=1)
        feats.extend([np.log(Op + eps), np.log(Om + eps), Op - Om, lr_c, ld_c, lavg])

    # Early vs late unmasking contrast (captures Rank-Shadowing recovery)
    ld_step1 = lp[:, 0, :] - lm[:, 0, :]
    ld_tail = np.mean(lp[:, max(1, M // 4) :, :] - lm[:, max(1, M // 4) :, :], axis=1)
    feats.extend([ld_step1, ld_tail, ld_tail - ld_step1])

    base = np.maximum(0.0, ctrl_expr + prior_delta)
    ctrl_scale = np.maximum(np.std(ctrl_expr, axis=1, keepdims=True), 1e-4)
    feats.extend([ctrl_expr, ctrl_expr / ctrl_scale, base, prior_delta, (ctrl_expr > 0).astype(np.float32)])
    return np.nan_to_num(np.stack(feats, axis=-1), nan=0.0, posinf=0.0, neginf=0.0).astype(np.float32)


def project_nonnegative(raw_residual: np.ndarray, base_expr: np.ndarray) -> np.ndarray:
    """Smooth C^1 non-negativity projection guaranteeing base_expr + pred_res >= 0 identically."""
    b_safe = np.maximum(np.asarray(base_expr, dtype=np.float32), 0.0) + 1e-6
    r = np.asarray(raw_residual, dtype=np.float32)
    neg = b_safe * (np.exp(np.clip(r / b_safe, -20.0, 0.0)) - 1.0)
    return np.where(r >= 0.0, r, neg).astype(np.float32)


def prior_scale_norm(
    raw_residual: np.ndarray,
    prior_delta: np.ndarray,
    kappa: float = 0.35,
    ctrl_expr: np.ndarray | None = None,
    base_expr: np.ndarray | None = None,
    zero_prior_ratio: float = 0.15,
) -> np.ndarray:
    """Dimensionless Prior-Scale Amplitude Normalization (ScaleNorm) with zero-prior fallback.

    When base_expr is provided, applies ScaleNorm BEFORE smooth non-negativity projection
    so base_expr + pred_res >= 0 holds mathematically identically for any scaling factor.
    """
    prior_std = np.std(prior_delta, axis=-1, keepdims=True)
    if ctrl_expr is not None:
        fallback_std = zero_prior_ratio * np.std(ctrl_expr, axis=-1, keepdims=True)
        scale_ref = np.where(prior_std > 1e-6, prior_std, fallback_std)
    else:
        scale_ref = prior_std
    target_std = kappa * scale_ref
    pred_std = np.std(raw_residual, axis=-1, keepdims=True) + 1e-8
    scaled = raw_residual * (target_std / pred_std)
    if base_expr is not None:
        return project_nonnegative(scaled, base_expr)
    return scaled


class ControlSetFiLMReadout(nn.Module):
    """Universal cross-assay residual readout head with unlabeled Control-Set FiLM modulation."""

    def __init__(self, in_dim: int = 26, assay_dim: int = 12, hidden: int = 48, use_film: bool = True):
        super().__init__()
        self.use_film = use_film
        self.in_norm = nn.LayerNorm(in_dim)
        self.fc1 = nn.Linear(in_dim, hidden)
        self.fc2 = nn.Linear(hidden, hidden)
        self.out = nn.Linear(hidden, 1)

        if use_film:
            self.film1 = nn.Sequential(nn.Linear(assay_dim, hidden * 2), nn.SiLU(), nn.Linear(hidden * 2, hidden * 2))
            self.film2 = nn.Sequential(nn.Linear(assay_dim, hidden * 2), nn.SiLU(), nn.Linear(hidden * 2, hidden * 2))
            self.scale_head = nn.Sequential(nn.Linear(assay_dim, 32), nn.SiLU(), nn.Linear(32, 1))

    def raw_logits(self, x: torch.Tensor, assay_ctx: torch.Tensor) -> torch.Tensor:
        z = self.in_norm(x)
        h = self.fc1(z)
        if self.use_film:
            g1, b1 = self.film1(assay_ctx).chunk(2, dim=-1)
            h = F.silu(h * (1.0 + 0.3 * torch.tanh(g1)).unsqueeze(1) + b1.unsqueeze(1))
            h2 = self.fc2(h)
            g2, b2 = self.film2(assay_ctx).chunk(2, dim=-1)
            h = h + F.silu(h2 * (1.0 + 0.3 * torch.tanh(g2)).unsqueeze(1) + b2.unsqueeze(1))
            return self.out(h).squeeze(-1) * F.softplus(self.scale_head(assay_ctx) + 0.5)
        h = F.silu(h)
        h = h + F.silu(self.fc2(h))
        return self.out(h).squeeze(-1)

    def forward(self, x: torch.Tensor, base_expr: torch.Tensor, assay_ctx: torch.Tensor, project: bool = True) -> torch.Tensor:
        raw = self.raw_logits(x, assay_ctx)
        if not project:
            return raw
        # Smooth non-negativity constraint: base_expr + residual >= 0
        b_safe = base_expr + 1e-6
        neg_delta = b_safe * (torch.exp((raw / b_safe).clamp(min=-20.0, max=0.0)) - 1.0)
        return torch.where(raw >= 0, raw, neg_delta)


def combined_readout_loss(pred_res: torch.Tensor, true_res: torch.Tensor, lambda_rank: float = 0.35) -> torch.Tensor:
    """Huber amplitude loss + differentiable Pearson & bidirectional Plackett-Luce ranking loss."""
    huber = F.smooth_l1_loss(pred_res, true_res, beta=0.1)
    px = pred_res - pred_res.mean(dim=-1, keepdim=True)
    tx = true_res - true_res.mean(dim=-1, keepdim=True)
    corr = (px * tx).sum(dim=-1) / (torch.sqrt((px**2).sum(dim=-1) * (tx**2).sum(dim=-1) + 1e-8) + 1e-8)
    corr_loss = (1.0 - corr).mean()
    temp = 0.2
    kl_pos = -(F.softmax(true_res / temp, dim=-1) * F.log_softmax(pred_res / temp, dim=-1)).sum(dim=-1).mean()
    kl_neg = -(F.softmax(-true_res / temp, dim=-1) * F.log_softmax(-pred_res / temp, dim=-1)).sum(dim=-1).mean()
    return huber + lambda_rank * (corr_loss + 0.05 * 0.5 * (kl_pos + kl_neg))
