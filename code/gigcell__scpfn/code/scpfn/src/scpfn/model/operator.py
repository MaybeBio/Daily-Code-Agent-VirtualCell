"""Pooled-whitening gene-gene operator (``pooled_whiten_v2`` and ``pooled_whiten_diag_v2``).

Every statistic is a fixed, parameter-free function of the episode, computed in fp64
on the model's Pearson view of the support.  The within-class covariance is
``Sigma = D^1/2 (I + U diag(lambda) U^T) D^1/2`` on support-variable genes (``D`` the
pooled per-gene variance plus a floor, ``U`` a rank <= min(32, floor(dof / 2)) dual
PCA of D-standardised residuals, ``lambda = max(ev - 1, 0)``); the diagonal variant
uses ``Sigma = D``.  Per (query, class) pair the operator emits one gated per-gene
channel (the whitened query-minus-class-mean difference) and three gated scalars
(class-centred chi^2-scaled Mahalanobis, pooled rank fraction, gate).  The gate is
exactly zero for a class with a single support row.
"""

from __future__ import annotations

from dataclasses import dataclass, replace

import torch
from torch import nn

GENE_GENE_OPERATORS: tuple[str, ...] = ("none", "pooled_whiten_v2", "pooled_whiten_diag_v2")
GENE_CHANNELS = 1
PAIR_SCALARS = 3
MAX_POOLED_RANK = 32
RANK_CAP_DOF_DIVISOR = 2
VARIANCE_FLOOR = 1.0e-2
GATE_PSEUDO_ROWS = 4.0
CHANNEL_CLAMP = 8.0
CHANNEL_SCALE = 4.0
_ABSOLUTE_EIGEN_TOLERANCE = 1.0e-10


def validate_gene_gene_operator(value: object) -> str:
    if value not in GENE_GENE_OPERATORS:
        raise ValueError(f"gene_gene_operator must be one of {GENE_GENE_OPERATORS}; got {value!r}")
    return str(value)


def support_gate(counts: torch.Tensor) -> torch.Tensor:
    """``(n - 1) / (n + 3)`` for ``n >= 2`` and exactly zero for ``n <= 1``."""

    counts = counts.to(dtype=torch.float64)
    excess = (counts - 1.0).clamp_min(0.0)
    return torch.where(
        counts >= 2.0,
        excess / (excess + GATE_PSEUDO_ROWS),
        torch.zeros_like(counts),
    )


@dataclass(frozen=True)
class PooledWhitenFit:
    """Support-only factors (fp64 unless noted)."""

    class_mean: torch.Tensor  # [K, G]
    inverse_scale: torch.Tensor  # [G] D^-1/2 on variable genes, 0 on support-silent genes
    pooled_loadings: torch.Tensor  # [G, 32] U; zero rows on silent genes
    pooled_lambda: torch.Tensor  # [32]; zero on dropped columns
    pooled_rank: torch.Tensor  # fp32 scalar: retained columns
    variable_gene_count: torch.Tensor  # scalar
    class_gate: torch.Tensor  # fp32 [K]


@dataclass(frozen=True)
class PooledWhitenContext:
    """Per-(query, class) state; the pair index is ``query * K + class``."""

    fit: PooledWhitenFit
    query_pearson: torch.Tensor  # [Q, G] fp32
    class_count: int
    coordinate_difference: torch.Tensor  # [Q*K, 32] fp64 U^T D^-1/2 (z_q - mu_c)
    pair_scalars: torch.Tensor  # [Q*K, 3] fp32, gated
    pair_gate: torch.Tensor  # [Q*K] fp32


def fit_pooled_whiten_support(
    support_pearson: torch.Tensor,
    support_labels: torch.Tensor,
    class_count: int,
    *,
    max_pooled_rank: int = MAX_POOLED_RANK,
) -> PooledWhitenFit:
    """Pooled low-rank covariance of Pearson-view support rows (``max_pooled_rank=0``: diagonal)."""

    if support_pearson.ndim != 2 or support_labels.ndim != 1:
        raise ValueError("operator support must have shapes [rows, genes] and [rows]")
    rows, genes = (int(value) for value in support_pearson.shape)
    if rows != int(support_labels.numel()) or genes < 1:
        raise ValueError("operator support rows and labels are misaligned")
    device = support_pearson.device
    with torch.autocast(device_type=device.type, enabled=False):
        z = support_pearson.detach().to(dtype=torch.float64)
        labels = support_labels.to(device=device, dtype=torch.long)
        counts = torch.bincount(labels, minlength=int(class_count)).to(torch.float64)
        mean = z.new_zeros((int(class_count), genes))
        mean.index_add_(0, labels, z)
        mean = mean / counts.clamp_min(1.0).unsqueeze(1)
        # Support-silent genes (identical in every support row) are masked out.
        variable = z.amax(dim=0) > z.amin(dim=0)
        mask = variable.to(dtype=torch.float64)
        variable_count = mask.sum()
        dof = int((counts - 1.0).clamp_min(0.0).sum().item())
        dof_cap = dof // RANK_CAP_DOF_DIVISOR
        rank_cap = max(0, min(int(max_pooled_rank), dof_cap, rows))
        residual = (z - mean.index_select(0, labels)) * mask.unsqueeze(0)
        if dof >= 1:
            variance = residual.square().sum(dim=0) / float(dof)
            floor = VARIANCE_FLOOR * variance.sum() / variable_count.clamp_min(1.0)
            floor = torch.where(floor > _ABSOLUTE_EIGEN_TOLERANCE, floor, torch.ones_like(floor))
            diagonal = torch.where(variable, variance + floor, torch.ones_like(variance))
        else:
            diagonal = z.new_ones(genes)
        inverse_scale = diagonal.rsqrt() * mask
        loadings = z.new_zeros((genes, int(max_pooled_rank)))
        spikes = z.new_zeros(int(max_pooled_rank))
        if rank_cap >= 1:
            scaled = residual * inverse_scale.unsqueeze(0)
            gram = (scaled @ scaled.transpose(0, 1)) / float(dof)
            evals, evecs = torch.linalg.eigh(gram)
            evals = evals.flip(0)
            evecs = evecs.flip(1)
            top = evals[:rank_cap]
            spike = (top - 1.0).clamp_min(0.0)
            keep = (spike > 0.0).to(dtype=torch.float64)
            vectors = (scaled.transpose(0, 1) @ evecs[:, :rank_cap]) / (
                top.clamp_min(_ABSOLUTE_EIGEN_TOLERANCE) * float(dof)
            ).sqrt()
            loadings[:, :rank_cap] = vectors * keep.unsqueeze(0)
            spikes[:rank_cap] = spike * keep
        return PooledWhitenFit(
            class_mean=mean,
            inverse_scale=inverse_scale,
            pooled_loadings=loadings,
            pooled_lambda=spikes,
            pooled_rank=(spikes > 0.0).sum().to(dtype=torch.float32),
            variable_gene_count=variable_count,
            class_gate=support_gate(counts).float(),
        )


def fit_pooled_whiten_diag_support(
    support_pearson: torch.Tensor,
    support_labels: torch.Tensor,
    class_count: int,
) -> PooledWhitenFit:
    """Rank-0 fit (``Sigma = D``) carrying the pooled rank of the full fit."""

    full = fit_pooled_whiten_support(support_pearson, support_labels, class_count)
    diagonal = fit_pooled_whiten_support(
        support_pearson, support_labels, class_count, max_pooled_rank=0
    )
    return replace(diagonal, pooled_rank=full.pooled_rank)


def pooled_whiten_query_context(
    fit: PooledWhitenFit, query_pearson: torch.Tensor
) -> PooledWhitenContext:
    """Whitened Mahalanobis per (query, class) and the gated pair scalars."""

    if query_pearson.ndim != 2:
        raise ValueError("operator queries must have shape [rows, genes]")
    genes = int(query_pearson.size(1))
    if genes != int(fit.class_mean.size(1)):
        raise ValueError("operator support and query gene counts differ")
    device = query_pearson.device
    with torch.autocast(device_type=device.type, enabled=False):
        zq = query_pearson.detach().to(dtype=torch.float64)
        class_count = int(fit.class_mean.size(0))
        query_count = int(zq.size(0))
        scale = fit.inverse_scale.unsqueeze(0)
        scaled_query = zq * scale
        scaled_mean = fit.class_mean * scale
        diagonal_mahalanobis = (
            scaled_query.square().sum(dim=1).unsqueeze(1)
            - 2.0 * (scaled_query @ scaled_mean.transpose(0, 1))
            + scaled_mean.square().sum(dim=1).unsqueeze(0)
        )
        loadings = fit.pooled_loadings
        coordinates = (scaled_query @ loadings).unsqueeze(1) - (scaled_mean @ loadings).unsqueeze(0)
        spikes = fit.pooled_lambda
        shrink = spikes / (1.0 + spikes)
        mahalanobis = (diagonal_mahalanobis - (coordinates.square() * shrink).sum(dim=2)).clamp_min(
            0.0
        )
        gate = fit.class_gate.to(dtype=torch.float64)
        fitted = (gate > 0.0).to(dtype=torch.float64).unsqueeze(0)
        fitted_count = fitted.sum().clamp_min(1.0)
        centre = (mahalanobis * fitted).sum(dim=1, keepdim=True) / fitted_count
        centred = (mahalanobis - centre) / (2.0 * fit.variable_gene_count.clamp_min(1.0)).sqrt()
        # Centre again after asinh, weighted by the gates, so the gated scalar sums
        # to zero over classes for every query.
        compressed = torch.asinh(centred)
        gate_total = gate.sum()
        gate_total = torch.where(gate_total > 0.0, gate_total, torch.ones_like(gate_total))
        level = (compressed * gate.unsqueeze(0)).sum(dim=1, keepdim=True) / gate_total
        statistic = compressed - level
        pair_gate = gate.unsqueeze(0).expand(query_count, -1)
        rank_fraction = fit.pooled_rank.to(dtype=torch.float64) / float(MAX_POOLED_RANK)
        scalars = torch.stack(
            (pair_gate * statistic, pair_gate * rank_fraction, pair_gate),
            dim=-1,
        )
        pair_count = query_count * class_count
        return PooledWhitenContext(
            fit=fit,
            query_pearson=query_pearson.detach().float(),
            class_count=class_count,
            coordinate_difference=coordinates.reshape(pair_count, -1),
            pair_scalars=scalars.reshape(pair_count, PAIR_SCALARS).float(),
            pair_gate=pair_gate.reshape(pair_count).float(),
        )


def pooled_whiten_gene_channels(
    context: PooledWhitenContext,
    pair_indices: torch.Tensor,
    *,
    start: int,
    stop: int,
) -> torch.Tensor:
    """Gated whitened difference for a pair chunk and gene range: ``[P, g, 1]`` fp32."""

    fit = context.fit
    device = context.query_pearson.device
    with torch.autocast(device_type=device.type, enabled=False):
        class_count = int(context.class_count)
        query_indices = torch.div(pair_indices, class_count, rounding_mode="floor")
        class_indices = torch.remainder(pair_indices, class_count)
        scale = fit.inverse_scale[start:stop].unsqueeze(0)
        difference = (
            context.query_pearson[:, start:stop]
            .to(dtype=torch.float64)
            .index_select(0, query_indices)
            - fit.class_mean[:, start:stop].index_select(0, class_indices)
        ) * scale
        whitening = 1.0 - (1.0 + fit.pooled_lambda).rsqrt()
        coordinates = context.coordinate_difference.index_select(0, pair_indices)
        correction = (coordinates * whitening.unsqueeze(0)) @ fit.pooled_loadings[
            start:stop
        ].transpose(0, 1)
        whitened = difference - correction
        gate = context.pair_gate.index_select(0, pair_indices).to(dtype=torch.float64).unsqueeze(1)
        channel = gate * whitened.clamp(-CHANNEL_CLAMP, CHANNEL_CLAMP) / CHANNEL_SCALE
        return channel.to(dtype=torch.float32).unsqueeze(-1)


def build_extra_stem(stem_width: int, channels: int = GENE_CHANNELS) -> nn.Linear:
    """Bias-free ``Linear(channels -> stem_width)`` initialised at exactly zero."""

    extra = nn.Linear(int(channels), int(stem_width), bias=False)
    nn.init.zeros_(extra.weight)
    return extra


def build_pair_head(model_dim: int, scalars: int = PAIR_SCALARS) -> nn.Sequential:
    """``MLP(scalars -> model_dim -> 2 * model_dim)`` whose output layer starts at zero."""

    head = nn.Sequential(
        nn.Linear(int(scalars), int(model_dim)),
        nn.GELU(),
        nn.Linear(int(model_dim), 2 * int(model_dim)),
    )
    nn.init.zeros_(head[-1].weight)
    nn.init.zeros_(head[-1].bias)
    return head
