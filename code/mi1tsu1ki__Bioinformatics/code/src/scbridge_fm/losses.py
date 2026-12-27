"""Loss functions for Stage-1 self-supervised pretraining and Stage-2 cross-platform alignment."""

from __future__ import annotations

import torch
import torch.nn as nn
import torch.nn.functional as F


def masked_gene_reconstruction_loss(
    pred_expr: torch.Tensor,
    target_expr: torch.Tensor,
    mask: torch.Tensor,
    nonzero_weight: float = 2.0,
) -> tuple[torch.Tensor, dict[str, float]]:
    """Weighted MSE + per-cell Pearson correlation loss on masked gene tokens."""
    pred_m = pred_expr[mask]
    targ_m = target_expr[mask]
    if pred_m.numel() == 0:
        zero = pred_expr.sum() * 0.0
        return zero, {"mse": 0.0, "corr": 0.0}

    weights = torch.where(targ_m > 1e-6, nonzero_weight, 1.0)
    mse = (weights * (pred_m - targ_m).pow(2)).mean()

    # Cosine / centered correlation regularization across masked positions
    pm = pred_m - pred_m.mean()
    tm = targ_m - targ_m.mean()
    denom = pm.norm() * tm.norm() + 1e-6
    corr = (pm * tm).sum() / denom
    loss = mse + 0.15 * (1.0 - corr)
    return loss, {"mse": float(mse.detach().item()), "corr": float(corr.detach().item())}


def info_nce_contrastive_loss(
    z1: torch.Tensor,
    z2: torch.Tensor,
    temperature: float = 0.15,
) -> torch.Tensor:
    """Symmetric NT-Xent contrastive loss between two dropout-perturbed views of the same cells."""
    bsz = z1.shape[0]
    if bsz < 2:
        return z1.sum() * 0.0
    z1 = F.normalize(z1.float(), dim=-1)
    z2 = F.normalize(z2.float(), dim=-1)
    logits = torch.matmul(z1, z2.t()) / temperature
    labels = torch.arange(bsz, device=z1.device)
    loss_12 = F.cross_entropy(logits, labels)
    loss_21 = F.cross_entropy(logits.t(), labels)
    return 0.5 * (loss_12 + loss_21)


def _sq_dists(a: torch.Tensor, b: torch.Tensor) -> torch.Tensor:
    a2 = a.pow(2).sum(dim=-1, keepdim=True)
    b2 = b.pow(2).sum(dim=-1).unsqueeze(0)
    return (a2 + b2 - 2.0 * torch.matmul(a, b.t())).clamp(min=0.0)


def coral_alignment_loss(embeddings: torch.Tensor, batch_ids: torch.Tensor) -> torch.Tensor:
    """Multi-batch Deep CORAL (mean + covariance) cross-platform distribution alignment loss."""
    uniq = batch_ids.detach().cpu().unique().tolist()
    if len(uniq) < 2:
        return embeddings.sum() * 0.0

    z = embeddings.float()
    dim = z.shape[-1]
    means: list[torch.Tensor] = []
    covs: list[torch.Tensor] = []

    for b in uniq:
        zb = z[batch_ids == int(b)]
        if zb.shape[0] < 4:
            continue
        mu = zb.mean(dim=0, keepdim=True)
        zc = zb - mu
        cov = torch.matmul(zc.t(), zc) / max(zb.shape[0] - 1, 1)
        means.append(mu.squeeze(0))
        covs.append(cov)

    if len(means) < 2:
        return embeddings.sum() * 0.0

    global_mu = torch.stack(means, dim=0).mean(dim=0)
    global_cov = torch.stack(covs, dim=0).mean(dim=0)

    mean_loss = torch.stack([(m - global_mu).pow(2).mean() for m in means]).mean()
    cov_loss = torch.stack([(c - global_cov).pow(2).sum() / (4.0 * dim * dim) for c in covs]).mean()
    return mean_loss + cov_loss


def rbf_mmd_alignment_loss(embeddings: torch.Tensor, batch_ids: torch.Tensor) -> torch.Tensor:
    """Multi-kernel RBF Maximum Mean Discrepancy alignment across sequencing batches."""
    uniq = batch_ids.detach().cpu().unique().tolist()
    if len(uniq) < 2:
        return embeddings.sum() * 0.0

    z = F.normalize(embeddings.float(), dim=-1)
    groups = [z[batch_ids == int(b)] for b in uniq if int((batch_ids == int(b)).sum().item()) >= 4]
    if len(groups) < 2:
        return embeddings.sum() * 0.0

    sigmas = (0.25, 0.5, 1.0, 2.0)
    total = z.sum() * 0.0
    pairs = 0
    for i in range(len(groups)):
        for j in range(i + 1, len(groups)):
            x, y = groups[i], groups[j]
            xx = _sq_dists(x, x)
            yy = _sq_dists(y, y)
            xy = _sq_dists(x, y)
            mmd = 0.0
            for s in sigmas:
                kxx = torch.exp(-xx / (2.0 * s * s)).mean()
                kyy = torch.exp(-yy / (2.0 * s * s)).mean()
                kxy = torch.exp(-xy / (2.0 * s * s)).mean()
                mmd = mmd + (kxx + kyy - 2.0 * kxy)
            total = total + mmd / len(sigmas)
            pairs += 1
    return total / max(pairs, 1)


def build_class_weights(labels: torch.Tensor, n_classes: int, beta: float = 0.999) -> torch.Tensor:
    """Effective-number class-balanced weights to protect rare single-cell subtypes."""
    counts = torch.bincount(labels.detach().cpu(), minlength=n_classes).float().clamp(min=1.0)
    eff_num = 1.0 - torch.pow(torch.tensor(beta, dtype=torch.float32), counts)
    weights = (1.0 - beta) / eff_num.clamp(min=1e-6)
    # Soften extreme ratios via sqrt while keeping rare-cell boost
    weights = torch.sqrt(weights)
    weights = weights / weights.mean()
    return weights.to(labels.device)
