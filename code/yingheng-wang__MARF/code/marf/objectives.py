"""Structure-preserving training objectives for whole-slide spatial transcriptomics."""

from __future__ import annotations

from typing import Dict, List, Optional, Tuple
import torch
import torch.nn as nn
import torch.nn.functional as F

from .config import LossConfig
from .geometry import SlideGraph


def per_slide_pearson_loss(
    pred: torch.Tensor,
    target: torch.Tensor,
    spot_mask: torch.Tensor,
    eps: float = 1e-6,
) -> torch.Tensor:
    """Differentiable per-slide, per-gene ``1 - Pearson(pred, target)`` correlation loss."""
    slide_losses = []
    for b in range(pred.size(0)):
        valid = spot_mask[b]
        if int(valid.sum().item()) < 3:
            continue
        p = pred[b, valid]
        y = target[b, valid]
        p_centered = p - p.mean(dim=0, keepdim=True)
        y_centered = y - y.mean(dim=0, keepdim=True)
        p_norm = p_centered.square().sum(dim=0).sqrt()
        y_norm = y_centered.square().sum(dim=0).sqrt()
        active_genes = y_norm > 1e-4
        if active_genes.any():
            corr = (p_centered[:, active_genes] * y_centered[:, active_genes]).sum(dim=0) / (
                p_norm[active_genes] * y_norm[active_genes] + eps
            )
            slide_losses.append(1.0 - corr.mean())
    if not slide_losses:
        return pred.new_tensor(0.0)
    return torch.stack(slide_losses).mean()


def spatial_gradient_consistency_loss(
    pred: torch.Tensor,
    target: torch.Tensor,
    spot_mask: torch.Tensor,
    graphs: List[Optional[SlideGraph]],
) -> torch.Tensor:
    """Matches finite spatial differences ``(X_j - X_i)`` across k-NN tissue edges."""
    slide_losses = []
    for b, graph in enumerate(graphs):
        if graph is None:
            continue
        valid = spot_mask[b]
        if int(valid.sum().item()) < 2:
            continue
        nbr = graph.neighbor_indices
        p = pred[b, valid]
        y = target[b, valid]
        p_grad = p[nbr] - p.unsqueeze(1)
        y_grad = y[nbr] - y.unsqueeze(1)
        slide_losses.append(F.mse_loss(p_grad, y_grad))
    if not slide_losses:
        return pred.new_tensor(0.0)
    return torch.stack(slide_losses).mean()


class MARFObjective(nn.Module):
    """Composite MARF objective combining flow-matching MSE, anchor loss, per-slide PCC,
    and local spatial gradient consistency.
    """

    def __init__(self, cfg: LossConfig):
        super().__init__()
        self.cfg = cfg

    def compute_anchor_loss(
        self,
        anchor_pred: torch.Tensor,
        target: torch.Tensor,
        spot_mask: torch.Tensor,
    ) -> torch.Tensor:
        mse = F.mse_loss(anchor_pred[spot_mask], target[spot_mask])
        if self.cfg.anchor_pcc_weight > 0.0:
            pcc = per_slide_pearson_loss(anchor_pred, target, spot_mask)
            return mse + self.cfg.anchor_pcc_weight * pcc
        return mse

    def forward(
        self,
        net_out: torch.Tensor,
        flow_target: torch.Tensor,
        pred_full: torch.Tensor,
        true_expression: torch.Tensor,
        spot_mask: torch.Tensor,
        graphs: List[Optional[SlideGraph]],
        anchor_loss: torch.Tensor,
        structure_scale: float = 1.0,
    ) -> Tuple[torch.Tensor, Dict[str, float]]:
        loss_fm = F.mse_loss(net_out[spot_mask], flow_target[spot_mask])

        if self.cfg.pcc_weight > 0.0:
            loss_pcc = per_slide_pearson_loss(pred_full, true_expression, spot_mask) * structure_scale
        else:
            loss_pcc = true_expression.new_tensor(0.0)

        if self.cfg.spatial_grad_weight > 0.0:
            loss_grad = (
                spatial_gradient_consistency_loss(pred_full, true_expression, spot_mask, graphs)
                * structure_scale
            )
        else:
            loss_grad = true_expression.new_tensor(0.0)

        total = (
            loss_fm
            + self.cfg.anchor_weight * anchor_loss
            + self.cfg.pcc_weight * loss_pcc
            + self.cfg.spatial_grad_weight * loss_grad
        )
        metrics = {
            "loss_total": float(total.detach().item()),
            "loss_fm": float(loss_fm.detach().item()),
            "loss_anchor": float(anchor_loss.detach().item()),
            "loss_pcc": float(loss_pcc.detach().item()),
            "loss_grad": float(loss_grad.detach().item()),
        }
        return total, metrics
