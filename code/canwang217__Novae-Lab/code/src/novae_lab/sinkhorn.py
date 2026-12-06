"""Stable prototype assignment and the slide queue used by the mini model.

The support rule follows Novae v1.0.1 (BSD-3-Clause), module/swav.py:
https://github.com/prism-oncology/novae/blob/v1.0.1/novae/module/swav.py
This is an independent, small PyTorch implementation, not the official model.
"""

from __future__ import annotations

import math

import torch
from torch import Tensor, nn


@torch.no_grad()
def sinkhorn_codes(
    scores: Tensor, epsilon: float = 0.05, iterations: int = 3
) -> Tensor:
    """Return detached soft codes with rows summing to one.

Before rescaling to row-sum one, the intended transport marginals are
1/B for each observation and 1/K for each active prototype. Three
iterations match the official training approximation; they do NOT guarantee
exact prototype marginals. Log-space updates avoid exponent overflow.
"""
    if scores.ndim != 2 or min(scores.shape) < 1:
        raise ValueError("scores must be a nonempty [batch, prototypes] matrix")
    if epsilon <= 0 or iterations < 1:
        raise ValueError("epsilon and iterations must be positive")
    if not torch.isfinite(scores).all():
        raise ValueError("scores must be finite")
    b, k = scores.shape
    log_q = scores.detach() / epsilon
    log_q = log_q - torch.logsumexp(log_q.flatten(), dim=0)
    for _ in range(iterations):
        log_q = log_q - torch.logsumexp(log_q, dim=0, keepdim=True) - math.log(k)
        log_q = log_q - torch.logsumexp(log_q, dim=1, keepdim=True) - math.log(b)
    return torch.softmax(log_q, dim=1)


class SlideSupportQueue(nn.Module):
    """Third-highest projection queue with a lower bound on support size.

rho is a minimum ratio, not an exact top-rho selection and not the
proportion of shared biological domains. No ground-truth labels are read.
"""

    def __init__(
        self,
        n_slides: int,
        n_prototypes: int,
        rho: float = 0.3,
        queue_size: int = 2,
        threshold_ratio: float = 0.99,
    ) -> None:
        super().__init__()
        if not 0 < rho <= 1:
            raise ValueError("rho must be in (0, 1]")
        if min(n_slides, n_prototypes, queue_size) < 1:
            raise ValueError("queue dimensions must be positive")
        self.min_prototypes = max(1, int(n_prototypes * rho))
        self.threshold_ratio = threshold_ratio
        self.register_buffer(
            "queue", torch.full((n_slides, queue_size, n_prototypes), 1 / n_prototypes)
        )

    @torch.no_grad()
    def weights_thresholds(self) -> tuple[Tensor, Tensor]:
        weights = self.queue.amax(dim=1)
        thresholds = weights.amax(dim=0) * self.threshold_ratio - (1 - self.threshold_ratio)
        return weights, thresholds

    @torch.no_grad()
    def forward(self, scores: Tensor, slide: int) -> Tensor:
        if scores.shape[0] < 3:
            raise ValueError("support selection requires at least three observations")
        if not 0 <= slide < self.queue.shape[0]:
            raise ValueError("slide index is outside the queue")
        if self.queue.shape[1] > 1:
            self.queue[slide, 1:] = self.queue[slide, :-1].clone()
        self.queue[slide, 0] = scores.detach().topk(3, dim=0).values[-1]
        weights, thresholds = self.weights_thresholds()
        local = weights[slide]
        selected = torch.where(local >= thresholds)[0]
        if selected.numel() < self.min_prototypes:
            other = torch.where(local < thresholds)[0]
            needed = self.min_prototypes - selected.numel()
            extra = other[local[other].topk(needed).indices]
            selected = torch.cat([selected, extra])
        return selected
