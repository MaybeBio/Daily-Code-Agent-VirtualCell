"""Building blocks for `sage-projector-v1` atom projectors, with Replicate DTensor unwrapping."""

import math

import torch
from torch import nn
from torch.distributed.tensor import DTensor, Replicate
from torch.nn import functional as F


def whole(tensor: torch.Tensor) -> torch.Tensor:
    """Unwrap an already replicated parameter or buffer; never mistake an FSDP shard for a weight."""
    if isinstance(tensor, DTensor):
        if not all(isinstance(placement, Replicate) for placement in tensor.placements):
            raise RuntimeError("the scientific projector parameter is sharded, not a world replica")
        return tensor.to_local()
    return tensor


class OutputNorm(nn.Module):
    """Parameter-free RMSNorm then one learned scale in log space."""

    def __init__(self, scale: float, eps: float = 1e-12) -> None:
        super().__init__()
        self.eps = eps
        self.log_scale = nn.Parameter(torch.tensor(math.log(scale)))

    def forward(self, values: torch.Tensor) -> torch.Tensor:
        values = values * torch.rsqrt(values.pow(2).mean(-1, keepdim=True) + self.eps)
        return values * (whole(self.log_scale).exp() / math.sqrt(values.shape[-1]))


class ResidualBlock(nn.Module):
    """Pre-LN MLP block with zero-initialized exit so extra depth starts as the identity."""

    def __init__(self, hidden_dim: int, mult: int) -> None:
        super().__init__()
        self.norm = nn.LayerNorm(hidden_dim)
        self.up = nn.Linear(hidden_dim, hidden_dim * mult)
        self.down = nn.Linear(hidden_dim * mult, hidden_dim)
        nn.init.zeros_(self.down.weight)
        nn.init.zeros_(self.down.bias)

    def forward(self, values: torch.Tensor) -> torch.Tensor:
        norm = self.norm
        up = self.up
        down = self.down
        hidden = F.layer_norm(values, norm.normalized_shape, whole(norm.weight), whole(norm.bias), norm.eps)
        hidden = F.gelu(F.linear(hidden, whole(up.weight), whole(up.bias)))
        return values + F.linear(hidden, whole(down.weight), whole(down.bias))


class ClassificationReadout(nn.Module):
    """Frozen pretrained scientific classifier followed by a trainable translation to GLM space."""

    def __init__(self, feature_dim: int, output_dim: int, classes: int, side_dim: int = 0) -> None:
        super().__init__()
        self.per_atom = classes == 1
        self.side_dim = side_dim
        width = (feature_dim + side_dim) * (1 if self.per_atom else 5) + (0 if self.per_atom else 1)
        self.register_buffer("feature_mean", torch.zeros(width))
        self.register_buffer("feature_std", torch.ones(width))
        self.classifier = (
            nn.Sequential(nn.LayerNorm(width), nn.Linear(width, 256), nn.GELU(), nn.Linear(256, 1))
            if self.per_atom
            else nn.Sequential(nn.Linear(width, 256), nn.GELU(), nn.Dropout(0.0), nn.Linear(256, classes))
        )
        self.bridge = nn.Sequential(nn.Linear(classes, 128), nn.GELU(), nn.Linear(128, output_dim))
        nn.init.zeros_(self.bridge[-1].weight)
        nn.init.zeros_(self.bridge[-1].bias)
        self.classes = classes

    def probabilities(
        self,
        values: torch.Tensor,
        counts: torch.Tensor | None,
        side: torch.Tensor | None = None,
    ) -> torch.Tensor:
        if not len(values):
            return values.new_empty((0, self.classes))
        if self.side_dim:
            if side is None:
                raise ValueError("readout requires side features")
            values = torch.cat([values, side.float()], dim=-1)
        mean = whole(self.feature_mean).float()
        std = whole(self.feature_std).float()
        if self.per_atom:
            normalized = (values - mean) / std
            norm, fc1, _, fc2 = self.classifier
            hidden = F.layer_norm(normalized, norm.normalized_shape, whole(norm.weight), whole(norm.bias), norm.eps)
            hidden = F.gelu(F.linear(hidden, whole(fc1.weight), whole(fc1.bias)))
            return F.linear(hidden, whole(fc2.weight), whole(fc2.bias)).sigmoid()
        if counts is None:
            raise ValueError("multi-class readout requires per-object counts")
        pooled = []
        for item in values.split(counts.tolist()):
            if self.side_dim:
                edges = [i * len(item) // 4 for i in range(5)]
                regions = [
                    item[left:right].mean(0) if right > left else item[min(left, len(item) - 1)]
                    for left, right in zip(edges[:-1], edges[1:], strict=True)
                ]
            else:
                regions = [chunk.mean(0) if len(chunk) else item[-1] for chunk in item.tensor_split(4)]
            pooled.append(torch.cat([item.mean(0), *regions, item.new_tensor([math.log1p(len(item))])]))
        normalized = (torch.stack(pooled) - mean) / std
        fc1, _, _, fc2 = self.classifier
        hidden = F.gelu(F.linear(normalized, whole(fc1.weight), whole(fc1.bias)))
        return F.linear(hidden, whole(fc2.weight), whole(fc2.bias)).softmax(-1)

    def forward(
        self,
        values: torch.Tensor,
        counts: torch.Tensor | None,
        side: torch.Tensor | None = None,
    ) -> torch.Tensor:
        probs = self.probabilities(values, counts, side)
        fc1, _, fc2 = self.bridge
        hidden = F.gelu(F.linear(probs, whole(fc1.weight), whole(fc1.bias)))
        translated = F.linear(hidden, whole(fc2.weight), whole(fc2.bias))
        return translated if self.per_atom else translated.repeat_interleave(counts, dim=0)
