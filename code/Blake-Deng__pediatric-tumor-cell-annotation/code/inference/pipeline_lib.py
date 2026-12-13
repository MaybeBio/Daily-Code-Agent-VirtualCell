from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Any

def sha256(path: Path | str, block_size: int = 16 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(block_size), b""):
            digest.update(block)
    return digest.hexdigest()


def common_mlp(input_dim: int, n_classes: int, hidden_dim: int, dropout: float):
    import torch
    from torch import nn

    return nn.Sequential(
        nn.LayerNorm(input_dim),
        nn.Linear(input_dim, hidden_dim),
        nn.GELU(),
        nn.Dropout(dropout),
        nn.Linear(hidden_dim, n_classes),
    )


def cuda_amp_policy(device: str | Any = "cuda"):
    """Return a safe CUDA autocast dtype and an auditable precision label.

    Ampere and newer GPUs use BF16. Volta GPUs such as the V100 do not have
    native BF16 support, so they use FP16 mixed precision instead. CPU calls
    return FP32 with autocast disabled.
    """
    import torch

    kind = torch.device(device).type
    if kind != "cuda":
        return torch.float32, "32-true", False
    if torch.cuda.get_device_capability(device)[0] >= 8 and torch.cuda.is_bf16_supported():
        return torch.bfloat16, "bf16-mixed", True
    return torch.float16, "16-mixed", True
