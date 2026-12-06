"""Load CellPFN weights from training checkpoints (``.pt``) or release files (``.safetensors``)."""

from __future__ import annotations

import json
from collections.abc import Mapping
from pathlib import Path
from typing import Any

import torch

from .cellpfn import CellPFN

RELEASE_FORMAT = "scpfn-cellpfn-v1"


def _build(model_kwargs: Mapping[str, Any], state_dict: Mapping[str, torch.Tensor]) -> CellPFN:
    model = CellPFN(**dict(model_kwargs))
    model.load_state_dict(dict(state_dict), strict=True)
    return model.eval()


def load_checkpoint(path: str | Path, device: str | torch.device | None = None) -> CellPFN:
    """Return a CellPFN in eval mode from a training ``.pt`` or a release ``.safetensors``."""

    path = Path(path)
    if path.suffix == ".safetensors":
        from safetensors import safe_open
        from safetensors.torch import load_file

        with safe_open(str(path), framework="pt") as handle:
            metadata = handle.metadata() or {}
        if metadata.get("format") != RELEASE_FORMAT:
            raise ValueError(f"{path} is not a {RELEASE_FORMAT} release file")
        model = _build(json.loads(metadata["model_kwargs"]), load_file(str(path), device="cpu"))
    else:
        payload = torch.load(path, map_location="cpu", weights_only=True)
        required = {"model_kwargs", "model_state_dict"}
        if not isinstance(payload, Mapping) or not required <= set(payload):
            raise ValueError(f"{path} lacks model_kwargs or model_state_dict")
        model = _build(payload["model_kwargs"], payload["model_state_dict"])
    return model if device is None else model.to(device)


def save_release(
    model: CellPFN,
    path: str | Path,
    extra_metadata: Mapping[str, Any] | None = None,
) -> Path:
    """Write the weights as ``.safetensors``; the model kwargs go into the header as JSON."""

    from safetensors.torch import save_file

    metadata = {
        str(key): value if isinstance(value, str) else json.dumps(value, sort_keys=True)
        for key, value in dict(extra_metadata or {}).items()
    }
    metadata["format"] = RELEASE_FORMAT
    metadata["model_kwargs"] = json.dumps(model.model_kwargs, sort_keys=True)
    tensors = {
        name: value.detach().to(device="cpu").contiguous()
        for name, value in model.state_dict().items()
    }
    path = Path(path)
    save_file(tensors, str(path), metadata=metadata)
    return path
