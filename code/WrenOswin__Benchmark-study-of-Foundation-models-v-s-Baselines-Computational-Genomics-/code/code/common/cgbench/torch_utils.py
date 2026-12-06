"""Torch helpers shared by the foundation-model notebooks."""
from __future__ import annotations

import os
from contextlib import contextmanager
from typing import Callable

import numpy as np


def pick_device(pref: str | None = None):
    import torch

    pref = (pref or os.environ.get("DEVICE", "auto")).lower()
    if pref == "cpu":
        return torch.device("cpu")
    if pref in ("cuda", "auto") and torch.cuda.is_available():
        return torch.device("cuda")
    if pref == "cuda":
        raise RuntimeError("DEVICE=cuda but torch.cuda.is_available() is False "
                           "(is a CUDA build of torch installed in this env?)")
    return torch.device("cpu")


def describe_device(device) -> str:
    import torch

    if device.type == "cuda":
        p = torch.cuda.get_device_properties(device)
        return f"cuda: {p.name}, {p.total_memory / 2**30:.1f} GiB, torch {torch.__version__}"
    return f"cpu, torch {torch.__version__}"


class LayerTap:
    """Capture a pooled cell embedding from every transformer layer during a forward pass.

    ``layers``   ordered list of modules (e.g. ``model.encoder.layers``)
    ``pool``     function(hidden[B, L, D]) -> [B, D]; set per batch via ``tap.pool = ...``
                 because pooling usually needs that batch's padding mask.
    ``seq_first`` True if the modules return [L, B, D] (e.g. nn.TransformerEncoder default).
    ``include_input`` also store the input to the first layer as layer "emb".

    Pooled outputs are moved to CPU float32 immediately, so GPU memory stays flat.
    """

    def __init__(self, layers, seq_first: bool = False, include_input: bool = True,
                 prefix: str = "L"):
        self.layers = list(layers)
        self.seq_first = seq_first
        self.include_input = include_input
        self.prefix = prefix
        self.pool: Callable | None = None
        self.out: dict[str, list] = {}
        self._handles = []
        self.enabled = True

    @property
    def names(self) -> list[str]:
        n = [f"{self.prefix}{i + 1:02d}" for i in range(len(self.layers))]
        return (["emb"] + n) if self.include_input else n

    def _store(self, name, h):
        import torch

        if not self.enabled or self.pool is None:
            return
        if isinstance(h, (tuple, list)):
            h = h[0]
        if self.seq_first:
            h = h.transpose(0, 1)
        with torch.no_grad():
            v = self.pool(h).float().cpu().numpy()
        self.out.setdefault(name, []).append(v)

    def __enter__(self):
        names = self.names
        offset = 1 if self.include_input else 0
        if self.include_input:
            self._handles.append(self.layers[0].register_forward_pre_hook(
                lambda m, args, kwargs: self._store("emb", args[0] if args else
                                                     next(iter(kwargs.values()))), with_kwargs=True))
        for i, layer in enumerate(self.layers):
            nm = names[i + offset]
            self._handles.append(layer.register_forward_hook(
                lambda m, a, o, nm=nm: self._store(nm, o)))
        return self

    def __exit__(self, *exc):
        for h in self._handles:
            h.remove()
        self._handles = []

    def pop(self) -> dict[str, np.ndarray]:
        """Return {layer: [n, D]} for everything captured since the last pop."""
        res = {k: np.concatenate(v, 0) for k, v in self.out.items()}
        self.out = {}
        return res

    def dims(self, example: dict[str, np.ndarray]) -> dict[str, int]:
        return {k: int(example[k].shape[1]) for k in self.names if k in example}


def masked_mean(h, keep_mask):
    """Mean over tokens where keep_mask[B, L] is True."""
    m = keep_mask.to(h.dtype).unsqueeze(-1)
    return (h * m).sum(1) / m.sum(1).clamp(min=1)


@contextmanager
def autocast(device, enabled: bool = True, dtype: str = "bf16"):
    import torch

    if device.type != "cuda" or not enabled:
        yield
        return
    dt = torch.bfloat16 if dtype == "bf16" else torch.float16
    with torch.autocast("cuda", dtype=dt):
        yield
