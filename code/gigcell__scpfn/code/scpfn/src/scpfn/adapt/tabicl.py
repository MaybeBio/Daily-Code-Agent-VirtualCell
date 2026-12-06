"""TabICLv2 as scored in the paper (``tabicl`` 2.2.0).

Every task gets a fresh ``TabICLClassifier`` fitted on the support cells only, with the package defaults: 8 ensemble
members, ``none`` and ``power`` normalisation, latin feature and shifted class shuffles, softmax temperature 0.9.
Precision: on CUDA the package's ``use_amp="auto"`` (fp16 autocast unless the support has fewer than 1,024 cells and
fewer than 60 genes), fp32 on CPU; bf16 is refused. Query cells are predicted in chunks of 1,024.

Weights: a TabICL ``{config, state_dict}`` checkpoint (TabICLv2 + cellular prior as written by continued training, or
a local copy of the released model), or ``"released"`` for ``tabicl-classifier-v2-20260212.ckpt`` from Hugging Face
(``jingang/TabICL`` at the commit whose file the paper used).

Bitwise repeatability: tabicl sizes its GPU batches from the free device memory, and on a shared GPU a different batch
plan moved probabilities by up to 2e-3. tabicl also groups the ensemble members by normalisation through a Python
``set``, so their averaging order depends on the string-hash seed (``PYTHONHASHSEED``); on CUDA this changed only
tasks above 10 classes, by up to 2e-7.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import torch

QUERY_CHUNK = 1024
RELEASED = ("jingang/TabICL", "tabicl-classifier-v2-20260212.ckpt", "4dcd344ece2c00be9e831fdd35bed57b5ad83e19")


def resolve_device(device=None) -> torch.device:
    device = torch.device(device if device is not None else ("cuda" if torch.cuda.is_available() else "cpu"))
    if device.type == "cuda" and device.index is None:
        device = torch.device("cuda", torch.cuda.current_device())
    if device.type not in ("cpu", "cuda"):
        raise ValueError(f"no precision is declared for device type {device.type!r}; use cpu or cuda")
    return device


def refuse_ambient_autocast() -> None:
    if any(torch.is_autocast_enabled(kind) for kind in ("cpu", "cuda")):
        raise RuntimeError("an autocast context is active; the predictors set their own precision")
    if torch.get_autocast_dtype("cuda") != torch.float16:
        raise RuntimeError(f"the CUDA autocast dtype is {torch.get_autocast_dtype('cuda')}, not float16")


class TabICLPredictor:
    """``predict(support_x, support_y, query_x)`` with TabICLv2; see the module docstring."""

    def __init__(self, weights="released", device=None, query_chunk: int = QUERY_CHUNK, **options):
        if weights in (None, "released"):
            from huggingface_hub import hf_hub_download

            weights = hf_hub_download(*RELEASED[:2], revision=RELEASED[2])
        self.weights = str(Path(weights).expanduser().resolve(strict=True))
        self.device = resolve_device(device)
        self.query_chunk = int(query_chunk)
        self.options = options  # further TabICLClassifier arguments; the paper used none

    def predict_proba(self, support_x, support_y, query_x) -> np.ndarray:
        """Probabilities of the query cells, columns in sorted-label order (``classes_``)."""
        from tabicl import TabICLClassifier

        self.classes_, codes = np.unique(np.asarray(support_y).reshape(-1), return_inverse=True)
        refuse_ambient_autocast()
        cuda = self.device.type == "cuda"
        options = {"use_amp": "auto" if cuda else False, "use_fa3": "auto" if cuda else False, **self.options}
        model = TabICLClassifier(model_path=self.weights, allow_auto_download=False, device=str(self.device), **options)
        model.fit(np.ascontiguousarray(support_x, dtype=np.float32), codes.astype(np.int64))
        config = model.inference_config_
        if not cuda and any(getattr(config, name).use_amp for name in ("COL_CONFIG", "ROW_CONFIG", "ICL_CONFIG")):
            raise RuntimeError("autocast on CPU runs in bfloat16; TabICL runs in fp32 on CPU")
        query = np.ascontiguousarray(query_x, dtype=np.float32)
        pieces = [np.asarray(model.predict_proba(query[i:i + self.query_chunk]), dtype=np.float64)
                  for i in range(0, query.shape[0], self.query_chunk)]
        return np.concatenate(pieces, axis=0) if pieces else np.zeros((0, self.classes_.size))

    def predict(self, support_x, support_y, query_x) -> np.ndarray:
        proba = self.predict_proba(support_x, support_y, query_x)  # sets classes_ for this task
        return self.classes_[proba.argmax(axis=1)]
