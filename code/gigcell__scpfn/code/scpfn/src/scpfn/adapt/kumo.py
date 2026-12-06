"""NVIDIA Kumo-Tabular as scored in the paper (``structured-data-models`` @ e22aecb).

The library's in-context forward pass ``model(x_context, y_context, x_query, num_estimators, generator)`` with its
default recipe (support-fitted standardisation, four numerical transforms, latin column shuffles, at most 500 columns
per estimator, cyclic class shifts, logit averaging), ``estimator_batch_size=1``, 16 estimators for the large model and
8 for small and medium, the library's error-correcting output codes above 10 classes, and a fresh generator seeded
with ``seed`` (0) for every chunk of 1,024 query cells. fp16 autocast on CUDA, fp32 on CPU; bf16 is refused.

Weights: a plain state dict of the inner classifier ``model.models["classification"]`` (the format of the released
``classifier.pt`` and of continued training; the size is read from the tensor shapes), loaded strictly with
``assign=True`` so that every tensor keeps its dtype and memory layout; or ``"small"``, ``"medium"``, ``"large"`` for
the released v1.0.0 classifiers from Hugging Face (``nvidia/Kumo-Tabular``, the commit of tag v1.0.0).

Numerics of the paper's scoring, reproduced here: chunked attention splits at 2,279,761,510 bytes per chunk (the
library's 0.05 of a 45,595,230,208-byte memory cap; set through ``SDM_CHUNK_MEMORY_FRACTION`` for every forward pass),
and small checkpoints run with deterministic algorithms on CUDA (``torch.use_deterministic_algorithms``, deterministic
cuDNN, ``CUBLAS_WORKSPACE_CONFIG=:4096:8``, which takes effect only if set before the process first uses cuBLAS).
Without them Kumo-small was not bitwise repeatable on the paper's H100 GPUs (on a GB10 both modes agree bitwise).
"""
from __future__ import annotations

import contextlib
import math
import os

import numpy as np
import torch

from .tabicl import QUERY_CHUNK, refuse_ambient_autocast, resolve_device

SIZES = ("small", "medium", "large")
NUM_ESTIMATORS = {"small": 8, "medium": 8, "large": 16}
CHUNK_LIMIT_BYTES = 2_279_761_510
HF_REPO, HF_REVISION = "nvidia/Kumo-Tabular", "bd7fa122b516c7355583873ffcf38f5e79403ebd"  # tag v1.0.0


def load_state(weights, device: torch.device) -> tuple[dict, str]:
    """The classifier state dict of ``weights`` (a file or a released size) on ``device``, and the model size."""
    import sdm

    if isinstance(weights, str) and weights in SIZES:
        from sdm.models._huggingface import download_checkpoint

        weights = download_checkpoint(HF_REPO, f"{weights}/classifier.pt", revision=HF_REVISION)
    state = torch.load(weights, map_location=device, weights_only=True)
    shapes = {key: tuple(value.shape) for key, value in state.items()}
    for size in SIZES:
        reference = sdm.models.KumoTabular(task="classification", size=size, pretrained=False, device="meta")
        if {k: tuple(v.shape) for k, v in reference.models["classification"].state_dict().items()} == shapes:
            return state, size
    raise ValueError(f"{weights} is not a state dict of a Kumo-Tabular classifier")


def chunk_fraction(device: torch.device, limit: int) -> float:
    """``SDM_CHUNK_MEMORY_FRACTION`` for which the library's chunk limit on ``device`` is exactly ``limit`` bytes."""
    total = torch.cuda.get_device_properties(device).total_memory
    capacity = total * torch.cuda.get_per_process_memory_fraction(device)
    fraction = limit / capacity
    for _ in range(64):
        got = int(capacity * fraction)  # sdm._memory.chunk_memory_limit
        if got == limit:
            return fraction
        fraction = math.nextafter(fraction, math.inf if got < limit else -math.inf)
    raise RuntimeError(f"no chunk fraction gives {limit} bytes on {device}")


@contextlib.contextmanager
def paper_numerics(device: torch.device, deterministic: bool, chunk_limit: int | None):
    """The paper's chunk limit and, for small models, deterministic algorithms; restored on exit."""
    saved_env = os.environ.get("SDM_CHUNK_MEMORY_FRACTION")
    saved = (torch.are_deterministic_algorithms_enabled(), torch.is_deterministic_algorithms_warn_only_enabled(),
             torch.backends.cudnn.deterministic, torch.backends.cudnn.benchmark)
    try:
        if device.type == "cuda" and chunk_limit:
            os.environ["SDM_CHUNK_MEMORY_FRACTION"] = repr(chunk_fraction(device, int(chunk_limit)))
        if deterministic:
            torch.use_deterministic_algorithms(True)
            torch.backends.cudnn.deterministic, torch.backends.cudnn.benchmark = True, False
        yield
    finally:
        if saved_env is None:
            os.environ.pop("SDM_CHUNK_MEMORY_FRACTION", None)
        else:
            os.environ["SDM_CHUNK_MEMORY_FRACTION"] = saved_env
        torch.use_deterministic_algorithms(saved[0], warn_only=saved[1])
        torch.backends.cudnn.deterministic, torch.backends.cudnn.benchmark = saved[2], saved[3]


class KumoPredictor:
    """``predict(support_x, support_y, query_x)`` with Kumo-Tabular; see the module docstring."""

    def __init__(self, weights="large", device=None, num_estimators: int | None = None, seed: int = 0,
                 query_chunk: int = QUERY_CHUNK, deterministic: bool | None = None,
                 chunk_limit_bytes: int | None = CHUNK_LIMIT_BYTES):
        import sdm

        self.device = resolve_device(device)
        cuda = self.device.type == "cuda"
        self.deterministic = deterministic
        state, self.size = load_state(weights, self.device)
        if self.deterministic is None:
            self.deterministic = cuda and self.size == "small"
        if self.deterministic and cuda:
            os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")
        self.num_estimators = int(num_estimators or NUM_ESTIMATORS[self.size])
        self.seed, self.query_chunk, self.chunk_limit = int(seed), int(query_chunk), chunk_limit_bytes
        self.model = sdm.models.KumoTabular(task="classification", size=self.size, pretrained=False, device="meta")
        self.model.models["classification"].load_state_dict(state, strict=True, assign=True)
        self.model.eval()
        if {p.dtype for p in self.model.parameters()} != {torch.float32}:
            raise ValueError("Kumo-Tabular weights must be float32")

    def predict_proba(self, support_x, support_y, query_x) -> np.ndarray:
        """Probabilities of the query cells, columns in sorted-label order (``classes_``)."""
        self.classes_, codes = np.unique(np.asarray(support_y).reshape(-1), return_inverse=True)
        refuse_ambient_autocast()
        cuda = self.device.type == "cuda"
        x = torch.from_numpy(np.ascontiguousarray(support_x, dtype=np.float32)).to(self.device)
        y = torch.from_numpy(codes.astype(np.int64)).to(self.device).unsqueeze(-1)
        query = np.ascontiguousarray(query_x, dtype=np.float32)
        pieces = []
        with paper_numerics(self.device, self.deterministic, self.chunk_limit):
            for start in range(0, query.shape[0], self.query_chunk):
                x_query = torch.from_numpy(query[start:start + self.query_chunk]).to(self.device)
                generator = torch.Generator(self.device).manual_seed(self.seed)
                with torch.amp.autocast(self.device.type, dtype=torch.float16 if cuda else None, enabled=cuda):
                    out = self.model(x_context=x, y_context=y, x_query=x_query, num_estimators=self.num_estimators,
                                     generator=generator)
                columns = [str(name) for name in out.columns["numerical"]]
                order = [columns.index(str(code)) for code in range(self.classes_.size)]
                pieces.append(out.numerical[..., order].float().cpu().numpy().astype(np.float64))
        return np.concatenate(pieces, axis=0) if pieces else np.zeros((0, self.classes_.size))

    def predict(self, support_x, support_y, query_x) -> np.ndarray:
        proba = self.predict_proba(support_x, support_y, query_x)  # sets classes_ for this task
        return self.classes_[proba.argmax(axis=1)]
