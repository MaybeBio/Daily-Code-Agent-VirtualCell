"""Frozen single-cell foundation models with activation capture + steering.

    from scsteer.models import load_model
    m = load_model("scgpt", device="cuda")
"""
from __future__ import annotations

import os
from pathlib import Path

from .base import FoundationModelWrapper, add_vector

REPO_ROOT = Path(__file__).resolve().parents[3]
MODELS_ROOT = Path(os.environ.get("SCSTEER_MODELS", REPO_ROOT / "models"))


def load_model(name: str = "scgpt", device: str = "cuda", model_dir=None) -> FoundationModelWrapper:
    """Load a frozen (eval mode, fp32, requires_grad=False) foundation model wrapper.

    name: "scgpt" (whole-human checkpoint in models/scgpt_human), "geneformer", "transcriptformer"
    (tf-sapiens checkpoint in models/transcriptformer/tf_sapiens), "uce" (33-layer checkpoint in
    models/uce/assets) or "uce_4l" (4-layer checkpoint).
    """
    name = name.lower()
    if name == "scgpt":
        from .scgpt_wrapper import ScGPTWrapper

        return ScGPTWrapper(model_dir or MODELS_ROOT / "scgpt_human", device=device)
    if name == "geneformer":
        from .geneformer_wrapper import GeneformerWrapper

        return GeneformerWrapper(model_dir or MODELS_ROOT / "geneformer", device=device)
    if name == "transcriptformer":
        from .transcriptformer_wrapper import TranscriptFormerWrapper

        return TranscriptFormerWrapper(model_dir or MODELS_ROOT / "transcriptformer", device=device)
    if name in ("uce", "uce_4l"):
        from .uce_wrapper import UCEWrapper

        return UCEWrapper(model_dir or MODELS_ROOT / "uce", device=device, variant="4l" if name == "uce_4l" else "33l")
    raise ValueError(f"unknown model {name!r}")


__all__ = ["load_model", "add_vector", "FoundationModelWrapper"]
