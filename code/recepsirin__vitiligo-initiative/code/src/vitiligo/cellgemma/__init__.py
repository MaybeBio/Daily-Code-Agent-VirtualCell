"""CellGemma in-silico cellular perturbation benchmark and screening for vitiligo.

Implements Google DeepMind's two-stage `google/cellgemma-e4b` pipeline:
- Stage 1: Gemma 4 E4B residual differentially expressed gene prediction (+GENE / -GENE).
- Stage 2: Dataset-specific `ExpressionDecoder` MLP reconstructing continuous expression deltas.

Heavy ML dependencies (`torch`, `transformers`, `safetensors`, `huggingface_hub`) are imported
lazily so lightweight CLI and CI environments can import pure scoring and prompt utilities
without requiring GPU packages.
"""

from __future__ import annotations

from vitiligo.cellgemma.decoder import (
    DECODER_TARGET_SUMS,
    DEFAULT_MODEL_ID,
    PREAMBLE,
    build_decoder_features,
    build_prompt,
    canonicalize_smiles,
    compute_mean_baseline,
    format_crispr_perturbation,
    format_cytokine_perturbation,
    format_drug_perturbation,
    format_top_genes,
    normalize_to_log1p,
    parse_residual_tokens,
    wrap_gemma4_turn,
)

__all__ = [
    "DECODER_TARGET_SUMS",
    "DEFAULT_MODEL_ID",
    "PREAMBLE",
    "build_decoder_features",
    "build_prompt",
    "canonicalize_smiles",
    "compute_mean_baseline",
    "format_crispr_perturbation",
    "format_cytokine_perturbation",
    "format_drug_perturbation",
    "format_top_genes",
    "normalize_to_log1p",
    "parse_residual_tokens",
    "wrap_gemma4_turn",
]
