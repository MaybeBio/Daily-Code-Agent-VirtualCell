"""Checksummed verbatim CellGemma prompt constants (rev 6212145e0131d3744171739ea5232afc6aaa7c76)."""
from __future__ import annotations

import hashlib

MEAN_GLOBAL_PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)

EXPECTED_PREAMBLE_SHA256 = "193d290ba02944290676631880666bfeffee7e72fe67170efc145a5e7c151ec9"


def wrap_gemma4_user_turn(raw_prompt: str) -> str:
    """Wrap raw prompt in Gemma-4 turn markers (tokenize with add_special_tokens=False)."""
    return f"<bos><|turn>user\n{raw_prompt}<turn|>\n<|turn>model\n"


def preamble_sha256() -> str:
    return hashlib.sha256(MEAN_GLOBAL_PREAMBLE.encode("utf-8")).hexdigest()
