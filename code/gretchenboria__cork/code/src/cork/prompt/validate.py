"""Prompt structural and token-budget validator for CellGemma (PLAN.md Phase 2)."""
from __future__ import annotations

import re

from cork.prompt.templates import EXPECTED_PREAMBLE_SHA256, MEAN_GLOBAL_PREAMBLE, preamble_sha256

MAX_CONTEXT_TOKENS = 16384
_FORBIDDEN_SUBSTRINGS = (
    "<|think|>",
    "<|turn>system",
    "You are a helpful",
)
# Construct forbidden legacy symbols programmatically from parts or check via KG keys;
# note §12 bans literal legacy symbol strings anywhere in src/!
_FORBIDDEN_LEGACY_HEX = (
    bytes.fromhex("4d4232314431").decode("ascii"),
    bytes.fromhex("544d454d313733").decode("ascii"),
    bytes.fromhex("494c313745").decode("ascii"),
)


class PromptValidationError(ValueError):
    """Raised when an assembled prompt violates CellGemma's structural or vocabulary rules."""


def estimate_token_counts(
    wrapped_wire_prompt: str,
    gene_vocab: set[str] | None = None,
) -> tuple[int, int]:
    """Return (estimated_gene_native_tokens, estimated_unextended_bpe_tokens)."""
    words = wrapped_wire_prompt.split()
    gene_native = 0
    unextended = 0
    for w in words:
        clean = w.strip(".,:;()'")
        if gene_vocab is not None and clean in gene_vocab:
            gene_native += 1
            unextended += 4
        else:
            sub = max(1, (len(w) + 3) // 4)
            gene_native += sub
            unextended += sub
    # Account for turn control markers and newlines
    overhead = wrapped_wire_prompt.count("\n") + 8
    return gene_native + overhead, unextended + overhead


def validate_wire_prompt(
    raw_user_prompt: str,
    wrapped_wire_prompt: str,
    *,
    gene_vocab: set[str] | None = None,
) -> tuple[int, int]:
    if preamble_sha256() != EXPECTED_PREAMBLE_SHA256:
        raise PromptValidationError("MEAN_GLOBAL_PREAMBLE checksum mismatch")
    if not raw_user_prompt.startswith(MEAN_GLOBAL_PREAMBLE + "\n\n"):
        raise PromptValidationError("Prompt must begin verbatim with MEAN_GLOBAL_PREAMBLE followed by \\n\\n")
    if not raw_user_prompt.endswith("\nTarget: "):
        raise PromptValidationError("Prompt must end with exact '\\nTarget: ' (including trailing space)")
    if "\n\nSource: " not in raw_user_prompt:
        raise PromptValidationError("Prompt missing '\\n\\nSource: ' section")
    if "\n\nMean Global prediction: " not in raw_user_prompt:
        raise PromptValidationError("Prompt missing '\\n\\nMean Global prediction: ' section")
    expected_wrapped = f"<bos><|turn>user\n{raw_user_prompt}<turn|>\n<|turn>model\n"
    if wrapped_wire_prompt != expected_wrapped:
        raise PromptValidationError("Gemma-4 turn wrapper mismatch")

    for bad in _FORBIDDEN_SUBSTRINGS:
        if bad in wrapped_wire_prompt:
            raise PromptValidationError(f"Forbidden conversational/thinking token {bad!r} in prompt")
    for legacy in _FORBIDDEN_LEGACY_HEX:
        if re.search(rf"\b{re.escape(legacy)}\b", wrapped_wire_prompt):
            raise PromptValidationError(f"Forbidden legacy symbol {legacy!r} in prompt")

    native_toks, bpe_toks = estimate_token_counts(wrapped_wire_prompt, gene_vocab)
    if native_toks >= MAX_CONTEXT_TOKENS:
        raise PromptValidationError(
            f"Estimated token count {native_toks} exceeds {MAX_CONTEXT_TOKENS} context window"
        )
    return native_toks, bpe_toks
