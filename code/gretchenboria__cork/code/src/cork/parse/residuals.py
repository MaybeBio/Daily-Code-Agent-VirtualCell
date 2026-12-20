"""Typed parser for CellGemma's +GENE / -GENE residual response sequences (PLAN.md Phase 2)."""
from __future__ import annotations

from typing import AbstractSet

from cork.contracts import ResidualPrediction


class ResidualParseError(ValueError):
    """Base typed failure for malformed, empty, or truncated LM residual generations."""


class EmptyResidualOutputError(ResidualParseError):
    """Raised when allow_empty=False and the LM pass returns zero tokens."""


class MalformedResidualTokenError(ResidualParseError):
    """Raised when a generated token lacks a leading '+' or '-' sign or valid gene characters."""


def parse_residual_sequence(
    raw_text: str,
    decoder_gene_set: AbstractSet[str],
    *,
    allow_empty: bool = False,
    is_synthetic_fixture: bool = False,
) -> ResidualPrediction:
    """Parse LM residual output into ordered upregulated and downregulated gene tuples.

    Preserves first-seen rank order (ranks carry magnitude semantics in ExpressionDecoder),
    records any duplicate emissions or out-of-decoder genes explicitly rather than silently
    discarding without audit, and rejects unsigned/conversational leakage tokens.
    """
    stripped = raw_text.strip()
    if not stripped:
        if not allow_empty:
            raise EmptyResidualOutputError("LM pass returned empty residual sequence")
        return ResidualPrediction(
            raw_text=raw_text,
            up_genes=(),
            down_genes=(),
            dropped_unknown_genes=(),
            duplicate_genes=(),
            is_synthetic_fixture=is_synthetic_fixture,
        )

    up: list[str] = []
    down: list[str] = []
    dropped: list[str] = []
    duplicates: list[str] = []
    seen: set[str] = set()

    for tok in stripped.split():
        if len(tok) < 2 or tok[0] not in ("+", "-"):
            raise MalformedResidualTokenError(
                f"Expected signed +GENE or -GENE residual token, got {tok!r}"
            )
        sign = tok[0]
        sym = tok[1:].upper()
        if not sym or any(ch.isspace() for ch in sym):
            raise MalformedResidualTokenError(f"Invalid gene symbol in token {tok!r}")
        if sym not in decoder_gene_set:
            dropped.append(sym)
            continue
        if sym in seen:
            duplicates.append(sym)
            continue
        seen.add(sym)
        if sign == "+":
            up.append(sym)
        else:
            down.append(sym)

    return ResidualPrediction(
        raw_text=raw_text,
        up_genes=tuple(up),
        down_genes=tuple(down),
        dropped_unknown_genes=tuple(dropped),
        duplicate_genes=tuple(duplicates),
        is_synthetic_fixture=is_synthetic_fixture,
    )
