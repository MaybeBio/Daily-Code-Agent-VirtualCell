"""Prompt construction.

READ THIS BEFORE EDITING.

Malformed prompts are the single documented cause of wrong results with this model. Four of the
retractions in the independent re-measurement of CellGemma traced to prompts not wrapped as the
model card requires. The model is non-conversational: it expects the exact training template, and
it will happily generate plausible-looking output from a malformed prompt rather than failing.

Everything below is copied from the model card's "Getting Started" and "Best Practices" sections
(google/cellgemma-e4b, revision pinned in `config.MODEL_REVISION`). Do not paraphrase it, reflow
its whitespace or "tidy" it. `scripts/00_verify_reproduction.py` checks this module against an
independent copy of the card's reference code on the card's own control cells.

Documented structure, in order, sections separated by a blank line:
    <preamble>
    <perturbation description>
    Source: <top-1000 genes of the control cell with expression > 0, highest first>
    Mean Global prediction: <top-1000 genes of max(0, control + mean_delta), highest first>
    Target:
and the whole thing wrapped in the Gemma 4 turn format, tokenised with add_special_tokens=False.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

import numpy as np

__all__ = [
    "PREAMBLE",
    "SOURCE_HEADER",
    "MEAN_GLOBAL_HEADER",
    "TARGET_HEADER",
    "Prompt",
    "top_genes",
    "mean_shift_baseline",
    "build_prompt",
    "wrap_turn",
    "validate_prompt",
]

# Verbatim from the model card. The card concatenates these string literals, so there is a
# single space at each join and no trailing newline.
PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)

SOURCE_HEADER = "Source:"
MEAN_GLOBAL_HEADER = "Mean Global prediction:"
TARGET_HEADER = "Target:"

# Gemma 4 turn format from the card's `generate`. `<bos>` is written explicitly, so tokenise
# with add_special_tokens=False or it is added twice.
TURN_TEMPLATE = "<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n"


@dataclass(frozen=True)
class Prompt:
    text: str
    n_source_genes: int
    n_mean_global_genes: int
    perturbation: str

    def __str__(self) -> str:
        return self.text


def top_genes(values: np.ndarray, genes: Sequence[str], k: int = 1000) -> list[str]:
    """Top-k genes with value > 0, highest first. Mirrors the card's `top_genes`.

    Ties are broken exactly as the card does — `np.argsort(v)[::-1]` — so that our prompts are
    byte-identical to the reference, not merely equivalent. Do not swap in a stable sort.
    """
    values = np.asarray(values)
    genes = list(genes)
    if values.shape[0] != len(genes):
        raise ValueError(f"{values.shape[0]} values vs {len(genes)} gene names")
    ranked = [genes[i] for i in np.argsort(values)[::-1] if values[i] > 0]
    return ranked[:k]


def mean_shift_baseline(
    control: np.ndarray, genes: Sequence[str], mean_deltas: dict[str, float]
) -> np.ndarray:
    """`max(0, control + mean_delta)` aligned to `genes`. Mirrors the card's `load_control_cell`.

    This is what the `Mean Global prediction:` line ranks, and what the decoder treats as the
    baseline. Swapping the Western `mean_deltas` for a fold-isolated African one is exactly
    what distinguishes Arm B from Arm A.

    Gene symbols are upper-cased on both sides, as in the card. A gene in `genes` with no entry
    in `mean_deltas` raises KeyError — as the card's code does — rather than silently
    defaulting to zero shift.
    """
    control = np.asarray(control, dtype=np.float32)
    upper = {k.upper(): float(v) for k, v in mean_deltas.items()}
    mean_vec = np.array([upper[g.upper()] for g in genes], dtype=np.float32)
    return np.maximum(0.0, control + mean_vec)


def build_prompt(
    *,
    perturbation: str,
    source_genes: Sequence[str],
    mean_global_genes: Sequence[str],
) -> Prompt:
    """Assemble one prompt (before turn-wrapping). Mirrors the card's `build_prompt`.

    `source_genes` is `top_genes(control, genes)`; `mean_global_genes` is
    `top_genes(mean_shift_baseline(control, genes, mean_deltas), genes)`, using the mean deltas
    that belong to the decoder you will use. Mixing a prior from one decoder with another
    decoder is a silent error; `decoder.load_decoder` returns them together for that reason.
    """
    if not source_genes:
        raise ValueError("empty source cell sentence")
    if not mean_global_genes:
        raise ValueError("empty mean-global gene list")
    if not perturbation.strip():
        raise ValueError("empty perturbation description")

    text = (
        f"{PREAMBLE}\n\n{perturbation}\n\n"
        f"{SOURCE_HEADER} {' '.join(source_genes)}\n\n"
        f"{MEAN_GLOBAL_HEADER} {' '.join(mean_global_genes)}\n"
        f"{TARGET_HEADER} "
    )
    return Prompt(
        text=text,
        n_source_genes=len(source_genes),
        n_mean_global_genes=len(mean_global_genes),
        perturbation=perturbation,
    )


def wrap_turn(prompt: Prompt | str) -> str:
    """Wrap a prompt in the Gemma 4 turn format. Tokenise the result with add_special_tokens=False."""
    text = prompt.text if isinstance(prompt, Prompt) else prompt
    return TURN_TEMPLATE.format(prompt=text)


def validate_prompt(prompt: Prompt | str) -> None:
    """Cheap structural checks on an unwrapped prompt. Raises ValueError on anything malformed.

    Call this on every prompt before generation and count the failures. The preregistration
    excludes runs whose prompt does not validate, and requires reporting how many there were.

    This cannot tell you the template is correct — only `00_verify_reproduction.py` can do that.
    """
    text = prompt.text if isinstance(prompt, Prompt) else prompt
    problems = []
    if text.startswith("<bos>") or "<|turn>" in text:
        problems.append("already turn-wrapped; validate before wrap_turn")
    if not text.startswith(PREAMBLE + "\n\n"):
        problems.append("does not begin with the preamble and a blank line")
    if "<|think|>" in text:
        problems.append("contains a thinking token, which the card forbids")

    markers = [
        ("\n\n" + SOURCE_HEADER + " ", SOURCE_HEADER),
        ("\n\n" + MEAN_GLOBAL_HEADER + " ", MEAN_GLOBAL_HEADER),
        ("\n" + TARGET_HEADER + " ", TARGET_HEADER),
    ]
    positions = []
    for needle, label in markers:
        n = text.count(needle)
        if n != 1:
            problems.append(f"{label!r} appears {n} times as a section header, expected 1")
        positions.append(text.find(needle))
    if all(p >= 0 for p in positions) and positions != sorted(positions):
        problems.append("sections out of order")
    if not text.endswith(TARGET_HEADER + " "):
        problems.append(f"does not end with {TARGET_HEADER!r} followed by one space")

    if problems:
        raise ValueError("malformed prompt: " + "; ".join(problems))
