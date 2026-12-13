"""The five arms.

Stage 1 is frozen in every arm that runs it. Nothing in this module fine-tunes the language
model; the only thing ever trained is the small Stage 2 decoder in Arm C.

The two prior-only arms matter more than their size suggests. If you report only A, B and C,
the first question a reader asks is whether the model was contributing anything at all — and
A0 and B0 answer it for the cost of a CPU afternoon.
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum

__all__ = ["Prior", "Arm", "ARMS", "CONTRASTS"]


class Prior(str, Enum):
    WESTERN = "western"   # the shipped mean_delta_global.json
    AFRICAN = "african"   # recomputed inside each fold from training donors only


@dataclass(frozen=True)
class Arm:
    key: str
    runs_stage1: bool
    prior: Prior
    retrains_decoder: bool
    purpose: str

    @property
    def needs_gpu(self) -> bool:
        return self.runs_stage1


ARMS: dict[str, Arm] = {
    "A": Arm("A", True, Prior.WESTERN, False, "the published setting"),
    "A0": Arm("A0", False, Prior.WESTERN, False, "no GPU — the bar to beat"),
    "B": Arm("B", True, Prior.AFRICAN, False, "isolates prior mismatch"),
    "B0": Arm("B0", False, Prior.AFRICAN, False, "no GPU — recalibrated bar"),
    "C": Arm("C", True, Prior.AFRICAN, True, "full Stage 2 adaptation"),
}

# (name, arm_a, arm_b, hypothesis, question) — a - b is the contrast reported.
CONTRASTS: tuple[tuple[str, str, str, str, str], ...] = (
    ("model_vs_prior", "A", "A0", "H1", "Does Stage 1 add signal over its own prior?"),
    ("prior_mismatch", "B", "A", "H2", "How much error is pure prior mismatch?"),
    ("decoder_gain", "C", "B", "H3", "Does retraining the decoder add anything beyond the prior?"),
)
