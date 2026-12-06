"""Bounded, metric-driven strategy revision decisions."""

from __future__ import annotations

from typing import Mapping

from .contracts import FeedbackDecision


def evaluate_feedback(metrics: Mapping[str, float], *, revision_index: int, max_revisions: int, objective: str) -> FeedbackDecision:
    if revision_index >= max_revisions:
        return FeedbackDecision("stop", "Revision budget exhausted.", revision_index, 0)
    required = "recall_at_5" if objective == "retrieval" else "alignment_score"
    score = float(metrics.get(required, metrics.get("selection_score", 0.0)))
    threshold = 0.5
    if score >= threshold:
        return FeedbackDecision("stop", f"{required}={score:.3f} meets the minimum review threshold {threshold:.3f}.", revision_index, max_revisions - revision_index)
    return FeedbackDecision("revise", f"{required}={score:.3f} is below the minimum review threshold {threshold:.3f}.", revision_index, max_revisions - revision_index - 1, ("try the next registry-valid strategy", "retain the same held-out evaluation split"))
