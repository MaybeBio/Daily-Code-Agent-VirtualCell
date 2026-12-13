"""Small contract every evaluation dataset implements; one module per upstream dataset or benchmark suite,
with each task in it registered by its own ID and protocol version.

A dataset owns its reference structure, source checks, task text, answer parsing and metrics. The base
class only fixes the identity, the protocol version and the load and score entry points, and aligns
predictions to references by `eval_id`.
"""

from abc import ABC, abstractmethod
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
import re
from typing import Any, Protocol


class Reference(Protocol):
    @property
    def eval_id(self) -> str: ...


@dataclass(frozen=True)
class DatasetScore:
    """Protocol metadata, metrics, per-item rows and the frozen ID set of one scored run."""

    protocol: dict[str, Any]
    metrics: dict[str, Any]
    rows: list[dict[str, Any]]
    expected_ids: frozenset[str]


class EvalDataset[R: Reference](ABC):
    name: str
    protocol: str

    @abstractmethod
    def load(self, references: Path) -> list[R]:
        """Read and verify the frozen references from an explicit path."""

    @abstractmethod
    def metadata(self, references: Sequence[R]) -> dict[str, Any]:
        """Source, frozen-set fingerprint and rules recorded with every score."""

    @abstractmethod
    def score_items(self, references: Sequence[R],
                    predictions: Mapping[str, Mapping[str, Any]], *,
                    workers: int = 1) -> tuple[dict[str, Any], list[dict[str, Any]]]:
        """Parse aligned predictions and return (metrics, per-item rows); absent IDs are missing."""

    def score(self, references: Path, predictions: Mapping[str, Mapping[str, Any]], *,
              only_responded: bool = False, workers: int = 1) -> DatasetScore:
        if workers < 1:
            raise ValueError("scoring workers must be positive")
        frozen = self.load(references)
        metrics, rows = self.score_items(align(frozen, predictions, only_responded), predictions, workers=workers)
        return DatasetScore({"dataset": self.name, "protocol": self.protocol, **self.metadata(frozen)},
                            metrics, rows, frozenset(ref.eval_id for ref in frozen))


def align[R: Reference](references: Sequence[R], predictions: Mapping[str, Any], only_responded: bool) -> list[R]:
    """Keep frozen order; with `only_responded`, keep only IDs that have a prediction record."""
    return [ref for ref in references if ref.eval_id in predictions] if only_responded else list(references)


def answer_span(content: str) -> str:
    """Read the final answer after reasoning, unwrapping answer tags and a Markdown fence."""
    body = content.rsplit("</think>", 1)[-1].strip()
    tagged = re.findall(r"<answer>(.*?)</answer>", body, re.S | re.I)
    if tagged:
        body = tagged[-1].strip()
    if body.startswith("```") and body.endswith("```"):
        body = "\n".join(body.splitlines()[1:-1]).strip()
    return body
