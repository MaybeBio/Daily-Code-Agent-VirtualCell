"""LLM4Mat-Bench JARVIS-DFT formation energy per atom in eV/atom."""

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
import hashlib
import json
import math
from pathlib import Path
from typing import Any

from evalkit.datasets.base import EvalDataset, answer_span

FORMATION_ENERGY = "formation_energy_peratom"
QUESTION = (
    "Predict the formation energy per atom of this crystal, in eV/atom, using the JARVIS-DFT optB88-vdW "
    "convention. Reason briefly and return <answer>numeric_value</answer>."
)


@dataclass(frozen=True)
class FormationEnergy:
    eval_id: str
    value: float


def parse_energy(content: str) -> float | None:
    """Read a finite JSON number, numeric string, or a JSON object with a numeric value."""
    try:
        decoded = json.loads(answer_span(content))
        if isinstance(decoded, dict):
            decoded = decoded.get("value")
        if isinstance(decoded, bool):
            return None
        value = float(decoded)
    except (ValueError, TypeError, OverflowError):
        return None
    return value if math.isfinite(value) else None


def regression(n: int, pairs: Sequence[tuple[float, float]]) -> dict[str, Any]:
    """Compute the historical metrics on rows with finite predictions, in reference-file order."""
    scored = len(pairs)
    if not scored:
        return {"n": n, "scored": 0, "coverage": 0.0, "mae": None, "r2": None, "mad_mae": None}
    mean = sum(target for target, _ in pairs) / scored
    mae = sum(abs(target - prediction) for target, prediction in pairs) / scored
    total = sum((target - mean)**2 for target, _ in pairs)
    squared_error = sum((target - prediction)**2 for target, prediction in pairs)
    mad = sum(abs(target - mean) for target, _ in pairs) / scored
    return {"n": n, "scored": scored, "coverage": scored / n, "mae": mae,
            "r2": 1 - squared_error / total if total else None, "mad_mae": mad / mae if mae else None}


class Llm4MatJarvis(EvalDataset[FormationEnergy]):
    name = "llm4mat-jarvis"
    protocol = "llm4mat-jarvis-formation-energy-cif-v1"

    def load(self, references: Path) -> list[FormationEnergy]:
        """Load the reference JSONL in its original order, including older `main` exports."""
        frozen = []
        seen: set[str] = set()
        with references.open(encoding="utf-8") as stream:
            for line in stream:
                if not line.strip():
                    continue
                row = json.loads(line)
                eval_id, target = row["eval_id"], row["reference"]
                if not isinstance(eval_id, str) or not eval_id or eval_id in seen:
                    raise ValueError(f"invalid or duplicate JARVIS eval_id: {eval_id!r}")
                if row.get("task_type") not in (None, "main", FORMATION_ENERGY):
                    raise ValueError(f"{eval_id}: expected {FORMATION_ENERGY} reference")
                if not isinstance(target, (float, int)) or isinstance(target, bool) or not math.isfinite(target):
                    raise ValueError(f"{eval_id}: expected finite formation energy, got {target!r}")
                frozen.append(FormationEnergy(eval_id, float(target)))
                seen.add(eval_id)
        return frozen

    def metadata(self, references: Sequence[FormationEnergy]) -> dict[str, Any]:
        pairs = [(ref.eval_id, ref.value) for ref in references]
        digest = hashlib.sha256(json.dumps(pairs, separators=(",", ":")).encode()).hexdigest()
        return {
            "source": {"publisher": "vertaix/LLM4Mat-Bench", "split": "JARVIS-DFT test", "file": "test.csv"},
            "references_sha256": digest,
            "reference_rows": len(references),
            "units": "eV/atom",
            "property": FORMATION_ENERGY,
            "encoder_pretraining_target": True,
            "primary_metric": "mae",
            "missing_prediction_policy": "metrics on finite predictions; coverage is reported",
        }

    def score_items(
        self, references: Sequence[FormationEnergy], predictions: Mapping[str, Mapping[str, Any]], *, workers: int = 1,
    ) -> tuple[dict[str, Any], list[dict[str, Any]]]:
        pairs = []
        rows = []
        for ref in references:
            record = predictions.get(ref.eval_id)
            value = parse_energy(str(record.get("content") or "")) if record is not None else None
            if value is not None:
                pairs.append((ref.value, value))
            rows.append({"eval_id": ref.eval_id, "reference": ref.value, "prediction": value,
                         "status": "missing" if record is None else record.get("status", "ok")})
        return regression(len(references), pairs), rows
