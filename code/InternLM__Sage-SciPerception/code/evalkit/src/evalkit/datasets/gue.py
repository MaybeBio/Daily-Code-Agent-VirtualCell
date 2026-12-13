"""GUE reconstructed human splice-site classification."""

from collections import Counter
from collections.abc import Mapping, Sequence
import csv
from dataclasses import dataclass, field
import hashlib
import json
import math
from pathlib import Path
from typing import Any

from evalkit.datasets.base import EvalDataset, answer_span

CLASSES = (0, 1, 2)
TEST_ROWS = 4562
# SHA-256 of the ordered [eval_id, label] pairs shared by the raw CSV and archived references.
REFERENCES_SHA256 = "6ae69a3c15a656e5da407b973c84067208a926a0e7fb36fdb7622aa09d70c4b0"
RAW_QUESTION = (
    "Classify the center of this 400-base human DNA fragment as 0 (splice acceptor), "
    "1 (splice donor), or 2 (neither). The center is between bases 200 and 201, "
    'using 1-based numbering. Return exactly one JSON object: {"label": integer}.'
)


@dataclass(frozen=True)
class SpliceReference:
    eval_id: str
    label: int
    question: str
    sequence: str | None = field(default=None, compare=False, repr=False)


def load_splice_csv(path: Path) -> list[SpliceReference]:
    """Load source rows in order and render the original sequence-based questions."""
    references = []
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        if not {"sequence", "label"}.issubset(reader.fieldnames or ()):
            raise ValueError(f"{path} must contain sequence and label columns")
        for index, row in enumerate(reader):
            sequence, label = row["sequence"], row["label"]
            if sequence is None or len(sequence) != 400 or set(sequence) - {"A", "C", "G", "T"}:
                raise ValueError(f"{path}: splice:{index} requires a 400-base ACGT sequence")
            if label not in ("0", "1", "2"):
                raise ValueError(f"{path}: splice:{index} label must be 0, 1 or 2")
            wrapped = "\n".join(sequence[start:start + 60] for start in range(0, len(sequence), 60))
            references.append(SpliceReference(f"splice:{index}", int(label), f"{RAW_QUESTION}\n\n{wrapped}", sequence))
    return references


def _load_archive(path: Path, protocol: str) -> list[SpliceReference]:
    references = []
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            row = json.loads(line)
            label = row["reference"]
            if row["protocol"] != protocol or type(label) is not int or label not in CLASSES:
                raise ValueError(f"{path}: invalid {protocol} reference for {row['eval_id']}")
            references.append(SpliceReference(row["eval_id"], label, row["question"]))
    return references


def parse_splice_label(content: str) -> int | None:
    """Require a JSON object with exactly one label key and an integer class value."""
    try:
        value = json.loads(
            answer_span(content), object_pairs_hook=lambda pairs: dict(pairs) if len(pairs) == 1 else None,
        )
    except ValueError:
        return None
    label = value.get("label") if isinstance(value, dict) else None
    return int(label) if type(label) is int and label in CLASSES else None


def _classification(rows: list[dict[str, Any]]) -> dict[str, Any]:
    actual: Counter[int] = Counter(row["reference"] for row in rows)
    predicted: Counter[int | None] = Counter(row["prediction"] for row in rows)
    correct: Counter[int] = Counter(row["reference"] for row in rows if row["correct"])
    per_class = {}
    for label in CLASSES:
        tp = correct[label]
        fp, fn = predicted[label] - tp, actual[label] - tp
        denominator = 2 * tp + fp + fn
        per_class[str(label)] = {"support": actual[label], "tp": tp, "fp": fp, "fn": fn,
                                 "f1": 2 * tp / denominator if denominator else 0.0}
    n, total_correct = len(rows), correct.total()
    numerator = total_correct * n - sum(count * predicted[label] for label, count in actual.items())
    # Invalid predictions occupy their own class in the predicted marginal.
    denominator_mcc = math.sqrt((n**2 - sum(count**2 for count in actual.values())) *
                                (n**2 - sum(count**2 for count in predicted.values())))
    return {"n": n, "accuracy": total_correct / n if n else None,
            "macro_f1": sum(row["f1"] for row in per_class.values()) / len(CLASSES),
            "mcc": numerator / denominator_mcc if denominator_mcc else 0.0,
            "invalid": predicted[None], "per_class": per_class}


class GueSplice(EvalDataset[SpliceReference]):
    name = "gue-splice"
    protocol = "gue-splice-reconstructed-mcc-v1"

    def load(self, references: Path) -> list[SpliceReference]:
        rows = load_splice_csv(references) if references.suffix == ".csv" else _load_archive(references, self.protocol)
        pairs = [[row.eval_id, row.label] for row in rows]
        digest = hashlib.sha256(json.dumps(pairs, separators=(",", ":")).encode()).hexdigest()
        if len(rows) != TEST_ROWS or digest != REFERENCES_SHA256:
            raise ValueError(f"{references} is not the frozen {self.protocol} test set "
                             f"({len(rows)} rows, digest {digest})")
        return rows

    def metadata(self, references: Sequence[SpliceReference]) -> dict[str, Any]:
        return {"source": {"publisher": "MAGICS-LAB/DNABERT_2 GUE", "file": "splice/reconstructed/test.csv"},
                "references_sha256": REFERENCES_SHA256, "classes": list(CLASSES),
                "rules": {
                    "parse": 'strip reasoning, answer tags and outer fences, then require {"label": 0|1|2}',
                    "invalid": "missing or unparseable content counts as incorrect and occupies a separate MCC class",
                    "macro_f1": "mean F1 over classes 0, 1 and 2",
                    "mcc": "multiclass Matthews correlation coefficient, zero for a degenerate denominator",
                }}

    def score_items(self, references: Sequence[SpliceReference],
                    predictions: Mapping[str, Mapping[str, Any]], *,
                    workers: int = 1) -> tuple[dict[str, Any], list[dict[str, Any]]]:
        rows = []
        for ref in references:
            record = predictions.get(ref.eval_id)
            status = "missing" if record is None else record.get("status", "ok")
            content = None if record is None else record.get("content")
            prediction = parse_splice_label(content) if isinstance(content, str) else None
            rows.append({"eval_id": ref.eval_id, "reference": ref.label, "prediction": prediction,
                         "status": status, "valid": prediction is not None, "correct": prediction == ref.label})
        return _classification(rows), rows
