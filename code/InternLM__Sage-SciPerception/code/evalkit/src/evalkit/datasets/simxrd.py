"""SimXRD OL test set and seven-class crystal-system scoring."""

import ast
from collections import Counter
from collections.abc import Mapping, Sequence
from contextlib import closing
from dataclasses import dataclass
import hashlib
import json
import math
from pathlib import Path
import re
import sqlite3
from typing import Any

from evalkit.datasets.base import EvalDataset, answer_span

PROTOCOL = "simxrd-ol-crystal7-text-maxbin0.1deg-v1"
LABELS = ("triclinic", "monoclinic", "orthorhombic", "tetragonal", "trigonal", "hexagonal", "cubic")
INVALID_STATUSES = frozenset({"api_error", "empty", "missing", "truncated"})


@dataclass(frozen=True, slots=True)
class Reference:
    eval_id: str
    label: str


def crystal_system(space_group: int) -> str:
    """Derive the class from the space group rather than the reversed OL tager class codes."""
    if 1 <= space_group <= 230:
        for upper, label in zip((2, 15, 74, 142, 167, 194, 230), LABELS, strict=True):
            if space_group <= upper:
                return label
    raise ValueError(f"Unknown space group: {space_group}")


def _connect(database: Path) -> sqlite3.Connection:
    return sqlite3.connect(f"{database.resolve().as_uri()}?mode=ro", uri=True)


def count_ol(database: Path) -> int:
    """Count the source rows without extracting spectrum or label data."""
    with closing(_connect(database)) as connection:
        return int(connection.execute("SELECT count(*) FROM systems").fetchone()[0])


def load_ol(database: Path, *, per_type: int | None = None) -> list[Reference]:
    """Load references in numeric row-ID order. Crystal-system classification is the sole task type."""
    if per_type is not None and per_type < 0:
        raise ValueError("per_type must be non-negative")
    query = "SELECT id, json_extract(key_value_pairs, '$.tager') FROM systems ORDER BY id"
    with closing(_connect(database)) as connection:
        rows = connection.execute(query + " LIMIT ?", (-1 if per_type is None else per_type,))
        return [Reference(f"OLtest:{row_id}", crystal_system(int(ast.literal_eval(target)[0])))
                for row_id, target in rows]


def load_jsonl(path: Path) -> list[Reference]:
    """Read an explicit OL reference set such as an archived run's data.jsonl."""
    refs: dict[int, Reference] = {}
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            if not line.strip():
                continue
            row = json.loads(line)
            eval_id, label = row["eval_id"], row["reference"]
            match = re.fullmatch(r"OLtest:([1-9][0-9]*)", str(eval_id))
            if match is None or label not in LABELS or row.get("protocol", PROTOCOL) != PROTOCOL:
                raise ValueError(f"{path}: invalid SimXRD OL reference {row!r}")
            row_id = int(match[1])
            if row_id in refs:
                raise ValueError(f"{path}: duplicate reference ID {eval_id}")
            refs[row_id] = Reference(eval_id, label)
    return [refs[row_id] for row_id in sorted(refs)]


def binned_pattern(axis_d: str, intensity: str) -> str:
    """Render the legacy 0.1-degree max-bin input from the row's d-spacings and intensities."""
    theta = [math.degrees(2 * math.asin(1.5406 / (2 * float(d)))) for d in axis_d.strip()[1:-1].split(",")]
    values = [float(value) for value in intensity.strip()[1:-1].split(",")]
    maximum = max(values)
    start = math.floor(min(theta) * 10) / 10
    bins = [math.floor((angle - start) * 10 + 1e-7) for angle in theta]
    maxima = [0.0] * (max(bins) + 1)
    for index, value in zip(bins, values, strict=True):
        maxima[index] = max(maxima[index], value / maximum * 100) if maximum else 0.0
    return "\n".join(f"{start + (index + .5) / 10:.2f} {value:.1f}" for index, value in enumerate(maxima))


def text_question(database: Path, row_id: int) -> str:
    """Build the text-only protocol question for one raw spectrum."""
    with closing(_connect(database)) as connection:
        row = connection.execute("SELECT key_value_pairs FROM systems WHERE id=?", (row_id,)).fetchone()
    record = json.loads(row[0])
    return ("Determine the crystal system from this powder X-ray diffraction pattern, "
            "Cu K-alpha radiation (wavelength 1.5406 angstrom). Output exactly one class: "
            f"{', '.join(LABELS)}. Do not include other text.\n"
            "The columns are 2theta (degrees) and relative intensity (maximum 100). "
            "Each line retains the maximum intensity in a 0.1-degree bin.\n\n"
            + binned_pattern(record["latt_dis"], record["intensity"]))


def parse(content: str) -> str | None:
    label = answer_span(content).rstrip(".").lower()
    return label if label in LABELS else None


class SimXrdOl(EvalDataset[Reference]):
    name = "simxrd-ol"
    protocol = PROTOCOL

    def load(self, references: Path, *, per_type: int | None = None) -> list[Reference]:
        if references.suffix.lower() == ".jsonl":
            if per_type is not None and per_type < 0:
                raise ValueError("per_type must be non-negative")
            return load_jsonl(references)[:per_type]
        return load_ol(references, per_type=per_type)

    def metadata(self, references: Sequence[Reference]) -> dict[str, Any]:
        labels = hashlib.sha256()
        for ref in references:
            labels.update(f"{ref.eval_id}\t{ref.label}\n".encode())
        return {"source": {"publisher": "AI4Spectro/OLtestV1", "file": "OLtest.db"},
                "classes": list(LABELS), "reference_rows": len(references), "references_sha256": labels.hexdigest()}

    def score_items(self, references: Sequence[Reference],
                    predictions: Mapping[str, Mapping[str, Any]], *,
                    workers: int = 1) -> tuple[dict[str, Any], list[dict[str, Any]]]:
        rows = []
        true_counts: Counter[str] = Counter()
        predicted_counts: Counter[str | None] = Counter()
        true_positives: Counter[str] = Counter()
        statuses: Counter[str] = Counter()
        for ref in references:
            record = predictions.get(ref.eval_id)
            status = "missing" if record is None else str(record.get("status", "ok"))
            content = "" if record is None else str(record.get("content") or "")
            label = None if status in INVALID_STATUSES else parse(content)
            correct = label == ref.label
            true_counts[ref.label] += 1
            predicted_counts[label] += 1
            statuses[status] += 1
            if correct:
                true_positives[ref.label] += 1
            rows.append({"eval_id": ref.eval_id, "reference": ref.label, "prediction": label,
                         "valid": label is not None, "correct": correct, "status": status})

        per_class: dict[str, dict[str, int | float]] = {}
        for label in LABELS:
            tp = true_positives[label]
            support, predicted = true_counts[label], predicted_counts[label]
            per_class[label] = {"support": support, "tp": tp, "fp": predicted - tp, "fn": support - tp,
                                "f1": 2 * tp / (support + predicted) if support + predicted else 0.0}

        n, hits = len(references), sum(true_positives.values())
        # Invalid outputs occupy their own prediction column in the MCC confusion matrix.
        numerator = hits * n - sum(count * predicted_counts[label] for label, count in true_counts.items())
        denominator = math.sqrt((n**2 - sum(count**2 for count in true_counts.values())) *
                                (n**2 - sum(count**2 for count in predicted_counts.values())))
        metrics = {"n": n, "accuracy": hits / n if n else None, "invalid": predicted_counts[None],
                   "macro_f1": sum(item["f1"] for item in per_class.values()) / len(LABELS),
                   "mcc": numerator / denominator if denominator else 0.0,
                   "statuses": dict(sorted(statuses.items())), "per_class": per_class}
        return metrics, rows
