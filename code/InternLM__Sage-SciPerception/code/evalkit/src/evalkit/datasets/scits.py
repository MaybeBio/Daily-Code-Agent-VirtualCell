"""SciTS suite (OpenTSLab/SciTS): shared source, answer parsing and label metrics."""

from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
from typing import Any

from evalkit.datasets.base import EvalDataset
from evalkit.datasets.base import answer_span as answer_span

NEU06_PROTOCOL = "scits-neu06-v1"
SOURCE = {"publisher": "OpenTSLab/SciTS", "revision": "6ce690e904898cc8fd9014ea2e5bebdfa749c1d2",
          "file": "meta_data.jsonl", "license": "CC-BY-NC-SA-4.0"}
NEU06_CLASSES = ("Wake", "N1", "N2", "N3", "REM")
NEU06_ROWS = 1024
# Question used by projector prompts for this task (historical training and evaluation text).
NEU06_QUESTION = ("Classify this 30-second single-channel Fpz-Cz EEG segment as Wake, N1, N2, N3 or REM. "
            "Reason briefly, then put the exact class name inside <answer></answer>.")
# SHA-256 of the sorted [eval_id, reference labels] pairs of the official NEU06 rows.
NEU06_REFERENCES_SHA256 = "1469911c6ab24dd61d1bc1dc339cccf47cf5ef804d692c79c6419437ffb967cc"
NEU06_RULES = {
    "eval_id": "'NEU06:' + meta_data id",
    "answer_span": "text after the last </think>; last <answer>...</answer> if present; outer code fence removed",
    "classes": "the five protocol classes; the source class_list is not read",
    "parse": "non-empty stripped lines; a class is predicted when a line equals its name; the answer is valid "
             "when it has at least one line and every line is a class name",
    "invalid": "validity is reported only; classes named by matching lines still count, so 'N2\\nunsure' "
               "is invalid yet predicts N2, while an answer without a matching line predicts nothing",
    "missing": "a frozen ID without a response record is scored as empty content",
    "status": "content is parsed whatever the response status; statuses are reported",
    "duplicates": "the last record of an eval_id is scored",
    "macro_f1": "mean per-class F1 over reference classes present in the scored rows; "
                "TP/FP/FN use label-set membership",
    "accuracy": "predicted label set equals the reference set",
}

PHU01_PROTOCOL = "scits-classification-text-3dp-ecg100hz-v1"
PHU01_CLASSES = ("NORM", "MI", "STTC", "CD", "HYP")
PHU01_ROWS = 2090
PHU01_REFERENCES_SHA256 = "e3afc307f9098f0d1f27497ca704c86543483690a25d106ce9008daf7b24cd23"
PHU01_RULES = {
    **NEU06_RULES,
    "eval_id": "'PHU01:' + meta_data id, or the same eval_id in the historical evaluation data",
    "parse": "one exact diagnostic class per non-empty stripped line; multiple distinct classes can be predicted",
    "invalid": "validity is reported only; exact class lines count even when another line is invalid",
    "macro_f1": "mean F1 in sorted reference class order over classes present in the scored rows; "
                "TP/FP/FN use label-set membership",
}


@dataclass(frozen=True)
class Reference:
    eval_id: str
    labels: tuple[str, ...]


def references_digest(references: Iterable[Reference]) -> str:
    pairs = sorted([ref.eval_id, list(ref.labels)] for ref in references)
    return hashlib.sha256(json.dumps(pairs, separators=(",", ":")).encode()).hexdigest()


def load_neu06(path: Path, *, verify: bool = True) -> list[Reference]:
    """Read NEU06 rows from SciTS meta_data.jsonl; verify the frozen 1,024-row test set."""
    references = []
    with Path(path).open(encoding="utf-8") as stream:
        for line in stream:
            row = json.loads(line)
            if "NEU06" not in row["task_id"]:
                continue
            result = row["gt_result"]
            references.append(Reference(f"NEU06:{row['id']}", tuple(result["gt_class"]["default"])))
    if verify and (len(references) != NEU06_ROWS or references_digest(references) != NEU06_REFERENCES_SHA256):
        raise ValueError(f"{path} is not the frozen {NEU06_PROTOCOL} test set "
                         f"({len(references)} rows, digest {references_digest(references)})")
    return references


def load_phu01(path: Path) -> list[Reference]:
    """Verify the frozen PHU01 IDs and labels from SciTS or historical evaluation data."""
    references = []
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            row = json.loads(line)
            if row.get("task_type") == "PHU01":
                references.append(Reference(row["eval_id"], tuple(row["reference"])))
            elif "PHU01" in row.get("task_id", []):
                labels = row["gt_result"]["gt_class"]["default"]
                references.append(Reference(f"PHU01:{row['id']}", tuple(labels)))
    digest = references_digest(references)
    if len(references) != PHU01_ROWS or digest != PHU01_REFERENCES_SHA256:
        raise ValueError(f"{path} is not the frozen {PHU01_PROTOCOL} test set "
                         f"({len(references)} rows, digest {digest})")
    return references


def neu06_holdout_subjects(path: Path) -> list[str]:
    """Sleep-EDF subject codes (e.g. `SC408`) of the verified frozen NEU06 test inputs; training data excludes them."""
    load_neu06(path)
    with Path(path).open(encoding="utf-8") as stream:
        rows = (json.loads(line) for line in stream)
        return sorted({Path(row["input_ts"]["path"]).name[:5] for row in rows if "NEU06" in row["task_id"]})


def parse(content: str, classes: Iterable[str]) -> tuple[frozenset[str], bool]:
    """Return the predicted label set and whether every answer line is a declared class."""
    declared = tuple(classes)
    lines = [line.strip() for line in answer_span(content).splitlines() if line.strip()]
    predicted = frozenset(label for label in declared
                          if any(line == label or line.lower() == label for line in lines))
    valid = bool(lines) and all(line in declared or line.lower() in declared for line in lines)
    return predicted, valid


@dataclass(frozen=True)
class Scored:
    eval_id: str
    reference: frozenset[str]
    prediction: frozenset[str]
    valid: bool
    status: str


def score_labels(references: Iterable[Reference], responses: Mapping[str, Mapping[str, Any]],
                 classes: Sequence[str]) -> dict[str, Any]:
    """Label-set scoring over `classes`; `responses` maps eval_id to a record with `content` and `status`."""
    scored = []
    for ref in references:
        record = responses.get(ref.eval_id)
        status = "missing" if record is None else str(record.get("status", "ok"))
        predicted, valid = parse("" if record is None else str(record.get("content") or ""), classes)
        scored.append(Scored(ref.eval_id, frozenset(ref.labels), predicted, valid, status))
    present = [label for label in classes if any(label in row.reference for row in scored)]
    per_class: dict[str, dict[str, Any]] = {}
    for label in present:
        tp = sum(label in row.reference and label in row.prediction for row in scored)
        fp = sum(label not in row.reference and label in row.prediction for row in scored)
        fn = sum(label in row.reference and label not in row.prediction for row in scored)
        denominator = 2 * tp + fp + fn
        per_class[label] = {"support": tp + fn, "tp": tp, "fp": fp, "fn": fn,
                            "f1": 2 * tp / denominator if denominator else 0.0}
    statuses = Counter(row.status for row in scored)
    correct = sum(row.prediction == row.reference for row in scored)
    metrics = {
        "rows": len(scored),
        "macro_f1": sum(item["f1"] for item in per_class.values()) / len(per_class) if per_class else 0.0,
        "accuracy": correct / len(scored) if scored else 0.0,
        "correct": correct,
        "invalid": sum(not row.valid for row in scored),
        "missing": statuses["missing"],
        "statuses": dict(sorted(statuses.items())),
        "per_class": per_class,
    }
    rows = [{"eval_id": row.eval_id,
             "reference": [label for label in classes if label in row.reference],
             "prediction": [label for label in classes if label in row.prediction],
             "valid": row.valid, "correct": row.prediction == row.reference, "status": row.status}
            for row in scored]
    return {"metrics": metrics, "rows": rows}


class ScitsNeu06(EvalDataset[Reference]):
    name = "scits-neu06"
    protocol = NEU06_PROTOCOL

    def load(self, references: Path) -> list[Reference]:
        return load_neu06(references)

    def metadata(self, references: Sequence[Reference]) -> dict[str, Any]:
        return {"source": {**SOURCE, "task_id": "NEU06"}, "classes": list(NEU06_CLASSES),
                "references_sha256": NEU06_REFERENCES_SHA256, "rules": NEU06_RULES}

    def score_items(self, references: Sequence[Reference],
                    predictions: Mapping[str, Mapping[str, Any]], *,
                    workers: int = 1) -> tuple[dict[str, Any], list[dict[str, Any]]]:
        result = score_labels(references, predictions, NEU06_CLASSES)
        return result["metrics"], result["rows"]


class ScitsPhu01(EvalDataset[Reference]):
    name = "scits-phu01"
    protocol = PHU01_PROTOCOL

    def load(self, references: Path) -> list[Reference]:
        return load_phu01(references)

    def metadata(self, references: Sequence[Reference]) -> dict[str, Any]:
        return {"source": {**SOURCE, "task_id": "PHU01"}, "classes": list(PHU01_CLASSES),
                "references_sha256": PHU01_REFERENCES_SHA256, "rules": PHU01_RULES}

    def score_items(self, references: Sequence[Reference],
                    predictions: Mapping[str, Mapping[str, Any]], *,
                    workers: int = 1) -> tuple[dict[str, Any], list[dict[str, Any]]]:
        # Preserve the legacy floating-point addition order for macro-F1.
        result = score_labels(references, predictions, sorted(PHU01_CLASSES))
        metrics = result["metrics"]
        metrics.update(n=metrics["rows"], exact_accuracy=metrics["accuracy"],
                       per_class_f1={label: row["f1"] for label, row in metrics["per_class"].items()})
        return metrics, result["rows"]
