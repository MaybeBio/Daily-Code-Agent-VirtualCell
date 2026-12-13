"""BEACON NoncodingRNAFamily with the Biology-Instructions answer protocol."""

from collections import Counter
from collections.abc import Mapping, Sequence
import csv
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
from typing import Any

from evalkit.datasets.base import EvalDataset, answer_span

NCRNA_TASK = "NoncodingRNAFamily"
NCRNA_PROTOCOL = "beacon-rna-bioinstructions-v1"
# BEACON integer-label order, historically matched to nRC FASTA records by exact sequence.
NCRNA_CLASSES = ("5S_rRNA", "5_8S_rRNA", "tRNA", "ribozyme", "CD-box", "Intron_gpI", "Intron_gpII",
                 "HACA-box", "riboswitch", "miRNA", "IRES", "leader", "scaRNA")
NCRNA_ROWS = 2600
NCRNA_REFERENCES_SHA256 = "037904874a0f48fca388532b786fdd3eccf2a4ba6fb95015b2bc9fd3d165cdef"
NCRNA_QUESTION = (
    "Classify this non-coding RNA sequence into its Rfam family. Return one of the 13 RNA "
    "class names: '5S_rRNA', '5_8S_rRNA', 'tRNA', 'ribozyme', 'CD-box', 'miRNA', "
    "'Intron_gpI', 'Intron_gpII', 'HACA-box', 'riboswitch', 'IRES', 'leader', or "
    "'scaRNA'. For example: riboswitch. Write your final answer inside <answer></answer>."
)
_ANSWER_CLASSES = tuple(sorted(NCRNA_CLASSES, key=len, reverse=True))


@dataclass(frozen=True)
class Reference:
    eval_id: str
    label: str
    sequence: str | None = None


def references_digest(references: Sequence[Reference]) -> str:
    pairs = sorted((ref.eval_id, ref.label) for ref in references)
    return hashlib.sha256(json.dumps(pairs, separators=(",", ":")).encode()).hexdigest()


def _csv_references(path: Path) -> list[Reference]:
    references = []
    with path.open(encoding="utf-8", newline="") as stream:
        for index, row in enumerate(csv.DictReader(stream)):
            sequence = row.get("seq") or row.get("sequence")
            label = int(row["label"])
            if not sequence or not 0 <= label < len(NCRNA_CLASSES):
                raise ValueError(f"{path}: invalid sequence or family index for {NCRNA_TASK}:{index}")
            references.append(Reference(f"{NCRNA_TASK}:{index}", NCRNA_CLASSES[label], sequence))
    return references


def _archived_references(path: Path) -> list[Reference]:
    references = []
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            if not line.strip():
                continue
            row = json.loads(line)
            if row["task_type"] != NCRNA_TASK:
                continue
            if row["protocol"] != NCRNA_PROTOCOL or row["reference"] not in NCRNA_CLASSES:
                raise ValueError(f"{path}: invalid protocol or family for {row['eval_id']}")
            references.append(Reference(row["eval_id"], row["reference"]))
    return references


def load_ncrna(path: Path, *, verify: bool = True) -> list[Reference]:
    """Read raw BEACON CSV or archived evaluation JSONL and verify frozen IDs and labels."""
    if path.suffix == ".csv":
        references = _csv_references(path)
    elif path.suffix == ".jsonl":
        references = _archived_references(path)
    else:
        raise ValueError(f"{path}: expected a BEACON .csv or archived .jsonl")
    if verify:
        digest = references_digest(references)
        if len(references) != NCRNA_ROWS or digest != NCRNA_REFERENCES_SHA256:
            raise ValueError(f"{path} is not the frozen {NCRNA_TASK} test set "
                             f"({len(references)} rows, digest {digest})")
    return references


def parse(content: str) -> str | None:
    """Use the historical case-sensitive substring match, preferring longer family names."""
    answer = answer_span(content)
    return next((family for family in _ANSWER_CLASSES if family in answer), None)


class BeaconNcRna(EvalDataset[Reference]):
    name = "beacon-ncrna"
    protocol = NCRNA_PROTOCOL

    def load(self, references: Path) -> list[Reference]:
        return load_ncrna(references)

    def metadata(self, references: Sequence[Reference]) -> dict[str, Any]:
        return {
            "source": {"publisher": "BEACON", "file": f"{NCRNA_TASK}/test.csv", "task_id": NCRNA_TASK},
            "classes": list(NCRNA_CLASSES),
            "references_sha256": NCRNA_REFERENCES_SHA256,
            "rules": {"parse": "case-sensitive longest family-name substring in the final answer span",
                      "status": "only ok replies are parsed",
                      "accuracy": "exact label match over all scored references, including invalid replies"},
        }

    def score_items(self, references: Sequence[Reference],
                    predictions: Mapping[str, Mapping[str, Any]], *,
                    workers: int = 1) -> tuple[dict[str, Any], list[dict[str, Any]]]:
        rows: list[dict[str, Any]] = []
        statuses: Counter[str] = Counter()
        correct = invalid = 0
        for ref in references:
            record = predictions.get(ref.eval_id)
            status = str(record.get("status", "ok")) if record is not None else "missing"
            prediction = parse(str(record.get("content") or "")) if record is not None and status == "ok" else None
            valid = prediction is not None
            hit = prediction == ref.label
            statuses[status] += 1
            correct += hit
            invalid += not valid
            rows.append({"eval_id": ref.eval_id, "reference": ref.label, "prediction": prediction,
                         "valid": valid, "correct": hit, "status": status})
        n = len(rows)
        accuracy = correct / n if n else None
        return {"metric": "Acc", "score": accuracy, "exact": accuracy, "invalid": invalid, "n": n,
                "statuses": dict(sorted(statuses.items()))}, rows
