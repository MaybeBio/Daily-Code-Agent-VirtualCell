"""Evaluation protocol for residue-level PPI labels on the frozen MPBind BA1 reconstruction."""

from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
import hashlib
import json
import math
from pathlib import Path
from typing import Any

from evalkit.datasets.base import EvalDataset, answer_span

PROTOCOL = "mpbind-ppi-reconstructed-ba1-sequence-sites-v1"
SOURCE_REVISION = "741a5e4461700d41bfc341edfaf5807e9ee30861"
LABELS_FILE = "ppi-test.jsonl"
FROZEN_ROWS = 30_003
LABELS_SHA256 = "9bb58cf8c6a7fff7939b67c547f632513cad7e4b99015852ea49b5815f75521f"
AMINO_ACIDS = frozenset("ARNDCQEGHILKMFPSTWYV")
INVALID_STATUSES = frozenset({"api_error", "empty", "truncated"})
MCC_EPSILON = 1e-10


@dataclass(frozen=True)
class Reference:
    eval_id: str
    sequence: str
    sites: tuple[int, ...]

    @property
    def length(self) -> int:
        return len(self.sequence)


@dataclass(frozen=True)
class Window:
    eval_id: str
    parent_id: str
    length: int
    core: tuple[int, int]
    sites: tuple[int, ...]


def _valid_sites(values: Any, left: int, right: int) -> bool:
    return isinstance(values, list) and all(type(i) is int and left <= i <= right for i in values)


def load_mpbind(path: Path, *, per_type: int | None = None, verify: bool = True) -> list[Reference]:
    """Verify the full frozen label file, then select the ordered prefix of the sole task type."""
    if per_type is not None and per_type < 1:
        raise ValueError("MPBind per_type must be positive")
    labels = path / LABELS_FILE if path.is_dir() else path
    content = labels.read_bytes()
    if verify:
        manifest = json.loads(labels.with_name("mpbind-frozen.json").read_text(encoding="utf-8"))
        expected = {"protocol": PROTOCOL, "labels_file": LABELS_FILE, "rows": FROZEN_ROWS,
                    "sha256": LABELS_SHA256}
        if any(manifest.get(key) != value for key, value in expected.items()):
            raise ValueError("MPBind manifest does not match the frozen BA1 protocol")
        if hashlib.sha256(content).hexdigest() != LABELS_SHA256:
            raise ValueError("MPBind frozen labels checksum mismatch")

    references = []
    seen: set[str] = set()
    for line in content.splitlines():
        row = json.loads(line)
        eval_id, sequence, sites = row["id"], row["sequence"], row["positive_residues"]
        if eval_id in seen:
            raise ValueError(f"Duplicate MPBind evaluation ID {eval_id}")
        if (not sequence or not AMINO_ACIDS.issuperset(sequence)
                or not _valid_sites(sites, 1, len(sequence)) or len(sites) != len(set(sites))):
            raise ValueError(f"Invalid MPBind sequence or reference sites for {eval_id}")
        seen.add(eval_id)
        references.append(Reference(eval_id, sequence, tuple(sites)))
    if verify and len(references) != FROZEN_ROWS:
        raise ValueError("MPBind frozen labels row count mismatch")
    return references[:per_type]


def sequence_question(sequence: str) -> str:
    return (
        "Predict which residues of this protein form a protein-protein interaction interface. "
        "A positive residue has an atom within 5 angstrom of another protein in the biological assembly. "
        f"The sequence has {len(sequence)} residues. Number positions from 1 to {len(sequence)} "
        "in exactly the provided sequence, including every residue. Return only "
        "<answer>[position1, position2, ...]</answer>, with [] if no sites are predicted.\n\n"
        + "\n".join(sequence[i:i + 60] for i in range(0, len(sequence), 60))
    )


def references_digest(references: Iterable[Reference]) -> str:
    """Historical data fingerprint over the loaded documents in their original order."""
    docs = [
        {"benchmark": "mpbind", "protocol": PROTOCOL, "eval_id": ref.eval_id, "task_type": "ppi_sites",
         "question": sequence_question(ref.sequence), "length": ref.length, "reference": list(ref.sites)}
        for ref in references
    ]
    return hashlib.sha256(json.dumps(docs, sort_keys=True, ensure_ascii=False).encode()).hexdigest()


def load_windows(path: Path) -> list[Window]:
    """Read saved window documents with absolute, inclusive core bounds and core-local gold sites."""
    windows = []
    seen: set[str] = set()
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            row = json.loads(line)
            eval_id, length, sites = row["eval_id"], row["length"], row["reference"]
            left, right = row["core"]
            if (row["protocol"] != PROTOCOL or eval_id in seen
                    or any(type(i) is not int for i in (left, right, length))
                    or not 1 <= left <= right <= length or not _valid_sites(sites, left, right)
                    or len(sites) != len(set(sites))):
                raise ValueError(f"Invalid or duplicate MPBind window {eval_id}")
            seen.add(eval_id)
            windows.append(Window(eval_id, row["parent_id"], length, (left, right), tuple(sites)))
    return windows


def parse_sites(content: str, length: int) -> set[int] | None:
    try:
        values = json.loads(answer_span(content))
    except ValueError:
        return None
    if isinstance(values, dict):
        values = values.get("residues")
    return set(values) if _valid_sites(values, 1, length) else None


def _prediction(
    record: Mapping[str, Any] | None, length: int, invalid_statuses: frozenset[str]
) -> tuple[str, set[int] | None]:
    if record is None:
        return "missing", None
    status = str(record.get("status", "ok"))
    if status not in {"ok", "truncated"} or status in invalid_statuses:
        return status, None
    return status, parse_sites(str(record.get("content") or ""), length)


def _usage(record: Mapping[str, Any]) -> dict[str, int]:
    raw = record.get("raw") or {}
    usage = raw.get("usage") or record.get("usage") or {}
    return {key: value for key, value in usage.items() if type(value) is int}


def _merge_chain(
    group: Sequence[Window], predictions: Mapping[str, Mapping[str, Any]], invalid_statuses: frozenset[str],
) -> dict[str, Any]:
    parent_id, length = group[0].parent_id, group[0].length
    reference: set[int] = set()
    prediction: set[int] = set()
    usage: Counter[str] = Counter()
    cursor = 1
    status = "ok"
    for window in sorted(group, key=lambda item: item.core):
        left, right = window.core
        if window.length != length or left != cursor:
            raise ValueError(f"MPBind window cores do not partition {parent_id}")
        cursor = right + 1
        reference.update(window.sites)
        record = predictions.get(window.eval_id)
        window_status, sites = _prediction(record, length, invalid_statuses)
        if sites is None:
            if window_status in {"api_error", "missing"}:
                status = window_status
            elif status in {"ok", "truncated"}:
                status = "invalid_window"
        else:
            prediction.update(site for site in sites if left <= site <= right)
            if window_status == "truncated" and status == "ok":
                status = "truncated"
        usage.update(_usage(record or {}))
    if cursor != length + 1:
        raise ValueError(f"MPBind window cores do not partition {parent_id}")
    valid = status in {"ok", "truncated"}
    return {
        "eval_id": parent_id, "length": length, "reference": sorted(reference), "status": status,
        "content": f"<answer>{json.dumps(sorted(prediction))}</answer>" if valid else "",
        "raw": {"usage": dict(usage)},
    }


def merge_window_sites(
    windows: Iterable[Window], predictions: Mapping[str, Mapping[str, Any]], *,
    invalid_statuses: frozenset[str] = INVALID_STATUSES,
) -> dict[str, dict[str, Any]]:
    """Build chain response records, clipping context and invalidating a chain with any failed window."""
    grouped: dict[str, list[Window]] = defaultdict(list)
    for window in windows:
        grouped[window.parent_id].append(window)
    return {parent_id: _merge_chain(group, predictions, invalid_statuses) for parent_id, group in grouped.items()}


def _f1(tp: int, fp: int, fn: int) -> float:
    denominator = 2 * tp + fp + fn
    return 2 * tp / denominator if denominator else 0.0


def _mcc(tp: int, fp: int, fn: int, tn: int, *, epsilon: float = 0.0) -> float:
    denominator = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn)) + epsilon
    return (tp * tn - fp * fn) / denominator if denominator else 0.0


class MpbindBa1(EvalDataset[Reference]):
    name = "mpbind-ba1"
    protocol = PROTOCOL

    def load(self, references: Path, *, per_type: int | None = None) -> list[Reference]:
        return load_mpbind(references, per_type=per_type)

    def metadata(self, references: Sequence[Reference]) -> dict[str, Any]:
        return {
            "source": {"publisher": "jianlin-cheng/MPBind", "revision": SOURCE_REVISION,
                       "file": LABELS_FILE, "labels_sha256": LABELS_SHA256},
            "primary_metric": "protein_mean_f1",
            "rules": {
                "positions": "absolute 1-based sequence positions",
                "invalid": "missing, rejected status or unparseable answer predicts an empty site set",
                "invalid_statuses": sorted(INVALID_STATUSES),
                "protein_mean_f1": "averages chains with both positive and negative gold residues",
                "protein_mean_mcc": "averages every chain with epsilon added to each MCC denominator",
                "mcc_epsilon": MCC_EPSILON,
            },
        }

    def score_items(
        self, references: Sequence[Reference], predictions: Mapping[str, Mapping[str, Any]], *, workers: int = 1
    ) -> tuple[dict[str, Any], list[dict[str, Any]]]:
        rows: list[dict[str, Any]] = []
        f1_values: list[float] = []
        mcc_values: list[float] = []
        statuses: Counter[str] = Counter()
        totals: Counter[str] = Counter()
        for ref in references:
            status, parsed = _prediction(predictions.get(ref.eval_id), ref.length, INVALID_STATUSES)
            sites, truth = parsed or set(), set(ref.sites)
            tp, fp, fn = len(sites & truth), len(sites - truth), len(truth - sites)
            tn = ref.length - tp - fp - fn
            counts = {"tp": tp, "fp": fp, "fn": fn, "tn": tn}
            totals.update(counts)
            f1 = _f1(tp, fp, fn) if truth and len(truth) < ref.length else None
            if f1 is not None:
                f1_values.append(f1)
            mcc = _mcc(**counts, epsilon=MCC_EPSILON)
            mcc_values.append(mcc)
            statuses[status] += 1
            rows.append({"eval_id": ref.eval_id, "reference": sorted(truth), "prediction": sorted(sites),
                         "length": ref.length, "valid": parsed is not None, "status": status,
                         **counts, "f1": f1, "mcc": mcc})
        counts = {key: totals[key] for key in ("tp", "fp", "fn", "tn")}
        pooled_f1 = _f1(counts["tp"], counts["fp"], counts["fn"])
        pooled_mcc = _mcc(**counts)
        n = len(rows)
        metrics = {
            "n": n, "residues": sum(counts.values()), "invalid": sum(not row["valid"] for row in rows),
            **counts, "f1": pooled_f1, "mcc": pooled_mcc, "pooled_f1": pooled_f1, "pooled_mcc": pooled_mcc,
            "protein_mean_f1": sum(f1_values) / len(f1_values) if f1_values else None,
            "protein_mean_f1_n": len(f1_values), "protein_mean_f1_undefined": n - len(f1_values),
            "protein_mean_mcc": sum(mcc_values) / n if n else None, "protein_mean_mcc_n": n,
            "statuses": dict(sorted(statuses.items())),
        }
        return metrics, rows
