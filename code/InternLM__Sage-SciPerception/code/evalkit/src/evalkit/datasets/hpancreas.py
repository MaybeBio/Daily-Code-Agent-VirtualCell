"""Cell type annotation on the official scGPT hPancreas query split."""

from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
import hashlib
from importlib import import_module
import json
from pathlib import Path
from typing import Any

from evalkit.datasets.base import EvalDataset, answer_span

CLASSES = ("acinar", "alpha", "beta", "delta", "ductal", "endothelial", "epsilon", "mast", "MHC class II", "PP", "PSC")
TEST_ROWS = 4218
REFERENCES_SHA256 = "d637cc52512ccd5476031683741e0623715dd25b4abb0c366b2a2c28f0aa6d2b"
_LABELS = {label.casefold(): label for label in CLASSES}


@dataclass(frozen=True)
class CellReference:
    eval_id: str
    label: str


def load_hpancreas(path: Path) -> list[CellReference]:
    """Read only the AnnData observation IDs and labels, then verify the ordered query split."""
    try:
        h5py = import_module("h5py")
    except ModuleNotFoundError as exc:
        if exc.name != "h5py":
            raise
        raise RuntimeError("hPancreas requires h5py. Run scip-eval with uv run --with h5py.") from exc
    with h5py.File(path, "r") as source:
        try:
            obs = source["obs"]
            cell_ids = obs[obs.attrs["_index"]].asstr()[:]
            categories = obs["Celltype/categories"].asstr()[:]
            codes = obs["Celltype/codes"][:]
        except KeyError as exc:
            raise ValueError(f"{path}: expected hPancreas obs metadata and categorical Celltype labels") from exc
    if len(cell_ids) != TEST_ROWS or len(codes) != TEST_ROWS or codes.min() < 0 or codes.max() >= len(categories):
        raise ValueError(f"{path}: expected {TEST_ROWS} labeled hPancreas query cells")
    pairs = [(f"hpancreas:{cell_id}", categories[code]) for cell_id, code in zip(cell_ids, codes, strict=True)]
    digest = hashlib.sha256(json.dumps(pairs, separators=(",", ":")).encode()).hexdigest()
    if digest != REFERENCES_SHA256:
        raise ValueError(f"{path} is not the frozen hPancreas query split (digest {digest})")
    return [CellReference(eval_id, label) for eval_id, label in pairs]


class HPancreas(EvalDataset[CellReference]):
    name = "hpancreas"
    protocol = "scgpt-hpancreas-v1"

    def load(self, references: Path) -> list[CellReference]:
        return load_hpancreas(references)

    def metadata(self, references: Sequence[CellReference]) -> dict[str, Any]:
        return {
            "source": {"publisher": "scGPT", "dataset": "hPancreas", "file": "annotation_pancreas/demo_test.h5ad",
                       "label_field": "obs.Celltype"},
            "references_sha256": REFERENCES_SHA256,
            "classes": list(CLASSES),
            "rules": {"parse": "case-insensitive exact class name in the final answer span",
                      "status": "only ok replies are parsed; missing or invalid replies count as incorrect",
                      "macro_f1": "unweighted mean of F1 over reference classes present in the scored rows"},
        }

    def score_items(self, references: Sequence[CellReference], predictions: Mapping[str, Mapping[str, Any]], *,
                    workers: int = 1) -> tuple[dict[str, Any], list[dict[str, Any]]]:
        rows: list[dict[str, Any]] = []
        statuses: Counter[str] = Counter()
        actual: Counter[str] = Counter()
        predicted: Counter[str | None] = Counter()
        correct: Counter[str] = Counter()
        for ref in references:
            record = predictions.get(ref.eval_id)
            status = str(record.get("status", "ok")) if record is not None else "missing"
            content = record.get("content") if record is not None else None
            answer = answer_span(content) if status == "ok" and isinstance(content, str) else ""
            label = _LABELS.get(answer.casefold())
            hit = label == ref.label
            statuses[status] += 1
            actual[ref.label] += 1
            predicted[label] += 1
            correct[ref.label] += hit
            rows.append({"eval_id": ref.eval_id, "reference": ref.label, "prediction": label,
                         "valid": label is not None, "correct": hit, "status": status})

        per_class = {}
        for label in CLASSES:
            if actual[label]:
                tp = correct[label]
                per_class[label] = {"support": actual[label], "tp": tp, "fp": predicted[label] - tp,
                                    "fn": actual[label] - tp, "f1": 2 * tp / (actual[label] + predicted[label])}
        n = len(rows)
        macro_f1 = sum(row["f1"] for row in per_class.values()) / len(per_class) if per_class else 0.0
        return {"metric": "Macro-F1", "score": macro_f1, "macro_f1": macro_f1,
                "accuracy": correct.total() / n if n else 0.0, "n": n, "correct": correct.total(),
                "invalid": predicted[None], "missing": statuses["missing"],
                "statuses": dict(sorted(statuses.items())), "per_class": per_class}, rows
