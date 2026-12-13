"""Frozen DiffSpectra all-spectra references and EvalKit scoring entry point."""

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
from typing import Any

from evalkit.datasets.base import EvalDataset
from evalkit.datasets.qm9s.scoring import INVALID_RESPONSE_STATUSES, score_rows

DATA_REVISION = "c6d71acb15edd3529da9ea34648adf152ccb4daf"
SCORING_PROTOCOL = "diffspectra-compute-metrics-v1"
EVAL_ROWS = 10_000
EVAL_SEED = 42
REFERENCES_SHA256 = "461b0f603cb70c4ba1292886ecc308006629276f0f56cce247215729e1762ec4"
RULES = {
    "eval_id": "allspectra- followed by the six-digit DiffSpectra tensor row",
    "answer": "text after the last </think>, using the first <answer> span if present, then stripped",
    "canonicalization": "sanitized, single-fragment canonical tautomer SMILES with stereochemistry",
    "invalid_response_statuses": sorted(INVALID_RESPONSE_STATUSES),
    "missing": "a frozen ID without a response record is scored as empty content",
    "invalid_structure": "zero exact match and similarities, with MCES equal to the reference bond count",
    "acc@1": "percentage of scored rows with equal canonical SMILES",
}


@dataclass(frozen=True)
class Reference:
    eval_id: str
    smiles: str


def evaluation_id(row: int) -> str:
    return f"allspectra-{row:06d}"


def references_digest(references: Sequence[Reference]) -> str:
    pairs = sorted((ref.eval_id, ref.smiles) for ref in references)
    return hashlib.sha256(json.dumps(pairs, separators=(",", ":")).encode()).hexdigest()


def load_allspectra(path: Path, *, verify: bool = True) -> list[Reference]:
    """Read prepared DiffSpectra documents in scoring order and verify the frozen references."""
    references = []
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            if not line.strip():
                continue
            row = json.loads(line)
            eval_id = row["eval_id"]
            target = row["reference"]
            if row["task_type"] != "allspectra" or eval_id != evaluation_id(target["row"]):
                raise ValueError(f"{eval_id}: expected an all-spectra DiffSpectra row")
            if not isinstance(target["smiles"], str) or not target["smiles"].strip():
                raise ValueError(f"{eval_id}: missing reference SMILES")
            references.append(Reference(eval_id, target["smiles"]))
    if len({ref.eval_id for ref in references}) != len(references):
        raise ValueError(f"{path}: duplicate evaluation IDs")
    if verify:
        digest = references_digest(references)
        if len(references) != EVAL_ROWS or digest != REFERENCES_SHA256:
            raise ValueError(f"{path} is not the frozen QM9S test set ({len(references)} rows, digest {digest})")
    return references


class Qm9sAllSpectra(EvalDataset[Reference]):
    name = "qm9s-allspectra"
    protocol = SCORING_PROTOCOL

    def load(self, references: Path) -> list[Reference]:
        return load_allspectra(references)

    def metadata(self, references: Sequence[Reference]) -> dict[str, Any]:
        return {
            "source": {"publisher": "AzureLeon1/DiffSpectra", "revision": DATA_REVISION,
                       "file": "data_qm9_allspectra.pt", "split_file": "split_dict_diffspectra_qm9.pt",
                       "split": "test", "selection_seed": EVAL_SEED},
            "references_sha256": REFERENCES_SHA256,
            "rules": RULES,
            "primary_metric": "acc@1",
        }

    def score_items(self, references: Sequence[Reference],
                    predictions: Mapping[str, Mapping[str, Any]], *,
                    workers: int = 1) -> tuple[dict[str, Any], list[dict[str, Any]]]:
        return score_rows([(ref.eval_id, ref.smiles, predictions.get(ref.eval_id)) for ref in references], workers)
