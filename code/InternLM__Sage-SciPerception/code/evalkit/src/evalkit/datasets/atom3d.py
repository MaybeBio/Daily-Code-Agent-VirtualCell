"""ATOM3D Protein Structure Ranking on the official split by year."""

import ast
from collections import Counter, defaultdict
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from functools import lru_cache
import gzip
import hashlib
from itertools import islice, zip_longest
import json
import math
from pathlib import Path
from typing import Any

from evalkit.datasets.base import EvalDataset, answer_span

PROTOCOL = "atom3d-psr-year-backbone-text-gdt-ts-v2"
PROJECTOR_QUESTION = (
    "Estimate this candidate protein structure quality as GDT_TS on the scale 0 to 1 relative to its unknown "
    "native structure. Only the candidate is supplied. Reason briefly and return <answer>numeric_value</answer>."
)
BACKBONE_ATOMS = ("N", "CA", "C", "O")
MISSING_COORDINATES = (math.nan, math.nan, math.nan)


@dataclass(frozen=True)
class Reference:
    eval_id: str
    target: str
    reference: float


def stratified[R: Reference](references: Sequence[R], per_type: int) -> list[R]:
    """Select round-robin by target of first occurrence, then emit in original source order."""
    groups: dict[str, list[R]] = defaultdict(list)
    for ref in references:
        groups[ref.target].append(ref)
    round_robin = (ref for batch in zip_longest(*groups.values()) for ref in batch if ref is not None)
    selected = {ref.eval_id for ref in islice(round_robin, max(0, per_type))}
    return [ref for ref in references if ref.eval_id in selected]


@dataclass(frozen=True)
class LmdbReference(Reference):
    index: int


@lru_cache(maxsize=2)
def _environment(path: Path) -> Any:
    import lmdb

    return lmdb.open(str(path), max_readers=256, readonly=True, lock=False, readahead=False, meminit=False)


def _read_row(txn: Any, index: int) -> dict[str, Any]:
    row: dict[str, Any] = json.loads(gzip.decompress(txn.get(str(index).encode())))
    return row


def read_item(path: Path, index: int) -> dict[str, Any]:
    """Read one decoy from the extracted ATOM3D test LMDB."""
    with _environment(path.resolve()).begin() as txn:
        return _read_row(txn, index)


def load_lmdb(path: Path) -> list[LmdbReference]:
    """Read the official JSON LMDB in numeric key order."""
    references = []
    with _environment(path.resolve()).begin() as txn:
        format_name = txn.get(b"serialization_format")
        if format_name != b"json":
            raise ValueError(f"Expected ATOM3D JSON LMDB serialization, got {format_name!r}")
        for index in range(int(txn.get(b"num_examples"))):
            row = _read_row(txn, index)
            target, _ = ast.literal_eval(row["id"])
            references.append(LmdbReference(row["id"], target, float(row["scores"]["gdt_ts"]), index))
    return references


@dataclass(frozen=True)
class BackboneResidue:
    number: int
    name: str
    coordinates: tuple[tuple[float, float, float], ...]


def backbone_residues(atoms: Mapping[str, Any]) -> list[BackboneResidue]:
    """Group the split-orientation atom table by chain, residue number and insertion code."""
    columns = {name: index for index, name in enumerate(atoms["columns"])}
    key_columns = [columns[name] for name in ("chain", "residue", "insertion_code") if name in columns]
    xyz = tuple(columns[name] for name in ("x", "y", "z"))
    groups: dict[tuple[Any, ...], tuple[str, dict[str, tuple[float, float, float]]]] = {}
    for row in atoms["data"]:
        atom = row[columns["name"]]
        if atom in BACKBONE_ATOMS:
            key = tuple(row[index] for index in key_columns)
            _, coords = groups.setdefault(key, (row[columns["resname"]], {}))
            x, y, z = (math.nan if row[index] is None else float(row[index]) for index in xyz)
            coords[atom] = (x, y, z)
    return [BackboneResidue(int(key[1]), name, tuple(coords.get(atom, MISSING_COORDINATES) for atom in BACKBONE_ATOMS))
            for key, (name, coords) in groups.items()]


def backbone_text(atoms: Mapping[str, Any]) -> str:
    lines = []
    for index, residue in enumerate(backbone_residues(atoms), 1):
        values = " ".join(f"{value:.2f}" for coordinates in residue.coordinates for value in coordinates)
        lines.append(f"{index} {residue.name} {values}")
    return "\n".join(lines)


def messages(path: Path, ref: LmdbReference) -> list[dict[str, str]]:
    """Render the coordinate-text baseline prompt for one decoy."""
    question = (
        "Estimate the quality of this candidate protein structure, as GDT_TS on the scale 0 to 1 "
        "relative to its unknown native structure. Only this candidate structure is provided. "
        "Make your best estimate from its geometric plausibility; do not try to identify the protein "
        "or reconstruct the native structure. Reason briefly and return "
        "<answer>numeric_value</answer>.\n"
        "Backbone coordinate table in angstrom. Each row: sequential residue index, residue name, "
        "then x y z for N, CA, C, O in that order. nan indicates an unresolved atom.\n\n"
    )
    return [{"role": "user", "content": question + backbone_text(read_item(path, ref.index)["atoms"])}]


def parse_number(content: str) -> float | None:
    """Apply the historical scalar-answer rules without clipping finite predictions."""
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


def _spearman(pairs: Sequence[tuple[float, float]]) -> float | None:
    """Use SciPy's average-tie ranks and preserve its floating-point results."""
    if len(pairs) < 2:
        return None
    truth, predicted = zip(*pairs, strict=True)
    if len(set(truth)) < 2 or len(set(predicted)) < 2:
        return None

    from scipy.stats import spearmanr

    value = float(spearmanr(truth, predicted).statistic)
    return value if math.isfinite(value) else None


class Atom3dPsr(EvalDataset[Reference]):
    name = "atom3d-psr"
    protocol = PROTOCOL

    def load(self, references: Path) -> list[Reference]:
        frozen = []
        with references.open(encoding="utf-8") as stream:
            for line in stream:
                if not line.strip():
                    continue
                row = json.loads(line)
                if row.get("protocol", self.protocol) != self.protocol:
                    raise ValueError(f"{references} contains a reference for {row['protocol']!r}")
                ref = Reference(row["eval_id"], row["target"], float(row["reference"]))
                if not math.isfinite(ref.reference):
                    raise ValueError(f"{ref.eval_id!r} has a non-finite reference")
                frozen.append(ref)
        if not frozen or len({ref.eval_id for ref in frozen}) != len(frozen):
            raise ValueError(f"{references} must contain a non-empty set of unique eval_ids")
        return frozen

    def metadata(self, references: Sequence[Reference]) -> dict[str, Any]:
        triples = [[ref.eval_id, ref.target, ref.reference] for ref in references]
        return {
            "source": {"publisher": "ATOM3D", "dataset": "PSR-split-by-year", "zenodo": "4915648", "split": "test"},
            "references_sha256": hashlib.sha256(json.dumps(triples, separators=(",", ":")).encode()).hexdigest(),
            "input_adaptation": "N/CA/C/O backbone coordinates",
            "primary_metric": "mean_spearman",
            "undefined_policy": "constant or insufficient pairs have undefined correlation",
        }

    def score_items(self, references: Sequence[Reference],
                    predictions: Mapping[str, Mapping[str, Any]], *,
                    workers: int = 1) -> tuple[dict[str, Any], list[dict[str, Any]]]:
        rows: list[dict[str, Any]] = []
        counts: Counter[str] = Counter()
        groups: dict[str, list[tuple[float, float]]] = defaultdict(list)
        valid = []
        for ref in references:
            record = predictions.get(ref.eval_id)
            prediction = parse_number("" if record is None else str(record.get("content") or ""))
            status = "missing" if record is None else str(record.get("status", "ok"))
            rows.append({"eval_id": ref.eval_id, "target": ref.target, "reference": ref.reference,
                         "prediction": prediction, "status": status})
            counts[ref.target] += 1
            if prediction is not None:
                pair = (ref.reference, prediction)
                groups[ref.target].append(pair)
                valid.append(pair)
        per_target = {target: {"n": n, "scored": len(groups[target]), "spearman": _spearman(groups[target])}
                      for target, n in counts.items()}
        rhos = [item["spearman"] for item in per_target.values() if item["spearman"] is not None]
        metrics = {
            "n": len(rows), "scored": len(valid), "coverage": len(valid) / len(rows) if rows else 0.0,
            "targets": len(counts), "targets_with_defined_correlation": len(rhos),
            "mean_spearman": sum(rhos) / len(rhos) if rhos else None, "global_spearman": _spearman(valid),
            "per_target": per_target,
        }
        return metrics, rows
