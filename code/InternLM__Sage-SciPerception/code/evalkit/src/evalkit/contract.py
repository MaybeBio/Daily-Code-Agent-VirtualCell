"""Prediction JSONL contract shared by generation and scoring.

Each line is one attempt: `eval_id` and `content` are required, `status` is optional (`ok`, `truncated`,
`api_error`), and `run_id` binds the line to the run identity saved next to the file as
`<name>.run.json`. Scoring keeps the last line per `eval_id`. Files written before run binding carry no
`run_id`; they stay scorable and are reported as unbound.
"""

from collections.abc import Mapping
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
from typing import Any


@dataclass(frozen=True)
class Predictions:
    latest: dict[str, dict[str, Any]]
    superseded: int
    run_ids: tuple[str, ...]
    unbound: int


def run_id(identity: Mapping[str, Any]) -> str:
    return hashlib.sha256(json.dumps(identity, sort_keys=True, separators=(",", ":")).encode()).hexdigest()[:16]


def run_record_path(predictions: Path) -> Path:
    return predictions.with_suffix(".run.json")


def read_predictions(path: Path) -> Predictions:
    """Read a predictions JSONL; reject files that mix records of different runs."""
    latest: dict[str, dict[str, Any]] = {}
    superseded = unbound = 0
    runs: set[str] = set()
    with Path(path).open(encoding="utf-8") as stream:
        for line in stream:
            if not line.strip():
                continue
            record = json.loads(line)
            superseded += record["eval_id"] in latest
            latest[record["eval_id"]] = record
            if "run_id" in record:
                runs.add(str(record["run_id"]))
            else:
                unbound += 1
    if len(runs) > 1 or (runs and unbound):
        raise ValueError(f"{path} mixes records of different runs ({sorted(runs)}, {unbound} unbound); "
                         "split it by run before scoring")
    return Predictions(latest, superseded, tuple(sorted(runs)), unbound)
