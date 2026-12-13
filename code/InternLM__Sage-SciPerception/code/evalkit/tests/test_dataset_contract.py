"""A non-SciTS dataset with a scalar-error metric plugs in by registration only."""

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
import json
from pathlib import Path
import subprocess
import sys
from typing import Any

import pytest

from evalkit import cli
from evalkit.datasets import DATASETS
from evalkit.datasets.base import EvalDataset
from evalkit.score import score_files


@dataclass(frozen=True)
class Target:
    eval_id: str
    value: float


class ToyRegression(EvalDataset[Target]):
    """Numeric targets in a CSV; mean absolute error with unparseable answers counted as missing."""

    name = "toy-regression"
    protocol = "toy-regression-v1"

    def load(self, references: Path) -> list[Target]:
        rows = [line.split(",") for line in references.read_text().splitlines() if line]
        return [Target(eval_id, float(value)) for eval_id, value in rows]

    def metadata(self, references: Sequence[Target]) -> dict[str, Any]:
        return {"rows_frozen": len(references)}

    def score_items(self, references: Sequence[Target],
                    predictions: Mapping[str, Mapping[str, Any]], *,
                    workers: int = 1) -> tuple[dict[str, Any], list[dict[str, Any]]]:
        rows: list[dict[str, Any]] = []
        errors: list[float] = []
        for ref in references:
            try:
                value: float | None = float(str(predictions.get(ref.eval_id, {}).get("content", "")))
            except ValueError:
                value = None
            error = None if value is None else abs(value - ref.value)
            errors += [] if error is None else [error]
            rows.append({"eval_id": ref.eval_id, "error": error})
        return {"rows": len(rows), "mae": sum(errors) / len(errors), "unscored": len(rows) - len(errors)}, rows


@pytest.fixture
def toy(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> tuple[Path, Path]:
    monkeypatch.setitem(DATASETS, ToyRegression.name, ToyRegression())
    references = tmp_path / "targets.csv"
    references.write_text("a,1.0\nb,2.0\nc,4.0\n")
    responses = tmp_path / "responses.jsonl"
    records = [{"eval_id": "a", "content": "1.5"}, {"eval_id": "b", "content": "n/a"},
               {"eval_id": "c", "content": "3.0"}, {"eval_id": "z", "content": "9"}]
    responses.write_text("".join(json.dumps(record) + "\n" for record in records))
    return references, responses


def test_registered_dataset_scores_through_unchanged_dispatch(toy: tuple[Path, Path]) -> None:
    result = score_files("toy-regression", *toy)
    summary = result["summary"]
    assert summary["mae"] == pytest.approx(0.75) and summary["unscored"] == 1
    assert summary["dataset"] == "toy-regression" and summary["protocol"] == "toy-regression-v1"
    assert summary["responses"]["unexpected_ids"] == 1 and summary["rows_frozen"] == 3
    subset = score_files("toy-regression", *toy, only_responded=True)["summary"]
    assert subset["rows"] == 3 and subset["scope"].startswith("subset")


def test_cli_lists_registered_datasets(toy: tuple[Path, Path], tmp_path: Path,
                                       capsys: pytest.CaptureFixture[str]) -> None:
    references, responses = toy
    cli.main(["score", "--task", "toy-regression", "--references", str(references),
              "--responses", str(responses), "--out-dir", str(tmp_path / "score")])
    assert json.loads(capsys.readouterr().out)["mae"] == pytest.approx(0.75)
    assert len((tmp_path / "score" / "scores.jsonl").read_text().splitlines()) == 3


def test_scoring_path_does_not_import_generation_dependencies() -> None:
    code = ("import sys, evalkit.cli, evalkit.score; "
            "print(sorted(m for m in ('torch', 'transformers', 'safetensors', 'evalkit.glm_prompt_embeds', "
            "'h5py', 'lmdb', 'scipy', 'rdkit', 'myopic_mces', 'pulp') "
            "if m in sys.modules))")
    result = subprocess.run([sys.executable, "-c", code], check=True, capture_output=True, text=True)
    assert result.stdout.strip() == "[]"
