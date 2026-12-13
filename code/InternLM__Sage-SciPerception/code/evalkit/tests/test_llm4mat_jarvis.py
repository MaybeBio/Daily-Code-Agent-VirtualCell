"""JARVIS formation-energy scoring and legacy input compatibility."""

import json
from pathlib import Path

import pytest

from evalkit.cli import main
from evalkit.datasets.llm4mat import Llm4MatJarvis, parse_energy, regression


@pytest.mark.parametrize(("content", "expected"), [
    ("-1.25", -1.25),
    ('"-1.25"', -1.25),
    ("<answer>9</answer></think><ANSWER>-2</ANSWER><answer>1.25e-1</answer>", 0.125),
    ('<answer>```json\n{"value": "-1.25"}\n```</answer>', -1.25),
    ("", None),
    ("<answer>-1.25 eV/atom</answer>", None),
    ("<answer>NaN</answer>", None),
    ("1e400", None),
    ('{"value": true}', None),
    ('{"energy": 0}', None),
    ("+1.25", None),
])
def test_parse_energy(content: str, expected: float | None) -> None:
    assert parse_energy(content) == expected


def test_score_cli_uses_latest_attempt_and_finite_predictions(
    tmp_path: Path, capsys: pytest.CaptureFixture[str],
) -> None:
    references = tmp_path / "data.jsonl"
    references.write_text('{"eval_id":"a","reference":-4,"task_type":"main"}\n'
                          '{"eval_id":"b","reference":-2,"task_type":"formation_energy_peratom"}\n'
                          '{"eval_id":"c","reference":100}\n'
                          '{"eval_id":"d","reference":200}\n')
    responses = tmp_path / "responses.jsonl"
    responses.write_text('{"eval_id":"b","content":"-2"}\n'
                         '{"eval_id":"a","content":"9"}\n'
                         '{"eval_id":"a","content":"<answer>-3</answer>","status":"truncated"}\n'
                         '{"eval_id":"c","content":"invalid"}\n'
                         '{"eval_id":"extra","content":"8"}\n')
    out = tmp_path / "score"
    main(["score", "--dataset", "llm4mat-jarvis", "--references", str(references),
          "--responses", str(responses), "--out-dir", str(out)])
    summary = json.loads(capsys.readouterr().out)
    assert summary["protocol"] == "llm4mat-jarvis-formation-energy-cif-v1"
    assert summary["responses"]["superseded_records"] == summary["responses"]["unexpected_ids"] == 1
    expected = {"n": 4, "scored": 2, "coverage": 0.5, "mae": 0.5, "r2": 0.5, "mad_mae": 2.0}
    assert {key: summary[key] for key in expected} == expected
    rows = [json.loads(line) for line in (out / "scores.jsonl").read_text().splitlines()]
    assert [row["eval_id"] for row in rows] == ["a", "b", "c", "d"]
    assert [row["prediction"] for row in rows] == [-3.0, -2.0, None, None]
    assert [row["status"] for row in rows] == ["truncated", "ok", "ok", "missing"]


def test_degenerate_regression() -> None:
    assert regression(3, []) == {"n": 3, "scored": 0, "coverage": 0.0, "mae": None,
                                  "r2": None, "mad_mae": None}
    assert regression(2, [(1.0, 1.0), (1.0, 1.0)]) == {"n": 2, "scored": 2, "coverage": 1.0,
                                                      "mae": 0.0, "r2": None, "mad_mae": None}


def test_rejects_other_jarvis_property(tmp_path: Path) -> None:
    refs = tmp_path / "data.jsonl"
    refs.write_text('{"eval_id":"a","reference":1.0,"task_type":"mbj_bandgap"}\n')
    with pytest.raises(ValueError, match="expected formation_energy_peratom"):
        Llm4MatJarvis().load(refs)
