import json
from pathlib import Path
import subprocess

import pytest

from evalkit import cli


def test_console_entry_help() -> None:
    result = subprocess.run(["scip-eval", "--help"], check=True, capture_output=True, text=True)
    assert "usage: scip-eval" in result.stdout
    assert "Evaluate scientific projector outputs." in result.stdout


def test_cli_list_and_doctor_json(capsys: pytest.CaptureFixture[str]) -> None:
    cli.main(["list", "--json"])
    listed = json.loads(capsys.readouterr().out)
    assert len(listed) == 10
    assert any(item["task"] == "scits-neu06" for item in listed)
    assert {"task": "hpancreas", "protocol": "scgpt-hpancreas-v1"} in listed

    cli.main(["doctor", "--json"])
    report = json.loads(capsys.readouterr().out)
    assert report["datasets"] == 10
    assert report["packages"]["evalkit"] or report["packages"]["scipkit"]
    assert "optional_modules" in report


def test_cli_score_markdown(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str],
) -> None:
    monkeypatch.setattr(
        cli,
        "score_files",
        lambda *a, **kw: {
            "summary": {
                "task": "scits-neu06",
                "protocol": "scits-neu06-v1",
                "metric": "Macro-F1",
                "score": 0.7201,
                "scope": "full frozen test set",
            },
            "metrics": {},
            "rows": [],
        },
    )
    refs = tmp_path / "refs.jsonl"
    resps = tmp_path / "resps.jsonl"
    refs.touch()
    resps.touch()
    cli.main(["score", "--task", "scits-neu06", "--references", str(refs), "--responses", str(resps),
              "--format", "markdown"])
    out = capsys.readouterr().out
    assert "| `scits-neu06` | `scits-neu06-v1` | Macro-F1 | 0.7201 | full frozen test set |" in out
