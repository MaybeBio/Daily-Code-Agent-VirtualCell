"""Tests for the unified `scip` CLI (`scipkit`)."""

import json

import pytest

from scipkit import cli


def test_scip_list_and_doctor(capsys: pytest.CaptureFixture[str]) -> None:
    cli.main(["list", "--json"])
    listed = json.loads(capsys.readouterr().out)
    assert len(listed) == 10

    cli.main(["doctor", "--json"])
    report = json.loads(capsys.readouterr().out)
    assert report["datasets"] == 10


def test_scip_help_and_forwards(capsys: pytest.CaptureFixture[str]) -> None:
    cli.main([])
    assert "usage: scip" in capsys.readouterr().out

    with pytest.raises(SystemExit) as exc:
        cli.main(["eval", "--help"])
    assert exc.value.code == 0
    assert "scip-eval" in capsys.readouterr().out

    with pytest.raises(SystemExit) as exc:
        cli.main(["train", "--help"])
    assert exc.value.code == 0
    assert "scip-train" in capsys.readouterr().out
