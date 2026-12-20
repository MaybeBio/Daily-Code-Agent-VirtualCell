"""The CLI's load-bearing contracts: exit codes and the sanity wiring.

The CLI is the surface a run or CI step keys on. Its exit code must distinguish a
complete run (0) from an honestly-incomplete one (2, an arm did not run) and a
probe of an unusable runner (1); the ``sanity`` path must force the PVR item-1
shape (5 compounds, RMSE only). These run fully offline — ``pipeline.run`` and
the GPU runner are stubbed, so nothing touches the network or a real sandbox.
"""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest

from chipsim_transport import cli
from chipsim_transport.eval.harness import METRIC_RMSE
from chipsim_transport.runners.base import RunnerHealth, RunnerState


def _fake_run(complete: bool):
    """A stub for ``cli.run`` that records the config it was handed."""
    captured: dict[str, object] = {}

    def fake(config):
        captured["config"] = config
        return SimpleNamespace(complete=complete), "REPORT TEXT"

    return fake, captured


def test_run_returns_zero_on_a_complete_run(monkeypatch: pytest.MonkeyPatch) -> None:
    fake, _ = _fake_run(complete=True)
    monkeypatch.setattr(cli, "run", fake)
    assert cli.main(["run"]) == 0


def test_run_returns_two_on_an_incomplete_run(monkeypatch: pytest.MonkeyPatch) -> None:
    # An arm that did not run is reported honestly, not as a success.
    fake, _ = _fake_run(complete=False)
    monkeypatch.setattr(cli, "run", fake)
    assert cli.main(["run"]) == 2


def test_sanity_forces_five_compounds_and_rmse_only(monkeypatch: pytest.MonkeyPatch) -> None:
    fake, captured = _fake_run(complete=True)
    monkeypatch.setattr(cli, "run", fake)
    assert cli.main(["sanity"]) == 0
    config = captured["config"]
    assert config.limit == cli.SANITY_COMPOUNDS == 5
    assert config.metrics == (METRIC_RMSE,)


def test_run_limit_passes_through(monkeypatch: pytest.MonkeyPatch) -> None:
    fake, captured = _fake_run(complete=True)
    monkeypatch.setattr(cli, "run", fake)
    assert cli.main(["run", "--limit", "7"]) == 0
    assert captured["config"].limit == 7


def test_run_writes_the_report_to_out(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    fake, _ = _fake_run(complete=True)
    monkeypatch.setattr(cli, "run", fake)
    out = tmp_path / "report.md"
    assert cli.main(["run", "--out", str(out)]) == 0
    assert out.read_text(encoding="utf-8") == "REPORT TEXT"


class _FakeRunner:
    """Stands in for MolabRunner in the probe path (no env, no network)."""

    name = "molab"
    host = "fake-host"

    def __init__(self, health: RunnerHealth) -> None:
        self._health = health

    def probe(self) -> RunnerHealth:
        return self._health


def test_probe_returns_zero_when_the_runner_is_usable(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(
        cli,
        "MolabRunner",
        lambda: _FakeRunner(RunnerHealth(state=RunnerState.READY, detail="ready")),
    )
    assert cli.main(["probe"]) == 0


def test_probe_returns_one_when_the_runner_is_unusable(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(
        cli,
        "MolabRunner",
        lambda: _FakeRunner(RunnerHealth(state=RunnerState.TERMINATED, detail="HTTP 410")),
    )
    assert cli.main(["probe"]) == 1
