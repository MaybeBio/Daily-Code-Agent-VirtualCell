"""P3.3 — escalation + spend, reusing the landed runner policy (A&D §7, R6).

Confirms the env's runner path honours the board's envelope, which is the
reused `RunnerPolicy`/`SpendGuard`/`VertexRunner` unchanged: molab is the
default for every leg; Vertex is unconstructible without a ledger finding for
that leg; and a spend-guard refusal halts the leg (it does not degrade).
"""

from __future__ import annotations

from datetime import UTC, datetime

import pytest

from chipsim_transport.runners.base import GpuJob, GpuLeg
from chipsim_transport.runners.insufficiency import FindingKind, InsufficiencyFinding
from chipsim_transport.runners.molab import MolabRunner
from chipsim_transport.runners.policy import RunnerPolicy
from chipsim_transport.runners.spend import SpendGuard, SpendRefused
from chipsim_transport.runners.vertex import VertexRunner


def _empty_ledger(tmp_path):
    ledger = tmp_path / "ledger.md"
    ledger.write_text("# ledger\n\n## Insufficiency findings\n\nNone yet.\n", encoding="utf-8")
    return ledger


def test_empty_ledger_selects_molab_for_every_leg(tmp_path) -> None:
    policy = RunnerPolicy(_empty_ledger(tmp_path), SpendGuard(tmp_path))
    for leg in GpuLeg:
        assert isinstance(policy.select(leg), MolabRunner)


def test_vertex_is_unconstructible_without_a_finding(tmp_path) -> None:
    with pytest.raises(ValueError):
        VertexRunner(None, SpendGuard(tmp_path))  # type: ignore[arg-type]


def test_absent_spend_guard_refuses_rather_than_passing(tmp_path) -> None:
    # No tools/spend under the root: an absent guard is a refusal, never "spend
    # freely". The leg halts.
    with pytest.raises(SpendRefused):
        SpendGuard(tmp_path).check(usd=1.0)


def test_authorised_vertex_leg_halts_on_spend_refusal(tmp_path) -> None:
    finding = InsufficiencyFinding(
        leg=GpuLeg.CORPUS_PASS,
        kind=FindingKind.FIT,
        evidence="measured: Boltz-2 fit > 32 GiB @ batch 1 on the live session",
        measured_at=datetime(2026, 12, 24, tzinfo=UTC),
    )
    # The guard's tool is absent under tmp_path, so check() refuses -> the run halts.
    runner = VertexRunner(finding, SpendGuard(tmp_path))
    with pytest.raises(SpendRefused):
        runner.run(GpuJob(leg=GpuLeg.CORPUS_PASS, payload={}))


def test_a_finding_for_one_leg_does_not_authorise_another(tmp_path) -> None:
    finding = InsufficiencyFinding(
        leg=GpuLeg.CORPUS_PASS,
        kind=FindingKind.FINISH,
        evidence="measured: projected finish > 12 h on the live session",
        measured_at=datetime(2026, 12, 24, tzinfo=UTC),
    )
    runner = VertexRunner(finding, SpendGuard(tmp_path))
    # A different leg is refused before any spend check (escalation is per-leg).
    from chipsim_transport.runners.base import RunnerError

    with pytest.raises(RunnerError):
        runner.run(GpuJob(leg=GpuLeg.FINE_TUNE, payload={}))
