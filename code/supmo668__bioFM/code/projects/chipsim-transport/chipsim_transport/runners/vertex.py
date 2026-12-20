"""Vertex AI — the escalation path. Never the default, never reachable by accident.

This runner exists to be hard to reach. Three gates, in order:

1. **It cannot be constructed without an `InsufficiencyFinding`.** There is no
   other constructor and no default argument. An implementer who wants to "just
   try Vertex" has to produce a finding, and findings are parsed out of
   `ledger.md`, so producing one means writing a reviewable row in a file the
   board reads.
2. **It cannot be constructed without a `SpendGuard`.**
3. **Every job runs the guard first**, and the guard has no override.

The expected draw on the planned path is **$0**: the $300 is a ceiling on
escalation, not a budget. If this class is never instantiated, the system is
working as designed.
"""

from __future__ import annotations

import time
from typing import TYPE_CHECKING

from chipsim_transport.runners.base import GpuResult, RunnerError

if TYPE_CHECKING:
    from chipsim_transport.runners.base import GpuJob
    from chipsim_transport.runners.insufficiency import InsufficiencyFinding
    from chipsim_transport.runners.spend import SpendGuard

#: Deferred to the measurement, deliberately. The PVR's dollar figures are agent
#: estimates and it says so; experiment item 1 measures the real per-compound
#: cost on the sanity case before any full pass, and the machine type is chosen
#: from that figure rather than guessed here.
DEFAULT_MACHINE_TYPE = "a2-highgpu-1g"


class VertexRunner:
    """A Vertex AI custom GPU job. Implements `Runner`."""

    name = "vertex"

    def __init__(
        self,
        finding: InsufficiencyFinding,
        spend_guard: SpendGuard,
        *,
        machine_type: str = DEFAULT_MACHINE_TYPE,
        project: str | None = None,
    ) -> None:
        if finding is None:
            raise ValueError(
                "VertexRunner requires an InsufficiencyFinding. A leg escalates off "
                "molab only after a measured, ledger-recorded finding (fit / finish / "
                "availability); cost alone is never a reason. This is the board's "
                "envelope and it is enforced here rather than documented elsewhere"
            )
        if spend_guard is None:
            raise ValueError("VertexRunner requires a SpendGuard; there is no unguarded path")

        self.finding = finding
        self.spend_guard = spend_guard
        self.machine_type = machine_type
        self.project = project

    def probe(self):
        from chipsim_transport.runners.base import RunnerHealth, RunnerState

        return RunnerHealth(
            state=RunnerState.READY,
            detail=(
                f"vertex escalation authorised by a {self.finding.kind.value} finding "
                f"for {self.finding.leg.value} measured {self.finding.measured_at.isoformat()}"
            ),
        )

    def run(self, job: GpuJob) -> GpuResult:
        """Run a job on Vertex, after the spend guard passes.

        Raises:
            SpendRefused: the guard refused. The leg halts; it does not degrade.
            RunnerError: the finding does not authorise this leg.
        """
        if job.leg != self.finding.leg:
            raise RunnerError(
                f"this runner is authorised for leg {self.finding.leg.value!r} but was "
                f"given {job.leg.value!r}. Escalation is per leg: a finding for one leg "
                "does not authorise another"
            )

        # Estimated spend is unknown until item 1 measures it, so the guard is
        # asked about the whole remaining cap rather than a number we made up.
        self.spend_guard.check(usd=self.spend_guard.cap_usd)

        started = time.monotonic()
        rows = self._execute(job)
        return GpuResult(
            leg=job.leg,
            rows=rows,
            seconds=time.monotonic() - started,
            usd=0.0,
        )

    def _execute(self, job: GpuJob) -> dict[str, tuple[float, ...]]:
        """Submit a Vertex custom job.

        Not implemented: nothing has escalated. Per the envelope, the expected
        spend on the planned path is $0, so this code path is written when a
        real finding exists and not before -- and like the molab runner, it
        raises rather than returning plausible numbers.
        """
        raise RunnerError(
            f"Vertex execution for leg {job.leg.value!r} is not implemented. No leg has "
            "escalated: the expected spend on the planned molab-first path is $0, and "
            "this path is built when a measured finding authorises it (build-plan T23)"
        )
