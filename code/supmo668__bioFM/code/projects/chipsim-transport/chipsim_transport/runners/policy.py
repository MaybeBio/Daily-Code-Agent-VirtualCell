"""R2/R9 — runner selection. The board's envelope, as a mechanism.

The envelope in prose: *molab is the default runner for every GPU leg; Vertex AI
is reached only after a measured, ledger-recorded insufficiency finding for that
leg; cost alone is never a reason to escalate.*

A rule in prose is a rule someone forgets at the wrong moment. This module is
that rule as code, and the four properties below are each enforced by the shape
of the thing rather than by an `if` somebody could delete.

1. **Vertex is unreachable without a ledger row.** `select` builds a
   `VertexRunner` only from a finding it read out of `ledger.md`, and
   `VertexRunner` itself refuses to be constructed without one. So "just try
   Vertex quickly" requires writing a row in a file the board reads -- the
   mechanism and the audit trail are the same act.

2. **Cost is not an input.** `select` takes a leg and nothing else. It cannot
   act on cost because it is never told any, which is a stronger guarantee than
   remembering not to look.

3. **Escalation is per leg.** A finding for `corpus_pass` does not authorise
   `fine_tune`. The PVR says escalation is per-leg and the lookup is by leg.

4. **Probe results cannot escalate.** `select` is not given runner health
   either. A transient 500, or the terminated sandbox of A&D M-4, cannot cause
   an escalation on its own -- someone has to measure it and write it down as an
   availability finding first. This is §A2.4 made structural.

Note what `select` deliberately does **not** do: it does not probe molab and
fall back when molab is unhealthy. That sounds helpful and is exactly the
behaviour that would turn a stale credential into a cloud bill.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import TYPE_CHECKING

from chipsim_transport.runners.insufficiency import InsufficiencyFinding, parse_findings

if TYPE_CHECKING:
    from pathlib import Path

    from chipsim_transport.runners.base import GpuLeg, Runner
    from chipsim_transport.runners.spend import SpendGuard


class PolicyError(RuntimeError):
    """A runner could not be selected."""


VertexFactory = Callable[[InsufficiencyFinding, "SpendGuard"], "Runner"]


class RunnerPolicy:
    """Chooses the runner for a leg. molab unless the ledger says otherwise."""

    def __init__(
        self,
        ledger: Path,
        spend_guard: SpendGuard,
        *,
        molab: Runner | None = None,
        vertex_factory: VertexFactory | None = None,
    ) -> None:
        self.ledger = ledger
        self.spend_guard = spend_guard
        self._molab = molab
        self._vertex_factory = vertex_factory

    def findings_for(self, leg: GpuLeg) -> list[InsufficiencyFinding]:
        """Every recorded finding for this leg. Empty means molab."""
        return [f for f in parse_findings(self.ledger) if f.leg == leg]

    def select(self, leg: GpuLeg) -> Runner:
        """Return the runner authorised for `leg`.

        Takes the leg and nothing else -- no cost, no health. See the module
        docstring for why both omissions are deliberate.
        """
        findings = self.findings_for(leg)

        if not findings:
            # molab for every leg, always, unless the ledger says otherwise
            # (A&D §A2). `molab=None` means "use the real one" -- the argument
            # exists so a test can inject a double, not so the default path can
            # be left unconfigured. Treating an absent injection as an error
            # would make the default path the one that fails.
            return self._molab if self._molab is not None else self._default_molab()

        # The most recent finding is the one that authorises the escalation; it
        # is passed through so the runner, the spend record and the ledger row
        # all name the same measurement.
        finding = max(findings, key=lambda f: f.measured_at)
        factory = self._vertex_factory or self._default_vertex_factory()
        return factory(finding, self.spend_guard)

    @staticmethod
    def _default_molab() -> Runner:
        from chipsim_transport.runners.molab import MolabRunner

        return MolabRunner()

    @staticmethod
    def _default_vertex_factory() -> VertexFactory:
        # Imported here, not at module scope: constructing the policy must not
        # require the Vertex client, and the escalation path should be reached
        # only when a ledger row has actually authorised it.
        from chipsim_transport.runners.vertex import VertexRunner

        return VertexRunner
