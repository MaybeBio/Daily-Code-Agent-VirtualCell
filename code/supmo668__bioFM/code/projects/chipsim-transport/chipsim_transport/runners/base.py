"""The GPU runner contract.

The distinction `RunnerState` draws is the load-bearing part of this module, and
it exists because of a specific measured situation (A&D M-4).

The stored molab sandbox answers an authenticated request with **HTTP 410
`sandbox terminated`**. There is a tempting reading of that: "the runner is not
available, which is insufficiency finding (c), so this leg escalates to Vertex."
That reading is wrong, and acting on it would spend real money to work around a
credential that needs refreshing -- which the board's envelope explicitly
forbids, since cost is never a reason to escalate and escalation needs a
*measured* insufficiency.

The honest distinction is between *the runner is down* and *our pointer to the
runner is stale*. A terminated sandbox and a 401 are both the second kind: they
say nothing about whether molab can carry the leg. Only a genuine outage -- a
5xx or a timeout from a sandbox that should be live -- is evidence about the
runner itself.

So the states are separate, and only `DOWN` sets `justifies_finding`. A
credential problem cannot become an availability finding by accident, because
the type system does not offer a path from one to the other.
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import StrEnum
from typing import TYPE_CHECKING, Any, Protocol

if TYPE_CHECKING:
    from collections.abc import Mapping


class RunnerError(RuntimeError):
    """A GPU job failed on the runner."""


class GpuLeg(StrEnum):
    """The three GPU legs the PVR names. Escalation is per-leg, never global."""

    SANITY_PROBE = "sanity_probe"
    CORPUS_PASS = "corpus_pass"
    FINE_TUNE = "fine_tune"


class RunnerState(StrEnum):
    READY = "ready"
    """Usable now."""

    TERMINATED = "terminated"
    """The sandbox behind our URL has been retired. A CREDENTIAL problem: the
    board refreshes the pair. NOT evidence about molab's capability."""

    UNAUTHORISED = "unauthorised"
    """401/403. Also a credential problem, not a capability finding."""

    DOWN = "down"
    """5xx or timeout from a sandbox that should be live. The only state that is
    evidence of an availability problem."""


@dataclass(frozen=True)
class RunnerHealth:
    """The result of a probe. No side effects, no spend."""

    state: RunnerState
    detail: str
    vram_gb: float | None = None

    @property
    def usable(self) -> bool:
        return self.state is RunnerState.READY

    @property
    def justifies_finding(self) -> bool:
        """True only for a genuine outage.

        A terminated sandbox or a refused credential says nothing about whether
        molab could carry the leg, so neither may be written up as an
        availability finding -- doing so would convert a free credential refresh
        into a billed escalation.
        """
        return self.state is RunnerState.DOWN


@dataclass(frozen=True)
class GpuJob:
    """What to run. Opaque to the policy, which must not inspect its cost."""

    leg: GpuLeg
    payload: Mapping[str, Any]
    compound_ids: tuple[str, ...] = ()


@dataclass(frozen=True)
class GpuResult:
    """What came back, including what it measured about itself."""

    leg: GpuLeg
    rows: Mapping[str, tuple[float, ...]]
    seconds: float
    usd: float = 0.0
    """Measured spend. Always 0.0 on molab -- that is the point of molab-first."""
    peak_vram_gb: float | None = None

    @property
    def per_compound_seconds(self) -> float | None:
        """The figure PVR experiment item 1 exists to measure."""
        return self.seconds / len(self.rows) if self.rows else None


class Runner(Protocol):
    name: str

    def probe(self) -> RunnerHealth: ...

    def run(self, job: GpuJob) -> GpuResult: ...
