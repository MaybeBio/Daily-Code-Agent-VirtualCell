"""R9 — the molab 32 GB GPU runner. The default for every leg.

The session URL and token are **owner-supplied at runtime** as `MOLAB_M8_URL`
and `MOLAB_M8_TOKEN` (approval row 3): a molab session is a session-like
credential, never stored in a vault, and a stale session is **renewed by the
owner**, not refreshed from a secrets store. **No credential value is ever
written to a tracked file, a log line, an exception message or a report.**
`probe()` and `run()` quote HTTP status codes and the sandbox host, never the
token.

**The probe's classification is the whole point of this module.** Measured
2026-12-18 against the stored pair:

    GET https://<sandbox>.sb.molab.run/        -> 401   (unauthenticated)
    GET  ... Authorization: Bearer <token>     -> 410   "sandbox terminated"

410 means *the sandbox behind our URL has been retired*. It is not evidence that
molab cannot carry a leg -- it is evidence that our pointer is stale. Reading it
as an availability finding would convert a free credential refresh into a billed
Vertex escalation, which is outside the board's envelope.

So:

    410           -> TERMINATED    (credential problem; report it, do not escalate)
    401 / 403     -> UNAUTHORISED  (credential problem; same)
    5xx / timeout -> DOWN          (the only state that can justify a finding)
    200           -> READY

Only `DOWN` sets `justifies_finding` (see `runners.base`).
"""

from __future__ import annotations

import os
import time
from typing import TYPE_CHECKING

from chipsim_transport.runners.base import (
    GpuResult,
    RunnerError,
    RunnerHealth,
    RunnerState,
)

if TYPE_CHECKING:
    from chipsim_transport.runners.base import GpuJob

#: The sandbox's advertised VRAM. Named in the board directive and the PVR.
MOLAB_VRAM_GB = 32.0

DEFAULT_TIMEOUT_S = 30.0


class MolabRunner:
    """Drives the molab marimo sandbox. Implements `Runner`."""

    name = "molab"

    def __init__(
        self,
        url: str | None = None,
        token: str | None = None,
        *,
        timeout_s: float = DEFAULT_TIMEOUT_S,
    ) -> None:
        # Only None falls back to the environment. An explicitly passed ""
        # means "unconfigured" and must NOT silently pick up ambient
        # credentials -- otherwise a caller trying to construct an
        # unconfigured runner (a test, a dry run) quietly gets the real
        # sandbox and makes a real network call.
        resolved_url = os.environ.get("MOLAB_M8_URL", "") if url is None else url
        resolved_token = os.environ.get("MOLAB_M8_TOKEN", "") if token is None else token
        self.url = resolved_url.rstrip("/")
        self._token = resolved_token
        self.timeout_s = timeout_s

    @property
    def configured(self) -> bool:
        return bool(self.url and self._token)

    @property
    def host(self) -> str:
        """The sandbox host, safe to log. Never includes the token."""
        from urllib.parse import urlparse

        return urlparse(self.url).netloc or "<unset>"

    def probe(self) -> RunnerHealth:
        """Classify the runner's state. No side effects, no spend."""
        if not self.configured:
            return RunnerHealth(
                state=RunnerState.UNAUTHORISED,
                detail=(
                    "MOLAB_M8_URL / MOLAB_M8_TOKEN are not both set; they are "
                    "owner-supplied at runtime (a session credential, not a vault "
                    "secret). A missing credential is not an availability finding"
                ),
            )

        import requests

        try:
            response = requests.get(
                f"{self.url}/",
                headers={"Authorization": f"Bearer {self._token}"},
                timeout=self.timeout_s,
            )
        except requests.Timeout:
            return RunnerHealth(
                state=RunnerState.DOWN,
                detail=f"timeout after {self.timeout_s}s contacting {self.host}",
            )
        except requests.RequestException as exc:
            # A transport-level failure is indistinguishable from an outage
            # from here, so it is classified DOWN -- the conservative direction
            # for availability, but note it still requires a human to write the
            # finding before anything escalates.
            return RunnerHealth(
                state=RunnerState.DOWN,
                detail=f"transport error contacting {self.host}: {type(exc).__name__}",
            )

        return self._classify(response.status_code)

    def _classify(self, status: int) -> RunnerHealth:
        if status == 410:
            return RunnerHealth(
                state=RunnerState.TERMINATED,
                detail=(
                    f"HTTP 410 sandbox terminated at {self.host}. The owner-supplied "
                    "session points at a retired sandbox: a CREDENTIAL problem the "
                    "owner fixes by supplying a renewed session token (approval row "
                    "3), not evidence that molab cannot carry this leg. Do not "
                    "escalate on this"
                ),
            )
        if status in (401, 403):
            return RunnerHealth(
                state=RunnerState.UNAUTHORISED,
                detail=(
                    f"HTTP {status} at {self.host}: the token was refused. A "
                    "credential problem, not an availability finding"
                ),
            )
        if status >= 500:
            return RunnerHealth(
                state=RunnerState.DOWN,
                detail=(
                    f"HTTP {status} at {self.host}: the sandbox should be live and is "
                    "not. This is the one state that can support an availability "
                    "finding -- and it still has to be written to the ledger first"
                ),
            )
        if 200 <= status < 300:
            return RunnerHealth(
                state=RunnerState.READY,
                detail=f"HTTP {status} at {self.host}",
                vram_gb=MOLAB_VRAM_GB,
            )
        return RunnerHealth(
            state=RunnerState.DOWN,
            detail=f"unexpected HTTP {status} at {self.host}",
        )

    def run(self, job: GpuJob) -> GpuResult:
        """Execute a GPU job on the sandbox.

        Raises:
            RunnerError: the runner is not usable. The message carries the
                probe's classification so the caller can tell a credential
                problem from an outage without re-probing.
        """
        health = self.probe()
        if not health.usable:
            raise RunnerError(
                f"molab is not usable for leg {job.leg.value!r}: "
                f"[{health.state.value}] {health.detail}"
            )

        started = time.monotonic()
        rows = self._execute(job)
        return GpuResult(
            leg=job.leg,
            rows=rows,
            seconds=time.monotonic() - started,
            usd=0.0,  # molab is the no-spend path; that is why it is the default
            peak_vram_gb=None,
        )

    def _execute(self, job: GpuJob) -> dict[str, tuple[float, ...]]:
        """Submit the job to the sandbox.

        Not implemented until a live sandbox exists to develop it against
        (A&D M-4, build plan T22). Raising here is deliberate: a stub that
        returned plausible feature rows would be a coding agent writing
        biological numbers, which is the one thing this codebase must never do.
        """
        raise RunnerError(
            f"molab job execution for leg {job.leg.value!r} is not implemented yet. "
            "It is developed against a live sandbox in build-plan T22; the stored "
            "sandbox is currently terminated (A&D M-4). Returning synthetic feature "
            "rows here instead would put invented biological numbers into a reported "
            "result, so this raises rather than guesses"
        )
