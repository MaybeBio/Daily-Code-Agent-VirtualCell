"""P3.2 — the molab pause-and-prompt seam (A&D §2.5, §7, D-3; approval row 3).

A stale session (410/401/403) PAUSES the GPU leg and surfaces a
`TokenRenewalRequired` (host netloc + leg, never the token) plus an UNAVAILABLE
LBM block; it writes no ledger finding, reads no vault, and never constructs a
`VertexRunner`. A genuine 5xx still classifies DOWN. No probe/error string names
Infisical (the owner-renewal framing of approval row 3).
"""

from __future__ import annotations

import inspect
from pathlib import Path

import pytest

from chipsim_transport.env.config import EnvConfig
from chipsim_transport.env.environment import TransportEnv
from chipsim_transport.env.outcome import TokenRenewalRequired
from chipsim_transport.runners.base import GpuLeg, RunnerHealth, RunnerState
from chipsim_transport.runners.molab import MolabRunner

MODULE_ROOT = Path(__file__).resolve().parents[1]


def _env() -> TransportEnv:
    cfg = EnvConfig.build(module_root=MODULE_ROOT, fetch=lambda a: "MELEEACDEFGHIK")
    return TransportEnv.configure(cfg)


class _FakeRunner:
    def __init__(self, state: RunnerState) -> None:
        self._state = state
        self.host = "sandbox.sb.molab.run"

    def probe(self) -> RunnerHealth:
        return RunnerHealth(
            state=self._state, detail=f"simulated {self._state.value} at {self.host}"
        )


@pytest.mark.parametrize("state", [RunnerState.TERMINATED, RunnerState.UNAUTHORISED])
def test_stale_session_pauses_with_renewal_and_unavailable_block(state) -> None:
    renewal, block = _env().resolve_lbm_session(_FakeRunner(state), GpuLeg.CORPUS_PASS)
    assert isinstance(renewal, TokenRenewalRequired)
    assert renewal.host == "sandbox.sb.molab.run"
    assert renewal.leg is GpuLeg.CORPUS_PASS
    assert not hasattr(renewal, "token")  # the token is never carried
    assert block is not None and not block.available
    assert "Infisical" not in (block.reason or "")


def test_down_is_not_a_renewal_but_still_unavailable() -> None:
    renewal, block = _env().resolve_lbm_session(_FakeRunner(RunnerState.DOWN), GpuLeg.CORPUS_PASS)
    assert renewal is None  # a genuine outage is not a credential renewal
    assert block is not None and not block.available


def test_ready_session_lets_the_caller_run_the_lbm_leg() -> None:
    renewal, block = _env().resolve_lbm_session(_FakeRunner(RunnerState.READY), GpuLeg.SANITY_PROBE)
    assert renewal is None and block is None


def test_classify_410_terminated_401_unauth_5xx_down() -> None:
    r = MolabRunner(url="https://x.sb.molab.run", token="t")
    assert r._classify(410).state is RunnerState.TERMINATED
    assert r._classify(401).state is RunnerState.UNAUTHORISED
    assert r._classify(503).state is RunnerState.DOWN
    # Only DOWN justifies a finding; a stale session never does.
    assert r._classify(410).justifies_finding is False
    assert r._classify(401).justifies_finding is False
    assert r._classify(503).justifies_finding is True


def test_no_probe_or_error_string_names_infisical() -> None:
    r = MolabRunner(url="https://x.sb.molab.run", token="t")
    assert "Infisical" not in r._classify(410).detail
    assert "Infisical" not in r._classify(401).detail
    assert "Infisical" not in MolabRunner(url="", token="").probe().detail
    # The whole module is scrubbed (approval row 3): no owner is ever pointed at
    # a vault the design does not use.
    assert "Infisical" not in inspect.getsource(MolabRunner)
    import chipsim_transport.runners.molab as molab_mod

    assert "Infisical" not in inspect.getsource(molab_mod)


def test_token_never_leaks_in_classification_or_renewal() -> None:
    r = MolabRunner(url="https://x.sb.molab.run", token="SECRET-TOKEN")
    assert "SECRET-TOKEN" not in r._classify(410).detail
    renewal = TokenRenewalRequired(host=r.host, leg=GpuLeg.CORPUS_PASS)
    assert "SECRET-TOKEN" not in str(renewal)
