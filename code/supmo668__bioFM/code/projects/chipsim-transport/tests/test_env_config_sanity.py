"""P1.4 — shipped-config sanity (A&D §2.2; PVR first-five item 3 analogue).

A module test (not a new implementation) pinning that the shipped `env.yaml`:

* loads;
* states the intestinal->lung transfer gap in its `limitation` (R2); and
* carries a `dt_s` the sandbox can integrate **stably at the band's worst-case
  Papp** -- the stability guard `rate*dt_s <= 1` depends on the predicted `papp`,
  which does not exist at config-load, so the check is against the documented
  maximum-plausible `papp` (`10**LOG_PAPP_MAX`, the widest the log-units tripwire
  admits), not a live prediction.

It fails if the limitation is empty/off-topic or `dt_s` is unstable at that Papp.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from chipsim_transport.corpus.units import LOG_PAPP_MAX
from chipsim_transport.env.config import EnvConfig
from chipsim_transport.sandbox.transport import SandboxError, simulate

MODULE_ROOT = Path(__file__).resolve().parents[1]

#: Worst case for the stability guard: the highest Papp the log-units band admits
#: (10**LOG_PAPP_MAX) with zero efflux, which maximises the flux rate. A dt_s
#: stable here is stable for every physically-admissible prediction.
WORST_CASE_PAPP_CM_S = 10.0**LOG_PAPP_MAX


def _config() -> EnvConfig:
    return EnvConfig.build(module_root=MODULE_ROOT, fetch=lambda a: "MELEEACDEFGHIK")


def test_shipped_config_loads() -> None:
    cfg = _config()
    assert cfg.dt_s > 0
    assert cfg.duration_s > cfg.dt_s


def test_limitation_names_the_intestinal_to_lung_gap() -> None:
    limitation = _config().limitation.lower()
    assert "intestinal" in limitation
    assert "lung" in limitation


def test_dt_s_is_stable_at_the_worst_case_papp() -> None:
    cfg = _config()
    # Must NOT raise: the shipped dt_s integrates the worst-case Papp stably.
    trace = simulate(
        WORST_CASE_PAPP_CM_S,
        0.0,
        cfg.barrier,
        dose_uM=cfg.dose_uM,
        duration_s=cfg.dt_s * 2,
        dt_s=cfg.dt_s,
    )
    trace.assert_mass_conserved()


def test_an_unstable_dt_s_would_be_caught() -> None:
    """The guard is real: a grossly too-large dt_s at the worst-case Papp raises."""
    cfg = _config()
    with pytest.raises(SandboxError):
        simulate(
            WORST_CASE_PAPP_CM_S,
            0.0,
            cfg.barrier,
            dose_uM=cfg.dose_uM,
            duration_s=1.0e9,
            dt_s=1.0e9,
        )
