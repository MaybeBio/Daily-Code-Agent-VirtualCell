"""The episode snapshot the five verbs pass around (A&D §2.3, §A1).

`EpisodeState` is an immutable snapshot: `reset` builds the first one, `step`
returns a new one with the trajectory advanced, and `observe` returns the
current one unchanged. It carries the frozen ensemble prediction (U1), the
mandatory `limitation`, and the compound's `fold_status` so an in-sample read is
never silently presented as an out-of-sample prediction (A&D §2.3 step 3; the
normal use is a `novel` candidate).

The trajectory is held as the three aligned tuples the reused
`sandbox.TransportTrace` produces (`times_s`, `c_apical`, `c_basolateral`), so
the environment stores exactly what the landed sandbox returns and no second
representation of the time course (S7).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from chipsim_transport.env.outcome import EnsemblePrediction

#: `EpisodeState.fold_status` values: where the episode compound sits relative
#: to the frozen corpus split. `novel` is the normal case (a candidate the
#: surrogate never saw); the others flag an in-sample read.
FOLD_TRAIN = "train"
FOLD_VAL = "val"
FOLD_HELD_OUT = "held_out"
FOLD_NOVEL = "novel"
FOLD_STATUSES = (FOLD_TRAIN, FOLD_VAL, FOLD_HELD_OUT, FOLD_NOVEL)


@dataclass(frozen=True)
class EpisodeState:
    """One episode's current state: inputs, prediction (U1), limitation, trajectory."""

    compound_id: str
    smiles: str
    dose_uM: float
    prediction: EnsemblePrediction
    limitation: str
    fold_status: str
    seed: int
    config_digest: str
    n_steps: int
    times_s: tuple[float, ...]
    c_apical: tuple[float, ...]
    c_basolateral: tuple[float, ...]

    def __post_init__(self) -> None:
        if self.fold_status not in FOLD_STATUSES:
            from chipsim_transport.env.outcome import EnvError

            raise EnvError(f"fold_status must be one of {FOLD_STATUSES}, got {self.fold_status!r}")
        if not self.limitation or not self.limitation.strip():
            from chipsim_transport.env.outcome import EnvError

            raise EnvError(
                "an EpisodeState needs a non-empty limitation: the intestinal->lung "
                "gap is on every result surface (R2), observe() included"
            )
        n = len(self.times_s)
        if len(self.c_apical) != n or len(self.c_basolateral) != n:
            from chipsim_transport.env.outcome import EnvError

            raise EnvError(
                f"trajectory arrays are misaligned: times_s={n}, "
                f"c_apical={len(self.c_apical)}, c_basolateral={len(self.c_basolateral)}"
            )

    @property
    def c_apical_now(self) -> float:
        """Current apical concentration (uM)."""
        return self.c_apical[-1]

    @property
    def c_basolateral_now(self) -> float:
        """Current basolateral concentration (uM)."""
        return self.c_basolateral[-1]
