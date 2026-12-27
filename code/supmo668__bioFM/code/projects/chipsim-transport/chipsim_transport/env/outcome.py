"""Typed outcomes of the five-verb environment (A&D §2.1).

Every surface a reader sees carries two things the design will not let it omit:
the honest **within-ensemble** uncertainty (U1, A&D §A2) and the mandatory
intestinal->lung `limitation` (R2). They are fields on the frozen dataclasses
here, so a result that drops either one cannot be constructed.

`uncertainty_kind` is pinned to the literal ``"within_ensemble"`` so no caller
can quietly relabel U1 as "the epistemic uncertainty" (A&D §A2, K-3). The two
spreads (`log_papp_sd`, `efflux_propensity_sd`) are the between-member SD of the
bagged ensemble, never the across-seed delta spread (U2), which lives on
`Delta`.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from chipsim_transport.eval.harness import Delta
    from chipsim_transport.runners.base import GpuLeg

#: The one value `EnsemblePrediction.uncertainty_kind` may take. A fixed literal
#: so U1 cannot be silently relabelled "the epistemic uncertainty" (A&D §A2).
UNCERTAINTY_WITHIN_ENSEMBLE = "within_ensemble"


class EnvError(RuntimeError):
    """The environment was asked for something it cannot do faithfully."""


class MalformedCompoundError(EnvError):
    """`reset` was given a SMILES the corpus loader cannot canonicalise (R1).

    A subclass of `EnvError` so a caller can catch either the broad env failure
    or this specific one, and so the sealed suite asserts the env's *own* typed
    error rather than the engine's `CorpusError`.
    """


@dataclass(frozen=True)
class EnsemblePrediction:
    """A single compound's prediction with its within-ensemble spread (U1).

    The mean and the between-member SD over the ``n_members`` bagged surrogates
    (A&D §5.1). The SD is U1: *how much do equally-valid models of this corpus
    disagree about this compound?* -- not the pipeline's across-seed delta spread
    (U2). `papp_cm_s_mean` is the linear-scale mean (`10**log_papp_mean`, A&D
    §2.1), a frozen field supplied at construction; the one place the conversion
    happens is the ensemble's `predict`.
    """

    log_papp_mean: float
    log_papp_sd: float
    papp_cm_s_mean: float
    efflux_propensity_mean: float
    efflux_propensity_sd: float
    n_members: int
    uncertainty_kind: str = UNCERTAINTY_WITHIN_ENSEMBLE

    def __post_init__(self) -> None:
        if self.log_papp_sd < 0 or self.efflux_propensity_sd < 0:
            raise EnvError(
                f"between-member SD must be non-negative, got log_papp_sd="
                f"{self.log_papp_sd}, efflux_propensity_sd={self.efflux_propensity_sd}"
            )
        if self.n_members < 2:
            raise EnvError(
                f"an ensemble prediction needs at least 2 members to carry a "
                f"between-member SD, got n_members={self.n_members}"
            )
        if self.uncertainty_kind != UNCERTAINTY_WITHIN_ENSEMBLE:
            raise EnvError(
                f"uncertainty_kind must be {UNCERTAINTY_WITHIN_ENSEMBLE!r} (U1 is a "
                f"within-ensemble structural variance, never 'the epistemic "
                f"uncertainty', A&D §A2), got {self.uncertainty_kind!r}"
            )


@dataclass(frozen=True)
class TransportOutcome:
    """What `score()` returns: the trajectory summary + U1 + the limitation.

    `anchor_delta` is populated only when `score(include_anchor=True)` ran the
    frozen-anchor evaluation **and both arms scored** (A&D §2.3/§6). While the
    LBM arm is `UNAVAILABLE` (pre-Phase-5) it is `None` -- an honest non-result,
    never a fabricated number (R3, §A3).
    """

    prediction: EnsemblePrediction
    equilibrium_fraction: float
    basolateral_exposure: float
    limitation: str
    seed: int
    config_digest: str
    anchor_delta: Delta | None = None

    def __post_init__(self) -> None:
        if not self.limitation or not self.limitation.strip():
            raise EnvError(
                "a TransportOutcome needs a non-empty limitation: the "
                "intestinal->lung transfer gap is stated on every result surface "
                "(R2), so a result cannot be constructed without it"
            )


class TokenRenewalRequired(RuntimeError):
    """A GPU leg met a stale molab session (410/401/403) and must pause (D-3).

    Carries only the sandbox `host` (netloc) and the `leg` -- **never the
    token** (R6, §7). The environment turns it into an owner-renewal prompt and
    an `UNAVAILABLE` LBM block; it is not an availability finding and never
    escalates to Vertex.
    """

    def __init__(self, *, host: str, leg: GpuLeg) -> None:
        self.host = host
        self.leg = leg
        super().__init__(
            f"molab session for leg {leg.value!r} needs a renewed owner-supplied "
            f"token at {host}; the LBM arm is UNAVAILABLE until it is renewed. This "
            "is a credential refresh, not an availability finding, and never escalates"
        )
