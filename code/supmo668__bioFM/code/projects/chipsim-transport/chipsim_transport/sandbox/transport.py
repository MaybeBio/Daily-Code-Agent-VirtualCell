"""R4 — the time-evolving transport sandbox over the learned surrogate.

This is what makes the deliverable a *simulation sandbox* (the board's framing A)
rather than a regression score with a chart: a drug and a barrier go in, a time
course comes out.

**The model.** Two well-mixed compartments separated by a membrane of area `A`:
apical (donor, volume `V_a`) and basolateral (receiver, `V_b`). Flux across the
membrane is proportional to the concentration difference, with `Papp` the
constant of proportionality:

    J      = Papp * A * (C_a - C_b) * f(efflux)        [amount / time]
    dC_a/dt = -J / V_a
    dC_b/dt = +J / V_b

**Where the biology comes from.** `Papp` and `efflux_propensity` come from the
trained surrogate; the geometry comes from a provenance-tagged config. No
constant in this module is a biological number -- the efflux modulation is a
stated, dimensionless model choice (below), not a measured quantity.

**The efflux term, stated plainly because it is the one modelling liberty here.**
P-glycoprotein pumps substrate back toward the apical side, so a compound with
high efflux propensity should show reduced net apical-to-basolateral transport.
We model that as a multiplicative reduction of the net flux,
`f(efflux) = 1 - efflux_propensity`, which is the simplest form with the right
qualitative behaviour: no efflux leaves transport unchanged, total efflux
abolishes it. It is **not** calibrated against any measured efflux ratio -- doing
so would require the bidirectional data framing B was rejected for. Any claim
built on this term has to say that, and `report.py` does.

**Why an explicit integrator rather than a closed form.** The two-compartment
linear system does have an analytic solution, and for constant `Papp` that would
be exact and faster. The sandbox steps explicitly because the point of a sandbox
is that you can change things mid-run -- a time-varying dose, a barrier that
tightens -- and a closed form quietly stops being valid when you do. The
step-size guard below keeps the explicit scheme honest.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from chipsim_transport.sandbox.barrier import BarrierParams


class SandboxError(ValueError):
    """The simulation was asked for something it cannot do faithfully."""


@dataclass(frozen=True)
class TransportTrace:
    """A time course from `simulate`."""

    times_s: tuple[float, ...]
    c_apical: tuple[float, ...]
    c_basolateral: tuple[float, ...]
    barrier: BarrierParams
    """Carried so that conservation is well defined -- see `total_amount`."""

    @property
    def total_amount(self) -> tuple[float, ...]:
        """Total substance in the system at each step, in umol.

        Note this is **amount**, not concentration. With unequal compartment
        volumes concentration is not conserved, so asserting on the sum of
        concentrations would be asserting something false and would fail on any
        realistic Transwell geometry.
        """
        va = self.barrier.volume_apical_ml
        vb = self.barrier.volume_basolateral_ml
        return tuple(
            a * va + b * vb for a, b in zip(self.c_apical, self.c_basolateral, strict=True)
        )

    def assert_mass_conserved(self, *, rtol: float = 1e-6) -> None:
        """Raise unless total amount is constant to `rtol`.

        Nothing in this model creates or destroys substance, so a drift here
        means the integrator is wrong -- which would otherwise show up only as a
        subtly wrong transport curve.
        """
        amounts = self.total_amount
        if not amounts:
            raise SandboxError("empty trace has no mass to conserve")
        first = amounts[0]
        if first == 0:
            if any(abs(a) > rtol for a in amounts):
                raise SandboxError("mass appeared in a system that started empty")
            return
        worst = max(abs(a - first) / abs(first) for a in amounts)
        if worst > rtol:
            raise SandboxError(
                f"total amount drifted by {worst:.3e} (rtol {rtol:.1e}); the "
                "integrator is not conserving mass"
            )

    @property
    def equilibrium_fraction(self) -> float:
        """How far toward equilibrium the system got, in [0, 1]."""
        va = self.barrier.volume_apical_ml
        vb = self.barrier.volume_basolateral_ml
        equilibrium = self.total_amount[0] / (va + vb)
        if equilibrium == 0:
            return 1.0
        start_gap = abs(self.c_apical[0] - equilibrium)
        if start_gap == 0:
            return 1.0
        end_gap = abs(self.c_apical[-1] - equilibrium)
        return float(1.0 - end_gap / start_gap)


def simulate(
    papp_cm_s: float,
    efflux_propensity: float,
    barrier: BarrierParams,
    *,
    dose_uM: float,
    duration_s: float,
    dt_s: float,
) -> TransportTrace:
    """Step the two-compartment transport model forward.

    Args:
        papp_cm_s: apparent permeability, cm/s (linear scale, not log10).
        efflux_propensity: predicted efflux probability in [0, 1].
        barrier: provenance-tagged geometry.
        dose_uM: initial apical concentration.
        duration_s / dt_s: total time and step.

    Raises:
        SandboxError: on invalid inputs, or a step too large to integrate
            stably -- which would otherwise produce an oscillating or
            negative-concentration curve that still looks like a result.
    """
    if papp_cm_s < 0:
        raise SandboxError(f"papp_cm_s must be non-negative, got {papp_cm_s}")
    if not 0.0 <= efflux_propensity <= 1.0:
        raise SandboxError(f"efflux_propensity must be in [0, 1], got {efflux_propensity}")
    if dt_s <= 0 or duration_s <= 0:
        raise SandboxError(f"duration_s and dt_s must be positive, got {duration_s}, {dt_s}")
    if dose_uM < 0:
        raise SandboxError(f"dose_uM must be non-negative, got {dose_uM}")

    va = barrier.volume_apical_ml
    vb = barrier.volume_basolateral_ml
    area = barrier.area_cm2

    # Permeability-area product, in mL/s: cm/s * cm^2 = cm^3/s = mL/s.
    pa = papp_cm_s * area * (1.0 - efflux_propensity)

    # Explicit Euler is stable only while dt * pa * (1/Va + 1/Vb) < 1. Past
    # that the concentrations oscillate and can go negative while still
    # producing a plausible-looking array, so refuse rather than return it.
    rate = pa * (1.0 / va + 1.0 / vb)
    if rate * dt_s > 1.0:
        raise SandboxError(
            f"dt_s={dt_s} is too large to integrate stably for this permeability "
            f"(relaxation rate {rate:.3e} /s). Use dt_s < {1.0 / rate:.3e} s. A larger "
            "step yields an oscillating, possibly negative curve that still looks "
            "like a transport result"
        )

    n_steps = round(duration_s / dt_s)
    times = [0.0]
    ca = [float(dose_uM)]
    cb = [0.0]

    for step in range(1, n_steps + 1):
        flux = pa * (ca[-1] - cb[-1])  # umol/s per uM, i.e. amount rate
        ca.append(ca[-1] - flux * dt_s / va)
        cb.append(cb[-1] + flux * dt_s / vb)
        times.append(step * dt_s)

    return TransportTrace(
        times_s=tuple(times),
        c_apical=tuple(ca),
        c_basolateral=tuple(cb),
        barrier=barrier,
    )
