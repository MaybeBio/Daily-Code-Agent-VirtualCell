"""T4 — the unit/log tripwire on the permeability target.

PVR "first five things", item 3: a unit/log sanity assertion on the loaded target
column, before any training. It is the cheapest test in the whole experiment
record (seconds) and it guards the most expensive silent failure.

**What goes wrong without it.** Caco-2 apparent permeability is of order
1e-6 cm/s. TDC distributes it already log10-transformed, so the column sits
around -6 (measured range [-7.76, -3.51], A&D M-1). If TDC ever ships the linear
column instead, or if someone "helpfully" exponentiates, every downstream number
changes and *nothing breaks*: the regressor still fits, RMSE is still finite, and
the reported delta is still a number. The failure is invisible precisely because
the pipeline is robust. So the assertion lives here and runs on load.

It is deliberately a band, not an equality: real data drifts at the edges and a
too-tight bound would be a flaky test that gets deleted. The band separates the
two *hypotheses* -- "already log10" vs "linear" -- which differ by six orders of
magnitude, not by rounding.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from collections.abc import Sequence

    from chipsim_transport.corpus.ingest import CompoundRecord


class UnitError(ValueError):
    """The target column is not on the scale the pipeline assumes."""


#: Plausible band for log10(Papp / cm.s-1) in a Caco-2 panel. Wide enough to
#: absorb genuine data drift, far too narrow to admit a linear column (whose
#: values would be ~1e-6, i.e. positive and near zero).
LOG_PAPP_MIN = -10.0
LOG_PAPP_MAX = -2.0


def assert_log_papp_units(values: Sequence[float]) -> None:
    """Raise `UnitError` unless `values` look like log10 Papp in cm/s.

    Checks the two things that distinguish "already log10" from every other
    scale we might be handed: the values are negative, and they sit in the
    -10..-2 band.
    """
    if not values:
        raise UnitError("no target values to check; an empty corpus cannot be validated")

    lo, hi = min(values), max(values)

    if lo > 0:
        raise UnitError(
            f"permeability targets are all positive (min {lo:.3g}, max {hi:.3g}). "
            "log10(Papp/cm.s-1) for Caco-2 is negative (~ -6); this column looks "
            "LINEAR. Do not log it here -- find out what the source changed, "
            "because every downstream number silently depends on this scale"
        )

    if lo < LOG_PAPP_MIN or hi > LOG_PAPP_MAX:
        raise UnitError(
            f"permeability targets span [{lo:.3g}, {hi:.3g}], outside the plausible "
            f"log10(Papp/cm.s-1) band [{LOG_PAPP_MIN}, {LOG_PAPP_MAX}]. Measured on "
            "2026-12-18 the TDC column spanned [-7.76, -3.51]; a span outside the "
            "band means the source's units changed"
        )


def assert_binary_labels(values: Sequence[float]) -> None:
    """Raise `UnitError` unless `values` are a clean binary label set."""
    if not values:
        raise UnitError("no label values to check")
    distinct = sorted(set(values))
    if not set(distinct) <= {0.0, 1.0}:
        raise UnitError(
            f"efflux labels are not binary: found {distinct[:5]}... "
            "the efflux head scores ROC-AUC over {0, 1}"
        )
    if len(distinct) < 2:
        raise UnitError(f"efflux labels are all {distinct[0]}; ROC-AUC is undefined on one class")


def assert_corpus_units(records: Sequence[CompoundRecord]) -> None:
    """Run the right unit check over each task present in `records`."""
    from chipsim_transport.corpus.ingest import TASK_EFFLUX, TASK_PERMEABILITY

    perm = [r.target for r in records if r.task == TASK_PERMEABILITY]
    efflux = [r.target for r in records if r.task == TASK_EFFLUX]
    if perm:
        assert_log_papp_units(perm)
    if efflux:
        assert_binary_labels(efflux)
