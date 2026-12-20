"""The feature-arm contract shared by the LBM arm and its fallback.

`FeatureBlock.synthetic` is the load-bearing field here, and it is worth being
explicit about why a boolean flag is doing integrity work.

This workstream creates a hazard the earlier ones did not. The GPU leg is
blocked (A&D M-4), and the test suite has to exercise the LBM arm before Boltz-2
can run. The tempting move -- have the arm return plausible-looking numbers when
no GPU is available -- would be a coding agent writing biological numbers that
flow into a reported scientific delta. That is precisely what the project's
standing constraint forbids, and it would be invisible: the numbers would be the
right shape, the model would fit, and the report would render.

So the rule is: **synthetic data may reach a test and may never reach a result.**

* Test fixtures set `synthetic=True` freely.
* `EvalHarness.score()` raises on a synthetic block.
* `render_report()` raises on a synthetic block.
* A real arm with no runner returns `status=UNAVAILABLE` -- it never fabricates,
  and it never sets `synthetic`.

An unavailable arm makes the run report "LBM arm not run", which is an honest and
publishable state. A fabricated arm makes it report a lie.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import StrEnum
from typing import TYPE_CHECKING, Protocol

import numpy as np

if TYPE_CHECKING:
    from collections.abc import Sequence

    from numpy.typing import NDArray

    from chipsim_transport.corpus.ingest import CompoundRecord


class FeatureError(RuntimeError):
    """An arm could not produce features."""


class ArmStatus(StrEnum):
    OK = "ok"
    UNAVAILABLE = "unavailable"


ARM_FALLBACK = "fallback"
ARM_LBM = "lbm"


@dataclass(frozen=True)
class FeatureBlock:
    """A feature matrix for one arm over one set of compounds."""

    arm: str
    compound_ids: tuple[str, ...]
    matrix: NDArray = field(repr=False)
    feature_names: tuple[str, ...] = ()
    status: ArmStatus = ArmStatus.OK
    synthetic: bool = False
    reason: str | None = None

    def __post_init__(self) -> None:
        if self.status is ArmStatus.UNAVAILABLE:
            if not self.reason:
                raise FeatureError(
                    f"arm {self.arm!r} is UNAVAILABLE without a reason. The reason is "
                    "what the report shows the owner instead of a number, so it is "
                    "not optional"
                )
            return

        if self.matrix.ndim != 2:
            raise FeatureError(
                f"arm {self.arm!r}: feature matrix must be 2-D, got shape {self.matrix.shape}"
            )
        if self.matrix.shape[0] != len(self.compound_ids):
            raise FeatureError(
                f"arm {self.arm!r}: {self.matrix.shape[0]} feature rows for "
                f"{len(self.compound_ids)} compounds. A row/id misalignment silently "
                "trains the model on the wrong labels"
            )
        if self.feature_names and self.matrix.shape[1] != len(self.feature_names):
            raise FeatureError(
                f"arm {self.arm!r}: {self.matrix.shape[1]} columns for "
                f"{len(self.feature_names)} feature names"
            )
        if len(set(self.compound_ids)) != len(self.compound_ids):
            raise FeatureError(
                f"arm {self.arm!r}: duplicate compound ids in a feature block; "
                "row_for would be ambiguous"
            )

    @property
    def available(self) -> bool:
        return self.status is ArmStatus.OK

    @classmethod
    def unavailable(cls, arm: str, reason: str) -> FeatureBlock:
        """An arm that could not run. Carries no numbers at all, by construction."""
        return cls(
            arm=arm,
            compound_ids=(),
            matrix=np.empty((0, 0)),
            feature_names=(),
            status=ArmStatus.UNAVAILABLE,
            reason=reason,
        )

    def row_for(self, compound_id: str) -> NDArray:
        try:
            return self.matrix[self.compound_ids.index(compound_id)]
        except ValueError as exc:
            raise FeatureError(
                f"arm {self.arm!r} has no features for compound {compound_id!r}"
            ) from exc

    def subset(self, compound_ids: Sequence[str]) -> NDArray:
        """Rows for `compound_ids`, in the order given.

        Used to build a fold's design matrix. Going through this method rather
        than slicing by position is what keeps ids and rows aligned when a fold
        is a subset in a different order.
        """
        if not self.available:
            raise FeatureError(f"arm {self.arm!r} is unavailable: {self.reason}")
        index = {cid: i for i, cid in enumerate(self.compound_ids)}
        missing = [c for c in compound_ids if c not in index]
        if missing:
            raise FeatureError(
                f"arm {self.arm!r} is missing {len(missing)} compound(s), e.g. {missing[:3]}"
            )
        return self.matrix[[index[c] for c in compound_ids]]


class FeatureArm(Protocol):
    """Both arms satisfy this, so the pipeline never special-cases one."""

    name: str

    def featurize(self, records: Sequence[CompoundRecord]) -> FeatureBlock: ...


def distinct_compounds(
    records: Sequence[CompoundRecord],
) -> tuple[tuple[str, ...], tuple[str, ...]]:
    """Reduce records to distinct compounds, in first-seen order.

    A molecule measured in both source sets arrives as two records -- one
    permeability row, one efflux row -- but features are a function of the
    molecule, not of the measurement. Without this, an arm emits two identical
    rows for one compound (which `FeatureBlock` refuses, since `row_for` would
    be ambiguous) and the LBM arm would pay for the same structure twice on
    the GPU.

    Returns:
        `(compound_ids, smiles)`, aligned and de-duplicated.
    """
    seen: dict[str, str] = {}
    for record in records:
        seen.setdefault(record.compound_id, record.smiles)
    return tuple(seen), tuple(seen.values())
