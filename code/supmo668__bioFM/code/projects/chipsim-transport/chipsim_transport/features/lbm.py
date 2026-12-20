"""R2 — the Boltz-2 LBM feature arm.

Per compound, Boltz-2 co-folds the ligand against each member of the transporter
panel (A&D D-1, `features.panel`); the feature row is predicted affinity plus the
model's confidence scalars, concatenated across the panel. Rows are cached per
compound, so the corpus pass is one-shot and the surrogate trials are free.

**This arm never fabricates a number. That is its most important property.**

The GPU leg is currently blocked -- the stored molab sandbox is terminated
(A&D M-4) -- and it would be easy, and disastrous, to have this arm return
zeros, random values, or descriptor-derived stand-ins when no runner is
available. Those would be biological numbers written by a coding agent, flowing
into a reported scientific delta, and the failure would be invisible: the matrix
would have the right shape, the surrogate would fit it, the metrics would be
finite, and the report would render a comparison that means nothing.

So with no usable runner the arm returns
`FeatureBlock.unavailable(ARM_LBM, reason)`. It carries no numbers at all, the
eval harness records it as unavailable rather than scoring it, and the report
says "LBM arm not run" with the reason. That is an honest and publishable state
(R6, A&D K-1); a fabricated arm is a lie that looks like a result.

Note also what the arm does **not** do when the runner is unusable: it does not
consult the policy for an alternative. Falling back from a terminated sandbox to
Vertex would be exactly the unjustified escalation §A2.4 forbids.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from chipsim_transport.features.base import (
    ARM_LBM,
    FeatureBlock,
    FeatureError,
    distinct_compounds,
)
from chipsim_transport.runners.base import GpuJob, GpuLeg, RunnerError

if TYPE_CHECKING:
    from collections.abc import Sequence

    from numpy.typing import NDArray

    from chipsim_transport.corpus.ingest import CompoundRecord
    from chipsim_transport.features.cache import FeatureCache
    from chipsim_transport.features.panel import Panel
    from chipsim_transport.runners.policy import RunnerPolicy

#: Per panel member, in this order. Part of the cached feature contract.
PER_MEMBER_FEATURES: tuple[str, ...] = (
    "affinity_pred",
    "affinity_probability",
    "iptm",
    "complex_plddt",
)


class BoltzArm:
    """Boltz-2 occupancy/affinity features over a fixed transporter panel."""

    name = ARM_LBM

    def __init__(
        self,
        policy: RunnerPolicy,
        panel: Panel,
        cache: FeatureCache,
        *,
        leg: GpuLeg = GpuLeg.CORPUS_PASS,
    ) -> None:
        self.policy = policy
        self.panel = panel
        self.cache = cache
        self.leg = leg

    @property
    def feature_names(self) -> tuple[str, ...]:
        return self.panel.feature_names(PER_MEMBER_FEATURES)

    def featurize(self, records: Sequence[CompoundRecord]) -> FeatureBlock:
        """Return features for every record, or an UNAVAILABLE block.

        Never raises for a missing runner, and never invents a value: an
        unusable runner produces an unavailable block, which the pipeline
        reports honestly.
        """
        if not records:
            raise FeatureError("LBM arm was given no records")

        _ids, _smiles = distinct_compounds(records)
        ids = list(_ids)
        smiles = dict(zip(_ids, _smiles, strict=True))

        cached = {cid: self.cache.get(cid) for cid in ids}
        missing = [cid for cid, row in cached.items() if row is None]

        if missing:
            try:
                runner = self.policy.select(self.leg)
            except Exception as exc:  # noqa: BLE001 - becomes an honest unavailable
                return FeatureBlock.unavailable(
                    ARM_LBM, f"no runner could be selected for {self.leg.value}: {exc}"
                )

            health = runner.probe()
            if not health.usable:
                return FeatureBlock.unavailable(
                    ARM_LBM,
                    f"runner {runner.name!r} is not usable [{health.state.value}]: {health.detail}",
                )

            job = GpuJob(
                leg=self.leg,
                payload={
                    "model": "boltz2",
                    "panel": [
                        {"gene": m.gene, "accession": m.accession, "sequence": m.sequence}
                        for m in self.panel.members
                    ],
                    "ligands": {cid: smiles[cid] for cid in missing},
                    "features": list(PER_MEMBER_FEATURES),
                },
                compound_ids=tuple(missing),
            )

            try:
                result = runner.run(job)
            except RunnerError as exc:
                return FeatureBlock.unavailable(
                    ARM_LBM, f"{self.leg.value} failed on runner {runner.name!r}: {exc}"
                )

            width = len(self.feature_names)
            for cid, row in result.rows.items():
                values = np.asarray(row, dtype=float)
                if values.shape != (width,):
                    raise FeatureError(
                        f"runner returned {values.shape} features for {cid!r}, expected "
                        f"({width},) -- one block of {len(PER_MEMBER_FEATURES)} per "
                        f"panel member across {len(self.panel.members)} members"
                    )
                self.cache.put(cid, values)
                cached[cid] = values

            still_missing = [cid for cid, row in cached.items() if row is None]
            if still_missing:
                return FeatureBlock.unavailable(
                    ARM_LBM,
                    f"{len(still_missing)} compound(s) came back without features, "
                    f"e.g. {still_missing[:3]}. Reporting the arm as unavailable "
                    "rather than imputing the gaps",
                )

        # Narrowed explicitly rather than cast: every id is known present by
        # this point, and building the list this way lets the type checker see
        # it instead of being told to trust us.
        rows: list[NDArray] = []
        for cid in ids:
            row = cached[cid]
            if row is None:
                return FeatureBlock.unavailable(
                    ARM_LBM, f"no features for compound {cid!r} after the GPU pass"
                )
            rows.append(row)

        matrix = np.vstack(rows)
        return FeatureBlock(
            arm=ARM_LBM,
            compound_ids=tuple(ids),
            matrix=matrix,
            feature_names=self.feature_names,
        )
