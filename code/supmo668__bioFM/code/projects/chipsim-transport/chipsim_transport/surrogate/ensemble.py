"""R2 / U1 — the bagged surrogate ensemble that makes within-ensemble spread real.

A&D D-2 (refined at review, approval row 9): within-ensemble uncertainty is a
**bagged** K-member ensemble, not a seed-only one. The inherited sklearn
estimators are deterministic in `random_state` at their defaults
(`GradientBoosting*` with `subsample=1.0`/`max_features=None`; `Ridge`/
`LogisticRegression`), so K members that differ only by seed are byte-identical
and the between-member SD would be identically zero -- a vacuous uncertainty
(confirmed empirically by both A&D reviewers, K-3b). So each member is fit on an
**independent bootstrap resample of `split.train`** with the GBT members
configured `subsample < 1.0` (and optionally a random `max_features`), which
makes `random_state` load-bearing and the spread genuinely non-zero.

Two integrity rules hold by construction:

* **M6/M7 — every member is fit on the train fold only.** The bootstrap draws
  from `split.train`; `val` and `held_out` are carried through untouched and no
  member ever fits on them. There is no `select_on`: selection stays
  single-model on the validation fold (`TransportSurrogate.select_on`), so the
  ensemble cannot smuggle a held-out fit.
* **§A3 — no synthetic block.** `fit` refuses a synthetic feature block up front
  (`SyntheticDataError`), exactly as the landed `score()`/`EvalHarness` does, so
  no agent-invented feature can be fit into a prediction -- the same refusal also
  guards `reset` and the eval harness.

The bootstrap is applied at the **records** level, not by duplicating ids in the
split: `TransportSurrogate._xy` deduplicates ids via a set, so repeating an id in
`split.train` would not actually resample the regression rows. Repeating a
compound's *records* does, because `_xy` iterates the records sequence. The
resampled split's `train` carries the same multiplicities so the fold's scaler
(M6) is fit on the bootstrap sample too.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from chipsim_transport.corpus.ingest import TASK_EFFLUX
from chipsim_transport.corpus.split import Split
from chipsim_transport.env.outcome import EnsemblePrediction
from chipsim_transport.eval.harness import SyntheticDataError
from chipsim_transport.surrogate.model import Head, SurrogateError, TransportSurrogate

if TYPE_CHECKING:
    from collections.abc import Sequence

    from chipsim_transport.corpus.ingest import CompoundRecord
    from chipsim_transport.features.base import FeatureBlock
    from chipsim_transport.surrogate.model import TrainedSurrogate

#: ddof for the between-member SD. 1 because the K members are a sample of the
#: model-set variation, not its population (mirrors `ArmScore.spread`).
_SD_DDOF = 1


def _efflux_is_separable(records: Sequence[CompoundRecord]) -> bool:
    """True if the efflux rows carry >= 2 distinct labels (a classifier can fit).

    On a bootstrap resample a tiny efflux fold can collapse to one class; the GBT
    classifier then refuses to fit. A member in that case trains the permeability
    head only.
    """
    labels = {r.target for r in records if r.task == TASK_EFFLUX}
    return len(labels) >= 2


class SurrogateEnsemble:
    """K bagged `TransportSurrogate`, reporting mean + between-member SD (U1)."""

    def __init__(self, members: Sequence[TrainedSurrogate], *, seed: int) -> None:
        if len(members) < 2:
            raise SurrogateError(
                f"an ensemble needs at least K=2 members to carry a between-member "
                f"SD, got {len(members)}"
            )
        self._members = tuple(members)
        self.seed = seed

    @property
    def n_members(self) -> int:
        return len(self._members)

    @classmethod
    def fit(
        cls,
        block: FeatureBlock,
        records: Sequence[CompoundRecord],
        split: Split,
        *,
        model: str,
        seed: int,
        k: int,
        subsample: float | None = None,
        max_features: float | str | None = None,
    ) -> SurrogateEnsemble:
        """Fit K members, each on an independent bootstrap resample of `split.train`.

        Raises:
            SurrogateError: K < 2, or no training compounds present in `block`.
        """
        if k < 2:
            raise SurrogateError(
                f"ensemble_size must be >= 2 to carry a between-member SD, got k={k}"
            )

        # §A3 — no synthetic block. The fit `reset` runs refuses a synthetic
        # block exactly as the landed `score()`/`EvalHarness` does, so no
        # agent-invented feature can be fit into a prediction (the integrity
        # spine, A&D §A3). Checked here, before any member is built, so the
        # refusal does not depend on a member estimator incidentally rejecting it.
        if block.synthetic:
            raise SyntheticDataError(
                f"arm {block.arm!r} carries synthetic features. Synthetic data may "
                "reach a test and may never reach a result: fitting it would put an "
                "agent-invented biological number into a prediction (§A3)"
            )

        present = set(block.compound_ids)
        train_ids = [cid for cid in split.train if cid in present]
        if not train_ids:
            raise SurrogateError("no training compounds present in this feature block")

        by_id: dict[str, list[CompoundRecord]] = {}
        for record in records:
            by_id.setdefault(record.compound_id, []).append(record)

        members: list[TrainedSurrogate] = []
        for i in range(k):
            # Deterministic per-member seed + bootstrap stream, reproducible for
            # a given `seed` (R5): the same config+seed rebuilds the same K
            # members. Two independent substreams so the estimator's
            # random_state and the bootstrap draw do not shadow each other.
            child = np.random.SeedSequence([int(seed), i])
            member_seed = int(child.generate_state(1, dtype=np.uint32)[0] % np.uint32(2**31 - 1))
            boot_rng = np.random.default_rng(np.random.SeedSequence([int(seed), i, 7]))

            draw = boot_rng.integers(0, len(train_ids), size=len(train_ids))
            sampled_ids = [train_ids[j] for j in draw]
            resampled_records = [rec for cid in sampled_ids for rec in by_id.get(cid, ())]
            # A bootstrap resample can draw a single efflux class (likely only on a
            # tiny fold; essentially impossible on the real anchor corpus). The
            # efflux GBT classifier needs >= 2 classes, so a degenerate member
            # models passive transport only (no efflux head) -- the engine's own
            # "report zero propensity rather than guess" semantics -- rather than
            # crashing. The perm head (which U1's log_papp_sd is about) is
            # unaffected.
            if not _efflux_is_separable(resampled_records):
                resampled_records = [r for r in resampled_records if r.task != TASK_EFFLUX]
            boot_split = Split(
                train=tuple(sampled_ids),
                val=split.val,
                held_out=split.held_out,
            )
            member = TransportSurrogate(
                model=model,
                seed=member_seed,
                subsample=subsample,
                max_features=max_features,
            ).fit(block, resampled_records, boot_split)
            members.append(member)

        return cls(members, seed=seed)

    def predict(
        self,
        block: FeatureBlock,
        compound_ids: Sequence[str],
    ) -> list[EnsemblePrediction]:
        """Per-compound mean + between-member SD over the K members (U1)."""
        ids = list(compound_ids)
        # [k x n] for each head, in the order `compound_ids` was given.
        log_papp = np.empty((self.n_members, len(ids)), dtype=float)
        efflux = np.empty((self.n_members, len(ids)), dtype=float)
        has_efflux = np.empty(self.n_members, dtype=bool)
        for m, member in enumerate(self._members):
            preds = member.predict(block, ids)
            log_papp[m] = [p.log_papp for p in preds]
            efflux[m] = [p.efflux_propensity for p in preds]
            has_efflux[m] = member.has(Head.EFFLUX)

        log_mean = log_papp.mean(axis=0)
        log_sd = log_papp.std(axis=0, ddof=_SD_DDOF)

        # U1 — aggregate efflux only over members that actually trained an efflux
        # head. An abstaining member (single-class bootstrap fold; see `fit`)
        # carries no efflux head and `TrainedSurrogate.predict` returns a sentinel
        # `0.0` for it (model.py). Averaging that sentinel into the reader-facing
        # within-ensemble efflux spread would bias `eff_mean` toward zero and turn
        # `eff_sd` into a measure of abstention rather than model disagreement, so
        # it is masked out. With fewer than two contributing members there is no
        # between-member spread to report (SD 0.0); with none, the ensemble reports
        # zero propensity -- the same "report zero rather than guess" semantics a
        # single efflux-less member already applies. The permeability head (which
        # every member carries) is unaffected, as is `n_members`, the bagged size.
        eff_contrib = efflux[has_efflux]  # [k_eff x n]
        if eff_contrib.shape[0] == 0:
            eff_mean = np.zeros(len(ids), dtype=float)
            eff_sd = np.zeros(len(ids), dtype=float)
        elif eff_contrib.shape[0] == 1:
            eff_mean = eff_contrib[0]
            eff_sd = np.zeros(len(ids), dtype=float)
        else:
            eff_mean = eff_contrib.mean(axis=0)
            eff_sd = eff_contrib.std(axis=0, ddof=_SD_DDOF)

        return [
            EnsemblePrediction(
                log_papp_mean=float(log_mean[j]),
                log_papp_sd=float(log_sd[j]),
                papp_cm_s_mean=float(10.0 ** log_mean[j]),
                efflux_propensity_mean=float(eff_mean[j]),
                efflux_propensity_sd=float(eff_sd[j]),
                n_members=self.n_members,
            )
            for j in range(len(ids))
        ]
