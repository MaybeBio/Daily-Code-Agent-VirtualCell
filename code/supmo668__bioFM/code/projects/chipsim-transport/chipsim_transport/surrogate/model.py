"""R4 — the transport surrogate the sandbox steps over.

Two heads over one feature block: permeability (regression on log10 Papp) and
efflux (binary). They are separate heads rather than one multi-task model
because the two TDC sets are *different compounds* -- only 41 molecules appear in
both -- so there is no shared row to learn a joint representation from.

**Model class (A&D D-2): gradient-boosted trees, with a linear control.** The
regime is n ~ 900-1200 rows and ~10^2 features. That is where boosted trees are
strong and where a neural network would mostly measure how long we spent tuning
it; a tuning-sensitive model class would make the LBM-vs-fallback delta a
measure of our effort rather than of the arms. The ridge/logistic control is
kept because a linear model that matches the boosted trees tells us the signal
is linear and the extra capacity is not earning anything -- which is useful to
know before attributing any delta to the LBM arm.

**The held-out fold is touched exactly once**, by the eval harness. Model
selection reads `split.val`; `select_on` raises if asked to look at held-out
(ml-lens M7). The scaler is fit inside `fit()` on training rows only (M6), via a
type that cannot be fit twice.
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import StrEnum
from typing import TYPE_CHECKING, Protocol

import numpy as np

from chipsim_transport.corpus.ingest import TASK_EFFLUX, TASK_PERMEABILITY
from chipsim_transport.corpus.split import LeakageError
from chipsim_transport.surrogate.scaler import Scaler

if TYPE_CHECKING:
    from collections.abc import Sequence

    from chipsim_transport.corpus.ingest import CompoundRecord
    from chipsim_transport.corpus.split import Split
    from chipsim_transport.features.base import FeatureBlock
    from chipsim_transport.surrogate.scaler import FittedScaler


class SurrogateError(RuntimeError):
    """The surrogate could not be trained or queried."""


class Head(StrEnum):
    PERMEABILITY = "permeability"
    EFFLUX = "efflux"


MODEL_GBT = "gbt"
MODEL_LINEAR = "linear"


class Estimator(Protocol):
    """The slice of the sklearn estimator API this module actually uses.

    Declared rather than typed as `object` so that a head which cannot predict
    is a type error here, where the fix is obvious, instead of an
    AttributeError deep inside a scoring loop.
    """

    def fit(self, x, y) -> Estimator: ...
    def predict(self, x): ...


@dataclass(frozen=True)
class SurrogatePrediction:
    """What the sandbox needs from the surrogate for one compound."""

    log_papp: float
    efflux_propensity: float

    @property
    def papp_cm_s(self) -> float:
        """Papp on the linear scale, in cm/s.

        The surrogate predicts log10 Papp because that is the scale the data is
        on (A&D M-1); the sandbox integrates a rate, which needs the linear
        value. The conversion lives here so there is exactly one place it
        happens and exactly one place to check it.
        """
        return float(10.0**self.log_papp)


class TransportSurrogate:
    """Untrained surrogate. `fit` is the only way to get a trained one."""

    def __init__(
        self,
        *,
        model: str = MODEL_GBT,
        seed: int = 0,
        subsample: float | None = None,
        max_features: float | str | None = None,
    ) -> None:
        if model not in (MODEL_GBT, MODEL_LINEAR):
            raise SurrogateError(f"unknown model {model!r}; expected {MODEL_GBT} or {MODEL_LINEAR}")
        if subsample is not None and not 0.0 < subsample <= 1.0:
            raise SurrogateError(f"subsample must be in (0, 1], got {subsample}")
        self.model = model
        self.seed = seed
        # A&D D-5 exception: the GBT members of the bagged ensemble (D-2) pass
        # `subsample`/`max_features` so `random_state` is load-bearing and U1 is
        # a real, non-zero within-ensemble spread. Both default to None, which
        # preserves the predecessor's deterministic single-model behaviour
        # (sklearn's own defaults subsample=1.0, max_features=None) exactly.
        self.subsample = subsample
        self.max_features = max_features

    def fit(
        self,
        block: FeatureBlock,
        records: Sequence[CompoundRecord],
        split: Split,
    ) -> TrainedSurrogate:
        """Fit both heads on `split.train` only."""
        if not block.available:
            raise SurrogateError(
                f"cannot train on arm {block.arm!r}: {block.reason}. An unavailable "
                "arm has no features, and substituting any would be fabrication"
            )

        train_ids = [cid for cid in split.train if cid in set(block.compound_ids)]
        if not train_ids:
            raise SurrogateError("no training compounds present in this feature block")

        # M6: the scaler sees training rows and nothing else, ever.
        scaler = Scaler().fit(block.subset(train_ids))

        heads: dict[Head, Estimator] = {}
        for head, task in ((Head.PERMEABILITY, TASK_PERMEABILITY), (Head.EFFLUX, TASK_EFFLUX)):
            x, y = self._xy(block, records, train_ids, task, scaler)
            if x.shape[0] == 0:
                continue
            heads[head] = self._new_estimator(head).fit(x, y)

        if not heads:
            raise SurrogateError("no head could be trained: no labelled training rows")

        return TrainedSurrogate(scaler=scaler, heads=heads, model=self.model, seed=self.seed)

    def _new_estimator(self, head: Head):
        from sklearn.ensemble import (
            GradientBoostingClassifier,
            GradientBoostingRegressor,
        )
        from sklearn.linear_model import LogisticRegression, Ridge

        if self.model == MODEL_GBT:
            # Only pass the stochastic knobs when set, so the default path
            # constructs exactly the predecessor's deterministic estimator.
            gbt_kwargs: dict[str, object] = {"random_state": self.seed}
            if self.subsample is not None:
                gbt_kwargs["subsample"] = self.subsample
            if self.max_features is not None:
                gbt_kwargs["max_features"] = self.max_features
            return (
                GradientBoostingRegressor(**gbt_kwargs)
                if head is Head.PERMEABILITY
                else GradientBoostingClassifier(**gbt_kwargs)
            )
        return (
            Ridge(random_state=self.seed)
            if head is Head.PERMEABILITY
            else LogisticRegression(max_iter=2000, random_state=self.seed)
        )

    @staticmethod
    def _xy(
        block: FeatureBlock,
        records: Sequence[CompoundRecord],
        ids: Sequence[str],
        task: str,
        scaler: FittedScaler,
    ):
        wanted = set(ids)
        rows = [r for r in records if r.task == task and r.compound_id in wanted]
        if not rows:
            return np.empty((0, 0)), np.empty((0,))
        x = scaler.transform(block.subset([r.compound_id for r in rows]))
        y = np.asarray([r.target for r in rows], dtype=float)
        return x, y


class TrainedSurrogate:
    """A fitted surrogate. Knows which folds it is allowed to see."""

    def __init__(
        self,
        *,
        scaler: FittedScaler,
        heads: dict[Head, Estimator],
        model: str,
        seed: int,
    ) -> None:
        self.scaler = scaler
        self.heads = heads
        self.model = model
        self.seed = seed

    def has(self, head: Head) -> bool:
        return head in self.heads

    def predict(
        self,
        block: FeatureBlock,
        compound_ids: Sequence[str],
    ) -> list[SurrogatePrediction]:
        """Predict both endpoints for `compound_ids`, in the order given."""
        x = self.scaler.transform(block.subset(list(compound_ids)))

        if Head.PERMEABILITY in self.heads:
            log_papp = np.asarray(self.heads[Head.PERMEABILITY].predict(x), dtype=float)
        else:
            raise SurrogateError("no permeability head was trained; cannot predict Papp")

        if Head.EFFLUX in self.heads:
            efflux = self._efflux_probability(x)
        else:
            # No efflux head: report zero propensity rather than guessing one.
            # The sandbox then models passive transport only, which is a stated
            # limitation rather than an invented efflux term.
            efflux = np.zeros(x.shape[0], dtype=float)

        return [
            SurrogatePrediction(log_papp=float(p), efflux_propensity=float(e))
            for p, e in zip(log_papp, efflux, strict=True)
        ]

    def _efflux_probability(self, x):
        head = self.heads[Head.EFFLUX]
        proba = getattr(head, "predict_proba", None)
        if proba is None:
            return np.clip(np.asarray(head.predict(x), dtype=float), 0.0, 1.0)
        return np.asarray(proba(x), dtype=float)[:, 1]

    def select_on(
        self,
        block: FeatureBlock,
        records: Sequence[CompoundRecord],
        split: Split,
        *,
        fold: str = "val",
    ) -> float:
        """Score on the validation fold, for model selection.

        Raises:
            LeakageError: if asked to select on the held-out fold. Model
                selection on held-out is the leak ml-lens M7 names, and it is
                refused here rather than merely discouraged in a comment.
        """
        if fold != "val":
            raise LeakageError(
                f"select_on(fold={fold!r}) refused: model selection reads the "
                "validation fold. Selecting on held-out turns the held-out score "
                "into a training signal and the reported delta into fiction"
            )
        ids = [cid for cid in split.val if cid in set(block.compound_ids)]
        if not ids:
            raise SurrogateError("no validation compounds present in this feature block")

        wanted = set(ids)
        rows = [r for r in records if r.task == TASK_PERMEABILITY and r.compound_id in wanted]
        if not rows:
            raise SurrogateError("no labelled validation rows for the permeability head")

        preds = self.predict(block, [r.compound_id for r in rows])
        err = np.asarray([p.log_papp for p in preds]) - np.asarray([r.target for r in rows])
        return float(np.sqrt((err**2).mean()))
