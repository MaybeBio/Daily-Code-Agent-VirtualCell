"""ml-lens M6 — feature standardisation fit on train only.

The usual way to satisfy M6 is a code review that checks nobody called
`fit_transform` on the held-out rows. That works until the day it doesn't, and
when it fails it fails silently: the model gets a small, invisible preview of
the held-out distribution, every metric improves slightly, and nothing in the
output says so.

So M6 is enforced by the type instead. `Scaler.fit(train)` returns a
`FittedScaler`, and `FittedScaler` has **no `fit` method**. Fitting on held-out
is not a mistake to catch at runtime; it is a call that cannot be written. The
sealed suite asserts the absence, so the property cannot be quietly removed
later either.

This is the same idea as `Provenance` validating in `__post_init__`: make the
invalid state unrepresentable rather than detectable.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    from numpy.typing import NDArray


class ScalerError(ValueError):
    """The scaler was given data it cannot standardise."""


class FittedScaler:
    """A scaler that has already seen the training fold. Transform only.

    Deliberately exposes no `fit`: see the module docstring.
    """

    __slots__ = ("mean_", "n_features", "scale_")

    def __init__(self, mean: NDArray, scale: NDArray) -> None:
        self.mean_ = mean
        self.scale_ = scale
        self.n_features = mean.shape[0]

    def transform(self, x: NDArray) -> NDArray:
        x = np.asarray(x, dtype=float)
        if x.ndim != 2:
            raise ScalerError(f"expected a 2-D matrix, got shape {x.shape}")
        if x.shape[1] != self.n_features:
            raise ScalerError(
                f"scaler was fit on {self.n_features} features but given {x.shape[1]}"
            )
        return (x - self.mean_) / self.scale_


class Scaler:
    """Standardises features. The only way to get a `FittedScaler`."""

    def fit(self, train: NDArray) -> FittedScaler:
        """Fit on the training fold and return the transform-only scaler.

        Raises:
            ScalerError: empty or non-2-D input.
        """
        train = np.asarray(train, dtype=float)
        if train.ndim != 2:
            raise ScalerError(f"expected a 2-D matrix, got shape {train.shape}")
        if train.shape[0] == 0:
            raise ScalerError("cannot fit a scaler on an empty training fold")

        mean = train.mean(axis=0)
        scale = train.std(axis=0)
        # A constant feature has zero spread. Dividing by it yields inf/nan,
        # which propagates into the model as a silent corruption, so it is
        # pinned to 1.0 -- the column then contributes a constant zero, which is
        # the honest representation of "this feature carries no information
        # in the training fold".
        scale = np.where(scale == 0.0, 1.0, scale)
        return FittedScaler(mean=mean, scale=scale)
