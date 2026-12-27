"""Small-sample probability calibration (Temperature/Platt) & M=5 quantile ECE (T7)."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class CalibrationMetrics:
    brier: float
    nll: float
    ece_quantile: float
    calibration_slope: float
    calibration_intercept: float


def fit_temperature_scaler(logits: np.ndarray, y_true: np.ndarray) -> float:
    """Fit positive temperature scalar T > 0 minimizing NLL on inner-CV logits."""
    raise NotImplementedError("Implemented in Ticket T7 (evaluation.calibration).")


def compute_calibration_metrics(
    y_true: np.ndarray,
    y_prob: np.ndarray,
    *,
    n_bins: int = 5,
    strategy: str = "quantile",
) -> CalibrationMetrics:
    """Compute Brier, NLL, equal-frequency quantile ECE (M=5), and logistic slope/intercept."""
    raise NotImplementedError("Implemented in Ticket T7 (evaluation.calibration).")
