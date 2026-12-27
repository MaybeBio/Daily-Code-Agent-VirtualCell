"""Layer 1 Unit Tests: Brier, NLL, M=5 quantile ECE, and exact Phipson & Smyth p-values (T4/T7)."""

from __future__ import annotations

import numpy as np
import pytest

from sud_fm_bench.evaluation.calibration import compute_calibration_metrics
from sud_fm_bench.splits import exact_permutation_pvalue


@pytest.mark.xfail(strict=True, raises=NotImplementedError, reason="Stage 04 Red test -> T7")
def test_calibration_metrics_analytical_values() -> None:
    y_true = np.array([0, 0, 0, 0, 0, 1, 1, 1, 1, 1], dtype=np.int64)
    y_prob = np.array([0.1, 0.1, 0.2, 0.2, 0.3, 0.7, 0.8, 0.8, 0.9, 0.9], dtype=np.float64)

    metrics = compute_calibration_metrics(y_true, y_prob, n_bins=5, strategy="quantile")
    expected_brier = float(np.mean((y_prob - y_true) ** 2))
    expected_nll = float(-np.mean(y_true * np.log(y_prob) + (1 - y_true) * np.log(1 - y_prob)))

    assert np.isclose(metrics.brier, expected_brier, atol=1e-8)
    assert np.isclose(metrics.nll, expected_nll, atol=1e-8)
    assert 0.0 <= metrics.ece_quantile <= 1.0


@pytest.mark.xfail(strict=True, raises=NotImplementedError, reason="Stage 04 Red test -> T4")
def test_exact_phipson_smyth_permutation_pvalue_never_zero() -> None:
    assert np.isclose(exact_permutation_pvalue(0, 200), 1.0 / 201.0)
    assert np.isclose(exact_permutation_pvalue(0, 1000), 1.0 / 1001.0)
    assert np.isclose(exact_permutation_pvalue(10, 200), 11.0 / 201.0)
