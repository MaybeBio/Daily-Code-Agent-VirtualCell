"""Tests for the parts that must be right: metrics, uncertainty, and donor-grouped splits."""

from __future__ import annotations

import sys

sys.path.insert(0, "src")

import numpy as np
import pytest

from cellgemma_audit import metrics, splits


def test_pearson_delta_perfect():
    x = np.array([1.0, 2.0, 3.0, 4.0])
    assert metrics.pearson_delta(x, x) == pytest.approx(1.0)
    assert metrics.pearson_delta(x, -x) == pytest.approx(-1.0)


def test_pearson_delta_constant_is_nan():
    assert np.isnan(metrics.pearson_delta(np.ones(5), np.arange(5.0)))


def test_sign_accuracy():
    pred = np.array([1.0, -1.0, 1.0, -1.0])
    obs = np.array([2.0, -3.0, -1.0, 4.0])
    assert metrics.sign_accuracy(pred, obs) == pytest.approx(0.5)


def test_sign_accuracy_excludes_zero_observations():
    pred = np.array([1.0, 1.0])
    obs = np.array([1.0, 0.0])
    assert metrics.sign_accuracy(pred, obs) == pytest.approx(1.0)


def test_precision_at_k():
    pred = np.array([10.0, 9.0, 1.0, 0.5])
    obs = np.array([8.0, 0.2, 7.0, 0.1])
    # top-2 predicted {0,1}; top-2 observed {0,2}; overlap 1
    assert metrics.precision_at_k(pred, obs, k=2) == pytest.approx(0.5)


def test_normalised_signal_recovery_bounds():
    obs = np.array([1.0, 2.0, 3.0])
    base = np.zeros(3)
    assert metrics.normalised_signal_recovery(obs, obs, base) == pytest.approx(1.0)
    assert metrics.normalised_signal_recovery(base, obs, base) == pytest.approx(0.0)


def test_rank_stability_identical_samples():
    s = [np.array([5.0, 1.0, 3.0]), np.array([5.0, 1.0, 3.0])]
    assert metrics.rank_stability(s, k=2) == pytest.approx(1.0)


def test_bootstrap_ci_contains_mean():
    rng = np.random.default_rng(0)
    vals = rng.normal(0.5, 0.1, size=200)
    ci = metrics.bootstrap_ci(vals)
    assert ci.low < ci.estimate < ci.high
    assert ci.estimate == pytest.approx(float(np.mean(vals)))


def test_paired_bootstrap_detects_real_difference():
    rng = np.random.default_rng(1)
    base = rng.normal(0.0, 0.05, size=300)
    a, b = base + 0.20, base
    interval, p = metrics.paired_bootstrap(a, b)
    assert interval.estimate == pytest.approx(0.20, abs=0.02)
    assert not interval.crosses_zero
    assert p < 0.05


def test_paired_bootstrap_no_difference_crosses_zero():
    rng = np.random.default_rng(2)
    a = rng.normal(0.0, 0.1, size=300)
    b = rng.normal(0.0, 0.1, size=300)
    interval, p = metrics.paired_bootstrap(a, b)
    assert interval.crosses_zero
    assert p > 0.05


def test_paired_bootstrap_requires_alignment():
    with pytest.raises(ValueError):
        metrics.paired_bootstrap(np.zeros(3), np.zeros(4))


def test_mcnemar_symmetric_is_not_significant():
    a = [True] * 10 + [False] * 10
    b = [False] * 10 + [True] * 10
    b_count, c_count, p = metrics.mcnemar(a, b)
    assert (b_count, c_count) == (10, 10)
    assert p == pytest.approx(1.0, abs=1e-6)


def test_holm_is_monotone_and_bounded():
    adj = metrics.holm([0.01, 0.04, 0.03])
    assert all(0.0 <= x <= 1.0 for x in adj)
    assert adj[0] == pytest.approx(0.03)  # 3 * 0.01


def test_donor_grouped_kfold_never_leaks():
    donors = np.repeat([f"D{i}" for i in range(20)], 7)
    seen_test = set()
    for fold in splits.donor_grouped_kfold(donors, k=5):
        splits.check_no_donor_leak(fold)
        assert not (set(fold.train_donors) & set(fold.test_donors))
        seen_test |= set(fold.test_donors)
    assert seen_test == set(donors.tolist())


def test_donor_grouped_kfold_rejects_too_few_donors():
    with pytest.raises(ValueError, match="cannot make"):
        list(splits.donor_grouped_kfold(["A", "B"], k=5))


def test_check_no_donor_leak_raises():
    bad = splits.Fold(0, np.array([0]), np.array([1]), ("D1", "D2"), ("D2",))
    with pytest.raises(AssertionError, match="donor leak"):
        splits.check_no_donor_leak(bad)


def test_fold_isolated_mean_shift_uses_train_only():
    perturbed = np.array([[2.0, 2.0], [2.0, 2.0], [100.0, 100.0]])
    control = np.zeros((3, 2))
    shift = splits.fold_isolated_mean_shift(perturbed, control, np.array([0, 1]))
    np.testing.assert_allclose(shift, [2.0, 2.0])  # row 2 must not contribute
