import numpy as np

from src.eval.probes import (bootstrap_ci, group_bootstrap_ci, linear_probe,
                             paired_group_bootstrap)


def _donor_data(n_donors=6, per=200, seed=0):
    """Predictions whose accuracy differs by donor -- the realistic case."""
    rng = np.random.default_rng(seed)
    y, pred, g = [], [], []
    accs = np.linspace(0.6, 0.95, n_donors)          # donors genuinely differ
    for d in range(n_donors):
        acc = accs[d]
        yt = rng.integers(0, 4, per)
        wrong = rng.random(per) > acc
        yp = np.where(wrong, (yt + 1) % 4, yt)
        y.append(yt); pred.append(yp); g.append(np.full(per, f"d{d}"))
    return np.concatenate(y), np.concatenate(pred), np.concatenate(g)


def test_group_interval_is_wider_than_cell_interval_when_donors_differ():
    y, p, g = _donor_data()
    _, clo, chi = bootstrap_ci(y, p, n_boot=300)
    _, glo, ghi, k = group_bootstrap_ci(y, p, g, n_boot=300)
    assert k == 6
    assert (ghi - glo) > 1.5 * (chi - clo)


def test_group_interval_needs_two_groups():
    y, p, _ = _donor_data(n_donors=1)
    _, lo, hi, k = group_bootstrap_ci(y, p, np.zeros(len(y)))
    assert k == 1 and np.isnan(lo) and np.isnan(hi)


def test_paired_difference_of_identical_predictions_is_zero():
    y, p, g = _donor_data()
    d, lo, hi = paired_group_bootstrap(y, p, p, g)
    assert d == 0 and lo == 0 and hi == 0


def test_paired_difference_detects_a_consistent_improvement():
    y, p, g = _donor_data()
    better = p.copy()
    rng = np.random.default_rng(1)
    fix = (better != y) & (rng.random(len(y)) < 0.5)     # fix half the errors everywhere
    better[fix] = y[fix]
    d, lo, hi = paired_group_bootstrap(y, better, p, g)
    assert d > 0 and lo > 0


def test_linear_probe_reports_group_interval_and_predictions():
    rng = np.random.default_rng(0)
    Z = rng.normal(size=(300, 5)); y = (Z[:, 0] > 0).astype(int)
    g = np.repeat(["a", "b", "c"], 100)
    out = linear_probe(Z[:150], y[:150], Z[150:], y[150:], groups_test=g[150:],
                       return_predictions=True)
    assert out["n_groups"] == 2
    assert len(out["pred"]) == 150 and "macro_f1_group_lo" in out
