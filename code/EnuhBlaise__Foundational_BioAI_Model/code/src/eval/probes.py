"""Frozen-embedding probes.

The protocol is deliberately rigid: fit the probe on the training split's
embeddings, select nothing on test, report test performance with a bootstrap
interval. Probe hyperparameters are chosen on validation, never on test.
"""
from __future__ import annotations

import logging
from typing import Dict, Optional, Sequence

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, f1_score
from sklearn.neighbors import KNeighborsClassifier
from sklearn.preprocessing import StandardScaler

log = logging.getLogger(__name__)

__all__ = ["linear_probe", "knn_probe", "bootstrap_ci", "group_bootstrap_ci",
           "paired_group_bootstrap"]


def bootstrap_ci(
    y_true: np.ndarray, y_pred: np.ndarray, metric="macro_f1",
    n_boot: int = 200, seed: int = 0, alpha: float = 0.05,
) -> tuple[float, float, float]:
    """Point estimate and percentile CI over resampled cells.

    Note this captures sampling noise over *cells*, which understates true
    uncertainty when cells are correlated within donor. With few held-out
    donors, the honest interval is wider than this; the report says so.
    """
    fn = (
        (lambda a, b: f1_score(a, b, average="macro", zero_division=0))
        if metric == "macro_f1"
        else accuracy_score
    )
    point = float(fn(y_true, y_pred))
    rng = np.random.default_rng(seed)
    n = len(y_true)
    vals = []
    for _ in range(n_boot):
        i = rng.integers(0, n, n)
        if np.unique(y_true[i]).size < 2:
            continue
        vals.append(fn(y_true[i], y_pred[i]))
    if not vals:
        return point, float("nan"), float("nan")
    lo, hi = np.percentile(vals, [100 * alpha / 2, 100 * (1 - alpha / 2)])
    return point, float(lo), float(hi)


def _macro_f1(a, b) -> float:
    return float(f1_score(a, b, average="macro", zero_division=0))


def group_bootstrap_ci(
    y_true: np.ndarray, y_pred: np.ndarray, groups: np.ndarray,
    n_boot: int = 500, seed: int = 0, alpha: float = 0.05,
) -> tuple[float, float, float, int]:
    """Macro-F1 with a percentile interval from resampling whole groups.

    The question a held-out evaluation answers is "how will this do on a new
    donor?", so the unit of resampling is the donor, not the cell.  Cells
    within a donor are correlated, and resampling them gives an interval far
    narrower than the real uncertainty (``Notebooks/03``, section 7).

    With few groups this interval is itself crude: the percentile bootstrap
    over 3-6 donors under-covers.  Treat it as a lower bound on uncertainty
    that is far more honest than the cell-level one, not as an exact 95%.

    Returns ``(point, lo, hi, n_groups)``; ``lo``/``hi`` are NaN with fewer
    than two groups.
    """
    y_true, y_pred, groups = (np.asarray(a) for a in (y_true, y_pred, groups))
    point = _macro_f1(y_true, y_pred)
    uniq = np.unique(groups)
    if uniq.size < 2:
        return point, float("nan"), float("nan"), int(uniq.size)
    members = {g: np.flatnonzero(groups == g) for g in uniq}
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(n_boot):
        idx = np.concatenate([members[g] for g in rng.choice(uniq, uniq.size, replace=True)])
        if np.unique(y_true[idx]).size < 2:
            continue
        vals.append(_macro_f1(y_true[idx], y_pred[idx]))
    if not vals:
        return point, float("nan"), float("nan"), int(uniq.size)
    lo, hi = np.percentile(vals, [100 * alpha / 2, 100 * (1 - alpha / 2)])
    return point, float(lo), float(hi), int(uniq.size)


def paired_group_bootstrap(
    y_true: np.ndarray, pred_a: np.ndarray, pred_b: np.ndarray, groups: np.ndarray,
    n_boot: int = 500, seed: int = 0, alpha: float = 0.05,
) -> tuple[float, float, float]:
    """Difference in macro-F1 (a minus b) with a donor-level interval.

    Both predictions are scored on the SAME resampled donors in every
    replicate, so donor difficulty -- which moves both scores together --
    cancels out of the difference.  This is the right test for "does the
    model beat the baseline", and it is much tighter than comparing two
    separate intervals.

    Returns ``(delta, lo, hi)``.
    """
    y_true, pred_a, pred_b, groups = (np.asarray(a) for a in (y_true, pred_a, pred_b, groups))
    delta = _macro_f1(y_true, pred_a) - _macro_f1(y_true, pred_b)
    uniq = np.unique(groups)
    if uniq.size < 2:
        return delta, float("nan"), float("nan")
    members = {g: np.flatnonzero(groups == g) for g in uniq}
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(n_boot):
        idx = np.concatenate([members[g] for g in rng.choice(uniq, uniq.size, replace=True)])
        if np.unique(y_true[idx]).size < 2:
            continue
        vals.append(_macro_f1(y_true[idx], pred_a[idx]) - _macro_f1(y_true[idx], pred_b[idx]))
    if not vals:
        return delta, float("nan"), float("nan")
    lo, hi = np.percentile(vals, [100 * alpha / 2, 100 * (1 - alpha / 2)])
    return delta, float(lo), float(hi)


def _clean(Z_tr, y_tr, Z_te, y_te):
    keep_tr = y_tr >= 0
    keep_te = y_te >= 0
    return Z_tr[keep_tr], y_tr[keep_tr], Z_te[keep_te], y_te[keep_te]


def linear_probe(
    Z_train: np.ndarray, y_train: np.ndarray,
    Z_test: np.ndarray, y_test: np.ndarray,
    C: float = 1.0, max_iter: int = 2000, seed: int = 0,
    standardize: bool = True, n_boot: int = 200,
    groups_test: Optional[np.ndarray] = None,
    return_predictions: bool = False,
) -> Dict[str, float]:
    """Logistic-regression probe on frozen embeddings.

    ``groups_test`` (e.g. donor ids of the test cells) adds a donor-level
    interval (``macro_f1_group_lo/hi``).  ``return_predictions`` adds the
    test predictions under ``"pred"`` (aligned with the labelled test cells)
    so two probes can be compared with :func:`paired_group_bootstrap`.
    """
    keep_te = np.asarray(y_test) >= 0
    g_te = None if groups_test is None else np.asarray(groups_test)[keep_te]
    Z_train, y_train, Z_test, y_test = _clean(
        np.asarray(Z_train), np.asarray(y_train),
        np.asarray(Z_test), np.asarray(y_test),
    )
    if np.unique(y_train).size < 2 or len(y_test) == 0:
        return {"accuracy": float("nan"), "macro_f1": float("nan")}
    if standardize:
        sc = StandardScaler().fit(Z_train)
        Z_train, Z_test = sc.transform(Z_train), sc.transform(Z_test)
    clf = LogisticRegression(
        C=C, max_iter=max_iter, random_state=seed, n_jobs=1
    ).fit(Z_train, y_train)
    pred = clf.predict(Z_test)
    return _summarize(y_test, pred, g_te, n_boot, seed, return_predictions)


def _summarize(y_test, pred, groups, n_boot, seed, return_predictions):
    f1, lo, hi = bootstrap_ci(y_test, pred, "macro_f1", n_boot, seed) if n_boot else (
        _macro_f1(y_test, pred), float("nan"), float("nan"))
    out = {
        "accuracy": float(accuracy_score(y_test, pred)),
        "macro_f1": f1,
        "macro_f1_lo": lo,
        "macro_f1_hi": hi,
        "n_test": int(len(y_test)),
    }
    if groups is not None:
        _, glo, ghi, k = group_bootstrap_ci(y_test, pred, groups, max(n_boot, 200), seed)
        out.update({"macro_f1_group_lo": glo, "macro_f1_group_hi": ghi, "n_groups": k})
    if return_predictions:
        out["pred"] = pred
        out["y_true"] = y_test
        out["groups"] = groups
    return out


def knn_probe(
    Z_train: np.ndarray, y_train: np.ndarray,
    Z_test: np.ndarray, y_test: np.ndarray,
    k: int = 15, n_boot: int = 200, seed: int = 0,
    groups_test: Optional[np.ndarray] = None,
    return_predictions: bool = False,
) -> Dict[str, float]:
    """Nonparametric probe: measures local neighbourhood structure rather
    than linear separability. A representation can be good for one and poor
    for the other, so both are reported."""
    keep_te = np.asarray(y_test) >= 0
    g_te = None if groups_test is None else np.asarray(groups_test)[keep_te]
    Z_train, y_train, Z_test, y_test = _clean(
        np.asarray(Z_train), np.asarray(y_train),
        np.asarray(Z_test), np.asarray(y_test),
    )
    if np.unique(y_train).size < 2 or len(y_test) == 0:
        return {"accuracy": float("nan"), "macro_f1": float("nan")}
    k = int(min(k, len(Z_train)))
    clf = KNeighborsClassifier(n_neighbors=k).fit(Z_train, y_train)
    pred = clf.predict(Z_test)
    return _summarize(y_test, pred, g_te, n_boot, seed, return_predictions)
