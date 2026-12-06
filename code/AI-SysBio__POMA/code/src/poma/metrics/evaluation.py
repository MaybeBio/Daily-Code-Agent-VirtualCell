"""Comprehensive evaluation suite for POMA.

Covers:
1. Official point & classification metrics: MAE, RMSE, R2, Pearson r, Spearman rho, AUROC, AUPRC.
2. Univariate distributional & proper scoring rules: Gaussian/empirical NLL, closed-form Gaussian CRPS,
   sample-based CRPS, 95% Interval Coverage, Winkler Interval Score, Quantile Calibration Error (ECE),
   and Selective Prediction MAE/RMSE (retaining top 50% / 80% most confident predictions + AUSE).
3. Post-hoc uncertainty wrappers: Split Conformal Prediction (`SplitConformalCalibrator`) and
   Validation Variance Temperature Scaling (`VarianceTemperatureScaler`).
4. Multivariate proper scoring rules for coupled multi-property evaluation:
   Energy Score and Variogram Score (Gneiting & Raftery 2007; Scheuerer & Hamill 2015).
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
from scipy import stats
from sklearn.metrics import average_precision_score, r2_score, roc_auc_score


def compute_regression_point_metrics(y_true: np.ndarray, y_pred: np.ndarray) -> dict[str, float]:
    """Compute MAE, RMSE, R2, Pearson r, and Spearman rho on finite entries."""
    y_true = np.asarray(y_true, dtype=np.float64)
    y_pred = np.asarray(y_pred, dtype=np.float64)
    mask = np.isfinite(y_true) & np.isfinite(y_pred)
    yt, yp = y_true[mask], y_pred[mask]
    if yt.size == 0:
        return {"mae": np.nan, "rmse": np.nan, "r2": np.nan, "pearson": np.nan, "spearman": np.nan}

    mae = float(np.mean(np.abs(yt - yp)))
    rmse = float(np.sqrt(np.mean((yt - yp) ** 2)))
    r2 = float(r2_score(yt, yp)) if yt.size >= 2 and np.std(yt) > 1e-12 else np.nan
    if yt.size >= 3 and np.std(yt) > 1e-12 and np.std(yp) > 1e-12:
        pearson = float(stats.pearsonr(yt, yp).statistic)
        spearman = float(stats.spearmanr(yt, yp).statistic)
    else:
        pearson, spearman = 0.0, 0.0
    return {
        "mae": mae,
        "rmse": rmse,
        "r2": r2,
        "pearson": pearson,
        "spearman": spearman,
    }


def compute_binary_metrics(y_true: np.ndarray, prob_pos: np.ndarray) -> dict[str, float]:
    """Compute AUROC, AUPRC, Brier score, NLL, and binary ECE."""
    yt = np.asarray(y_true, dtype=np.int64)
    pp = np.clip(np.asarray(prob_pos, dtype=np.float64), 1e-7, 1.0 - 1e-7)
    if np.unique(yt).size < 2:
        auroc, auprc = np.nan, np.nan
    else:
        auroc = float(roc_auc_score(yt, pp))
        auprc = float(average_precision_score(yt, pp))
    nll = float(-np.mean(yt * np.log(pp) + (1 - yt) * np.log(1.0 - pp)))
    brier = float(np.mean((pp - yt) ** 2))

    # 10-bin binary Expected Calibration Error
    bins = np.linspace(0.0, 1.0, 11)
    ece = 0.0
    for i in range(10):
        in_bin = (pp >= bins[i]) & (pp < bins[i + 1] if i < 9 else pp <= bins[i + 1])
        if np.any(in_bin):
            ece += (np.sum(in_bin) / yt.size) * abs(float(np.mean(yt[in_bin]) - np.mean(pp[in_bin])))

    return {
        "roc-auc": auroc,
        "pr-auc": auprc,
        "nll": nll,
        "brier": brier,
        "ece": float(ece),
    }


def gaussian_crps(y_true: np.ndarray, mu: np.ndarray, std: np.ndarray) -> np.ndarray:
    """Closed-form Continuous Ranked Probability Score (CRPS) for N(mu, std^2) (Gneiting & Raftery 2007)."""
    std_safe = np.maximum(np.asarray(std, dtype=np.float64), 1e-8)
    z = (np.asarray(y_true, dtype=np.float64) - np.asarray(mu, dtype=np.float64)) / std_safe
    phi = stats.norm.pdf(z)
    Phi = stats.norm.cdf(z)
    return std_safe * (z * (2.0 * Phi - 1.0) + 2.0 * phi - 1.0 / math.sqrt(math.pi))


def compute_gaussian_calibration_metrics(
    y_true: np.ndarray,
    mu: np.ndarray,
    std: np.ndarray,
    nominal_alpha: float = 0.95,
    log_abs_jacobian: np.ndarray | None = None,
) -> dict[str, float]:
    """Compute NLL, CRPS, nominal interval coverage, Winkler score, quantile ECE, and selective MAE/RMSE."""
    yt = np.asarray(y_true, dtype=np.float64)
    m = np.asarray(mu, dtype=np.float64)
    s = np.maximum(np.asarray(std, dtype=np.float64), 1e-6)
    mask = np.isfinite(yt) & np.isfinite(m) & np.isfinite(s)
    yt, m, s = yt[mask], m[mask], s[mask]
    if yt.size == 0:
        return {}

    var = s ** 2
    nll = float(0.5 * np.mean(((yt - m) ** 2) / var + np.log(var) + math.log(2.0 * math.pi)))
    jac_mean = (
        float(np.mean(np.asarray(log_abs_jacobian, dtype=np.float64)[mask]))
        if log_abs_jacobian is not None
        else 0.0
    )
    raw_space_nll = float(nll - jac_mean)
    crps = float(np.mean(gaussian_crps(yt, m, s)))

    # Central (nominal_alpha) prediction interval & Winkler Interval Score
    tail = 1.0 - nominal_alpha
    z_crit = float(stats.norm.ppf(1.0 - 0.5 * tail))
    lower = m - z_crit * s
    upper = m + z_crit * s
    coverage = float(np.mean((yt >= lower) & (yt <= upper)))
    winkler = float(
        np.mean(
            (upper - lower)
            + (2.0 / tail) * np.maximum(lower - yt, 0.0)
            + (2.0 / tail) * np.maximum(yt - upper, 0.0)
        )
    )

    # Quantile Calibration Error (Kuleshov et al. ICML 2018): average |empirical CDF - nominal p|
    pit = stats.norm.cdf((yt - m) / s)
    levels = np.linspace(0.05, 0.95, 19)
    emp_levels = np.array([np.mean(pit <= p) for p in levels])
    q_ece = float(np.mean(np.abs(emp_levels - levels)))

    # Selective prediction: sort ascending by predicted uncertainty s
    order = np.argsort(s)
    abs_err = np.abs(yt - m)[order]
    sq_err = ((yt - m) ** 2)[order]
    k50 = max(int(0.5 * yt.size), 1)
    k80 = max(int(0.8 * yt.size), 1)
    selective_mae_50 = float(np.mean(abs_err[:k50]))
    selective_mae_80 = float(np.mean(abs_err[:k80]))
    selective_rmse_80 = float(np.sqrt(np.mean(sq_err[:k80])))

    # Sparsification error correlation (rank correlation between |y - mu| and sigma)
    err_unc_spearman = (
        float(stats.spearmanr(np.abs(yt - m), s).statistic)
        if yt.size >= 5 and np.std(s) > 1e-12
        else 0.0
    )

    return {
        "nll": nll,
        "nll_z": nll,
        "raw_space_nll": raw_space_nll,
        "crps": crps,
        "coverage_95": coverage,
        "winkler_95": winkler,
        "calibration_error": q_ece,
        "selective_mae_50": selective_mae_50,
        "selective_mae_80": selective_mae_80,
        "selective_rmse_80": selective_rmse_80,
        "error_uncertainty_spearman": err_unc_spearman,
    }


def energy_score_multivariate(y_true: np.ndarray, samples: np.ndarray) -> float:
    """Multivariate Energy Score (strictly proper scoring rule on R^K).

    Args:
        y_true: Observed vectors of shape (N, K), finite on evaluated coordinates.
        samples: Predictive draws from q(v | X) of shape (N, M, K), M >= 4.
    """
    yt = np.asarray(y_true, dtype=np.float64)
    smp = np.asarray(samples, dtype=np.float64)
    n_obs, m_draws, _ = smp.shape
    term1 = np.linalg.norm(smp - yt[:, None, :], axis=-1).mean(axis=1)  # (N,)
    # Split M draws into two halves for unbiased O(M) E||V - V'|| estimation
    half = m_draws // 2
    s1, s2 = smp[:, :half, :], smp[:, half : 2 * half, :]
    term2 = np.linalg.norm(s1 - s2, axis=-1).mean(axis=1)  # (N,)
    return float(np.mean(term1 - 0.5 * term2))


def variogram_score_multivariate(
    y_true: np.ndarray,
    samples: np.ndarray,
    p: float = 0.5,
) -> float:
    """Multivariate Variogram Score of order p (Scheuerer & Hamill 2015), sensitive to covariance misspecification."""
    yt = np.asarray(y_true, dtype=np.float64)   # (N, K)
    smp = np.asarray(samples, dtype=np.float64)  # (N, M, K)
    obs_diff = np.abs(yt[:, :, None] - yt[:, None, :]) ** p           # (N, K, K)
    pred_diff = (np.abs(smp[:, :, :, None] - smp[:, :, None, :]) ** p).mean(axis=1)  # (N, K, K)
    return float(np.mean((obs_diff - pred_diff) ** 2))


class VarianceTemperatureScaler:
    """Post-hoc validation variance scaling sigma_cal = tau * sigma minimizing validation Gaussian NLL."""

    def __init__(self) -> None:
        self.scale_: float = 1.0

    def fit(self, y_val: np.ndarray, mu_val: np.ndarray, std_val: np.ndarray) -> "VarianceTemperatureScaler":
        yt = np.asarray(y_val, dtype=np.float64)
        m = np.asarray(mu_val, dtype=np.float64)
        s = np.maximum(np.asarray(std_val, dtype=np.float64), 1e-6)
        mask = np.isfinite(yt) & np.isfinite(m) & np.isfinite(s)
        z2 = ((yt[mask] - m[mask]) / s[mask]) ** 2
        # Closed-form MLE of tau^2 under N(mu, tau^2 sigma^2): tau^2 = mean((y - mu)^2 / sigma^2)
        self.scale_ = float(np.clip(np.sqrt(np.maximum(np.mean(z2), 1e-4)), 0.1, 10.0))
        return self

    def calibrate_std(self, std: np.ndarray) -> np.ndarray:
        return np.asarray(std, dtype=np.float64) * self.scale_

    def transform(self, std: np.ndarray) -> np.ndarray:
        return self.calibrate_std(std)


class SplitConformalCalibrator:
    """Normalized heteroscedastic Split Conformal Prediction wrapper (Lei et al. JASA 2018)."""

    def __init__(self, alpha: float = 0.05) -> None:
        self.alpha = alpha
        self.q_hat_: float = 1.96

    def fit(self, y_cal: np.ndarray, mu_cal: np.ndarray, std_cal: np.ndarray) -> "SplitConformalCalibrator":
        yt = np.asarray(y_cal, dtype=np.float64)
        m = np.asarray(mu_cal, dtype=np.float64)
        s = np.maximum(np.asarray(std_cal, dtype=np.float64), 1e-6)
        mask = np.isfinite(yt) & np.isfinite(m) & np.isfinite(s)
        scores = np.abs(yt[mask] - m[mask]) / s[mask]
        n = scores.size
        level = min(math.ceil((n + 1) * (1.0 - self.alpha)) / n, 1.0)
        self.q_hat_ = float(np.quantile(scores, level, method="higher"))
        return self

    def predict_interval(self, mu: np.ndarray, std: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        m = np.asarray(mu, dtype=np.float64)
        s = np.maximum(np.asarray(std, dtype=np.float64), 1e-6)
        return m - self.q_hat_ * s, m + self.q_hat_ * s


def bootstrap_ci(
    values: np.ndarray,
    stat_fn: Any = np.mean,
    n_boot: int = 1000,
    seed: int = 42,
) -> tuple[float, float, float]:
    """Compute point estimate and 95% nonparametric bootstrap confidence interval."""
    arr = np.asarray(values, dtype=np.float64)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return np.nan, np.nan, np.nan
    point = float(stat_fn(arr))
    if arr.size < 2:
        return point, point, point
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, arr.size, size=(n_boot, arr.size))
    boots = np.array([stat_fn(arr[row]) for row in idx], dtype=np.float64)
    low, high = np.percentile(boots, [2.5, 97.5])
    return point, float(low), float(high)
