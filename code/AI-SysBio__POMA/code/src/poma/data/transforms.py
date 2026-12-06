"""Canonical coordinate transformations, Jacobian tracking, and Gaussianity auditing.

Follows strict train-only fitting (ml-best-practices) so validation and test
splits never leak summary statistics or transformation parameters.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Literal

import numpy as np
from scipy import stats

TransformType = Literal["identity", "log10", "logit", "yeo_johnson"]


@dataclass
class DistributionAuditResult:
    """Summary of empirical distribution shape before and after transformation."""

    n_total: int
    n_missing: int
    n_valid: int
    min_val: float
    max_val: float
    median_val: float
    iqr_val: float
    raw_skewness: float
    raw_excess_kurtosis: float
    raw_dagostino_p: float
    raw_ks_stat: float
    best_transform: str
    transformed_skewness: float
    transformed_excess_kurtosis: float
    transformed_dagostino_p: float
    transformed_ks_stat: float
    recommend_heavy_tail_or_mixture: bool

    def to_dict(self) -> dict:
        return asdict(self)


class CoordinateTransform:
    """Invertible smooth coordinate transformation z = T(v) with exact log-Jacobian.

    Let z = (g(v) - m) / s, where g is a smooth monotone map (identity, log10,
    logit on [a, b], or Yeo-Johnson). Then for any density q_Z(z) in normalized
    coordinate space, the induced density in original measurement units is:
        log q_V(v) = log q_Z(T(v)) + log |T'(v)|.
    """

    def __init__(
        self,
        transform_type: TransformType = "identity",
        lower_bound: float = 0.0,
        upper_bound: float = 100.0,
        eps: float = 1e-4,
    ) -> None:
        self.transform_type: TransformType = transform_type
        self.lower_bound = float(lower_bound)
        self.upper_bound = float(upper_bound)
        self.eps = float(eps)
        self.shift_: float = 0.0
        self.lmbda_: float = 1.0
        self.mean_: float = 0.0
        self.std_: float = 1.0
        self.is_fitted_: bool = False

    def _forward_monotone(self, v: np.ndarray) -> np.ndarray:
        v = np.asarray(v, dtype=np.float64)
        if self.transform_type == "identity":
            return v
        if self.transform_type == "log10":
            clipped = np.maximum(v - self.shift_, self.eps)
            return np.log10(clipped)
        if self.transform_type == "logit":
            span = self.upper_bound - self.lower_bound
            p = np.clip((v - self.lower_bound) / span, self.eps, 1.0 - self.eps)
            return np.log(p / (1.0 - p))
        if self.transform_type == "yeo_johnson":
            return stats.yeojohnson(v, lmbda=self.lmbda_)
        raise ValueError(f"Unsupported transform_type: {self.transform_type}")

    def _log_abs_d_monotone(self, v: np.ndarray) -> np.ndarray:
        v = np.asarray(v, dtype=np.float64)
        if self.transform_type == "identity":
            return np.zeros_like(v, dtype=np.float64)
        if self.transform_type == "log10":
            clipped = np.maximum(v - self.shift_, self.eps)
            return -np.log(clipped * np.log(10.0))
        if self.transform_type == "logit":
            span = self.upper_bound - self.lower_bound
            p = np.clip((v - self.lower_bound) / span, self.eps, 1.0 - self.eps)
            return -np.log(span) - np.log(p) - np.log(1.0 - p)
        if self.transform_type == "yeo_johnson":
            lam = self.lmbda_
            out = np.empty_like(v, dtype=np.float64)
            pos = v >= 0
            out[pos] = (lam - 1.0) * np.log1p(v[pos])
            out[~pos] = (1.0 - lam) * np.log1p(-v[~pos])
            return out
        raise ValueError(f"Unsupported transform_type: {self.transform_type}")

    def _inverse_monotone(self, u: np.ndarray) -> np.ndarray:
        u = np.asarray(u, dtype=np.float64)
        if self.transform_type == "identity":
            return u
        if self.transform_type == "log10":
            return np.power(10.0, u) + self.shift_
        if self.transform_type == "logit":
            span = self.upper_bound - self.lower_bound
            p = 1.0 / (1.0 + np.exp(-np.clip(u, -40.0, 40.0)))
            return self.lower_bound + span * p
        if self.transform_type == "yeo_johnson":
            lam = self.lmbda_
            out = np.empty_like(u, dtype=np.float64)
            pos = u >= 0
            if abs(lam) < 1e-8:
                out[pos] = np.expm1(u[pos])
            else:
                out[pos] = np.power(np.maximum(lam * u[pos] + 1.0, 1e-12), 1.0 / lam) - 1.0
            if abs(2.0 - lam) < 1e-8:
                out[~pos] = 1.0 - np.exp(-u[~pos])
            else:
                out[~pos] = 1.0 - np.power(
                    np.maximum(-(2.0 - lam) * u[~pos] + 1.0, 1e-12),
                    1.0 / (2.0 - lam),
                )
            return out
        raise ValueError(f"Unsupported transform_type: {self.transform_type}")

    def fit(self, v_train: np.ndarray) -> "CoordinateTransform":
        """Fit transformation and z-score parameters strictly on training data."""
        v_clean = np.asarray(v_train, dtype=np.float64)
        v_clean = v_clean[np.isfinite(v_clean)]
        if v_clean.size == 0:
            raise ValueError("Cannot fit CoordinateTransform on empty training array.")

        if self.transform_type == "log10":
            min_v = float(np.min(v_clean))
            self.shift_ = min(0.0, min_v - self.eps) if min_v <= 0.0 else 0.0
        elif self.transform_type == "yeo_johnson":
            _, lmbda = stats.yeojohnson(v_clean)
            self.lmbda_ = float(np.clip(lmbda, -2.5, 2.5))

        u = self._forward_monotone(v_clean)
        self.mean_ = float(np.mean(u))
        std = float(np.std(u))
        self.std_ = std if std > 1e-8 else 1.0
        self.is_fitted_ = True
        return self

    def transform(self, v: np.ndarray) -> np.ndarray:
        if not self.is_fitted_:
            raise RuntimeError("CoordinateTransform must be fitted before transform().")
        u = self._forward_monotone(v)
        return (u - self.mean_) / self.std_

    def inverse_transform(self, z: np.ndarray) -> np.ndarray:
        if not self.is_fitted_:
            raise RuntimeError("CoordinateTransform must be fitted before inverse_transform().")
        u = np.asarray(z, dtype=np.float64) * self.std_ + self.mean_
        return self._inverse_monotone(u)

    def log_abs_det_jacobian(self, v: np.ndarray) -> np.ndarray:
        """Compute log |dz / dv| for exact change-of-variables log-density."""
        if not self.is_fitted_:
            raise RuntimeError("CoordinateTransform must be fitted before log_abs_det_jacobian().")
        return self._log_abs_d_monotone(v) - np.log(self.std_)

    @property
    def description(self) -> str:
        if self.transform_type == "identity":
            return f"z-score(raw; mean={self.mean_:.3f}, std={self.std_:.3f})"
        if self.transform_type == "log10":
            return f"z-score(log10(v - {self.shift_:.4g}); mean={self.mean_:.3f}, std={self.std_:.3f})"
        if self.transform_type == "logit":
            return (
                f"z-score(logit((v - {self.lower_bound:.1f})/{self.upper_bound - self.lower_bound:.1f}); "
                f"mean={self.mean_:.3f}, std={self.std_:.3f})"
            )
        return (
            f"z-score(YeoJohnson(lambda={self.lmbda_:.3f}); "
            f"mean={self.mean_:.3f}, std={self.std_:.3f})"
        )


def _normality_metrics(arr: np.ndarray) -> tuple[float, float, float, float]:
    """Return (skewness, excess_kurtosis, dagostino_p, ks_stat_vs_N01)."""
    z = (arr - np.mean(arr)) / max(float(np.std(arr)), 1e-8)
    skew = float(stats.skew(z))
    kurt = float(stats.kurtosis(z, fisher=True))
    if z.size >= 20:
        _, dag_p = stats.normaltest(z)
        dag_p = float(dag_p)
    else:
        dag_p = float("nan")
    ks_stat, _ = stats.kstest(z, "norm")
    return skew, kurt, dag_p, float(ks_stat)


def audit_continuous_distribution(
    values: np.ndarray,
    bounds: tuple[float | None, float | None] | None = None,
) -> DistributionAuditResult:
    """Audit raw vs canonical transformed Gaussianity of a continuous biological property."""
    arr = np.asarray(values, dtype=np.float64)
    n_total = int(arr.size)
    finite_mask = np.isfinite(arr)
    clean = arr[finite_mask]
    n_valid = int(clean.size)
    n_missing = n_total - n_valid

    if n_valid < 8:
        raise ValueError(f"Need at least 8 valid observations for distribution audit, got {n_valid}.")

    raw_skew, raw_kurt, raw_p, raw_ks = _normality_metrics(clean)
    q25, q75 = np.percentile(clean, [25.0, 75.0])

    candidates: list[CoordinateTransform] = [CoordinateTransform("identity")]
    if np.min(clean) > 0.0 or (bounds is not None and bounds[0] is not None and bounds[0] >= 0.0):
        candidates.append(CoordinateTransform("log10"))
    if bounds is not None and bounds[0] is not None and bounds[1] is not None:
        candidates.append(
            CoordinateTransform("logit", lower_bound=float(bounds[0]), upper_bound=float(bounds[1]))
        )
    candidates.append(CoordinateTransform("yeo_johnson"))

    best_tf = candidates[0].fit(clean)
    best_z = best_tf.transform(clean)
    best_skew, best_kurt, best_p, best_ks = _normality_metrics(best_z)

    for cand in candidates[1:]:
        try:
            cand.fit(clean)
            z_c = cand.transform(clean)
            if not np.all(np.isfinite(z_c)):
                continue
            sk, ku, pv, ks = _normality_metrics(z_c)
            # Prefer smaller KS deviation from N(0,1), breaking ties by |skew| + 0.25*|kurt|
            curr_obj = best_ks + 0.10 * abs(best_skew) + 0.02 * abs(best_kurt)
            cand_obj = ks + 0.10 * abs(sk) + 0.02 * abs(ku)
            if cand_obj + 1e-4 < curr_obj:
                best_tf = cand
                best_skew, best_kurt, best_p, best_ks = sk, ku, pv, ks
        except Exception:
            continue

    # Flag if even after best monotone transform, heavy tails (|kurt| > 2.0) or multimodality/skew (KS > 0.10) persist
    heavy_or_multimodal = bool(abs(best_kurt) > 2.0 or abs(best_skew) > 1.0 or best_ks > 0.10)

    return DistributionAuditResult(
        n_total=n_total,
        n_missing=n_missing,
        n_valid=n_valid,
        min_val=float(np.min(clean)),
        max_val=float(np.max(clean)),
        median_val=float(np.median(clean)),
        iqr_val=float(q75 - q25),
        raw_skewness=raw_skew,
        raw_excess_kurtosis=raw_kurt,
        raw_dagostino_p=raw_p,
        raw_ks_stat=raw_ks,
        best_transform=best_tf.transform_type,
        transformed_skewness=best_skew,
        transformed_excess_kurtosis=best_kurt,
        transformed_dagostino_p=best_p,
        transformed_ks_stat=best_ks,
        recommend_heavy_tail_or_mixture=heavy_or_multimodal,
    )
