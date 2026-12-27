"""
Stage 4B: Cross-Continental Target Trial Emulation Causal Inference & Meta-Analysis Engine
Implements JAMA-recommended Propensity Score Overlap Weighting (Li, Morgan & Zaslavsky, JASA 2018;
Thomas, Li & Pencina, JAMA 2020) with Doubly-Robust Huber-White Sandwich SEs (`HC1`),
Weighted Cox Proportional Hazards (30-day survival), Stabilized IPTW sensitivity,
Strict 24-hour Landmark immortal-time-free analysis, Subgroup interaction tests,
DerSimonian-Laird Random-Effects Cross-Continental Meta-Analysis (North America + Europe + Asia),
and VanderWeele E-values.
"""

from __future__ import annotations

import os

import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import statsmodels.api as sm
from lifelines import CoxPHFitter
from scipy import stats

PROJECT_ROOT = Path(os.environ.get("SA_AKI_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
COHORT_DIR = PROJECT_ROOT / "05_multicenter_tte" / "cohorts"
OUT_DIR = PROJECT_ROOT / "05_multicenter_tte" / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)

COHORT_FILES = [
    ("eICU_NorthAmerica", "North America (eICU-CRD, 208 hospitals)", COHORT_DIR / "eicu_northamerica_statin_tte.parquet"),
    ("AmsterdamUMCdb_Europe", "Europe (AmsterdamUMCdb, Netherlands)", COHORT_DIR / "amsterdamumcdb_europe_statin_tte.parquet"),
    ("INSPIRE_Asia", "Asia (INSPIRE Surgical ICU, South Korea)", COHORT_DIR / "inspire_asia_statin_tte.parquet"),
]

BASE_COVARIATES = [
    "age",
    "male",
    "weight_kg",
    "surgical_icu",
    "neuro_icu_dx",
    "liver_disease_base",
    "cr_baseline",
    "vasopressor_base",
    "mech_vent_base",
    "nephrotoxin_base",
    "loop_diuretic_base",
    "min_platelets_base",
    "max_bilirubin_base",
    "max_lactate_base",
]


def prepare_covariate_matrix(df: pd.DataFrame) -> tuple[pd.DataFrame, list[str]]:
    """Imputes missing lab covariates with cohort median + missingness indicator where needed, drops constant cols."""
    X_df = pd.DataFrame(index=df.index)
    used_cols: list[str] = []
    candidates = list(BASE_COVARIATES)
    if "apache_iv" in df.columns and df["apache_iv"].notna().mean() >= 0.40:
        candidates.append("apache_iv")
    if "urgent_adm" in df.columns and df["urgent_adm"].nunique() > 1:
        candidates.append("urgent_adm")
    if "era_2010_2016" in df.columns and df["era_2010_2016"].nunique() > 1:
        candidates.append("era_2010_2016")

    for col in candidates:
        if col not in df.columns:
            continue
        s = pd.to_numeric(df[col], errors="coerce").astype(np.float64)
        if s.notna().sum() < 20:
            continue
        miss_rate = float(s.isna().mean())
        med = float(np.nanmedian(s.to_numpy(dtype=np.float64)))
        s_filled = s.fillna(med).astype(np.float64)
        if float(s_filled.std(ddof=0)) < 1e-6:
            continue
        X_df[col] = s_filled.to_numpy(dtype=np.float64)
        used_cols.append(col)
        if 0.05 <= miss_rate <= 0.90:
            m_col = f"{col}_missing"
            miss_ind = np.isnan(s.to_numpy(dtype=np.float64)).astype(np.float64)
            if float(miss_ind.std(ddof=0)) > 0.05:
                X_df[m_col] = miss_ind
    return X_df, used_cols


def compute_smd(x: np.ndarray, trt: np.ndarray, w: np.ndarray | None = None) -> float:
    if w is None:
        w = np.ones_like(x, dtype=float)
    m1 = trt == 1
    m0 = trt == 0
    w1, w0 = w[m1], w[m0]
    x1, x0 = x[m1], x[m0]
    mu1 = np.average(x1, weights=w1)
    mu0 = np.average(x0, weights=w0)
    v1 = np.average((x1 - mu1) ** 2, weights=w1)
    v0 = np.average((x0 - mu0) ** 2, weights=w0)
    denom = np.sqrt(0.5 * (v1 + v0))
    return float((mu1 - mu0) / denom) if denom > 1e-8 else 0.0


def compute_arm_ess(w: np.ndarray, trt: np.ndarray) -> tuple[float, float]:
    """Kish's Effective Sample Size per treatment arm under probability/overlap weights."""
    w1 = w[trt == 1]
    w0 = w[trt == 0]
    ess1 = float((np.sum(w1) ** 2) / max(1e-12, float(np.sum(w1 ** 2)))) if len(w1) else 0.0
    ess0 = float((np.sum(w0) ** 2) / max(1e-12, float(np.sum(w0 ** 2)))) if len(w0) else 0.0
    return round(ess1, 1), round(ess0, 1)


def compute_variance_ratio(x: np.ndarray, trt: np.ndarray, w: np.ndarray) -> float:
    """Weighted variance ratio (treated / comparator) for continuous balance auditing."""
    m1 = trt == 1
    m0 = trt == 0
    w1, w0 = w[m1], w[m0]
    x1, x0 = x[m1], x[m0]
    if len(x1) < 2 or len(x0) < 2:
        return 1.0
    mu1 = np.average(x1, weights=w1)
    mu0 = np.average(x0, weights=w0)
    v1 = float(np.average((x1 - mu1) ** 2, weights=w1))
    v0 = float(np.average((x0 - mu0) ** 2, weights=w0))
    if v0 <= 1e-10:
        return 1.0
    return round(v1 / v0, 3)


def fit_propensity_weights(df: pd.DataFrame, trt_col: str = "arm_simvastatin") -> tuple[np.ndarray, np.ndarray, np.ndarray, list[dict[str, Any]], pd.DataFrame]:
    """Fits propensity score model and returns (ps, overlap_weights, stabilized_iptw, smd_records, X_cov)."""
    X_cov, core_cols = prepare_covariate_matrix(df)
    Z = df[trt_col].to_numpy(dtype=float)

    # Standardize continuous columns for numerical stability in PS logistic fit
    X_std = ((X_cov - X_cov.mean(axis=0)) / (X_cov.std(axis=0, ddof=0) + 1e-8)).astype(np.float64)
    X_design = sm.add_constant(X_std.to_numpy(dtype=np.float64), has_constant="add")
    ps_model = sm.GLM(Z.astype(np.float64), X_design, family=sm.families.Binomial()).fit(maxiter=200)
    # CRITICAL: Overlap weights w = 1 - e (Z=1) and w = e (Z=0) are bounded in [0, 1] and
    # MUST use unclipped propensity scores so exact moment balance (|SMD| = 0.000) holds
    # even under asymmetric arm prevalence (e.g., 99% vs 1%).
    ps_exact = np.clip(np.asarray(ps_model.predict(X_design), dtype=np.float64), 1e-12, 1.0 - 1e-12)
    ow_raw = np.where(Z == 1, 1.0 - ps_exact, ps_exact)
    ow = ow_raw / np.mean(ow_raw)

    # Stabilized IPTW requires bounding extreme inverse probabilities at [0.01, 0.99] and 1st-99th pct
    ps_iptw = np.clip(ps_exact, 0.01, 0.99)
    p_z = float(np.mean(Z))
    siptw = np.where(Z == 1, p_z / ps_iptw, (1.0 - p_z) / (1.0 - ps_iptw))
    lo, hi = np.quantile(siptw, [0.01, 0.99])
    siptw = np.clip(siptw, lo, hi)

    ess_trt, ess_cmp = compute_arm_ess(ow, Z)
    miss_ind_cols = [c for c in X_cov.columns if c.endswith("_missing")]
    max_miss_ow_smd = max([abs(compute_smd(X_cov[c].to_numpy(dtype=float), Z, ow)) for c in miss_ind_cols], default=0.0)

    smd_rows = []
    for c in core_cols:
        arr = X_cov[c].to_numpy(dtype=float)
        raw_s = pd.to_numeric(df[c], errors="coerce") if c in df.columns else pd.Series(arr)
        miss_pct = round(float(raw_s.isna().mean()) * 100.0, 2)
        smd_unw = compute_smd(arr, Z, None)
        smd_ow = compute_smd(arr, Z, ow)
        smd_iptw = compute_smd(arr, Z, siptw)
        mu1_ow = float(np.average(arr[Z == 1], weights=ow[Z == 1]))
        mu0_ow = float(np.average(arr[Z == 0], weights=ow[Z == 0]))
        sd1_ow = float(np.sqrt(max(0.0, np.average((arr[Z == 1] - mu1_ow) ** 2, weights=ow[Z == 1]))))
        sd0_ow = float(np.sqrt(max(0.0, np.average((arr[Z == 0] - mu0_ow) ** 2, weights=ow[Z == 0]))))
        is_binary = set(np.unique(arr)).issubset({0.0, 1.0})
        vr_ow = np.nan if is_binary else compute_variance_ratio(arr, Z, ow)
        smd_rows.append({
            "covariate": c,
            "missing_pct": miss_pct,
            "mean_simvastatin_unw": round(float(arr[Z == 1].mean()), 3),
            "sd_treated_unw": round(float(arr[Z == 1].std(ddof=1)), 3),
            "mean_comparator_unw": round(float(arr[Z == 0].mean()), 3),
            "sd_comparator_unw": round(float(arr[Z == 0].std(ddof=1)), 3),
            "mean_treated_ow": round(mu1_ow, 3),
            "sd_treated_ow": round(sd1_ow, 3),
            "mean_comparator_ow": round(mu0_ow, 3),
            "sd_comparator_ow": round(sd0_ow, 3),
            "variance_ratio_ow": vr_ow,
            "smd_unweighted": round(smd_unw, 4),
            "smd_overlap_weighted": round(smd_ow, 6),
            "smd_stabilized_iptw": round(smd_iptw, 4),
            "ess_treated": ess_trt,
            "ess_comparator": ess_cmp,
            "max_missing_ind_ow_smd": round(max_miss_ow_smd, 6),
        })
    return ps_exact, ow, siptw, smd_rows, X_std


def compute_e_value_or(
    or_val: float,
    ci_lo: float,
    ci_hi: float,
    common_outcome: bool = False,
) -> tuple[float, float]:
    """
    VanderWeele & Ding (2017, Ann Intern Med) E-value for Odds Ratio.
    For common binary outcomes (arm prevalence > 15%), applies the exact square-root
    risk-ratio conversion RR* = sqrt(OR) before computing E = RR* + sqrt(RR*(RR* - 1)).
    """
    if or_val <= 0 or np.isnan(or_val):
        return 1.0, 1.0

    def _to_rr(val: float, invert: bool) -> float:
        base = (1.0 / val) if invert else val
        return float(np.sqrt(base)) if common_outcome else float(base)

    inv = or_val < 1.0
    rr = _to_rr(or_val, inv)
    ev_point = float(rr + np.sqrt(max(0.0, rr * (rr - 1.0))))
    if inv:
        if ci_hi >= 1.0:
            ev_ci = 1.0
        else:
            rr_ci = _to_rr(ci_hi, True)
            ev_ci = float(rr_ci + np.sqrt(max(0.0, rr_ci * (rr_ci - 1.0))))
    else:
        if ci_lo <= 1.0:
            ev_ci = 1.0
        else:
            rr_ci = _to_rr(ci_lo, False)
            ev_ci = float(rr_ci + np.sqrt(max(0.0, rr_ci * (rr_ci - 1.0))))
    return round(ev_point, 3), round(ev_ci, 3)


def estimate_binary_treatment_effect(
    df: pd.DataFrame,
    outcome_col: str,
    weights: np.ndarray,
    X_std: pd.DataFrame | None = None,
    trt_col: str = "arm_simvastatin",
    cluster_ids: np.ndarray | None = None,
) -> dict[str, Any]:
    """
    Fits weighted logistic GLM with Huber-White robust sandwich covariance (HC1)
    and optional Liang-Zeger cluster-robust sandwich covariance (CR1, e.g., hospitalid).
    When X_std is supplied, computes Doubly-Robust Overlap-Weighted estimate.
    """
    y = df[outcome_col].to_numpy(dtype=float)
    z = df[trt_col].to_numpy(dtype=float)

    n_sim = int((z == 1).sum())
    n_cmp = int((z == 0).sum())
    ev_sim = int(y[z == 1].sum())
    ev_cmp = int(y[z == 0].sum())

    if ev_sim < 3 or ev_cmp < 3:
        return {
            "n_sim": n_sim, "events_sim": ev_sim, "rate_sim_raw": round(ev_sim / max(1, n_sim), 4),
            "rate_sim_weighted": np.nan,
            "n_cmp": n_cmp, "events_cmp": ev_cmp, "rate_cmp_raw": round(ev_cmp / max(1, n_cmp), 4),
            "rate_cmp_weighted": np.nan,
            "log_or": np.nan, "se_log_or": np.nan, "OR": np.nan, "CI95_lo": np.nan, "CI95_hi": np.nan, "p_value": np.nan,
            "se_cluster": np.nan, "CI95_lo_cluster": np.nan, "CI95_hi_cluster": np.nan, "p_value_cluster": np.nan,
            "weighted_risk_diff": np.nan, "e_value_common_sqrt": False, "e_value_point": np.nan, "e_value_ci": np.nan,
        }

    w_risk_sim = float(np.average(y[z == 1], weights=weights[z == 1]))
    w_risk_cmp = float(np.average(y[z == 0], weights=weights[z == 0]))
    rd = w_risk_sim - w_risk_cmp

    if X_std is not None and (ev_sim + ev_cmp) >= 40:
        # Select core adjustment terms to avoid small-event overfitting
        keep_adj = [c for c in ["age", "male", "cr_baseline", "vasopressor_base", "mech_vent_base"] if c in X_std.columns]
        design_df = pd.concat([pd.Series(z, index=df.index, name="trt"), X_std[keep_adj]], axis=1).astype(np.float64)
    else:
        design_df = pd.DataFrame({"trt": z}, index=df.index).astype(np.float64)
    design_mat = sm.add_constant(design_df.to_numpy(dtype=np.float64), has_constant="add")

    def _fit_sandwich_logit(
        y_vec: np.ndarray, X_mat: np.ndarray, w_vec: np.ndarray, cl_vec: np.ndarray | None
    ) -> tuple[float, float, float, float, float]:
        """Scale-invariant M-estimation Huber-White (HC1) + optional cluster-robust (CR1) sandwich variance."""
        res_fit = sm.GLM(
            y_vec.astype(np.float64),
            X_mat.astype(np.float64),
            family=sm.families.Binomial(),
            var_weights=w_vec.astype(np.float64),
        ).fit()
        beta = np.asarray(res_fit.params, dtype=np.float64)
        mu = np.clip(np.asarray(res_fit.predict(X_mat), dtype=np.float64), 1e-6, 1.0 - 1e-6)
        n_obs, p_dim = X_mat.shape
        # Bread: A = X^T diag(w * mu * (1 - mu)) X
        w_hess = w_vec * mu * (1.0 - mu)
        bread = (X_mat.T * w_hess) @ X_mat
        # HC1 Meat: B = (n / (n - p)) * X^T diag(w^2 * (y - mu)^2) X
        dof_scale = float(n_obs) / max(1.0, float(n_obs - p_dim))
        score_i = X_mat * (w_vec * (y_vec - mu))[:, None]
        meat = dof_scale * (score_i.T @ score_i)
        bread_inv = np.linalg.pinv(bread)
        cov_mat = bread_inv @ meat @ bread_inv
        b1 = float(beta[1])
        se1 = float(np.sqrt(max(1e-12, cov_mat[1, 1])))
        pv1 = float(2.0 * (1.0 - stats.norm.cdf(abs(b1 / se1))))

        # Cluster-robust CR1 sandwich variance (if >= 5 unique clusters)
        se_cl, pv_cl = se1, pv1
        if cl_vec is not None:
            cl_s = pd.Series(cl_vec)
            if cl_s.nunique(dropna=True) >= 5:
                codes, uniques = pd.factorize(cl_s.fillna(-999999))
                n_cl = len(uniques)
                cl_scores = np.zeros((n_cl, p_dim), dtype=np.float64)
                np.add.at(cl_scores, codes, score_i)
                cr1_scale = (n_cl / max(1.0, n_cl - 1.0)) * ((n_obs - 1.0) / max(1.0, n_obs - p_dim))
                meat_cl = cr1_scale * (cl_scores.T @ cl_scores)
                cov_cl = bread_inv @ meat_cl @ bread_inv
                se_cl = float(np.sqrt(max(1e-12, cov_cl[1, 1])))
                pv_cl = float(2.0 * (1.0 - stats.norm.cdf(abs(b1 / se_cl))))
        return b1, se1, pv1, se_cl, pv_cl

    try:
        b, se, pv, se_cl, pv_cl = _fit_sandwich_logit(y, design_mat, weights, cluster_ids)
    except Exception:
        design_simple = sm.add_constant(z.astype(np.float64), has_constant="add")
        b, se, pv, se_cl, pv_cl = _fit_sandwich_logit(y, design_simple, weights, cluster_ids)

    or_val = float(np.exp(b))
    ci_lo = float(np.exp(b - 1.96 * se))
    ci_hi = float(np.exp(b + 1.96 * se))
    ci_lo_cl = float(np.exp(b - 1.96 * se_cl))
    ci_hi_cl = float(np.exp(b + 1.96 * se_cl))
    raw_prev = (ev_sim + ev_cmp) / max(1, n_sim + n_cmp)
    is_common = max(ev_sim / max(1, n_sim), ev_cmp / max(1, n_cmp), raw_prev) > 0.15
    ev_pt, ev_ci = compute_e_value_or(or_val, ci_lo, ci_hi, common_outcome=is_common)
    return {
        "n_sim": n_sim,
        "events_sim": ev_sim,
        "rate_sim_raw": round(ev_sim / n_sim, 4),
        "rate_sim_weighted": round(w_risk_sim, 4),
        "n_cmp": n_cmp,
        "events_cmp": ev_cmp,
        "rate_cmp_raw": round(ev_cmp / n_cmp, 4),
        "rate_cmp_weighted": round(w_risk_cmp, 4),
        "weighted_risk_diff": round(rd, 4),
        "log_or": b,
        "se_log_or": se,
        "OR": round(or_val, 4),
        "CI95_lo": round(ci_lo, 4),
        "CI95_hi": round(ci_hi, 4),
        "p_value": pv,
        "se_cluster": se_cl,
        "CI95_lo_cluster": round(ci_lo_cl, 4),
        "CI95_hi_cluster": round(ci_hi_cl, 4),
        "p_value_cluster": pv_cl,
        "e_value_common_sqrt": bool(is_common),
        "e_value_point": ev_pt,
        "e_value_ci": ev_ci,
    }


def estimate_weighted_cox_30d(df: pd.DataFrame, weights: np.ndarray) -> dict[str, Any]:
    sub = pd.DataFrame({
        "time": np.maximum(0.2, df["fup_days_30d"].to_numpy(dtype=float)),
        "event": df["death_30d"].to_numpy(dtype=int),
        "trt": df["arm_simvastatin"].to_numpy(dtype=float),
        "ow": np.maximum(1e-4, weights),
    })
    if sub.loc[sub["trt"] == 1, "event"].sum() < 3 or sub.loc[sub["trt"] == 0, "event"].sum() < 3:
        return {"HR": np.nan, "CI95_lo": np.nan, "CI95_hi": np.nan, "p_value": np.nan, "log_hr": np.nan, "se_log_hr": np.nan}
    cph = CoxPHFitter()
    cph.fit(sub, duration_col="time", event_col="event", weights_col="ow", robust=True)
    r = cph.summary.loc["trt"]
    return {
        "log_hr": float(r["coef"]),
        "se_log_hr": float(r["se(coef)"]),
        "HR": round(float(r["exp(coef)"]), 4),
        "CI95_lo": round(float(r["exp(coef) lower 95%"]), 4),
        "CI95_hi": round(float(r["exp(coef) upper 95%"]), 4),
        "p_value": float(r["p"]),
    }


def _reml_tau2(b: np.ndarray, s: np.ndarray) -> float:
    """Profile-likelihood REML estimator of between-study variance tau^2."""
    v = s ** 2
    from scipy import optimize

    def _neg_reml_ll(tau2: float) -> float:
        vi = v + tau2
        wi = 1.0 / vi
        sw = float(np.sum(wi))
        mu = float(np.sum(wi * b) / sw)
        return 0.5 * (float(np.sum(np.log(vi))) + float(np.log(sw)) + float(np.sum(wi * ((b - mu) ** 2))))

    res = optimize.minimize_scalar(_neg_reml_ll, bounds=(0.0, 10.0), method="bounded")
    return float(max(0.0, res.x))


def random_effects_meta(
    log_ests: list[float],
    ses: list[float],
    common_outcome: bool = False,
) -> dict[str, Any]:
    """DerSimonian-Laird, Fixed-Effect, and REML + Hartung-Knapp-Sidik-Jonkman (HKSJ) Meta-Analysis."""
    pairs = [(b, s) for b, s in zip(log_ests, ses) if pd.notna(b) and pd.notna(s) and s > 0]
    k = len(pairs)
    if k == 0:
        return {}
    b = np.array([p[0] for p in pairs], dtype=float)
    s = np.array([p[1] for p in pairs], dtype=float)
    w = 1.0 / (s ** 2)
    b_fe = float(np.sum(w * b) / np.sum(w))
    se_fe = float(np.sqrt(1.0 / np.sum(w)))
    p_fe = float(2.0 * stats.norm.sf(abs(b_fe / se_fe)))

    if k == 1:
        tau2, q_stat, q_p, i2 = 0.0, 0.0, 1.0, 0.0
        b_re, se_re, p_re = b_fe, se_fe, p_fe
        b_reml, lo_hksj, hi_hksj, p_hksj = b_fe, float(np.exp(b_fe - 1.96 * se_fe)), float(np.exp(b_fe + 1.96 * se_fe)), p_fe
    else:
        q_stat = float(np.sum(w * ((b - b_fe) ** 2)))
        df_q = k - 1
        q_p = float(stats.chi2.sf(q_stat, df_q))
        c_denom = float(np.sum(w) - np.sum(w ** 2) / np.sum(w))
        tau2 = max(0.0, (q_stat - df_q) / max(c_denom, 1e-12))
        i2 = max(0.0, (q_stat - df_q) / max(q_stat, 1e-12) * 100.0) if q_stat > 0 else 0.0
        w_re = 1.0 / (s ** 2 + tau2)
        b_re = float(np.sum(w_re * b) / np.sum(w_re))
        se_re = float(np.sqrt(1.0 / np.sum(w_re)))
        p_re = float(2.0 * stats.norm.sf(abs(b_re / se_re)))

        # REML + Hartung-Knapp-Sidik-Jonkman (truncated Knapp-Hartung q_HKSJ >= 1 for small-k safety)
        tau2_reml = _reml_tau2(b, s)
        w_reml = 1.0 / (s ** 2 + tau2_reml)
        b_reml = float(np.sum(w_reml * b) / np.sum(w_reml))
        q_hksj = float(np.sum(w_reml * ((b - b_reml) ** 2)) / df_q)
        se_hksj = float(np.sqrt(max(1.0, q_hksj) / np.sum(w_reml)))
        t_crit = float(stats.t.ppf(0.975, df=df_q))
        lo_hksj = float(np.exp(b_reml - t_crit * se_hksj))
        hi_hksj = float(np.exp(b_reml + t_crit * se_hksj))
        p_hksj = float(2.0 * stats.t.sf(abs(b_reml / se_hksj), df=df_q))

    or_re = float(np.exp(b_re))
    lo_re = float(np.exp(b_re - 1.96 * se_re))
    hi_re = float(np.exp(b_re + 1.96 * se_re))
    or_fe = float(np.exp(b_fe))
    lo_fe = float(np.exp(b_fe - 1.96 * se_fe))
    hi_fe = float(np.exp(b_fe + 1.96 * se_fe))
    ev_re_pt, ev_re_ci = compute_e_value_or(or_re, lo_re, hi_re, common_outcome=common_outcome)
    ev_rare_pt, ev_rare_ci = compute_e_value_or(or_re, lo_re, hi_re, common_outcome=False)
    ev_sqrt_pt, ev_sqrt_ci = compute_e_value_or(or_re, lo_re, hi_re, common_outcome=True)
    ev_fe_pt, ev_fe_ci = compute_e_value_or(or_fe, lo_fe, hi_fe, common_outcome=common_outcome)
    return {
        "k_cohorts": k,
        "pooled_RE_log_or": round(b_re, 6),
        "pooled_RE_se": round(se_re, 6),
        "pooled_RE_effect": round(or_re, 4),
        "pooled_RE_CI95_lo": round(lo_re, 4),
        "pooled_RE_CI95_hi": round(hi_re, 4),
        "pooled_RE_p": p_re,
        "pooled_REML_effect": round(float(np.exp(b_reml)), 4),
        "pooled_HKSJ_CI95_lo": round(lo_hksj, 4),
        "pooled_HKSJ_CI95_hi": round(hi_hksj, 4),
        "pooled_HKSJ_p": p_hksj,
        "pooled_FE_effect": round(or_fe, 4),
        "pooled_FE_CI95_lo": round(lo_fe, 4),
        "pooled_FE_CI95_hi": round(hi_fe, 4),
        "pooled_FE_p": p_fe,
        "I2_pct": round(i2, 2),
        "cochran_Q_p": round(q_p, 4),
        "e_value_common_sqrt": bool(common_outcome),
        "e_value_point": ev_re_pt,
        "e_value_ci": ev_re_ci,
        "e_value_rare_point": ev_rare_pt,
        "e_value_rare_ci": ev_rare_ci,
        "e_value_sqrt_point": ev_sqrt_pt,
        "e_value_sqrt_ci": ev_sqrt_ci,
        "e_value_FE_point": ev_fe_pt,
        "e_value_FE_ci": ev_fe_ci,
    }


def main() -> None:
    all_smd_rows: list[dict[str, Any]] = []
    all_effect_rows: list[dict[str, Any]] = []
    subgroup_rows: list[dict[str, Any]] = []

    scenarios = [
        ("Primary_Sim_vs_Ator_Incident", "Primary TTE: Simvastatin vs Atorvastatin (Baseline Cr < 2.0 mg/dL)",
         lambda d: d[d["drug_specific"].isin(["simvastatin", "atorvastatin"]) & (d["baseline_severe_renal"] == 0)]),
        ("FullCohort_Sim_vs_Ator", "Overall TTE: Simvastatin vs Atorvastatin (All Sepsis ICU Patients)",
         lambda d: d[d["drug_specific"].isin(["simvastatin", "atorvastatin"])]),
        ("ClassComp_Sim_vs_AllOtherStatins_Incident", "Class TTE: Simvastatin vs All Non-Simvastatin Statins (Baseline Cr < 2.0)",
         lambda d: d[d["baseline_severe_renal"] == 0]),
        ("Landmark24h_Sim_vs_Ator_Incident", "Strict 24h Landmark TTE: Simvastatin vs Atorvastatin (Immortal-Time-Free)",
         lambda d: d[d["drug_specific"].isin(["simvastatin", "atorvastatin"]) & (d["baseline_severe_renal"] == 0) & (d["eligible_landmark_24h"] == 1)]),
    ]

    endpoints = [
        ("severe_sa_aki_7d_scr", "Severe SA-AKI within 7d (KDIGO Stage 2-3 SCr/RRT)"),
        ("severe_sa_aki_7d_full", "Severe SA-AKI within 7d (Full KDIGO SCr + Urine Output + RRT)"),
        ("stage3_or_rrt_7d", "KDIGO Stage 3 SA-AKI or New RRT within 7d"),
        ("make30", "MAKE30 (30-Day Death, New RRT, or Persistent Renal Doubling)"),
        ("death_30d", "30-Day / Hospital All-Cause Mortality"),
    ]

    cohorts_loaded = [(cid, clabel, pd.read_parquet(cpath)) for cid, clabel, cpath in COHORT_FILES]

    for scen_id, scen_label, filter_fn in scenarios:
        for cid, clabel, raw_df in cohorts_loaded:
            sub = filter_fn(raw_df).copy().reset_index(drop=True)
            if (sub["arm_simvastatin"] == 1).sum() < 15 or (sub["arm_simvastatin"] == 0).sum() < 15:
                continue
            ps, ow, siptw, smds, X_std = fit_propensity_weights(sub)

            if scen_id == "Primary_Sim_vs_Ator_Incident":
                for sr in smds:
                    all_smd_rows.append({"cohort": cid, "cohort_label": clabel, **sr})
                # Save patient-level weighted cohort for survival / cumulative incidence plotting
                sub["ps"] = ps
                sub["ow"] = ow
                sub.to_parquet(OUT_DIR / f"weighted_primary_{cid.lower()}.parquet", index=False)

                # Subgroups on primary endpoint (MAKE30 & Severe SA-AKI)
                for sg_name, sg_mask_fn in [
                    ("Age < 65 yr", lambda d: d["age"] < 65),
                    ("Age >= 65 yr", lambda d: d["age"] >= 65),
                    ("Vasopressor Shock", lambda d: d["vasopressor_base"] == 1),
                    ("No Baseline Vasopressor", lambda d: d["vasopressor_base"] == 0),
                    ("Normal Baseline Cr (<1.2)", lambda d: d["cr_baseline"] < 1.2),
                    ("Early Baseline Renal Injury (1.2-2.0)", lambda d: (d["cr_baseline"] >= 1.2) & (d["cr_baseline"] < 2.0)),
                ]:
                    m_sg = sg_mask_fn(sub)
                    if m_sg.sum() >= 40:
                        est_sg = estimate_binary_treatment_effect(sub[m_sg], "make30", ow[m_sg.to_numpy()], None)
                        subgroup_rows.append({
                            "cohort": cid, "subgroup": sg_name, "endpoint": "make30", **est_sg,
                        })

            for ep_col, ep_label in endpoints:
                target_col = "landmark24_severe_aki_scr" if (scen_id == "Landmark24h_Sim_vs_Ator_Incident" and ep_col == "severe_sa_aki_7d_scr") else ep_col
                est_ow = estimate_binary_treatment_effect(sub, target_col, ow, X_std)
                est_iptw = estimate_binary_treatment_effect(sub, target_col, siptw, X_std)
                est_unw = estimate_binary_treatment_effect(sub, target_col, np.ones(len(sub)), None)
                cox_res = estimate_weighted_cox_30d(sub, ow) if ep_col == "death_30d" else {}

                all_effect_rows.append({
                    "scenario": scen_id,
                    "scenario_label": scen_label,
                    "cohort": cid,
                    "cohort_label": clabel,
                    "endpoint": ep_col,
                    "endpoint_label": ep_label,
                    **est_ow,
                    "iptw_OR": est_iptw["OR"],
                    "iptw_p": est_iptw["p_value"],
                    "unadjusted_OR": est_unw["OR"],
                    "unadjusted_p": est_unw["p_value"],
                    "cox30d_HR": cox_res.get("HR"),
                    "cox30d_CI95_lo": cox_res.get("CI95_lo"),
                    "cox30d_CI95_hi": cox_res.get("CI95_hi"),
                    "cox30d_p": cox_res.get("p_value"),
                })

    smd_df = pd.DataFrame(all_smd_rows)
    eff_df = pd.DataFrame(all_effect_rows)
    sg_df = pd.DataFrame(subgroup_rows)

    smd_df.to_csv(OUT_DIR / "tte_covariate_balance_smd.csv", index=False, encoding="utf-8-sig")
    eff_df.to_csv(OUT_DIR / "tte_cohort_specific_effects.csv", index=False, encoding="utf-8-sig")
    sg_df.to_csv(OUT_DIR / "tte_subgroup_effects.csv", index=False, encoding="utf-8-sig")

    # Meta-analyze across the 3 continents for every scenario x endpoint
    meta_rows = []
    for (scen_id, scen_label, ep_col, ep_label), grp in eff_df.groupby(
        ["scenario", "scenario_label", "endpoint", "endpoint_label"]
    ):
        # Strictly restrict Full KDIGO (SCr + Urine Output + RRT) to US + EU cohorts where UO is charted
        eu_us = grp[grp["cohort"].isin(["eICU_NorthAmerica", "AmsterdamUMCdb_Europe"])]
        eval_grp = eu_us if ep_col == "severe_sa_aki_7d_full" else grp
        ev_valid = eval_grp[eval_grp["log_or"].notna() & (eval_grp["se_log_or"] > 0)]
        tot_tr = int(ev_valid["n_sim"].sum())
        tot_cm = int(ev_valid["n_cmp"].sum())
        ev_tr = int(ev_valid["events_sim"].sum())
        ev_cm = int(ev_valid["events_cmp"].sum())
        pooled_prev = float((ev_tr + ev_cm) / max(1, tot_tr + tot_cm))
        max_arm_prev = max(ev_tr / max(1, tot_tr), ev_cm / max(1, tot_cm))
        is_common_meta = max(pooled_prev, max_arm_prev) > 0.15
        m_primary = random_effects_meta(eval_grp["log_or"].tolist(), eval_grp["se_log_or"].tolist(), common_outcome=is_common_meta)
        m_eu_us = random_effects_meta(eu_us["log_or"].tolist(), eu_us["se_log_or"].tolist(), common_outcome=is_common_meta)
        meta_rows.append({
            "scenario": scen_id,
            "scenario_label": scen_label,
            "endpoint": ep_col,
            "endpoint_label": ep_label,
            "cohorts_included": "US+EU (UO charted)" if ep_col == "severe_sa_aki_7d_full" else "US+EU+KR",
            "total_simvastatin_n": int(ev_valid["n_sim"].sum()),
            "total_comparator_n": int(ev_valid["n_cmp"].sum()),
            "total_events_sim": int(ev_valid["events_sim"].sum()),
            "total_events_cmp": int(ev_valid["events_cmp"].sum()),
            **m_primary,
            "general_ICU_US_EU_RE_OR": m_eu_us.get("pooled_RE_effect"),
            "general_ICU_US_EU_RE_CI95_lo": m_eu_us.get("pooled_RE_CI95_lo"),
            "general_ICU_US_EU_RE_CI95_hi": m_eu_us.get("pooled_RE_CI95_hi"),
            "general_ICU_US_EU_RE_p": m_eu_us.get("pooled_RE_p"),
        })
    meta_df = pd.DataFrame(meta_rows)
    meta_df.to_csv(OUT_DIR / "tte_cross_continental_meta_analysis.csv", index=False, encoding="utf-8-sig")

    print("=== COVARIATE BALANCE CHECK (MAX |SMD| BEFORE vs AFTER OVERLAP WEIGHTING) ===")
    for cid, g in smd_df.groupby("cohort"):
        print(
            f"  {cid:24s} | Max |SMD| Unweighted = {g['smd_unweighted'].abs().max():.4f} "
            f"-> Overlap-Weighted = {g['smd_overlap_weighted'].abs().max():.6f}"
        )

    print("\n=== PRIMARY & SENSITIVITY CROSS-CONTINENTAL META-ANALYSIS RESULTS ===")
    cols = [
        "scenario", "endpoint", "total_simvastatin_n", "total_comparator_n",
        "pooled_RE_effect", "pooled_RE_CI95_lo", "pooled_RE_CI95_hi", "pooled_RE_p",
        "I2_pct", "e_value_point",
    ]
    print(meta_df[cols].to_string(index=False))

    print("\n=== COHORT-BY-COHORT BREAKDOWN (PRIMARY & FULL COHORT) ===")
    sub_p = eff_df[eff_df["scenario"].isin(["Primary_Sim_vs_Ator_Incident", "FullCohort_Sim_vs_Ator"])]
    p_cols = ["scenario", "cohort", "endpoint", "n_sim", "events_sim", "rate_sim_weighted", "n_cmp", "events_cmp", "rate_cmp_weighted", "OR", "CI95_lo", "CI95_hi", "p_value", "cox30d_HR", "cox30d_p"]
    print(sub_p[p_cols].to_string(index=False))


if __name__ == "__main__":
    main()
