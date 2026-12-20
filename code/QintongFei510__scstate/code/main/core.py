
"""State-bridge matching using 36-cell-type fold-change profiles."""

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, spearmanr


def fisher_direction(query, reference, threshold=1.3):
    """Two-sided Fisher test using cell types classified as up or down in both states."""
    if not np.isfinite(threshold) or threshold <= 1:
        raise ValueError("Fisher threshold must be greater than 1")

    q = np.asarray(query, dtype=float)
    r = np.asarray(reference, dtype=float)
    if q.ndim != 1 or q.shape != r.shape:
        raise ValueError("Query and reference must be equal-length vectors")
    if not (np.isfinite(q).all() and np.isfinite(r).all()):
        raise ValueError("FC values must be finite")
    if (q <= 0).any() or (r <= 0).any():
        raise ValueError("FC values must be positive")

    qu, qd = q > threshold, q < 1 / threshold
    ru, rd = r > threshold, r < 1 / threshold
    a = int(np.sum(qu & ru))
    b = int(np.sum(qu & rd))
    c = int(np.sum(qd & ru))
    d = int(np.sum(qd & rd))

    if min(a + b, c + d, a + c, b + d) == 0:
        return np.nan, np.nan

    odds_ratio, pvalue = fisher_exact(
        [[a, b], [c, d]], alternative="two-sided"
    )
    return float(odds_ratio), float(pvalue)


def match_states(query, reference, cell_types, threshold=1.3):
    """Match a 36-FC query against each reference state."""
    if len(cell_types) != 36 or len(set(cell_types)) != 36:
        raise ValueError("Exactly 36 unique cell types are required")
    if not isinstance(reference, pd.DataFrame) or reference.empty:
        raise ValueError("Reference must be a non-empty DataFrame")

    q = np.asarray(query, dtype=float)
    if q.shape != (36,) or not np.isfinite(q).all() or (q <= 0).any():
        raise ValueError("Query must contain 36 finite positive FC values")
    if np.all(q == q[0]):
        raise ValueError("Spearman correlation is undefined for constant query FC")

    missing = [name for name in cell_types if name not in reference.columns]
    if missing:
        raise ValueError(f"Missing reference cell-type columns: {missing}")

    r_matrix = reference.loc[:, cell_types].to_numpy(dtype=float)
    if not np.isfinite(r_matrix).all() or (r_matrix <= 0).any():
        raise ValueError("Reference FC values must be finite and positive")

    q_log = np.log2(q)
    q_norm = np.linalg.norm(q_log)
    rows = []

    for r in r_matrix:
        if np.all(r == r[0]):
            rho, pvalue = np.nan, np.nan
        else:
            rho, pvalue = spearmanr(q, r)

        r_log = np.log2(r)
        denominator = q_norm * np.linalg.norm(r_log)
        cosine = (
            float(np.dot(q_log, r_log) / denominator)
            if denominator > 0 else np.nan
        )
        if np.isfinite(cosine):
            cosine = float(np.clip(cosine, -1, 1))

        odds, fisher_p = fisher_direction(q, r, threshold)
        rows.append({
            "spearman_rho": float(rho),
            "spearman_p": float(pvalue),
            "cosine_log2fc": cosine,
            "fisher_odds_ratio": odds,
            "fisher_p": fisher_p,
        })

    metadata = reference.drop(columns=cell_types).reset_index(drop=True)
    results = pd.concat([metadata, pd.DataFrame(rows)], axis=1)
    rho = results["spearman_rho"]
    results["bridge_direction"] = np.where(
        rho > 0, "positive", np.where(rho < 0, "inverse", "undefined")
    )
    return results


def rank_bridges(results, mode="all", top=None, pmax=None):
    """Filter and rank bridges by descending absolute Spearman correlation."""
    if mode not in {"all", "positive", "inverse"}:
        raise ValueError("mode must be all, positive, or inverse")
    if top is not None and (
        isinstance(top, bool)
        or not isinstance(top, (int, np.integer))
        or top < 1
    ):
        raise ValueError("top must be a positive integer")
    if pmax is not None and (
        not np.isfinite(pmax) or not 0 <= pmax <= 1
    ):
        raise ValueError("pmax must be between 0 and 1")

    ranked = results.copy()
    if mode != "all":
        ranked = ranked.loc[ranked["bridge_direction"] == mode]
    if pmax is not None:
        ranked = ranked.loc[ranked["spearman_p"] <= pmax]

    ranked = (
        ranked.assign(_abs_rho=ranked["spearman_rho"].abs())
        .sort_values(
            ["_abs_rho", "spearman_p"],
            ascending=[False, True],
            kind="stable"
        )
        .drop(columns="_abs_rho")
    )

    if top is not None:
        ranked = ranked.head(top)

    ranked = ranked.reset_index(drop=True)
    ranked.insert(0, "rank", np.arange(1, len(ranked) + 1))
    return ranked
