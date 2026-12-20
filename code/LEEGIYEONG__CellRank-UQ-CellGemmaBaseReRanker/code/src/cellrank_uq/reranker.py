"""3-Axis uncertainty- and applicability-domain-aware re-ranker & Pareto sorting."""

from __future__ import annotations

import numpy as np
import pandas as pd
from rdkit import DataStructs

from .cheminf import compute_ad_penalty, mol_from_smiles, morgan_fingerprint
from .metrics import compute_augrc, compute_aurc, hit_rate_at_k, ndcg_at_k

# A549 ER/proteostasis stress-response transcriptional signature (verified rho=0.590 on Tahoe-100M A549)
TARGET_PATHWAY_GENES: list[str] = [
    "HSPA5",
    "DDIT3",
    "ATF3",
    "XBP1",
    "HERPUD1",
    "HSP90AA1",
    "HMOX1",
    "NQO1",
    "SQSTM1",
    "TXNRD1",
]


def robust_zscore(values: np.ndarray) -> np.ndarray:
    """Median / IQR normalization with safe fallback to std or 1.0."""
    arr = np.asarray(values, dtype=np.float64)
    if len(arr) == 0:
        return arr
    med = float(np.median(arr))
    q75, q25 = np.percentile(arr, [75.0, 25.0])
    iqr = float(q75 - q25)
    if iqr > 1e-8:
        scale = iqr
    else:
        std = float(np.std(arr))
        scale = std if std > 1e-8 else 1.0
    return (arr - med) / scale


def standard_zscore(values: np.ndarray, clip: float | None = 3.0) -> np.ndarray:
    """Standard Z-score ((x - mean) / std), optionally clipped to [-clip, clip]."""
    arr = np.asarray(values, dtype=np.float64)
    if len(arr) == 0:
        return arr
    mean = float(np.mean(arr))
    std = float(np.std(arr))
    if std <= 1e-12:
        return np.zeros_like(arr, dtype=np.float64)
    z = (arr - mean) / std
    if clip is not None:
        return np.clip(z, -float(clip), float(clip))
    return z


def minmax_normalize(values: np.ndarray) -> np.ndarray:
    """Min-max scale vector into [0, 1], returning zeros if constant."""
    arr = np.asarray(values, dtype=np.float64)
    if len(arr) == 0:
        return arr
    lo, hi = float(np.min(arr)), float(np.max(arr))
    span = hi - lo
    if span <= 1e-12:
        return np.zeros_like(arr, dtype=np.float64)
    return (arr - lo) / span


def pairwise_jaccard_at_k(gene_lists: list[list[str]], k: int = 50) -> float:
    """Mean pairwise Jaccard similarity over top-K signed residual genes across seeds."""
    if len(gene_lists) < 2:
        return 1.0
    top_sets = [set(g[:k]) for g in gene_lists]
    sims: list[float] = []
    for i in range(len(top_sets)):
        for j in range(i + 1, len(top_sets)):
            a, b = top_sets[i], top_sets[j]
            union = a | b
            sims.append(1.0 if not union else float(len(a & b) / len(union)))
    return float(np.mean(sims))


def compute_uncertainty_penalty(
    lfc_std: np.ndarray,
    rank_disagreement: np.ndarray,
    mu_eff: np.ndarray | None = None,
    mu_mean_shift: float | None = None,
    zero_residual_mask: np.ndarray | None = None,
) -> np.ndarray:
    """Combine LFC uncertainty and rank disagreement into [0, 1].

    When ``mu_eff`` is provided, uses stabilized relative volatility
    ``CV = sigma_LFC / (|mu_eff - mu_mean_shift| + eps)`` where ``eps`` is
    the median non-zero residual magnitude, and assigns a neutral 0.5 LFC
    uncertainty score to zero-residual drugs so they do not receive an
    artificial 0.0 confidence bonus.
    """
    std_arr = np.asarray(lfc_std, dtype=np.float64)
    dis_arr = np.asarray(rank_disagreement, dtype=np.float64)
    if mu_eff is None:
        norm_std = minmax_normalize(std_arr)
        norm_dis = minmax_normalize(dis_arr)
        return 0.5 * norm_std + 0.5 * norm_dis

    if len(std_arr) == 0:
        return np.array([], dtype=np.float64)

    mu_arr = np.asarray(mu_eff, dtype=np.float64)
    shift = 0.0 if mu_mean_shift is None else float(mu_mean_shift)
    delta = np.abs(mu_arr - shift)
    if zero_residual_mask is not None:
        zero_mask = np.asarray(zero_residual_mask, dtype=bool)
    else:
        zero_mask = (delta <= 1e-9) & (std_arr <= 1e-12)
    active_mask = ~zero_mask

    nz_delta = delta[active_mask & (delta > 1e-12)]
    eps = max(float(np.median(nz_delta)), 1e-8) if len(nz_delta) > 0 else 1e-6

    norm_cv = np.full_like(std_arr, 0.5, dtype=np.float64)
    if np.any(active_mask):
        cv_active = std_arr[active_mask] / (delta[active_mask] + eps)
        norm_cv[active_mask] = minmax_normalize(cv_active)

    norm_dis = minmax_normalize(dis_arr)
    return 0.5 * norm_cv + 0.5 * norm_dis


def pareto_non_dominated_sort(
    df: pd.DataFrame,
    objective_cols: list[tuple[str, bool]] | None = None,
) -> pd.Series:
    """Assign 1-indexed Pareto front ranks (1 = non-dominated frontier).

    ``objective_cols`` is a list of ``(column_name, maximize)`` pairs.
    """
    if df.empty:
        return pd.Series([], index=df.index, dtype=int)
    if objective_cols is None:
        objective_cols = [
            ("eff_z", True),
            ("p_unc", False),
            ("ad_penalty", False),
            ("dev_score", True),
        ]

    # Convert all objectives to maximization form.
    cols = []
    for col, maximize in objective_cols:
        vals = df[col].to_numpy(dtype=np.float64)
        cols.append(vals if maximize else -vals)
    mat = np.column_stack(cols)
    n = len(df)

    ranks = np.zeros(n, dtype=int)
    remaining = set(range(n))
    front = 1
    while remaining:
        rem_list = sorted(remaining)
        non_dom = []
        for idx in rem_list:
            cand = mat[idx]
            dominated = False
            for other in rem_list:
                if other == idx:
                    continue
                oth = mat[other]
                if np.all(oth >= cand) and np.any(oth > cand):
                    dominated = True
                    break
            if not dominated:
                non_dom.append(idx)
        for idx in non_dom:
            ranks[idx] = front
            remaining.remove(idx)
        front += 1
    return pd.Series(ranks, index=df.index, dtype=int)


def rerank_candidates(
    df: pd.DataFrame,
    w1: float = 1.0,
    w2: float = 0.35,
    w3: float = 0.35,
    w4: float = 0.20,
    filter_pains: bool = True,
    tanimoto_threshold: float = 0.40,
    mu_mean_shift: float | None = None,
) -> pd.DataFrame:
    """Run 3-axis LCB re-ranking and Pareto sorting on candidate drugs."""
    work = df.copy()
    if filter_pains and "pains_alert" in work.columns:
        work = work[~work["pains_alert"].astype(bool)].copy()

    if work.empty:
        work["eff_z"] = pd.Series(dtype=float)
        work["p_unc"] = pd.Series(dtype=float)
        work["ad_penalty"] = pd.Series(dtype=float)
        work["is_ood"] = pd.Series(dtype=bool)
        work["score_final"] = pd.Series(dtype=float)
        work["pareto_front"] = pd.Series(dtype=int)
        work["is_pareto_optimal"] = pd.Series(dtype=bool)
        return work

    mu_vals = work["mu_eff"].to_numpy(dtype=np.float64)
    work["eff_z"] = standard_zscore(mu_vals, clip=3.0)

    shift = mu_mean_shift
    if shift is None and "mu_mean_shift" in work.columns:
        non_null_shifts = work["mu_mean_shift"].dropna()
        if not non_null_shifts.empty:
            shift = float(non_null_shifts.iloc[0])

    zero_mask = (
        work["all_seeds_zero_residual"].to_numpy(dtype=bool)
        if "all_seeds_zero_residual" in work.columns
        else None
    )

    work["p_unc"] = compute_uncertainty_penalty(
        work["sigma_lfc"].to_numpy(dtype=np.float64),
        work["rank_disagreement"].to_numpy(dtype=np.float64),
        mu_eff=mu_vals,
        mu_mean_shift=shift,
        zero_residual_mask=zero_mask,
    )

    t_max = work["max_tanimoto"].to_numpy(dtype=np.float64)
    work["ad_penalty"] = [
        compute_ad_penalty(float(t), threshold=float(tanimoto_threshold))
        for t in t_max
    ]
    work["is_ood"] = t_max < float(tanimoto_threshold)

    dev = work["dev_score"].to_numpy(dtype=np.float64)
    work["score_final"] = (
        float(w1) * work["eff_z"].to_numpy(dtype=np.float64)
        - float(w2) * work["p_unc"].to_numpy(dtype=np.float64)
        - float(w3) * work["ad_penalty"].to_numpy(dtype=np.float64)
        + float(w4) * dev
    )

    work["pareto_front"] = pareto_non_dominated_sort(work)
    work["is_pareto_optimal"] = work["pareto_front"] == 1
    work = work.sort_values("score_final", ascending=False, kind="mergesort").reset_index(
        drop=True
    )
    return work


def morgan_knn_loo_baseline(
    smiles_list: list[str], y_true: np.ndarray, k: int = 5
) -> np.ndarray:
    """Leave-One-Out Morgan-FP Tanimoto-weighted k-NN cheminformatics baseline."""
    n = len(smiles_list)
    yt = np.asarray(y_true, dtype=np.float64)
    if n == 0:
        return np.array([], dtype=np.float64)
    if n == 1:
        return yt.copy()

    fps = [morgan_fingerprint(mol_from_smiles(s)) for s in smiles_list]
    preds = np.zeros(n, dtype=np.float64)
    k_eff = min(k, n - 1)
    for i in range(n):
        sims = np.array(
            DataStructs.BulkTanimotoSimilarity(fps[i], fps), dtype=np.float64
        )
        sims[i] = -1.0  # Strictly Leave-One-Out
        nn_idx = np.argsort(-sims, kind="mergesort")[:k_eff]
        nn_sims = np.maximum(0.0, sims[nn_idx])
        w_sum = float(np.sum(nn_sims))
        if w_sum > 1e-12:
            preds[i] = float(np.sum(nn_sims * yt[nn_idx]) / w_sum)
        else:
            preds[i] = float(np.mean(yt[nn_idx]))
    return preds


def sweep_w3_ood_sensitivity(
    candidates_df: pd.DataFrame,
    w3_values: list[float] | None = None,
    w1: float = 1.0,
    w2: float = 0.35,
    w4: float = 0.20,
    tanimoto_threshold: float = 0.40,
    filter_pains: bool = True,
    mu_mean_shift: float | None = None,
) -> pd.DataFrame:
    """Sweep AD penalty weight ``w3`` to measure Track B OOD suppression vs. Track A metrics."""
    if w3_values is None:
        w3_values = [0.0, 0.25, 0.35, 0.50, 0.75, 1.00, 1.50, 2.00, 2.50, 3.00, 4.00]

    track_a = candidates_df[candidates_df["track"] == "track_a"].copy().reset_index(drop=True)
    has_track_a_gt = (
        not track_a.empty
        and "true_pathway_lfc" in track_a.columns
        and "is_hit" in track_a.columns
    )
    if has_track_a_gt:
        y_true = track_a["true_pathway_lfc"].to_numpy(dtype=np.float64)
        is_hit = track_a["is_hit"].to_numpy(dtype=bool)
        errors = 1.0 - is_hit.astype(np.float64)

    rows: list[dict[str, float | int]] = []
    for w3_val in w3_values:
        w3_f = float(w3_val)
        ranked_all = rerank_candidates(
            candidates_df,
            w1=w1,
            w2=w2,
            w3=w3_f,
            w4=w4,
            filter_pains=filter_pains,
            tanimoto_threshold=tanimoto_threshold,
            mu_mean_shift=mu_mean_shift,
        )
        top10 = ranked_all.head(10)
        top20 = ranked_all.head(20)

        row: dict[str, float | int] = {
            "w3": w3_f,
            "top10_ood_count": int(top10["is_ood"].sum()) if not top10.empty else 0,
            "top10_track_b_count": (
                int((top10["track"] == "track_b").sum())
                if not top10.empty and "track" in top10.columns
                else 0
            ),
            "top20_ood_count": int(top20["is_ood"].sum()) if not top20.empty else 0,
            "top20_track_b_count": (
                int((top20["track"] == "track_b").sum())
                if not top20.empty and "track" in top20.columns
                else 0
            ),
            "top10_mean_tanimoto": (
                float(top10["max_tanimoto"].mean()) if not top10.empty else 0.0
            ),
        }

        if has_track_a_gt:
            ranked_a = rerank_candidates(
                track_a,
                w1=w1,
                w2=w2,
                w3=w3_f,
                w4=w4,
                filter_pains=filter_pains,
                tanimoto_threshold=tanimoto_threshold,
                mu_mean_shift=mu_mean_shift,
            )
            score_map = dict(zip(ranked_a["drug_id"], ranked_a["score_final"]))
            min_score = float(ranked_a["score_final"].min()) if not ranked_a.empty else 0.0
            scores_a = np.array(
                [score_map.get(did, min_score - 1.0) for did in track_a["drug_id"]],
                dtype=np.float64,
            )
            row["track_a_ndcg_10"] = ndcg_at_k(y_true, scores_a, k=10)
            row["track_a_hit_rate_10"] = hit_rate_at_k(is_hit, scores_a, k=10)
            row["track_a_aurc"] = compute_aurc(errors, scores_a)
            row["track_a_augrc"] = compute_augrc(errors, scores_a)
        else:
            row["track_a_ndcg_10"] = float("nan")
            row["track_a_hit_rate_10"] = float("nan")
            row["track_a_aurc"] = float("nan")
            row["track_a_augrc"] = float("nan")

        rows.append(row)

    return pd.DataFrame(rows)
