"""Unit tests for ranking metrics, AURC/AUGRC, 3-axis reranker, and Pareto sorting."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from cellrank_uq.metrics import (
    compute_augrc,
    compute_aurc,
    hit_rate_at_k,
    ndcg_at_k,
    risk_at_coverage,
    risk_coverage_curve,
    spearman_rho,
    top_k_developability_metrics,
)
from cellrank_uq.reranker import (
    compute_uncertainty_penalty,
    morgan_knn_loo_baseline,
    pairwise_jaccard_at_k,
    pareto_non_dominated_sort,
    rerank_candidates,
    robust_zscore,
    standard_zscore,
    sweep_w3_ood_sensitivity,
)


def test_ranking_and_correlation_metrics() -> None:
    y_true = np.array([3.0, 2.0, 1.0, 0.0, -1.0])
    perfect_score = np.array([5.0, 4.0, 3.0, 2.0, 1.0])
    reversed_score = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
    is_hit = np.array([1, 1, 0, 0, 0])

    assert ndcg_at_k(y_true, perfect_score, k=3) == pytest.approx(1.0)
    assert ndcg_at_k(y_true, reversed_score, k=3) < 0.5
    assert hit_rate_at_k(is_hit, perfect_score, k=2) == pytest.approx(1.0)
    assert hit_rate_at_k(is_hit, reversed_score, k=2) == pytest.approx(0.0)

    assert spearman_rho(y_true, perfect_score) == pytest.approx(1.0)
    assert spearman_rho(y_true, np.ones_like(y_true)) == pytest.approx(0.0)


def test_selective_prediction_aurc_and_augrc() -> None:
    errors = np.array([0.0, 0.0, 0.0, 1.0, 1.0])
    good_conf = np.array([0.9, 0.8, 0.7, 0.2, 0.1])
    bad_conf = np.array([0.1, 0.2, 0.3, 0.8, 0.9])

    cov, risks = risk_coverage_curve(errors, good_conf)
    assert cov[-1] == pytest.approx(1.0)
    assert risks[2] == pytest.approx(0.0)

    aurc_good = compute_aurc(errors, good_conf)
    augrc_good = compute_augrc(errors, good_conf)
    aurc_bad = compute_aurc(errors, bad_conf)
    augrc_bad = compute_augrc(errors, bad_conf)

    assert augrc_good <= aurc_good
    assert aurc_good < aurc_bad
    assert augrc_good < augrc_bad
    assert risk_at_coverage(errors, good_conf, target_coverage=0.60) == pytest.approx(0.0)


def test_uncertainty_pareto_and_reranker() -> None:
    z = robust_zscore(np.array([1.0, 2.0, 3.0, 4.0, 5.0]))
    assert np.median(z) == pytest.approx(0.0)

    jac = pairwise_jaccard_at_k([["A", "B", "C"], ["A", "B", "D"], ["A", "B", "C"]], k=3)
    assert 0.5 < jac < 1.0

    p_unc = compute_uncertainty_penalty(
        np.array([0.1, 0.5, 0.9]), np.array([0.0, 0.2, 0.4])
    )
    assert np.all((p_unc >= 0.0) & (p_unc <= 1.0))
    assert p_unc[0] == pytest.approx(0.0)
    assert p_unc[2] == pytest.approx(1.0)

    df = pd.DataFrame(
        [
            {
                "drug_id": "d1",
                "mu_eff": 0.4,
                "sigma_lfc": 0.01,
                "rank_disagreement": 0.1,
                "max_tanimoto": 0.8,
                "dev_score": 0.8,
                "pains_alert": False,
                "qed": 0.8,
                "brenk_alert": False,
                "murcko_scaffold": "c1ccccc1",
            },
            {
                "drug_id": "d2",
                "mu_eff": 0.1,
                "sigma_lfc": 0.2,
                "rank_disagreement": 0.5,
                "max_tanimoto": 0.2,
                "dev_score": 0.3,
                "pains_alert": False,
                "qed": 0.3,
                "brenk_alert": True,
                "murcko_scaffold": "c1ccncc1",
            },
            {
                "drug_id": "d3_pains",
                "mu_eff": 0.9,
                "sigma_lfc": 0.01,
                "rank_disagreement": 0.1,
                "max_tanimoto": 0.9,
                "dev_score": 0.9,
                "pains_alert": True,
                "qed": 0.9,
                "brenk_alert": False,
                "murcko_scaffold": "c1ccccc1",
            },
        ]
    )

    ranked = rerank_candidates(df, w1=1.0, w2=0.35, w3=0.35, w4=0.20, filter_pains=True)
    assert list(ranked["drug_id"]) == ["d1", "d2"]
    assert ranked.loc[0, "pareto_front"] == 1
    assert bool(ranked.loc[0, "is_pareto_optimal"]) is True

    dev_m = top_k_developability_metrics(ranked, "score_final", k=2)
    assert dev_m["top10_mean_qed"] == pytest.approx(0.55)
    assert dev_m["top10_brenk_rate"] == pytest.approx(0.5)
    assert dev_m["top10_scaffold_diversity"] == pytest.approx(1.0)

    # Direct Pareto check with explicit non-dominated pair
    pdf = pd.DataFrame(
        [
            {"eff_z": 1.0, "p_unc": 0.5, "ad_penalty": 0.0, "dev_score": 0.5},
            {"eff_z": 0.5, "p_unc": 0.1, "ad_penalty": 0.0, "dev_score": 0.5},
            {"eff_z": 0.2, "p_unc": 0.6, "ad_penalty": 0.1, "dev_score": 0.4},
        ]
    )
    fronts = pareto_non_dominated_sort(pdf)
    assert list(fronts) == [1, 1, 2]


def test_morgan_knn_loo_baseline() -> None:
    smiles = [
        "CC(=O)Oc1ccccc1C(=O)O",  # Aspirin
        "CC(=O)Nc1ccc(O)cc1",  # Acetaminophen
        "CC(C)Cc1ccc(C(C)C(=O)O)cc1",  # Ibuprofen
        "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",  # Caffeine
    ]
    y_true = np.array([1.0, 2.0, 3.0, 4.0])
    preds = morgan_knn_loo_baseline(smiles, y_true, k=2)
    assert preds.shape == y_true.shape
    assert np.all(np.isfinite(preds))
    # Verify LOO did not trivially copy self
    assert not np.allclose(preds, y_true)


def test_zero_inflation_no_iqr_collapse_and_cv_uq() -> None:
    shift = 0.0175
    # 6/10 drugs have identical baseline-only predictions (IQR == 0, sigma_lfc == 0)
    mu_eff = np.array([shift] * 6 + [0.050, 0.032, 0.018, -0.010], dtype=np.float64)
    sigma_lfc = np.array([0.0] * 6 + [0.001, 0.004, 0.006, 0.002], dtype=np.float64)
    rank_dis = np.array([0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.25, 0.40, 0.60, 0.35])

    z = standard_zscore(mu_eff, clip=3.0)
    assert np.all(np.isfinite(z))
    assert np.all((z >= -3.0) & (z <= 3.0))
    # Verify no IQR explosion (robust_zscore would divide by ~0.012 and blow up, whereas std keeps unit scale)
    assert np.max(np.abs(z)) <= 3.0

    p_unc = compute_uncertainty_penalty(
        sigma_lfc,
        rank_dis,
        mu_eff=mu_eff,
        mu_mean_shift=shift,
    )
    assert np.all(np.isfinite(p_unc))
    assert np.all((p_unc >= 0.0) & (p_unc <= 1.0))
    # Zero-residual drugs receive neutral 0.5 LFC volatility term -> p_unc >= 0.25 even if rank_dis == min
    assert np.all(p_unc[:6] >= 0.25)
    # Confident strong-signal active drug (idx 6) beats zero-residual drug (idx 0) with similar rank_dis
    assert p_unc[6] < p_unc[0]

    df = pd.DataFrame(
        {
            "drug_id": [f"d{i}" for i in range(len(mu_eff))],
            "mu_eff": mu_eff,
            "sigma_lfc": sigma_lfc,
            "rank_disagreement": rank_dis,
            "max_tanimoto": [0.7] * len(mu_eff),
            "dev_score": [0.5] * len(mu_eff),
            "pains_alert": [False] * len(mu_eff),
        }
    )
    ranked = rerank_candidates(df, filter_pains=False, mu_mean_shift=shift)
    assert np.all(np.isfinite(ranked["eff_z"]))
    assert np.all((ranked["eff_z"] >= -3.0) & (ranked["eff_z"] <= 3.0))
    assert np.all(np.isfinite(ranked["p_unc"]))
    assert np.all((ranked["p_unc"] >= 0.0) & (ranked["p_unc"] <= 1.0))
    assert ranked.iloc[0]["drug_id"] == "d6"


def test_pains_filter_isolation() -> None:
    df = pd.DataFrame(
        [
            {
                "drug_id": "clean_1",
                "mu_eff": 0.03,
                "sigma_lfc": 0.002,
                "rank_disagreement": 0.3,
                "max_tanimoto": 0.8,
                "dev_score": 0.7,
                "pains_alert": False,
            },
            {
                "drug_id": "pains_high",
                "mu_eff": 0.06,
                "sigma_lfc": 0.001,
                "rank_disagreement": 0.2,
                "max_tanimoto": 0.9,
                "dev_score": 0.8,
                "pains_alert": True,
            },
            {
                "drug_id": "clean_2",
                "mu_eff": 0.01,
                "sigma_lfc": 0.004,
                "rank_disagreement": 0.5,
                "max_tanimoto": 0.5,
                "dev_score": 0.4,
                "pains_alert": False,
            },
        ]
    )

    unfiltered = rerank_candidates(df, filter_pains=False)
    assert len(unfiltered) == 3
    assert "pains_high" in set(unfiltered["drug_id"])

    filtered = rerank_candidates(df, filter_pains=True)
    assert list(filtered["drug_id"]) == ["clean_1", "clean_2"]
    assert "pains_high" not in set(filtered["drug_id"])


def test_sweep_w3_ood_sensitivity() -> None:
    rows = []
    # 10 Track A in-domain drugs (low-to-moderate efficacy) + 10 Track B OOD drugs (high efficacy)
    for i in range(10):
        rows.append(
            {
                "drug_id": f"a_{i}",
                "track": "track_a",
                "mu_eff": 0.030 + 0.001 * i,
                "sigma_lfc": 0.001,
                "rank_disagreement": 0.2,
                "max_tanimoto": 0.75,
                "dev_score": 0.6,
                "pains_alert": False,
                "true_pathway_lfc": 0.4 + 0.05 * i,
                "is_hit": i >= 5,
            }
        )
        rows.append(
            {
                "drug_id": f"b_{i}",
                "track": "track_b",
                "mu_eff": 0.042 + 0.0005 * i,
                "sigma_lfc": 0.001,
                "rank_disagreement": 0.2,
                "max_tanimoto": 0.05,
                "dev_score": 0.6,
                "pains_alert": False,
                "true_pathway_lfc": float("nan"),
                "is_hit": pd.NA,
            }
        )
    df = pd.DataFrame(rows)
    sweep = sweep_w3_ood_sensitivity(df, w3_values=[0.0, 1.0, 4.0], filter_pains=True)
    expected_cols = {
        "w3",
        "top10_ood_count",
        "top10_track_b_count",
        "top20_ood_count",
        "top20_track_b_count",
        "top10_mean_tanimoto",
        "track_a_ndcg_10",
        "track_a_hit_rate_10",
        "track_a_aurc",
        "track_a_augrc",
    }
    assert expected_cols.issubset(set(sweep.columns))
    assert len(sweep) == 3
    assert sweep.loc[sweep["w3"] == 4.0, "top10_ood_count"].iloc[0] < sweep.loc[
        sweep["w3"] == 0.0, "top10_ood_count"
    ].iloc[0]
    assert sweep.loc[sweep["w3"] == 4.0, "top10_track_b_count"].iloc[0] == 0
    assert np.all(np.isfinite(sweep["track_a_ndcg_10"]))
