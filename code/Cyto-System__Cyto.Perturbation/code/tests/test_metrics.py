"""Unit tests for RELAY evaluation metrics, Gene Prior, bootstrap CIs, and Eq. 3 MSE decomposition."""

from __future__ import annotations

import numpy as np
import pytest

from relay import (
    compute_binary_metrics,
    compute_profile_decomposition,
    compute_three_class_metrics,
    fit_gene_prior,
    paired_bootstrap_perturbqa,
    paired_bootstrap_shared_compounds,
)


def test_wg_bacc_exact_formula_and_gene_prior_chance() -> None:
    # Gene A: 3 pos, 1 neg -> w_A = 3*1/(3+1) = 0.75; perfect BAcc = 1.0
    # Gene B: 2 pos, 2 neg -> w_B = 2*2/(2+2) = 1.00; TPR=0.5, TNR=0.5 -> BAcc = 0.5
    # Gene C: single-class (all 0) -> excluded from mixed-label within-gene metrics
    genes = ["A", "A", "A", "A", "B", "B", "B", "B", "C", "C"]
    y_true = np.array([1, 1, 1, 0, 1, 1, 0, 0, 0, 0], dtype=np.int8)
    preds = np.array([1, 1, 1, 0, 1, 0, 1, 0, 0, 0], dtype=np.int8)
    scores = np.array([0.9, 0.8, 0.7, 0.1, 0.8, 0.2, 0.7, 0.1, 0.1, 0.2], dtype=np.float64)

    res = compute_binary_metrics(y_true, scores, preds, genes)
    expected_wg = (0.75 * 1.0 + 1.0 * 0.5) / (0.75 + 1.0)
    assert res["evaluable_genes"] == 2
    assert res["mixed_queries"] == 8
    assert res["wg_bacc"] == pytest.approx(expected_wg, abs=1e-12)
    assert res["pg_bacc"] == pytest.approx(0.75, abs=1e-12)

    # Training-only gene prior is constant within each gene -> WG-BAcc = pgBAcc = pgAUROC = 0.5
    prior = fit_gene_prior(genes, y_true)
    gp_scores, gp_preds = prior.predict(genes)
    gp_res = compute_binary_metrics(y_true, gp_scores, gp_preds, genes)
    assert gp_res["wg_bacc"] == pytest.approx(0.5)
    assert gp_res["pg_bacc"] == pytest.approx(0.5)
    assert gp_res["pg_auroc"] == pytest.approx(0.5)


def test_gene_prior_tie_and_unseen_fallback() -> None:
    # Pooled rate = 3/5 = 0.6 > 0.5 -> fallback = 1
    # Gene TIE has 1 pos, 1 neg -> pi(TIE) = 0.5 -> falls back to 1
    prior = fit_gene_prior(["POS", "POS", "TIE", "TIE", "NEG"], [1, 1, 1, 0, 0])
    assert prior.fallback_label == 1
    scores, preds = prior.predict(["POS", "NEG", "TIE", "UNSEEN"])
    assert preds.tolist() == [1, 0, 1, 1]
    assert scores[3] == pytest.approx(0.6)


def test_three_class_metrics() -> None:
    y_true = np.array([0, 0, 1, 1, 2, 2], dtype=np.int8)
    y_pred = np.array([0, 0, 1, 2, 2, 2], dtype=np.int8)
    res = compute_three_class_metrics(y_true, y_pred)
    assert res["per_class"]["non_de"]["f1"] == pytest.approx(1.0)
    assert res["per_class"]["down"]["f1"] == pytest.approx(2.0 / 3.0)
    assert res["per_class"]["up"]["f1"] == pytest.approx(0.8)
    assert res["macro_f1"] == pytest.approx((1.0 + 2.0 / 3.0 + 0.8) / 3.0)


def test_profile_mse_decomposition_exact_identity() -> None:
    rng = np.random.default_rng(42)
    observed = rng.normal(0.05, 0.2, size=(40, 100))
    train_means = observed.mean(axis=0) + rng.normal(0, 0.01, size=100)
    # Build predictor with intentional offset shift and amplitude overshoot
    predicted = 0.7 * train_means[None, :] + 1.4 * (observed - observed.mean(axis=0)) + rng.normal(0, 0.1, size=(40, 100))

    dec = compute_profile_decomposition(observed, predicted, train_gene_means=train_means)
    reconstructed = dec["gene_level_error"] + dec["amplitude_error"] + dec["unexplained_error"]
    assert dec["mse"] == pytest.approx(reconstructed, abs=1e-12)
    assert dec["decomposition_residual"] < 1e-12
    # Mean restoration + oracle amplitude scaling must strictly improve MSE over overshooting predictor
    assert dec["mse_mean_and_oracle_amplitude_x1e3"] < dec["mse_x1e3"]

    # Zero-contrast gene-mean predictor has amplitude_error = 0 and eta = 0
    gm_pred = np.broadcast_to(train_means[None, :], observed.shape)
    gm_dec = compute_profile_decomposition(observed, gm_pred, train_gene_means=train_means)
    assert gm_dec["amplitude_error"] == pytest.approx(0.0)
    assert gm_dec["eta"] == pytest.approx(0.0)
    assert gm_dec["slope"] == pytest.approx(1.0)


def test_paired_bootstrap_protocols() -> None:
    rng = np.random.default_rng(7)
    perts = [f"P{i}" for i in range(12) for _ in range(4)]
    genes = [f"G{j}" for _ in range(12) for j in range(4)]
    y = rng.integers(0, 2, size=len(perts), dtype=np.int8)
    # Ensure mixed labels for every gene
    for j in range(4):
        y[j] = 1
        y[4 + j] = 0
    # Model A is strongly correlated with truth; Model B is constant chance
    scores_a = y.astype(np.float64) * 0.8 + rng.normal(0, 0.1, size=len(y))
    preds_a = (scores_a > 0.4).astype(np.int8)
    scores_b = np.full(len(y), 0.5, dtype=np.float64)
    preds_b = np.zeros(len(y), dtype=np.int8)

    cells_data = {
        "cell1": {
            "perturbations": perts,
            "genes": genes,
            "y_true": y,
            "scores_a": scores_a,
            "preds_a": preds_a,
            "scores_b": scores_b,
            "preds_b": preds_b,
        }
    }
    res_pq = paired_bootstrap_perturbqa(cells_data, n_replicates=200, seed=17)
    res_gt = paired_bootstrap_shared_compounds(cells_data, n_replicates=200, seed=17)

    for res in (res_pq, res_gt):
        assert res["wg_bacc"]["delta"] > 0.2
        assert res["wg_bacc"]["ci_low"] > 0.0
        assert res["pg_auroc"]["ci_low"] > 0.0
        assert res["macro_f1"]["ci_low"] > 0.0
