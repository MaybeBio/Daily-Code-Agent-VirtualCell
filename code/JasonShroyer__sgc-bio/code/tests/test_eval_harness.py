"""Offline unit tests for sgc_bio eval harness, ExpressionDecoder clamping, and distributional bimodality proxy."""

from __future__ import annotations

import numpy as np
import pytest
import torch

from sgc_bio.cellgemma_prior import ExpressionDecoder
from sgc_bio.eval_harness import (
    assert_zero_split_leakage,
    build_norman_splits,
    compute_additive_prediction,
    compute_train_mean_shift,
    evaluate_prediction_dict,
    pearson_delta,
)
from sgc_bio.truth_proxy import compute_residual_svd_spectrum, sarle_bimodality_coefficient


def test_zero_split_leakage_enforced_and_catches_leaks() -> None:
    genes = [f"G{i}" for i in range(20)]
    singles = list(genes)
    doubles = [f"{genes[i]}_{genes[j]}" for i in range(0, 18, 2) for j in range(i + 1, min(i + 5, 20))]
    splits = build_norman_splits(singles + doubles, seed=42)
    assert_zero_split_leakage(splits)
    assert len(splits["train"]) > 0
    assert len(splits["both_genes_seen"]) > 0
    assert len(splits["one_gene_seen"]) > 0

    # Inject a perturbation leak -> must raise AssertionError!
    leaked = {k: list(v) for k, v in splits.items()}
    leaked["both_genes_seen"].append(leaked["train"][0])
    with pytest.raises(AssertionError):
        assert_zero_split_leakage(leaked)

    # Leakage-free mean shift only uses train_perts!
    rng = np.random.default_rng(0)
    td = {p: rng.normal(0.0, 1.0, size=10).astype(np.float32) for p in singles + doubles}
    ms = compute_train_mean_shift(td, splits["train"])
    # Mutating a held-out test delta must NOT change ms
    td_mut = dict(td)
    td_mut[splits["both_genes_seen"][0]] = np.full(10, 9999.0, dtype=np.float32)
    ms2 = compute_train_mean_shift(td_mut, splits["train"])
    assert np.allclose(ms, ms2)


def test_pearson_delta_and_additive_baseline_exactness() -> None:
    a = np.array([1.0, -2.0, 0.5, 3.0, -1.5], dtype=np.float32)
    b = np.array([-0.5, 1.0, 2.0, -1.0, 0.5], dtype=np.float32)
    assert abs(pearson_delta(a, 2.0 * a) - 1.0) < 1e-6
    assert abs(pearson_delta(a, -a) - (-1.0)) < 1e-6

    mean_d = np.zeros_like(a)
    pred_ab = compute_additive_prediction("GENE1_GENE2", {"GENE1": a, "GENE2": b}, mean_d)
    assert np.allclose(pred_ab, a + b)
    res = evaluate_prediction_dict(["GENE1_GENE2"], {"GENE1_GENE2": pred_ab}, {"GENE1_GENE2": a + b}, de_k=5)
    assert res["pearson_all"] == 1.0 and res["dir_acc_de20"] == 1.0 and res["mse_all"] == 0.0


def test_expression_decoder_non_negativity_clamping() -> None:
    torch.manual_seed(0)
    dec = ExpressionDecoder(input_dim=12, hidden_dims=[16, 16]).eval()
    # Force huge negative raw linear output -> baseline + delta MUST still stay >= 0!
    with torch.no_grad():
        dec.mlp[-1].weight.zero_()
        dec.mlp[-1].bias.fill_(-50.0)
    feats = torch.zeros((8, 12), dtype=torch.float32)
    ctrl = torch.tensor([0.0, 0.05, 0.5, 1.0, 2.5, 5.0, 10.0, 0.001], dtype=torch.float32)
    with torch.no_grad():
        deltas = dec(feats, ctrl).squeeze(-1)
    pred_expr = ctrl + deltas
    assert torch.all(torch.isfinite(pred_expr))
    assert torch.all(pred_expr >= -1e-5)


def test_bimodality_and_low_rank_svd_detection() -> None:
    rng = np.random.default_rng(7)
    unimodal = rng.normal(loc=2.0, scale=0.3, size=500)
    bimodal = np.concatenate([rng.normal(0.0, 0.15, size=250), rng.normal(4.0, 0.15, size=250)])
    bc_uni = sarle_bimodality_coefficient(unimodal)
    bc_bi = sarle_bimodality_coefficient(bimodal)
    assert bc_uni < 5.0 / 9.0
    assert bc_bi > 0.75

    # Exact rank-3 matrix should report rank_90 <= 3
    U = rng.normal(size=(30, 3))
    V = rng.normal(size=(3, 100))
    spec = compute_residual_svd_spectrum(U @ V)
    assert spec["rank_80"] <= 3 and spec["rank_90"] <= 3
