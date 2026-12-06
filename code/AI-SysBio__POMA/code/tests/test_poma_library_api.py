"""Unit tests for the high-level modular `poma` library API."""

from __future__ import annotations

import pytest
import torch
import torch.nn as nn

from poma import (
    BayesianPOMA,
    ContinuousBackbone,
    CrossModalPOMA,
    DependencyMapper,
    DiscreteBackbone,
    POMA,
    POMAGenerator,
    bidirectional_score,
    context_matched_log_ratio,
)


@pytest.mark.parametrize(
    "dist",
    ["mvn", "mvt", "gmm", "hurdle", "tobit", "banded_lowrank", "gaussian", "kumaraswamy", "zinb"],
)
def test_poma_all_distributions_predict_and_nll(dist: str) -> None:
    torch.manual_seed(0)
    bsz, k_dim, h_dim = 4, 8, 32
    model = POMA(hidden_dim=h_dim, distribution=dist, rank=3, num_components=2)
    h = torch.randn(bsz, k_dim, h_dim)

    if dist == "kumaraswamy":
        y = torch.rand(bsz, k_dim).clamp(0.05, 0.95)
    elif dist in ("hurdle", "tobit"):
        y = torch.relu(torch.randn(bsz, k_dim))
    elif dist == "zinb":
        y = torch.randint(0, 20, (bsz, k_dim)).float()
    else:
        y = torch.randn(bsz, k_dim)

    pred = model.predict(h)
    assert pred.mean.shape == (bsz, k_dim)
    assert pred.variance.shape == (bsz, k_dim)
    assert torch.isfinite(pred.mean).all()
    assert (pred.variance > 0).all()

    loss = model.nll(h, y)
    assert torch.isfinite(loss)
    loss.backward()


@pytest.mark.parametrize("dist", ["mvn", "mvt", "gmm", "banded_lowrank"])
def test_poma_analytical_conditioning(dist: str) -> None:
    torch.manual_seed(1)
    bsz, k_dim, h_dim = 3, 10, 32
    model = POMA(hidden_dim=h_dim, distribution=dist, rank=3, num_components=2)
    h = torch.randn(bsz, k_dim, h_dim)
    y = torch.randn(bsz, k_dim)
    obs_mask = torch.zeros(bsz, k_dim, dtype=torch.bool)
    obs_mask[:, :5] = True

    cond = model.condition(h, y, obs_mask)
    assert cond.mean.shape == (bsz, k_dim)
    assert cond.variance.shape == (bsz, k_dim)
    assert torch.isfinite(cond.mean).all()
    assert torch.allclose(cond.mean[:, :5], y[:, :5], atol=1e-4)


def test_bayesian_poma_and_dependency_maps() -> None:
    torch.manual_seed(2)
    bsz, k_dim, h_dim = 12, 6, 32
    model = POMA(hidden_dim=h_dim, distribution="mvn", rank=3)
    h = torch.randn(bsz, k_dim, h_dim)
    y = torch.randn(bsz, k_dim)
    obs = torch.ones(bsz, k_dim, dtype=torch.bool)

    bayes = BayesianPOMA(model, prior_precision=2.0).fit(h, y, obs)
    unc = bayes.decompose_uncertainty(h[:3])
    assert unc["epistemic_var"].shape == (3, k_dim)
    assert (unc["total_var"] >= unc["aleatoric_var"] - 1e-5).all()

    lo, hi = torch.full((k_dim,), -1.0), torch.full((k_dim,), 1.0)
    feas = bayes.joint_feasibility(h[:3], lo, hi, n_mc=64)
    assert feas.shape == (3,)
    assert ((feas >= 0.0) & (feas <= 1.0)).all()

    evsi = bayes.evsi_per_cost(h[:2], lo, hi, assay_costs=torch.ones(k_dim), n_fantasies=8)
    assert evsi.shape == (2, k_dim)
    assert (evsi >= 0.0).all()

    dep = DependencyMapper.continuous_dependency_map(model, h[:2])
    assert dep.covariance.shape == (2, k_dim, k_dim)
    assert dep.precision.shape == (2, k_dim, k_dim)
    # Verify exact Woodbury precision identity: Sigma @ Sigma^{-1} == I
    eye_check = torch.bmm(dep.covariance, dep.precision)
    assert torch.allclose(eye_check, torch.eye(k_dim).unsqueeze(0).expand(2, -1, -1), atol=1e-3)


def test_cross_modal_poma_and_generator() -> None:
    torch.manual_seed(3)
    disc_bb = DiscreteBackbone.from_module(nn.Embedding(24, 32), nn.Linear(32, 24), hidden_dim=32, vocab_size=24, freeze=False)
    cont_bb = ContinuousBackbone.from_module(nn.Linear(10, 16), hidden_dim=16, freeze=False)
    cross = CrossModalPOMA(primary_dim=32, partner_dim=16, adapter_dim=32, num_heads=4)

    toks = torch.randint(0, 24, (4, 8))
    cont_in = torch.randn(4, 6, 10)
    h_d = disc_bb.encode(toks)
    h_c = cont_bb.encode(cont_in)
    h_ctx = cross.contextualize(h_d.hidden_states, h_c.hidden_states)
    assert h_ctx.shape == h_d.hidden_states.shape

    # Context-matched log ratio cancels row-wise constant shift identically!
    ll = torch.randn(4, 4)
    shift = torch.tensor([[5.0], [-3.0], [1.5], [2.0]])
    r1 = context_matched_log_ratio(ll, reference_dim=1, aggregation="log_mean_exp")
    r2 = context_matched_log_ratio(ll + shift, reference_dim=1, aggregation="log_mean_exp")
    assert torch.allclose(r1, r2, atol=1e-5)

    loss = cross.alignment_loss(ll, ll.T, temperature=0.15, context_matched=True)
    assert torch.isfinite(loss)
    sc = bidirectional_score(r1[0], r1[:, 0], alpha=0.5)
    assert sc.shape == (4,)

    gen = POMAGenerator(
        log_prior_fn=lambda s: 0.0,
        log_utility_fn=lambda s: float(s.count("A")),
        alphabet="ACDE",
        beta=1.0,
    )
    res_mh = gen.sample_exact_local_mh("CCCC", [0, 1, 2, 3], n_steps=20, seed=7)
    res_gb = gen.sample_coordinate_gibbs("CCCC", [0, 1, 2, 3], n_steps=20, seed=7)
    assert res_mh.best_log_target >= 0.0
    assert res_gb.best_log_target >= 0.0
