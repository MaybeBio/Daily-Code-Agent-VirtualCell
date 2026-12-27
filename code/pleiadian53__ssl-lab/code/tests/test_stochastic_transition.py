"""Tests for ssllab.generative.stochastic_transition, the round-18 arms.

The properties checked here are the ones the round's reading depends on. Each arm must start as the plain
affine map, so that randomness is learned rather than assumed. Switching the randomness off must return the
deterministic arm exactly, so that a difference between arms cannot come from a disturbed random stream.
And the three forms must differ in what they can express: additive noise has to be unable to split a cloud,
while the mixture has to split one.
"""
from __future__ import annotations

import numpy as np
import pytest
import torch

from ssllab.eval.population import bic_gain
from ssllab.generative.stochastic_transition import (
    STOCHASTIC_ARMS,
    BlurTransition,
    MixtureTransition,
    build_stochastic_transition,
    learned_randomness,
    set_sampling,
)
from ssllab.generative.transition import identity_start_deviation

DIM = 32
N_PERTS, N_GENES = 12, 20


def _pert_gene():
    m = torch.zeros(N_PERTS, N_GENES)
    m[torch.arange(N_PERTS), torch.arange(N_PERTS) % N_GENES] = 1.0
    return m


def _arm(name, seed=0, **kw):
    torch.manual_seed(seed)
    return build_stochastic_transition(name, _pert_gene(), dim=DIM, **kw)


@pytest.mark.parametrize("arm", STOCHASTIC_ARMS)
def test_every_arm_starts_as_the_identity_map(arm):
    """Gate (a): with the draw switched off, an untrained arm leaves every latent where it is."""
    model = set_sampling(_arm(arm), False)
    z = torch.randn(64, DIM)
    assert identity_start_deviation(model, z, [0, 1, 5]) < 1e-6


@pytest.mark.parametrize("arm", STOCHASTIC_ARMS)
def test_switching_the_draw_off_reproduces_the_deterministic_arm(arm):
    """Gate (d): the extra generator must not disturb the shared one, nor the map itself."""
    model, det = _arm(arm), _arm("det")
    set_sampling(model, False)
    z = torch.randn(48, DIM)
    pid = torch.tensor([4])
    assert torch.allclose(model.pushforward(z, pid), det.pushforward(z, pid), atol=1e-6)


@pytest.mark.parametrize("arm", ("blur", "coef", "mix"))
def test_switching_the_draw_off_and_on_again_restores_it(arm):
    """The gates check an arm before training, so the switch has to be two-way.

    A one-way switch would be silent and expensive: an arm checked with its draw off would then train as
    its own control, and the round would compare a deterministic model with itself.
    """
    model = _arm(arm)
    set_sampling(model, False)
    set_sampling(model, True)
    with torch.no_grad():
        for q in model.parameters():
            q.add_(torch.randn_like(q) * 0.05)
    z, pid = torch.randn(256, DIM), torch.tensor([3])
    torch.manual_seed(1)
    a = model.pushforward(z, pid).detach()
    torch.manual_seed(2)
    b = model.pushforward(z, pid).detach()
    assert float((a - b).std()) > 1e-4, f"{arm} stayed deterministic after being switched back on"


@pytest.mark.parametrize("arm", STOCHASTIC_ARMS)
def test_every_arm_offers_the_transition_interface(arm):
    """Training and scoring call these two, so every arm must answer them."""
    model = _arm(arm)
    z, pid = torch.randn(16, DIM), torch.tensor([2])
    assert model.pushforward(z, pid).shape == z.shape
    assert torch.isfinite(model.action_energy(pid))


@pytest.mark.parametrize("arm", ("blur", "coef", "mix"))
def test_an_untrained_arm_barely_varies(arm):
    """The learned randomness starts small: two draws agree to well under a standardized latent's scale."""
    model = _arm(arm)
    z, pid = torch.randn(256, DIM), torch.tensor([7])
    torch.manual_seed(1)
    a = model.pushforward(z, pid).detach()
    torch.manual_seed(2)
    b = model.pushforward(z, pid).detach()
    assert float((a - b).std()) < 0.15


def test_blur_and_coef_start_with_the_same_amount_of_randomness():
    """Otherwise a contrast between the two forms would price their starting points instead.

    ``coef`` draws coefficients, not displacements, and the learned basis amplifies a coefficient by about
    ``sqrt(num_generators)`` on its way to the latent. Left at the operator's own default this arm would
    begin about four times noisier than ``blur``.
    """
    z, pid = torch.randn(512, DIM), torch.tensor([3])
    spread = {}
    for arm in ("blur", "coef"):
        model = _arm(arm)
        torch.manual_seed(1)
        a = model.pushforward(z, pid).detach()
        torch.manual_seed(2)
        b = model.pushforward(z, pid).detach()
        spread[arm] = float((a - b).std())
    assert spread["coef"] == pytest.approx(spread["blur"], rel=0.3), spread


@pytest.mark.parametrize("arm", ("blur", "coef", "mix"))
def test_a_trained_looking_arm_does_vary(arm):
    """With the heads pushed away from their start, the arm really does draw different outcomes."""
    model = _arm(arm)
    with torch.no_grad():
        for p in model.parameters():
            p.add_(torch.randn_like(p) * 0.05)
    z, pid = torch.randn(256, DIM), torch.tensor([7])
    torch.manual_seed(1)
    a = model.pushforward(z, pid)
    torch.manual_seed(2)
    b = model.pushforward(z, pid)
    assert float((a - b).std()) > 1e-4


def test_gradients_reach_every_head():
    """Each arm's extra head must train, or the arm is its control carrying wasted parameters.

    The map is nudged off the identity first. For ``mix`` that is not a convenience: the gradient reaching
    the responder probability is proportional to how far the map moves a cell, so an identity map gives it
    nothing to grade, which the next test pins down on its own.
    """
    for arm, name in (("blur", "head"), ("coef", "log_sigma"), ("mix", "head")):
        model = _arm(arm)
        base = model.base if hasattr(model, "base") else model
        with torch.no_grad():
            base.residual[-1].bias.fill_(2.0)
        out = model.pushforward(torch.randn(32, DIM), torch.tensor([1]))
        out.square().mean().backward()
        head = getattr(model, name)
        grads = [p.grad for p in head.parameters() if p.grad is not None]
        assert grads, f"{arm}: no gradient reached {name}"
        assert any(float(g.abs().sum()) > 0 for g in grads), f"{arm}: {name} received only zero gradients"


def test_the_mixture_probability_cannot_learn_while_the_map_is_the_identity():
    """A documented property, not a defect: pinned here so a silent change to it is caught.

    While the map leaves cells where they are, moving a cell and not moving it give the same answer, so the
    share of responders has nothing to grade and stays at its starting value early in training.
    """
    model = _arm("mix")
    model.pushforward(torch.randn(32, DIM), torch.tensor([1])).square().mean().backward()
    assert all(float(p.grad.abs().sum()) == 0 for p in model.head.parameters() if p.grad is not None)


# --------------------------------------------------------------------------- #
# What each form can and cannot express: the round's whole argument
# --------------------------------------------------------------------------- #
def _bimodality(cloud: torch.Tensor) -> float:
    return bic_gain(cloud[:, :5].double().numpy(), n_init=2, seed=0)


@torch.no_grad()
def test_additive_noise_cannot_split_a_cloud_but_the_mixture_can():
    """The claim the round rests on, checked directly on clouds the two arms generate.

    Both arms are given the same strong affine map, which moves every cell far from where it started. The
    mixture is told that only half the cells respond. Additive noise is given a large spread. Only the
    mixture should produce a population that two groups describe better than one.
    """
    torch.manual_seed(3)
    z = torch.randn(1200, DIM)
    pid = torch.tensor([6])

    blur = _arm("blur")
    mix = _arm("mix")
    for model in (blur, mix):                     # the same large shift in both arms
        with torch.no_grad():
            model.base.residual[-1].bias.fill_(0.0)
            model.base.residual[-1].bias[:5] = 8.0
    with torch.no_grad():
        blur.head[-1].bias[blur.dim * blur.rank:] = np.log(1.5)      # a wide, correlated-free spread
        mix.head[-1].bias.fill_(0.0)                                 # responder probability one half

    assert mix.responder_prob(pid) == pytest.approx(0.5, abs=0.02)
    assert _bimodality(mix.pushforward(z, pid)) > 200
    assert _bimodality(blur.pushforward(z, pid)) < 50


@torch.no_grad()
def test_the_mixture_moves_about_the_share_of_cells_it_claims():
    """``pi_p`` is meant to be readable as the share of responders, so it has to be the share in fact."""
    torch.manual_seed(4)
    mix = _arm("mix")
    with torch.no_grad():
        mix.base.residual[-1].bias.fill_(5.0)
        mix.head[-1].bias.fill_(-1.0)                                # about 27% respond
    z, pid = torch.randn(4000, DIM), torch.tensor([6])
    moved = (mix.pushforward(z, pid) - z).norm(dim=-1) > 1e-3
    assert float(moved.float().mean()) == pytest.approx(float(mix.responder_prob(pid)), abs=0.03)


# --------------------------------------------------------------------------- #
# Reporting
# --------------------------------------------------------------------------- #
def test_learned_randomness_reports_each_arm_in_its_own_terms():
    assert learned_randomness(_arm("det"), torch.tensor([1])) == {}
    assert "spread" in learned_randomness(_arm("blur"), torch.tensor([1]))
    assert "coef_spread" in learned_randomness(_arm("coef"), torch.tensor([1]))
    report = learned_randomness(_arm("mix"), torch.tensor([1]))
    assert report["responder_prob"] > 0.99, "an untrained mixture should move nearly every cell"


def test_blur_covariance_is_low_rank_plus_diagonal():
    model = _arm("blur", rank=4)
    factor, sigma = model.noise_params(torch.tensor([2]))
    assert factor.shape == (DIM, 4)
    assert sigma.shape == (DIM,)
    assert bool((sigma > 0).all())


def test_an_unknown_arm_is_refused():
    with pytest.raises(ValueError, match="unknown arm"):
        build_stochastic_transition("gaussian", _pert_gene(), dim=DIM)


def test_isinstance_relations_hold_for_the_reporting_helpers():
    assert isinstance(_arm("blur"), BlurTransition)
    assert isinstance(_arm("mix"), MixtureTransition)


# --------------------------------------------------------------------------- #
# The rest of the pipeline has to be able to read a trained arm back
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("arm", STOCHASTIC_ARMS)
def test_a_saved_arm_loads_through_the_shared_checkpoint_path(arm, tmp_path):
    """Every readout script rebuilds a transition through ``load_transition``.

    If it does not know an arm, nothing downstream can score it, and the failure appears only after the
    training has been paid for. The two rounds' arm names do not overlap, which is what lets one loader
    serve both.
    """
    from ssllab.generative.perturb import load_transition

    model = _arm(arm)
    recipe = {"arm": arm, "num_generators": 16, "gene_dim": 64, "cond_dim": 128,
              "compose": "additive", "hidden": 256, "rank": 8}
    path = tmp_path / "transition.pt"
    ctrl = torch.randn(128, DIM)
    torch.save({"model": model.state_dict(), "arm": arm, "recipe": recipe, "dim": DIM,
                "n_perts": N_PERTS, "pert_gene": _pert_gene(), "mean": torch.zeros(DIM),
                "std": torch.ones(DIM), "ctrl_pool": ctrl, "latent_source": {"kind": "test"}}, path)

    bundle = load_transition(path, "cpu")
    assert bundle["arm"] == arm
    out = bundle["model"].pushforward(ctrl[:16], torch.tensor([2]))
    assert out.shape == (16, DIM) and torch.isfinite(out).all()


@pytest.mark.parametrize("arm", ("blur", "coef", "mix"))
def test_a_loaded_arm_still_draws(arm, tmp_path):
    """A stochastic arm is graded on a sample from it, so loading must not leave the draw switched off."""
    from ssllab.generative.perturb import load_transition

    model = _arm(arm)
    with torch.no_grad():
        for q in model.parameters():
            q.add_(torch.randn_like(q) * 0.05)
        if arm == "mix":
            # An untrained mixture moves about 99.75% of cells, so two draws of a small cloud agree by
            # chance and the test would pass whether or not the draw survived the round trip. A trained
            # mixture is what this has to check, so the probability is set to one half.
            model.head[-1].bias.fill_(0.0)
            model.base.residual[-1].bias.fill_(3.0)
    path = tmp_path / "transition.pt"
    ctrl = torch.randn(128, DIM)
    torch.save({"model": model.state_dict(), "arm": arm,
                "recipe": {"arm": arm, "num_generators": 16, "gene_dim": 64, "cond_dim": 128,
                           "compose": "additive", "hidden": 256, "rank": 8},
                "dim": DIM, "n_perts": N_PERTS, "pert_gene": _pert_gene(), "mean": torch.zeros(DIM),
                "std": torch.ones(DIM), "ctrl_pool": ctrl, "latent_source": {"kind": "test"}}, path)

    loaded = load_transition(path, "cpu")["model"]
    torch.manual_seed(1)
    a = loaded.pushforward(ctrl[:64], torch.tensor([2]))
    torch.manual_seed(2)
    b = loaded.pushforward(ctrl[:64], torch.tensor([2]))
    assert float((a - b).abs().max()) > 1e-6, f"{arm} came back from disk deterministic"
