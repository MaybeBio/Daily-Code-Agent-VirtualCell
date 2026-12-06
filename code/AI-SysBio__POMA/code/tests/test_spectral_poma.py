"""Unit tests and gradient audits for POMA spectroscopy heads and inverse solvers."""

from __future__ import annotations

import math

import torch
from torch.distributions import MultivariateNormal

from poma.models.heads import TobitDensityHead
from poma.models.spectral_heads import (
    BandedLowRankSpectralHead,
    CoupledTobitSpectralHead,
    SpectralContextualEncoder,
    deconvolve_beer_lambert_mixture,
    spectral_exact_mh_chain,
)


def test_banded_lowrank_matches_dense_mvn_and_schur() -> None:
    torch.manual_seed(2026)
    bsz, k_dim, h_dim = 4, 32, 48
    head = BandedLowRankSpectralHead(hidden_dim=h_dim, bandwidth=2, rank=5)
    h = torch.randn(bsz, k_dim, h_dim)
    y = torch.randn(bsz, k_dim)
    jac = torch.randn(bsz, k_dim) * 0.1

    lp_fast = head.log_prob(h, y, log_jacobian=jac, normalize_by_count=False)
    mu, sigma = head.full_covariance(h)
    mvn = MultivariateNormal(mu.double(), covariance_matrix=sigma.double())
    lp_dense = mvn.log_prob(y.double()).float() + jac.sum(dim=-1)
    assert torch.allclose(lp_fast, lp_dense, atol=1e-4, rtol=1e-4)

    # Masked log_prob and Schur conditional posterior vs dense ground truth
    obs_mask = torch.zeros(bsz, k_dim, dtype=torch.bool)
    obs_mask[:, :18] = True
    lp_masked = head.log_prob_masked(h, y, obs_mask=obs_mask, normalize_by_count=False)
    mvn_sub = MultivariateNormal(mu[:, :18].double(), covariance_matrix=sigma[:, :18, :18].double())
    assert torch.allclose(lp_masked, mvn_sub.log_prob(y[:, :18].double()).float(), atol=1e-4)

    post_mu, post_var = head.conditional_posterior(h, y, obs_mask)
    sig_bb = sigma[0, :18, :18].double()
    sig_ab = sigma[0, 18:, :18].double()
    sig_aa = sigma[0, 18:, 18:].double()
    ref_mu = mu[0, 18:].double() + sig_ab @ torch.linalg.solve(sig_bb, (y[0, :18] - mu[0, :18]).double())
    ref_cov = sig_aa - sig_ab @ torch.linalg.solve(sig_bb, sig_ab.T)
    assert torch.allclose(post_mu[0, 18:], ref_mu.float(), atol=1e-4)
    assert torch.allclose(post_var[0, 18:], torch.diagonal(ref_cov).float(), atol=1e-4)


def test_coupled_tobit_zero_rank_consistency_and_expectations() -> None:
    torch.manual_seed(77)
    bsz, k_dim, h_dim = 5, 24, 32
    ctobit_r0 = CoupledTobitSpectralHead(hidden_dim=h_dim, rank=0, censor_threshold=0.0)
    utobit = TobitDensityHead(hidden_dim=h_dim, min_var=ctobit_r0.min_var, max_var=ctobit_r0.max_var)
    utobit.load_state_dict(ctobit_r0.state_dict())

    h = torch.randn(bsz, k_dim, h_dim)
    raw_y = torch.randn(bsz, k_dim)
    y = torch.clamp(raw_y, min=0.0)
    obs_mask = torch.ones(bsz, k_dim, dtype=torch.bool)
    obs_mask[:, -4:] = False  # mimic ProteomeTools -1 structural mask

    lp_c = ctobit_r0.log_prob_masked(h, y, obs_mask=obs_mask, normalize_by_count=True)
    cflag = torch.where(y > 1e-7, torch.zeros_like(y), -torch.ones_like(y))
    lp_u = utobit.log_prob(h, y, censor_flag=cflag, lower_bound=0.0)
    lp_u_mean = (lp_u * obs_mask.float()).sum(dim=-1) / obs_mask.float().sum(dim=-1)
    assert torch.allclose(lp_c, lp_u_mean, atol=1e-5)

    ctobit = CoupledTobitSpectralHead(hidden_dim=h_dim, rank=6, censor_threshold=0.0)
    exp_spec = ctobit.predict_expected_spectrum(h)
    p_zero = ctobit.zero_probability(h)
    assert bool((exp_spec >= 0.0).all().item())
    assert bool(((p_zero > 0.0) & (p_zero < 1.0)).all().item())


def test_spectral_encoder_and_heads_nonzero_gradients() -> None:
    """Audit that every parameter in encoder + spectral heads receives non-zero gradients."""
    torch.manual_seed(123)
    bsz, bio_dim, k_dim, cond_dim, h_dim = 8, 64, 64, 10, 48
    enc = SpectralContextualEncoder(
        bio_dim=bio_dim, num_channels=k_dim, cond_dim=cond_dim, hidden_dim=h_dim, num_latents=6
    )
    b_head = BandedLowRankSpectralHead(hidden_dim=h_dim, bandwidth=2, rank=8)
    t_head = CoupledTobitSpectralHead(hidden_dim=h_dim, rank=8, censor_threshold=0.0)

    bio_2d = torch.randn(bsz, bio_dim)
    cond = torch.randn(bsz, cond_dim)
    enc.bio_std.fit_tensor(bio_2d, freeze=True)

    y_cont = torch.randn(bsz, k_dim)
    y_ms = torch.clamp(torch.randn(bsz, k_dim), min=0.0)
    mask_ms = torch.ones(bsz, k_dim, dtype=torch.bool)
    mask_ms[:, -6:] = False

    readouts = enc(bio_2d, cond)
    loss = -b_head.log_prob(readouts, y_cont).mean() - t_head.log_prob_masked(readouts, y_ms, obs_mask=mask_ms).mean()
    loss.backward()

    for module_name, mod in [("encoder", enc), ("banded_head", b_head), ("tobit_head", t_head)]:
        for pname, param in mod.named_parameters():
            if not param.requires_grad:
                continue
            assert param.grad is not None, f"Missing grad for {module_name}.{pname}"
            gnorm = float(param.grad.norm().item())
            assert math.isfinite(gnorm) and gnorm > 1e-8, (
                f"Zero or non-finite grad ({gnorm}) on {module_name}.{pname}"
            )


def test_beer_lambert_deconvolution_and_exact_mh_stationarity() -> None:
    torch.manual_seed(99)
    pure = torch.rand(5, 128)
    true_w = torch.tensor([0.55, 0.0, 0.30, 0.0, 0.15])
    y_mix = (true_w.unsqueeze(-1) * pure).sum(dim=0)
    est_w = deconvolve_beer_lambert_mixture(y_mix, pure, l1_penalty=1e-4, sum_to_one=True, n_iters=120)
    assert float(torch.abs(est_w - true_w).mean().item()) < 0.03

    # Exact MH stationarity on 16-state discrete space with asymmetric proposal
    n_states = 16
    energies = torch.linspace(-2.0, 1.5, steps=n_states)
    probs_true = torch.softmax(energies, dim=0)

    def propose(s: int, gen: torch.Generator) -> tuple[int, float]:
        # Biased proposal: 75% right, 25% left -> requires Hastings correction!
        go_right = float(torch.rand((), generator=gen).item()) < 0.75
        if go_right:
            nxt = (s + 1) % n_states
            log_q_ratio = math.log(0.25 / 0.75)
        else:
            nxt = (s - 1) % n_states
            log_q_ratio = math.log(0.75 / 0.25)
        return nxt, log_q_ratio

    def log_target(batch: list[int]) -> torch.Tensor:
        return torch.tensor([float(energies[x].item()) for x in batch])

    mh_out = spectral_exact_mh_chain(0, propose, log_target, n_steps=6000, mh_correct=True, rng_seed=7)
    un_out = spectral_exact_mh_chain(0, propose, log_target, n_steps=6000, mh_correct=False, rng_seed=7)

    hist_mh = torch.bincount(torch.tensor(mh_out["visited"][500:]), minlength=n_states).float()
    hist_mh /= hist_mh.sum()
    tv_mh = 0.5 * float(torch.abs(hist_mh - probs_true).sum().item())

    hist_un = torch.bincount(torch.tensor(un_out["visited"][500:]), minlength=n_states).float()
    hist_un /= hist_un.sum()
    tv_un = 0.5 * float(torch.abs(hist_un - probs_true).sum().item())

    assert tv_mh < 0.06
    assert tv_mh < tv_un * 0.4
