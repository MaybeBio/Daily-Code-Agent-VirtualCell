"""Unit tests for `CoupledGMMDensityHead` and `HurdleContinuousDensityHead`."""

from __future__ import annotations

import math
import sys
from pathlib import Path

import torch

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.models.heads import CoupledGMMDensityHead, HurdleContinuousDensityHead


def test_coupled_gmm_woodbury_matches_exact_mvn() -> None:
    torch.manual_seed(0)
    bsz, k_dim, h_dim, m_dim, r_dim = 4, 6, 32, 3, 2
    head = CoupledGMMDensityHead(hidden_dim=h_dim, num_components=m_dim, rank=r_dim)
    h = torch.randn(bsz, k_dim, h_dim)
    y = torch.randn(bsz, k_dim)
    mask = torch.tensor(
        [
            [1, 1, 1, 1, 1, 1],
            [1, 0, 1, 0, 1, 1],
            [0, 1, 1, 0, 0, 1],
            [1, 1, 0, 0, 1, 0],
        ],
        dtype=torch.bool,
    )

    lp_wb = head.log_prob_masked(h, y, mask=mask, normalize_by_count=False)

    log_pi, mu, diag_var, u_mat = head(h)
    lp_ref = []
    for b in range(bsz):
        idx = torch.where(mask[b])[0]
        comp_lps = []
        for m in range(m_dim):
            mu_s = mu[b, m, idx]
            d_s = diag_var[b, m, idx]
            u_s = u_mat[b, m, idx]
            cov_s = torch.diag(d_s) + u_s @ u_s.T
            dist = torch.distributions.MultivariateNormal(mu_s, covariance_matrix=cov_s)
            comp_lps.append(log_pi[b, m] + dist.log_prob(y[b, idx]))
        lp_ref.append(torch.logsumexp(torch.stack(comp_lps), dim=0))
    lp_ref_t = torch.stack(lp_ref)

    max_err = float((lp_wb - lp_ref_t).abs().max().item())
    assert max_err < 1e-4, f"Woodbury GMM mismatch: max_err={max_err}"


def test_coupled_gmm_analytical_conditioning_matches_bayes_rule() -> None:
    torch.manual_seed(1)
    bsz, k_dim, h_dim, m_dim, r_dim = 5, 8, 32, 3, 3
    head = CoupledGMMDensityHead(hidden_dim=h_dim, num_components=m_dim, rank=r_dim)
    h = torch.randn(bsz, k_dim, h_dim)
    y = torch.randn(bsz, k_dim)
    obs_mask = torch.zeros(bsz, k_dim, dtype=torch.bool)
    obs_mask[:, :3] = True

    # Exact Bayes' rule: log q(z_u | z_o) == log q(z_o, z_u) - log q(z_o)
    lp_joint = head.log_prob_masked(h, y, mask=None, normalize_by_count=False)
    lp_obs = head.log_prob_masked(h, y, mask=obs_mask, normalize_by_count=False)
    lp_cond_ref = lp_joint - lp_obs

    lp_cond_schur = head.conditional_log_prob(h, y, obs_mask=obs_mask, normalize_by_count=False)
    max_err = float((lp_cond_schur - lp_cond_ref).abs().max().item())
    assert max_err < 1e-4, f"Analytical GMM conditioning mismatch: max_err={max_err}"

    # Verify gradients flow through all parameters
    loss = -lp_joint.mean() - lp_cond_schur.mean()
    loss.backward()
    for name, p in head.named_parameters():
        assert p.grad is not None and float(p.grad.abs().sum().item()) > 0.0, f"Zero grad on {name}"


def test_coupled_gmm_feasibility_and_hurdle_head() -> None:
    torch.manual_seed(2)
    head = CoupledGMMDensityHead(hidden_dim=16, num_components=3, rank=2)
    h = torch.randn(4, 3, 16)
    lo = torch.full((3,), -1.0)
    hi = torch.full((3,), 1.0)
    feas = head.feasibility_prob(h, lo, hi, n_mc=128)
    assert feas.shape == (4,)
    assert torch.all((feas >= 0.0) & (feas <= 1.0))

    hurdle = HurdleContinuousDensityHead(hidden_dim=16)
    hh = torch.randn(4, 10, 16)
    yt = torch.relu(torch.randn(4, 10))
    lp = hurdle.log_prob(hh, yt)
    assert lp.shape == (4,) and torch.isfinite(lp).all()
    (-lp.mean()).backward()
    for name, p in hurdle.named_parameters():
        assert p.grad is not None and float(p.grad.abs().sum().item()) > 0.0, f"Zero grad on {name}"
