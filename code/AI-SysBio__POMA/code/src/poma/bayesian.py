"""Bayesian epistemic uncertainty, joint feasibility, and decision-aware experimental acquisition.

Wraps POMA's closed-form pretrain-anchored last-layer Laplace closure (`PretrainAnchoredLaplaceHead`),
Rao-Blackwellized multi-property joint feasibility, and cost-budgeted EVSI / VOI acquisition into
a clean, high-level `BayesianPOMA` interface.
"""

from __future__ import annotations

import torch
import torch.nn as nn

from poma.model import POMA
from poma.models.heads import LowRankMVNDensityHead, PretrainAnchoredLaplaceHead


class BayesianPOMA(nn.Module):
    """Last-layer Bayesian epistemic closure and decision-aware experimental design for POMA."""

    def __init__(
        self,
        poma_model: POMA,
        prior_precision: float = 3.0,
    ) -> None:
        super().__init__()
        if not isinstance(poma_model.head, LowRankMVNDensityHead):
            raise TypeError(
                "`BayesianPOMA` requires a `POMA` model with `distribution='mvn'` (`LowRankMVNDensityHead`)."
            )
        self.poma = poma_model
        self.laplace = PretrainAnchoredLaplaceHead(poma_model.head, prior_precision=prior_precision)

    def fit(
        self,
        h: torch.Tensor,
        target: torch.Tensor,
        obs_mask: torch.Tensor | None = None,
        update_mean: bool = True,
        calibrate_scale: bool = True,
    ) -> "BayesianPOMA":
        """Fit closed-form Gauss-Newton Laplace posterior in milliseconds on labeled data."""
        hz = self.poma._prep_h(h)
        if obs_mask is None:
            obs_mask = torch.ones_like(target, dtype=torch.bool)
        self.laplace.fit_laplace(
            hz,
            target,
            obs_mask,
            update_mean=update_mean,
            calibrate_scale=calibrate_scale,
        )
        return self

    def decompose_uncertainty(self, h: torch.Tensor) -> dict[str, torch.Tensor]:
        """Decompose predictive variance into aleatoric, epistemic, and total components."""
        hz = self.poma._prep_h(h)
        return self.laplace.decompose_uncertainty(hz)

    def joint_feasibility(
        self,
        h: torch.Tensor,
        lower: torch.Tensor,
        upper: torch.Tensor,
        n_mc: int = 512,
        seed: int = 42,
    ) -> torch.Tensor:
        """Compute Rao-Blackwellized joint feasibility probability `P(lower <= Z <= upper | h)`."""
        hz = self.poma._prep_h(h)
        mu, dv, u = self.poma.head(hz)
        bsz, k_dim, r_dim = u.shape
        gen = torch.Generator(device=mu.device).manual_seed(seed)
        eta = torch.randn((n_mc, 1, r_dim, 1), generator=gen, device=mu.device, dtype=mu.dtype)
        cond_mu = mu.unsqueeze(0) + torch.matmul(u.unsqueeze(0), eta).squeeze(-1)  # (S, B, K)
        sd = torch.sqrt(torch.clamp(dv, min=1e-6)).unsqueeze(0)
        lo = lower.view(1, 1, k_dim) if lower.ndim == 1 else lower.unsqueeze(0)
        hi = upper.view(1, 1, k_dim) if upper.ndim == 1 else upper.unsqueeze(0)
        cdf_hi = 0.5 * (1.0 + torch.erf((hi - cond_mu) / (sd * (2.0 ** 0.5))))
        cdf_lo = 0.5 * (1.0 + torch.erf((lo - cond_mu) / (sd * (2.0 ** 0.5))))
        p_coord = torch.clamp(cdf_hi - cdf_lo, min=0.0, max=1.0)
        return p_coord.prod(dim=-1).mean(dim=0)

    def evsi_per_cost(
        self,
        h: torch.Tensor,
        lower: torch.Tensor,
        upper: torch.Tensor,
        assay_costs: torch.Tensor,
        n_fantasies: int = 32,
        n_mc: int = 128,
        seed: int = 42,
    ) -> torch.Tensor:
        """Compute Expected Value of Sample Information per unit cost for measuring each assay `k`.

        Returns a `(B, K)` matrix of EVSI/cost scores: measuring assay `k` on candidate `i`
        is most valuable when it resolves joint feasibility uncertainty at low experimental cost.
        """
        hz = self.poma._prep_h(h)
        bsz, k_dim, _ = hz.shape
        prior_feas = self.joint_feasibility(h, lower, upper, n_mc=n_mc, seed=seed)
        prior_val = torch.maximum(prior_feas, 1.0 - prior_feas)  # Best binary decision value before assay

        samples = self.poma.sample(h, n_samples=n_fantasies)  # (F, B, K)
        evsi = torch.zeros((bsz, k_dim), device=hz.device, dtype=hz.dtype)
        for k in range(k_dim):
            obs_mask = torch.zeros((bsz, k_dim), dtype=torch.bool, device=hz.device)
            obs_mask[:, k] = True
            post_vals = []
            for f_idx in range(n_fantasies):
                cond = self.poma.condition(h, samples[f_idx], obs_mask)
                sd = torch.clamp(cond.std, min=1e-5)
                lo = lower.view(1, k_dim) if lower.ndim == 1 else lower
                hi = upper.view(1, k_dim) if upper.ndim == 1 else upper
                cdf_hi = 0.5 * (1.0 + torch.erf((hi - cond.mean) / (sd * (2.0 ** 0.5))))
                cdf_lo = 0.5 * (1.0 + torch.erf((lo - cond.mean) / (sd * (2.0 ** 0.5))))
                p_k = torch.clamp(cdf_hi - cdf_lo, min=0.0, max=1.0)
                # Observed coordinate k is deterministic
                in_box_k = ((samples[f_idx, :, k] >= lo[:, k]) & (samples[f_idx, :, k] <= hi[:, k])).to(p_k.dtype)
                p_k[:, k] = in_box_k
                pf = p_k.prod(dim=-1)
                post_vals.append(torch.maximum(pf, 1.0 - pf))
            expected_post = torch.stack(post_vals, dim=0).mean(dim=0)
            evsi[:, k] = torch.clamp(expected_post - prior_val, min=0.0) / torch.clamp(assay_costs[k], min=1e-6)
        return evsi
