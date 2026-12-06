"""Unified high-level POMA and CrossModalPOMA library interfaces.

Provides a clean, modular PyTorch API for:
  1. Probabilistic output-space density modeling across 9 distribution families
     (`mvn`, `mvt`, `gmm`, `hurdle`, `tobit`, `banded_lowrank`, `gaussian`, `kumaraswamy`, `zinb`)
  2. Exact analytical conditional inference (Schur complement / Woodbury) without retraining
  3. Cross-modal output-space alignment with shortcut-resistant context-matched mixture
     references and adaptive bidirectional likelihood weighting
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any, Literal

import torch
import torch.nn as nn
import torch.nn.functional as F

from poma.models.biofm_alignment import LogiCAPOMACrossModalBlock
from poma.models.heads import (
    CoupledGMMDensityHead,
    GaussianDensityHead,
    HurdleContinuousDensityHead,
    KumaraswamyDensityHead,
    LowRankMVNDensityHead,
    LowRankMVTDensityHead,
    ZINBDensityHead,
)
from poma.models.spectral_heads import BandedLowRankSpectralHead, CoupledTobitSpectralHead

DistributionName = Literal[
    "mvn",
    "mvt",
    "gmm",
    "hurdle",
    "tobit",
    "banded_lowrank",
    "gaussian",
    "kumaraswamy",
    "zinb",
]


@dataclass
class PredictionResult:
    """Standardized probabilistic prediction container."""

    mean: torch.Tensor
    variance: torch.Tensor
    std: torch.Tensor
    lower95: torch.Tensor
    upper95: torch.Tensor
    raw_params: Any


@dataclass
class ConditionalResult:
    """Standardized analytical conditional posterior container."""

    mean: torch.Tensor
    variance: torch.Tensor
    std: torch.Tensor
    lower95: torch.Tensor
    upper95: torch.Tensor
    extra: dict[str, torch.Tensor] | None = None


def log_mean_exp(x: torch.Tensor, dim: int = -1) -> torch.Tensor:
    """Numerically stable log(mean(exp(x))) along `dim`."""
    return torch.logsumexp(x, dim=dim) - math.log(x.shape[dim])


def context_matched_log_ratio(
    ll_matrix: torch.Tensor,
    reference_dim: int = 1,
    aggregation: Literal["log_mean_exp", "mean_log"] = "log_mean_exp",
) -> torch.Tensor:
    """Shortcut-resistant context-matched reference likelihood ratio (E12).

    Given a matrix `ll_matrix[i, j] = log q(z_i | c_j)`, subtracts the context-matched
    reference over partner contexts `c_j` along `reference_dim`:
      - `"log_mean_exp"`: log( q(z_i | c_j) / E_{c'}[q(z_i | c')] )  (exact mixture reference)
      - `"mean_log"`:     log q(z_i | c_j) - E_{c'}[log q(z_i | c')]
    Cancels modality-presence prior shifts while preserving coordinate/unit invariance.
    """
    if aggregation == "log_mean_exp":
        ref = log_mean_exp(ll_matrix, dim=reference_dim).unsqueeze(reference_dim)
    elif aggregation == "mean_log":
        ref = ll_matrix.mean(dim=reference_dim, keepdim=True)
    else:
        raise ValueError(f"Unknown aggregation: {aggregation}")
    return ll_matrix - ref


def bidirectional_score(
    score_x: torch.Tensor,
    score_y: torch.Tensor,
    alpha: float = 0.5,
    standardize: bool = True,
) -> torch.Tensor:
    """Combine directional output-space compatibility scores `alpha * S_X + (1 - alpha) * S_Y`."""
    sx, sy = score_x, score_y
    if standardize:
        sx = (sx - sx.mean(dim=-1, keepdim=True)) / torch.clamp(sx.std(dim=-1, keepdim=True), min=1e-4)
        sy = (sy - sy.mean(dim=-1, keepdim=True)) / torch.clamp(sy.std(dim=-1, keepdim=True), min=1e-4)
    return float(alpha) * sx + (1.0 - float(alpha)) * sy


class POMA(nn.Module):
    """Unified Probabilistic Output-Space Density Model.

    Attaches a structured probabilistic output head (`mvn`, `mvt`, `gmm`, `hurdle`, `tobit`,
    `banded_lowrank`, `gaussian`, `kumaraswamy`, `zinb`) to any pretrained foundation model's
    per-coordinate representations `h: (B, K, D)` (or optional input encoder).
    """

    def __init__(
        self,
        hidden_dim: int,
        distribution: DistributionName = "mvn",
        rank: int = 4,
        num_components: int = 3,
        bandwidth: int = 2,
        min_var: float = 1e-2,
        max_var: float = 12.0,
        encoder: nn.Module | None = None,
        input_dim: int | None = None,
    ) -> None:
        super().__init__()
        self.hidden_dim = int(hidden_dim)
        self.distribution = distribution
        self.rank = int(rank)
        self.encoder = encoder
        self.input_proj = (
            nn.Sequential(nn.LayerNorm(input_dim), nn.Linear(input_dim, hidden_dim), nn.GELU())
            if (input_dim is not None and input_dim != hidden_dim)
            else nn.Identity()
        )
        self.head = self._build_head(
            distribution=distribution,
            hidden_dim=hidden_dim,
            rank=rank,
            num_components=num_components,
            bandwidth=bandwidth,
            min_var=min_var,
            max_var=max_var,
        )

    @staticmethod
    def _build_head(
        distribution: DistributionName,
        hidden_dim: int,
        rank: int,
        num_components: int,
        bandwidth: int,
        min_var: float,
        max_var: float,
    ) -> nn.Module:
        if distribution == "mvn":
            return LowRankMVNDensityHead(hidden_dim=hidden_dim, rank=rank, min_var=min_var, max_var=max_var)
        if distribution == "mvt":
            return LowRankMVTDensityHead(hidden_dim=hidden_dim, rank=rank, min_var=min_var, max_var=max_var)
        if distribution == "gmm":
            return CoupledGMMDensityHead(
                hidden_dim=hidden_dim, num_components=num_components, rank=rank, min_var=min_var, max_var=max_var
            )
        if distribution == "hurdle":
            return HurdleContinuousDensityHead(hidden_dim=hidden_dim, min_var=min_var, max_var=max_var)
        if distribution == "tobit":
            return CoupledTobitSpectralHead(hidden_dim=hidden_dim, rank=rank, min_var=min_var, max_var=max_var)
        if distribution == "banded_lowrank":
            return BandedLowRankSpectralHead(hidden_dim=hidden_dim, bandwidth=bandwidth, rank=rank)
        if distribution == "gaussian":
            return GaussianDensityHead(hidden_dim=hidden_dim, min_var=min_var, max_var=max_var)
        if distribution == "kumaraswamy":
            return KumaraswamyDensityHead(hidden_dim=hidden_dim)
        if distribution == "zinb":
            return ZINBDensityHead(hidden_dim=hidden_dim)
        raise ValueError(f"Unsupported distribution family: {distribution}")

    def _prep_h(self, h: torch.Tensor) -> torch.Tensor:
        if self.encoder is not None:
            h = self.encoder(h)
        return self.input_proj(h)

    def forward(self, h: torch.Tensor) -> Any:
        return self.head(self._prep_h(h))

    def predict(self, h: torch.Tensor) -> PredictionResult:
        """Return predictive mean, marginal variance, std, and 95% intervals."""
        hz = self._prep_h(h)
        raw = self.head(hz)
        if self.distribution == "mvn":
            mu, dv, u = raw
            var = dv + u.pow(2).sum(dim=-1)
        elif self.distribution == "mvt":
            nu, mu, dv, u = raw
            scale = (nu / torch.clamp(nu - 2.0, min=0.25)).view(-1, 1)
            var = scale * (dv + u.pow(2).sum(dim=-1))
        elif self.distribution == "gmm":
            log_pi, mu_m, dv_m, u_m = raw
            pi = torch.exp(log_pi).unsqueeze(-1)
            comp_var = dv_m + u_m.pow(2).sum(dim=-1)
            mu = (pi * mu_m).sum(dim=1)
            var = (pi * (comp_var + (mu_m - mu.unsqueeze(1)).pow(2))).sum(dim=1)
        elif self.distribution == "hurdle":
            mu = self.head.expected_value(hz)
            logit_nz, _, var_pos = raw
            var = torch.sigmoid(logit_nz) * var_pos
        elif self.distribution == "tobit":
            mu, dv, u = raw
            var = dv + u.pow(2).sum(dim=-1)
        elif self.distribution == "banded_lowrank":
            mu0 = raw[0]
            mu, var = self.head.conditional_posterior(
                hz, torch.zeros_like(mu0), torch.zeros_like(mu0, dtype=torch.bool)
            )
        elif self.distribution == "gaussian":
            mu, var = raw
        elif self.distribution == "kumaraswamy":
            a, b = raw
            mu = b * torch.exp(torch.lgamma(1.0 + 1.0 / a) + torch.lgamma(b) - torch.lgamma(1.0 + 1.0 / a + b))
            m2 = b * torch.exp(torch.lgamma(1.0 + 2.0 / a) + torch.lgamma(b) - torch.lgamma(1.0 + 2.0 / a + b))
            var = torch.clamp(m2 - mu.pow(2), min=1e-5)
        elif self.distribution == "zinb":
            mu_nb, theta, pi_zero = raw
            mu = (1.0 - pi_zero) * mu_nb
            var = (1.0 - pi_zero) * mu_nb * (1.0 + mu_nb / torch.clamp(theta, min=1e-4) + pi_zero * mu_nb)
        else:
            raise ValueError(f"Unsupported distribution: {self.distribution}")

        std = torch.sqrt(torch.clamp(var, min=1e-6))
        return PredictionResult(
            mean=mu,
            variance=var,
            std=std,
            lower95=mu - 1.96 * std,
            upper95=mu + 1.96 * std,
            raw_params=raw,
        )

    def log_prob(
        self,
        h: torch.Tensor,
        target: torch.Tensor,
        obs_mask: torch.Tensor | None = None,
        normalize_by_count: bool = True,
    ) -> torch.Tensor:
        """Evaluate exact (possibly masked) log-likelihood `log q(target | h)`."""
        hz = self._prep_h(h)
        if hasattr(self.head, "log_prob_masked"):
            try:
                return self.head.log_prob_masked(hz, target, obs_mask=obs_mask, normalize_by_count=normalize_by_count)
            except TypeError:
                return self.head.log_prob_masked(hz, target, mask=obs_mask, normalize_by_count=normalize_by_count)
        if hasattr(self.head, "log_prob"):
            try:
                return self.head.log_prob(hz, target, obs_mask=obs_mask, normalize_by_count=normalize_by_count)
            except TypeError:
                lp = self.head.log_prob(hz, target)
                if obs_mask is not None and lp.ndim == 2:
                    mf = obs_mask.to(lp.dtype)
                    return (lp * mf).sum(dim=-1) / (torch.clamp(mf.sum(dim=-1), min=1.0) if normalize_by_count else 1.0)
                return lp.mean(dim=-1) if (lp.ndim == 2 and normalize_by_count) else lp
        # Fallback for GaussianDensityHead
        mu, var = self.head(hz)
        lp = -0.5 * ((target - mu).pow(2) / var + var.log() + math.log(2.0 * math.pi))
        if obs_mask is not None:
            mf = obs_mask.to(lp.dtype)
            return (lp * mf).sum(dim=-1) / (torch.clamp(mf.sum(dim=-1), min=1.0) if normalize_by_count else 1.0)
        return lp.mean(dim=-1) if normalize_by_count else lp.sum(dim=-1)

    def nll(
        self,
        h: torch.Tensor,
        target: torch.Tensor,
        obs_mask: torch.Tensor | None = None,
        normalize_by_count: bool = True,
    ) -> torch.Tensor:
        """Mean negative log-likelihood loss."""
        return -self.log_prob(h, target, obs_mask=obs_mask, normalize_by_count=normalize_by_count).mean()

    def condition(
        self,
        h: torch.Tensor,
        observed_values: torch.Tensor,
        observed_mask: torch.Tensor,
    ) -> ConditionalResult:
        """Zero-retraining exact analytical conditional inference `q(z_unobs | z_obs, h)`."""
        if not hasattr(self.head, "conditional_posterior"):
            raise NotImplementedError(
                f"Distribution `{self.distribution}` does not support analytical Schur conditioning. "
                "Use `mvn`, `mvt`, `gmm`, or `banded_lowrank`."
            )
        hz = self._prep_h(h)
        out = self.head.conditional_posterior(hz, observed_values, observed_mask)
        if isinstance(out, dict):
            # CoupledGMMDensityHead returns dict with mix_mean, mix_var, post_log_pi, etc.
            mu, var = out["mix_mean"], out["mix_var"]
            extra = out
        elif len(out) == 3:
            # LowRankMVTDensityHead returns (post_df, post_mu, post_var)
            mu, var = out[1], out[2]
            extra = {"post_df": out[0]}
        else:
            mu, var = out
            extra = None
        std = torch.sqrt(torch.clamp(var, min=1e-6))
        return ConditionalResult(
            mean=mu,
            variance=var,
            std=std,
            lower95=mu - 1.96 * std,
            upper95=mu + 1.96 * std,
            extra=extra,
        )

    def sample(
        self,
        h: torch.Tensor,
        n_samples: int = 1,
        observed_values: torch.Tensor | None = None,
        observed_mask: torch.Tensor | None = None,
    ) -> torch.Tensor:
        """Draw joint samples `(n_samples, B, K)` from the prior or conditional predictive law."""
        if observed_values is not None and observed_mask is not None:
            cond = self.condition(h, observed_values, observed_mask)
            eps = torch.randn((n_samples, *cond.mean.shape), device=cond.mean.device, dtype=cond.mean.dtype)
            return cond.mean.unsqueeze(0) + cond.std.unsqueeze(0) * eps
        hz = self._prep_h(h)
        if self.distribution == "mvn":
            mu, dv, u = self.head(hz)
            bsz, k_dim, r_dim = u.shape
            eta = torch.randn((n_samples, bsz, r_dim, 1), device=mu.device, dtype=mu.dtype)
            eps = torch.randn((n_samples, bsz, k_dim), device=mu.device, dtype=mu.dtype)
            return mu.unsqueeze(0) + torch.matmul(u.unsqueeze(0), eta).squeeze(-1) + dv.sqrt().unsqueeze(0) * eps
        pred = self.predict(h)
        eps = torch.randn((n_samples, *pred.mean.shape), device=pred.mean.device, dtype=pred.mean.dtype)
        return pred.mean.unsqueeze(0) + pred.std.unsqueeze(0) * eps


class CrossModalPOMA(nn.Module):
    """Bidirectional Output-Space Alignment between ANY two pretrained foundation models.

    Couples a discrete or continuous primary backbone with a discrete or continuous partner
    backbone via a zero-initialized gated cross-attention block (`LogiCAPOMACrossModalBlock`)
    and an optional structured continuous `POMA` density head.
    """

    def __init__(
        self,
        primary_dim: int,
        partner_dim: int,
        adapter_dim: int = 128,
        num_heads: int = 4,
        dropout: float = 0.1,
        continuous_head: POMA | None = None,
    ) -> None:
        super().__init__()
        self.cross_block = LogiCAPOMACrossModalBlock(
            query_dim=primary_dim,
            ctx_dim=partner_dim,
            hidden_dim=adapter_dim,
            num_heads=num_heads,
            dropout=dropout,
        )
        self.continuous_head = continuous_head

    def contextualize(self, h_primary: torch.Tensor, h_partner: torch.Tensor) -> torch.Tensor:
        """Inject partner-modality context into primary token states while preserving step-0 identity."""
        return self.cross_block(h_primary, h_partner)

    @staticmethod
    def alignment_loss(
        ll_x_given_y: torch.Tensor,
        ll_y_given_x: torch.Tensor | None = None,
        temperature: float = 0.15,
        context_matched: bool = True,
        aggregation: Literal["log_mean_exp", "mean_log"] = "log_mean_exp",
        soft_targets: torch.Tensor | None = None,
    ) -> torch.Tensor:
        """Symmetric output-space contrastive alignment loss (E12 context-matched InfoNCE / SoftRank).

        Args:
            ll_x_given_y: `(B, B)` matrix of conditional log-likelihoods `log q_X(x_i | y_j)`.
            ll_y_given_x: Optional `(B, B)` matrix `log q_Y(y_i | x_j)` for bidirectional contrast.
            temperature: Softmax temperature `tau`.
            context_matched: If True, subtracts the context-matched mixture reference along `dim=1`
                to cancel modality-presence prior shifts (recommended by E12).
            soft_targets: Optional `(B, B)` soft similarity distribution for SoftRank alignment.
        """
        bsz = ll_x_given_y.shape[0]
        lbl = torch.arange(bsz, device=ll_x_given_y.device)

        def _sym_loss(mat: torch.Tensor) -> torch.Tensor:
            sc = context_matched_log_ratio(mat, reference_dim=1, aggregation=aggregation) if context_matched else mat
            if soft_targets is not None:
                p_tgt = soft_targets / torch.clamp(soft_targets.sum(dim=-1, keepdim=True), min=1e-8)
                l_row = -(p_tgt * F.log_softmax(sc / temperature, dim=-1)).sum(dim=-1).mean()
                l_col = -(p_tgt.T * F.log_softmax(sc.T / temperature, dim=-1)).sum(dim=-1).mean()
                return 0.5 * (l_row + l_col)
            return 0.5 * (F.cross_entropy(sc / temperature, lbl) + F.cross_entropy(sc.T / temperature, lbl))

        loss = _sym_loss(ll_x_given_y)
        if ll_y_given_x is not None:
            loss = 0.5 * (loss + _sym_loss(ll_y_given_x))
        return loss
