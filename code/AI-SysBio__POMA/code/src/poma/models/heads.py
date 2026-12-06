"""Probabilistic output-space heads for univariate and coupled multi-property coordinates.

Implements:
1. `GaussianDensityHead`: Heteroscedastic conditional Gaussian density N(mu, sigma^2).
2. `StudentTDensityHead`: Heavy-tailed conditional Student-t density St(nu, mu, scale).
3. `MixtureGaussianHead`: M-component Mixture Density Network for multimodal/skewed readouts.
4. `CategoricalOutputHead`: Categorical / Bernoulli PMF for discrete tokens & binary endpoints.
5. `QuantileCRPSHead`: Non-parametric quantile-grid head trained with proper Pinball/CRPS loss.
6. `ScalarRegressionHead`: Point-prediction head for MSE ablations.
7. `LowRankMVNDensityHead`: Coupled multivariate density N(mu, diag(sigma^2) + U U^T) with:
   - Exact O(|S| r^2 + r^3) Woodbury + Matrix Determinant Lemma log-density under arbitrary missingness,
   - Exact Schur-complement conditional posterior q(v_A | v_B, X) linking joint MVN to masked-coordinate likelihood,
   - Differentiable Rao-Blackwellized / conditional-factor MVN target-region log-probability log P(v_S in R | X).
"""

from __future__ import annotations

import math

import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.distributions import MixtureSameFamily, Normal, StudentT, Independent


def _gaussian_cdf(x: torch.Tensor) -> torch.Tensor:
    return 0.5 * (1.0 + torch.erf(x / math.sqrt(2.0)))


def _log_ndtr_interval(low: torch.Tensor, high: torch.Tensor, eps: float = 1e-12) -> torch.Tensor:
    """Numerically stable log(Phi(high) - Phi(low)) supporting tail intervals."""
    cdf_high = _gaussian_cdf(high)
    cdf_low = _gaussian_cdf(low)
    diff = torch.clamp(cdf_high - cdf_low, min=eps)
    # Fallback asymptotic tail bound when both bounds lie far in the same tail
    mid = 0.5 * (low + high)
    width = torch.clamp(high - low, min=eps)
    asymp = -0.5 * mid.pow(2) - 0.5 * math.log(2.0 * math.pi) + torch.log(torch.clamp(width, max=1.0))
    use_asymp = (cdf_high - cdf_low) < 1e-6
    return torch.where(use_asymp, asymp, torch.log(diff))


class GaussianDensityHead(nn.Module):
    """Language-conditioned heteroscedastic univariate Gaussian output head."""

    def __init__(self, hidden_dim: int, min_var: float = 1e-2, max_var: float = 25.0) -> None:
        super().__init__()
        self.net = nn.Sequential(
            nn.LayerNorm(hidden_dim),
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.GELU(),
            nn.Linear(hidden_dim // 2, 2),
        )
        self.min_var = min_var
        self.max_var = max_var

    def forward(self, h: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        """Return (mean, variance) each of shape (...,)."""
        raw = self.net(h)
        mu = raw[..., 0]
        var = F.softplus(raw[..., 1]) + self.min_var
        var = torch.clamp(var, min=self.min_var, max=self.max_var)
        return mu, var

    def log_prob(
        self,
        h: torch.Tensor,
        target: torch.Tensor,
        log_jacobian: torch.Tensor | None = None,
    ) -> torch.Tensor:
        mu, var = self.forward(h)
        if mu.ndim == 1 and target.ndim == 2:
            mu = mu.unsqueeze(1)
            var = var.unsqueeze(1)
        lp = -0.5 * ((target - mu).pow(2) / var + torch.log(var) + math.log(2.0 * math.pi))
        if log_jacobian is not None:
            lp = lp + log_jacobian
        return lp

    def ranking_log_prob(self, h: torch.Tensor, target: torch.Tensor) -> torch.Tensor:
        """Variance-stabilized log-density for anchored ranking (prevents InfoNCE variance inflation)."""
        mu, var = self.forward(h)
        if mu.ndim == 1 and target.ndim == 2:
            mu = mu.unsqueeze(1)
            var = var.unsqueeze(1)
        v_det = torch.clamp(var.detach(), min=0.25, max=2.5)
        return torch.clamp(-0.5 * ((target - mu).pow(2) / v_det + torch.log(v_det) + math.log(2.0 * math.pi)), min=-15.0)

    def log_region_prob(
        self,
        h: torch.Tensor,
        lower: torch.Tensor,
        upper: torch.Tensor,
    ) -> torch.Tensor:
        """Exact log P(lower <= v <= upper | h) in normalized coordinate space."""
        mu, var = self.forward(h)
        std = torch.sqrt(var)
        return _log_ndtr_interval((lower - mu) / std, (upper - mu) / std)


class StudentTDensityHead(nn.Module):
    """Heavy-tailed conditional Student-t density head with learned degrees of freedom nu > 2."""

    def __init__(self, hidden_dim: int, min_scale: float = 1e-3, min_df: float = 2.1) -> None:
        super().__init__()
        self.net = nn.Sequential(
            nn.LayerNorm(hidden_dim),
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.GELU(),
            nn.Linear(hidden_dim // 2, 3),
        )
        self.min_scale = min_scale
        self.min_df = min_df

    def forward(self, h: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        """Return (df, loc, scale)."""
        raw = self.net(h)
        loc = raw[..., 0]
        scale = F.softplus(raw[..., 1]) + self.min_scale
        df = F.softplus(raw[..., 2]) + self.min_df
        return df, loc, scale

    def log_prob(
        self,
        h: torch.Tensor,
        target: torch.Tensor,
        log_jacobian: torch.Tensor | None = None,
    ) -> torch.Tensor:
        df, loc, scale = self.forward(h)
        dist = StudentT(df=df, loc=loc, scale=scale)
        lp = dist.log_prob(target)
        if log_jacobian is not None:
            lp = lp + log_jacobian
        return lp

    def ranking_log_prob(self, h: torch.Tensor, target: torch.Tensor) -> torch.Tensor:
        df, loc, scale = self.forward(h)
        if loc.ndim == 1 and target.ndim == 2:
            df = df.unsqueeze(1)
            loc = loc.unsqueeze(1)
            scale = scale.unsqueeze(1)
        dist = StudentT(df=df.detach(), loc=loc, scale=torch.clamp(scale.detach(), min=0.35, max=2.0))
        return torch.clamp(dist.log_prob(target), min=-15.0)

    def log_region_prob(self, h: torch.Tensor, lower: torch.Tensor, upper: torch.Tensor) -> torch.Tensor:
        df, loc, scale = self.forward(h)
        std_eff = scale * torch.sqrt(df / torch.clamp(df - 2.0, min=0.1))
        return _log_ndtr_interval((lower - loc) / std_eff, (upper - loc) / std_eff)


class MixtureGaussianHead(nn.Module):
    """M-component Mixture Density Network head for skewed, bounded, or multimodal assays."""

    def __init__(self, hidden_dim: int, num_components: int = 3, min_std: float = 1e-2) -> None:
        super().__init__()
        self.num_components = num_components
        self.min_std = min_std
        self.net = nn.Sequential(
            nn.LayerNorm(hidden_dim),
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.GELU(),
            nn.Linear(hidden_dim // 2, 3 * num_components),
        )

    def forward(self, h: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        """Return (logits, component_means, component_stds) each of shape (..., M)."""
        raw = self.net(h).view(*h.shape[:-1], self.num_components, 3)
        logits = raw[..., 0]
        means = raw[..., 1]
        stds = F.softplus(raw[..., 2]) + self.min_std
        return logits, means, stds

    def mean_and_var(self, h: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        logits, means, stds = self.forward(h)
        weights = F.softmax(logits, dim=-1)
        mean = (weights * means).sum(dim=-1)
        second_moment = (weights * (stds.pow(2) + means.pow(2))).sum(dim=-1)
        var = torch.clamp(second_moment - mean.pow(2), min=self.min_std ** 2)
        return mean, var

    def log_prob(
        self,
        h: torch.Tensor,
        target: torch.Tensor,
        log_jacobian: torch.Tensor | None = None,
    ) -> torch.Tensor:
        logits, means, stds = self.forward(h)
        mix = torch.distributions.Categorical(logits=logits)
        comp = Normal(loc=means, scale=stds)
        gmm = MixtureSameFamily(mix, comp)
        lp = gmm.log_prob(target)
        if log_jacobian is not None:
            lp = lp + log_jacobian
        return lp

    def ranking_log_prob(self, h: torch.Tensor, target: torch.Tensor) -> torch.Tensor:
        logits, means, stds = self.forward(h)
        mix = torch.distributions.Categorical(logits=logits)
        comp = Normal(loc=means, scale=torch.clamp(stds.detach(), min=0.35, max=2.0))
        return torch.clamp(MixtureSameFamily(mix, comp).log_prob(target), min=-15.0)


class CategoricalOutputHead(nn.Module):
    """Categorical / Bernoulli PMF head for discrete tokens and binary ADMET endpoints."""

    def __init__(self, hidden_dim: int, num_classes: int = 2) -> None:
        super().__init__()
        self.num_classes = num_classes
        self.net = nn.Sequential(
            nn.LayerNorm(hidden_dim),
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.GELU(),
            nn.Linear(hidden_dim // 2, num_classes),
        )

    def forward(self, h: torch.Tensor) -> torch.Tensor:
        return self.net(h)

    def log_prob(self, h: torch.Tensor, target: torch.Tensor) -> torch.Tensor:
        logits = self.forward(h)
        log_pi = F.log_softmax(logits, dim=-1)
        return log_pi.gather(dim=-1, index=target.long().unsqueeze(-1)).squeeze(-1)

    def prob_positive(self, h: torch.Tensor) -> torch.Tensor:
        logits = self.forward(h)
        return F.softmax(logits, dim=-1)[..., 1]


class QuantileCRPSHead(nn.Module):
    """Monotone quantile regression head trained via proper Pinball / CRPS loss."""

    def __init__(self, hidden_dim: int, num_quantiles: int = 19) -> None:
        super().__init__()
        self.num_quantiles = num_quantiles
        taus = torch.linspace(1.0 / (num_quantiles + 1), num_quantiles / (num_quantiles + 1), num_quantiles)
        self.register_buffer("taus", taus)
        self.net = nn.Sequential(
            nn.LayerNorm(hidden_dim),
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.GELU(),
            nn.Linear(hidden_dim // 2, num_quantiles),
        )

    def forward(self, h: torch.Tensor) -> torch.Tensor:
        """Predict strictly non-decreasing quantile grid of shape (..., Q)."""
        raw = self.net(h)
        base = raw[..., :1]
        deltas = F.softplus(raw[..., 1:]) + 1e-4
        return torch.cat([base, base + torch.cumsum(deltas, dim=-1)], dim=-1)

    def crps_loss(self, h: torch.Tensor, target: torch.Tensor) -> torch.Tensor:
        q = self.forward(h)  # (..., Q)
        err = target.unsqueeze(-1) - q
        taus = self.taus.view(*([1] * (q.ndim - 1)), -1)
        pinball = torch.maximum(taus * err, (taus - 1.0) * err)
        return 2.0 * pinball.mean(dim=-1)


class ScalarRegressionHead(nn.Module):
    """Deterministic point-regression head for MSE baselines and ablations."""

    def __init__(self, hidden_dim: int) -> None:
        super().__init__()
        self.net = nn.Sequential(
            nn.LayerNorm(hidden_dim),
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.GELU(),
            nn.Linear(hidden_dim // 2, 1),
        )

    def forward(self, h: torch.Tensor) -> torch.Tensor:
        return self.net(h).squeeze(-1)


class LowRankMVNDensityHead(nn.Module):
    """Language-conditioned joint multivariate Gaussian head with low-rank + diagonal covariance.

    For K property readouts H of shape (B, K, D), emits per-coordinate:
        mu_k in R,  sigma_k^2 > 0,  u_k in R^r,
    defining the structured joint covariance:
        Sigma(X) = diag(sigma_1^2, ..., sigma_K^2) + U(X) U(X)^T.

    Key properties:
    1. Handles arbitrary missing data masks `obs_mask` (B, K) in O(K r^2 + r^3) time
       via the Woodbury identity and Matrix Determinant Lemma without imputation.
    2. Computes exact conditional posteriors q(v_unobs | v_obs, X) in closed form,
       rigorously connecting joint multi-property modeling to masked-coordinate likelihoods.
    3. Computes Rao-Blackwellized multi-property region probabilities log P(v in [a, b] | X)
       accounting for positive and antagonistic inter-property correlations.
    """

    def __init__(
        self,
        hidden_dim: int,
        rank: int = 8,
        min_var: float = 5e-2,
        max_var: float = 25.0,
        qmc_samples: int = 128,
    ) -> None:
        super().__init__()
        self.rank = rank
        self.min_var = min_var
        self.max_var = max_var
        self.qmc_samples = qmc_samples
        self.net = nn.Sequential(
            nn.LayerNorm(hidden_dim),
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.GELU(),
            nn.Linear(hidden_dim // 2, 2 + rank),
        )

    def forward(self, h: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        """Map readout tensor h (..., K, D) -> (mu (..., K), diag_var (..., K), factor_U (..., K, r))."""
        raw = self.net(h)
        mu = raw[..., 0]
        diag_var = torch.clamp(F.softplus(raw[..., 1]) + self.min_var, min=self.min_var, max=self.max_var)
        u = raw[..., 2:] / math.sqrt(max(self.rank, 1))
        return mu, diag_var, u

    def full_covariance(self, h: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        """Return (mu, Sigma) where Sigma = diag(diag_var) + U U^T of shape (..., K, K)."""
        mu, diag_var, u = self.forward(h)
        sigma = torch.diag_embed(diag_var) + torch.matmul(u, u.transpose(-1, -2))
        return mu, sigma

    def log_prob_masked(
        self,
        h: torch.Tensor,
        target: torch.Tensor,
        obs_mask: torch.Tensor | None = None,
        normalize_by_count: bool = True,
    ) -> torch.Tensor:
        """Exact joint MVN log-density on observed coordinates per example using Woodbury.

        Args:
            h: Readout states of shape (B, K, D).
            target: Target values of shape (B, K) (masked positions may contain any finite placeholder).
            obs_mask: Boolean tensor of shape (B, K) indicating observed coordinates.
            normalize_by_count: If True, divides log-density by |S_b| so scores remain per-coordinate comparable.
        """
        mu, diag_var, u = self.forward(h)  # (B, K), (B, K), (B, K, r)
        bsz, k_dim, r_dim = u.shape
        if obs_mask is None:
            obs_mask = torch.ones((bsz, k_dim), dtype=torch.bool, device=h.device)
        else:
            obs_mask = obs_mask.bool()

        mask_f = obs_mask.to(h.dtype)
        target = target.to(h.dtype)
        target = target.to(h.dtype)
        safe_target = torch.where(obs_mask, target, mu)
        diff = (safe_target - mu) * mask_f  # (B, K)
        inv_d = mask_f / diag_var  # (B, K), zero on unobserved coordinates

        # Capacitance matrix C = I_r + U_S^T D_S^{-1} U_S  of shape (B, r, r)
        u_masked = u * mask_f.unsqueeze(-1)  # (B, K, r)
        d_inv_u = u * inv_d.unsqueeze(-1)    # (B, K, r)
        eye_r = torch.eye(r_dim, device=h.device, dtype=h.dtype).unsqueeze(0).expand(bsz, -1, -1)
        cap = eye_r + torch.bmm(u_masked.transpose(1, 2), d_inv_u)  # (B, r, r)

        cap_f = cap.float()
        chol = torch.linalg.cholesky(cap_f)
        logdet_cap = 2.0 * torch.diagonal(chol, dim1=-2, dim2=-1).log().sum(dim=-1).to(h.dtype)
        logdet_d = (torch.log(diag_var) * mask_f).sum(dim=-1)
        logdet_sigma = logdet_d + logdet_cap

        # Quadratic form: diff^T (D^{-1} - D^{-1} U C^{-1} U^T D^{-1}) diff
        quad_d = (diff.pow(2) * inv_d).sum(dim=-1)
        proj = torch.bmm(d_inv_u.transpose(1, 2), diff.unsqueeze(-1))  # (B, r, 1)
        solved = torch.cholesky_solve(proj.float(), chol).to(h.dtype)  # (B, r, 1)
        quad_lowrank = (proj * solved).sum(dim=(1, 2))
        mahal = torch.clamp(quad_d - quad_lowrank, min=0.0)

        counts = mask_f.sum(dim=-1)
        lp = -0.5 * (mahal + logdet_sigma + counts * math.log(2.0 * math.pi))
        if normalize_by_count:
            lp = lp / torch.clamp(counts, min=1.0)
        return torch.where(counts > 0, lp, torch.zeros_like(lp))

    def conditional_posterior(
        self,
        h: torch.Tensor,
        observed_values: torch.Tensor,
        observed_mask: torch.Tensor,
    ) -> tuple[torch.Tensor, torch.Tensor]:
        """Exact Gaussian conditioning q(v | v_obs, h) via latent factor posterior p(eta | v_obs).

        Because v = mu + U eta + eps with eta ~ N(0, I_r) and eps ~ N(0, D),
        observing a subset S of coordinates updates eta | v_S ~ N(m_eta, C^{-1}), where
            C = I_r + U_S^T D_S^{-1} U_S,   m_eta = C^{-1} U_S^T D_S^{-1} (v_S - mu_S).
        Then for every coordinate k not in S:
            E[v_k | v_S] = mu_k + u_k^T m_eta,
            Var[v_k | v_S] = sigma_k^2 + u_k^T C^{-1} u_k.
        """
        mu, diag_var, u = self.forward(h)
        bsz, k_dim, r_dim = u.shape
        obs_mask = observed_mask.bool()
        mask_f = obs_mask.to(h.dtype)

        observed_values = observed_values.to(h.dtype)
        safe_obs = torch.where(obs_mask, observed_values, mu)
        diff = (safe_obs - mu) * mask_f
        inv_d = mask_f / diag_var

        u_masked = u * mask_f.unsqueeze(-1)
        d_inv_u = u * inv_d.unsqueeze(-1)
        eye_r = torch.eye(r_dim, device=h.device, dtype=h.dtype).unsqueeze(0).expand(bsz, -1, -1)
        cap = eye_r + torch.bmm(u_masked.transpose(1, 2), d_inv_u)
        cap_f = cap.float()
        chol = torch.linalg.cholesky(cap_f)

        rhs = torch.bmm(d_inv_u.transpose(1, 2), diff.unsqueeze(-1))  # (B, r, 1)
        m_eta = torch.cholesky_solve(rhs.float(), chol).squeeze(-1).to(h.dtype) # (B, r)

        post_mu = mu + torch.bmm(u, m_eta.unsqueeze(-1)).squeeze(-1)  # (B, K)
        # u_k^T C^{-1} u_k via triangular solve L^{-1} U^T
        linv_ut = torch.linalg.solve_triangular(chol, u.transpose(1, 2).float(), upper=False).to(h.dtype)  # (B, r, K)
        post_var = diag_var + linv_ut.pow(2).sum(dim=1)                                # (B, K)

        post_mu = torch.where(obs_mask, safe_obs, post_mu)
        post_var = torch.where(obs_mask, torch.zeros_like(post_var), post_var)
        return post_mu, post_var

    def log_region_prob(
        self,
        h: torch.Tensor,
        lower: torch.Tensor,
        upper: torch.Tensor,
        active_mask: torch.Tensor | None = None,
        num_samples: int | None = None,
    ) -> torch.Tensor:
        """Rao-Blackwellized log P(lower_k <= v_k <= upper_k for all k in S | h).

        Integrates out the r-dimensional shared latent factor eta ~ N(0, I_r) while
        evaluating exact 1D Gaussian interval probabilities analytically given eta.
        """
        mu, diag_var, u = self.forward(h)  # (B, K), (B, K), (B, K, r)
        bsz, k_dim, r_dim = u.shape
        n_mc = num_samples or self.qmc_samples
        if active_mask is None:
            active_mask = torch.ones((bsz, k_dim), dtype=torch.bool, device=h.device)
        else:
            active_mask = active_mask.bool()

        # Common Random Numbers (CRN) antithetic draws in R^r shared across batch for zero-jitter candidate ranking
        half = max(n_mc // 2, 1)
        gen = torch.Generator(device=h.device).manual_seed(202601)
        eps = torch.randn((half, 1, r_dim), generator=gen, device=h.device, dtype=h.dtype).expand(half, bsz, r_dim)
        eta = torch.cat([eps, -eps], dim=0)  # (2*half, B, r)

        # Conditional mean given eta: mu + U eta -> (2*half, B, K)
        shift = torch.einsum("mbr,bkr->mbk", eta, u)
        cond_mu = mu.unsqueeze(0) + shift
        std = torch.sqrt(diag_var).unsqueeze(0)

        z_low = (lower.unsqueeze(0) - cond_mu) / std
        z_high = (upper.unsqueeze(0) - cond_mu) / std
        log_p_coord = _log_ndtr_interval(z_low, z_high)  # (M, B, K)
        log_p_coord = torch.where(active_mask.unsqueeze(0), log_p_coord, torch.zeros_like(log_p_coord))

        log_joint_given_eta = log_p_coord.sum(dim=-1)  # (M, B)
        m_total = log_joint_given_eta.shape[0]
        return torch.logsumexp(log_joint_given_eta, dim=0) - math.log(m_total)

    def rsample_posterior(self, h: torch.Tensor, num_samples: int = 64) -> torch.Tensor:
        """Draw `num_samples` exact reparameterized samples of shape (num_samples, B, K) in O(S B K r) time."""
        mu, diag_var, u = self.forward(h)  # (B, K), (B, K), (B, K, r)
        bsz, k_dim, r_dim = u.shape
        eta = torch.randn((num_samples, bsz, r_dim), device=h.device, dtype=h.dtype)
        eps = torch.randn((num_samples, bsz, k_dim), device=h.device, dtype=h.dtype)
        return mu.unsqueeze(0) + torch.einsum("sbr,bkr->sbk", eta, u) + torch.sqrt(diag_var).unsqueeze(0) * eps


def _log_ndtr(x: torch.Tensor) -> torch.Tensor:
    """Numerically stable log Phi(x) across all real x (exact asymptotic expansion in left tail)."""
    # For x >= -5, erf is accurate in float32; for x < -5, log Phi(x) ~ -0.5 x^2 - log(-x) - 0.5 log(2 pi) - 1/x^2
    safe_x = torch.clamp(x, min=-6.0)
    direct = torch.log(torch.clamp(_gaussian_cdf(safe_x), min=1e-38))
    neg_x = torch.clamp(-x, min=1.0)
    inv_x2 = 1.0 / neg_x.pow(2)
    asymp = -0.5 * x.pow(2) - torch.log(neg_x) - 0.5 * math.log(2.0 * math.pi) + torch.log1p(-inv_x2 + 3.0 * inv_x2.pow(2))
    return torch.where(x < -5.0, asymp, direct)


class TobitDensityHead(nn.Module):
    """Two-sided censored Tobit output head for LLOQ / ULOQ bounded assays.

    Models latent Z* ~ N(mu(h), sigma^2(h)) observed through censoring interval [L, U]:
      - Left-censored (censor_flag == -1, v <= L): log P(Z* <= L | h) = log Phi((L - mu)/sigma)
      - Uncensored    (censor_flag ==  0, L < v < U): log phi((z - mu)/sigma) - log sigma + log |T'(v)|
      - Right-censored(censor_flag == +1, v >= U): log P(Z* >= U | h) = log Phi((mu - U)/sigma)
    Also computes the exact closed-form censored expectation E[clip(Z*, L, U) | h].
    """

    def __init__(self, hidden_dim: int, min_var: float = 1e-2, max_var: float = 25.0) -> None:
        super().__init__()
        self.net = nn.Sequential(
            nn.LayerNorm(hidden_dim),
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.GELU(),
            nn.Linear(hidden_dim // 2, 2),
        )
        self.min_var = min_var
        self.max_var = max_var

    def forward(self, h: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        raw = self.net(h)
        mu = raw[..., 0]
        var = torch.clamp(F.softplus(raw[..., 1]) + self.min_var, min=self.min_var, max=self.max_var)
        return mu, var

    def log_prob(
        self,
        h: torch.Tensor,
        target: torch.Tensor,
        censor_flag: torch.Tensor | None = None,
        lower_bound: torch.Tensor | float | None = None,
        upper_bound: torch.Tensor | float | None = None,
        log_jacobian: torch.Tensor | None = None,
    ) -> torch.Tensor:
        mu, var = self.forward(h)
        std = torch.sqrt(var)
        lp_cont = -0.5 * ((target - mu).pow(2) / var + torch.log(var) + math.log(2.0 * math.pi))
        if log_jacobian is not None:
            lp_cont = lp_cont + log_jacobian
        if censor_flag is None:
            return lp_cont

        lb = target if lower_bound is None else torch.as_tensor(lower_bound, dtype=h.dtype, device=h.device)
        ub = target if upper_bound is None else torch.as_tensor(upper_bound, dtype=h.dtype, device=h.device)
        lp_left = _log_ndtr((lb - mu) / std)
        lp_right = _log_ndtr((mu - ub) / std)
        out = torch.where(censor_flag < 0, lp_left, lp_cont)
        out = torch.where(censor_flag > 0, lp_right, out)
        return out

    def censored_mean_and_var(
        self,
        h: torch.Tensor,
        lower_bound: torch.Tensor | float | None = None,
        upper_bound: torch.Tensor | float | None = None,
    ) -> tuple[torch.Tensor, torch.Tensor]:
        """Closed-form E[clip(Z*, L, U) | h] and Var[Z* | h]."""
        mu, var = self.forward(h)
        if lower_bound is None and upper_bound is None:
            return mu, var
        std = torch.sqrt(var)
        lb = torch.as_tensor(-1e6 if lower_bound is None else lower_bound, dtype=h.dtype, device=h.device)
        ub = torch.as_tensor(1e6 if upper_bound is None else upper_bound, dtype=h.dtype, device=h.device)
        alpha = (lb - mu) / std
        beta = (ub - mu) / std
        phi_a = torch.exp(-0.5 * alpha.pow(2)) / math.sqrt(2.0 * math.pi)
        phi_b = torch.exp(-0.5 * beta.pow(2)) / math.sqrt(2.0 * math.pi)
        cdf_a = _gaussian_cdf(alpha)
        cdf_b = _gaussian_cdf(beta)
        p_mid = torch.clamp(cdf_b - cdf_a, min=0.0)
        e_cens = (
            (lb * cdf_a if lower_bound is not None else 0.0)
            + (ub * (1.0 - cdf_b) if upper_bound is not None else 0.0)
            + mu * p_mid
            - std * ((phi_b if upper_bound is not None else 0.0) - (phi_a if lower_bound is not None else 0.0))
        )
        return e_cens, var

    def ranking_log_prob(self, h: torch.Tensor, target: torch.Tensor) -> torch.Tensor:
        mu, var = self.forward(h)
        v_det = torch.clamp(var.detach(), min=0.25, max=2.5)
        return torch.clamp(-0.5 * ((target - mu).pow(2) / v_det + torch.log(v_det) + math.log(2.0 * math.pi)), min=-15.0)


class LowRankMVTDensityHead(nn.Module):
    """Coupled Multivariate Student-t output head T_nu(mu(X), diag(sigma^2(X)) + U(X) U(X)^T).

    Unifies heavy-tailed outlier robustness with low-rank cross-property covariance:
    1. Exact O(|S| r^2 + r^3) Woodbury log-density on any observed assay subset S without imputation.
    2. Exact closed-form Schur Student-t conditional posterior (Ding 2016):
       observing subset B (|B| = q) with Woodbury Mahalanobis residual delta_B^2 yields:
           z_A | z_B, X ~ T_{nu + q}(tilde_mu_A,  ((nu + delta_B^2) / (nu + q)) * tilde_Sigma_A),
       which adaptively scales predictive uncertainty by observed triage surprise delta_B^2!
    3. Differentiable Rao-Blackwellized Pareto box probability via Gamma-Normal scale mixture.
    """

    def __init__(
        self,
        hidden_dim: int,
        rank: int = 4,
        min_var: float = 5e-2,
        max_var: float = 25.0,
        min_df: float = 2.5,
        max_df: float = 40.0,
        qmc_samples: int = 128,
    ) -> None:
        super().__init__()
        self.rank = rank
        self.min_var = min_var
        self.max_var = max_var
        self.min_df = min_df
        self.max_df = max_df
        self.qmc_samples = qmc_samples
        self.net = nn.Sequential(
            nn.LayerNorm(hidden_dim),
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.GELU(),
            nn.Linear(hidden_dim // 2, 2 + rank),
        )
        self.df_net = nn.Sequential(
            nn.LayerNorm(hidden_dim),
            nn.Linear(hidden_dim, max(hidden_dim // 4, 8)),
            nn.GELU(),
            nn.Linear(max(hidden_dim // 4, 8), 1),
        )

    def forward(self, h: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
        """Map readout h (B, K, D) -> (df (B,), mu (B, K), diag_scale2 (B, K), factor_U (B, K, r))."""
        raw = self.net(h)
        mu = raw[..., 0]
        diag_s2 = torch.clamp(F.softplus(raw[..., 1]) + self.min_var, min=self.min_var, max=self.max_var)
        u = raw[..., 2:] / math.sqrt(max(self.rank, 1))
        df_raw = self.df_net(h.mean(dim=-2)).squeeze(-1)
        df = torch.clamp(F.softplus(df_raw) + self.min_df, min=self.min_df, max=self.max_df)
        return df, mu, diag_s2, u

    def mean_and_var(self, h: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        """Marginal mean and exact marginal variance df/(df-2) * (diag_s2 + ||u_k||^2)."""
        df, mu, diag_s2, u = self.forward(h)
        scale2 = diag_s2 + u.pow(2).sum(dim=-1)
        factor = (df / torch.clamp(df - 2.0, min=0.2)).unsqueeze(-1)
        return mu, scale2 * factor

    def log_prob_masked(
        self,
        h: torch.Tensor,
        target: torch.Tensor,
        obs_mask: torch.Tensor | None = None,
        normalize_by_count: bool = True,
    ) -> torch.Tensor:
        """Exact joint Multivariate Student-t log-density on observed subset S via Woodbury."""
        df, mu, diag_s2, u = self.forward(h)
        bsz, k_dim, r_dim = u.shape
        if obs_mask is None:
            obs_mask = torch.ones((bsz, k_dim), dtype=torch.bool, device=h.device)
        else:
            obs_mask = obs_mask.bool()

        mask_f = obs_mask.to(h.dtype)
        safe_target = torch.where(obs_mask, target, mu)
        diff = (safe_target - mu) * mask_f
        inv_d = mask_f / diag_s2

        u_masked = u * mask_f.unsqueeze(-1)
        d_inv_u = u * inv_d.unsqueeze(-1)
        eye_r = torch.eye(r_dim, device=h.device, dtype=h.dtype).unsqueeze(0).expand(bsz, -1, -1)
        cap = eye_r + torch.bmm(u_masked.transpose(1, 2), d_inv_u)

        cap_f = cap.float()
        chol = torch.linalg.cholesky(cap_f)
        logdet_cap = 2.0 * torch.diagonal(chol, dim1=-2, dim2=-1).log().sum(dim=-1).to(h.dtype)
        logdet_d = (torch.log(diag_s2) * mask_f).sum(dim=-1)
        logdet_sigma = logdet_d + logdet_cap

        quad_d = (diff.pow(2) * inv_d).sum(dim=-1)
        proj = torch.bmm(d_inv_u.transpose(1, 2), diff.unsqueeze(-1))
        solved = torch.cholesky_solve(proj.float(), chol).to(h.dtype)
        quad_lowrank = (proj * solved).sum(dim=(1, 2))
        mahal = torch.clamp(quad_d - quad_lowrank, min=0.0)

        p = mask_f.sum(dim=-1)
        lp = (
            torch.lgamma(0.5 * (df + p))
            - torch.lgamma(0.5 * df)
            - 0.5 * p * torch.log(df * math.pi)
            - 0.5 * logdet_sigma
            - 0.5 * (df + p) * torch.log1p(mahal / df)
        )
        if normalize_by_count:
            lp = lp / torch.clamp(p, min=1.0)
        return torch.where(p > 0, lp, torch.zeros_like(lp))

    def conditional_posterior(
        self,
        h: torch.Tensor,
        observed_values: torch.Tensor,
        observed_mask: torch.Tensor,
    ) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        """Exact Multivariate Student-t Schur conditional posterior given observed subset B:
        Returns (post_df (B,), post_mu (B, K), post_var (B, K)), where post_var is the exact
        posterior variance ((df_post)/(df_post - 2)) * ((nu + mahal_B)/(nu + |B|)) * tilde_Sigma_kk.
        """
        df, mu, diag_s2, u = self.forward(h)
        bsz, k_dim, r_dim = u.shape
        obs_mask = observed_mask.bool()
        mask_f = obs_mask.to(h.dtype)

        safe_obs = torch.where(obs_mask, observed_values, mu)
        diff = (safe_obs - mu) * mask_f
        inv_d = mask_f / diag_s2

        u_masked = u * mask_f.unsqueeze(-1)
        d_inv_u = u * inv_d.unsqueeze(-1)
        eye_r = torch.eye(r_dim, device=h.device, dtype=h.dtype).unsqueeze(0).expand(bsz, -1, -1)
        cap = eye_r + torch.bmm(u_masked.transpose(1, 2), d_inv_u)
        cap_f = cap.float()
        chol = torch.linalg.cholesky(cap_f)

        rhs = torch.bmm(d_inv_u.transpose(1, 2), diff.unsqueeze(-1))
        m_eta = torch.cholesky_solve(rhs.float(), chol).squeeze(-1).to(h.dtype)
        quad_d = (diff.pow(2) * inv_d).sum(dim=-1)
        quad_lr = (rhs.squeeze(-1) * m_eta).sum(dim=-1)
        mahal_b = torch.clamp(quad_d - quad_lr, min=0.0)

        q_obs = mask_f.sum(dim=-1)
        post_df = df + q_obs
        surprise_scale = (df + mahal_b) / torch.clamp(df + q_obs, min=1.0)  # (B,)

        post_mu = mu + torch.bmm(u, m_eta.unsqueeze(-1)).squeeze(-1)
        linv_ut = torch.linalg.solve_triangular(chol, u.transpose(1, 2), upper=False)
        tilde_s2 = (diag_s2 + linv_ut.pow(2).sum(dim=1)) * surprise_scale.unsqueeze(-1)
        var_factor = (post_df / torch.clamp(post_df - 2.0, min=0.2)).unsqueeze(-1)
        post_var = tilde_s2 * var_factor

        post_mu = torch.where(obs_mask, safe_obs, post_mu)
        post_var = torch.where(obs_mask, torch.zeros_like(post_var), post_var)
        return post_df, post_mu, post_var

    def log_region_prob(
        self,
        h: torch.Tensor,
        lower: torch.Tensor,
        upper: torch.Tensor,
        active_mask: torch.Tensor | None = None,
        num_samples: int | None = None,
    ) -> torch.Tensor:
        """Rao-Blackwellized log P(lower_k <= z_k <= upper_k | h) under MVT scale mixture."""
        df, mu, diag_s2, u = self.forward(h)
        bsz, k_dim, r_dim = u.shape
        n_mc = num_samples or self.qmc_samples
        if active_mask is None:
            active_mask = torch.ones((bsz, k_dim), dtype=torch.bool, device=h.device)
        else:
            active_mask = active_mask.bool()

        half = max(n_mc // 2, 1)
        gen = torch.Generator(device=h.device).manual_seed(202602)
        eps = torch.randn((half, 1, r_dim), generator=gen, device=h.device, dtype=h.dtype).expand(half, bsz, r_dim)
        eta = torch.cat([eps, -eps], dim=0)  # (M, B, r), M = 2*half

        # Deterministic Gamma(df/2, df/2) draw via Wilson-Hilferty cube-root approximation on antithetic normals
        m_tot = eta.shape[0]
        z_g = torch.randn((m_tot, 1), generator=gen, device=h.device, dtype=h.dtype).expand(m_tot, bsz)
        nu = df.unsqueeze(0)  # (1, B)
        wh = torch.clamp(1.0 - 2.0 / (9.0 * nu) + z_g * torch.sqrt(2.0 / (9.0 * nu)), min=0.15)
        gamma_draw = wh.pow(3)  # ~ Gamma(nu/2, nu/2) with mean ~ 1, shape (M, B)
        inv_sqrt_g = torch.rsqrt(gamma_draw).unsqueeze(-1)  # (M, B, 1)

        shift = torch.einsum("mbr,bkr->mbk", eta, u) * inv_sqrt_g
        cond_mu = mu.unsqueeze(0) + shift
        cond_std = torch.sqrt(diag_s2).unsqueeze(0) * inv_sqrt_g

        z_low = (lower.unsqueeze(0) - cond_mu) / cond_std
        z_high = (upper.unsqueeze(0) - cond_mu) / cond_std
        log_p = _log_ndtr_interval(z_low, z_high)
        log_p = torch.where(active_mask.unsqueeze(0), log_p, torch.zeros_like(log_p))
        log_joint = log_p.sum(dim=-1)
        return torch.logsumexp(log_joint, dim=0) - math.log(m_tot)


class ZINBDensityHead(nn.Module):
    """Zero-Inflated Negative Binomial (ZINB) output head for overdispersed NGS sequencing counts.

    Emits per-coordinate rate mu > 0, inverse-dispersion theta > 0, and zero-inflation gate pi_0 in (0, 1).
    Given library exposure E > 0 (default 1.0), mean count rate is lambda = E * mu:
      - y == 0: log(pi_0 + (1 - pi_0) * (theta / (theta + lambda))^theta)
      - y  > 0: log(1 - pi_0) + lgamma(y + theta) - lgamma(theta) - lgamma(y + 1)
                + theta * log(theta / (theta + lambda)) + y * log(lambda / (theta + lambda))
    """

    def __init__(self, hidden_dim: int, min_rate: float = 1e-4, min_theta: float = 1e-2) -> None:
        super().__init__()
        self.min_rate = min_rate
        self.min_theta = min_theta
        self.net = nn.Sequential(
            nn.LayerNorm(hidden_dim),
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.GELU(),
            nn.Linear(hidden_dim // 2, 3),
        )

    def forward(self, h: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        """Return (rate_mu, dispersion_theta, zero_gate_logit)."""
        raw = self.net(h)
        rate = F.softplus(raw[..., 0]) + self.min_rate
        theta = torch.clamp(F.softplus(raw[..., 1]) + self.min_theta, min=self.min_theta, max=500.0)
        zero_logit = torch.clamp(raw[..., 2], min=-10.0, max=10.0)
        return rate, theta, zero_logit

    def mean_and_var(self, h: torch.Tensor, exposure: torch.Tensor | float = 1.0) -> tuple[torch.Tensor, torch.Tensor]:
        rate, theta, zero_logit = self.forward(h)
        pi0 = torch.sigmoid(zero_logit)
        lam = rate * exposure
        mean = (1.0 - pi0) * lam
        nb_var = lam + lam.pow(2) / theta
        var = (1.0 - pi0) * nb_var + pi0 * (1.0 - pi0) * lam.pow(2)
        return mean, torch.clamp(var, min=1e-6)

    def log_prob(
        self,
        h: torch.Tensor,
        counts: torch.Tensor,
        exposure: torch.Tensor | float = 1.0,
    ) -> torch.Tensor:
        rate, theta, zero_logit = self.forward(h)
        lam = torch.clamp(rate * exposure, min=1e-8)
        y = torch.clamp(counts, min=0.0)

        log_pi0 = F.logsigmoid(zero_logit)
        log_one_minus_pi0 = F.logsigmoid(-zero_logit)

        log_theta_prob = torch.log(theta) - torch.log(theta + lam)
        log_lam_prob = torch.log(lam) - torch.log(theta + lam)
        nb_zero = theta * log_theta_prob

        lp_zero = torch.logaddexp(log_pi0, log_one_minus_pi0 + nb_zero)
        lp_pos = (
            log_one_minus_pi0
            + torch.lgamma(y + theta)
            - torch.lgamma(theta)
            - torch.lgamma(y + 1.0)
            + theta * log_theta_prob
            + y * log_lam_prob
        )
        return torch.where(y < 0.5, lp_zero, lp_pos)


class KumaraswamyDensityHead(nn.Module):
    """Closed-form bounded-(0, 1) Kumaraswamy density head f(u) = a b u^{a-1} (1 - u^a)^{b-1}.

    Unlike Beta distributions, Kumaraswamy has closed-form PDF, CDF F(u) = 1 - (1 - u^a)^b,
    exact quantile function F^{-1}(p) = (1 - (1 - p)^{1/b})^{1/a}, and exact moments.
    """

    def __init__(self, hidden_dim: int, min_conc: float = 0.15, max_conc: float = 50.0, eps: float = 1e-5) -> None:
        super().__init__()
        self.min_conc = min_conc
        self.max_conc = max_conc
        self.eps = eps
        self.net = nn.Sequential(
            nn.LayerNorm(hidden_dim),
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.GELU(),
            nn.Linear(hidden_dim // 2, 2),
        )

    def forward(self, h: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        raw = self.net(h)
        a = torch.clamp(F.softplus(raw[..., 0]) + self.min_conc, min=self.min_conc, max=self.max_conc)
        b = torch.clamp(F.softplus(raw[..., 1]) + self.min_conc, min=self.min_conc, max=self.max_conc)
        return a, b

    def mean_and_var(self, h: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        a, b = self.forward(h)
        # E[U^m] = b * Beta(1 + m/a, b) = b * Gamma(1 + m/a) * Gamma(b) / Gamma(1 + b + m/a)
        log_b = torch.log(b)
        lg_b = torch.lgamma(b)
        log_m1 = log_b + torch.lgamma(1.0 + 1.0 / a) + lg_b - torch.lgamma(1.0 + b + 1.0 / a)
        log_m2 = log_b + torch.lgamma(1.0 + 2.0 / a) + lg_b - torch.lgamma(1.0 + b + 2.0 / a)
        mean = torch.clamp(torch.exp(log_m1), min=self.eps, max=1.0 - self.eps)
        var = torch.clamp(torch.exp(log_m2) - mean.pow(2), min=1e-6)
        return mean, var

    def cdf(self, h: torch.Tensor, u: torch.Tensor) -> torch.Tensor:
        a, b = self.forward(h)
        u_c = torch.clamp(u, min=self.eps, max=1.0 - self.eps)
        return 1.0 - torch.pow(torch.clamp(1.0 - torch.pow(u_c, a), min=1e-12), b)

    def icdf(self, h: torch.Tensor, p: torch.Tensor) -> torch.Tensor:
        a, b = self.forward(h)
        p_c = torch.clamp(p, min=self.eps, max=1.0 - self.eps)
        return torch.pow(torch.clamp(1.0 - torch.pow(1.0 - p_c, 1.0 / b), min=1e-12), 1.0 / a)

    def log_prob(
        self,
        h: torch.Tensor,
        u: torch.Tensor,
        log_jacobian: torch.Tensor | None = None,
    ) -> torch.Tensor:
        a, b = self.forward(h)
        u_c = torch.clamp(u, min=self.eps, max=1.0 - self.eps)
        one_minus_ua = torch.clamp(1.0 - torch.pow(u_c, a), min=1e-12)
        lp = torch.log(a) + torch.log(b) + (a - 1.0) * torch.log(u_c) + (b - 1.0) * torch.log(one_minus_ua)
        if log_jacobian is not None:
            lp = lp + log_jacobian
        return lp


class PretrainAnchoredLaplaceHead(nn.Module):
    """Pretrain-Anchored Last-Layer Laplace (LLLA) wrapper for `GaussianDensityHead` and `LowRankMVNDensityHead`.

    Places an empirical-Bayes Gaussian prior p(w_mu) = N(w_pre, tau_0^{-1} I_p) over the shared
    final-layer mean weights w_mu in R^p (p = hidden_dim // 2 + 1 homogeneous penultimate readout)
    centered on the pretrained head weights `w_pre`.

    Mathematical properties:
    1. **Closed-form Woodbury Gauss-Newton posterior**:
       Given `N` labeled panels `(H_n, y_n, S_n)`, computes the exact heteroscedastic / coupled
       Woodbury-weighted precision matrix:
           Lambda_post = tau_0 I_p + sum_n Phi_n^T Sigma_{ale,S_n}^{-1} Phi_n,
       and closed-form Bayesian posterior mean `w_post` (if `update_mean=True`) or post-hoc MAP
       mean `w_MAP` (`update_mean=False`), with posterior covariance `Sigma_W = Lambda_post^{-1}`.
    2. **Exact closure under POMA's Woodbury-Schur output space**:
       Factoring `Sigma_W approx L_W L_W^T` (`L_W in R^{p x r_epi}`) induces cross-assay epistemic
       factors `U_epi(X) = Phi(X) L_W in R^{K x r_epi}`, yielding total covariance:
           Sigma_total(X) = D_theta(X) + [U_theta(X), U_epi(X)] [U_theta(X), U_epi(X)]^T.
       Thus sparse-panel Woodbury marginalization, Schur triage conditioning, and Rao-Blackwellized
       Pareto-box integration hold in exact closed form at 1x backbone forward-pass cost.
    3. **Differential epistemic cancellation on pairwise mutations (`AbRank`)**:
       For candidate pairs `(X_1, X_2)` sharing a single weight draw `w_mu ~ N(w_post, Sigma_W)`,
           Var(Z_1 - Z_2) = sigma_{ale}^2(X_1) + sigma_{ale}^2(X_2) + ||(phi(X_1) - phi(X_2))^T L_W||_2^2,
       canceling shared antigen uncertainty on local mutations while penalizing OOD jumps.
    4. **Last-Layer Thompson Sampling (`sample_thompson_params`)**:
       Draws `w^{(s)} ~ N(w_post, Sigma_W)` to explore reducible epistemic uncertainty `Sigma_epi(X)`
       during active triage and PMO while penalizing irreducible aleatoric assay risk `Sigma_ale(X)`.
    """

    def __init__(
        self,
        base_head: GaussianDensityHead | LowRankMVNDensityHead,
        prior_precision: float = 1.0,
        epistemic_rank: int | None = None,
    ) -> None:
        super().__init__()
        if not isinstance(base_head, (GaussianDensityHead, LowRankMVNDensityHead)):
            raise TypeError("PretrainAnchoredLaplaceHead expects GaussianDensityHead or LowRankMVNDensityHead.")
        self.base_head = base_head
        self.is_coupled = isinstance(base_head, LowRankMVNDensityHead)
        self.prior_precision = float(max(prior_precision, 1e-6))

        last_linear: nn.Linear = self.base_head.net[3]  # type: ignore[assignment]
        p_dim = last_linear.in_features + 1
        self.feat_dim = p_dim
        self.epistemic_rank = min(epistemic_rank or p_dim, p_dim)

        w0 = torch.cat([last_linear.weight[0].detach().clone(), last_linear.bias[0:1].detach().clone()], dim=0)
        self.register_buffer("w_prior", w0)
        self.register_buffer("w_post", w0.clone())
        init_cov = torch.eye(p_dim, dtype=w0.dtype, device=w0.device) / self.prior_precision
        self.register_buffer("sigma_w", init_cov)
        self.register_buffer("chol_w", self._compute_lowrank_factor(init_cov, self.epistemic_rank))
        self.register_buffer("var_scale", torch.ones((), dtype=w0.dtype, device=w0.device))

    @staticmethod
    def _compute_lowrank_factor(cov: torch.Tensor, r_epi: int) -> torch.Tensor:
        """Compute `L_W in R^{p x r_epi}` such that `L_W L_W^T` best approximates `cov` in Frobenius/trace norm."""
        sym_cov = 0.5 * (cov + cov.transpose(-1, -2))
        eigvals, eigvecs = torch.linalg.eigh(sym_cov)
        eigvals = torch.clamp(eigvals, min=1e-9)
        if r_epi >= sym_cov.shape[0]:
            return eigvecs * torch.sqrt(eigvals).unsqueeze(0)
        top_vals = eigvals[-r_epi:]
        top_vecs = eigvecs[:, -r_epi:]
        return top_vecs * torch.sqrt(top_vals).unsqueeze(0)

    def penultimate_features(self, h: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        """Return `(phi_homog (..., p), raw_out (..., out_dim))` from `base_head.net`."""
        x = self.base_head.net[0](h)
        x = self.base_head.net[1](x)
        psi = self.base_head.net[2](x)
        raw = self.base_head.net[3](psi)
        ones = torch.ones((*psi.shape[:-1], 1), dtype=psi.dtype, device=psi.device)
        phi = torch.cat([psi, ones], dim=-1)
        return phi, raw

    def snapshot_pretrained_prior(self) -> None:
        """Record the current `base_head` mean layer weights as the empirical-Bayes prior anchor `w_prior`."""
        last_linear: nn.Linear = self.base_head.net[3]  # type: ignore[assignment]
        w_cur = torch.cat([last_linear.weight[0].detach().clone(), last_linear.bias[0:1].detach().clone()], dim=0)
        self.w_prior.copy_(w_cur)
        self.w_post.copy_(w_cur)
        cov0 = torch.eye(self.feat_dim, dtype=w_cur.dtype, device=w_cur.device) / self.prior_precision
        self.sigma_w.copy_(cov0)
        self.chol_w = self._compute_lowrank_factor(cov0, self.epistemic_rank)
        self.var_scale.fill_(1.0)

    @torch.no_grad()
    def fit_laplace(
        self,
        h: torch.Tensor,
        targets: torch.Tensor,
        obs_mask: torch.Tensor | None = None,
        prior_precision: float | None = None,
        update_mean: bool = False,
        calibrate_scale: bool = False,
        ref_readouts: torch.Tensor | None = None,
    ) -> dict[str, float]:
        """Fit exact Gauss-Newton / Woodbury Laplace posterior over the shared last-layer mean weights.

        Args:
            h: Readout tensor `(N, D)` for univariate heads or `(N, K, D)` for multi-property heads.
            targets: Target tensor `(N,)` or `(N, K)`.
            obs_mask: Optional boolean mask `(N,)` or `(N, K)`.
            prior_precision: Optional override for `tau_0 > 0`.
            update_mean: If True, updates `w_post` to the exact pretrain-anchored Bayesian posterior mean
                (ideal for zero-/few-shot clinical adaptation without gradient overfitting). If False,
                retains the trained MAP weights `w_MAP` and computes post-hoc epistemic covariance.
        """
        tau0 = float(prior_precision if prior_precision is not None else self.prior_precision)
        self.prior_precision = max(tau0, 1e-6)
        device, dtype = h.device, h.dtype

        last_linear: nn.Linear = self.base_head.net[3]  # type: ignore[assignment]
        w_map = torch.cat([last_linear.weight[0].detach(), last_linear.bias[0:1].detach()], dim=0).to(device=device, dtype=dtype)
        w_anchor = self.w_prior.to(device=device, dtype=dtype)

        if h.ndim == 2:
            h_3d = h.unsqueeze(1)
            y_2d = targets.view(-1, 1)
            m_2d = torch.isfinite(y_2d) if obs_mask is None else (obs_mask.view(-1, 1).bool() & torch.isfinite(y_2d))
        else:
            h_3d = h
            y_2d = targets
            m_2d = torch.isfinite(y_2d) if obs_mask is None else (obs_mask.bool() & torch.isfinite(y_2d))

        n_samples, k_dim, _ = h_3d.shape
        eye_p = torch.eye(self.feat_dim, device=device, dtype=dtype)
        prec = self.prior_precision * eye_p
        rhs = self.prior_precision * w_anchor

        # Conjugate Inverse-Gamma aleatoric scale update when transferring from computational pretraining to noisy clinical panels
        scale_val = 1.0
        if calibrate_scale:
            nu0 = 8.0
            h_probe = h_3d if n_samples > 0 else ref_readouts
            if h_probe is not None and h_probe.numel() > 0:
                if h_probe.ndim == 2:
                    h_probe = h_probe.unsqueeze(1)
                phi_p, raw_p = self.penultimate_features(h_probe)
                dv_p = torch.clamp(F.softplus(raw_p[..., 1]) + self.base_head.min_var, min=self.base_head.min_var, max=self.base_head.max_var)
                if self.is_coupled:
                    assert isinstance(self.base_head, LowRankMVNDensityHead)
                    u_p = raw_p[..., 2:] / math.sqrt(max(self.base_head.rank, 1))
                    base_tot_v = float((dv_p + u_p.pow(2).sum(-1)).mean().item())
                else:
                    base_tot_v = float(dv_p.mean().item())
                kappa0_sq = 0.85 / max(base_tot_v, 1e-3)
            else:
                kappa0_sq = 1.0
            if n_samples > 0 and bool(m_2d.any()):
                phi_tmp, raw_tmp = self.penultimate_features(h_3d)
                dv_tmp = torch.clamp(F.softplus(raw_tmp[..., 1]) + self.base_head.min_var, min=self.base_head.min_var, max=self.base_head.max_var)
                if self.is_coupled:
                    assert isinstance(self.base_head, LowRankMVNDensityHead)
                    u_tmp = raw_tmp[..., 2:] / math.sqrt(max(self.base_head.rank, 1))
                    tot_v_tmp = dv_tmp + u_tmp.pow(2).sum(dim=-1)
                else:
                    tot_v_tmp = dv_tmp
                mu_prior_pred = torch.matmul(phi_tmp, w_anchor)
                sq_ratio = ((torch.where(m_2d, y_2d, mu_prior_pred) - mu_prior_pred).pow(2) / tot_v_tmp) * m_2d.to(dtype)
                n_obs_tot = float(m_2d.sum().item())
                raw_sc = (nu0 * kappa0_sq + float(sq_ratio.sum().item())) / (nu0 + n_obs_tot)
                scale_val = max(0.15, min(20.0, raw_sc))
            else:
                scale_val = max(0.15, min(20.0, kappa0_sq))
        self.var_scale = torch.tensor(scale_val, device=device, dtype=dtype)

        if n_samples > 0 and bool(m_2d.any()):
            phi, raw = self.penultimate_features(h_3d)  # (N, K, p), (N, K, out)
            diag_var = self.var_scale * torch.clamp(
                F.softplus(raw[..., 1]) + self.base_head.min_var,
                min=self.base_head.min_var,
                max=self.base_head.max_var,
            )
            mask_f = m_2d.to(dtype)
            safe_y = torch.where(m_2d, y_2d, torch.zeros_like(y_2d))
            inv_d = mask_f / diag_var  # (N, K)
            phi_masked = phi * mask_f.unsqueeze(-1)  # (N, K, p)
            d_inv_phi = phi * inv_d.unsqueeze(-1)    # (N, K, p)

            # Diagonal precision contribution: sum_n Phi_n^T D_{n,S}^{-1} Phi_n
            prec = prec + torch.einsum("nkp,nkq->pq", phi_masked, d_inv_phi)
            rhs = rhs + torch.einsum("nkp,nk->p", d_inv_phi, safe_y)

            if self.is_coupled:
                assert isinstance(self.base_head, LowRankMVNDensityHead)
                r_dim = self.base_head.rank
                u = torch.sqrt(self.var_scale) * (raw[..., 2:] / math.sqrt(max(r_dim, 1)))
                u_masked = u * mask_f.unsqueeze(-1)  # (N, K, r)
                d_inv_u = u * inv_d.unsqueeze(-1)    # (N, K, r)
                eye_r = torch.eye(r_dim, device=device, dtype=dtype).unsqueeze(0).expand(n_samples, -1, -1)
                cap = eye_r + torch.bmm(u_masked.transpose(1, 2), d_inv_u)  # (N, r, r)
                chol_c = torch.linalg.cholesky(cap)

                # Coupled Woodbury correction: - sum_n (U_S^T D_S^{-1} Phi_n)^T C_S^{-1} (U_S^T D_S^{-1} Phi_n)
                ut_dinv_phi = torch.bmm(d_inv_u.transpose(1, 2), phi_masked)  # (N, r, p)
                cinv_ut_dinv_phi = torch.cholesky_solve(ut_dinv_phi, chol_c)  # (N, r, p)
                prec = prec - torch.einsum("nrp,nrq->pq", ut_dinv_phi, cinv_ut_dinv_phi)

                ut_dinv_y = torch.bmm(d_inv_u.transpose(1, 2), safe_y.unsqueeze(-1))  # (N, r, 1)
                cinv_ut_dinv_y = torch.cholesky_solve(ut_dinv_y, chol_c).squeeze(-1)  # (N, r)
                rhs = rhs - torch.einsum("nrp,nr->p", ut_dinv_phi, cinv_ut_dinv_y)

        # Ensure strict positive-definiteness against numerical roundoff
        prec_sym = 0.5 * (prec + prec.transpose(-1, -2))
        eig_v, eig_u = torch.linalg.eigh(prec_sym)
        eig_v = torch.clamp(eig_v, min=max(self.prior_precision * 0.1, 1e-6))
        prec_pd = (eig_u * eig_v.unsqueeze(0)) @ eig_u.transpose(-1, -2)
        cov_w = (eig_u * (1.0 / eig_v).unsqueeze(0)) @ eig_u.transpose(-1, -2)

        if update_mean:
            w_hat = cov_w @ rhs
        else:
            w_hat = w_map

        self.w_post = w_hat.detach().clone()
        self.sigma_w = cov_w.detach().clone()
        self.chol_w = self._compute_lowrank_factor(self.sigma_w, self.epistemic_rank)

        eff_dim = float(torch.sum(torch.clamp(eig_v - self.prior_precision, min=0.0) / eig_v).item())
        return {
            "effective_dim": eff_dim,
            "trace_sigma_w": float(torch.trace(self.sigma_w).item()),
            "n_observed": float(m_2d.sum().item()),
        }

    def decompose_uncertainty(self, h: torch.Tensor) -> dict[str, torch.Tensor]:
        """Decompose predictive distribution into mean, aleatoric covariance/variance, and epistemic covariance/variance."""
        phi, raw = self.penultimate_features(h)
        w_hat = self.w_post.to(device=h.device, dtype=h.dtype)
        l_w = self.chol_w.to(device=h.device, dtype=h.dtype)
        v_sc = self.var_scale.to(device=h.device, dtype=h.dtype)

        mu = torch.matmul(phi, w_hat)
        diag_var = v_sc * torch.clamp(
            F.softplus(raw[..., 1]) + self.base_head.min_var,
            min=self.base_head.min_var,
            max=self.base_head.max_var,
        )
        u_epi = torch.matmul(phi, l_w)  # (..., r_epi)
        epi_var = u_epi.pow(2).sum(dim=-1)

        if self.is_coupled:
            assert isinstance(self.base_head, LowRankMVNDensityHead)
            u_ale = torch.sqrt(v_sc) * (raw[..., 2:] / math.sqrt(max(self.base_head.rank, 1)))
            ale_var = diag_var + u_ale.pow(2).sum(dim=-1)
            u_total = torch.cat([u_ale, u_epi], dim=-1)
            return {
                "mu": mu,
                "diag_var": diag_var,
                "aleatoric_var": ale_var,
                "epistemic_var": epi_var,
                "total_var": ale_var + epi_var,
                "u_ale": u_ale,
                "u_epi": u_epi,
                "u_total": u_total,
            }
        return {
            "mu": mu,
            "diag_var": diag_var,
            "aleatoric_var": diag_var,
            "epistemic_var": epi_var,
            "total_var": diag_var + epi_var,
            "u_epi": u_epi,
        }

    def forward(self, h: torch.Tensor) -> tuple[torch.Tensor, ...]:
        """Drop-in posterior predictive replacement for `GaussianDensityHead.forward` or `LowRankMVNDensityHead.forward`."""
        dec = self.decompose_uncertainty(h)
        if self.is_coupled:
            return dec["mu"], dec["diag_var"], dec["u_total"]
        return dec["mu"], dec["total_var"]

    def log_prob(
        self,
        h: torch.Tensor,
        target: torch.Tensor,
        log_jacobian: torch.Tensor | None = None,
    ) -> torch.Tensor:
        """Exact marginal posterior predictive univariate Gaussian log-density."""
        dec = self.decompose_uncertainty(h)
        mu, var = dec["mu"], dec["total_var"]
        if mu.ndim == 1 and target.ndim == 2:
            mu = mu.unsqueeze(1)
            var = var.unsqueeze(1)
        lp = -0.5 * ((target - mu).pow(2) / var + torch.log(var) + math.log(2.0 * math.pi))
        if log_jacobian is not None:
            lp = lp + log_jacobian
        return lp

    def log_prob_masked(
        self,
        h: torch.Tensor,
        target: torch.Tensor,
        obs_mask: torch.Tensor | None = None,
        normalize_by_count: bool = True,
    ) -> torch.Tensor:
        """Exact Woodbury posterior predictive joint log-density over observed assays."""
        dec = self.decompose_uncertainty(h)
        mu, diag_var = dec["mu"], dec["diag_var"]
        u = dec["u_total"] if self.is_coupled else dec["u_epi"]
        bsz, k_dim, r_dim = u.shape
        obs_b = torch.ones((bsz, k_dim), dtype=torch.bool, device=h.device) if obs_mask is None else obs_mask.bool()
        mask_f = obs_b.to(h.dtype)
        target = target.to(h.dtype)
        safe_target = torch.where(obs_b, target, mu)
        diff = (safe_target - mu) * mask_f
        inv_d = mask_f / diag_var

        u_masked = u * mask_f.unsqueeze(-1)
        d_inv_u = u * inv_d.unsqueeze(-1)
        eye_r = torch.eye(r_dim, device=h.device, dtype=h.dtype).unsqueeze(0).expand(bsz, -1, -1)
        cap = eye_r + torch.bmm(u_masked.transpose(1, 2), d_inv_u)
        cap_f = cap.float()
        chol = torch.linalg.cholesky(cap_f)
        logdet_sigma = (torch.log(diag_var) * mask_f).sum(dim=-1) + 2.0 * torch.diagonal(chol, dim1=-2, dim2=-1).log().sum(dim=-1).to(h.dtype)

        quad_d = (diff.pow(2) * inv_d).sum(dim=-1)
        proj = torch.bmm(d_inv_u.transpose(1, 2), diff.unsqueeze(-1))
        solved = torch.cholesky_solve(proj.float(), chol).to(h.dtype)
        mahal = torch.clamp(quad_d - (proj * solved).sum(dim=(1, 2)), min=0.0)

        counts = mask_f.sum(dim=-1)
        lp = -0.5 * (mahal + logdet_sigma + counts * math.log(2.0 * math.pi))
        if normalize_by_count:
            lp = lp / torch.clamp(counts, min=1.0)
        return torch.where(counts > 0, lp, torch.zeros_like(lp))

    def conditional_posterior(
        self,
        h: torch.Tensor,
        observed_values: torch.Tensor,
        observed_mask: torch.Tensor,
    ) -> tuple[torch.Tensor, torch.Tensor]:
        """Exact Schur-complement triage conditioning over `Sigma_total = D + [U_ale, U_epi][U_ale, U_epi]^T`."""
        dec = self.decompose_uncertainty(h)
        mu, diag_var = dec["mu"], dec["diag_var"]
        u = dec["u_total"] if self.is_coupled else dec["u_epi"]
        bsz, k_dim, r_dim = u.shape
        obs_b = observed_mask.bool()
        mask_f = obs_b.to(h.dtype)
        observed_values = observed_values.to(h.dtype)

        safe_obs = torch.where(obs_b, observed_values, mu)
        diff = (safe_obs - mu) * mask_f
        inv_d = mask_f / diag_var
        u_masked = u * mask_f.unsqueeze(-1)
        d_inv_u = u * inv_d.unsqueeze(-1)
        eye_r = torch.eye(r_dim, device=h.device, dtype=h.dtype).unsqueeze(0).expand(bsz, -1, -1)
        cap = eye_r + torch.bmm(u_masked.transpose(1, 2), d_inv_u)
        cap_f = cap.float()
        chol = torch.linalg.cholesky(cap_f)

        rhs = torch.bmm(d_inv_u.transpose(1, 2), diff.unsqueeze(-1))
        m_eta = torch.cholesky_solve(rhs.float(), chol).squeeze(-1).to(h.dtype)
        post_mu = mu + torch.bmm(u, m_eta.unsqueeze(-1)).squeeze(-1)
        linv_ut = torch.linalg.solve_triangular(chol, u.transpose(1, 2).float(), upper=False).to(h.dtype)
        post_var = diag_var + linv_ut.pow(2).sum(dim=1)

        post_mu = torch.where(obs_b, safe_obs, post_mu)
        post_var = torch.where(obs_b, torch.zeros_like(post_var), post_var)
        return post_mu, post_var

    def log_region_prob(
        self,
        h: torch.Tensor,
        lower: torch.Tensor,
        upper: torch.Tensor,
        active_mask: torch.Tensor | None = None,
        num_samples: int = 128,
        thompson_sample: bool = False,
        generator: torch.Generator | None = None,
    ) -> torch.Tensor:
        """Posterior predictive (marginalized) or Thompson-sampled (`w^{(s)} ~ N(w_post, Sigma_W)`) Pareto-box log-probability.

        When `thompson_sample=True`, draws a single epistemic weight vector `w^{(s)} ~ N(w_post, Sigma_W)`
        shared across all candidates in the batch—rewarding epistemic exploration across novel scaffolds/clones
        while still integrating over irreducible aleatoric assay coupling `D_theta(X) + U_theta(X) U_theta(X)^T`!
        """
        dec = self.decompose_uncertainty(h)
        diag_var = dec["diag_var"]
        l_w = self.chol_w.to(device=h.device, dtype=h.dtype)

        if thompson_sample:
            zeta = torch.randn((l_w.shape[1],), generator=generator, device=h.device, dtype=h.dtype)
            mu = dec["mu"] + torch.matmul(dec["u_epi"], zeta)
            if not self.is_coupled:
                std = torch.sqrt(diag_var)
                return _log_ndtr_interval((lower - mu) / std, (upper - mu) / std)
            u = dec["u_ale"]
        else:
            mu = dec["mu"]
            if not self.is_coupled:
                std = torch.sqrt(dec["total_var"])
                return _log_ndtr_interval((lower - mu) / std, (upper - mu) / std)
            u = dec["u_total"]

        bsz, k_dim, r_dim = u.shape
        act_b = torch.ones((bsz, k_dim), dtype=torch.bool, device=h.device) if active_mask is None else active_mask.bool()
        half = max(num_samples // 2, 1)
        gen = torch.Generator(device=h.device).manual_seed(202601)
        eps = torch.randn((half, 1, r_dim), generator=gen, device=h.device, dtype=h.dtype).expand(half, bsz, r_dim)
        eta = torch.cat([eps, -eps], dim=0)

        cond_mu = mu.unsqueeze(0) + torch.einsum("mbr,bkr->mbk", eta, u)
        std = torch.sqrt(diag_var).unsqueeze(0)
        log_p_coord = _log_ndtr_interval((lower.unsqueeze(0) - cond_mu) / std, (upper.unsqueeze(0) - cond_mu) / std)
        log_p_coord = torch.where(act_b.unsqueeze(0), log_p_coord, torch.zeros_like(log_p_coord))
        log_joint = log_p_coord.sum(dim=-1)
        return torch.logsumexp(log_joint, dim=0) - math.log(log_joint.shape[0])

    def pairwise_diff_posterior(
        self,
        h1: torch.Tensor,
        h2: torch.Tensor,
    ) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        """Exact pairwise difference posterior `Z_1 - Z_2 ~ N(delta_mu, var_ale_sum + var_epi_diff)` for AbRank.

        Returns `(delta_mu, total_diff_var, epistemic_diff_var)`. Because both candidates share the same
        weight draw `w_mu ~ N(w_post, Sigma_W)`, shared antigen uncertainty cancels in `phi(h1) - phi(h2)`.
        """
        phi1, raw1 = self.penultimate_features(h1)
        phi2, raw2 = self.penultimate_features(h2)
        w_hat = self.w_post.to(device=h1.device, dtype=h1.dtype)
        l_w = self.chol_w.to(device=h1.device, dtype=h1.dtype)
        v_sc = self.var_scale.to(device=h1.device, dtype=h1.dtype)

        var_ale1 = v_sc * torch.clamp(F.softplus(raw1[..., 1]) + self.base_head.min_var, min=self.base_head.min_var, max=self.base_head.max_var)
        var_ale2 = v_sc * torch.clamp(F.softplus(raw2[..., 1]) + self.base_head.min_var, min=self.base_head.min_var, max=self.base_head.max_var)

        d_phi = phi1 - phi2
        delta_mu = torch.matmul(d_phi, w_hat)
        epi_diff_var = torch.matmul(d_phi, l_w).pow(2).sum(dim=-1)
        total_diff_var = var_ale1 + var_ale2 + epi_diff_var
        return delta_mu, total_diff_var, epi_diff_var

    def cross_candidate_covariance(
        self,
        h1: torch.Tensor,
        h2: torch.Tensor,
    ) -> torch.Tensor:
        """Exact epistemic cross-candidate, cross-assay covariance `Cov(Z(X_i), Z(X_j) | D) = Phi(X_i) Sigma_W Phi(X_j)^T`.

        For `h1` `(N1, K, D)` and `h2` `(N2, K, D)`, returns `(N1, K, N2, K)` (or `(N1, N2)` for univariate `(N, D)`).
        """
        phi1, _ = self.penultimate_features(h1)
        phi2, _ = self.penultimate_features(h2)
        sig_w = self.sigma_w.to(device=h1.device, dtype=h1.dtype)
        if phi1.ndim == 2 and phi2.ndim == 2:
            return (phi1 @ sig_w) @ phi2.transpose(-1, -2)
        return torch.einsum("ikp,pq,jlq->ikjl", phi1, sig_w, phi2)

    @torch.no_grad()
    def online_panel_update(
        self,
        h_obs: torch.Tensor,
        y_obs: torch.Tensor,
        obs_mask: torch.Tensor | None = None,
        update_mean: bool = True,
    ) -> dict[str, float]:
        """Exact sequential Bayesian rank-update after observing partial panel(s) `(h_obs, y_obs, obs_mask)`.

        Updates `(w_post, sigma_w, chol_w)` in closed form via Woodbury precision accumulation without revisiting
        prior data, propagating information across both unmeasured assays and unmeasured candidates (Theorem 1).
        """
        device, dtype = h_obs.device, h_obs.dtype
        if h_obs.ndim == 2:
            h_3d = h_obs.unsqueeze(1)
            y_2d = y_obs.view(-1, 1)
            m_2d = torch.isfinite(y_2d) if obs_mask is None else (obs_mask.view(-1, 1).bool() & torch.isfinite(y_2d))
        else:
            h_3d = h_obs
            y_2d = y_obs
            m_2d = torch.isfinite(y_2d) if obs_mask is None else (obs_mask.bool() & torch.isfinite(y_2d))

        if h_3d.shape[0] == 0 or not bool(m_2d.any()):
            return {"trace_sigma_w": float(torch.trace(self.sigma_w).item()), "n_added": 0.0}

        sig_old = self.sigma_w.to(device=device, dtype=dtype)
        eig_v0, eig_u0 = torch.linalg.eigh(0.5 * (sig_old + sig_old.transpose(-1, -2)))
        eig_v0 = torch.clamp(eig_v0, min=1e-9)
        prec_old = (eig_u0 * (1.0 / eig_v0).unsqueeze(0)) @ eig_u0.transpose(-1, -2)
        rhs = prec_old @ self.w_post.to(device=device, dtype=dtype)

        phi, raw = self.penultimate_features(h_3d)
        v_sc = self.var_scale.to(device=device, dtype=dtype)
        diag_var = v_sc * torch.clamp(
            F.softplus(raw[..., 1]) + self.base_head.min_var,
            min=self.base_head.min_var,
            max=self.base_head.max_var,
        )
        mask_f = m_2d.to(dtype)
        safe_y = torch.where(m_2d, y_2d, torch.zeros_like(y_2d))
        inv_d = mask_f / diag_var
        phi_masked = phi * mask_f.unsqueeze(-1)
        d_inv_phi = phi * inv_d.unsqueeze(-1)

        prec_new = prec_old + torch.einsum("nkp,nkq->pq", phi_masked, d_inv_phi)
        rhs_new = rhs + torch.einsum("nkp,nk->p", d_inv_phi, safe_y)

        if self.is_coupled:
            assert isinstance(self.base_head, LowRankMVNDensityHead)
            n_s = h_3d.shape[0]
            r_dim = self.base_head.rank
            u = torch.sqrt(v_sc) * (raw[..., 2:] / math.sqrt(max(r_dim, 1)))
            u_masked = u * mask_f.unsqueeze(-1)
            d_inv_u = u * inv_d.unsqueeze(-1)
            eye_r = torch.eye(r_dim, device=device, dtype=dtype).unsqueeze(0).expand(n_s, -1, -1)
            cap = eye_r + torch.bmm(u_masked.transpose(1, 2), d_inv_u)
            chol_c = torch.linalg.cholesky(cap)

            ut_dinv_phi = torch.bmm(d_inv_u.transpose(1, 2), phi_masked)
            cinv_ut_dinv_phi = torch.cholesky_solve(ut_dinv_phi, chol_c)
            prec_new = prec_new - torch.einsum("nrp,nrq->pq", ut_dinv_phi, cinv_ut_dinv_phi)

            ut_dinv_y = torch.bmm(d_inv_u.transpose(1, 2), safe_y.unsqueeze(-1))
            cinv_ut_dinv_y = torch.cholesky_solve(ut_dinv_y, chol_c).squeeze(-1)
            rhs_new = rhs_new - torch.einsum("nrp,nr->p", ut_dinv_phi, cinv_ut_dinv_y)

        prec_sym = 0.5 * (prec_new + prec_new.transpose(-1, -2))
        eig_v, eig_u = torch.linalg.eigh(prec_sym)
        eig_v = torch.clamp(eig_v, min=max(self.prior_precision * 0.1, 1e-6))
        cov_new = (eig_u * (1.0 / eig_v).unsqueeze(0)) @ eig_u.transpose(-1, -2)

        if update_mean:
            self.w_post = (cov_new @ rhs_new).detach().clone()
        self.sigma_w = cov_new.detach().clone()
        self.chol_w = self._compute_lowrank_factor(self.sigma_w, self.epistemic_rank)
        return {"trace_sigma_w": float(torch.trace(self.sigma_w).item()), "n_added": float(m_2d.sum().item())}

    def truncation_kl_bound(
        self,
        h: torch.Tensor,
        r_trunc: int,
    ) -> tuple[torch.Tensor, torch.Tensor]:
        """Return `(exact_kl, analytical_upper_bound)` for spectral rank-`r_trunc` epistemic truncation (Theorem 1).

        Evaluates `D_KL(N(mu, Sigma_trunc) || N(mu, Sigma_exact))` and the closed-form bound
        `(||Phi(X)||_F^2 / (2 * min_k D_k(X))) * sum_{ell > r_trunc} lambda_ell(Sigma_W)`.
        """
        phi, _ = self.penultimate_features(h)
        dec = self.decompose_uncertainty(h)
        sig_w = self.sigma_w.to(device=h.device, dtype=h.dtype)
        sym_w = 0.5 * (sig_w + sig_w.transpose(-1, -2))
        eigvals, eigvecs = torch.linalg.eigh(sym_w)
        eigvals = torch.clamp(eigvals, min=1e-9)

        p_dim = eigvals.shape[0]
        r_eff = max(0, min(int(r_trunc), p_dim))
        if r_eff == p_dim:
            zeros = torch.zeros(h.shape[0], device=h.device, dtype=h.dtype)
            return zeros, zeros

        tail_sum = eigvals[: p_dim - r_eff].sum()
        l_trunc = eigvecs[:, p_dim - r_eff :] * torch.sqrt(eigvals[p_dim - r_eff :]).unsqueeze(0) if r_eff > 0 else torch.zeros((p_dim, 0), device=h.device, dtype=h.dtype)

        diag_var = dec["diag_var"]
        if self.is_coupled:
            u_ale = dec["u_ale"]
            base_cov = torch.diag_embed(diag_var) + u_ale @ u_ale.transpose(-1, -2)
        else:
            base_cov = torch.diag_embed(diag_var.unsqueeze(-1)) if diag_var.ndim == 1 else torch.diag_embed(diag_var)
            if phi.ndim == 2:
                phi = phi.unsqueeze(1)

        sig_exact = base_cov + phi @ sym_w @ phi.transpose(-1, -2)
        u_tr = phi @ l_trunc
        sig_trunc = base_cov + u_tr @ u_tr.transpose(-1, -2)

        k_dim = sig_exact.shape[-1]
        # D_KL(N(0, S_tr) || N(0, S_ex)) = 0.5 * (tr(S_ex^{-1} S_tr) - K + log det S_ex - log det S_tr)
        sol = torch.linalg.solve(sig_exact, sig_trunc)
        tr_term = torch.diagonal(sol, dim1=-2, dim2=-1).sum(dim=-1)
        _, ld_ex = torch.linalg.slogdet(sig_exact)
        _, ld_tr = torch.linalg.slogdet(sig_trunc)
        kl_exact = torch.clamp(0.5 * (tr_term - float(k_dim) + ld_ex - ld_tr), min=0.0)

        frob_sq = phi.pow(2).sum(dim=(-2, -1))
        d_min = diag_var.min(dim=-1).values if diag_var.ndim > 1 else diag_var
        upper_bound = 0.5 * (frob_sq / torch.clamp(d_min, min=1e-8)) * tail_sum
        return kl_exact, upper_bound

    def region_tv_correlation_bound(self, h: torch.Tensor) -> torch.Tensor:
        """Analytical Pinsker-Gaussian upper bound `sqrt(-0.25 * log det R(X))` on `|p_R(X) - p_ind(X)|` (Theorem 2)."""
        dec = self.decompose_uncertainty(h)
        diag_var = dec["diag_var"]
        u = dec["u_total"] if self.is_coupled else dec["u_epi"]
        sig = torch.diag_embed(diag_var) + u @ u.transpose(-1, -2)
        inv_std = torch.rsqrt(torch.clamp(torch.diagonal(sig, dim1=-2, dim2=-1), min=1e-9))
        corr = sig * inv_std.unsqueeze(-1) * inv_std.unsqueeze(-2)
        _, logdet_r = torch.linalg.slogdet(corr)
        return torch.sqrt(torch.clamp(-0.25 * logdet_r, min=0.0))

    def assay_information_gain(
        self,
        h: torch.Tensor,
        screen_mask: torch.Tensor,
        target_mask: torch.Tensor | None = None,
    ) -> torch.Tensor:
        """Exact `O(|B| r_tilde^2 + r_tilde^3)` Woodbury mutual information `I(Z_A; Z_B | X, D)` (Theorem 3).

        Uses the capacitance determinant identity:
            I(Z_A; Z_B | X, D) = 0.5 * [log det(I + M_A) + log det(I + M_B) - log det(I + M_A + M_B)],
        where `M_S = U_tilde_S^T D_S^{-1} U_tilde_S` (`r_tilde = r + r_epi`), avoiding `|A| x |A|` matrices.
        """
        dec = self.decompose_uncertainty(h)
        diag_var = dec["diag_var"]
        u = dec["u_total"] if self.is_coupled else dec["u_epi"]
        bsz, k_dim, r_dim = u.shape

        b_mask = screen_mask.bool()
        if b_mask.ndim == 1:
            b_mask = b_mask.unsqueeze(0).expand(bsz, -1)
        if target_mask is None:
            a_mask = ~b_mask
        else:
            a_mask = (target_mask.bool().unsqueeze(0).expand(bsz, -1) if target_mask.ndim == 1 else target_mask.bool()) & (~b_mask)

        inv_d = 1.0 / torch.clamp(diag_var, min=1e-9)
        u_a = u * a_mask.to(h.dtype).unsqueeze(-1)
        u_b = u * b_mask.to(h.dtype).unsqueeze(-1)
        m_a = torch.bmm(u_a.transpose(1, 2), u_a * inv_d.unsqueeze(-1))
        m_b = torch.bmm(u_b.transpose(1, 2), u_b * inv_d.unsqueeze(-1))

        eye_r = torch.eye(r_dim, device=h.device, dtype=h.dtype).unsqueeze(0).expand(bsz, -1, -1)
        _, ld_a = torch.linalg.slogdet(eye_r + m_a)
        _, ld_b = torch.linalg.slogdet(eye_r + m_b)
        _, ld_ab = torch.linalg.slogdet(eye_r + m_a + m_b)
        return torch.clamp(0.5 * (ld_a + ld_b - ld_ab), min=0.0)

    @torch.no_grad()
    def evsi_candidate_assay_score(
        self,
        h_pool: torch.Tensor,
        cand_idx: int,
        probe_mask: torch.Tensor,
        lower: torch.Tensor,
        upper: torch.Tensor,
        active_mask: torch.Tensor | None = None,
        obs_values: torch.Tensor | None = None,
        obs_mask: torch.Tensor | None = None,
        rem_costs: torch.Tensor | None = None,
        probe_cost: float = 1.0,
        cost_weight: float = 0.0,
        num_y_samples: int = 16,
        num_eta_samples: int = 32,
        seed: int = 202611,
    ) -> dict[str, float]:
        """Exact one-step Expected Value of Sample Information `EVSI(x, B)` and `EVSI(x, B) / c(B)`
        for jointly selecting candidate `x = cand_idx` and assay subset `B = probe_mask`.

        Propagates simulated outcomes `Y_{x,B} ~ q(Y_{x,B} | D)` simultaneously through:
          1. Exact within-candidate Schur conditioning on candidate `x` (aleatoric + epistemic coupling),
          2. Exact cross-candidate Kalman/Woodbury weight-posterior update on `w_mu ~ N(w_post, Sigma_W)`
             for all other candidates `x' in pool` (Theorem 1).

        Computes:
            V(D) = max_{x' in pool} [P(H_{x'} = 1 | D) - cost_weight * c_rem(x')]_+
            EVSI(x, B) = E_{Y_{x,B}}[V(D union {(x, B, Y_{x,B})})] - V(D) >= 0.
        Setting `cost_weight = 0.0` recovers `E[max_{x'} P(H_{x'}=1 | D, Y_{x,B})] - max_{x'} P(H_{x'}=1 | D)`.
        """
        device, dtype = h_pool.device, h_pool.dtype
        n_pool, k_dim, _ = h_pool.shape
        act_b = torch.ones((n_pool, k_dim), dtype=torch.bool, device=device) if active_mask is None else active_mask.bool()
        obs_b = torch.zeros((n_pool, k_dim), dtype=torch.bool, device=device) if obs_mask is None else obs_mask.bool()
        obs_v = torch.zeros((n_pool, k_dim), dtype=dtype, device=device) if obs_values is None else obs_values.to(device=device, dtype=dtype)
        b_mask = probe_mask.bool().to(device=device) & (~obs_b[cand_idx])
        b_idx = torch.nonzero(b_mask, as_tuple=False).squeeze(-1)
        if b_idx.numel() == 0:
            return {"evsi": 0.0, "evsi_per_cost": 0.0, "v0": 0.0, "v1_expected": 0.0}

        phi_all, _ = self.penultimate_features(h_pool)  # (N, K, p)
        dec = self.decompose_uncertainty(h_pool)
        mu_all = dec["mu"]  # (N, K)
        dv_all = dec["diag_var"]  # (N, K)
        u_ale_all = dec["u_ale"] if self.is_coupled else torch.zeros((n_pool, k_dim, 0), device=device, dtype=dtype)
        sig_w = self.sigma_w.to(device=device, dtype=dtype)  # (p, p)
        l_w = self.chol_w.to(device=device, dtype=dtype)  # (p, r_epi)
        u_epi_all = dec["u_epi"]  # (N, K, r_epi)
        u_tot_all = torch.cat([u_ale_all, u_epi_all], dim=-1)  # (N, K, r_tot)
        r_tot = u_tot_all.shape[-1]

        # Build CRN antithetic latent factor draws for coupled Rao-Blackwellized hit probabilities
        half_e = max(num_eta_samples // 2, 1)
        gen = torch.Generator(device=device).manual_seed(seed)
        eps_e = torch.randn((half_e, 1, r_tot), generator=gen, device=device, dtype=dtype)
        eta_crn = torch.cat([eps_e, -eps_e], dim=0)  # (M_e, 1, r_tot)

        def _hit_probs_from_factors(
            mu_in: torch.Tensor,  # (..., N, K)
            dv_in: torch.Tensor,  # (..., N, K)
            u_in: torch.Tensor,   # (..., N, K, r_eff)
            obs_mask_in: torch.Tensor,  # (..., N, K)
            obs_vals_in: torch.Tensor,  # (..., N, K)
        ) -> torch.Tensor:
            """Compute coupled hit probability P(Z_k in [L_k, U_k] for all active k) via exact Schur on observed coords."""
            orig_lead = mu_in.shape[:-2]
            flat_b = int(math.prod(orig_lead)) if orig_lead else 1
            mu_f = mu_in.reshape(flat_b * n_pool, k_dim)
            dv_f = torch.clamp(dv_in.reshape(flat_b * n_pool, k_dim), min=1e-5)
            r_eff = u_in.shape[-1]
            u_f = u_in.reshape(flat_b * n_pool, k_dim, r_eff)
            om_f = obs_mask_in.expand(*orig_lead, n_pool, k_dim).reshape(flat_b * n_pool, k_dim)
            ov_f = obs_vals_in.expand(*orig_lead, n_pool, k_dim).reshape(flat_b * n_pool, k_dim)
            lo_f = lower.expand(*orig_lead, n_pool, k_dim).reshape(flat_b * n_pool, k_dim)
            hi_f = upper.expand(*orig_lead, n_pool, k_dim).reshape(flat_b * n_pool, k_dim)
            ac_f = act_b.expand(*orig_lead, n_pool, k_dim).reshape(flat_b * n_pool, k_dim)

            # Check observed active coordinates first: deterministic pass/fail
            obs_pass = (ov_f >= lo_f) & (ov_f <= hi_f)
            failed_obs = (om_f & ac_f & (~obs_pass)).any(dim=-1)  # (flat_b*N,)

            # Condition on observed coordinates via Woodbury if any are observed
            if bool(om_f.any()) and r_eff > 0:
                mf = om_f.to(dtype)
                diff = (torch.where(om_f, ov_f, mu_f) - mu_f) * mf
                inv_d = mf / dv_f
                u_m = u_f * mf.unsqueeze(-1)
                d_inv_u = u_f * inv_d.unsqueeze(-1)
                eye_r = torch.eye(r_eff, device=device, dtype=dtype).unsqueeze(0).expand(flat_b * n_pool, -1, -1)
                cap = eye_r + torch.bmm(u_m.transpose(1, 2), d_inv_u)
                chol_c = torch.linalg.cholesky(cap)
                rhs = torch.bmm(d_inv_u.transpose(1, 2), diff.unsqueeze(-1))
                m_eta = torch.cholesky_solve(rhs, chol_c).squeeze(-1)
                mu_cond = mu_f + torch.bmm(u_f, m_eta.unsqueeze(-1)).squeeze(-1)
                # Posterior factor U_post = U @ L_C^{-T} so U_post U_post^T = U C^{-1} U^T
                linv_ut = torch.linalg.solve_triangular(chol_c, u_f.transpose(1, 2), upper=False)  # (B, r, K)
                u_cond = linv_ut.transpose(1, 2)
            else:
                mu_cond = mu_f
                u_cond = u_f

            unobs_act = ac_f & (~om_f)
            if r_eff > 0:
                eta_use = eta_crn[:, :, :r_eff]  # (M_e, 1, r_eff)
                cond_mu = mu_cond.unsqueeze(0) + torch.einsum("mjr,bkr->mbk", eta_use, u_cond)
            else:
                cond_mu = mu_cond.unsqueeze(0)
            std = torch.sqrt(dv_f).unsqueeze(0)
            lp_c = _log_ndtr_interval((lo_f.unsqueeze(0) - cond_mu) / std, (hi_f.unsqueeze(0) - cond_mu) / std)
            lp_c = torch.where(unobs_act.unsqueeze(0), lp_c, torch.zeros_like(lp_c))
            log_p = torch.logsumexp(lp_c.sum(dim=-1), dim=0) - math.log(cond_mu.shape[0])
            probs = torch.where(failed_obs, torch.zeros_like(log_p), torch.clamp(log_p.exp(), 0.0, 1.0))
            return probs.reshape(*orig_lead, n_pool)

        # Current baseline value V_0 before measuring (cand_idx, B)
        p0 = _hit_probs_from_factors(mu_all, dv_all, u_tot_all, obs_b, obs_v)  # (N,)
        if rem_costs is None:
            rc0 = torch.zeros(n_pool, device=device, dtype=dtype)
            rc1 = rc0.clone()
        else:
            rc0 = rem_costs.to(device=device, dtype=dtype)
            rc1 = rc0.clone()
            rc1[cand_idx] = torch.clamp(rc1[cand_idx] - float(probe_cost), min=0.0)
        util0 = torch.clamp(p0 - float(cost_weight) * rc0, min=0.0) if cost_weight > 0.0 else p0
        v0 = float(util0.max().item())

        # Compute exact predictive distribution of Y_{x, B} given already-observed coords O_x of candidate x
        q_dim = int(b_idx.numel())
        mu_x = mu_all[cand_idx]  # (K,)
        dv_x = dv_all[cand_idx]  # (K,)
        u_x = u_tot_all[cand_idx]  # (K, r_tot)
        sig_x = torch.diag(dv_x) + u_x @ u_x.T  # (K, K)
        ox_idx = torch.nonzero(obs_b[cand_idx], as_tuple=False).squeeze(-1)
        if ox_idx.numel() > 0:
            s_oo = sig_x[ox_idx][:, ox_idx] + 1e-6 * torch.eye(ox_idx.numel(), device=device, dtype=dtype)
            s_bo = sig_x[b_idx][:, ox_idx]
            mu_b = mu_x[b_idx] + s_bo @ torch.linalg.solve(s_oo, obs_v[cand_idx, ox_idx] - mu_x[ox_idx])
            s_bb = sig_x[b_idx][:, b_idx] - s_bo @ torch.linalg.solve(s_oo, s_bo.T)
        else:
            mu_b = mu_x[b_idx]
            s_bb = sig_x[b_idx][:, b_idx]
        s_bb = 0.5 * (s_bb + s_bb.T) + 1e-5 * torch.eye(q_dim, device=device, dtype=dtype)
        chol_bb = torch.linalg.cholesky(s_bb)

        # Antithetic draws of Y_{x, B}^{(s)}
        half_y = max(num_y_samples // 2, 1)
        xi_y = torch.randn((half_y, q_dim), generator=gen, device=device, dtype=dtype)
        xi_y = torch.cat([xi_y, -xi_y], dim=0)  # (S_y, q)
        s_y = xi_y.shape[0]
        innov = xi_y @ chol_bb.T  # (S_y, q)
        y_b_draws = mu_b.unsqueeze(0) + innov  # (S_y, q)

        # Fast exact rank-r_epi cross-candidate Kalman/Cholesky update in R^{r_epi x r_epi} (zero p x p eigh!)
        # Since Sigma_W ~ L_W L_W^T and A = U_epi(x)_B^T = L_W^T Phi_{x, B}^T in R^{r_epi x q}:
        #   Sigma_W^{new} = L_W (I - A S_{BB}^{-1} A^T) L_W^T  =>  U_epi^{new}(x') = U_epi(x') @ chol(I - A S_{BB}^{-1} A^T)
        #   Delta mu^{(s)}(x') = U_epi(x') @ (A S_{BB}^{-1} innov^{(s)})
        a_mat = u_epi_all[cand_idx, b_idx, :].T  # (r_epi, q)
        sbb_inv_at = torch.linalg.solve(s_bb, a_mat.T)  # (q, r_epi)
        r_epi = u_epi_all.shape[-1]
        m_downdate = torch.eye(r_epi, device=device, dtype=dtype) - a_mat @ sbb_inv_at
        m_downdate = 0.5 * (m_downdate + m_downdate.T)
        # Ensure strict SPD against tiny roundoff
        m_eigv, m_eigu = torch.linalg.eigh(m_downdate)
        l_m = m_eigu * torch.sqrt(torch.clamp(m_eigv, min=1e-6)).unsqueeze(0)  # (r_epi, r_epi)
        u_epi_new = torch.matmul(u_epi_all, l_m)  # (N, K, r_epi)
        u_tot_new = torch.cat([u_ale_all, u_epi_new], dim=-1)  # (N, K, r_tot)

        # Shift predictive means across ALL candidates x' in pool: (S_y, N, K)
        # gain_innov = A S_{BB}^{-1} innov^T -> (r_epi, S_y)
        gain_innov = sbb_inv_at.T @ innov.T  # (r_epi, S_y)
        mu_shifted = mu_all.unsqueeze(0) + torch.einsum("nkr,rs->snk", u_epi_all, gain_innov)  # (S_y, N, K)

        # For candidate `cand_idx`, include observed subset B directly in `obs_mask_s` & `obs_vals_s`
        # (Exact Schur conditioning inside `_hit_probs_from_factors` handles both aleatoric + epistemic coupling on `x`!)
        obs_b_s = obs_b.unsqueeze(0).expand(s_y, -1, -1).clone()
        obs_v_s = obs_v.unsqueeze(0).expand(s_y, -1, -1).clone()
        obs_b_s[:, cand_idx, b_idx] = True
        obs_v_s[:, cand_idx, b_idx] = y_b_draws
        # Keep `cand_idx` baseline mean/factors pre-Kalman so `_hit_probs_from_factors` doesn't double-count B on `cand_idx`!
        mu_shifted[:, cand_idx, :] = mu_all[cand_idx].unsqueeze(0)
        u_tot_s = u_tot_new.unsqueeze(0).expand(s_y, -1, -1, -1).clone()
        u_tot_s[:, cand_idx, :, :] = u_tot_all[cand_idx].unsqueeze(0)
        dv_s = dv_all.unsqueeze(0).expand(s_y, -1, -1)

        p1_s = _hit_probs_from_factors(mu_shifted, dv_s, u_tot_s, obs_b_s, obs_v_s)  # (S_y, N)
        util1_s = torch.clamp(p1_s - float(cost_weight) * rc1.unsqueeze(0), min=0.0) if cost_weight > 0.0 else p1_s
        v1_exp = float(util1_s.max(dim=-1).values.mean().item())
        # Exact control-variate baseline BEFORE clamping & before probe-cost reduction (removes MC Jensen noise
        # while strictly preserving the option value of aborting a failed candidate before expensive confirmation!)
        p1_mean = p1_s.mean(dim=0)
        util0_cv = torch.clamp(p1_mean - float(cost_weight) * rc0, min=0.0) if cost_weight > 0.0 else p1_mean
        v0_eff = max(v0, float(util0_cv.max().item()))
        evsi = max(v1_exp - v0_eff, 0.0)
        return {
            "evsi": evsi,
            "evsi_per_cost": evsi / max(float(probe_cost), 1e-6),
            "v0": v0_eff,
            "v1_expected": v1_exp,
        }

    @torch.no_grad()
    def exact_decision_voi_and_replica_bound(
        self,
        h_pool: torch.Tensor,
        lower: torch.Tensor,
        upper: torch.Tensor,
        cand_idx: int,
        assay_indices: list[int],
        obs_mask_pool: torch.Tensor | None = None,
        obs_vals_pool: torch.Tensor | None = None,
        active_mask: torch.Tensor | None = None,
        probe_cost: float = 1.0,
        num_y_samples: int = 32,
        num_eta_samples: int = 32,
        generator: torch.Generator | None = None,
    ) -> dict[str, float]:
        """Compute V1 exact decision-specific Value of Information (VOI) and Replica Upper Bound.

        Implements V1 Theorems `thm:region-replica-value` & `thm:region-voi-upper`:
            VOI(a) = E_{Y_a | D}[ max_x Pr(U_x = 1 | D, Y_a) ] - max_x Pr(U_x = 1 | D),
        where `a = (cand_idx, assay_indices)` is a proposed assay measurement on candidate `cand_idx`,
        observing `Y_a` updates both `cand_idx` via exact Schur complement and all other candidates
        `x != cand_idx` via the exact shared rank-`r_epi` Kalman posterior update.

        Also returns:
          - `brier_reduction`: V_Br(Y_a) = Var(p_{cand_idx}(Y_a)) <= p*(1-p) (V1 Thm `thm:region-replica-value`)
          - `voi_replica_upper_bound`: min{1 - p_0, 0.5 * sum_{i != i_0} (sqrt(g_i^2 + s_i^2) - g_i)}
            (V1 Thm `thm:region-voi-upper`), where `B = Cov(p(Y_a))`, `g_i = p_0 - p_i`, and
            `s_i^2 = B_{ii} + B_{i_0 i_0} - 2 B_{i i_0}`.
        """
        device, dtype = h_pool.device, h_pool.dtype
        n_pool, k_dim, _ = h_pool.shape
        dec = self.decompose_uncertainty(h_pool)
        mu_all = dec["mu"]
        dv_all = dec["diag_var"]
        u_ale_all = dec["u_ale"]
        u_epi_all = dec["u_epi"]
        u_tot_all = dec["u_total"]

        lo = lower.to(device=device, dtype=dtype)
        hi = upper.to(device=device, dtype=dtype)
        if lo.ndim == 1:
            lo = lo.unsqueeze(0).expand(n_pool, -1)
            hi = hi.unsqueeze(0).expand(n_pool, -1)
        act = active_mask.to(device=device, dtype=torch.bool) if active_mask is not None else torch.ones((n_pool, k_dim), dtype=torch.bool, device=device)
        if act.ndim == 1:
            act = act.unsqueeze(0).expand(n_pool, -1)
        obs_b = obs_mask_pool.to(device=device, dtype=torch.bool) if obs_mask_pool is not None else torch.zeros((n_pool, k_dim), dtype=torch.bool, device=device)
        obs_v = obs_vals_pool.to(device=device, dtype=dtype) if obs_vals_pool is not None else torch.zeros((n_pool, k_dim), dtype=dtype, device=device)

        r_tot = u_tot_all.shape[-1]
        eta_crn = torch.randn((num_eta_samples, r_tot), generator=generator, device=device, dtype=dtype)

        def _hit_probs(mu_t: torch.Tensor, dv_t: torch.Tensor, u_t: torch.Tensor, om_t: torch.Tensor, ov_t: torch.Tensor) -> torch.Tensor:
            orig_shape = mu_t.shape[:-1]
            bsz = int(math.prod(orig_shape))
            mf = mu_t.reshape(bsz, k_dim)
            df = dv_t.reshape(bsz, k_dim)
            uf = u_t.reshape(bsz, k_dim, r_tot)
            omf = om_t.reshape(bsz, k_dim)
            ovf = ov_t.reshape(bsz, k_dim)
            lo_f = lo.unsqueeze(0).expand(*orig_shape[:-1], -1, -1).reshape(bsz, k_dim) if len(orig_shape) > 1 else lo
            hi_f = hi.unsqueeze(0).expand(*orig_shape[:-1], -1, -1).reshape(bsz, k_dim) if len(orig_shape) > 1 else hi
            act_f = act.unsqueeze(0).expand(*orig_shape[:-1], -1, -1).reshape(bsz, k_dim) if len(orig_shape) > 1 else act

            has_obs = omf.any(dim=-1)
            mu_eff = mf.clone()
            dv_eff = df.clone()
            u_eff = uf.clone()
            if bool(has_obs.any()):
                idx_o = torch.where(has_obs)[0]
                for ii in idx_o.tolist():
                    o_m = omf[ii]
                    u_o = uf[ii, o_m]
                    d_o = df[ii, o_m]
                    inv_d = 1.0 / torch.clamp(d_o, min=1e-6)
                    cap = torch.eye(r_tot, device=device, dtype=dtype) + u_o.T @ (u_o * inv_d.unsqueeze(-1))
                    chol_c = torch.linalg.cholesky(cap + 1e-6 * torch.eye(r_tot, device=device, dtype=dtype))
                    diff_o = ovf[ii, o_m] - mf[ii, o_m]
                    rhs = u_o.T @ (diff_o * inv_d)
                    eta_m = torch.cholesky_solve(rhs.unsqueeze(-1), chol_c).squeeze(-1)
                    mu_eff[ii] = mf[ii] + uf[ii] @ eta_m
                    u_eff[ii] = torch.linalg.solve_triangular(chol_c, uf[ii].T, upper=False).T

            std = torch.sqrt(torch.clamp(dv_eff, min=1e-6))
            shifts = torch.einsum("bkr,mr->bmk", u_eff, eta_crn)
            a_std = (lo_f.unsqueeze(1) - mu_eff.unsqueeze(1) - shifts) / std.unsqueeze(1)
            b_std = (hi_f.unsqueeze(1) - mu_eff.unsqueeze(1) - shifts) / std.unsqueeze(1)
            lp = _log_ndtr_interval(a_std, b_std)
            obs_ok = (ovf >= lo_f) & (ovf <= hi_f)
            lp = torch.where(
                omf.unsqueeze(1),
                torch.where(obs_ok.unsqueeze(1), torch.zeros_like(lp), torch.full_like(lp, -35.0)),
                lp,
            )
            lp_sum = (lp * act_f.unsqueeze(1).to(dtype)).sum(dim=-1)
            log_p = torch.logsumexp(lp_sum, dim=-1) - math.log(float(num_eta_samples))
            return torch.exp(torch.clamp(log_p, max=0.0)).reshape(*orig_shape)

        p0_all = _hit_probs(mu_all, dv_all, u_tot_all, obs_b, obs_v)  # (N,)
        b_idx = torch.tensor(assay_indices, dtype=torch.long, device=device)
        if b_idx.numel() == 0:
            p0_max = float(p0_all.max().item())
            return {
                "voi": 0.0,
                "voi_per_cost": 0.0,
                "brier_reduction": 0.0,
                "voi_replica_upper_bound": 0.0,
                "p_max_before": p0_max,
                "p_max_after": p0_max,
            }

        mu_b = mu_all[cand_idx, b_idx]
        u_b = u_tot_all[cand_idx, b_idx, :]
        d_b = dv_all[cand_idx, b_idx]
        s_bb = torch.diag(d_b) + u_b @ u_b.T + 1e-6 * torch.eye(b_idx.numel(), device=device, dtype=dtype)
        chol_bb = torch.linalg.cholesky(s_bb)

        # Antithetic normal draws for low-variance VOI & exact replica covariance B = Cov(p(Y_a))
        half_s = max(num_y_samples // 2, 1)
        z_half = torch.randn((half_s, b_idx.numel()), generator=generator, device=device, dtype=dtype)
        z_y = torch.cat([z_half, -z_half], dim=0)
        s_y = z_y.shape[0]
        innov = z_y @ chol_bb.T  # (S_y, q)
        y_b_draws = mu_b.unsqueeze(0) + innov

        # Exact rank-r_epi Kalman downdate across ALL candidates x' != cand_idx
        a_mat = u_epi_all[cand_idx, b_idx, :].T  # (r_epi, q)
        sbb_inv_at = torch.linalg.solve(s_bb, a_mat.T)  # (q, r_epi)
        r_epi = u_epi_all.shape[-1]
        m_downdate = torch.eye(r_epi, device=device, dtype=dtype) - a_mat @ sbb_inv_at
        m_downdate = 0.5 * (m_downdate + m_downdate.T)
        m_eigv, m_eigu = torch.linalg.eigh(m_downdate)
        l_m = m_eigu * torch.sqrt(torch.clamp(m_eigv, min=1e-6)).unsqueeze(0)
        u_epi_new = torch.matmul(u_epi_all, l_m)
        u_tot_new = torch.cat([u_ale_all, u_epi_new], dim=-1)

        gain_innov = sbb_inv_at.T @ innov.T  # (r_epi, S_y)
        mu_shifted = mu_all.unsqueeze(0) + torch.einsum("nkr,rs->snk", u_epi_all, gain_innov)

        obs_b_s = obs_b.unsqueeze(0).expand(s_y, -1, -1).clone()
        obs_v_s = obs_v.unsqueeze(0).expand(s_y, -1, -1).clone()
        obs_b_s[:, cand_idx, b_idx] = True
        obs_v_s[:, cand_idx, b_idx] = y_b_draws
        mu_shifted[:, cand_idx, :] = mu_all[cand_idx].unsqueeze(0)
        u_tot_s = u_tot_new.unsqueeze(0).expand(s_y, -1, -1, -1).clone()
        u_tot_s[:, cand_idx, :, :] = u_tot_all[cand_idx].unsqueeze(0)
        dv_s = dv_all.unsqueeze(0).expand(s_y, -1, -1)

        p1_s = _hit_probs(mu_shifted, dv_s, u_tot_s, obs_b_s, obs_v_s)  # (S_y, N)
        # Tower-property-centered martingale probabilities (exact E[p1_s] = p_mean)
        p_mean = p1_s.mean(dim=0)  # (N,)
        i0 = int(torch.argmax(p_mean).item())
        p0_val = float(p_mean[i0].item())
        p_max_after = float(p1_s.max(dim=-1).values.mean().item())
        voi = max(p_max_after - p0_val, 0.0)

        # V1 Theorem `thm:region-replica-value` Brier risk reduction on `cand_idx`: Var(p_{cand_idx}(Y_a))
        dp = p1_s - p_mean.unsqueeze(0)  # (S_y, N)
        brier_red = float((dp[:, cand_idx].pow(2).mean()).item())

        # V1 Theorem `thm:region-voi-upper` exact replica-covariance upper bound:
        # s_i^2 = E[(dp_i - dp_{i_0})^2], g_i = p_0 - p_i >= 0
        g_vec = torch.clamp(p_mean[i0] - p_mean, min=0.0)
        diff_i0 = dp - dp[:, i0 : i0 + 1]
        s_sq = diff_i0.pow(2).mean(dim=0)
        mask_other = torch.ones((n_pool,), dtype=torch.bool, device=device)
        mask_other[i0] = False
        sum_bound = 0.5 * float((torch.sqrt(g_vec[mask_other].pow(2) + s_sq[mask_other]) - g_vec[mask_other]).sum().item())
        voi_ub = min(max(1.0 - p0_val, 0.0), sum_bound)

        return {
            "voi": voi,
            "voi_per_cost": voi / max(float(probe_cost), 1e-6),
            "brier_reduction": brier_red,
            "voi_replica_upper_bound": voi_ub,
            "p_max_before": p0_val,
            "p_max_after": p_max_after,
        }

    @torch.no_grad()
    def finite_sample_regret_terms(
        self,
        h_pool: torch.Tensor,
        r_trunc: int,
        num_mc_samples: int = 128,
        delta: float = 0.05,
        beta_radius: float | None = None,
        cov_est_err_kl: float = 0.0,
    ) -> dict[str, float]:
        """Compute finite-sample learned-model-to-decision regret decomposition (Theory A):
            Regret(pi_hat) <= eps_statistical + eps_posterior + eps_acquisition.

        Returns each computable term on candidate pool `h_pool` `(N, K, D)` under confidence `1 - delta`:
          - `eps_statistical`: 2 * max_x [ sqrt(0.5 * (beta^2 * max_eig(Phi_x Sigma_W Phi_x^T)/d_min + cov_est_err_kl)) ]
            via Pinsker's inequality linking high-probability Gaussian mean/covariance error to region-probability error.
          - `eps_posterior`: 2 * max_x sqrt(0.5 * KL_trunc(x; r_trunc)) from Theorem 1 spectral tail bound.
          - `eps_acquisition`: 2 * sqrt(log(2 * N / delta) / (2 * M)) finite-sample CRN Monte Carlo error bound.
        """
        n_pool = h_pool.shape[0]
        phi, _ = self.penultimate_features(h_pool)
        dec = self.decompose_uncertainty(h_pool)
        dv = dec["diag_var"]
        sig_w = self.sigma_w.to(device=h_pool.device, dtype=h_pool.dtype)
        # Posterior epistemic variance trace on each candidate
        epi_tr = torch.einsum("nkp,pq,nkq->n", phi, sig_w, phi).clamp(min=0.0)
        d_min = dv.min(dim=-1).values if dv.ndim > 1 else dv

        # Confidence ellipsoid radius beta_N(delta) for Gaussian posterior w* - w_post ~ N(0, Sigma_W)
        # Under exact Bayesian Gaussian prior, ||Sigma_W^{-1/2}(w* - w_post)||^2 ~ chi^2_p;
        # Laurent-Massart tail: P(chi^2_p >= p + 2 sqrt(p log(1/delta)) + 2 log(1/delta)) <= delta.
        # Projected onto the top effective dimension d_eff = tr(I - tau_0 Sigma_W), tighter on low-dim pools!
        if beta_radius is None:
            k_dim = phi.shape[1] if phi.ndim == 3 else 1
            log_term = math.log(max(2.0 * n_pool / max(delta, 1e-6), 2.0))
            # Per-candidate chi^2_K concentration for ||Phi_x (w* - w_post)||_{Sigma_{epi,x}^{-1}}^2
            beta_sq = float(k_dim) + 2.0 * math.sqrt(float(k_dim) * log_term) + 2.0 * log_term
        else:
            beta_sq = float(beta_radius) ** 2

        # KL(N(mu*, Sigma) || N(mu_post, Sigma)) = 0.5 * ||mu* - mu_post||_{Sigma^{-1}}^2 <= 0.5 * beta_sq * max_x (epi_tr / d_min)
        # More tightly: with probability >= 1 - delta over w* ~ N(w_post, Sigma_W), for all x in C:
        #   ||Phi_x (w* - w_post)||_{Sigma_ale(x)^{-1}}^2 <= beta_sq * max_eig(Sigma_ale(x)^{-1/2} Sigma_epi(x) Sigma_ale(x)^{-1/2})!
        # Compute exact generalized spectral ratio per candidate
        u_ale = dec["u_ale"] if self.is_coupled else None
        max_gen_kl = 0.0
        for i in range(n_pool):
            s_ale_i = torch.diag(dv[i]) + (u_ale[i] @ u_ale[i].T if u_ale is not None else 0.0)
            s_epi_i = phi[i] @ sig_w @ phi[i].T
            s_epi_i = 0.5 * (s_epi_i + s_epi_i.T)
            # Generalized Rayleigh quotient trace bound: E[||Phi(w*-w_hat)||_{S_ale^{-1}}^2] = tr(S_ale^{-1} S_epi)
            ratio_mat = torch.linalg.solve(s_ale_i, s_epi_i)
            tr_ratio = float(torch.clamp(torch.trace(ratio_mat), min=0.0).item())
            eig_max = float(torch.clamp(torch.linalg.eigvalsh(0.5 * (ratio_mat + ratio_mat.T)).max(), min=0.0).item())
            # Laurent-Massart for quadratic form of N(0, S_epi) under S_ale^{-1}: tr + 2 sqrt(tr * eig_max * log) + 2 eig_max * log
            log_t = math.log(max(2.0 * n_pool / max(delta, 1e-6), 2.0))
            q_bound = tr_ratio + 2.0 * math.sqrt(max(tr_ratio * eig_max * log_t, 0.0)) + 2.0 * eig_max * log_t
            max_gen_kl = max(max_gen_kl, 0.5 * q_bound)

        eps_stat = min(1.0, 2.0 * math.sqrt(0.5 * (max_gen_kl + max(float(cov_est_err_kl), 0.0))))

        kl_ex, kl_ub = self.truncation_kl_bound(h_pool, r_trunc=r_trunc)
        eps_post_exact = min(1.0, 2.0 * float(torch.sqrt(0.5 * kl_ex).max().item()))
        eps_post_ub = min(1.0, 2.0 * float(torch.sqrt(0.5 * kl_ub).max().item()))
        eps_acq = min(1.0, 2.0 * math.sqrt(math.log(max(2.0 * n_pool / max(delta, 1e-6), 2.0)) / (2.0 * max(num_mc_samples, 1))))

        return {
            "eps_statistical": eps_stat,
            "eps_posterior_exact_kl": eps_post_exact,
            "eps_posterior_spectral_ub": eps_post_ub,
            "eps_acquisition": eps_acq,
            "total_regret_bound": min(1.0, eps_stat + eps_post_ub + eps_acq),
            "total_regret_bound_tight": min(1.0, eps_stat + eps_post_exact + eps_acq),
        }


class SubsampledNTKRicherLaplaceHead(nn.Module):
    """Subsampled NTK-Enriched Bayesian Last Layer (Calvo-Ordonez et al., ICML 2026) for coupled POMA heads.

    Standard last-layer Laplace freezes pre-final nonlinear head layers (`net[0..2]`), potentially
    underestimating epistemic uncertainty out-of-distribution. This baseline computes full-head parameter
    Jacobians `J_theta(h_n, k) = nabla_theta mu_theta(h_n, k)` across all trainable layers of `base_head`,
    projects them onto an `m`-dimensional subsampled/orthonormal NTK feature sketch `Psi_NTK(X) in R^{K x m}`,
    and performs exact Woodbury Gauss-Newton posterior inference in that enriched NTK feature space.
    """

    def __init__(
        self,
        base_head: GaussianDensityHead | LowRankMVNDensityHead,
        ntk_dim: int = 64,
        prior_precision: float = 1.0,
        seed: int = 2026,
    ) -> None:
        super().__init__()
        self.base_head = base_head
        self.is_coupled = isinstance(base_head, LowRankMVNDensityHead)
        self.prior_precision = float(max(prior_precision, 1e-6))

        # Parameter list contributing to mean prediction: net[0] (LayerNorm), net[1] (Linear), net[3][0] (mean row)
        self._ln: nn.LayerNorm = self.base_head.net[0]  # type: ignore[assignment]
        self._l1: nn.Linear = self.base_head.net[1]  # type: ignore[assignment]
        self._l3: nn.Linear = self.base_head.net[3]  # type: ignore[assignment]

        d_in = self._l1.in_features
        d_mid = self._l1.out_features
        # Total exact mean-path parameter count: 2 * d_in (ln) + d_mid * d_in + d_mid (l1) + d_mid + 1 (l3 row 0)
        self.full_param_dim = 2 * d_in + d_mid * d_in + 2 * d_mid + 1
        self.last_layer_dim = d_mid + 1
        extra_dim = self.full_param_dim - self.last_layer_dim
        m_extra = max(0, min(max(ntk_dim - self.last_layer_dim, 0), extra_dim))
        self.ntk_dim = self.last_layer_dim + m_extra

        # Construct semi-orthogonal sketch preserving exact last-layer span + random orthonormal NTK complement!
        # By construction, span(Psi_NTK) strictly contains span(Phi_LL), guaranteeing Var_NTK >= Var_LL under matched prior!
        gen = torch.Generator().manual_seed(seed)
        if m_extra > 0:
            rand_proj = torch.randn((extra_dim, m_extra), generator=gen, dtype=self._l1.weight.dtype)
            q_extra, _ = torch.linalg.qr(rand_proj, mode="reduced")
            # Scale complement so trace matches average coordinate prior variance (Calvo-Ordonez et al., 2026)
            q_extra = q_extra * math.sqrt(extra_dim / float(m_extra))
        else:
            q_extra = torch.zeros((extra_dim, 0), dtype=self._l1.weight.dtype)
        self.register_buffer("q_extra", q_extra)
        self.register_buffer("delta_w_post", torch.zeros((self.ntk_dim,), dtype=self._l1.weight.dtype))
        init_cov = torch.eye(self.ntk_dim, dtype=self._l1.weight.dtype) / self.prior_precision
        self.register_buffer("sigma_ntk", init_cov)
        self.register_buffer("chol_ntk", PretrainAnchoredLaplaceHead._compute_lowrank_factor(init_cov, self.ntk_dim))
        self.register_buffer("var_scale", torch.ones((), dtype=self._l1.weight.dtype))

    def ntk_features(self, h: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        """Compute exact vectorized per-(candidate, assay) Jacobian features `(psi_ntk, mu_base, raw_out)` without autograd loops."""
        orig_shape = h.shape[:-1]
        d_in = h.shape[-1]
        h_flat = h.reshape(-1, d_in)  # (M, d_in)

        mean_h = h_flat.mean(dim=-1, keepdim=True)
        var_h = h_flat.var(dim=-1, unbiased=False, keepdim=True)
        inv_std = torch.rsqrt(var_h + self._ln.eps)
        h_hat = (h_flat - mean_h) * inv_std
        h_ln = h_hat * self._ln.weight + self._ln.bias
        z1 = F.linear(h_ln, self._l1.weight, self._l1.bias)  # (M, d_mid)
        psi = F.gelu(z1)  # (M, d_mid)
        raw = F.linear(psi, self._l3.weight, self._l3.bias)
        mu_base = raw[:, 0]

        # Exact analytical backprop for mu = w3_0^T GELU(W1 LN(h) + b1) + b3_0
        ones = torch.ones((h_flat.shape[0], 1), dtype=h.dtype, device=h.device)
        phi_ll = torch.cat([psi, ones], dim=-1)  # (M, d_mid + 1)

        if self.q_extra.shape[1] > 0:
            cdf_x = 0.5 * (1.0 + torch.erf(z1 / math.sqrt(2.0)))
            pdf_x = torch.exp(-0.5 * z1.pow(2)) / math.sqrt(2.0 * math.pi)
            gelu_prime = cdf_x + z1 * pdf_x  # (M, d_mid)

            g_z1 = gelu_prime * self._l3.weight[0].unsqueeze(0)  # d mu / d z1 (M, d_mid)
            j_l1_w = (g_z1.unsqueeze(-1) * h_ln.unsqueeze(1)).reshape(h_flat.shape[0], -1)
            j_l1_b = g_z1

            g_hln = g_z1 @ self._l1.weight  # (M, d_in)
            j_ln_w = g_hln * h_hat
            j_ln_b = g_hln
            j_extra = torch.cat([j_l1_w, j_l1_b, j_ln_w, j_ln_b], dim=-1)
            psi_extra = j_extra @ self.q_extra.to(device=h.device, dtype=h.dtype)
            psi_ntk = torch.cat([phi_ll, psi_extra], dim=-1)
        else:
            psi_ntk = phi_ll

        return (
            psi_ntk.reshape(*orig_shape, self.ntk_dim),
            mu_base.reshape(*orig_shape),
            raw.reshape(*orig_shape, raw.shape[-1]),
        )

    @torch.no_grad()
    def fit_laplace(
        self,
        h: torch.Tensor,
        targets: torch.Tensor,
        obs_mask: torch.Tensor | None = None,
        prior_precision: float | None = None,
        update_mean: bool = False,
        calibrate_scale: bool = False,
        ref_readouts: torch.Tensor | None = None,
    ) -> dict[str, float]:
        """Fit exact Woodbury Gauss-Newton posterior in the subsampled NTK feature space."""
        tau0 = float(prior_precision if prior_precision is not None else self.prior_precision)
        self.prior_precision = max(tau0, 1e-6)
        device, dtype = h.device, h.dtype

        if h.ndim == 2:
            h_3d = h.unsqueeze(1)
            y_2d = targets.view(-1, 1)
            m_2d = torch.isfinite(y_2d) if obs_mask is None else (obs_mask.view(-1, 1).bool() & torch.isfinite(y_2d))
        else:
            h_3d = h
            y_2d = targets
            m_2d = torch.isfinite(y_2d) if obs_mask is None else (obs_mask.bool() & torch.isfinite(y_2d))

        n_samples = h_3d.shape[0]
        scale_val = 1.0
        if calibrate_scale:
            nu0 = 8.0
            h_probe = h_3d if n_samples > 0 else ref_readouts
            if h_probe is not None and h_probe.numel() > 0:
                if h_probe.ndim == 2:
                    h_probe = h_probe.unsqueeze(1)
                _, mu_p, raw_p = self.ntk_features(h_probe)
                dv_p = torch.clamp(F.softplus(raw_p[..., 1]) + self.base_head.min_var, min=self.base_head.min_var, max=self.base_head.max_var)
                if self.is_coupled:
                    assert isinstance(self.base_head, LowRankMVNDensityHead)
                    u_p = raw_p[..., 2:] / math.sqrt(max(self.base_head.rank, 1))
                    base_tot_v = float((dv_p + u_p.pow(2).sum(-1)).mean().item())
                else:
                    base_tot_v = float(dv_p.mean().item())
                kappa0_sq = 0.85 / max(base_tot_v, 1e-3)
            else:
                kappa0_sq = 1.0
            if n_samples > 0 and bool(m_2d.any()):
                _, mu_tmp, raw_tmp = self.ntk_features(h_3d)
                dv_tmp = torch.clamp(F.softplus(raw_tmp[..., 1]) + self.base_head.min_var, min=self.base_head.min_var, max=self.base_head.max_var)
                sq_ratio = ((torch.where(m_2d, y_2d, mu_tmp) - mu_tmp).pow(2) / dv_tmp) * m_2d.to(dtype)
                n_obs_tot = float(m_2d.sum().item())
                scale_val = max(0.15, min(20.0, (nu0 * kappa0_sq + float(sq_ratio.sum().item())) / (nu0 + n_obs_tot)))
            else:
                scale_val = max(0.15, min(20.0, kappa0_sq))
        self.var_scale = torch.tensor(scale_val, device=device, dtype=dtype)

        prec = self.prior_precision * torch.eye(self.ntk_dim, device=device, dtype=dtype)
        rhs = torch.zeros((self.ntk_dim,), device=device, dtype=dtype)

        if n_samples > 0 and bool(m_2d.any()):
            psi_ntk, mu_base, raw = self.ntk_features(h_3d)
            diag_var = self.var_scale * torch.clamp(
                F.softplus(raw[..., 1]) + self.base_head.min_var,
                min=self.base_head.min_var,
                max=self.base_head.max_var,
            )
            mask_f = m_2d.to(dtype)
            res_y = torch.where(m_2d, y_2d - mu_base, torch.zeros_like(y_2d))
            inv_d = mask_f / diag_var
            psi_masked = psi_ntk * mask_f.unsqueeze(-1)
            d_inv_psi = psi_ntk * inv_d.unsqueeze(-1)

            prec = prec + torch.einsum("nkp,nkq->pq", psi_masked, d_inv_psi)
            rhs = rhs + torch.einsum("nkp,nk->p", d_inv_psi, res_y)

            if self.is_coupled:
                assert isinstance(self.base_head, LowRankMVNDensityHead)
                r_dim = self.base_head.rank
                u = torch.sqrt(self.var_scale) * (raw[..., 2:] / math.sqrt(max(r_dim, 1)))
                u_masked = u * mask_f.unsqueeze(-1)
                d_inv_u = u * inv_d.unsqueeze(-1)
                eye_r = torch.eye(r_dim, device=device, dtype=dtype).unsqueeze(0).expand(n_samples, -1, -1)
                chol_c = torch.linalg.cholesky((eye_r + torch.bmm(u_masked.transpose(1, 2), d_inv_u)).float())

                ut_dinv_psi = torch.bmm(d_inv_u.transpose(1, 2), psi_masked)
                cinv_ut_dinv_psi = torch.cholesky_solve(ut_dinv_psi.float(), chol_c).to(dtype)
                prec = prec - torch.einsum("nrp,nrq->pq", ut_dinv_psi, cinv_ut_dinv_psi)

                ut_dinv_y = torch.bmm(d_inv_u.transpose(1, 2), res_y.unsqueeze(-1))
                cinv_ut_dinv_y = torch.cholesky_solve(ut_dinv_y.float(), chol_c).squeeze(-1).to(dtype)
                rhs = rhs - torch.einsum("nrp,nr->p", ut_dinv_psi, cinv_ut_dinv_y)

        prec_sym = 0.5 * (prec + prec.transpose(-1, -2))
        eig_v, eig_u = torch.linalg.eigh(prec_sym)
        eig_v = torch.clamp(eig_v, min=max(self.prior_precision * 0.1, 1e-6))
        cov_ntk = (eig_u * (1.0 / eig_v).unsqueeze(0)) @ eig_u.transpose(-1, -2)

        self.delta_w_post = (cov_ntk @ rhs).detach().clone() if update_mean else torch.zeros_like(rhs)
        self.sigma_ntk = cov_ntk.detach().clone()
        self.chol_ntk = PretrainAnchoredLaplaceHead._compute_lowrank_factor(self.sigma_ntk, self.ntk_dim)
        return {"trace_sigma_ntk": float(torch.trace(self.sigma_ntk).item()), "ntk_dim": float(self.ntk_dim)}

    def decompose_uncertainty(self, h: torch.Tensor) -> dict[str, torch.Tensor]:
        """Decompose linearized NTK posterior predictive into mean, aleatoric, and NTK epistemic components."""
        psi_ntk, mu_base, raw = self.ntk_features(h)
        dw = self.delta_w_post.to(device=h.device, dtype=h.dtype)
        l_w = self.chol_ntk.to(device=h.device, dtype=h.dtype)
        v_sc = self.var_scale.to(device=h.device, dtype=h.dtype)

        mu = mu_base + torch.matmul(psi_ntk, dw)
        diag_var = v_sc * torch.clamp(
            F.softplus(raw[..., 1]) + self.base_head.min_var,
            min=self.base_head.min_var,
            max=self.base_head.max_var,
        )
        u_epi = torch.matmul(psi_ntk, l_w)
        epi_var = u_epi.pow(2).sum(dim=-1)
        if self.is_coupled:
            assert isinstance(self.base_head, LowRankMVNDensityHead)
            u_ale = torch.sqrt(v_sc) * (raw[..., 2:] / math.sqrt(max(self.base_head.rank, 1)))
            return {
                "mu": mu,
                "diag_var": diag_var,
                "aleatoric_var": diag_var + u_ale.pow(2).sum(dim=-1),
                "epistemic_var": epi_var,
                "total_var": diag_var + u_ale.pow(2).sum(dim=-1) + epi_var,
                "u_ale": u_ale,
                "u_epi": u_epi,
                "u_total": torch.cat([u_ale, u_epi], dim=-1),
            }
        return {
            "mu": mu,
            "diag_var": diag_var,
            "aleatoric_var": diag_var,
            "epistemic_var": epi_var,
            "total_var": diag_var + epi_var,
            "u_epi": u_epi,
        }

    def log_prob_masked(
        self,
        h: torch.Tensor,
        target: torch.Tensor,
        obs_mask: torch.Tensor | None = None,
        normalize_by_count: bool = True,
    ) -> torch.Tensor:
        """Exact Woodbury joint predictive log-density under subsampled NTK-enriched posterior."""
        dec = self.decompose_uncertainty(h)
        mu, diag_var = dec["mu"], dec["diag_var"]
        u = dec["u_total"] if self.is_coupled else dec["u_epi"]
        bsz, k_dim, r_dim = u.shape
        obs_b = torch.ones((bsz, k_dim), dtype=torch.bool, device=h.device) if obs_mask is None else obs_mask.bool()
        mask_f = obs_b.to(h.dtype)
        target = target.to(h.dtype)
        safe_target = torch.where(obs_b, target, mu)
        diff = (safe_target - mu) * mask_f
        inv_d = mask_f / diag_var
        u_masked = u * mask_f.unsqueeze(-1)
        d_inv_u = u * inv_d.unsqueeze(-1)
        eye_r = torch.eye(r_dim, device=h.device, dtype=h.dtype).unsqueeze(0).expand(bsz, -1, -1)
        chol = torch.linalg.cholesky((eye_r + torch.bmm(u_masked.transpose(1, 2), d_inv_u)).float())
        logdet_sigma = (torch.log(diag_var) * mask_f).sum(dim=-1) + 2.0 * torch.diagonal(chol, dim1=-2, dim2=-1).log().sum(dim=-1).to(h.dtype)
        quad_d = (diff.pow(2) * inv_d).sum(dim=-1)
        proj = torch.bmm(d_inv_u.transpose(1, 2), diff.unsqueeze(-1))
        solved = torch.cholesky_solve(proj.float(), chol).to(h.dtype)
        mahal = torch.clamp(quad_d - (proj * solved).sum(dim=(1, 2)), min=0.0)
        counts = mask_f.sum(dim=-1)
        lp = -0.5 * (mahal + logdet_sigma + counts * math.log(2.0 * math.pi))
        if normalize_by_count:
            lp = lp / torch.clamp(counts, min=1.0)
        return torch.where(counts > 0, lp, torch.zeros_like(lp))

    def pairwise_diff_posterior(
        self,
        h1: torch.Tensor,
        h2: torch.Tensor,
    ) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        """Exact pairwise difference posterior in NTK feature space `(delta_mu, total_diff_var, epi_diff_var)`."""
        psi1, mu1, raw1 = self.ntk_features(h1)
        psi2, mu2, raw2 = self.ntk_features(h2)
        dw = self.delta_w_post.to(device=h1.device, dtype=h1.dtype)
        l_w = self.chol_ntk.to(device=h1.device, dtype=h1.dtype)
        v_sc = self.var_scale.to(device=h1.device, dtype=h1.dtype)
        var_ale1 = v_sc * torch.clamp(F.softplus(raw1[..., 1]) + self.base_head.min_var, min=self.base_head.min_var, max=self.base_head.max_var)
        var_ale2 = v_sc * torch.clamp(F.softplus(raw2[..., 1]) + self.base_head.min_var, min=self.base_head.min_var, max=self.base_head.max_var)
        d_psi = psi1 - psi2
        delta_mu = (mu1 - mu2) + torch.matmul(d_psi, dw)
        epi_diff_var = torch.matmul(d_psi, l_w).pow(2).sum(dim=-1)
        return delta_mu, var_ale1 + var_ale2 + epi_diff_var, epi_diff_var


def apply_covariance_shrinkage(
    cov: object,
    lam: float | object,
) -> object:
    """Apply convex covariance shrinkage `Sigma_lam(x) = (1 - lam(x)) diag(Sigma(x)) + lam(x) Sigma(x)`.

    Strictly preserves marginal variances `diag(Sigma_lam) == diag(Sigma)` and guarantees positive
    definiteness for all `lam in [0, 1]`. Works on `(K, K)` or `(N, K, K)` NumPy arrays.
    """
    import numpy as np

    c = np.asarray(cov, dtype=np.float64)
    c = 0.5 * (c + np.swapaxes(c, -1, -2))
    lam_arr = np.clip(np.asarray(lam, dtype=np.float64), 0.0, 1.0)
    if c.ndim == 2:
        d = np.diag(np.maximum(np.diag(c), 1e-8))
        return (1.0 - float(lam_arr)) * d + float(lam_arr) * c
    diag_vals = np.maximum(np.diagonal(c, axis1=-2, axis2=-1), 1e-8)
    d = np.zeros_like(c)
    idx = np.arange(c.shape[-1])
    d[:, idx, idx] = diag_vals
    w = lam_arr.reshape(-1, 1, 1) if lam_arr.ndim >= 1 else float(lam_arr)
    out = (1.0 - w) * d + w * c
    return 0.5 * (out + np.swapaxes(out, -1, -2))


class AdaptiveCovarianceShrinkage:
    """Validation-fitted input-dependent covariance shrinkage `lambda(x) in [0, 1]`.

    Learns when to trust learned cross-assay covariance (`lambda(x) -> 1`) versus falling back
    to marginal predictions (`lambda(x) -> 0`) strictly from internal training/validation splits
    (zero held-out or disagreement-set leakage) using a proper scoring rule (masked MVN Joint NLL).
    """

    def __init__(self, l2_reg: float = 0.25, mode: str = "adaptive_logistic") -> None:
        self.l2_reg = float(max(l2_reg, 1e-6))
        self.mode = mode  # "global" | "distance_monotone" | "adaptive_logistic"
        self.feat_mean: object | None = None
        self.feat_std: object | None = None
        self.weights: object | None = None
        self.global_lam: float = 1.0

    @staticmethod
    def _masked_mvn_nll_vec(
        y_val: object,
        obs_val: object,
        mu_val: object,
        cov_val: object,
    ) -> float:
        import numpy as np

        y = np.asarray(y_val, dtype=np.float64)
        m = np.asarray(obs_val, dtype=bool)
        mu = np.asarray(mu_val, dtype=np.float64)
        cov = np.asarray(cov_val, dtype=np.float64)
        total = 0.0
        cnt = 0
        for i in range(len(y)):
            idx = np.where(m[i])[0]
            if len(idx) < 2:
                continue
            ci = 0.5 * (cov[i][np.ix_(idx, idx)] + cov[i][np.ix_(idx, idx)].T) + 1e-4 * np.eye(len(idx))
            diff = y[i, idx] - mu[i, idx]
            sgn, ld = np.linalg.slogdet(ci)
            if sgn <= 0:
                continue
            quad = float(diff @ np.linalg.solve(ci, diff))
            total += min(0.5 * (quad + float(ld) + len(idx) * math.log(2.0 * math.pi)) / len(idx), 15.0)
            cnt += 1
        return total / max(cnt, 1)

    def fit(
        self,
        features_val: object,
        y_val: object,
        obs_val: object,
        mu_val: object,
        cov_val: object,
        cond_cols: list[int] | None = None,
        targ_cols: list[int] | None = None,
        cond_weight: float = 0.5,
    ) -> dict[str, float]:
        """Fit shrinkage parameters strictly on internal validation predictions `(mu_val, cov_val)`."""
        import numpy as np
        from scipy.optimize import minimize

        x = np.asarray(features_val, dtype=np.float64)
        if x.ndim == 1:
            x = x[:, None]
        self.feat_mean = x.mean(axis=0, keepdims=True)
        self.feat_std = np.maximum(x.std(axis=0, keepdims=True), 1e-5)
        xz = np.clip((x - self.feat_mean) / self.feat_std, -4.0, 4.0)

        y = np.asarray(y_val, dtype=np.float64)
        m = np.asarray(obs_val, dtype=bool)
        mu = np.asarray(mu_val, dtype=np.float64)
        cov = np.asarray(cov_val, dtype=np.float64)

        def _score_lams(lams: np.ndarray) -> float:
            c_s = apply_covariance_shrinkage(cov, lams)
            jnll = self._masked_mvn_nll_vec(y, m, mu, c_s)
            if cond_cols is None or targ_cols is None or cond_weight <= 0.0:
                return jnll
            # Add Schur conditional NLL on validation split so shrinkage rewards real conditional coupling!
            cnll_tot = 0.0
            cnll_cnt = 0
            for i in range(len(y)):
                ob_c = [j for j in cond_cols if m[i, j]]
                ob_t = [j for j in targ_cols if m[i, j]]
                if not ob_c or not ob_t:
                    continue
                ci = c_s[i]
                s_cc = 0.5 * (ci[np.ix_(ob_c, ob_c)] + ci[np.ix_(ob_c, ob_c)].T) + 1e-4 * np.eye(len(ob_c))
                s_tc = ci[np.ix_(ob_t, ob_c)]
                s_tt = ci[np.ix_(ob_t, ob_t)]
                sol = np.linalg.solve(s_cc, y[i, ob_c] - mu[i, ob_c])
                mu_t = mu[i, ob_t] + s_tc @ sol
                s_post = s_tt - s_tc @ np.linalg.solve(s_cc, s_tc.T)
                s_post = 0.5 * (s_post + s_post.T) + 1e-4 * np.eye(len(ob_t))
                diff_t = y[i, ob_t] - mu_t
                sgn, ld = np.linalg.slogdet(s_post)
                if sgn <= 0:
                    continue
                cnll_tot += min(0.5 * (float(diff_t @ np.linalg.solve(s_post, diff_t)) + float(ld) + len(ob_t) * math.log(2.0 * math.pi)) / len(ob_t), 15.0)
                cnll_cnt += 1
            cnll = cnll_tot / max(cnll_cnt, 1)
            return (1.0 - cond_weight) * jnll + cond_weight * cnll

        # First find best global lambda on dense grid [0, 1]
        grid = np.linspace(0.0, 1.0, 21)
        g_scores = [_score_lams(np.full(len(y), float(g))) for g in grid]
        best_idx = int(np.argmin(g_scores))
        self.global_lam = float(grid[best_idx])

        if self.mode == "global":
            return {"val_score_indep": float(g_scores[0]), "val_score_full": float(g_scores[-1]), "val_score_fitted": float(g_scores[best_idx]), "global_lam": self.global_lam}

        init_b0 = math.log(max(self.global_lam, 0.05) / max(1.0 - self.global_lam, 0.05))
        if self.mode == "distance_monotone":
            # Feature 0 is distance from training lineage: enforce non-positive slope w_d <= 0 (higher distance -> smaller lambda)
            def _obj_dist(p: np.ndarray) -> float:
                b0, raw_s = float(p[0]), float(p[1])
                slope = -math.log1p(math.exp(min(raw_s, 20.0)))
                logits = np.clip(b0 + slope * xz[:, 0], -12.0, 12.0)
                lams = 1.0 / (1.0 + np.exp(-logits))
                return _score_lams(lams) + self.l2_reg * 0.05 * (b0 * b0 + slope * slope)

            res = minimize(_obj_dist, np.array([init_b0, -1.0]), method="Nelder-Mead", options={"maxiter": 90})
            self.weights = np.asarray(res.x, dtype=np.float64)
            lams_fit = self.predict_lambda(x)
            return {
                "val_score_indep": float(g_scores[0]),
                "val_score_full": float(g_scores[-1]),
                "val_score_fitted": float(_score_lams(lams_fit)),
                "global_lam": self.global_lam,
                "mean_val_lam": float(np.mean(lams_fit)),
            }

        # General logistic gate over all standardized uncertainty/OOD features
        d_f = xz.shape[1]
        p0 = np.zeros(d_f + 1, dtype=np.float64)
        p0[0] = init_b0

        def _obj_log(p: np.ndarray) -> float:
            logits = np.clip(p[0] + xz @ p[1:], -12.0, 12.0)
            lams = 1.0 / (1.0 + np.exp(-logits))
            return _score_lams(lams) + self.l2_reg * 0.02 * float(np.sum(p[1:] ** 2))

        res = minimize(_obj_log, p0, method="Powell", options={"maxiter": 80, "ftol": 1e-4})
        self.weights = np.asarray(res.x, dtype=np.float64)
        lams_fit = self.predict_lambda(x)
        return {
            "val_score_indep": float(g_scores[0]),
            "val_score_full": float(g_scores[-1]),
            "val_score_fitted": float(_score_lams(lams_fit)),
            "global_lam": self.global_lam,
            "mean_val_lam": float(np.mean(lams_fit)),
        }

    def predict_lambda(self, features: object) -> object:
        import numpy as np

        x = np.asarray(features, dtype=np.float64)
        if x.ndim == 1:
            x = x[:, None]
        if self.mode == "global" or self.weights is None:
            return np.full(len(x), self.global_lam, dtype=np.float64)
        xz = np.clip((x - self.feat_mean) / self.feat_std, -4.0, 4.0)
        w = np.asarray(self.weights, dtype=np.float64)
        if self.mode == "distance_monotone":
            slope = -math.log1p(math.exp(min(float(w[1]), 20.0)))
            logits = np.clip(float(w[0]) + slope * xz[:, 0], -12.0, 12.0)
            return 1.0 / (1.0 + np.exp(-logits))
        logits = np.clip(float(w[0]) + xz @ w[1:], -12.0, 12.0)
        return 1.0 / (1.0 + np.exp(-logits))

    def transform(self, features: object, cov: object) -> tuple[object, object]:
        lams = self.predict_lambda(features)
        return apply_covariance_shrinkage(cov, lams), lams


def v47_decision_local_certificate(
    action_means: object,
    action_cov: object,
    local_slack: float | object = 0.0,
    alpha: float = 0.10,
    top_m: int = 8,
) -> dict[str, float | int | bool]:
    """V47 Decision-Local Post-Selection Certificate (pairwise differential uncertainty).

    Given posterior utility means `u_hat in R^N` and posterior covariance `B in R^{N x N}` over
    competing actions (e.g., candidates or `(candidate, assay)` pairs), focuses strictly on the
    selected action `i* = argmax_i u_hat[i]` against its top-`M` contenders using exact pairwise
    differential variance `sigma_Delta^2(i*, j) = B_{i*,i*} + B_{j,j} - 2 B_{i*,j}` (which cancels
    shared epistemic error!). Returns:
      - `decision_local_regret_ub`: exact Gaussian expected-suboptimality union bound + local slack
        `sum_{j != i*} [sigma_j phi(Delta_j / sigma_j) - Delta_j Phi(-Delta_j / sigma_j)] + max_j slack_j`
      - `runner_up_gap`: `u_hat[i*] - u_hat[j_2]`
      - `runner_up_diff_std`: `sigma_Delta(i*, j_2)`
      - `runner_up_sep_prob`: `P(U_{i*} > U_{j_2} | D)` accounting for local slack
      - `union_prob_optimal`: lower bound on `P(i* is optimal among top-M | D)`
      - `certified_optimal`: `bool(union_prob_optimal >= 1 - alpha)`
    """
    import numpy as np
    from scipy.stats import norm as sp_norm

    u = np.asarray(action_means, dtype=np.float64).reshape(-1)
    b = np.asarray(action_cov, dtype=np.float64)
    n = len(u)
    if n <= 1:
        return {
            "selected_idx": 0,
            "runner_up_idx": 0,
            "runner_up_gap": 0.0,
            "runner_up_diff_std": 0.0,
            "runner_up_sep_prob": 1.0,
            "union_prob_optimal": 1.0,
            "decision_local_regret_ub": float(np.max(local_slack)) if np.ndim(local_slack) else float(local_slack),
            "certified_optimal": True,
        }
    order = np.argsort(-u)
    i_star = int(order[0])
    rivals = [int(j) for j in order[1 : min(n, max(2, top_m + 1))]]
    j_2 = rivals[0]

    slack_arr = np.broadcast_to(np.asarray(local_slack, dtype=np.float64), (n,))
    regret_terms = []
    fail_probs = []
    runner_gap = float(u[i_star] - u[j_2])
    runner_std = 0.0
    runner_sep = 1.0

    for idx_r, j in enumerate(rivals):
        gap = max(float(u[i_star] - u[j]), 0.0)
        var_diff = max(float(b[i_star, i_star] + b[j, j] - 2.0 * b[i_star, j]), 0.0)
        sd_diff = math.sqrt(var_diff)
        sl_j = max(float(slack_arr[i_star]) + float(slack_arr[j]), 0.0)
        eff_gap = gap - sl_j
        if sd_diff <= 1e-12:
            e_loss = max(-eff_gap, 0.0)
            p_fail = 0.0 if eff_gap > 0.0 else 1.0
        else:
            z = eff_gap / sd_diff
            e_loss = max(sd_diff * float(sp_norm.pdf(z)) - eff_gap * float(sp_norm.cdf(-z)), 0.0)
            p_fail = float(sp_norm.cdf(-z))
        regret_terms.append(e_loss)
        fail_probs.append(p_fail)
        if idx_r == 0:
            runner_std = sd_diff
            runner_sep = 1.0 - p_fail

    regret_ub = float(min(1.0, sum(regret_terms)))
    union_opt = float(max(0.0, 1.0 - sum(fail_probs)))
    return {
        "selected_idx": i_star,
        "runner_up_idx": j_2,
        "runner_up_gap": runner_gap,
        "runner_up_diff_std": runner_std,
        "runner_up_sep_prob": runner_sep,
        "union_prob_optimal": union_opt,
        "decision_local_regret_ub": regret_ub,
        "certified_optimal": bool(union_opt >= 1.0 - float(alpha)),
    }



class HurdleContinuousDensityHead(nn.Module):
    """Zero-inflated / hurdle continuous density head for sparse non-negative measurements (y >= 0).

    Models each coordinate as an exact mixed discrete-continuous hurdle distribution:
      - Point mass at zero / nondetection: P(Y = 0 | h) = 1 - p_nz(h), where p_nz = sigmoid(logit_nz)
      - Positive continuous slab on (0, inf): positive-truncated Gaussian N_+(y; mu(h), var(h))
        with exact normalizer Z = Phi(mu / sigma), integrating to 1 over y > 0.
    """

    def __init__(
        self,
        hidden_dim: int,
        min_var: float = 1e-2,
        max_var: float = 4.0,
        zero_thresh: float = 1e-6,
    ) -> None:
        super().__init__()
        self.net = nn.Sequential(
            nn.LayerNorm(hidden_dim),
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.GELU(),
            nn.Linear(hidden_dim // 2, 3),
        )
        self.min_var = min_var
        self.max_var = max_var
        self.zero_thresh = zero_thresh

    def forward(self, h: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        """Return (logit_nz, mu_pos, var_pos) each of shape (...,)."""
        raw = self.net(h)
        logit_nz = raw[..., 0]
        mu_pos = F.softplus(raw[..., 1])
        var_pos = torch.clamp(F.softplus(raw[..., 2]) + self.min_var, min=self.min_var, max=self.max_var)
        return logit_nz, mu_pos, var_pos

    def expected_value(self, h: torch.Tensor) -> torch.Tensor:
        """Expected intensity E[Y | h] = p_nz * E[Y | Y > 0, h]."""
        logit_nz, mu_pos, var_pos = self.forward(h)
        p_nz = torch.sigmoid(logit_nz)
        sd = torch.sqrt(var_pos)
        alpha = -mu_pos / sd
        z_norm = torch.clamp(1.0 - _gaussian_cdf(alpha), min=1e-6)
        phi = torch.exp(-0.5 * alpha.pow(2)) / math.sqrt(2.0 * math.pi)
        e_pos = mu_pos + sd * (phi / z_norm)
        return p_nz * e_pos

    def log_prob(
        self,
        h: torch.Tensor,
        target: torch.Tensor,
        mask: torch.Tensor | None = None,
        normalize_by_count: bool = True,
    ) -> torch.Tensor:
        """Exact observed-data mixed log-likelihood per sample `(B,)`."""
        logit_nz, mu_pos, var_pos = self.forward(h)
        sd = torch.sqrt(var_pos)
        is_zero = target <= self.zero_thresh

        log_p_zero = F.logsigmoid(-logit_nz)
        log_p_nz = F.logsigmoid(logit_nz)
        # Positive-truncated Gaussian log-density: log N(y; mu, var) - log Phi(mu / sd)
        log_gauss = -0.5 * ((target - mu_pos).pow(2) / var_pos + torch.log(var_pos) + math.log(2.0 * math.pi))
        log_z = torch.log(torch.clamp(_gaussian_cdf(mu_pos / sd), min=1e-6))
        log_p_pos = log_p_nz + log_gauss - log_z

        lp_elem = torch.where(is_zero, log_p_zero, log_p_pos)
        if mask is not None:
            m = mask.float()
            total = (lp_elem * m).sum(dim=-1)
            return total / torch.clamp(m.sum(dim=-1), min=1.0) if normalize_by_count else total
        return lp_elem.mean(dim=-1) if normalize_by_count else lp_elem.sum(dim=-1)


class CoupledGMMDensityHead(nn.Module):
    """Mixture of coupled low-rank multivariate Gaussians with exact analytical conditioning & feasibility.

    Represents:
        q_theta(z | x) = sum_{m=1}^M pi_m(x) * N(z; mu_m(x), diag(d_m(x)) + U_m(x) U_m(x)^T)

    Retains:
      1. Exact O(|S| r^2 + r^3) Woodbury + Matrix Determinant Lemma log-density under arbitrary masks.
      2. Exact analytical Bayesian conditioning updating BOTH component posteriors (mu_{m,u|o}, Sigma_{m,u|o})
         AND posterior mixture weights pi_tilde_m(x, z_o) proportional to pi_m(x) N(z_o; mu_{m,o}, Sigma_{m,oo}).
      3. Tractable multimodal feasibility r(x) = sum_m pi_m(x) r_m(x) via Rao-Blackwellized factor integration.
    """

    def __init__(
        self,
        hidden_dim: int,
        num_components: int = 3,
        rank: int = 4,
        min_var: float = 2e-2,
        max_var: float = 16.0,
        u_scale: float = 0.5,
    ) -> None:
        super().__init__()
        self.hidden_dim = hidden_dim
        self.num_components = num_components
        self.rank = rank
        self.min_var = min_var
        self.max_var = max_var
        self.u_scale = u_scale

        self.pi_net = nn.Sequential(
            nn.LayerNorm(hidden_dim),
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.GELU(),
            nn.Linear(hidden_dim // 2, num_components),
        )
        self.comp_net = nn.Sequential(
            nn.LayerNorm(hidden_dim),
            nn.Linear(hidden_dim, hidden_dim),
            nn.GELU(),
            nn.Linear(hidden_dim, num_components * (2 + rank)),
        )

    def forward(
        self,
        h: torch.Tensor,
    ) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
        """Return `(log_pi, mu, diag_var, U)` with shapes `(B, M)`, `(B, M, K)`, `(B, M, K)`, `(B, M, K, r)`."""
        bsz, k_dim, _ = h.shape
        m_dim = self.num_components
        r_dim = self.rank

        h_pool = h.mean(dim=1)  # (B, H)
        log_pi = F.log_softmax(self.pi_net(h_pool), dim=-1)  # (B, M)

        raw = self.comp_net(h).view(bsz, k_dim, m_dim, 2 + r_dim).permute(0, 2, 1, 3)  # (B, M, K, 2+r)
        mu = raw[..., 0]  # (B, M, K)
        diag_var = torch.clamp(F.softplus(raw[..., 1]) + self.min_var, min=self.min_var, max=self.max_var)
        u_mat = raw[..., 2:] * self.u_scale  # (B, M, K, r)
        return log_pi, mu, diag_var, u_mat

    @staticmethod
    def _component_log_prob_woodbury(
        mu: torch.Tensor,
        diag_var: torch.Tensor,
        u_mat: torch.Tensor,
        target: torch.Tensor,
        mask: torch.Tensor | None = None,
    ) -> torch.Tensor:
        """Exact unnormalized component log-density `(B, M)` via Woodbury + Matrix Determinant Lemma."""
        # mu, diag_var: (B, M, K); u_mat: (B, M, K, r); target: (B, K); mask: (B, K) bool
        bsz, m_dim, k_dim, r_dim = u_mat.shape
        if mask is None:
            m_f = torch.ones((bsz, 1, k_dim), dtype=mu.dtype, device=mu.device)
        else:
            m_f = mask.to(dtype=mu.dtype).unsqueeze(1)  # (B, 1, K)

        diff = (target.unsqueeze(1) - mu) * m_f  # (B, M, K)
        safe_var = torch.where(m_f > 0.5, diag_var, torch.ones_like(diag_var))
        inv_d = m_f / safe_var  # (B, M, K)
        u_m = u_mat * m_f.unsqueeze(-1)  # (B, M, K, r)

        # Capacitance matrix M = I_r + U^T D^{-1} U : (B, M, r, r)
        u_scaled = u_m * inv_d.unsqueeze(-1)  # (B, M, K, r)
        eye = torch.eye(r_dim, dtype=mu.dtype, device=mu.device).view(1, 1, r_dim, r_dim)
        cap = eye + torch.einsum("bmkr,bmks->bmrs", u_m, u_scaled)
        chol = torch.linalg.cholesky(cap + 1e-5 * eye)  # (B, M, r, r)

        log_det_d = (torch.log(safe_var) * m_f).sum(dim=-1)  # (B, M)
        log_det_cap = 2.0 * torch.log(torch.diagonal(chol, dim1=-2, dim2=-1)).sum(dim=-1)  # (B, M)
        log_det = log_det_d + log_det_cap

        # Quadratic form: diff^T D^{-1} diff - (U^T D^{-1} diff)^T M^{-1} (U^T D^{-1} diff)
        quad_d = (diff.pow(2) * inv_d).sum(dim=-1)  # (B, M)
        v_vec = torch.einsum("bmkr,bmk->bmr", u_scaled, diff).unsqueeze(-1)  # (B, M, r, 1)
        solved = torch.cholesky_solve(v_vec, chol).squeeze(-1)  # (B, M, r)
        quad_corr = (v_vec.squeeze(-1) * solved).sum(dim=-1)  # (B, M)
        quad = torch.clamp(quad_d - quad_corr, min=0.0)

        n_obs = m_f.sum(dim=-1)  # (B, 1)
        return -0.5 * (n_obs * math.log(2.0 * math.pi) + log_det + quad)

    def log_prob_masked(
        self,
        h: torch.Tensor,
        target: torch.Tensor,
        mask: torch.Tensor | None = None,
        normalize_by_count: bool = True,
    ) -> torch.Tensor:
        """Exact mixture log-density `(B,)` over observed coordinates `mask`."""
        log_pi, mu, diag_var, u_mat = self.forward(h)
        comp_lp = self._component_log_prob_woodbury(mu, diag_var, u_mat, target, mask=mask)  # (B, M)
        total_lp = torch.logsumexp(log_pi + comp_lp, dim=-1)  # (B,)
        if not normalize_by_count:
            return total_lp
        if mask is None:
            denom = float(target.shape[-1])
            return total_lp / max(denom, 1.0)
        return total_lp / torch.clamp(mask.float().sum(dim=-1), min=1.0)

    def conditional_posterior(
        self,
        h: torch.Tensor,
        target: torch.Tensor,
        obs_mask: torch.Tensor,
    ) -> dict[str, torch.Tensor]:
        """Exact analytical Bayesian conditioning on observed coordinates `obs_mask (B, K)`.

        Updates BOTH:
          - Posterior mixture weights `post_log_pi (B, M)` via Bayes' rule on `z_o`
          - Component conditional parameters `(post_mu (B, M, K), post_diag_var (B, M, K), post_u (B, M, K, r))`
            such that on unobserved coordinates `u = ~obs_mask`, each component posterior is
            `N(post_mu_m, diag(post_diag_var_m) + post_u_m post_u_m^T)` exactly!
        Also returns mixture summary moments `(mix_mean, mix_var)` of shape `(B, K)`.
        """
        log_pi, mu, diag_var, u_mat = self.forward(h)
        bsz, m_dim, k_dim, r_dim = u_mat.shape

        # 1) Posterior mixture weights via exact Bayes' rule on observed coordinates z_o
        obs_lp = self._component_log_prob_woodbury(mu, diag_var, u_mat, target, mask=obs_mask)  # (B, M)
        unnorm_log_pi = log_pi + obs_lp
        post_log_pi = unnorm_log_pi - torch.logsumexp(unnorm_log_pi, dim=-1, keepdim=True)  # (B, M)

        # 2) Component Woodbury-Schur posterior parameters
        o_f = obs_mask.to(dtype=mu.dtype).unsqueeze(1)  # (B, 1, K)
        diff_o = (target.unsqueeze(1) - mu) * o_f
        inv_do = o_f / diag_var
        u_o = u_mat * o_f.unsqueeze(-1)
        u_o_scaled = u_o * inv_do.unsqueeze(-1)

        eye = torch.eye(r_dim, dtype=mu.dtype, device=mu.device).view(1, 1, r_dim, r_dim)
        cap_o = eye + torch.einsum("bmkr,bmks->bmrs", u_o, u_o_scaled)
        chol_o = torch.linalg.cholesky(cap_o + 1e-5 * eye)  # (B, M, r, r)

        # Mean shift: U_u @ M_o^{-1} (U_o^T D_o^{-1} (z_o - mu_o))
        v_o = torch.einsum("bmkr,bmk->bmr", u_o_scaled, diff_o).unsqueeze(-1)  # (B, M, r, 1)
        g_o = torch.cholesky_solve(v_o, chol_o).squeeze(-1)  # (B, M, r)
        post_mu = mu + torch.einsum("bmkr,bmr->bmk", u_mat, g_o)  # (B, M, K)

        # Conditional factor matrix: U_tilde = U @ L_o^{-T}, so U_tilde U_tilde^T = U M_o^{-1} U^T
        # Solve L_o X = U^T -> X = L_o^{-1} U^T -> U_tilde = X^T
        u_t = u_mat.transpose(-1, -2)  # (B, M, r, K)
        u_tilde = torch.linalg.solve_triangular(chol_o, u_t, upper=False).transpose(-1, -2)  # (B, M, K, r)

        # Clamp observed coordinates to exact observed values with zero variance
        obs_b = obs_mask.unsqueeze(1)  # (B, 1, K)
        post_mu = torch.where(obs_b, target.unsqueeze(1).expand(-1, m_dim, -1), post_mu)
        post_diag_var = torch.where(obs_b, torch.zeros_like(diag_var), diag_var)
        post_u = torch.where(obs_b.unsqueeze(-1), torch.zeros_like(u_tilde), u_tilde)

        # Law of total expectation & variance for mixture moments
        post_pi = torch.exp(post_log_pi).unsqueeze(-1)  # (B, M, 1)
        comp_var = post_diag_var + post_u.pow(2).sum(dim=-1)  # (B, M, K)
        mix_mean = (post_pi * post_mu).sum(dim=1)  # (B, K)
        mix_var = (post_pi * (comp_var + (post_mu - mix_mean.unsqueeze(1)).pow(2))).sum(dim=1)  # (B, K)

        return {
            "post_log_pi": post_log_pi,
            "post_mu": post_mu,
            "post_diag_var": post_diag_var,
            "post_u": post_u,
            "mix_mean": mix_mean,
            "mix_var": mix_var,
        }

    def conditional_log_prob(
        self,
        h: torch.Tensor,
        target: torch.Tensor,
        obs_mask: torch.Tensor,
        normalize_by_count: bool = True,
    ) -> torch.Tensor:
        """Exact analytical conditional log-density log q(z_u | z_o, x) on unobserved coords `~obs_mask`."""
        post = self.conditional_posterior(h, target, obs_mask)
        unobs_mask = ~obs_mask
        comp_lp_u = self._component_log_prob_woodbury(
            post["post_mu"], post["post_diag_var"], post["post_u"], target, mask=unobs_mask
        )
        total_lp = torch.logsumexp(post["post_log_pi"] + comp_lp_u, dim=-1)
        if not normalize_by_count:
            return total_lp
        return total_lp / torch.clamp(unobs_mask.float().sum(dim=-1), min=1.0)

    def feasibility_prob(
        self,
        h: torch.Tensor,
        lower: torch.Tensor,
        upper: torch.Tensor,
        n_mc: int = 256,
        obs_mask: torch.Tensor | None = None,
        target: torch.Tensor | None = None,
    ) -> torch.Tensor:
        """Exact/Rao-Blackwellized multimodal feasibility r(x) = sum_m pi_m(x) * r_m(x).

        When `obs_mask` and `target` are provided, evaluates conditional feasibility on unobserved
        coordinates using updated posterior weights `post_log_pi` and Schur component posteriors.
        """
        if obs_mask is not None and target is not None:
            post = self.conditional_posterior(h, target, obs_mask)
            log_pi = post["post_log_pi"]
            mu = post["post_mu"]
            diag_var = post["post_diag_var"]
            u_mat = post["post_u"]
            eval_mask = ~obs_mask
        else:
            log_pi, mu, diag_var, u_mat = self.forward(h)
            eval_mask = torch.ones((h.shape[0], h.shape[1]), dtype=torch.bool, device=h.device)

        bsz, m_dim, k_dim, r_dim = u_mat.shape
        # Rao-Blackwellized integration over latent factors eta ~ N(0, I_r):
        # Given eta, coordinates are conditionally independent Gaussians N(mu + U eta, diag_var).
        gen = torch.Generator(device=h.device)
        gen.manual_seed(12345)
        eta = torch.randn((n_mc, 1, 1, r_dim), generator=gen, device=h.device, dtype=h.dtype)  # (S, 1, 1, r)
        shift = torch.matmul(u_mat.unsqueeze(0), eta.unsqueeze(-1)).squeeze(-1)  # (S, B, M, K)
        cond_mu = mu.unsqueeze(0) + shift  # (S, B, M, K)
        sd = torch.sqrt(torch.clamp(diag_var, min=1e-6)).unsqueeze(0)  # (1, B, M, K)

        lo = lower.view(1, -1, 1, k_dim) if lower.ndim == 2 else lower.view(1, 1, 1, k_dim)
        hi = upper.view(1, -1, 1, k_dim) if upper.ndim == 2 else upper.view(1, 1, 1, k_dim)
        p_coord = torch.clamp(_gaussian_cdf((hi - cond_mu) / sd) - _gaussian_cdf((lo - cond_mu) / sd), min=0.0, max=1.0)
        # Coordinates outside eval_mask have factor 1.0 (already satisfied/observed)
        p_coord = torch.where(eval_mask.view(1, bsz, 1, k_dim), p_coord, torch.ones_like(p_coord))
        comp_feas = p_coord.prod(dim=-1).mean(dim=0)  # (B, M)
        pi = torch.exp(log_pi)  # (B, M)
        return (pi * comp_feas).sum(dim=-1)  # (B,)
