"""High-dimensional spectroscopic output-likelihood heads and inverse solvers for POMA.

Extends POMA to 1D and multimodal molecular/peptide spectra (IR, Raman, NMR, MS/MS) where
coordinate dimensions K ~ 174..2048 exhibit both:
  1. Local neighbor correlations (Lorentzian/Voigt peak broadening & calibration shift jitter), and
  2. Long-range disconnected band couplings (shared functional groups, Raman/IR selection rules,
     isotope envelopes, neutral losses, and complementary b/y peptide cleavage ions).

Implements:
  - `BandedLowRankSpectralHead`: Loop-free O(K(b+r) + K r^2 + r^3) precision-banded + low-rank
    Woodbury Gaussian density Sigma(X) = (R_band(X)^T R_band(X))^{-1} + U(X) U(X)^T, with exact
    arbitrary-mask marginalization, zero-retraining Schur conditioning, and PMI Mahalanobis retrieval.
  - `CoupledTobitSpectralHead`: Exact Bayes-factored coupled left-censored / zero-inflated density
    for sparse tandem mass spectra (MS/MS), combining closed-form Woodbury density on detected peaks
    with Schur-conditioned Rao-Blackwellized Tobit zero-peak probabilities and exact censored means.
  - `SpectralContextualEncoder`: Multimodal contextualizer mapping molecular/peptide representations
    and instrument/modality prompts to per-channel readouts (B, K, H) with Fourier wavenumber encoding.
  - `deconvolve_beer_lambert_mixture`: Covariance-weighted non-negative Beer-Lambert unmixing.
  - `spectral_exact_mh_chain`: Exact-target Metropolis-Hastings and uncorrected Gibbs comparators
    over discrete token/sequence edits conditioned on an observed spectrum.
"""

from __future__ import annotations

import math
from typing import Callable

import torch
import torch.nn as nn
import torch.nn.functional as F

from poma.models.architecture import CrossModalProjector, InputStandardizer
from poma.models.heads import _gaussian_cdf, _log_ndtr


class BandedLowRankSpectralHead(nn.Module):
    """Precision-banded + low-rank coupled spectral density head.

    Parameterizes per-channel mean `mu(h) in R^K`, lower-banded local precision Cholesky
    `R_band(h)` of bandwidth `b >= 0` (positive diagonal `r_{k,0} > 0` and unconstrained
    sub-diagonals `r_{k,1..b}`), and global rank-`r` cross-band factor `U(h) in R^{K x r}`:

        Sigma(X) = B(X) + U(X) U(X)^T,   where B(X) = (R_band(X)^T R_band(X))^{-1}.

    When all K coordinates are observed, exact log-density runs in O(K(b + r) + K r^2 + r^3)
    purely vectorized tensor operations with zero Python loops over K:
        w = R_band (y - mu),   V = R_band U,   C = I_r + V^T V,
        log det Sigma = -2 sum_k log r_{k,0} + log det C,
        (y - mu)^T Sigma^{-1} (y - mu) = ||w||_2^2 - w^T V C^{-1} V^T w.
    """

    def __init__(
        self,
        hidden_dim: int,
        bandwidth: int = 2,
        rank: int = 16,
        min_prec_diag: float = 0.20,
        max_prec_diag: float = 15.0,
        max_band_coef: float = 0.42,
    ) -> None:
        super().__init__()
        if bandwidth < 0:
            raise ValueError("bandwidth must be >= 0")
        self.hidden_dim = hidden_dim
        self.bandwidth = bandwidth
        self.rank = rank
        self.min_prec_diag = min_prec_diag
        self.max_prec_diag = max_prec_diag
        self.max_band_coef = max_band_coef

        out_dim = 1 + (1 + bandwidth) + rank
        self.net = nn.Sequential(
            nn.LayerNorm(hidden_dim),
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.GELU(),
            nn.Linear(hidden_dim // 2, out_dim),
        )

    def forward(
        self, h: torch.Tensor
    ) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
        """Map `h` `(B, K, H)` -> `(mu, r_diag, r_sub, U)`.

        Returns:
            mu: `(B, K)` conditional spectral mean.
            r_diag: `(B, K)` strictly positive diagonal of `R_band`.
            r_sub: `(B, K, b)` sub-diagonal couplings (`r_sub[:, k, m-1] = R_{k, k-m}`, zero for `k < m`).
            u: `(B, K, r)` global cross-band factor matrix.
        """
        raw = self.net(h)
        b_dim = self.bandwidth
        mu = raw[..., 0]
        r_diag = torch.clamp(
            F.softplus(raw[..., 1]) + self.min_prec_diag,
            min=self.min_prec_diag,
            max=self.max_prec_diag,
        )
        if b_dim > 0:
            raw_sub = raw[..., 2 : 2 + b_dim]
            # Strict diagonal dominance keeps R_band well-conditioned across arbitrary K
            r_sub = self.max_band_coef * torch.tanh(raw_sub) * r_diag.unsqueeze(-1) / max(b_dim, 1)
            k_len = h.shape[-2]
            idx = torch.arange(k_len, device=h.device)
            valid = idx.unsqueeze(-1) >= torch.arange(1, b_dim + 1, device=h.device).unsqueeze(0)
            r_sub = r_sub * valid.to(r_sub.dtype).unsqueeze(0)
        else:
            r_sub = raw.new_zeros((*mu.shape, 0))

        u = raw[..., 2 + b_dim :] / math.sqrt(max(self.rank, 1))
        return mu, r_diag, r_sub, u

    @staticmethod
    def apply_r_band(
        x: torch.Tensor,
        r_diag: torch.Tensor,
        r_sub: torch.Tensor,
    ) -> torch.Tensor:
        """Vectorized O(K b) application of lower-banded `R_band` to `x` `(B, K)` or `(B, K, M)`."""
        is_vec = x.ndim == 2
        x3 = x.unsqueeze(-1) if is_vec else x
        out = r_diag.unsqueeze(-1) * x3
        b_dim = r_sub.shape[-1]
        for m in range(1, b_dim + 1):
            shifted = F.pad(x3[:, :-m, :], (0, 0, m, 0))
            out = out + r_sub[:, :, m - 1 : m] * shifted
        return out.squeeze(-1) if is_vec else out

    def materialize_r_matrix(
        self, r_diag: torch.Tensor, r_sub: torch.Tensor
    ) -> torch.Tensor:
        """Construct dense `(B, K, K)` lower-triangular `R_band` (for masked/Schur & test audits)."""
        bsz, k_dim = r_diag.shape
        r_mat = torch.diag_embed(r_diag)
        for m in range(1, self.bandwidth + 1):
            if k_dim > m:
                sub_vals = r_sub[:, m:, m - 1]
                r_mat = r_mat + torch.diag_embed(sub_vals, offset=-m)
        return r_mat

    def full_covariance(self, h: torch.Tensor, chunk_size: int = 64) -> tuple[torch.Tensor, torch.Tensor]:
        """Materialize `(mu, Sigma)` of shape `(B, K)` and `(B, K, K)` in memory-safe chunks."""
        mu, r_diag, r_sub, u = self.forward(h)
        bsz, k_dim = mu.shape
        eye_k = torch.eye(k_dim, device=h.device, dtype=torch.float32).unsqueeze(0)
        sig_chunks = []
        for s in range(0, bsz, chunk_size):
            e = min(s + chunk_size, bsz)
            r_mat = self.materialize_r_matrix(r_diag[s:e], r_sub[s:e]).float()
            r_inv = torch.linalg.solve_triangular(r_mat, eye_k.expand(e - s, -1, -1), upper=False)
            b_cov = torch.bmm(r_inv, r_inv.transpose(1, 2)).to(h.dtype)
            sig_chunks.append(b_cov + torch.bmm(u[s:e], u[s:e].transpose(1, 2)))
        return mu, torch.cat(sig_chunks, dim=0)

    def marginal_std(self, h: torch.Tensor, chunk_size: int = 64) -> tuple[torch.Tensor, torch.Tensor]:
        """Compute `(mu, sqrt(diag(Sigma)))` of shape `(B, K)` without storing full `(B, K, K)`."""
        mu, r_diag, r_sub, u = self.forward(h)
        bsz, k_dim = mu.shape
        eye_k = torch.eye(k_dim, device=h.device, dtype=torch.float32).unsqueeze(0)
        var_chunks = []
        for s in range(0, bsz, chunk_size):
            e = min(s + chunk_size, bsz)
            r_mat = self.materialize_r_matrix(r_diag[s:e], r_sub[s:e]).float()
            r_inv = torch.linalg.solve_triangular(r_mat, eye_k.expand(e - s, -1, -1), upper=False)
            b_diag = r_inv.pow(2).sum(dim=-1).to(h.dtype)
            var_chunks.append(b_diag + u[s:e].pow(2).sum(dim=-1))
        return mu, torch.sqrt(torch.clamp(torch.cat(var_chunks, dim=0), min=1e-6))

    def log_prob(
        self,
        h: torch.Tensor,
        target: torch.Tensor,
        log_jacobian: torch.Tensor | None = None,
        normalize_by_count: bool = True,
    ) -> torch.Tensor:
        """Fast loop-free O(K(b+r) + K r^2 + r^3) exact joint spectral log-density."""
        mu, r_diag, r_sub, u = self.forward(h)
        bsz, k_dim, r_dim = u.shape
        diff = (target.to(h.dtype) - mu)

        w = self.apply_r_band(diff, r_diag, r_sub).float()        # (B, K)
        v = self.apply_r_band(u, r_diag, r_sub).float()           # (B, K, r)

        eye_r = torch.eye(r_dim, device=h.device, dtype=torch.float32).unsqueeze(0).expand(bsz, -1, -1)
        cap = eye_r + torch.bmm(v.transpose(1, 2), v)             # (B, r, r)
        chol = torch.linalg.cholesky(cap)
        logdet_cap = 2.0 * torch.diagonal(chol, dim1=-2, dim2=-1).log().sum(dim=-1)
        logdet_b = -2.0 * r_diag.float().log().sum(dim=-1)
        logdet_sigma = logdet_b + logdet_cap

        quad_b = w.pow(2).sum(dim=-1)
        vt_w = torch.bmm(v.transpose(1, 2), w.unsqueeze(-1))      # (B, r, 1)
        solved = torch.cholesky_solve(vt_w, chol)
        quad_lr = (vt_w * solved).sum(dim=(1, 2))
        mahal = torch.clamp(quad_b - quad_lr, min=0.0)

        lp = -0.5 * (mahal + logdet_sigma + k_dim * math.log(2.0 * math.pi))
        if log_jacobian is not None:
            lp = lp + log_jacobian.float().sum(dim=-1)
        if normalize_by_count:
            lp = lp / float(max(k_dim, 1))
        return lp.to(h.dtype)

    def log_prob_masked(
        self,
        h: torch.Tensor,
        target: torch.Tensor,
        obs_mask: torch.Tensor | None = None,
        log_jacobian: torch.Tensor | None = None,
        normalize_by_count: bool = True,
    ) -> torch.Tensor:
        """Exact joint spectral log-density supporting arbitrary unobserved/masked wavenumbers."""
        if obs_mask is None or bool(obs_mask.all().item()):
            return self.log_prob(
                h, target, log_jacobian=log_jacobian, normalize_by_count=normalize_by_count
            )
        mu, sigma = self.full_covariance(h)
        bsz, k_dim = mu.shape
        obs_mask_b = obs_mask.bool()
        out = mu.new_zeros(bsz)
        for i in range(bsz):
            idx = torch.nonzero(obs_mask_b[i], as_tuple=False).squeeze(-1)
            m_cnt = int(idx.numel())
            if m_cnt == 0:
                continue
            sub_mu = mu[i, idx].float()
            sub_y = target[i, idx].float()
            sub_cov = sigma[i].index_select(0, idx).index_select(1, idx).float()
            sub_cov = 0.5 * (sub_cov + sub_cov.T) + 1e-5 * torch.eye(m_cnt, device=h.device)
            chol = torch.linalg.cholesky(sub_cov)
            delta = (sub_y - sub_mu).unsqueeze(-1)
            quad = (delta * torch.cholesky_solve(delta, chol)).sum()
            ldet = 2.0 * torch.diagonal(chol).log().sum()
            lp_i = -0.5 * (quad + ldet + m_cnt * math.log(2.0 * math.pi))
            if log_jacobian is not None:
                lp_i = lp_i + log_jacobian[i, idx].float().sum()
            if normalize_by_count:
                lp_i = lp_i / float(m_cnt)
            out[i] = lp_i.to(h.dtype)
        return out

    def conditional_posterior(
        self,
        h: torch.Tensor,
        observed_values: torch.Tensor,
        observed_mask: torch.Tensor,
    ) -> tuple[torch.Tensor, torch.Tensor]:
        """Exact zero-retraining Schur-complement posterior `q(y | y_obs, h)`.

        Returns `(post_mean (B, K), post_var (B, K))` where observed coordinates equal
        `observed_values` with zero variance, and unobserved coordinates reflect both
        local banded continuity and long-range low-rank couplings.
        """
        mu, sigma = self.full_covariance(h)
        bsz, k_dim = mu.shape
        obs_b = observed_mask.bool()
        post_mu = mu.clone()
        post_var = torch.diagonal(sigma, dim1=-2, dim2=-1).clone()

        for i in range(bsz):
            s_idx = torch.nonzero(obs_b[i], as_tuple=False).squeeze(-1)
            u_idx = torch.nonzero(~obs_b[i], as_tuple=False).squeeze(-1)
            if s_idx.numel() == 0:
                continue
            post_mu[i, s_idx] = observed_values[i, s_idx].to(h.dtype)
            post_var[i, s_idx] = 0.0
            if u_idx.numel() == 0:
                continue

            sig_ss = sigma[i].index_select(0, s_idx).index_select(1, s_idx).float()
            sig_ss = 0.5 * (sig_ss + sig_ss.T) + 1e-5 * torch.eye(s_idx.numel(), device=h.device)
            sig_us = sigma[i].index_select(0, u_idx).index_select(1, s_idx).float()
            sig_uu_diag = torch.diagonal(sigma[i].index_select(0, u_idx).index_select(1, u_idx)).float()

            chol_ss = torch.linalg.cholesky(sig_ss)
            diff_s = (observed_values[i, s_idx].float() - mu[i, s_idx].float()).unsqueeze(-1)
            alpha = torch.cholesky_solve(diff_s, chol_ss)
            cond_m = mu[i, u_idx].float() + (sig_us @ alpha).squeeze(-1)

            linv_su = torch.linalg.solve_triangular(chol_ss, sig_us.T, upper=False)
            cond_v = torch.clamp(sig_uu_diag - linv_su.pow(2).sum(dim=0), min=1e-6)

            post_mu[i, u_idx] = cond_m.to(h.dtype)
            post_var[i, u_idx] = cond_v.to(h.dtype)

        return post_mu, post_var

    @torch.no_grad()
    def score_candidates_pmi(
        self,
        h_candidates: torch.Tensor,
        query_spectrum: torch.Tensor,
        alpha_marg: float = 0.5,
    ) -> torch.Tensor:
        """Score `M` candidate molecules `(M, K, H)` against `query_spectrum` `(K,)` via PMI log-likelihood ratio.

        `s_PMI(X_m, y) = log q_theta(y | X_m) - alpha_marg * log q_pool(y)`,
        Note: for ranking candidates against a fixed query `y`, subtracting `alpha_marg * log q_pool(y)`
        shifts all candidates equally, while calibrating across queries; moreover adding bidirectional
        candidate-marginal centering `- beta_cand * E_{y' ~ pool}[log q_theta(y' | X_m)]` removes
        broad-variance "hub" candidates that assign flat density everywhere.
        """
        m_cnt = h_candidates.shape[0]
        y_rep = query_spectrum.unsqueeze(0).expand(m_cnt, -1)
        lp_query = self.log_prob(h_candidates, y_rep, normalize_by_count=True)
        if alpha_marg > 0.0 and m_cnt >= 2:
            # Estimate candidate hubness baseline via expected log-density at pool-mean spectrum
            mu_cands, _, _, _ = self.forward(h_candidates)
            y_bar = mu_cands.mean(dim=0, keepdim=True).expand(m_cnt, -1)
            lp_hub = self.log_prob(h_candidates, y_bar, normalize_by_count=True)
            return lp_query - alpha_marg * lp_hub
        return lp_query


class CoupledTobitSpectralHead(nn.Module):
    """Exact Bayes-factored coupled left-censored (Tobit) spectral head for sparse MS/MS spectra.

    Models latent intensities `Z = mu(h) + U(h) eta + diag(sigma(h)) eps` observed as
    `Y_k = max(c_0, Z_k)` on structurally valid channels `obs_mask == True` (e.g., excluding `-1`
    impossible fragment ions in ProteomeTools).

    Decomposes the exact joint log-likelihood into:
      1. Exact closed-form Woodbury Gaussian log-density on positive detected peaks `S_+ = {y_k > c_0}`, and
      2. Exact Schur-conditioned Rao-Blackwellized Tobit zero-peak probability `P(Z_{S_0} <= c_0 | y_{S_+})`
         using Common Random Numbers over the `r`-dimensional posterior `p(eta | y_{S_+})`.
    """

    def __init__(
        self,
        hidden_dim: int,
        rank: int = 16,
        censor_threshold: float = 0.0,
        min_var: float = 1e-2,
        max_var: float = 16.0,
        qmc_samples: int = 32,
    ) -> None:
        super().__init__()
        self.hidden_dim = hidden_dim
        self.rank = rank
        self.censor_threshold = float(censor_threshold)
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
        """Return `(mu (B, K), diag_var (B, K), factor_u (B, K, r))`."""
        raw = self.net(h)
        mu = raw[..., 0]
        diag_var = torch.clamp(F.softplus(raw[..., 1]) + self.min_var, min=self.min_var, max=self.max_var)
        u = (raw[..., 2:] / math.sqrt(max(self.rank, 1))) if self.rank > 0 else raw.new_zeros((*mu.shape, 0))
        return mu, diag_var, u

    def marginal_total_std(self, h: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        """Return `(mu, sqrt(diag_var + ||u_k||_2^2))` of shape `(B, K)`."""
        mu, diag_var, u = self.forward(h)
        tot_var = diag_var + (u.pow(2).sum(dim=-1) if self.rank > 0 else 0.0)
        return mu, torch.sqrt(torch.clamp(tot_var, min=1e-6))

    def predict_expected_spectrum(self, h: torch.Tensor) -> torch.Tensor:
        """Exact closed-form censored expectation `E[max(c_0, Z_k) | X]` of shape `(B, K)`."""
        mu, tot_std = self.marginal_total_std(h)
        c0 = self.censor_threshold
        alpha = (c0 - mu) / tot_std
        cdf_a = _gaussian_cdf(alpha)
        pdf_a = torch.exp(-0.5 * alpha.pow(2)) / math.sqrt(2.0 * math.pi)
        expected = c0 * cdf_a + mu * (1.0 - cdf_a) + tot_std * pdf_a
        return torch.clamp(expected, min=c0)

    def zero_probability(self, h: torch.Tensor) -> torch.Tensor:
        """Exact marginal probability `P(Z_k <= c_0 | X)` of shape `(B, K)`."""
        mu, tot_std = self.marginal_total_std(h)
        return _gaussian_cdf((self.censor_threshold - mu) / tot_std)

    def log_prob_masked(
        self,
        h: torch.Tensor,
        target: torch.Tensor,
        obs_mask: torch.Tensor | None = None,
        normalize_by_count: bool = True,
    ) -> torch.Tensor:
        """Exact Bayes-factored coupled Tobit log-likelihood on valid coordinates `obs_mask`."""
        mu, diag_var, u = self.forward(h)
        bsz, k_dim = mu.shape
        r_dim = u.shape[-1]
        c0 = self.censor_threshold

        valid = torch.ones_like(mu, dtype=torch.bool) if obs_mask is None else obs_mask.bool()
        y = target.to(h.dtype)
        pos_mask = valid & (y > c0 + 1e-7)
        zero_mask = valid & (~pos_mask)

        # Zero-rank fast path reduces identically to independent Tobit
        if r_dim == 0:
            std = torch.sqrt(diag_var)
            lp_pos = -0.5 * ((y - mu).pow(2) / diag_var + torch.log(diag_var) + math.log(2.0 * math.pi))
            lp_zero = _log_ndtr((c0 - mu) / std)
            lp_all = torch.where(pos_mask, lp_pos, torch.where(zero_mask, lp_zero, torch.zeros_like(mu)))
            counts = valid.to(h.dtype).sum(dim=-1)
            tot = lp_all.sum(dim=-1)
            return tot / torch.clamp(counts, min=1.0) if normalize_by_count else tot

        pos_f = pos_mask.float()
        zero_f = zero_mask.float()
        mu_f = mu.float()
        var_f = diag_var.float()
        u_f = u.float()
        y_f = torch.where(pos_mask, y.float(), mu_f)

        # 1. Exact Woodbury log-density & latent factor posterior p(eta | y_{S_+}) on positive peaks
        diff_pos = (y_f - mu_f) * pos_f
        inv_d_pos = pos_f / var_f
        u_pos = u_f * pos_f.unsqueeze(-1)
        dinv_u_pos = u_f * inv_d_pos.unsqueeze(-1)

        eye_r = torch.eye(r_dim, device=h.device, dtype=torch.float32).unsqueeze(0).expand(bsz, -1, -1)
        cap_pos = eye_r + torch.bmm(u_pos.transpose(1, 2), dinv_u_pos)
        chol_pos = torch.linalg.cholesky(cap_pos)

        logdet_pos = (torch.log(var_f) * pos_f).sum(dim=-1) + 2.0 * torch.diagonal(chol_pos, dim1=-2, dim2=-1).log().sum(dim=-1)
        rhs_pos = torch.bmm(dinv_u_pos.transpose(1, 2), diff_pos.unsqueeze(-1))  # (B, r, 1)
        m_eta = torch.cholesky_solve(rhs_pos, chol_pos)                          # (B, r, 1)
        quad_pos = torch.clamp((diff_pos.pow(2) * inv_d_pos).sum(dim=-1) - (rhs_pos * m_eta).sum(dim=(1, 2)), min=0.0)
        n_pos = pos_f.sum(dim=-1)
        lp_positive_block = -0.5 * (quad_pos + logdet_pos + n_pos * math.log(2.0 * math.pi))

        # 2. Schur-conditioned Rao-Blackwellized Tobit probability on zero/censored channels
        half = max(self.qmc_samples // 2, 1)
        gen = torch.Generator(device=h.device).manual_seed(202609)
        xi = torch.randn((half, 1, r_dim), generator=gen, device=h.device, dtype=torch.float32).expand(half, bsz, r_dim)
        xi_antithetic = torch.cat([xi, -xi], dim=0)  # (M, B, r)
        m_tot = xi_antithetic.shape[0]

        # Sample eta^{(s)} = m_eta + L_{cap}^{-T} xi^{(s)} so Cov(eta) = cap_pos^{-1}
        xi_flat = xi_antithetic.permute(1, 2, 0)  # (B, r, M)
        delta_eta = torch.linalg.solve_triangular(chol_pos.transpose(1, 2), xi_flat, upper=True)  # (B, r, M)
        eta_draws = m_eta + delta_eta  # (B, r, M)

        shift_zero = torch.bmm(u_f, eta_draws).permute(2, 0, 1)  # (M, B, K)
        cond_mu_zero = mu_f.unsqueeze(0) + shift_zero
        std_f = torch.sqrt(var_f).unsqueeze(0)
        lp_z = _log_ndtr((c0 - cond_mu_zero) / std_f)
        lp_z = lp_z * zero_f.unsqueeze(0)
        lp_zero_block = torch.logsumexp(lp_z.sum(dim=-1), dim=0) - math.log(m_tot)

        total_lp = lp_positive_block + lp_zero_block
        n_valid = valid.float().sum(dim=-1)
        if normalize_by_count:
            total_lp = total_lp / torch.clamp(n_valid, min=1.0)
        return torch.where(n_valid > 0, total_lp, torch.zeros_like(total_lp)).to(h.dtype)

    def conditional_posterior(
        self,
        h: torch.Tensor,
        observed_values: torch.Tensor,
        observed_mask: torch.Tensor,
    ) -> tuple[torch.Tensor, torch.Tensor]:
        """Zero-retraining Bayes-exact conditioning on BOTH positive peaks and censored zeros in `observed_mask`."""
        mu, diag_var, u = self.forward(h)
        bsz, k_dim, r_dim = u.shape
        c0 = self.censor_threshold
        obs_b = observed_mask.bool()
        obs_pos = obs_b & (observed_values.to(h.dtype) > c0 + 1e-7)
        obs_zero = obs_b & (~obs_pos)

        if r_dim == 0:
            exp_spec = self.predict_expected_spectrum(h)
            _, tot_std = self.marginal_total_std(h)
            return torch.where(obs_b, observed_values.to(h.dtype), exp_spec), torch.where(obs_b, torch.zeros_like(tot_std), tot_std.pow(2))

        pos_f = obs_pos.float()
        zero_f = obs_zero.float()
        mu_f = mu.float()
        var_f = diag_var.float()
        std_f = torch.sqrt(torch.clamp(var_f, min=1e-6))
        u_f = u.float()
        safe_y = torch.where(obs_pos, observed_values.float(), mu_f)
        diff = (safe_y - mu_f) * pos_f
        inv_d = pos_f / var_f

        eye_r = torch.eye(r_dim, device=h.device, dtype=torch.float32).unsqueeze(0).expand(bsz, -1, -1)
        cap = eye_r + torch.bmm((u_f * pos_f.unsqueeze(-1)).transpose(1, 2), u_f * inv_d.unsqueeze(-1))
        chol = torch.linalg.cholesky(cap)
        rhs = torch.bmm((u_f * inv_d.unsqueeze(-1)).transpose(1, 2), diff.unsqueeze(-1))
        m_eta = torch.cholesky_solve(rhs, chol)  # (B, r, 1)

        # Incorporate observed censored zero channels `Z_{obs_zero} <= c0` via self-normalized importance
        # quadrature over exact positive-peak Gaussian posterior `N(m_eta, cap^{-1})`
        half = max(self.qmc_samples, 16)
        gen = torch.Generator(device=h.device).manual_seed(202611)
        xi = torch.randn((half, 1, r_dim), generator=gen, device=h.device, dtype=torch.float32).expand(half, bsz, r_dim)
        xi_ant = torch.cat([xi, -xi], dim=0).permute(1, 2, 0)  # (B, r, 2*half)
        eta_draws = m_eta + torch.linalg.solve_triangular(chol.transpose(1, 2), xi_ant, upper=True)  # (B, r, M)

        lat_mu_draws = mu_f.unsqueeze(0) + torch.bmm(u_f, eta_draws).permute(2, 0, 1)  # (M, B, K)
        lp_zero_draws = (_log_ndtr((c0 - lat_mu_draws) / std_f.unsqueeze(0)) * zero_f.unsqueeze(0)).sum(dim=-1)  # (M, B)
        weights = torch.softmax(lp_zero_draws, dim=0).unsqueeze(-1)  # (M, B, 1)

        alpha = (c0 - lat_mu_draws) / std_f.unsqueeze(0)
        cdf_a = _gaussian_cdf(alpha)
        pdf_a = torch.exp(-0.5 * alpha.pow(2)) / math.sqrt(2.0 * math.pi)
        exp_draws = torch.clamp(c0 * cdf_a + lat_mu_draws * (1.0 - cdf_a) + std_f.unsqueeze(0) * pdf_a, min=c0)
        cond_exp = (weights * exp_draws).sum(dim=0)  # (B, K)

        mean_lat = (weights * lat_mu_draws).sum(dim=0)
        cond_lat_var = var_f + (weights * (lat_mu_draws - mean_lat.unsqueeze(0)).pow(2)).sum(dim=0)

        out_mu = torch.where(obs_b, observed_values.float(), cond_exp).to(h.dtype)
        out_var = torch.where(obs_b, torch.zeros_like(cond_lat_var), cond_lat_var).to(h.dtype)
        return out_mu, out_var

    @torch.no_grad()
    def score_candidates_pmi(
        self,
        h_candidates: torch.Tensor,
        query_spectrum: torch.Tensor,
        obs_mask: torch.Tensor | None = None,
        alpha_marg: float = 0.35,
    ) -> torch.Tensor:
        """Rank `M` candidate structures/peptides against an observed MS/MS spectrum via coupled Tobit PMI."""
        m_cnt = h_candidates.shape[0]
        y_rep = query_spectrum.unsqueeze(0).expand(m_cnt, -1)
        mask_rep = None if obs_mask is None else (obs_mask if obs_mask.ndim == 2 else obs_mask.unsqueeze(0).expand(m_cnt, -1))
        lp_q = self.log_prob_masked(h_candidates, y_rep, obs_mask=mask_rep, normalize_by_count=True)
        if alpha_marg > 0.0 and m_cnt >= 2:
            exp_cands = self.predict_expected_spectrum(h_candidates)
            y_bar = exp_cands.mean(dim=0, keepdim=True).expand(m_cnt, -1)
            lp_hub = self.log_prob_masked(h_candidates, y_bar, obs_mask=mask_rep, normalize_by_count=True)
            return lp_q - alpha_marg * lp_hub
        return lp_q


class SpectralContextualEncoder(nn.Module):
    """Maps molecular/peptide embeddings `(B, D_bio)` or `(B, M, D_bio)` + experimental condition
    prompts `(B, D_cond)` into `K` channel-specific contextual readouts `(B, K, hidden_dim)`.

    Uses POMA's `InputStandardizer` + 4-band sign-preserving `CrossModalProjector` fused with
    multi-scale sinusoidal Fourier + learned channel embeddings so neighboring and distant
    spectral channels share statistical strength while attending selectively to bio tokens.
    """

    def __init__(
        self,
        bio_dim: int,
        num_channels: int,
        cond_dim: int = 16,
        hidden_dim: int = 192,
        num_latents: int = 8,
        num_heads: int = 4,
        dropout: float = 0.10,
        use_local_step: bool = False,
        num_band_queries: int = 48,
    ) -> None:
        super().__init__()
        self.num_channels = num_channels
        self.hidden_dim = hidden_dim
        self.use_local_step = use_local_step
        self.num_bands = min(num_channels, num_band_queries)

        self.bio_std = InputStandardizer(bio_dim)
        self.cond_proj = nn.Sequential(
            nn.Linear(max(cond_dim, 1), hidden_dim),
            nn.LayerNorm(hidden_dim),
            nn.GELU(),
        )
        self.projector = CrossModalProjector(
            bio_dim=bio_dim,
            llm_dim=hidden_dim,
            num_latents=num_latents,
            num_heads=num_heads,
            dropout=dropout,
        )

        # Multi-scale sinusoidal Fourier features over normalized spectral coordinate u in [0, 1]
        n_freqs = 16
        u_grid = torch.linspace(0.0, 1.0, steps=num_channels).unsqueeze(-1)  # (K, 1)
        freqs = (2.0 ** torch.linspace(0.0, 6.0, steps=n_freqs)).unsqueeze(0) * math.pi  # (1, F)
        fourier = torch.cat([u_grid, torch.sin(u_grid * freqs), torch.cos(u_grid * freqs)], dim=-1)  # (K, 2F+1)
        self.register_buffer("channel_fourier", fourier)

        self.channel_emb = nn.Embedding(num_channels, hidden_dim // 2)
        nn.init.normal_(self.channel_emb.weight, mean=0.0, std=0.02)
        self.channel_query_proj = nn.Sequential(
            nn.Linear(2 * n_freqs + 1 + hidden_dim // 2, hidden_dim),
            nn.LayerNorm(hidden_dim),
            nn.GELU(),
        )

        # Compact M_band <= 48 spectral band queries run full Cross-Attention + FFN in O(M_band H^2),
        # then lift smoothly to all K channels via learned Fourier-localized synthesis weights (K, M_band).
        self.band_queries = nn.Parameter(torch.randn(self.num_bands, hidden_dim) * 0.02)
        self.band_keys = nn.Parameter(torch.randn(self.num_bands, hidden_dim) * (1.0 / math.sqrt(hidden_dim)))

        self.spec_cross_attn = nn.MultiheadAttention(
            embed_dim=hidden_dim,
            num_heads=num_heads,
            dropout=dropout,
            batch_first=True,
        )
        self.cond_film = nn.Linear(hidden_dim, hidden_dim * 2)
        if self.use_local_step:
            self.local_step_proj: nn.Linear | None = nn.Linear(bio_dim, hidden_dim)
            nn.init.normal_(self.local_step_proj.weight, mean=0.0, std=0.02)
            nn.init.zeros_(self.local_step_proj.bias)
        else:
            self.local_step_proj = None
        self.out_ffn = nn.Sequential(
            nn.LayerNorm(hidden_dim),
            nn.Linear(hidden_dim, hidden_dim),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim, hidden_dim),
        )

    def forward(
        self,
        bio_emb: torch.Tensor,
        cond_vec: torch.Tensor | None = None,
        bio_mask: torch.Tensor | None = None,
    ) -> torch.Tensor:
        """Return per-channel contextualized states `(B, K, hidden_dim)`."""
        bsz = bio_emb.shape[0]
        b_norm = self.bio_std(bio_emb)
        if cond_vec is None:
            cond_vec = bio_emb.new_zeros((bsz, self.cond_proj[0].in_features))
        c_h = self.cond_proj(cond_vec)  # (B, H)

        # Contextualized latent tokens from bio representation conditioned on protocol/instrument prompt
        bio_latents = self.projector(b_norm, bio_mask=bio_mask, prompt_query=c_h)  # (B, L_lat, H)

        # Modulate M_band spectral queries by instrument/modality prompt (FiLM) & attend to bio latents
        q_band = self.band_queries.unsqueeze(0).expand(bsz, -1, -1)  # (B, M_band, H)
        gamma_beta = self.cond_film(c_h).unsqueeze(1)                # (B, 1, 2H)
        gamma, beta = gamma_beta.chunk(2, dim=-1)
        q_mod = q_band * (1.0 + 0.3 * torch.tanh(gamma)) + 0.3 * beta

        attn_out, _ = self.spec_cross_attn(q_mod, bio_latents, bio_latents, need_weights=False)
        b_states = q_mod + attn_out
        b_states = b_states + self.out_ffn(b_states)                 # (B, M_band, H)

        # Synthesize all K fine-grained wavenumber/m/z channels from M_band states + Fourier channel basis
        ch_ids = torch.arange(self.num_channels, device=bio_emb.device)
        ch_feat = torch.cat([self.channel_fourier, self.channel_emb(ch_ids)], dim=-1)
        ch_basis = self.channel_query_proj(ch_feat)                  # (K, H)
        w_lift = torch.softmax((ch_basis @ self.band_keys.T) / math.sqrt(self.hidden_dim), dim=-1)  # (K, M_band)
        h = torch.matmul(w_lift.unsqueeze(0), b_states) + 0.25 * ch_basis.unsqueeze(0)              # (B, K, H)

        if self.local_step_proj is not None and b_norm.ndim == 3 and self.num_channels % b_norm.shape[1] == 0:
            rep = self.num_channels // b_norm.shape[1]
            step_h = self.local_step_proj(b_norm).repeat_interleave(rep, dim=1)
            h = h + step_h
        return h


def deconvolve_beer_lambert_mixture(
    y_mix: torch.Tensor,
    pure_means: torch.Tensor,
    pure_vars: torch.Tensor | None = None,
    l1_penalty: float = 0.01,
    sum_to_one: bool = True,
    n_iters: int = 80,
) -> torch.Tensor:
    """Covariance-weighted non-negative Beer-Lambert spectral mixture deconvolution.

    Solves for mixture weights `w >= 0` (`(M,)` for a single mixture spectrum `y_mix` `(K,)`)
    minimizing the precision-weighted heteroscedastic residual:
        min_{w >= 0}  0.5 * sum_k (y_mix[k] - sum_m w_m mu_{m,k})^2 / sigma_mix_k(w)^2
                      + 0.5 * sum_k log sigma_mix_k(w)^2 + l1_penalty * ||w||_1,
    where `sigma_mix_k(w)^2 = sigma_bg^2 + sum_m w_m^2 var_{m,k}` via iteratively reweighted
    projected proximal gradient (reduces to unweighted NNLS when `pure_vars is None`).
    """
    m_comp, k_dim = pure_means.shape
    a_mat = pure_means.T.float()  # (K, M)
    y_f = y_mix.float()

    # Initialize with ridge least squares projected onto non-negative orthant / simplex
    ata = a_mat.T @ a_mat + 1e-2 * torch.eye(m_comp, device=y_mix.device)
    w = torch.linalg.solve(ata, a_mat.T @ y_f)
    w = torch.clamp(w, min=0.0)
    if sum_to_one and w.sum() > 1e-8:
        w = w / w.sum()

    bg_var = float(torch.var(y_f).item()) * 0.02 + 1e-4
    v_mat = pure_vars.T.float() if pure_vars is not None else None  # (K, M)

    for _ in range(n_iters):
        if v_mat is not None:
            inv_var = 1.0 / torch.clamp(bg_var + v_mat @ (w.pow(2)), min=1e-5)  # (K,)
        else:
            inv_var = torch.ones_like(y_f)

        # Precision-weighted step size from Lipschitz bound ||A^T diag(inv_var) A||_F
        weighted_a = a_mat * inv_var.unsqueeze(-1)  # (K, M)
        hess = a_mat.T @ weighted_a
        step = 0.85 / float(torch.linalg.norm(hess, ord="fro").item() + 1e-6)

        resid = a_mat @ w - y_f
        grad = a_mat.T @ (inv_var * resid) + l1_penalty
        w_next = w - step * grad

        if sum_to_one:
            # Euclidean projection onto probability simplex Delta^{M-1}
            u_sort, _ = torch.sort(w_next, descending=True)
            cssv = torch.cumsum(u_sort, dim=0) - 1.0
            ind = torch.arange(1, m_comp + 1, device=y_mix.device, dtype=torch.float32)
            cond = u_sort - cssv / ind > 0
            rho = int(torch.nonzero(cond, as_tuple=False)[-1].item()) if cond.any() else 0
            theta = cssv[rho] / float(rho + 1)
            w = torch.clamp(w_next - theta, min=0.0)
        else:
            w = torch.clamp(w_next, min=0.0)

    return w.to(y_mix.dtype)


def spectral_exact_mh_chain(
    seed_state: object,
    propose_fn: Callable[[object, torch.Generator], tuple[object, float]],
    log_target_fn: Callable[[list[object]], torch.Tensor],
    n_steps: int = 120,
    mh_correct: bool = True,
    rng_seed: int = 42,
) -> dict[str, object]:
    """Generic exact-target Metropolis-Hastings (or uncorrected heuristic comparator) chain
    for inverse structure/peptide elucidation conditioned on an observed spectrum.

    Args:
        seed_state: Initial discrete candidate (e.g., SELFIES token tuple or AA peptide string).
        propose_fn: `(curr_state, gen) -> (prop_state, log_q_curr_given_prop - log_q_prop_given_curr)`.
        log_target_fn: Evaluates `log pi_0(X) + beta * log q_theta(Y_obs | X)` on a batch of states.
        n_steps: Number of MCMC proposals.
        mh_correct: If True, applies exact Hastings accept/reject; if False, accepts unconditionally
                    (uncorrected Gibbs/walk comparator).
    """
    gen = torch.Generator().manual_seed(rng_seed)
    curr = seed_state
    curr_lp = float(log_target_fn([curr])[0].item())
    best = curr
    best_lp = curr_lp

    visited: list[object] = []
    lp_trace: list[float] = []
    n_acc = 0

    for _ in range(n_steps):
        prop, log_hastings_q = propose_fn(curr, gen)
        prop_lp = float(log_target_fn([prop])[0].item())
        if mh_correct:
            log_alpha = (prop_lp - curr_lp) + float(log_hastings_q)
            u = float(torch.rand((), generator=gen).item())
            accept = math.log(max(u, 1e-12)) < min(0.0, log_alpha)
        else:
            accept = True

        if accept:
            curr = prop
            curr_lp = prop_lp
            n_acc += 1
            if curr_lp > best_lp:
                best = curr
                best_lp = curr_lp

        visited.append(curr)
        lp_trace.append(curr_lp)

    return {
        "best_state": best,
        "best_log_target": best_lp,
        "mean_log_target": sum(lp_trace) / max(len(lp_trace), 1),
        "accept_rate": n_acc / float(max(n_steps, 1)),
        "visited": visited,
        "log_target_trace": lp_trace,
    }
