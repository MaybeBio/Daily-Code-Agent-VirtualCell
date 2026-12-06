"""Continuous covariance/precision dependency maps and cross-modal perturbation dependency maps.

Exposes two complementary interpretability mechanisms from the POMA probabilistic interface:
  1. `continuous_dependency_map(poma_model, h)`: exact covariance, correlation, precision
     (inverse covariance via Woodbury identity), and partial-correlation matrices directly
     from coupled low-rank heads (`mvn`, `mvt`, `gmm`, `tobit`).
  2. `cross_modal_kl_map` & `perturbation_dependency_map`: per-coordinate KL shift and 2D
     leave-one-out cross-modal dependency maps `D_{ij}^{y -> x}` between discrete tokens and
     continuous/contextual partner coordinates.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

import torch
import torch.nn.functional as F

from poma.model import POMA


@dataclass
class DependencyMapResult:
    """Structured continuous output dependency matrices `(B, K, K)`."""

    covariance: torch.Tensor
    correlation: torch.Tensor
    precision: torch.Tensor
    partial_correlation: torch.Tensor


class DependencyMapper:
    """Extract statistical dependency maps from POMA continuous heads and cross-modal models."""

    @staticmethod
    @torch.no_grad()
    def continuous_dependency_map(poma_model: POMA, h: torch.Tensor) -> DependencyMapResult:
        """Compute exact `(B, K, K)` covariance, correlation, precision, and partial-correlation maps.

        Uses the Woodbury matrix identity `(D + U U^T)^{-1} = D^{-1} - D^{-1} U (I + U^T D^{-1} U)^{-1} U^T D^{-1}`
        for exact O(K r^2 + r^3) precision extraction without dense K x K inversion.
        """
        hz = poma_model._prep_h(h)
        raw = poma_model.head(hz)
        if poma_model.distribution in ("mvn", "tobit"):
            _, dv, u = raw
        elif poma_model.distribution == "mvt":
            _, _, dv, u = raw
        elif poma_model.distribution == "gmm":
            log_pi, _, dv_m, u_m = raw
            pi = torch.exp(log_pi)
            top = pi.argmax(dim=1)
            bsz = dv_m.shape[0]
            ar = torch.arange(bsz, device=dv_m.device)
            dv = dv_m[ar, top]
            u = u_m[ar, top]
        else:
            raise NotImplementedError(
                f"Continuous dependency maps require a coupled low-rank head (`mvn`, `mvt`, `gmm`, `tobit`), got `{poma_model.distribution}`."
            )

        bsz, k_dim, r_dim = u.shape
        cov = torch.diag_embed(dv) + torch.bmm(u, u.transpose(1, 2))  # (B, K, K)

        # Correlation matrix
        sd = torch.sqrt(torch.clamp(torch.diagonal(cov, dim1=-2, dim2=-1), min=1e-8))
        corr = cov / torch.clamp(sd.unsqueeze(-1) * sd.unsqueeze(-2), min=1e-8)

        # Exact Woodbury precision matrix Sigma^{-1}
        inv_d = 1.0 / torch.clamp(dv, min=1e-6)  # (B, K)
        d_inv_u = u * inv_d.unsqueeze(-1)  # (B, K, r)
        eye_r = torch.eye(r_dim, device=u.device, dtype=u.dtype).unsqueeze(0).expand(bsz, -1, -1)
        cap = eye_r + torch.bmm(u.transpose(1, 2), d_inv_u)  # (B, r, r)
        chol = torch.linalg.cholesky(cap.float() + 1e-6 * eye_r.float())
        solved = torch.cholesky_solve(d_inv_u.transpose(1, 2).float(), chol).to(u.dtype)  # (B, r, K)
        prec = torch.diag_embed(inv_d) - torch.bmm(d_inv_u, solved)

        # Partial correlation: -Omega_{ij} / sqrt(Omega_{ii} Omega_{jj}), diagonal = 1
        prec_diag = torch.sqrt(torch.clamp(torch.diagonal(prec, dim1=-2, dim2=-1), min=1e-8))
        pcorr = -prec / torch.clamp(prec_diag.unsqueeze(-1) * prec_diag.unsqueeze(-2), min=1e-8)
        eye_k = torch.eye(k_dim, device=u.device, dtype=u.dtype).unsqueeze(0).expand(bsz, -1, -1)
        pcorr = torch.where(eye_k > 0.5, eye_k, pcorr)

        return DependencyMapResult(
            covariance=cov,
            correlation=corr,
            precision=prec,
            partial_correlation=pcorr,
        )

    @staticmethod
    @torch.no_grad()
    def cross_modal_kl_map(
        logits_conditioned: torch.Tensor,
        logits_reference: torch.Tensor,
    ) -> torch.Tensor:
        """Per-position KL divergence `D_KL(p(. | y) || p(. | y_ref))` of shape `(B, L)`."""
        log_p = F.log_softmax(logits_conditioned, dim=-1)
        log_q = F.log_softmax(logits_reference, dim=-1)
        p = torch.exp(log_p)
        return (p * (log_p - log_q)).sum(dim=-1)

    @staticmethod
    @torch.no_grad()
    def perturbation_dependency_map(
        logits_fn: Callable[[torch.Tensor], torch.Tensor],
        partner_tokens: torch.Tensor,
        baseline_value: float = 0.0,
    ) -> torch.Tensor:
        """Compute 2D cross-modal dependency map `D_{ij}^{y -> x}` of shape `(L_x, L_y)`.

        Ablates each partner coordinate `j` in `partner_tokens: (1, L_y, D_y)` to `baseline_value`
        and measures the resulting KL shift at every primary output position `i`.
        """
        base_logits = logits_fn(partner_tokens)  # (1, L_x, V)
        n_partner = partner_tokens.shape[1]
        cols = []
        for j in range(n_partner):
            pert = partner_tokens.clone()
            pert[:, j] = baseline_value
            pert_logits = logits_fn(pert)
            kl_j = DependencyMapper.cross_modal_kl_map(base_logits, pert_logits).squeeze(0)  # (L_x,)
            cols.append(kl_j)
        return torch.stack(cols, dim=-1)  # (L_x, L_y)
