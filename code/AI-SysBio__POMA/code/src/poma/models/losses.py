"""Unified POMA likelihood objectives, anchored output-ratio ranking, and PMI bidirectional mixing."""

from __future__ import annotations

import math

import torch
import torch.nn as nn
import torch.nn.functional as F


def generalized_masked_coordinate_loss(
    coord_log_probs: torch.Tensor,
    eval_mask: torch.Tensor | None = None,
) -> torch.Tensor:
    """Compute generalized masked-coordinate NLL (Eq. 3 in POMA).

    Recovers masked-token cross-entropy for discrete coordinates and Gaussian /
    Student-t / MVN negative log-likelihood for continuous coordinates.

    Args:
        coord_log_probs: Log-probabilities or log-densities of shape (B, M) or (B,).
        eval_mask: Optional boolean mask of shape (B, M) for evaluated coordinates A_b.
    """
    if coord_log_probs.ndim == 1:
        return -coord_log_probs.mean()
    if eval_mask is None:
        return -coord_log_probs.mean(dim=-1).mean()
    mask_f = eval_mask.to(coord_log_probs.dtype)
    denom = torch.clamp(mask_f.sum(dim=-1), min=1.0)
    per_example = (coord_log_probs * mask_f).sum(dim=-1) / denom
    valid_examples = mask_f.sum(dim=-1) > 0
    if valid_examples.any():
        return -per_example[valid_examples].mean()
    return torch.zeros((), device=coord_log_probs.device, dtype=coord_log_probs.dtype)


def anchored_output_ranking_loss(
    score_matrix: torch.Tensor,
    temperature: float = 0.10,
    positive_indices: torch.Tensor | None = None,
) -> torch.Tensor:
    """Compute anchored output-likelihood InfoNCE ranking loss (Eq. 6 in POMA).

    Given a B x C matrix where entry (b, c) is s_theta(a_b, u_c), contrasts the
    matched tuple (a_b, u_b^+) against empirical support-matched negatives in C_b.
    By Proposition 1, differences s_theta(a_b, u_c) - s_theta(a_b, u_b^+) equal
    normalized log-likelihood ratios in output space.
    """
    if temperature <= 0.0:
        raise ValueError(f"Ranking temperature must be > 0, got {temperature}")
    bsz = score_matrix.shape[0]
    if positive_indices is None:
        positive_indices = torch.arange(bsz, device=score_matrix.device)
    logits = score_matrix / temperature
    return F.cross_entropy(logits, positive_indices)


class PMIBidirectionalScorer(nn.Module):
    """Scale- and unit-invariant bidirectional output-likelihood alignment (Section 2.4).

    Addresses the fundamental entropy/scale asymmetry between discrete sequence
    log-probabilities (bounded <= 0) and continuous differential log-densities
    (unbounded, unit-dependent):
      1. Centers each direction against its context-free marginal log-likelihood
         Delta ell_X(X | Y) = ell(X | Y) - ell(X | empty),
         Delta ell_Y(Y | X) = ell(Y | X) - ell(Y | empty).
         Under any smooth invertible coordinate reparameterization z = T(y),
         the log-Jacobian log |T'(y)| cancels identically in Delta ell_Y(Y | X).
      2. Parameterizes alpha = sigmoid(eta_X - eta_Y) via inverse estimator
         variance (precision weighting), preventing trivial InfoNCE scale collapse.
    """

    def __init__(self, init_alpha: float = 0.5, momentum: float = 0.05, learnable: bool = True) -> None:
        super().__init__()
        init_logit = float(torch.logit(torch.tensor(init_alpha).clamp(1e-3, 1.0 - 1e-3)).item())
        if learnable:
            self.logit_alpha = nn.Parameter(torch.tensor(init_logit, dtype=torch.float32))
        else:
            self.register_buffer("logit_alpha", torch.tensor(init_logit, dtype=torch.float32))
        self.momentum = momentum
        self.register_buffer("ema_var_xy", torch.tensor(1.0, dtype=torch.float32))
        self.register_buffer("ema_var_yx", torch.tensor(1.0, dtype=torch.float32))

    @property
    def alpha(self) -> torch.Tensor:
        return torch.sigmoid(self.logit_alpha)

    @property
    def precision_optimal_alpha(self) -> torch.Tensor:
        """Closed-form inverse-variance weight Var(PMI_{Y|X}) / (Var(PMI_{X|Y}) + Var(PMI_{Y|X}))."""
        denom = torch.clamp(self.ema_var_xy + self.ema_var_yx, min=1e-8)
        return self.ema_var_yx / denom

    def forward(
        self,
        ell_x_given_y: torch.Tensor,
        ell_y_given_x: torch.Tensor,
        ell_x_marginal: torch.Tensor | None = None,
        ell_y_marginal: torch.Tensor | None = None,
        use_precision_standardization: bool = True,
    ) -> torch.Tensor:
        pmi_xy = ell_x_given_y - ell_x_marginal if ell_x_marginal is not None else ell_x_given_y
        pmi_yx = ell_y_given_x - ell_y_marginal if ell_y_marginal is not None else ell_y_given_x

        if self.training and pmi_xy.numel() >= 4:
            with torch.no_grad():
                v_xy = torch.clamp(pmi_xy.detach().var(), min=1e-4)
                v_yx = torch.clamp(pmi_yx.detach().var(), min=1e-4)
                self.ema_var_xy.mul_(1.0 - self.momentum).add_(self.momentum * v_xy)
                self.ema_var_yx.mul_(1.0 - self.momentum).add_(self.momentum * v_yx)

        if use_precision_standardization:
            pmi_xy = pmi_xy / torch.sqrt(torch.clamp(self.ema_var_xy, min=1e-4))
            pmi_yx = pmi_yx / torch.sqrt(torch.clamp(self.ema_var_yx, min=1e-4))

        a = self.alpha
        return a * pmi_xy + (1.0 - a) * pmi_yx


def metric_soft_output_ranking_loss(
    score_matrix: torch.Tensor,
    target_values: torch.Tensor,
    target_sigma: torch.Tensor | None = None,
    temperature: float = 0.15,
    label_tau: float = 0.35,
) -> torch.Tensor:
    """Noise-aware continuous metric-soft output-likelihood ranking loss (L_POMA^soft).

    Eliminates InfoNCE false-negative collisions on continuous assays: when two molecules or
    antibodies b, c in a minibatch have nearly indistinguishable assay values |y_b - y_c| << tau_y
    (or within experimental replicate noise sqrt(sigma_b^2 + sigma_c^2)), both share soft target
    probability mass w_{bc} proportional to exp(-|y_b - y_c| / eff_tau_{bc}) rather than forcing
    artificial repulsion between near-ties.
    """
    if temperature <= 0.0 or label_tau <= 0.0:
        raise ValueError("temperature and label_tau must be > 0")
    y = target_values.reshape(-1)
    diff = torch.abs(y.unsqueeze(1) - y.unsqueeze(0))  # (B, B)
    if target_sigma is not None:
        s = torch.clamp(target_sigma.reshape(-1), min=0.0)
        eff_tau = torch.sqrt(label_tau ** 2 + s.unsqueeze(1).pow(2) + s.unsqueeze(0).pow(2))
    else:
        eff_tau = label_tau
    soft_targets = F.softmax(-diff / eff_tau, dim=-1).detach()
    log_pred = F.log_softmax(score_matrix / temperature, dim=-1)
    return -(soft_targets * log_pred).sum(dim=-1).mean()


def analytical_gaussian_crps_loss(
    mu: torch.Tensor,
    var: torch.Tensor,
    target: torch.Tensor,
    mask: torch.Tensor | None = None,
) -> torch.Tensor:
    """Differentiable closed-form Continuous Ranked Probability Score (CRPS) for N(mu, var).

    CRPS(N(mu, sigma^2), y) = sigma * [z * (2 Phi(z) - 1) + 2 phi(z) - 1 / sqrt(pi)],  z = (y - mu)/sigma.
    Strictly proper scoring rule with linear tail growth (robust to outliers while calibrating sigma).
    """
    std = torch.sqrt(torch.clamp(var, min=1e-6))
    z = (target - mu) / std
    cdf = 0.5 * (1.0 + torch.erf(z / math.sqrt(2.0)))
    pdf = torch.exp(-0.5 * z.pow(2)) / math.sqrt(2.0 * math.pi)
    crps = std * (z * (2.0 * cdf - 1.0) + 2.0 * pdf - 1.0 / math.sqrt(math.pi))
    if mask is None:
        return crps.mean()
    m = mask.to(crps.dtype)
    return (crps * m).sum() / torch.clamp(m.sum(), min=1.0)
