"""Unified Discrete-Vocabulary (`LogiCA`) + Continuous/Categorical Assay (`POMA`) Contextualizer.

Combines:
1. `LogiCAResidueConditioner` (Shao et al., 2026):
   Conditions native 20-amino-acid language-model residue distributions `pi_0(x_i | X_{-i})`
   jointly on target antigen context `X_Ag` and natural-language assay/design prompts `P` via
   cross-attention and a zero-initialized `tanh(0)` residual logit gate:
       ell_theta(a | X_{Ab,-i}, X_Ag, P) = ell_0(a | X_{Ab,-i}) + tanh(g) * Delta_theta(a | i, X_Ag, P).
   Guarantees exact step-0 equivalence (`g = 0 => pi_theta == pi_0`) while shifting CDR residue
   proposals away from hydrophobic/polyreactive traps during inverse design.
2. `LogiCAPOMAModel`:
   Shares a cross-modal `(Antibody, Antigen, Prompt)` contextualizer across:
   - Discrete sequence token vocabulary `Delta(V_20)` (`LogiCA`),
   - Coupled continuous multi-assay output densities `N(mu_theta, D_theta + U_theta U_theta^T)`
     with exact Woodbury missing-data NLL, Schur-complement triage conditioning, and CRN region scoring,
   - Discrete 3-class clinical construct pass/questionable/fail PMFs `Cat(pi_{theta,c})`,
   - Closed-form `AbRank` (Liu, Pelissier et al., 2026) 3-state relational probabilities
     `{-1: Depleted, 0: Neutral, +1: Improved}` via exact Gaussian difference integration.
"""

from __future__ import annotations

import math

import torch
import torch.nn as nn
import torch.nn.functional as F

from poma.models.architecture import InputStandardizer
from poma.models.heads import CategoricalOutputHead, LowRankMVNDensityHead, _log_ndtr_interval


def abrank_3state_from_gaussian(
    mu1: torch.Tensor,
    var1: torch.Tensor,
    mu2: torch.Tensor,
    var2: torch.Tensor,
    m_impact: float = 1.00,
    m_neutral: float = 0.30,
    diff_var: torch.Tensor | None = None,
    normalize_3state: bool = True,
) -> dict[str, torch.Tensor]:
    """Closed-form swap-symmetric AbRank 3-state relational probabilities from POMA predictive densities.

    For `s_1 ~ N(mu_1, var_1)` and `s_2 ~ N(mu_2, var_2)`, `Delta = s_1 - s_2 ~ N(mu_1 - mu_2, sigma_Delta^2)`
    where `sigma_Delta^2 = diff_var` when provided (e.g., Last-Layer Laplace pairwise differential variance
    `var_ale_1 + var_ale_2 + ||(phi_1 - phi_2)^T L_W||_2^2`) and `var_1 + var_2` otherwise.

    When `m_impact > m_neutral` (because AbRank excludes ambiguous buffer mutations `m_neutral < |Delta y| < m_impact`)
    and `normalize_3state=True` (default), conditions on the evaluated 3-state event
    `E = {|Delta| <= m_neutral} U {|Delta| >= m_impact}` so `P(-1) + P(0) + P(+1) == 1` identically
    while preserving exact swap antisymmetry `P(+1 | 1,2) == P(-1 | 2,1)` and even symmetry `P(0 | 1,2) == P(0 | 2,1)`.
    When `m_impact == m_neutral`, the raw intervals partition `R` directly with `log_norm == 0`.
    """
    d_mu = mu1 - mu2
    eff_var = diff_var if diff_var is not None else (var1 + var2)
    std_d = torch.sqrt(torch.clamp(eff_var, min=1e-4))

    z_imp_lo = (float(m_impact) - d_mu) / std_d
    z_imp_hi = torch.full_like(z_imp_lo, 30.0)
    lp_pos_raw = _log_ndtr_interval(z_imp_lo, z_imp_hi)

    z_dep_lo = torch.full_like(z_imp_lo, -30.0)
    z_dep_hi = (-float(m_impact) - d_mu) / std_d
    lp_neg_raw = _log_ndtr_interval(z_dep_lo, z_dep_hi)

    z_neu_lo = (-float(m_neutral) - d_mu) / std_d
    z_neu_hi = (float(m_neutral) - d_mu) / std_d
    lp_neu_raw = _log_ndtr_interval(z_neu_lo, z_neu_hi)

    if normalize_3state:
        log_z = torch.logsumexp(torch.stack([lp_neg_raw, lp_neu_raw, lp_pos_raw], dim=-1), dim=-1)
        lp_pos = lp_pos_raw - log_z
        lp_neu = lp_neu_raw - log_z
        lp_neg = lp_neg_raw - log_z
    else:
        lp_pos, lp_neu, lp_neg = lp_pos_raw, lp_neu_raw, lp_neg_raw

    p_neu_raw = torch.clamp(lp_neu_raw.exp(), 0.0, 1.0)
    p_neu = torch.clamp(lp_neu.exp(), 0.0, 1.0)
    snr_diff = d_mu / std_d
    expected_3state = lp_pos.exp() - lp_neg.exp()

    return {
        "pred_diff": 0.65 * d_mu + 0.35 * snr_diff,
        "snr_diff": snr_diff,
        "expected_3state": expected_3state,
        "pred_impact": 1.0 - p_neu_raw,
        "prob_neutral": p_neu,
        "log_prob_improved": lp_pos,
        "log_prob_neutral": lp_neu,
        "log_prob_depleted": lp_neg,
        "raw_log_prob_improved": lp_pos_raw,
        "raw_log_prob_neutral": lp_neu_raw,
        "raw_log_prob_depleted": lp_neg_raw,
    }


class LogiCAResidueConditioner(nn.Module):
    """Zero-initialized `tanh(0)` native 20-AA logit conditioner (`LogiCA` discrete channel).

    Given base language-model per-residue 20-AA log-probabilities `base_lps` `(B, L, 20)`
    (from `ESM-2` or `AbLang2-Paired`), antibody sequence context `ab_vec` `(B, D_ab)`,
    antigen context `ag_vec` `(B, D_ag)`, and specification prompt bank `prompt_vec` `(B, D_prm)`,
    computes position-wise conditioned amino-acid log-probabilities `(B, L, 20)`.
    """

    def __init__(
        self,
        ab_dim: int,
        ag_dim: int,
        prompt_dim: int,
        hidden_dim: int = 192,
        max_positions: int = 260,
        num_heads: int = 4,
        dropout: float = 0.10,
    ) -> None:
        super().__init__()
        self.hidden_dim = hidden_dim
        self.max_positions = max_positions

        self.res_in = nn.Sequential(
            nn.Linear(20, hidden_dim),
            nn.LayerNorm(hidden_dim),
            nn.GELU(),
        )
        self.pos_emb = nn.Embedding(max_positions, hidden_dim)
        nn.init.normal_(self.pos_emb.weight, mean=0.0, std=0.02)

        self.ab_ctx = nn.Sequential(nn.Linear(ab_dim, hidden_dim * 2), nn.LayerNorm(hidden_dim * 2), nn.GELU())
        self.ag_ctx = nn.Sequential(nn.Linear(ag_dim, hidden_dim * 2), nn.LayerNorm(hidden_dim * 2), nn.GELU())
        self.prm_ctx = nn.Sequential(nn.Linear(prompt_dim, hidden_dim * 2), nn.LayerNorm(hidden_dim * 2), nn.GELU())

        self.cross_attn = nn.MultiheadAttention(
            embed_dim=hidden_dim,
            num_heads=num_heads,
            dropout=dropout,
            batch_first=True,
        )
        self.ffn = nn.Sequential(
            nn.LayerNorm(hidden_dim),
            nn.Linear(hidden_dim, hidden_dim),
            nn.GELU(),
            nn.Linear(hidden_dim, 20, bias=False),
        )
        # Standard Xavier scale (not 0.02!) avoids double-zero bottleneck with `tanh(3 * logica_gate)`:
        # preserves bit-exact Step-0 identity (`tanh(0) == 0`) while giving ~25x stronger Step-1 gate opening!
        nn.init.xavier_uniform_(self.ffn[-1].weight, gain=1.0)
        self.logica_gate = nn.Parameter(torch.zeros(1))

    def forward(
        self,
        base_aa_logprobs: torch.Tensor,
        ab_vec: torch.Tensor,
        ag_vec: torch.Tensor,
        prompt_vec: torch.Tensor,
        residue_mask: torch.Tensor | None = None,
    ) -> torch.Tensor:
        """Return normalized conditioned per-residue 20-AA log-probabilities `(B, L, 20)`."""
        base_norm = F.log_softmax(base_aa_logprobs, dim=-1)
        scale = torch.tanh(3.0 * self.logica_gate).to(base_norm.dtype)
        if not torch.is_grad_enabled() and float(scale.abs().item()) == 0.0:
            return base_norm

        bsz, seq_len, _ = base_norm.shape
        pos_ids = torch.arange(min(seq_len, self.max_positions), device=base_norm.device)
        if seq_len > self.max_positions:
            pos_ids = torch.cat(
                [pos_ids, torch.full((seq_len - self.max_positions,), self.max_positions - 1, device=base_norm.device)]
            )
        q = self.res_in(base_norm) + self.pos_emb(pos_ids).unsqueeze(0)

        # Build 6 context tokens: 2 antibody scaffold + 2 antigen epitope + 2 prompt specification tokens
        ctx_ab = self.ab_ctx(ab_vec).view(bsz, 2, self.hidden_dim)
        ctx_ag = self.ag_ctx(ag_vec).view(bsz, 2, self.hidden_dim)
        ctx_pr = self.prm_ctx(prompt_vec).view(bsz, 2, self.hidden_dim)
        ctx = torch.cat([ctx_ab, ctx_ag, ctx_pr], dim=1)  # (B, 6, H)

        attn_out, _ = self.cross_attn(query=q, key=ctx, value=ctx, need_weights=False)
        delta_logits = self.ffn(q + attn_out)
        if residue_mask is not None:
            delta_logits = delta_logits * residue_mask.unsqueeze(-1).to(delta_logits.dtype)

        return F.log_softmax(base_norm + scale * delta_logits, dim=-1)

    def cdr_log_likelihood_ratio(
        self,
        base_aa_logprobs: torch.Tensor,
        target_aa_indices: torch.Tensor,
        cdr_mask: torch.Tensor,
        ab_vec: torch.Tensor,
        ag_vec: torch.Tensor,
        prompt_vec: torch.Tensor,
    ) -> torch.Tensor:
        """Compute background-cancelled LogiCA CDR log-odds ratio:
            1/|CDR| sum_{i in CDR} [log pi_theta(x_i | X_{-i}, Ag, P) - log pi_0(x_i | X_{-i})].
        """
        base_norm = F.log_softmax(base_aa_logprobs, dim=-1)
        cond_norm = self.forward(base_norm, ab_vec=ab_vec, ag_vec=ag_vec, prompt_vec=prompt_vec, residue_mask=cdr_mask)
        safe_idx = torch.clamp(target_aa_indices, 0, 19).unsqueeze(-1)
        lp_0 = base_norm.gather(-1, safe_idx).squeeze(-1)
        lp_c = cond_norm.gather(-1, safe_idx).squeeze(-1)
        mask_f = cdr_mask.to(lp_c.dtype)
        return ((lp_c - lp_0) * mask_f).sum(dim=-1) / torch.clamp(mask_f.sum(dim=-1), min=1.0)


class LogiCAPOMAModel(nn.Module):
    """Unified Discrete-Vocabulary (`LogiCA`) + Coupled Continuous/Categorical Output (`POMA`) Model.

    Jointly aligns:
      1. Discrete antibody residue distributions `pi_theta(x_i | X_{Ab,-i}, X_Ag, P) in Delta(V_20)`,
      2. Coupled continuous assay densities `N(mu_theta, D_theta + U_theta U_theta^T)` (`K_cont` coords),
      3. Discrete clinical construct pass/questionable/fail PMFs `Cat(pi_{theta,c})` (`K_cat` coords).
    """

    def __init__(
        self,
        ab_dim: int,
        ag_dim: int,
        prompt_dim: int,
        hidden_dim: int = 256,
        covariance_rank: int = 6,
        num_cat_classes: int = 3,
        dropout: float = 0.10,
    ) -> None:
        super().__init__()
        self.ab_std = InputStandardizer(ab_dim)
        self.ag_std = InputStandardizer(ag_dim)
        self.prm_std = InputStandardizer(prompt_dim)

        self.ab_proj = nn.Sequential(
            nn.Linear(ab_dim, hidden_dim),
            nn.LayerNorm(hidden_dim),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim, hidden_dim),
            nn.LayerNorm(hidden_dim),
        )
        self.ag_proj = nn.Sequential(
            nn.Linear(ag_dim, hidden_dim),
            nn.LayerNorm(hidden_dim),
            nn.GELU(),
            nn.Linear(hidden_dim, hidden_dim),
            nn.LayerNorm(hidden_dim),
        )
        # Paratope-epitope bilinear + concatenation fusion (`[z_ab, z_ag, z_ab * z_ag]` -> `hidden_dim`)
        self.complex_fusion = nn.Sequential(
            nn.Linear(hidden_dim * 3, hidden_dim),
            nn.LayerNorm(hidden_dim),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim, hidden_dim),
            nn.LayerNorm(hidden_dim),
        )

        self.prompt_proj = nn.Sequential(
            nn.Linear(prompt_dim, hidden_dim),
            nn.LayerNorm(hidden_dim),
            nn.GELU(),
            nn.Linear(hidden_dim, hidden_dim),
            nn.LayerNorm(hidden_dim),
        )
        self.film_gamma = nn.Linear(hidden_dim, hidden_dim)
        self.film_beta = nn.Linear(hidden_dim, hidden_dim)
        self.out_norm = nn.LayerNorm(hidden_dim)

        # Channel 1: Discrete LogiCA residue vocabulary conditioner
        self.logica_head = LogiCAResidueConditioner(
            ab_dim=hidden_dim,
            ag_dim=hidden_dim,
            prompt_dim=hidden_dim,
            hidden_dim=min(hidden_dim, 192),
            dropout=dropout,
        )
        # Channel 2: Coupled continuous Low-Rank MVN output density head
        self.cont_head = LowRankMVNDensityHead(hidden_dim=hidden_dim, rank=covariance_rank, min_var=0.10)
        # Channel 3: Discrete clinical construct pass/questionable/fail categorical head
        self.cat_head = CategoricalOutputHead(hidden_dim=hidden_dim, num_classes=num_cat_classes)

        # Multi-token Paratope-Epitope & Prompt-Region Cross-Attention (active when 3D token tensors are passed)
        with torch.random.fork_rng():
            torch.manual_seed(202603)
            self.ab_pos = nn.Parameter(torch.randn(1, 16, hidden_dim) * 0.02)
            self.ag_pos = nn.Parameter(torch.randn(1, 16, hidden_dim) * 0.02)
            self.paratope_epitope_attn = nn.MultiheadAttention(
                embed_dim=hidden_dim, num_heads=4, dropout=dropout, batch_first=True
            )
            self.prompt_region_attn = nn.MultiheadAttention(
                embed_dim=hidden_dim, num_heads=4, dropout=dropout, batch_first=True
            )
            self.region_gate = nn.Parameter(torch.full((1,), 0.08))

    def fit_standardizers(self, ab_x: torch.Tensor, ag_x: torch.Tensor, prm_x: torch.Tensor) -> None:
        self.ab_std.fit_tensor(ab_x, freeze=True)
        self.ag_std.fit_tensor(ag_x, freeze=True)
        self.prm_std.fit_tensor(prm_x, freeze=True)

    @staticmethod
    def _ensure_multi_token_views(x_proj: torch.Tensor) -> torch.Tensor:
        """Ensure projected antibody/antigen states have `M >= 2` mutually orthogonal, sign-preserving tokens."""
        if x_proj.ndim == 3 and x_proj.shape[1] > 1:
            return x_proj
        v0 = x_proj if x_proj.ndim == 2 else x_proj.squeeze(1)
        b_sz, h_dim = v0.shape
        n_bands = 4
        toks = torch.zeros(b_sz, n_bands, h_dim, device=v0.device, dtype=v0.dtype)
        scale = math.sqrt(float(n_bands))
        for k in range(n_bands):
            lo = (k * h_dim) // n_bands
            hi = ((k + 1) * h_dim) // n_bands
            toks[:, k, lo:hi] = v0[:, lo:hi] * scale
        return toks

    def _encode_tokens(self, ab_x: torch.Tensor, ag_x: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
        """Encode 2D `(B, D)` or 3D `(B, M, D)` antibody and antigen states with active paratope-epitope cross-attention."""
        ab_raw = self.ab_proj(self.ab_std(ab_x))
        ag_raw = self.ag_proj(self.ag_std(ag_x))
        is_ab_3d = ab_raw.ndim == 3 and ab_raw.shape[1] > 1
        is_ag_3d = ag_raw.ndim == 3 and ag_raw.shape[1] > 1
        ab_t = self._ensure_multi_token_views(ab_raw)
        ag_t = self._ensure_multi_token_views(ag_raw)
        m_ab, m_ag = ab_t.shape[1], ag_t.shape[1]
        ab_pos = self.ab_pos[:, : min(m_ab, self.ab_pos.shape[1]), :]
        if m_ab > ab_pos.shape[1]:
            ab_pos = F.pad(ab_pos, (0, 0, 0, m_ab - ab_pos.shape[1]))
        ag_pos = self.ag_pos[:, : min(m_ag, self.ag_pos.shape[1]), :]
        if m_ag > ag_pos.shape[1]:
            ag_pos = F.pad(ag_pos, (0, 0, 0, m_ag - ag_pos.shape[1]))
        ab_seq = ab_t + ab_pos
        ag_seq = ag_t + ag_pos
        pe_out, _ = self.paratope_epitope_attn(ab_seq, ag_seq, ag_seq, need_weights=False)
        g_reg = torch.tanh(self.region_gate)
        cplx_tokens = ab_seq + g_reg * pe_out
        if is_ab_3d:
            z_ab = cplx_tokens.mean(dim=1)
        else:
            ab_base = ab_raw if ab_raw.ndim == 2 else ab_raw.squeeze(1)
            z_ab = ab_base + g_reg * pe_out.mean(dim=1)
        if is_ag_3d:
            z_ag = ag_seq.mean(dim=1)
        else:
            z_ag = ag_raw if ag_raw.ndim == 2 else ag_raw.squeeze(1)
        z_cplx = self.complex_fusion(torch.cat([z_ab, z_ag, z_ab * z_ag], dim=-1)) + z_ab
        return cplx_tokens, z_cplx, z_ab, z_ag

    def encode_complex(self, ab_x: torch.Tensor, ag_x: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        """Return `(z_complex, z_ab, z_ag)` each of shape `(B, hidden_dim)`."""
        _, z_cplx, z_ab, z_ag = self._encode_tokens(ab_x, ag_x)
        return z_cplx, z_ab, z_ag

    def encode_assay_readouts(
        self,
        ab_x: torch.Tensor,
        ag_x: torch.Tensor,
        prompt_bank: torch.Tensor,
    ) -> torch.Tensor:
        """Compute `(B, K, hidden_dim)` prompt-conditioned coordinate readouts for continuous or categorical assays."""
        cplx_tokens, z_cplx, _, _ = self._encode_tokens(ab_x, ag_x)
        p_proj = self.prompt_proj(self.prm_std(prompt_bank))  # (K, D) or (B, K, D)
        if p_proj.ndim == 2:
            p_grid = p_proj.unsqueeze(0).expand(ab_x.shape[0], -1, -1)
        else:
            p_grid = p_proj
        gamma = torch.tanh(self.film_gamma(p_grid))
        beta = self.film_beta(p_grid)
        base = (1.0 + gamma) * z_cplx.unsqueeze(1) + beta
        if cplx_tokens is not None:
            reg_out, _ = self.prompt_region_attn(p_grid, cplx_tokens, cplx_tokens, need_weights=False)
            base = base + torch.tanh(self.region_gate) * reg_out
        return self.out_norm(base)

    def conditioned_residue_logprobs(
        self,
        base_aa_logprobs: torch.Tensor,
        ab_x: torch.Tensor,
        ag_x: torch.Tensor,
        spec_prompt: torch.Tensor,
        residue_mask: torch.Tensor | None = None,
    ) -> torch.Tensor:
        """Compute LogiCA antigen- & prompt-conditioned 20-AA log-probabilities `(B, L, 20)`."""
        _, z_ab, z_ag = self.encode_complex(ab_x, ag_x)
        p_s = self.prompt_proj(self.prm_std(spec_prompt))
        if p_s.ndim == 1:
            p_s = p_s.unsqueeze(0).expand(ab_x.shape[0], -1)
        elif p_s.shape[0] == 1 and ab_x.shape[0] > 1:
            p_s = p_s.expand(ab_x.shape[0], -1)
        return self.logica_head(base_aa_logprobs, ab_vec=z_ab, ag_vec=z_ag, prompt_vec=p_s, residue_mask=residue_mask)

    def logica_cdr_score(
        self,
        base_aa_logprobs: torch.Tensor,
        target_aa_indices: torch.Tensor,
        cdr_mask: torch.Tensor,
        ab_x: torch.Tensor,
        ag_x: torch.Tensor,
        spec_prompt: torch.Tensor,
    ) -> torch.Tensor:
        """Compute background-cancelled LogiCA CDR log-likelihood ratio `(B,)`."""
        _, z_ab, z_ag = self.encode_complex(ab_x, ag_x)
        p_s = self.prompt_proj(self.prm_std(spec_prompt))
        if p_s.ndim == 1:
            p_s = p_s.unsqueeze(0).expand(ab_x.shape[0], -1)
        elif p_s.shape[0] == 1 and ab_x.shape[0] > 1:
            p_s = p_s.expand(ab_x.shape[0], -1)
        return self.logica_head.cdr_log_likelihood_ratio(
            base_aa_logprobs=base_aa_logprobs,
            target_aa_indices=target_aa_indices,
            cdr_mask=cdr_mask,
            ab_vec=z_ab,
            ag_vec=z_ag,
            prompt_vec=p_s,
        )


def mh_joint_sequence_continuous_step(
    curr_idx: int,
    log_prior_x: torch.Tensor,
    mu_x: torch.Tensor,
    cov_x: torch.Tensor,
    clamped_indices: list[int],
    free_indices: list[int],
    z_clamped: torch.Tensor,
    proposal_logprobs_fn,
    generator: torch.Generator | None = None,
    use_mh_correction: bool = True,
) -> dict[str, object]:
    """Metropolis-Hastings-corrected blocked joint `(X, Z_A | Z_B = z_B^*)` Markov transition (Theory B).

    Target joint distribution over discrete candidate sequences `X` and unobserved continuous assays `Z_A`:
        pi_theta(X, Z_A | Z_B = z_B^*) proportional to p_0(X) * q_theta(Z_A, z_B^* | X),
    where `p_0(X) proportional to exp(log_prior_x[X])` is a proper sequence prior over the discrete state space
    and `q_theta(Z | X) = N(mu_x[X], cov_x[X])` is the coupled POMA continuous output density.

    Alternates two stationary-preserving kernels:
      1. Exact Schur-complement continuous update `Z_A^{(t+1)} ~ q_theta(Z_A | X^{(t)}, Z_B = z_B^*)`
         (acceptance probability identically 1).
      2. Discrete sequence proposal `X' ~ Q_prop(. | X^{(t)}, Z_A^{(t+1)}, z_B^*)` accepted with exact MH ratio
         `alpha(X -> X') = min(1, [p_0(X') q(Z' | X') Q(X | X')] / [p_0(X) q(Z' | X) Q(X' | X)])`.
         Even when `Q_prop` is derived from an unnormalized / non-consistent masked PLM pseudo-likelihood
         (`LogiCA`), the MH correction guarantees exact detailed balance and stationary invariance!
    """
    device, dtype = mu_x.device, mu_x.dtype
    b_idx = torch.tensor(clamped_indices, dtype=torch.long, device=device)
    a_idx = torch.tensor(free_indices, dtype=torch.long, device=device)
    k_tot = mu_x.shape[-1]

    # Block 1: Exact Schur conditional draw Z_A | X^{(t)}, Z_B = z_B^*
    mu_cur = mu_x[curr_idx]
    sig_cur = cov_x[curr_idx]
    s_bb = sig_cur[b_idx][:, b_idx] + 1e-6 * torch.eye(len(clamped_indices), device=device, dtype=dtype)
    s_ab = sig_cur[a_idx][:, b_idx]
    s_aa = sig_cur[a_idx][:, a_idx]
    diff_b = z_clamped.to(device=device, dtype=dtype) - mu_cur[b_idx]
    mu_a_cond = mu_cur[a_idx] + s_ab @ torch.linalg.solve(s_bb, diff_b)
    cov_a_cond = s_aa - s_ab @ torch.linalg.solve(s_bb, s_ab.T)
    cov_a_cond = 0.5 * (cov_a_cond + cov_a_cond.T) + 1e-5 * torch.eye(len(free_indices), device=device, dtype=dtype)
    chol_a = torch.linalg.cholesky(cov_a_cond)
    z_eps = torch.randn((len(free_indices),), generator=generator, device=device, dtype=dtype)
    z_a_next = mu_a_cond + chol_a @ z_eps

    z_full = torch.empty((k_tot,), device=device, dtype=dtype)
    z_full[b_idx] = z_clamped.to(device=device, dtype=dtype)
    z_full[a_idx] = z_a_next

    def _log_joint_density(idx: int) -> float:
        m_i = mu_x[idx]
        s_i = 0.5 * (cov_x[idx] + cov_x[idx].T) + 1e-5 * torch.eye(k_tot, device=device, dtype=dtype)
        chol_i = torch.linalg.cholesky(s_i)
        diff_i = (z_full - m_i).unsqueeze(-1)
        sol_i = torch.cholesky_solve(diff_i, chol_i).squeeze(-1)
        logdet_i = 2.0 * torch.diagonal(chol_i).log().sum()
        lp_z = -0.5 * ((z_full - m_i).dot(sol_i) + logdet_i + float(k_tot) * math.log(2.0 * math.pi))
        return float(log_prior_x[idx].item() + lp_z.item())

    # Block 2: Proposal Q(. | curr_idx, z_full) & Metropolis-Hastings acceptance check
    log_q_fwd = F.log_softmax(proposal_logprobs_fn(curr_idx, z_full), dim=-1)
    probs_fwd = torch.clamp(log_q_fwd.exp(), min=0.0)
    probs_fwd = probs_fwd / torch.clamp(probs_fwd.sum(), min=1e-12)
    prop_idx = int(torch.multinomial(probs_fwd, num_samples=1, generator=generator).item())

    log_pi_cur = _log_joint_density(curr_idx)
    log_pi_prop = _log_joint_density(prop_idx)

    if not use_mh_correction:
        return {
            "next_idx": prop_idx,
            "z_a_next": z_a_next,
            "z_full": z_full,
            "accepted": True,
            "log_alpha": 0.0,
            "log_target_energy": log_pi_prop,
        }

    log_q_rev = F.log_softmax(proposal_logprobs_fn(prop_idx, z_full), dim=-1)
    log_alpha = (log_pi_prop + float(log_q_rev[curr_idx].item())) - (log_pi_cur + float(log_q_fwd[prop_idx].item()))
    u_acc = float(torch.rand((), generator=generator, device=device, dtype=dtype).item())
    accepted = math.log(max(u_acc, 1e-12)) < min(0.0, log_alpha)
    next_idx = prop_idx if accepted else curr_idx
    return {
        "next_idx": next_idx,
        "z_a_next": z_a_next,
        "z_full": z_full,
        "accepted": bool(accepted),
        "log_alpha": float(min(0.0, log_alpha)),
        "log_target_energy": log_pi_prop if accepted else log_pi_cur,
    }


def _factor_box_prob_single(
    mu: torch.Tensor,
    diag_var: torch.Tensor,
    u_factor: torch.Tensor,
    lower: torch.Tensor,
    upper: torch.Tensor,
    eta: torch.Tensor,
    active_mask: torch.Tensor | None = None,
) -> torch.Tensor:
    """Compute exact analytic factor-conditioned box probability h_x(eta) (V39 Eq. v39:h / V40 Eq. v40:gaussianh).

    Parameters
    ----------
    mu : `(K,)` predictive mean
    diag_var : `(K,)` positive diagonal variance
    u_factor : `(K, r)` low-rank covariance loading
    lower, upper : `(K,)` target box bounds
    eta : `(..., r)` latent factor draw(s)
    """
    from poma.models.heads import _log_ndtr_interval

    std = torch.sqrt(torch.clamp(diag_var, min=1e-8))
    shift = torch.matmul(eta, u_factor.T)  # (..., K)
    a_std = (lower - mu - shift) / std
    b_std = (upper - mu - shift) / std
    lp = _log_ndtr_interval(a_std, b_std)
    if active_mask is not None:
        lp = lp * active_mask.to(dtype=lp.dtype)
    return torch.exp(torch.clamp(lp.sum(dim=-1), min=-60.0, max=0.0))


def v39_pseudo_marginal_mh_step(
    curr_idx: int,
    curr_r_hat: float,
    log_w: torch.Tensor,
    mu_all: torch.Tensor,
    diag_var_all: torch.Tensor,
    u_all: torch.Tensor,
    lower: torch.Tensor,
    upper: torch.Tensor,
    proposal_logprobs_fn,
    active_mask: torch.Tensor | None = None,
    m_factors: int = 8,
    generator: torch.Generator | None = None,
    refresh_current_on_reject: bool = False,
) -> dict[str, object]:
    """V39 Theorem `v39:pmthm`: Exact POMA Pseudo-Marginal Metropolis-Hastings transition.

    Targets the coherent event-conditioned sequence distribution:
        pi_R(x) proportional to w(x) * r(x),  where r(x) = Pr_theta(Z in R | x) = E_eta[h_x(eta)].

    For each proposed sequence `x' ~ Q(. | x)`, draws `m_factors` fresh standard-normal latent factors
    `eta' ~ N(0, I_r)` to form the unbiased Rao-Blackwellized estimator `r_hat_m(x', u')` (Theorem `v39:rb`),
    and accepts with exact pseudo-marginal ratio:
        alpha_PM = min(1, [w(x') r_hat(x', u') Q(x | x')] / [w(x) r_hat(x, u) Q(x' | x)]).

    Retaining BOTH `x` and `curr_r_hat` on rejection preserves exact detailed balance with sequence marginal
    `pi_R(x)` for EVERY `m_factors >= 1`. Setting `refresh_current_on_reject=True` intentionally activates
    the invalid independent-refresh variant analyzed in V39 Proposition `v39:refresh` (for ablation audits).
    """
    device, dtype = mu_all.device, mu_all.dtype
    r_dim = u_all.shape[-1]

    log_q_fwd = F.log_softmax(proposal_logprobs_fn(curr_idx), dim=-1)
    probs_fwd = torch.clamp(log_q_fwd.exp(), min=0.0)
    probs_fwd = probs_fwd / torch.clamp(probs_fwd.sum(), min=1e-12)
    prop_idx = int(torch.multinomial(probs_fwd, num_samples=1, generator=generator).item())

    eta_prop = torch.randn((m_factors, r_dim), generator=generator, device=device, dtype=dtype)
    r_hat_prop = float(
        _factor_box_prob_single(
            mu_all[prop_idx], diag_var_all[prop_idx], u_all[prop_idx], lower, upper, eta_prop, active_mask
        ).mean().item()
    )
    r_hat_prop = max(r_hat_prop, 1e-30)

    r_hat_cur = float(curr_r_hat)
    if refresh_current_on_reject or r_hat_cur <= 0.0:
        eta_cur = torch.randn((m_factors, r_dim), generator=generator, device=device, dtype=dtype)
        r_hat_cur = max(
            float(
                _factor_box_prob_single(
                    mu_all[curr_idx], diag_var_all[curr_idx], u_all[curr_idx], lower, upper, eta_cur, active_mask
                ).mean().item()
            ),
            1e-30,
        )

    log_q_rev = F.log_softmax(proposal_logprobs_fn(prop_idx), dim=-1)
    log_num = float(log_w[prop_idx].item()) + math.log(r_hat_prop) + float(log_q_rev[curr_idx].item())
    log_den = float(log_w[curr_idx].item()) + math.log(r_hat_cur) + float(log_q_fwd[prop_idx].item())
    log_alpha = min(0.0, log_num - log_den)
    u_acc = float(torch.rand((), generator=generator, device=device, dtype=dtype).item())
    accepted = math.log(max(u_acc, 1e-15)) < log_alpha

    if accepted:
        return {"next_idx": prop_idx, "next_r_hat": r_hat_prop, "accepted": True, "log_alpha": log_alpha}
    return {"next_idx": curr_idx, "next_r_hat": r_hat_cur, "accepted": False, "log_alpha": log_alpha}


def v40_factor_augmented_step(
    curr_idx: int,
    curr_eta: torch.Tensor,
    log_w: torch.Tensor,
    mu_all: torch.Tensor,
    diag_var_all: torch.Tensor,
    u_all: torch.Tensor,
    lower: torch.Tensor,
    upper: torch.Tensor,
    proposal_logprobs_fn,
    active_mask: torch.Tensor | None = None,
    generator: torch.Generator | None = None,
    use_latent_refresh: bool = True,
) -> dict[str, object]:
    """V40 Theorem `v40:blocked`: Exact Collapsed Factor-Augmented Sequence-Assay Transition.

    Maintains joint state `(x, eta)` targeting `Pi_bar(x, eta) proportional to w(x) N(eta; 0, I_r) h_x(eta)`,
    whose exact sequence marginal is `pi_R(x) proportional to w(x) r(x)` WITHOUT outer Monte Carlo integration:
      1. Move (ii): Latent refresh `eta' ~ N(0, I_r)` accepted with `min(1, h_x(eta') / h_x(eta))`.
      2. Move (iii): Sequence move `x' ~ Q(. | x, eta)` at fixed `eta` accepted with
         `min(1, [w(x') h_{x'}(eta) Q(x | x', eta)] / [w(x) h_x(eta) Q(x' | x, eta)])`.
    """
    device, dtype = mu_all.device, mu_all.dtype
    eta = curr_eta.to(device=device, dtype=dtype)
    r_dim = u_all.shape[-1]

    # Move (ii): Exact independence MH refresh of latent factor `eta` given `curr_idx`
    h_cur = max(
        float(_factor_box_prob_single(mu_all[curr_idx], diag_var_all[curr_idx], u_all[curr_idx], lower, upper, eta, active_mask).item()),
        1e-30,
    )
    eta_accepted = False
    if use_latent_refresh:
        eta_prop = torch.randn((r_dim,), generator=generator, device=device, dtype=dtype)
        h_eta_prop = max(
            float(_factor_box_prob_single(mu_all[curr_idx], diag_var_all[curr_idx], u_all[curr_idx], lower, upper, eta_prop, active_mask).item()),
            1e-30,
        )
        u_e = float(torch.rand((), generator=generator, device=device, dtype=dtype).item())
        if math.log(max(u_e, 1e-15)) < min(0.0, math.log(h_eta_prop) - math.log(h_cur)):
            eta = eta_prop
            h_cur = h_eta_prop
            eta_accepted = True

    # Move (iii): Exact sequence MH move at fixed `eta`
    log_q_fwd = F.log_softmax(proposal_logprobs_fn(curr_idx, eta), dim=-1)
    probs_fwd = torch.clamp(log_q_fwd.exp(), min=0.0)
    probs_fwd = probs_fwd / torch.clamp(probs_fwd.sum(), min=1e-12)
    prop_idx = int(torch.multinomial(probs_fwd, num_samples=1, generator=generator).item())

    h_prop = max(
        float(_factor_box_prob_single(mu_all[prop_idx], diag_var_all[prop_idx], u_all[prop_idx], lower, upper, eta, active_mask).item()),
        1e-30,
    )
    log_q_rev = F.log_softmax(proposal_logprobs_fn(prop_idx, eta), dim=-1)
    log_num = float(log_w[prop_idx].item()) + math.log(h_prop) + float(log_q_rev[curr_idx].item())
    log_den = float(log_w[curr_idx].item()) + math.log(h_cur) + float(log_q_fwd[prop_idx].item())
    log_alpha = min(0.0, log_num - log_den)
    u_x = float(torch.rand((), generator=generator, device=device, dtype=dtype).item())
    x_accepted = math.log(max(u_x, 1e-15)) < log_alpha

    return {
        "next_idx": prop_idx if x_accepted else curr_idx,
        "next_eta": eta,
        "accepted": bool(x_accepted),
        "eta_accepted": bool(eta_accepted),
        "log_alpha": float(log_alpha),
    }


def v43_three_landmark_epistasis_recovery(
    anchor: tuple[int, ...],
    site_alphabets: list[list[int]],
    landmarks_B: list[tuple[int, int]],
    landmarks_C: list[tuple[int, int]],
    landmarks_D: list[tuple[int, int]],
    energy_fn,
    reg_eps: float = 0.0,
) -> dict[str, object]:
    """V43 Theorem `v43:landmark` & Corollary `v43:aggregate`: Exact three-block landmark recovery
    of off-site low-rank pairwise epistasis from at most `1 + N + 3rN` full-energy oracle calls.

    Parameters
    ----------
    anchor : length-`L` tuple of anchor residue indices.
    site_alphabets : list of allowed residue indices per editable site `i in {0..L-1}`.
    landmarks_B, landmarks_C, landmarks_D : three disjoint blocks of `r` mutation labels `(site, aa)`
        whose `3r` site indices are all distinct (`L >= 3r`).
    energy_fn : callable taking a length-`L` tuple and returning scalar full energy `F(x)`.
    reg_eps : optional Tikhonov ridge (0.0 for exact theorem; tiny > 0 only if auditing ill-conditioned models).
    """
    import numpy as np

    r = len(landmarks_B)
    assert len(landmarks_C) == r and len(landmarks_D) == r
    sites_B = {s for s, _ in landmarks_B}
    sites_C = {s for s, _ in landmarks_C}
    sites_D = {s for s, _ in landmarks_D}
    assert len(sites_B) == r and len(sites_C) == r and len(sites_D) == r
    assert sites_B.isdisjoint(sites_C) and sites_B.isdisjoint(sites_D) and sites_C.isdisjoint(sites_D)

    cache: dict[tuple[int, ...], float] = {}

    def _query(seq: tuple[int, ...]) -> float:
        if seq not in cache:
            cache[seq] = float(energy_fn(seq))
        return cache[seq]

    def _mut1(u: tuple[int, int]) -> tuple[int, ...]:
        lst = list(anchor)
        lst[u[0]] = u[1]
        return tuple(lst)

    def _mut2(u: tuple[int, int], v: tuple[int, int]) -> tuple[int, ...]:
        assert u[0] != v[0]
        lst = list(anchor)
        lst[u[0]] = u[1]
        lst[v[0]] = v[1]
        return tuple(lst)

    f_anchor = _query(anchor)
    mut_labels: list[tuple[int, int]] = []
    for i, alph in enumerate(site_alphabets):
        for a in alph:
            if a != anchor[i]:
                mut_labels.append((i, a))

    h_single: dict[tuple[int, int], float] = {}
    for u in mut_labels:
        h_single[u] = _query(_mut1(u)) - f_anchor

    def _k_uv(u: tuple[int, int], v: tuple[int, int]) -> float:
        return _query(_mut2(u, v)) - _query(_mut1(u)) - _query(_mut1(v)) + f_anchor

    # Cross-landmark blocks M_BC, M_DC, M_DB (r x r)
    m_bc = np.array([[_k_uv(u, v) for v in landmarks_C] for u in landmarks_B], dtype=np.float64)
    m_dc = np.array([[_k_uv(u, v) for v in landmarks_C] for u in landmarks_D], dtype=np.float64)
    m_db = np.array([[_k_uv(u, v) for v in landmarks_B] for u in landmarks_D], dtype=np.float64)

    sv_bc = np.linalg.svd(m_bc, compute_uv=False)
    sv_dc = np.linalg.svd(m_dc, compute_uv=False)
    sv_db = np.linalg.svd(m_db, compute_uv=False)

    def _safe_inv(mat: np.ndarray) -> np.ndarray:
        if reg_eps > 0.0:
            u_s, s_s, vt_s = np.linalg.svd(mat, full_matrices=False)
            s_inv = s_s / (s_s * s_s + reg_eps * reg_eps)
            return (vt_s.T * s_inv[None, :]) @ u_s.T
        return np.linalg.inv(mat)

    m_dc_inv = _safe_inv(m_dc)
    m_bc_inv = _safe_inv(m_bc)
    s_b_raw = m_bc @ m_dc_inv @ m_db
    s_b = 0.5 * (s_b_raw + s_b_raw.T)
    sv_sb = np.linalg.svd(s_b, compute_uv=False)
    h_sb_inv = _safe_inv(s_b)

    # Landmark feature row t_u (1 x r) for every non-anchor mutation label u (Eq. v43:featuremap)
    t_map: dict[tuple[int, int], np.ndarray] = {}
    for u in mut_labels:
        if u[0] not in sites_B:
            t_map[u] = np.array([_k_uv(u, b) for b in landmarks_B], dtype=np.float64)
        else:
            k_uc = np.array([_k_uv(u, c) for c in landmarks_C], dtype=np.float64)
            t_map[u] = k_uc @ m_bc_inv @ s_b

    # Precompute Corollary `v43:aggregate` per-label linear shift `h_tilde_u = h_u - 0.5 * t_u S_B^{-1} t_u^T`
    h_tilde: dict[tuple[int, int], float] = {
        u: float(h_single[u] - 0.5 * float(t_map[u] @ h_sb_inv @ t_map[u]))
        for u in mut_labels
    }

    def predict_f2(seq: tuple[int, ...]) -> float:
        """Evaluate reconstructed anchored quadratic energy F^(2)(x) via V43 Corollary `v43:aggregate`."""
        s_vec = np.zeros((r,), dtype=np.float64)
        lin_sum = f_anchor
        for i, a in enumerate(seq):
            if a != anchor[i]:
                u = (i, a)
                lin_sum += h_tilde[u]
                s_vec += t_map[u]
        return float(lin_sum + 0.5 * float(s_vec @ h_sb_inv @ s_vec))

    def predict_k_uv(u: tuple[int, int], v: tuple[int, int]) -> float:
        assert u[0] != v[0]
        return float(t_map[u] @ h_sb_inv @ t_map[v])

    return {
        "rank": r,
        "num_mut_labels": len(mut_labels),
        "oracle_calls_used": len(cache),
        "oracle_calls_theoretical_bound": 1 + len(mut_labels) + 3 * r * len(mut_labels),
        "sigma_min_M_BC": float(sv_bc.min()),
        "sigma_min_M_DC": float(sv_dc.min()),
        "sigma_min_M_DB": float(sv_db.min()),
        "sigma_min_S_B": float(sv_sb.min()),
        "cond_M_BC": float(sv_bc.max() / max(sv_bc.min(), 1e-15)),
        "cond_M_DC": float(sv_dc.max() / max(sv_dc.min(), 1e-15)),
        "cond_S_B": float(sv_sb.max() / max(sv_sb.min(), 1e-15)),
        "S_B_eigenvalues": np.linalg.eigvalsh(s_b).tolist(),
        "S_B_is_pd": bool(np.all(np.linalg.eigvalsh(s_b) > 0.0)),
        "S_B": s_b,
        "S_B_inv": h_sb_inv,
        "t_map": t_map,
        "h_single": h_single,
        "h_tilde": h_tilde,
        "f_anchor": f_anchor,
        "predict_f2": predict_f2,
        "predict_k_uv": predict_k_uv,
    }


def v43_pac_proposal_tv_audit(
    log_weights: list[float] | object,
    weight_upper_bound_B: float,
    alpha: float = 0.05,
) -> dict[str, float]:
    """V43 Theorem `v43:pac`: Independent proposal audit with certified TV upper bound.

    Given independent draws `Z_1..Z_n ~ Q` with unnormalized importance weights `W_i = exp(F(Z_i) - F_tilde(Z_i))`
    bounded deterministically by `0 < W(z) <= B`, returns the (1 - alpha) Hoeffding upper confidence bound on
    `TV(Pi, Q) <= min(1, 0.5 * sqrt((v_U / mu_L^2 - 1)_+))`.
    """
    import numpy as np

    lw = np.asarray(log_weights, dtype=np.float64)
    w = np.exp(lw)
    n = int(w.size)
    b = float(weight_upper_bound_B)
    mu_hat = float(np.mean(w))
    v_hat = float(np.mean(w * w))
    h_n = math.sqrt(math.log(4.0 / max(float(alpha), 1e-12)) / (2.0 * max(n, 1)))
    mu_l = max(0.0, mu_hat - b * h_n)
    v_u = min(b * b, v_hat + (b * b) * h_n)
    if mu_l <= 0.0:
        tv_ub = 1.0
    else:
        tv_ub = min(1.0, 0.5 * math.sqrt(max(v_u / (mu_l * mu_l) - 1.0, 0.0)))
    ess_ratio = (mu_hat * mu_hat) / max(v_hat, 1e-30)
    return {
        "n_samples": float(n),
        "weight_bound_B": b,
        "mu_hat": mu_hat,
        "v_hat": v_hat,
        "mu_L": mu_l,
        "v_U": v_u,
        "tv_upper_bound": tv_ub,
        "empirical_ess_fraction": float(ess_ratio),
    }


def _v6_ar_factorized_sample_and_logq(
    l_sites: int,
    a_size: int,
    f_anchor: float,
    h_single: dict[tuple[int, int], float],
    k_mat: object,
    lbl_to_i: dict[tuple[int, int], int],
    rng: object,
    shell_bias: object | None = None,
    cond_weights: object | None = None,
    sample_seq: tuple[int, ...] | None = None,
    temp: float = 1.0,
) -> tuple[tuple[int, ...], float]:
    """Exact tractable autoregressive Boltzmann factorization for non-enumerable spaces (`A^L` up to `10^6+`).

    Draws `x ~ Q_AR(x) = prod_{l=0}^{L-1} q_l(x_l | x_{<l})` (or evaluates exact normalized `log Q_AR(x)`
    for a supplied `sample_seq`) using exact causal single + pairwise interactions with already-sampled
    prefix `x_{<l}` plus optional aggregate Hamming-shell recalibration `shell_bias` and conditional
    residual weights `cond_weights`. Every call costs `O(L^2 A)` with ZERO partition-function enumeration
    and preserves exact MH stationarity when corrected against true energy `F(x)`.
    """
    import numpy as np

    k_arr = np.asarray(k_mat, dtype=np.float64)
    chosen = list(sample_seq) if sample_seq is not None else [0] * l_sites
    log_q_total = 0.0
    ham_so_far = 0

    for pos in range(l_sites):
        logits = np.zeros(a_size, dtype=np.float64)
        for aa in range(a_size):
            sc = 0.0
            if aa != 0:
                u = (pos, aa)
                sc += float(h_single.get(u, 0.0))
                iu = lbl_to_i.get(u, -1)
                if iu >= 0:
                    for prev in range(pos):
                        pa = chosen[prev]
                        if pa != 0:
                            iv = lbl_to_i.get((prev, pa), -1)
                            if iv >= 0:
                                sc += float(k_arr[iu, iv])
                if cond_weights is not None and iu >= 0:
                    sc += float(cond_weights[iu])
            if shell_bias is not None:
                # Apply marginal Hamming-shell bias increment cleanly at each causal step
                new_d = ham_so_far + (1 if aa != 0 else 0)
                cur_b = float(shell_bias[min(ham_so_far, len(shell_bias) - 1)])
                nxt_b = float(shell_bias[min(new_d, len(shell_bias) - 1)])
                sc += (nxt_b - cur_b)
            logits[aa] = sc / max(float(temp), 1e-3)
        logits -= float(np.max(logits))
        probs = np.exp(logits)
        probs /= float(np.sum(probs))
        if sample_seq is None:
            aa_pick = int(rng.choice(a_size, p=probs))
            chosen[pos] = aa_pick
        else:
            aa_pick = int(chosen[pos])
        log_q_total += math.log(max(float(probs[aa_pick]), 1e-300))
        if aa_pick != 0:
            ham_so_far += 1
    return tuple(chosen), float(log_q_total)


def v6_structure_adaptive_proposal_and_mh(
    l_sites: int,
    a_size: int,
    energy_fn: object,
    method: str,
    total_budget: int = 1200,
    rank: int = 2,
    pilot_budget: int = 64,
    cert_ess_min: float = 0.08,
    cert_acc_min: float = 0.14,
    seed: int = 42,
    enumerable_energies: object | None = None,
    enumerable_tuples: list[tuple[int, ...]] | None = None,
    landmark_blocks: tuple[list[tuple[int, int]], list[tuple[int, int]], list[tuple[int, int]]] | None = None,
) -> dict[str, object]:
    """V6 Structure-Adaptive Exact MH Sampler Engine supporting 5 matched exact-target methods.

    Methods:
      - `local_mh`: Exact single-site local MH baseline (`0` setup calls).
      - `v43_global_mh`: Three-landmark low-rank `F^(2)` global independence MH.
      - `v6_aggregate_mh`: V6 aggregate Hamming-shell recalibrated global MH.
      - `v6_conditional_adaptive_mh`: V6 residual-corrected conditional adaptive proposal with
        held-out pilot ESS/acceptance certification gate and automatic fallback to `local_mh`.
      - `hybrid_local_global_mh`: Certified mixture kernel `(1 - p_glob) K_local + p_glob K_v6`,
        automatically setting `p_glob = 0` (pure local MH) if certification fails.

    Every method counts ALL setup, pilot, and chain neural-energy calls against `total_budget`
    (with an evaluation cache inside the run for repeated visits, while counting unique/total calls
    transparently) and preserves exact target stationarity `pi(x) propto exp(F(x))`.
    """
    import numpy as np

    rng = np.random.default_rng(int(seed))
    anchor = tuple([0] * l_sites)
    site_alph_idx = [list(range(a_size)) for _ in range(l_sites)]
    is_enum = enumerable_energies is not None and enumerable_tuples is not None

    eval_cache: dict[tuple[int, ...], float] = {}
    calls_counter = {"total": 0, "unique": 0}

    def _eval_energy(seq: tuple[int, ...]) -> float:
        calls_counter["total"] += 1
        if seq in eval_cache:
            return eval_cache[seq]
        calls_counter["unique"] += 1
        val = float(energy_fn(seq))
        eval_cache[seq] = val
        return val

    def _local_step(cur_seq: tuple[int, ...], cur_e: float) -> tuple[tuple[int, ...], float, bool]:
        pos = int(rng.integers(0, l_sites))
        cur_aa = cur_seq[pos]
        alts = [a for a in range(a_size) if a != cur_aa]
        prop_aa = int(alts[int(rng.integers(0, len(alts)))])
        prop = list(cur_seq)
        prop[pos] = prop_aa
        prop_t = tuple(prop)
        prop_e = _eval_energy(prop_t)
        log_a = min(0.0, prop_e - cur_e)
        if math.log(max(float(rng.random()), 1e-15)) < log_a:
            return prop_t, prop_e, True
        return cur_seq, cur_e, False

    setup_calls = 0
    pilot_calls = 0
    certified = True
    fell_back = False
    pilot_ess_frac = 1.0
    pilot_pred_acc = 1.0
    p_glob_used = 0.0

    # Prepare proposal components for global/V6/hybrid methods
    q_enum_probs: np.ndarray | None = None
    log_q_enum: np.ndarray | None = None
    seq_to_enum_idx: dict[tuple[int, ...], int] | None = (
        {t: idx for idx, t in enumerate(enumerable_tuples)} if is_enum else None  # type: ignore[arg-type]
    )
    ar_params: dict[str, object] | None = None

    if method != "local_mh":
        r_eff = min(int(rank), max(1, l_sites // 3))
        calls_before_setup = calls_counter["unique"]
        if landmark_blocks is not None:
            b_lm, c_lm, d_lm = landmark_blocks
        else:
            # Select landmarks from top-signal single mutations (zero extra calls since V43 already queries anchor + singles!)
            f0_lm = _eval_energy(anchor)
            site_best: list[tuple[float, int, int]] = []
            for s_i in range(l_sites):
                best_s = (-1.0, s_i, 1)
                for aa_i in range(1, a_size):
                    t_s = list(anchor)
                    t_s[s_i] = aa_i
                    mag = abs(_eval_energy(tuple(t_s)) - f0_lm)
                    if mag > best_s[0]:
                        best_s = (mag, s_i, aa_i)
                site_best.append(best_s)
            site_best.sort(key=lambda x: -x[0])
            top_lm = [(s_i, aa_i) for _, s_i, aa_i in site_best[: 3 * r_eff]]
            b_lm = top_lm[0:r_eff]
            c_lm = top_lm[r_eff : 2 * r_eff]
            d_lm = top_lm[2 * r_eff : 3 * r_eff]

        rec = v43_three_landmark_epistasis_recovery(
            anchor, site_alph_idx, b_lm, c_lm, d_lm, _eval_energy, reg_eps=0.10
        )
        setup_calls = calls_counter["unique"] - calls_before_setup

        # Build stabilized dense off-site K matrix (bounded pairwise entries prevent singular-landmark blowups)
        mut_labels = [(i, a) for i in range(l_sites) for a in range(1, a_size)]
        lbl_to_i = {u: idx for idx, u in enumerate(mut_labels)}
        k_hat = np.zeros((len(mut_labels), len(mut_labels)), dtype=np.float64)
        for i1, u in enumerate(mut_labels):
            for i2 in range(i1 + 1, len(mut_labels)):
                v = mut_labels[i2]
                if u[0] == v[0]:
                    continue
                kv = float(np.clip(rec["predict_k_uv"](u, v), -2.5, 2.5))
                k_hat[i1, i2] = kv
                k_hat[i2, i1] = kv

        def _stable_f2(seq: tuple[int, ...]) -> float:
            muts = [(i, seq[i]) for i in range(l_sites) if seq[i] != 0]
            val = float(rec["f_anchor"]) + sum(float(rec["h_single"][u]) for u in muts)
            for a1 in range(len(muts)):
                iu = lbl_to_i[muts[a1]]
                for a2 in range(a1 + 1, len(muts)):
                    val += float(k_hat[iu, lbl_to_i[muts[a2]]])
            return val

        if is_enum:
            tuples_list = enumerable_tuples  # type: ignore[assignment]
            f_v43_all = np.array([_stable_f2(t) for t in tuples_list], dtype=np.float64)
            f_v43_all = np.clip(f_v43_all, float(np.median(f_v43_all)) - 12.0, float(np.median(f_v43_all)) + 12.0)
            lq_base = f_v43_all - float(np.max(f_v43_all))
            q_base = np.exp(lq_base)
            q_base /= float(np.sum(q_base))
            lq_base = np.log(np.maximum(q_base, 1e-300))
            q_enum_probs = q_base
            log_q_enum = lq_base
        else:
            ar_params = {
                "f_anchor": float(rec["f_anchor"]),
                "h_single": rec["h_single"],
                "k_mat": k_hat,
                "lbl_to_i": lbl_to_i,
                "shell_bias": None,
                "cond_weights": None,
            }

        # V6 pilot calibration + residual adaptation + certification gate
        if method in ("v6_aggregate_mh", "v6_conditional_adaptive_mh", "hybrid_local_global_mh"):
            n_pil = min(int(pilot_budget), max(24, (total_budget - setup_calls) // 6))
            pil_seqs: list[tuple[int, ...]] = []
            pil_e: list[float] = []
            pil_lq: list[float] = []
            c_before_pil = calls_counter["total"]
            for _ in range(n_pil):
                if is_enum:
                    idx_p = int(rng.choice(len(enumerable_tuples), p=q_enum_probs))  # type: ignore[arg-type]
                    s_p = enumerable_tuples[idx_p]  # type: ignore[index]
                    lq_p = float(log_q_enum[idx_p])  # type: ignore[index]
                else:
                    s_p, lq_p = _v6_ar_factorized_sample_and_logq(
                        l_sites, a_size, ar_params["f_anchor"], ar_params["h_single"], ar_params["k_mat"], ar_params["lbl_to_i"], rng  # type: ignore[index,arg-type]
                    )
                pil_seqs.append(s_p)
                pil_e.append(_eval_energy(s_p))
                pil_lq.append(lq_p)
            pilot_calls = calls_counter["total"] - c_before_pil

            # Split pilot 60/40 into fit & held-out certification validation (zero overfitting of certification!)
            n_fit_p = max(12, int(0.60 * len(pil_seqs)))
            fit_seqs, val_seqs = pil_seqs[:n_fit_p], pil_seqs[n_fit_p:]
            fit_lw = np.array([pil_e[i] - pil_lq[i] for i in range(n_fit_p)], dtype=np.float64)
            fit_lw -= float(np.median(fit_lw))

            # 1) Aggregate Hamming-shell recalibration: b_d = log E_Q[exp(F - log Q) | d(x, x0) = d] (Empirical-Bayes shrunk)
            shell_bias = np.zeros(l_sites + 1, dtype=np.float64)
            for d_sh in range(l_sites + 1):
                sh_vals = [fit_lw[i] for i, s in enumerate(fit_seqs) if sum(1 for a in s if a != 0) == d_sh]
                if len(sh_vals) >= 2:
                    arr_sh = np.clip(np.asarray(sh_vals, dtype=np.float64), -8.0, 8.0)
                    lse = float(np.max(arr_sh) + math.log(float(np.mean(np.exp(arr_sh - np.max(arr_sh))))))
                    shrink = len(sh_vals) / (len(sh_vals) + 4.0)
                    shell_bias[d_sh] = float(np.clip(shrink * lse, -3.5, 3.5))
            shell_bias -= float(shell_bias[0])

            # 2) Optional conditional residual linear correction on single-mutation indicator features (for conditional/hybrid V6)
            cond_w = np.zeros(len(mut_labels), dtype=np.float64)
            if method in ("v6_conditional_adaptive_mh", "hybrid_local_global_mh"):
                x_res = np.zeros((len(fit_seqs), len(mut_labels)), dtype=np.float64)
                y_res = np.zeros(len(fit_seqs), dtype=np.float64)
                for i, s in enumerate(fit_seqs):
                    d_i = sum(1 for a in s if a != 0)
                    y_res[i] = float(np.clip(fit_lw[i] - shell_bias[d_i], -6.0, 6.0))
                    for pos, aa in enumerate(s):
                        if aa != 0 and (pos, aa) in lbl_to_i:
                            x_res[i, lbl_to_i[(pos, aa)]] = 1.0
                y_res -= float(np.mean(y_res))
                # Ridge solve with strong regularization to avoid pilot overfitting
                reg_a = 8.0 * np.eye(len(mut_labels), dtype=np.float64)
                cond_w = np.linalg.solve(x_res.T @ x_res + reg_a, x_res.T @ y_res)
                cond_w = np.clip(cond_w, -2.5, 2.5)

            # Update proposal distribution with aggregate shell bias (+ conditional residual if applicable)
            if is_enum:
                tuples_list = enumerable_tuples  # type: ignore[assignment]
                adj = np.zeros(len(tuples_list), dtype=np.float64)
                for idx_t, t in enumerate(tuples_list):
                    d_t = sum(1 for a in t if a != 0)
                    b_t = float(shell_bias[d_t])
                    if method in ("v6_conditional_adaptive_mh", "hybrid_local_global_mh"):
                        for pos, aa in enumerate(t):
                            if aa != 0 and (pos, aa) in lbl_to_i:
                                b_t += float(cond_w[lbl_to_i[(pos, aa)]])
                    adj[idx_t] = b_t
                lq_new = log_q_enum + adj  # type: ignore[operator]
                lq_new -= float(np.max(lq_new))
                q_new = np.exp(lq_new)
                q_new /= float(np.sum(q_new))
                q_enum_probs = q_new
                log_q_enum = np.log(np.maximum(q_new, 1e-300))
            else:
                ar_params["shell_bias"] = shell_bias  # type: ignore[index]
                if method in ("v6_conditional_adaptive_mh", "hybrid_local_global_mh"):
                    ar_params["cond_weights"] = cond_w  # type: ignore[index]

            # 3) Held-out V6 certification audit on `val_seqs` (using the UPDATED proposal log-density!)
            val_lw_new = []
            for idx_v, s_v in enumerate(val_seqs):
                e_v = pil_e[n_fit_p + idx_v]
                if is_enum:
                    lq_v = float(log_q_enum[seq_to_enum_idx[s_v]])  # type: ignore[index]
                else:
                    _, lq_v = _v6_ar_factorized_sample_and_logq(
                        l_sites, a_size, ar_params["f_anchor"], ar_params["h_single"], ar_params["k_mat"], ar_params["lbl_to_i"], rng,  # type: ignore[index,arg-type]
                        shell_bias=ar_params["shell_bias"], cond_weights=ar_params["cond_weights"], sample_seq=s_v  # type: ignore[index,arg-type]
                    )
                val_lw_new.append(e_v - lq_v)
            lw_v = np.asarray(val_lw_new, dtype=np.float64)
            lw_v -= float(np.max(lw_v))
            w_v = np.exp(lw_v)
            pilot_ess_frac = float((np.mean(w_v) ** 2) / max(float(np.mean(w_v * w_v)), 1e-30))
            # Exact held-out empirical pairwise independence-MH acceptance estimate
            n_vv = len(lw_v)
            if n_vv >= 2:
                diff_m = lw_v[None, :] - lw_v[:, None]
                acc_m = np.exp(np.minimum(0.0, diff_m))
                pilot_pred_acc = float((np.sum(acc_m) - n_vv) / (n_vv * (n_vv - 1)))
            else:
                pilot_pred_acc = 0.0

            certified = bool((pilot_ess_frac >= cert_ess_min) and (pilot_pred_acc >= cert_acc_min))
            if method in ("v6_conditional_adaptive_mh", "hybrid_local_global_mh") and not certified:
                fell_back = True

    def _propose_global() -> tuple[tuple[int, ...], float]:
        if is_enum:
            idx_g = int(rng.choice(len(enumerable_tuples), p=q_enum_probs))  # type: ignore[arg-type]
            return enumerable_tuples[idx_g], float(log_q_enum[idx_g])  # type: ignore[index]
        return _v6_ar_factorized_sample_and_logq(
            l_sites, a_size, ar_params["f_anchor"], ar_params["h_single"], ar_params["k_mat"], ar_params["lbl_to_i"], rng,  # type: ignore[index,arg-type]
            shell_bias=ar_params["shell_bias"], cond_weights=ar_params["cond_weights"]  # type: ignore[index,arg-type]
        )

    def _log_q_global(seq: tuple[int, ...]) -> float:
        if is_enum:
            return float(log_q_enum[seq_to_enum_idx[seq]])  # type: ignore[index]
        _, lq = _v6_ar_factorized_sample_and_logq(
            l_sites, a_size, ar_params["f_anchor"], ar_params["h_single"], ar_params["k_mat"], ar_params["lbl_to_i"], rng,  # type: ignore[index,arg-type]
            shell_bias=ar_params["shell_bias"], cond_weights=ar_params["cond_weights"], sample_seq=seq  # type: ignore[index,arg-type]
        )
        return lq

    # Determine remaining chain steps strictly within `total_budget` (INCLUDING setup + pilot calls!)
    used_overhead = setup_calls + pilot_calls
    chain_steps = max(total_budget - used_overhead, 40)

    if method == "local_mh" or fell_back:
        p_glob_used = 0.0
    elif method in ("v43_global_mh", "v6_aggregate_mh", "v6_conditional_adaptive_mh"):
        p_glob_used = 1.0
    else:  # hybrid_local_global_mh (certified)
        p_glob_used = float(np.clip(0.35 + 0.35 * (pilot_pred_acc - cert_acc_min) / max(1.0 - cert_acc_min, 0.2), 0.25, 0.65))

    # Initialize chain from random starting sequence
    cur_seq = tuple(int(rng.integers(0, a_size)) for _ in range(l_sites))
    cur_e = _eval_energy(cur_seq)
    cur_lq = _log_q_global(cur_seq) if p_glob_used > 0.0 else 0.0

    visited_seqs: list[tuple[int, ...]] = []
    visited_e: list[float] = []
    n_acc = 0

    for _ in range(chain_steps):
        use_glob = (p_glob_used >= 1.0) or (p_glob_used > 0.0 and float(rng.random()) < p_glob_used)
        if not use_glob:
            nxt_seq, nxt_e, accepted = _local_step(cur_seq, cur_e)
            if accepted:
                cur_seq, cur_e = nxt_seq, nxt_e
                if p_glob_used > 0.0:
                    cur_lq = _log_q_global(cur_seq)
                n_acc += 1
        else:
            prop_seq, prop_lq = _propose_global()
            prop_e = _eval_energy(prop_seq)
            log_a = min(0.0, (prop_e - prop_lq) - (cur_e - cur_lq))
            if math.log(max(float(rng.random()), 1e-15)) < log_a:
                cur_seq, cur_e, cur_lq = prop_seq, prop_e, prop_lq
                n_acc += 1
        visited_seqs.append(cur_seq)
        visited_e.append(cur_e)

    burn = len(visited_seqs) // 5
    post_seqs = visited_seqs[burn:]
    post_e = np.asarray(visited_e[burn:], dtype=np.float64)

    # Autocorrelation ESS on chain energy trace
    x_tr = post_e - float(np.mean(post_e))
    v_tr = float(np.dot(x_tr, x_tr)) / max(len(x_tr), 1)
    if v_tr <= 1e-14 or len(x_tr) < 10:
        ess_raw = 1.0
    else:
        max_lag = min(len(x_tr) // 2, 150)
        tau = 1.0
        for lag in range(1, max_lag):
            ac = float(np.dot(x_tr[:-lag], x_tr[lag:])) / (len(x_tr) * v_tr)
            if ac <= 0.0:
                break
            tau += 2.0 * ac
        ess_raw = float(len(x_tr)) / max(tau, 1.0)

    ess_per_100 = 100.0 * ess_raw / float(total_budget)

    # Exact TV & mode recovery when enumerable
    tv_err = float("nan")
    modes_recovered = 0
    if is_enum:
        f_ex = np.asarray(enumerable_energies, dtype=np.float64)
        pi_ex = np.exp(f_ex - float(np.max(f_ex)))
        pi_ex /= float(np.sum(pi_ex))
        emp = np.zeros(len(pi_ex), dtype=np.float64)
        for s in post_seqs:
            emp[seq_to_enum_idx[s]] += 1.0  # type: ignore[index]
        emp /= max(float(np.sum(emp)), 1.0)
        tv_err = float(0.5 * np.sum(np.abs(emp - pi_ex)))
        top25 = set(np.argsort(-f_ex)[:25].tolist())
        modes_recovered = len(top25 & {seq_to_enum_idx[s] for s in post_seqs})  # type: ignore[index]

    # Unique high-utility sequences discovered across chain (above 90th percentile of visited or top energies)
    e_all_vis = np.asarray(visited_e, dtype=np.float64)
    best_e = float(np.max(e_all_vis))
    top10_mean_e = float(np.mean(np.sort(np.unique(e_all_vis))[-min(10, len(set(visited_seqs))):]))
    return {
        "method": method,
        "setup_calls": int(setup_calls),
        "pilot_calls": int(pilot_calls),
        "chain_steps": int(chain_steps),
        "total_energy_calls": int(used_overhead + chain_steps),
        "unique_seqs_evaluated": int(calls_counter["unique"]),
        "accept_rate": float(n_acc) / float(chain_steps),
        "ess_raw": float(ess_raw),
        "ess_per_100_calls": float(ess_per_100),
        "tv_error": float(tv_err),
        "top25_modes_recovered": int(modes_recovered),
        "unique_post_seqs": int(len(set(post_seqs))),
        "best_energy": best_e,
        "top10_unique_mean_energy": top10_mean_e,
        "certified": bool(certified),
        "fell_back_to_local": bool(fell_back),
        "pilot_ess_frac": float(pilot_ess_frac),
        "pilot_pred_acc": float(pilot_pred_acc),
        "p_glob_used": float(p_glob_used),
        "post_seqs": post_seqs,
        "post_energies": post_e.tolist(),
    }
