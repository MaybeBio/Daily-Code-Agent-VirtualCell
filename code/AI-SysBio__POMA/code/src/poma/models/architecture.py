"""POMA Multimodal Architecture & Shared Ablation Suite.

Implements the BioReason-style encoder-projector-LLM conditioning interface
with automatic anisotropic-cone standardization (`InputStandardizer`),
FiLM + Cross-Attention multimodal readout, and probabilistic output-space heads
(`Gaussian`, `StudentT`, `MixtureGaussian`, `LowRankMVN`, `Categorical`,
`QuantileCRPS`, `ScalarMSE`), alongside all baselines from Table 1:
- `RegressionHead` (`use_language=False`, `continuous_family='mse'`)
- `GaussianHeadOnly` (`use_language=False`, `continuous_family='gaussian'`)
- `MSELanguageHead` (`use_language=True`, `continuous_family='mse'`)
- `NumericTokenBaseline` (tokenized numeric string cross-entropy + Regress-Don't-Guess Wasserstein loss)
- `LLMOnly` (`ablate_bio=True`)
- `LatentContrastiveBaseline` (pooled cosine similarity in shared embedding space)
- `POMAModel` (`POMA-MLM`, `POMA-Rank`, `POMA-StudentT`, `POMA-GMM`, `POMA-LowRankMVN`)
"""

from __future__ import annotations

import math

import torch
import torch.nn as nn
import torch.nn.functional as F

from poma.models.heads import (
    CategoricalOutputHead,
    GaussianDensityHead,
    KumaraswamyDensityHead,
    LowRankMVNDensityHead,
    LowRankMVTDensityHead,
    MixtureGaussianHead,
    QuantileCRPSHead,
    ScalarRegressionHead,
    StudentTDensityHead,
    TobitDensityHead,
    ZINBDensityHead,
)
from poma.models.losses import metric_soft_output_ranking_loss


class InputStandardizer(nn.Module):
    """Removes pretrained PLM/LLM representation anisotropy (common mean cone) via total-variance EMA standardization."""

    def __init__(self, dim: int, momentum: float = 0.05, eps: float = 1e-5) -> None:
        super().__init__()
        self.momentum = momentum
        self.eps = eps
        self.register_buffer("running_mean", torch.zeros(dim))
        self.register_buffer("running_var", torch.ones(dim))
        self.register_buffer("mean_initialized", torch.tensor(False))
        self.register_buffer("var_initialized", torch.tensor(False))
        self.register_buffer("frozen", torch.tensor(False))

    @torch.no_grad()
    def fit_tensor(self, x: torch.Tensor, freeze: bool = True) -> None:
        """Exact training-set standardization without minibatch drift or few-shot overwrite."""
        flat = x.reshape(-1, x.shape[-1]).to(dtype=torch.float32, device=self.running_mean.device)
        if flat.shape[0] >= 2:
            self.running_mean.copy_(flat.mean(dim=0))
            self.running_var.copy_(flat.var(dim=0, unbiased=False) + self.eps)
            self.mean_initialized.fill_(True)
            self.var_initialized.fill_(True)
            self.frozen.fill_(freeze)

    def set_frozen(self, freeze: bool = True) -> None:
        self.frozen.fill_(freeze)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        flat = x.reshape(-1, x.shape[-1])
        if self.training and (not bool(self.frozen.item())) and flat.shape[0] >= 1:
            with torch.no_grad():
                b_mean = flat.mean(dim=0)
                b_var = flat.var(dim=0, unbiased=False) if flat.shape[0] > 1 else torch.zeros_like(b_mean)
                has_within_var = bool((b_var.mean() > 1e-7).item())
                if not bool(self.mean_initialized.item()):
                    self.running_mean.copy_(b_mean)
                    self.mean_initialized.fill_(True)
                    if has_within_var:
                        self.running_var.copy_(b_var + self.eps)
                        self.var_initialized.fill_(True)
                else:
                    delta = b_mean - self.running_mean
                    has_between_var = bool((delta.pow(2).mean() > 1e-9).item())
                    if has_within_var or has_between_var:
                        total_var = b_var + (0.0 if has_within_var else delta.pow(2))
                        if not bool(self.var_initialized.item()):
                            self.running_var.copy_(total_var + self.eps)
                            self.var_initialized.fill_(True)
                        else:
                            self.running_var.mul_(1.0 - self.momentum).add_(
                                self.momentum * (total_var + self.eps)
                            )
                        self.running_mean.add_(self.momentum * delta)
        std = torch.sqrt(self.running_var + self.eps)
        return torch.clamp((x - self.running_mean) / std, -10.0, 10.0)


class CrossModalProjector(nn.Module):
    """Projects standardized biological encoder states `(B, D)` or multi-token subsequence/substructure
    states `(B, M, D)` into contextualizer space via optional prompt-routed cross-attention."""

    def __init__(
        self,
        bio_dim: int,
        llm_dim: int,
        num_latents: int = 2,
        max_tokens: int = 32,
        num_heads: int = 4,
        dropout: float = 0.1,
    ) -> None:
        super().__init__()
        self.num_latents = num_latents
        self.llm_dim = llm_dim
        self.latents = nn.Parameter(torch.randn(1, num_latents, llm_dim) * 0.02)
        self.kv_proj = nn.Linear(bio_dim, llm_dim)
        with torch.random.fork_rng():
            torch.manual_seed(202603)
            self.token_pos = nn.Parameter(torch.randn(1, max_tokens, llm_dim) * 0.02)
            self.prompt_q_proj = nn.Linear(llm_dim, num_latents * llm_dim)
            self.prompt_q_gate = nn.Parameter(torch.full((1,), 0.25))
        self.attn = nn.MultiheadAttention(
            embed_dim=llm_dim, num_heads=num_heads, dropout=dropout, batch_first=True
        )
        self.norm1 = nn.LayerNorm(llm_dim)
        self.ffn = nn.Sequential(
            nn.LayerNorm(llm_dim),
            nn.Linear(llm_dim, llm_dim * 2),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(llm_dim * 2, llm_dim),
        )

    def build_kv_tokens(self, bio_states: torch.Tensor) -> torch.Tensor:
        """Project 2D `(B, D)` or 3D `(B, M, D)` bio states into `(B, M>=2, llm_dim)` KV tokens.

        For single-vector 2D embeddings, partitions `v0` into 4 mutually orthogonal, sign-preserving
        feature-band tokens `T_0..T_3` (`0.5 * sum_k T_k == v0`, `||T_k||_2 ≈ ||v0||_2`) + learned
        positional embeddings so multi-head cross-attention softmax never collapses to length-1
        and never loses sign information.
        """
        is_multi_token = bio_states.ndim == 3 and bio_states.shape[1] > 1
        if not is_multi_token:
            b2d = bio_states if bio_states.ndim == 2 else bio_states.squeeze(1)
            v0 = self.kv_proj(b2d)  # (B, H)
            b_sz, h_dim = v0.shape
            n_bands = 4
            kv = torch.zeros(b_sz, n_bands, h_dim, device=v0.device, dtype=v0.dtype)
            scale = math.sqrt(float(n_bands))
            for k in range(n_bands):
                lo = (k * h_dim) // n_bands
                hi = ((k + 1) * h_dim) // n_bands
                kv[:, k, lo:hi] = v0[:, lo:hi] * scale
        else:
            kv = self.kv_proj(bio_states)  # (B, M, H)
        m_len = kv.shape[1]
        pos = self.token_pos[:, : min(m_len, self.token_pos.shape[1]), :]
        if m_len > pos.shape[1]:
            pos = F.pad(pos, (0, 0, 0, m_len - pos.shape[1]))
        return kv + pos

    def forward(
        self,
        bio_states: torch.Tensor,
        bio_mask: torch.Tensor | None = None,
        prompt_query: torch.Tensor | None = None,
    ) -> torch.Tensor:
        is_multi_token = bio_states.ndim == 3 and bio_states.shape[1] > 1
        bsz = bio_states.shape[0]
        kv = self.build_kv_tokens(bio_states)
        q = self.latents.expand(bsz, -1, -1)
        if prompt_query is not None:
            pq = prompt_query if prompt_query.ndim == 2 else prompt_query.mean(dim=1)
            q = q + torch.tanh(self.prompt_q_gate) * self.prompt_q_proj(pq).view(bsz, self.num_latents, self.llm_dim)
        key_padding_mask = (
            ~bio_mask.bool()
            if (bio_mask is not None and is_multi_token and bio_mask.shape[1] == kv.shape[1])
            else None
        )
        attn_out, _ = self.attn(q, kv, kv, key_padding_mask=key_padding_mask, need_weights=False)
        x = self.norm1(q + attn_out)
        return x + self.ffn(x)


class MultimodalContextualizer(nn.Module):
    """BioReason-style cross-modal contextualizer combining de-anisotropized cross-attention
    fusion with multiplicative prompt-conditioned FiLM feature routing."""

    def __init__(
        self,
        bio_dim: int,
        prompt_dim: int,
        hidden_dim: int = 256,
        num_layers: int = 1,
        num_heads: int = 4,
        dropout: float = 0.15,
        standardize_prompt: bool = True,
    ) -> None:
        super().__init__()
        self.hidden_dim = hidden_dim
        self.bio_std = InputStandardizer(bio_dim)
        self.prompt_std = InputStandardizer(prompt_dim) if standardize_prompt else nn.Identity()

        self.bio_projector = CrossModalProjector(
            bio_dim=bio_dim, llm_dim=hidden_dim, num_latents=2, num_heads=num_heads, dropout=dropout
        )
        self.bio_skip = nn.Sequential(
            nn.Linear(bio_dim, hidden_dim),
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

        self.readout_token = nn.Parameter(torch.randn(1, 1, hidden_dim) * 0.02)
        encoder_layer = nn.TransformerEncoderLayer(
            d_model=hidden_dim,
            nhead=num_heads,
            dim_feedforward=hidden_dim * 2,
            dropout=dropout,
            activation="gelu",
            batch_first=True,
            norm_first=True,
        )
        self.fusion = nn.TransformerEncoder(
            encoder_layer, num_layers=num_layers, enable_nested_tensor=False
        )
        self.out_norm = nn.LayerNorm(hidden_dim)

    def forward(
        self,
        bio_states: torch.Tensor | None,
        prompt_states: torch.Tensor,
        ablate_bio: bool = False,
    ) -> torch.Tensor:
        bsz = prompt_states.shape[0]
        p_clean = self.prompt_std(prompt_states)
        p_vec = self.prompt_proj(p_clean)
        p_tok = p_vec.unsqueeze(1) if p_vec.ndim == 2 else p_vec
        p_pool = p_vec if p_vec.ndim == 2 else p_vec.mean(dim=1)

        readout = self.readout_token.expand(bsz, -1, -1)
        if ablate_bio or bio_states is None:
            seq = torch.cat([readout, p_tok], dim=1)
            fused = self.fusion(seq)[:, 0, :]
            return self.out_norm(fused + self.film_beta(p_pool))

        b_clean = self.bio_std(bio_states)
        b_tok = self.bio_projector(b_clean, prompt_query=p_pool)
        b_pool = b_clean if b_clean.ndim == 2 else b_clean.mean(dim=1)
        b_skip_vec = self.bio_skip(b_pool)

        seq = torch.cat([readout, p_tok, b_tok], dim=1)
        fused = self.fusion(seq)[:, 0, :]
        modulated = (1.0 + torch.tanh(self.film_gamma(p_pool))) * b_skip_vec + self.film_beta(p_pool)
        return self.out_norm(fused + modulated)


class CrossAssayContextualizer(nn.Module):
    """Zero-initialized residual cross-assay Transformer over K property readouts `(B, K, D)`.

    Captures nonlinear multi-assay epistasis (e.g., coupled hydrophobicity + charge interactions)
    and optionally conditions unmeasured assay tokens on observed screening values `(obs_values, obs_mask)`
    prior to the coupled `LowRankMVN` / `LowRankMVT` density head.
    """

    def __init__(self, hidden_dim: int = 256, num_heads: int = 4, dropout: float = 0.1) -> None:
        super().__init__()
        self.obs_val_proj = nn.Sequential(
            nn.Linear(2, hidden_dim),
            nn.LayerNorm(hidden_dim),
            nn.GELU(),
            nn.Linear(hidden_dim, hidden_dim),
        )
        # Zero-init final projection of observed-value injector so Step-0 readouts are invariant to obs_values
        # while cross-assay self-attention receives full non-zero Step-1 gradients!
        nn.init.zeros_(self.obs_val_proj[-1].weight)
        nn.init.zeros_(self.obs_val_proj[-1].bias)
        self.attn = nn.MultiheadAttention(
            embed_dim=hidden_dim, num_heads=num_heads, dropout=dropout, batch_first=True
        )
        self.norm1 = nn.LayerNorm(hidden_dim)
        self.ffn = nn.Sequential(
            nn.LayerNorm(hidden_dim),
            nn.Linear(hidden_dim, hidden_dim * 2),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim * 2, hidden_dim),
        )
        self.gate = nn.Parameter(torch.full((1,), 0.25))

    def forward(
        self,
        h_grid: torch.Tensor,
        obs_values: torch.Tensor | None = None,
        obs_mask: torch.Tensor | None = None,
    ) -> torch.Tensor:
        x = h_grid
        if obs_values is not None and obs_mask is not None:
            m_f = obs_mask.to(h_grid.dtype)
            safe_v = torch.where(obs_mask.bool(), obs_values, torch.zeros_like(obs_values))
            val_tok = self.obs_val_proj(torch.stack([safe_v * m_f, m_f], dim=-1))
            x = x + m_f.unsqueeze(-1) * val_tok
        qkv = self.norm1(x)
        attn_out, _ = self.attn(qkv, qkv, qkv, need_weights=False)
        delta = attn_out + self.ffn(x + attn_out)
        return h_grid + torch.tanh(self.gate) * delta


class RegionalSubsequenceProjector(nn.Module):
    """Prompt-queried cross-attention over structural/IMGT subsequence regions `(B, R, D_reg)`.

    Given `R` canonical antibody regions (e.g., `VH-FR, VH-CDR1, VH-CDR2, VH-CDR3,
    VL-FR, VL-CDR1, VL-CDR2, VL-CDR3`) and `K` natural-language property prompts `(K, D_p)`,
    routes each assay prompt dynamically across regions and exposes interpretable `(B, K, R)`
    attention weights alongside `(B, K, hidden_dim)` contextualized readouts.
    """

    def __init__(
        self,
        region_dim: int,
        prompt_dim: int,
        hidden_dim: int = 192,
        num_regions: int = 8,
        num_heads: int = 4,
        dropout: float = 0.1,
    ) -> None:
        super().__init__()
        self.reg_std = InputStandardizer(region_dim)
        self.prm_std = InputStandardizer(prompt_dim)
        self.reg_pos = nn.Parameter(torch.randn(1, num_regions, hidden_dim) * 0.02)
        self.kv_proj = nn.Sequential(
            nn.Linear(region_dim, hidden_dim),
            nn.LayerNorm(hidden_dim),
            nn.GELU(),
            nn.Linear(hidden_dim, hidden_dim),
        )
        self.q_proj = nn.Sequential(
            nn.Linear(prompt_dim, hidden_dim),
            nn.LayerNorm(hidden_dim),
            nn.GELU(),
            nn.Linear(hidden_dim, hidden_dim),
        )
        self.attn = nn.MultiheadAttention(
            embed_dim=hidden_dim, num_heads=num_heads, dropout=dropout, batch_first=True
        )
        self.out_mlp = nn.Sequential(
            nn.LayerNorm(hidden_dim),
            nn.Linear(hidden_dim, hidden_dim * 2),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim * 2, hidden_dim),
            nn.LayerNorm(hidden_dim),
        )

    def forward(
        self,
        region_tokens: torch.Tensor,
        prompt_bank: torch.Tensor,
    ) -> tuple[torch.Tensor, torch.Tensor]:
        """Args:
            region_tokens: (B, R, region_dim)
            prompt_bank: (K, prompt_dim) or (B, K, prompt_dim)
        Returns:
            readouts: (B, K, hidden_dim)
            attn_weights: (B, K, R) head-averaged region attention probabilities
        """
        bsz, r_len, _ = region_tokens.shape
        r_clean = self.reg_std(region_tokens)
        kv = self.kv_proj(r_clean) + self.reg_pos[:, :r_len, :]

        p_clean = self.prm_std(prompt_bank)
        q = self.q_proj(p_clean)
        if q.ndim == 2:
            q = q.unsqueeze(0).expand(bsz, -1, -1)

        attn_out, attn_weights = self.attn(q, kv, kv, need_weights=True, average_attn_weights=True)
        attn_probs = attn_weights / torch.clamp(attn_weights.sum(dim=-1, keepdim=True), min=1e-8)
        readouts = self.out_mlp(q + attn_out)
        return readouts, attn_probs


class POMAModel(nn.Module):
    """Unified POMA model supporting mixed categorical + continuous probabilistic output heads."""

    def __init__(
        self,
        bio_dim: int,
        prompt_dim: int,
        hidden_dim: int = 256,
        continuous_family: str = "gaussian",
        covariance_rank: int = 8,
        num_endpoints_for_id_ablation: int = 128,
        use_language: bool = True,
        ablate_bio: bool = False,
        use_cross_assay_attn: bool = False,
        dropout: float = 0.15,
    ) -> None:
        super().__init__()
        self.use_language = use_language
        self.ablate_bio = ablate_bio
        self.continuous_family = continuous_family
        self.use_cross_assay_attn = use_cross_assay_attn

        eff_prompt_dim = prompt_dim if use_language else hidden_dim
        if not use_language:
            self.endpoint_id_emb = nn.Embedding(num_endpoints_for_id_ablation, hidden_dim)

        self.contextualizer = MultimodalContextualizer(
            bio_dim=bio_dim,
            prompt_dim=eff_prompt_dim,
            hidden_dim=hidden_dim,
            dropout=dropout,
            standardize_prompt=use_language,
        )
        self.cross_assay = CrossAssayContextualizer(hidden_dim=hidden_dim, dropout=dropout) if use_cross_assay_attn else None

        self.marginal_head = GaussianDensityHead(hidden_dim)
        self.binary_head = CategoricalOutputHead(hidden_dim, num_classes=2)

        if continuous_family == "gaussian":
            self.cont_head: nn.Module = GaussianDensityHead(hidden_dim)
        elif continuous_family == "student_t":
            self.cont_head = StudentTDensityHead(hidden_dim)
        elif continuous_family == "tobit":
            self.cont_head = TobitDensityHead(hidden_dim)
        elif continuous_family == "gmm":
            self.cont_head = MixtureGaussianHead(hidden_dim, num_components=3)
        elif continuous_family == "low_rank_mvn":
            self.cont_head = LowRankMVNDensityHead(hidden_dim, rank=covariance_rank)
        elif continuous_family == "low_rank_mvt":
            self.cont_head = LowRankMVTDensityHead(hidden_dim, rank=covariance_rank)
        elif continuous_family == "zinb":
            self.cont_head = ZINBDensityHead(hidden_dim)
        elif continuous_family == "kumaraswamy":
            self.cont_head = KumaraswamyDensityHead(hidden_dim)
        elif continuous_family == "quantile_crps":
            self.cont_head = QuantileCRPSHead(hidden_dim)
        elif continuous_family == "mse":
            self.cont_head = ScalarRegressionHead(hidden_dim)
        else:
            raise ValueError(f"Unsupported continuous_family: {continuous_family}")

    def encode_readout(
        self,
        bio_states: torch.Tensor | None,
        prompt_states: torch.Tensor | None = None,
        endpoint_ids: torch.Tensor | None = None,
    ) -> torch.Tensor:
        if self.use_language:
            if prompt_states is None:
                raise ValueError("prompt_states required when use_language=True")
            return self.contextualizer(bio_states, prompt_states, ablate_bio=self.ablate_bio)
        if endpoint_ids is None:
            raise ValueError("endpoint_ids required when use_language=False")
        p_in = self.endpoint_id_emb(endpoint_ids)
        return self.contextualizer(bio_states, p_in, ablate_bio=self.ablate_bio)

    def freeze_input_standardizers(self, freeze: bool = True) -> None:
        """Freeze pretrained feature standardization during few-shot clinical fine-tuning."""
        self.contextualizer.bio_std.set_frozen(freeze)
        if isinstance(self.contextualizer.prompt_std, InputStandardizer):
            self.contextualizer.prompt_std.set_frozen(freeze)

    def pmi_ranking_loss(
        self,
        h_cond: torch.Tensor,
        targets: torch.Tensor,
        prompt_vec: torch.Tensor | None = None,
        endpoint_id: torch.Tensor | None = None,
        temperature: float = 0.50,
    ) -> torch.Tensor:
        """Compute exact PMI-centered bidirectional output-likelihood ranking (Section 2.4-2.5).

        Trains `marginal_head` on the context-free readout `h_0` (`ablate_bio=True`) to estimate
        q_0(y | P_e) and ranks `Delta ell_Y(y_j | X_i, P_e) = log q_theta(y_j | X_i, P_e) - log q_0(y_j | P_e)`
        across both candidate values (rows) and candidate biological objects (columns).
        """
        m_len = h_cond.shape[0]
        if m_len < 4:
            return torch.zeros((), device=h_cond.device, dtype=h_cond.dtype)
        if m_len > 64:
            sub_idx = torch.randperm(m_len, device=h_cond.device)[:64]
            h_cond = h_cond[sub_idx]
            targets = targets[sub_idx]
            m_len = 64

        # 1. Marginal baseline log q_0(y | P_e)
        if self.use_language and prompt_vec is not None:
            p_1 = prompt_vec[:1] if prompt_vec.ndim == 2 else prompt_vec.unsqueeze(0)
            h_0 = self.contextualizer(None, p_1, ablate_bio=True)
        elif (not self.use_language) and endpoint_id is not None:
            p_1 = self.endpoint_id_emb(endpoint_id[:1])
            h_0 = self.contextualizer(None, p_1, ablate_bio=True)
        else:
            h_0 = torch.zeros((1, h_cond.shape[-1]), device=h_cond.device, dtype=h_cond.dtype)

        lp_marg_diag = self.marginal_head.log_prob(h_0.detach(), targets).squeeze(0)
        marg_nll = -lp_marg_diag.mean()
        log_q0_row = self.marginal_head.ranking_log_prob(h_0.detach(), targets).squeeze(0).detach()

        # 2. PMI-centered compatibility matrix S_{i, j} = log q_theta(y_j | X_i, P_e) - log q_0(y_j | P_e)
        y_exp = targets.unsqueeze(0).expand(m_len, -1)
        if isinstance(self.cont_head, (GaussianDensityHead, StudentTDensityHead)):
            log_q_cond = self.cont_head.ranking_log_prob(h_cond, y_exp)
        else:
            h_exp = h_cond.unsqueeze(1).expand(-1, m_len, -1)
            if hasattr(self.cont_head, "ranking_log_prob"):
                log_q_cond = self.cont_head.ranking_log_prob(h_exp, y_exp)
            else:
                log_q_cond = self.cont_head.log_prob(h_exp, y_exp)
        pmi_mat = log_q_cond - log_q0_row.unsqueeze(0)

        idx = torch.arange(m_len, device=h_cond.device)
        loss_row = F.cross_entropy(pmi_mat / temperature, idx)
        loss_col = F.cross_entropy(pmi_mat.T / temperature, idx)
        return 0.5 * (loss_row + loss_col) + 0.10 * marg_nll

    def soft_pmi_ranking_loss(
        self,
        h_cond: torch.Tensor,
        targets: torch.Tensor,
        prompt_vec: torch.Tensor | None = None,
        endpoint_id: torch.Tensor | None = None,
        target_sigma: torch.Tensor | None = None,
        temperature: float = 0.35,
        label_tau: float = 0.30,
    ) -> torch.Tensor:
        """Noise-aware continuous metric-soft PMI output-likelihood ranking (L_POMA^soft)."""
        m_len = h_cond.shape[0]
        if m_len < 4:
            return torch.zeros((), device=h_cond.device, dtype=h_cond.dtype)
        if m_len > 64:
            sub_idx = torch.randperm(m_len, device=h_cond.device)[:64]
            h_cond = h_cond[sub_idx]
            targets = targets[sub_idx]
            if target_sigma is not None and target_sigma.ndim >= 1 and target_sigma.shape[0] == m_len:
                target_sigma = target_sigma[sub_idx]
            m_len = 64

        if self.use_language and prompt_vec is not None:
            p_1 = prompt_vec[:1] if prompt_vec.ndim == 2 else prompt_vec.unsqueeze(0)
            h_0 = self.contextualizer(None, p_1, ablate_bio=True)
        elif (not self.use_language) and endpoint_id is not None:
            p_1 = self.endpoint_id_emb(endpoint_id[:1])
            h_0 = self.contextualizer(None, p_1, ablate_bio=True)
        else:
            h_0 = torch.zeros((1, h_cond.shape[-1]), device=h_cond.device, dtype=h_cond.dtype)

        lp_marg_diag = self.marginal_head.log_prob(h_0.detach(), targets).squeeze(0)
        marg_nll = -lp_marg_diag.mean()
        log_q0_row = self.marginal_head.ranking_log_prob(h_0.detach(), targets).squeeze(0).detach()

        y_exp = targets.unsqueeze(0).expand(m_len, -1)
        if isinstance(self.cont_head, (GaussianDensityHead, StudentTDensityHead)):
            log_q_cond = self.cont_head.ranking_log_prob(h_cond, y_exp)
        else:
            h_exp = h_cond.unsqueeze(1).expand(-1, m_len, -1)
            if hasattr(self.cont_head, "ranking_log_prob"):
                log_q_cond = self.cont_head.ranking_log_prob(h_exp, y_exp)
            else:
                log_q_cond = self.cont_head.log_prob(h_exp, y_exp)
        pmi_mat = log_q_cond - log_q0_row.unsqueeze(0)

        loss_row = metric_soft_output_ranking_loss(
            pmi_mat, targets, target_sigma=target_sigma, temperature=temperature, label_tau=label_tau
        )
        loss_col = metric_soft_output_ranking_loss(
            pmi_mat.T, targets, target_sigma=target_sigma, temperature=temperature, label_tau=label_tau
        )
        return 0.5 * (loss_row + loss_col) + 0.10 * marg_nll

    def encode_multiproperty_readout(
        self,
        bio_states: torch.Tensor,
        prompt_bank: torch.Tensor,
        obs_values: torch.Tensor | None = None,
        obs_mask: torch.Tensor | None = None,
    ) -> torch.Tensor:
        """Compute K property-specific readouts `(B, K, hidden_dim)` for coupled MVN/MVT modeling."""
        ctx = self.contextualizer
        bsz = bio_states.shape[0]
        p_clean = ctx.prompt_std(prompt_bank)
        p_vec = ctx.prompt_proj(p_clean)
        if p_vec.ndim == 2:
            k_dim = p_vec.shape[0]
            p_grid = p_vec.unsqueeze(0).expand(bsz, -1, -1)  # (B, K, D)
        else:
            k_dim = p_vec.shape[1]
            p_grid = p_vec

        p_flat = p_grid.reshape(bsz * k_dim, 1, ctx.hidden_dim)
        p_pool = p_grid.reshape(bsz * k_dim, ctx.hidden_dim)
        readout = ctx.readout_token.expand(bsz * k_dim, -1, -1)

        if self.ablate_bio:
            fused = ctx.fusion(torch.cat([readout, p_flat], dim=1))[:, 0, :]
            h_grid = ctx.out_norm(fused + ctx.film_beta(p_pool)).view(bsz, k_dim, ctx.hidden_dim)
        else:
            b_clean = ctx.bio_std(bio_states)
            b_tok = ctx.bio_projector(b_clean)  # (B, 2, D)
            b_pool = b_clean if b_clean.ndim == 2 else b_clean.mean(dim=1)
            b_skip_vec = ctx.bio_skip(b_pool).unsqueeze(1).expand(-1, k_dim, -1).reshape(bsz * k_dim, ctx.hidden_dim)
            b_flat = b_tok.unsqueeze(1).expand(-1, k_dim, -1, -1).reshape(bsz * k_dim, b_tok.shape[1], ctx.hidden_dim)

            fused = ctx.fusion(torch.cat([readout, p_flat, b_flat], dim=1))[:, 0, :]
            kv_m = ctx.bio_projector.build_kv_tokens(b_clean)  # (B, M>=2, D)
            q_m = (
                ctx.bio_projector.prompt_q_proj(p_grid)
                .view(bsz, k_dim, ctx.bio_projector.num_latents, ctx.hidden_dim)
                .mean(dim=2)
            )
            attn_m, _ = ctx.bio_projector.attn(q_m, kv_m, kv_m, need_weights=False)
            fused = fused + torch.tanh(ctx.bio_projector.prompt_q_gate) * attn_m.reshape(bsz * k_dim, ctx.hidden_dim)
            modulated = (1.0 + torch.tanh(ctx.film_gamma(p_pool))) * b_skip_vec + ctx.film_beta(p_pool)
            h_grid = ctx.out_norm(fused + modulated).view(bsz, k_dim, ctx.hidden_dim)

        if self.cross_assay is not None:
            h_grid = self.cross_assay(h_grid, obs_values=obs_values, obs_mask=obs_mask)
        return h_grid


class LatentContrastiveBaseline(nn.Module):
    """Conventional CLIP-style pooled latent embedding contrastive baseline (Table 1)."""

    def __init__(self, bio_dim: int, prompt_dim: int, proj_dim: int = 256) -> None:
        super().__init__()
        self.bio_std = InputStandardizer(bio_dim)
        self.prm_std = InputStandardizer(prompt_dim)
        self.bio_encoder = nn.Sequential(
            nn.Linear(bio_dim, proj_dim),
            nn.LayerNorm(proj_dim),
            nn.GELU(),
            nn.Linear(proj_dim, proj_dim),
        )
        self.prop_encoder = nn.Sequential(
            nn.Linear(prompt_dim + 1, proj_dim),
            nn.LayerNorm(proj_dim),
            nn.GELU(),
            nn.Linear(proj_dim, proj_dim),
        )
        self.logit_scale = nn.Parameter(torch.tensor(2.3026))

    def similarity(
        self, bio_states: torch.Tensor, prompt_states: torch.Tensor, values: torch.Tensor
    ) -> torch.Tensor:
        z_bio = F.normalize(self.bio_encoder(self.bio_std(bio_states)), dim=-1)
        prop_in = torch.cat([self.prm_std(prompt_states), values.unsqueeze(-1)], dim=-1)
        z_prop = F.normalize(self.prop_encoder(prop_in), dim=-1)
        scale = torch.clamp(self.logit_scale.exp(), max=100.0)
        return scale * (z_bio * z_prop).sum(dim=-1)


class NumericTokenBaseline(nn.Module):
    """Tokenized numeric-string baseline supporting both cross-entropy ('Numeric-text LLM')
    and Regression-Transformer / Regress-Don't-Guess ordinal Wasserstein number-token loss."""

    NUM_BINS = 201

    def __init__(self, bio_dim: int, prompt_dim: int, hidden_dim: int = 256) -> None:
        super().__init__()
        self.contextualizer = MultimodalContextualizer(
            bio_dim=bio_dim, prompt_dim=prompt_dim, hidden_dim=hidden_dim
        )
        self.token_head = nn.Linear(hidden_dim, self.NUM_BINS)
        grid = torch.linspace(-5.0, 5.0, self.NUM_BINS)
        self.register_buffer("bin_centers", grid)

    def value_to_token_id(self, z: torch.Tensor) -> torch.Tensor:
        scaled = torch.round((torch.clamp(z, -5.0, 5.0) + 5.0) / 10.0 * (self.NUM_BINS - 1))
        return scaled.long()

    def forward_logits(self, bio_states: torch.Tensor, prompt_states: torch.Tensor) -> torch.Tensor:
        h = self.contextualizer(bio_states, prompt_states)
        return self.token_head(h)

    def loss(
        self,
        bio_states: torch.Tensor,
        prompt_states: torch.Tensor,
        z_target: torch.Tensor,
        wasserstein_weight: float = 0.0,
    ) -> torch.Tensor:
        logits = self.forward_logits(bio_states, prompt_states)
        target_tok = self.value_to_token_id(z_target)
        ce = F.cross_entropy(logits, target_tok)
        if wasserstein_weight <= 0.0:
            return ce
        probs = F.softmax(logits, dim=-1)
        pred_cdf = torch.cumsum(probs, dim=-1)
        target_onehot = F.one_hot(target_tok, num_classes=self.NUM_BINS).to(probs.dtype)
        target_cdf = torch.cumsum(target_onehot, dim=-1)
        bin_step = 10.0 / (self.NUM_BINS - 1)
        w1 = torch.abs(pred_cdf - target_cdf).sum(dim=-1).mean() * bin_step
        return ce + wasserstein_weight * w1

    def predict_mean_and_std(
        self, bio_states: torch.Tensor, prompt_states: torch.Tensor
    ) -> tuple[torch.Tensor, torch.Tensor]:
        logits = self.forward_logits(bio_states, prompt_states)
        probs = F.softmax(logits, dim=-1)
        centers = self.bin_centers.unsqueeze(0)
        mean = (probs * centers).sum(dim=-1)
        var = torch.clamp((probs * (centers - mean.unsqueeze(-1)).pow(2)).sum(dim=-1), min=1e-4)
        return mean, torch.sqrt(var)


class RegressionTransformerBaseline(nn.Module):
    """Regression Transformer (RT; Born & Manica, Nature Machine Intelligence 2023).

    Decomposes continuous properties z in [-5, 5] into D=3 hierarchical decimal-place tokens
    (ones d_0, tenths d_1, hundredths d_2 on u = clip(z + 5, 0, 9.99)) coupled with float-scaled
    Numerical Encodings (NE) and bidirectional sequence-property conditioning.
    """

    NUM_DIGITS = 10
    NUM_PLACES = 3

    def __init__(self, bio_dim: int, prompt_dim: int, hidden_dim: int = 256) -> None:
        super().__init__()
        self.contextualizer = MultimodalContextualizer(
            bio_dim=bio_dim, prompt_dim=prompt_dim, hidden_dim=hidden_dim
        )
        # Numerical Encoding (NE) embeddings per decimal place and digit
        self.digit_embed = nn.Embedding(self.NUM_PLACES * self.NUM_DIGITS, hidden_dim)
        self.ne_mag_proj = nn.Linear(2, hidden_dim)
        # Hierarchical decimal-place heads: d_0 (10^0), d_1 (10^-1), d_2 (10^-2)
        self.head_d0 = nn.Linear(hidden_dim, self.NUM_DIGITS)
        self.head_d1 = nn.Linear(hidden_dim * 2, self.NUM_DIGITS)
        self.head_d2 = nn.Linear(hidden_dim * 2, self.NUM_DIGITS)
        # Bidirectional property-to-sequence projector for conditional generation p(X | y_target)
        self.seq_cond_proj = nn.Sequential(
            nn.Linear(hidden_dim * 2, hidden_dim),
            nn.SiLU(),
            nn.Linear(hidden_dim, bio_dim),
        )
        digits = torch.arange(self.NUM_DIGITS, dtype=torch.float32)
        self.register_buffer("digits", digits)
        place_weights = torch.tensor([1.0, 0.1, 0.01], dtype=torch.float32)
        self.register_buffer("place_weights", place_weights)

    def encode_numerical_tokens(self, z: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        """Decompose z in [-5, 5] into (u in [0, 9.99], digit_ids [B, 3], ne_embedding [B, H])."""
        u = torch.clamp(z + 5.0, 0.0, 9.99)
        d0 = torch.clamp(torch.floor(u + 1e-6).long(), 0, 9)
        rem1 = torch.clamp((u - d0.float()) * 10.0, 0.0, 9.99)
        d1 = torch.clamp(torch.floor(rem1 + 1e-6).long(), 0, 9)
        rem2 = torch.clamp((rem1 - d1.float()) * 10.0, 0.0, 9.99)
        d2 = torch.clamp(torch.round(rem2).long(), 0, 9)
        digit_ids = torch.stack([d0, d1, d2], dim=-1)

        offsets = torch.tensor([0, 10, 20], device=z.device, dtype=torch.long).unsqueeze(0)
        tok_emb = self.digit_embed(digit_ids + offsets).mean(dim=1)
        u_norm = (u / 10.0).unsqueeze(-1)
        ne_feat = torch.cat([u_norm, torch.cos(torch.pi * u_norm)], dim=-1)
        ne_emb = tok_emb + self.ne_mag_proj(ne_feat)
        return u, digit_ids, ne_emb

    def forward_digit_logits(
        self, bio_states: torch.Tensor, prompt_states: torch.Tensor
    ) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
        h = self.contextualizer(bio_states, prompt_states)
        logits_0 = self.head_d0(h)
        p0 = F.softmax(logits_0, dim=-1)
        idx0 = torch.arange(0, 10, device=h.device)
        e0 = p0 @ self.digit_embed(idx0)
        logits_1 = self.head_d1(torch.cat([h, e0], dim=-1))
        p1 = F.softmax(logits_1, dim=-1)
        idx1 = torch.arange(10, 20, device=h.device)
        e1 = p1 @ self.digit_embed(idx1)
        logits_2 = self.head_d2(torch.cat([h, 0.5 * (e0 + e1)], dim=-1))
        return h, logits_0, logits_1, logits_2

    def loss(
        self,
        bio_states: torch.Tensor,
        prompt_states: torch.Tensor,
        z_target: torch.Tensor,
        ne_consistency_weight: float = 0.25,
        bidirectional_seq_weight: float = 0.15,
    ) -> torch.Tensor:
        u_target, digit_ids, ne_emb = self.encode_numerical_tokens(z_target)
        h, l0, l1, l2 = self.forward_digit_logits(bio_states, prompt_states)
        ce = (
            F.cross_entropy(l0, digit_ids[:, 0])
            + 0.7 * F.cross_entropy(l1, digit_ids[:, 1])
            + 0.4 * F.cross_entropy(l2, digit_ids[:, 2])
        )
        # Expected numerical decoding
        p0, p1, p2 = F.softmax(l0, dim=-1), F.softmax(l1, dim=-1), F.softmax(l2, dim=-1)
        dig = self.digits.unsqueeze(0)
        u_hat = (p0 * dig).sum(-1) + 0.1 * (p1 * dig).sum(-1) + 0.01 * (p2 * dig).sum(-1)
        ne_loss = F.smooth_l1_loss(u_hat, u_target)
        # Bidirectional RT sequence-reconstruction consistency from NE property tokens + prompt
        bio_pool = bio_states.mean(dim=1) if bio_states.dim() == 3 else bio_states
        prm_pool = prompt_states.mean(dim=1) if prompt_states.dim() == 3 else prompt_states
        h_prm = self.contextualizer.prompt_proj(self.contextualizer.prompt_std(prm_pool))
        bio_hat = self.seq_cond_proj(torch.cat([ne_emb, h_prm], dim=-1))
        seq_loss = 1.0 - F.cosine_similarity(bio_hat, bio_pool.detach(), dim=-1).mean()
        return ce + ne_consistency_weight * ne_loss + bidirectional_seq_weight * seq_loss

    def predict_mean_and_std(
        self, bio_states: torch.Tensor, prompt_states: torch.Tensor
    ) -> tuple[torch.Tensor, torch.Tensor]:
        _, l0, l1, l2 = self.forward_digit_logits(bio_states, prompt_states)
        probs = [F.softmax(l0, dim=-1), F.softmax(l1, dim=-1), F.softmax(l2, dim=-1)]
        dig = self.digits.unsqueeze(0)
        mean_u = torch.zeros(bio_states.size(0), device=bio_states.device, dtype=bio_states.dtype)
        var_u = torch.zeros_like(mean_u)
        for p_idx, pr in enumerate(probs):
            w = self.place_weights[p_idx]
            m_p = (pr * dig).sum(dim=-1)
            v_p = (pr * (dig - m_p.unsqueeze(-1)).pow(2)).sum(dim=-1)
            mean_u = mean_u + w * m_p
            var_u = var_u + (w * w) * v_p
        mean_z = mean_u - 5.0
        std_z = torch.sqrt(torch.clamp(var_u, min=0.04))
        return mean_z, std_z

    def score_property_conditioned_candidates(
        self,
        bio_states: torch.Tensor,
        prompt_states: torch.Tensor,
        z_target: torch.Tensor,
    ) -> torch.Tensor:
        """RT self-evaluation + bidirectional NE alignment score for property-driven design."""
        u_target, digit_ids, ne_emb = self.encode_numerical_tokens(z_target)
        _, l0, l1, l2 = self.forward_digit_logits(bio_states, prompt_states)
        nll = (
            F.cross_entropy(l0, digit_ids[:, 0], reduction="none")
            + 0.7 * F.cross_entropy(l1, digit_ids[:, 1], reduction="none")
            + 0.4 * F.cross_entropy(l2, digit_ids[:, 2], reduction="none")
        )
        bio_pool = bio_states.mean(dim=1) if bio_states.dim() == 3 else bio_states
        prm_pool = prompt_states.mean(dim=1) if prompt_states.dim() == 3 else prompt_states
        h_prm = self.contextualizer.prompt_proj(self.contextualizer.prompt_std(prm_pool))
        bio_hat = self.seq_cond_proj(torch.cat([ne_emb, h_prm], dim=-1))
        cos_sim = F.cosine_similarity(bio_hat, bio_pool, dim=-1)
        return -nll + 0.5 * cos_sim

