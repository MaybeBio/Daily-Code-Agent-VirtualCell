"""Modular bridge coupling any `AI-SysBio/LogiCA` BioFM backbone with `POMA` coupled output heads.

Allows users to combine:
  - Any 1D discrete BioFM or BioFM pair from `logica` (`LogiCA.from_pretrained(...)` or
    `LogiCA.from_checkpoint(...)`), emitting native vocabulary holo/apo token logits; and
  - Any `poma` coupled multivariate assay density head (`LowRankMVNDensityHead`,
    `LowRankMVTDensityHead`, `PretrainAnchoredLaplaceHead`, and `abrank_3state_from_gaussian`)

into a single end-to-end discrete-continuous `LogiCA-POMA` model with zero code duplication.
"""

from __future__ import annotations

from typing import Any, Literal

import torch
import torch.nn as nn

from poma.models.heads import LowRankMVNDensityHead, LowRankMVTDensityHead
from poma.models.logica_poma import abrank_3state_from_gaussian


class LogiCAPOMABridge(nn.Module):
    """Couples any :class:`logica.LogiCA` model with a `POMA` multi-assay density head.

    Pools contextualized primary (and optional partner) hidden representations produced by
    `logica.LogiCA`, projects them with assay-specific embeddings into a `K`-assay bank,
    and feeds them into `LowRankMVNDensityHead` or `LowRankMVTDensityHead` while preserving
    the full native-vocabulary `LogiCAOutput` discrete channel.
    """

    def __init__(
        self,
        logica_model: nn.Module,
        num_assays: int,
        *,
        hidden_dim: int = 128,
        rank: int = 4,
        head_type: Literal["mvn", "mvt"] = "mvn",
        min_df: float = 2.5,
        dropout: float = 0.1,
    ) -> None:
        super().__init__()
        self.logica_model = logica_model
        self.num_assays = int(num_assays)
        self.hidden_dim = int(hidden_dim)
        self.head_type = head_type

        primary_dim = int(logica_model.primary_backbone.hidden_size)
        partner_bb = getattr(logica_model, "partner_backbone", None)
        partner_dim = int(partner_bb.hidden_size) if partner_bb is not None else 0
        in_dim = primary_dim + partner_dim

        self.context_proj = nn.Sequential(
            nn.Linear(in_dim, hidden_dim),
            nn.LayerNorm(hidden_dim),
            nn.GELU(),
            nn.Dropout(dropout),
        )
        self.assay_embeddings = nn.Embedding(self.num_assays, hidden_dim)
        nn.init.normal_(self.assay_embeddings.weight, mean=0.0, std=0.02)

        if head_type == "mvt":
            self.density_head: nn.Module = LowRankMVTDensityHead(
                hidden_dim=hidden_dim, rank=rank, min_df=min_df
            )
        elif head_type == "mvn":
            self.density_head = LowRankMVNDensityHead(hidden_dim=hidden_dim, rank=rank)
        else:
            raise ValueError(f"Unsupported head_type: {head_type!r}; choose 'mvn' or 'mvt'.")

    @staticmethod
    def _masked_mean(hidden: torch.Tensor, mask: torch.Tensor | None) -> torch.Tensor:
        if mask is None:
            return hidden.mean(dim=1)
        w = mask.to(hidden.dtype).unsqueeze(-1)
        return (hidden * w).sum(dim=1) / w.sum(dim=1).clamp_min(1.0)

    def _assay_features(
        self,
        logica_out: Any,
        primary_attention_mask: torch.Tensor | None,
        partner_attention_mask: torch.Tensor | None,
    ) -> torch.Tensor:
        p_pool = self._masked_mean(logica_out.primary_contextual_hidden, primary_attention_mask)
        if getattr(self.logica_model, "partner_backbone", None) is not None:
            if logica_out.partner_contextual_hidden is not None:
                d_pool = self._masked_mean(logica_out.partner_contextual_hidden, partner_attention_mask)
            else:
                d_pool = torch.zeros(
                    p_pool.shape[0],
                    int(self.logica_model.partner_backbone.hidden_size),
                    dtype=p_pool.dtype,
                    device=p_pool.device,
                )
            joint = torch.cat([p_pool, d_pool], dim=-1)
        else:
            joint = p_pool

        base = self.context_proj(joint)  # (B, H)
        assay_idx = torch.arange(self.num_assays, device=base.device)
        assay_emb = self.assay_embeddings(assay_idx)  # (K, H)
        return base.unsqueeze(1) + assay_emb.unsqueeze(0)  # (B, K, H)

    def forward(
        self,
        primary_input_ids: torch.Tensor,
        primary_attention_mask: torch.Tensor | None = None,
        partner_input_ids: torch.Tensor | None = None,
        partner_attention_mask: torch.Tensor | None = None,
        *,
        y: torch.Tensor | None = None,
        obs_mask: torch.Tensor | None = None,
    ) -> dict[str, Any]:
        """Runs joint discrete (`LogiCA`) + continuous coupled multi-assay (`POMA`) inference."""
        logica_out = self.logica_model(
            primary_input_ids=primary_input_ids,
            primary_attention_mask=primary_attention_mask,
            partner_input_ids=partner_input_ids,
            partner_attention_mask=partner_attention_mask,
        )
        assay_h = self._assay_features(logica_out, primary_attention_mask, partner_attention_mask)
        raw = self.density_head(assay_h)
        if self.head_type == "mvt":
            df, mu, diag_var, factor = raw
            density_params: dict[str, torch.Tensor] = {
                "df": df,
                "mu": mu,
                "diag_var": diag_var,
                "factor": factor,
            }
        else:
            mu, diag_var, factor = raw
            density_params = {"mu": mu, "diag_var": diag_var, "factor": factor}

        result: dict[str, Any] = {
            "logica_output": logica_out,
            "assay_hidden": assay_h,
            "density_params": density_params,
            "mean": mu,
            "diag_var": diag_var,
            "factor": factor,
        }
        if y is not None:
            mask = obs_mask if obs_mask is not None else torch.ones_like(y, dtype=torch.bool)
            result["nll"] = -self.density_head.log_prob_masked(assay_h, y, mask).mean()
        return result

    def conditional_posterior(
        self,
        assay_hidden: torch.Tensor,
        y: torch.Tensor,
        obs_mask: torch.Tensor,
    ) -> tuple[torch.Tensor, torch.Tensor]:
        """Zero-retraining Schur triage posterior returning `(post_mean, post_var)` of shape `(B, K)`."""
        out = self.density_head.conditional_posterior(assay_hidden, y, obs_mask)
        if len(out) == 3:
            _post_df, post_mu, post_var = out
            return post_mu, post_var
        return out

    @staticmethod
    def abrank_3state_scores(
        mu1: torch.Tensor,
        var1: torch.Tensor,
        mu2: torch.Tensor,
        var2: torch.Tensor,
        m_impact: float = 1.00,
        m_neutral: float = 0.30,
    ) -> dict[str, torch.Tensor]:
        """Closed-form AbRank 3-state relational probabilities from marginal assay predictions."""
        return abrank_3state_from_gaussian(
            mu1=mu1, var1=var1, mu2=mu2, var2=var2, m_impact=m_impact, m_neutral=m_neutral
        )
