"""Unit tests for the modular `LogiCA` <-> `POMA` bridge."""

from __future__ import annotations

from types import SimpleNamespace

import torch
from torch import nn

from poma.logica_bridge import LogiCAPOMABridge


class _StubBackbone(nn.Module):
    def __init__(self, hidden_size: int, vocab_size: int) -> None:
        super().__init__()
        self.hidden_size = hidden_size
        self.vocab_size = vocab_size
        self.emb = nn.Embedding(vocab_size, hidden_size)
        self.head = nn.Linear(hidden_size, vocab_size)

    def forward(self, ids: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        h = self.emb(ids)
        return h, self.head(h)


class _StubLogiCA(nn.Module):
    def __init__(self, p_dim: int = 32, d_dim: int = 24, dual: bool = True) -> None:
        super().__init__()
        self.primary_backbone = _StubBackbone(p_dim, 24)
        self.partner_backbone = _StubBackbone(d_dim, 16) if dual else None

    def forward(
        self,
        primary_input_ids: torch.Tensor,
        primary_attention_mask: torch.Tensor | None = None,
        partner_input_ids: torch.Tensor | None = None,
        partner_attention_mask: torch.Tensor | None = None,
    ) -> SimpleNamespace:
        _ = (primary_attention_mask, partner_attention_mask)
        ph, pl = self.primary_backbone(primary_input_ids)
        if self.partner_backbone is not None and partner_input_ids is not None:
            dh, dl = self.partner_backbone(partner_input_ids)
        else:
            dh, dl = None, None
        return SimpleNamespace(
            primary_holo_logits=pl,
            primary_apo_logits=pl,
            partner_holo_logits=dl,
            partner_apo_logits=dl,
            primary_contextual_hidden=ph,
            partner_contextual_hidden=dh,
        )


def test_logica_poma_bridge_dual_and_single() -> None:
    torch.manual_seed(0)
    for dual in (True, False):
        for head_type in ("mvn", "mvt"):
            bridge = LogiCAPOMABridge(
                _StubLogiCA(dual=dual),
                num_assays=5,
                hidden_dim=32,
                rank=2,
                head_type=head_type,  # type: ignore[arg-type]
            )
            p_ids = torch.randint(0, 24, (4, 10))
            p_mask = torch.ones_like(p_ids)
            d_ids = torch.randint(0, 16, (4, 7)) if dual else None
            d_mask = torch.ones_like(d_ids) if d_ids is not None else None
            y = torch.randn(4, 5)
            obs_mask = torch.tensor([[True, False, True, True, False]] * 4)

            out = bridge(p_ids, p_mask, d_ids, d_mask, y=y, obs_mask=obs_mask)
            assert out["mean"].shape == (4, 5)
            assert torch.isfinite(out["nll"])
            out["nll"].backward()

            # Zero-retraining Schur triage conditioning
            cond_mu, cond_var = bridge.conditional_posterior(out["assay_hidden"].detach(), y, obs_mask)
            assert cond_mu.shape == (4, 5)
            assert cond_var.shape == (4, 5)
            assert torch.all(cond_var[~obs_mask] > 0)
            assert torch.allclose(cond_var[obs_mask], torch.zeros_like(cond_var[obs_mask]), atol=1e-5)

            # AbRank 3-state relational probabilities sum to 1
            tot_var = out["diag_var"].detach() + (out["factor"].detach() ** 2).sum(dim=-1)
            ab = bridge.abrank_3state_scores(
                out["mean"][:2, 0].detach(), tot_var[:2, 0], out["mean"][2:, 0].detach(), tot_var[2:, 0]
            )
            probs = (
                ab["log_prob_improved"].exp()
                + ab["log_prob_neutral"].exp()
                + ab["log_prob_depleted"].exp()
            )
            assert torch.allclose(probs, torch.ones_like(probs), atol=1e-5)
