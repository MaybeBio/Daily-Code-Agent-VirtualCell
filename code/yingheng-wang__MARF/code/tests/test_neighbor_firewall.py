"""Verify the strict j != i anti-self-copy firewall in neighbor-only mode."""

from __future__ import annotations

import unittest
import torch

from marf.bridge import MARF
from marf.config import FlowConfig, LossConfig, ModelConfig


class TestNeighborOnlyFirewall(unittest.TestCase):
    def test_zero_direct_self_state_gradient(self) -> None:
        torch.manual_seed(7)
        model_cfg = ModelConfig(
            feature_dim=24,
            num_genes=10,
            hidden_dim=32,
            num_layers=1,
            num_heads=4,
            num_neighbors=6,
            num_rbf=8,
            state_edge_dim=16,
            num_niches=4,
            use_niche_bridge=False,
            neighbor_only_state=True,
            dropout=0.0,
            attn_dropout=0.0,
        )
        model = MARF(model_cfg, FlowConfig(mode="conditional_bridge"), LossConfig()).eval()

        visual = torch.randn(1, 20, 24)
        coords = torch.randn(1, 20, 2) * 10.0
        state = torch.randn(1, 20, 10, requires_grad=True)
        t = torch.tensor([0.92])
        mask = torch.ones((1, 20), dtype=torch.bool)

        anchor = model.anchor(visual)
        pred, _ = model.predict_backbone(
            noisy_state=state,
            visual=visual,
            coords=coords,
            t=t,
            anchor=anchor,
            spot_mask=mask,
        )

        # Spot 0's output must have strictly zero derivative wrt spot 0's own input state,
        # while retaining non-zero derivative wrt its spatial neighbors j != 0.
        spot_idx = 0
        pred[0, spot_idx].sum().backward()
        grad_self = float(state.grad[0, spot_idx].abs().max().item())
        grad_other = float(state.grad[0, 1:].abs().max().item())

        self.assertEqual(grad_self, 0.0, f"Self-state leaked into spot {spot_idx}: grad={grad_self}")
        self.assertGreater(grad_other, 1e-6, "Neighbor gradients unexpectedly vanished")


if __name__ == "__main__":
    unittest.main()
