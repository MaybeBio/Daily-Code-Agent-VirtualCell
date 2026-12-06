"""Verify exact E(2) (rotation, translation, reflection) and isotropic scaling invariance."""

from __future__ import annotations

import math
import unittest
import torch

from marf.bridge import MARF
from marf.config import FlowConfig, LossConfig, ModelConfig


class TestE2AndScaleInvariance(unittest.TestCase):
    def setUp(self) -> None:
        torch.manual_seed(42)
        self.model_cfg = ModelConfig(
            feature_dim=32,
            num_genes=12,
            hidden_dim=32,
            num_layers=2,
            num_heads=4,
            num_neighbors=8,
            num_rbf=8,
            state_edge_dim=16,
            num_niches=6,
            use_niche_bridge=True,
            neighbor_only_state=True,
            dropout=0.0,
            attn_dropout=0.0,
        )
        self.flow_cfg = FlowConfig(mode="conditional_bridge", sample_steps=3)
        self.loss_cfg = LossConfig()
        self.model = MARF(self.model_cfg, self.flow_cfg, self.loss_cfg).eval()

        self.visual = torch.randn(1, 36, 32)
        self.coords = torch.randn(1, 36, 2) * 50.0
        self.state = torch.randn(1, 36, 12)
        self.t = torch.tensor([0.45])
        self.mask = torch.ones((1, 36), dtype=torch.bool)

    def _run_backbone(self, coords: torch.Tensor) -> torch.Tensor:
        with torch.no_grad():
            anchor = self.model.anchor(self.visual)
            out, _ = self.model.predict_backbone(
                noisy_state=self.state,
                visual=self.visual,
                coords=coords,
                t=self.t,
                anchor=anchor,
                spot_mask=self.mask,
            )
        return out

    def test_rotation_translation_reflection_and_scale(self) -> None:
        base_out = self._run_backbone(self.coords)

        theta = 1.17
        rot = torch.tensor(
            [[math.cos(theta), -math.sin(theta)], [math.sin(theta), math.cos(theta)]],
            dtype=self.coords.dtype,
        )
        reflect = torch.tensor([[-1.0, 0.0], [0.0, 1.0]], dtype=self.coords.dtype)
        shift = torch.tensor([[[123.4, -567.8]]], dtype=self.coords.dtype)
        scale = 3.75

        transformed = (self.coords @ rot.T @ reflect.T) * scale + shift
        transformed_out = self._run_backbone(transformed)

        max_diff = float((base_out - transformed_out).abs().max().item())
        self.assertLess(max_diff, 1e-5, f"Expected exact E(2)+scale invariance, got max_diff={max_diff:.2e}")


if __name__ == "__main__":
    unittest.main()
