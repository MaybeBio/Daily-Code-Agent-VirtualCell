"""End-to-end CPU smoke test covering presets, training, checkpointing, ODE solvers, and metrics."""

from __future__ import annotations

from pathlib import Path
import tempfile
import unittest
import torch

from marf.config import list_presets, load_preset
from marf.data import TissueSlide
from marf.engine import evaluate_slides, load_checkpoint, seed_everything, train_single_fold
from marf.metrics import aggregate_kfold_metrics


def _make_synthetic_slide(name: str, num_spots: int, feat_dim: int, num_genes: int, seed: int) -> TissueSlide:
    gen = torch.Generator().manual_seed(seed)
    coords = torch.randn((num_spots, 2), generator=gen) * 20.0
    visual = torch.randn((num_spots, feat_dim), generator=gen)
    # Create spatially structured synthetic expression correlated with visual features & coordinates
    w_proj = torch.randn((feat_dim, num_genes), generator=gen) * 0.15
    spatial_wave = torch.sin(coords[:, :1] * 0.1) + torch.cos(coords[:, 1:2] * 0.1)
    expression = torch.relu(visual @ w_proj + 0.3 * spatial_wave + 0.1 * torch.randn((num_spots, num_genes), generator=gen))
    genes = [f"GENE_{i:02d}" for i in range(num_genes)]
    return TissueSlide(name=name, visual=visual, coords=coords, expression=expression, gene_names=genes)


class TestEndToEndPipeline(unittest.TestCase):
    def test_all_yaml_presets_load(self) -> None:
        presets = list_presets()
        self.assertIn("marf_full", presets)
        self.assertIn("marf_neighbor_only", presets)
        for name in presets:
            cfg = load_preset(name)
            self.assertEqual(cfg.preset, name)

    def test_train_checkpoint_and_eval_modes(self) -> None:
        seed_everything(0)
        feat_dim, num_genes = 24, 10
        train_slides = [
            _make_synthetic_slide("train_a", 40, feat_dim, num_genes, seed=1),
            _make_synthetic_slide("train_b", 35, feat_dim, num_genes, seed=2),
        ]
        eval_slides = [
            _make_synthetic_slide("test_a", 32, feat_dim, num_genes, seed=3),
        ]

        for preset_name in ("marf_full", "marf_neighbor_only", "marf_residual"):
            with self.subTest(preset=preset_name), tempfile.TemporaryDirectory() as tmpdir:
                cfg = load_preset(
                    preset_name,
                    overrides={
                        "model": {
                            "feature_dim": feat_dim,
                            "num_genes": num_genes,
                            "hidden_dim": 32,
                            "num_layers": 2,
                            "num_heads": 4,
                            "num_neighbors": 6,
                            "num_rbf": 8,
                            "state_edge_dim": 16,
                            "num_niches": 4,
                        },
                        "flow": {
                            "anchor_hidden_dim": 32,
                            "sample_steps": 3,
                            "eval_samples": 1,
                        },
                        "data": {
                            "encoder": "custom",
                            "crops_per_slide": 2,
                            "num_workers": 0,
                        },
                        "train": {
                            "device": "cpu",
                            "epochs": 2,
                            "patience": 5,
                            "batch_size": 2,
                            "eval_interval": 1,
                            "final_eval_samples": 2,
                        },
                    },
                )
                # Keep custom feature_dim when encoder is not in ENCODER_DIMS
                self.assertEqual(cfg.model.feature_dim, feat_dim)

                fold_dir = Path(tmpdir) / "fold_0"
                fold_summary = train_single_fold(
                    cfg=cfg,
                    cohort="SYNTH",
                    fold_idx=0,
                    train_slides=train_slides,
                    eval_slides=eval_slides,
                    fold_dir=fold_dir,
                    verbose=False,
                )

                for key in (
                    "pearson_mean",
                    "euler_1sample_pcc",
                    "nfe1_pcc",
                    "delta_ode_pcc",
                    "morans_i_mae",
                    "gene_coexp_corr",
                    "boundary_pcc",
                ):
                    self.assertIn(key, fold_summary)

                # Verify checkpoint reload + Heun solver inference
                ckpt_path = fold_dir / "checkpoints" / "best.pt"
                self.assertTrue(ckpt_path.is_file())
                reloaded, reloaded_cfg, _ = load_checkpoint(ckpt_path, device="cpu")
                self.assertEqual(reloaded_cfg.preset, preset_name)

                heun_res = evaluate_slides(
                    model=reloaded,
                    eval_slides=eval_slides,
                    device=torch.device("cpu"),
                    num_steps=3,
                    solver="heun",
                    num_samples=2,
                    compute_mechanistic=True,
                )
                self.assertIn("all", heun_res)

                agg = aggregate_kfold_metrics([fold_summary, fold_summary])
                self.assertEqual(agg["num_folds"], 2)
                self.assertEqual(len(agg["pearson_corrs"]), num_genes)


if __name__ == "__main__":
    unittest.main()
