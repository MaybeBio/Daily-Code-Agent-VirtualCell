"""Mechanism-level checks; run with unittest (pytest is optional)."""
import unittest

import numpy as np
import torch

from novae_lab.mini import MiniConfig, MiniNovae, PanelEmbedding, PatchCache, segment_softmax
from novae_lab.sinkhorn import SlideSupportQueue, sinkhorn_codes


class MiniTests(unittest.TestCase):
    def setUp(self):
        torch.manual_seed(17)

    def test_sinkhorn_matches_three_iteration_reference(self):
        scores = torch.randn(32, 8, dtype=torch.float64) * 0.1
        q = torch.exp(scores / 0.05)
        q /= q.sum()
        for _ in range(3):
            q = q / q.sum(0, keepdim=True) / q.shape[1]
            q = q / q.sum(1, keepdim=True) / q.shape[0]
        q /= q.sum(1, keepdim=True)
        torch.testing.assert_close(sinkhorn_codes(scores), q, rtol=1e-11, atol=1e-12)

    def test_sinkhorn_stability_and_detachment(self):
        scores = (torch.randn(40, 7) * 2000).requires_grad_()
        q = sinkhorn_codes(scores)
        self.assertTrue(torch.isfinite(q).all())
        self.assertFalse(q.requires_grad)
        torch.testing.assert_close(q.sum(1), torch.ones(40))

    def test_sinkhorn_marginals_after_convergence(self):
        scores = torch.randn(80, 7, dtype=torch.float64) * 0.05
        q = sinkhorn_codes(scores, iterations=200)
        torch.testing.assert_close(q.mean(0), torch.full((7,), 1/7, dtype=torch.float64), rtol=1e-9, atol=1e-10)

    def test_rho_is_a_lower_bound_not_fixed_support(self):
        queue = SlideSupportQueue(2, 8, rho=0.25)
        selected = queue(torch.full((20, 8), 0.5), 0)
        self.assertEqual(len(selected), 8)
        queue.queue[1] = 0.9
        selected = queue(torch.full((20, 8), -0.5), 0)
        self.assertGreaterEqual(len(selected), 2)

    def test_panel_permutation_invariance(self):
        embedding = PanelEmbedding(9, 5)
        x = torch.randn(6, 9)
        permutation = torch.randperm(9)
        torch.testing.assert_close(embedding(x, torch.arange(9)), embedding(x[:, permutation], permutation))

    def test_missing_panel_is_not_zero_padding(self):
        embedding = PanelEmbedding(9, 5)
        x = torch.randn(6, 9)
        kept = torch.tensor([0, 2, 4, 6])
        zero_padded = x.clone()
        zero_padded[:, torch.tensor([1, 3, 5, 7, 8])] = 0
        self.assertFalse(torch.allclose(embedding(x[:, kept], kept), embedding(zero_padded, torch.arange(9))))

    def test_segment_softmax_conserves_each_group(self):
        group = torch.tensor([0, 1, 1, 2, 2, 2])
        value = torch.randn(6, 3)
        out = segment_softmax(value, group, 3)
        for i in range(3):
            torch.testing.assert_close(out[group == i].sum(0), torch.ones(3))

    @staticmethod
    def path_cache():
        xy = np.column_stack([np.arange(7) * 20, np.zeros(7)]).astype(np.float32)
        edges = np.array([np.r_[np.arange(6), np.arange(1, 7)], np.r_[np.arange(1, 7), np.arange(6)]])
        cfg = MiniConfig(embedding_dim=8, hidden_dim=8, output_dim=8, prototypes=4)
        cache = PatchCache(np.random.default_rng(3).normal(size=(7, 12)).astype(np.float32), xy, np.zeros(7), edges, cfg)
        return cache, cfg

    def test_exact_hop_positive_pair(self):
        cache, _ = self.path_cache()
        self.assertEqual(set(cache.views[3]), {1, 5})
        self.assertEqual(set(cache.nodes[3].tolist()), {1, 2, 3, 4, 5})

    def test_graph_rejects_cross_slide_edges(self):
        cfg = MiniConfig()
        with self.assertRaisesRegex(ValueError, "cross slide"):
            PatchCache(np.zeros((2, 3)), np.zeros((2, 2)), np.array([0, 1]), np.array([[0, 1], [1, 0]]), cfg)

    def test_finite_backward_without_ground_truth(self):
        cache, cfg = self.path_cache()
        model = MiniNovae(12, 1, cfg)
        centers = np.array([1, 2, 3, 4])
        loss, _ = model.loss(cache.batch(centers, True), cache.batch(centers[::-1], True), 0)
        loss.backward()
        self.assertTrue(torch.isfinite(loss))
        gradients = [p.grad for p in model.parameters() if p.grad is not None]
        self.assertTrue(gradients)
        self.assertTrue(all(torch.isfinite(g).all() for g in gradients))


if __name__ == "__main__":
    unittest.main()
