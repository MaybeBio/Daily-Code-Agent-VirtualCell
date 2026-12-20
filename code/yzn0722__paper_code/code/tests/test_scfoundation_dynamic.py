"""Offline tests of the scFoundation protocol without pretrained parameters."""
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd
import torch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "upstream/dynamics"))
import run_scfoundation_balanced as scf


class DynamicTests(unittest.TestCase):
    def test_metric(self):
        row = scf.score([1, 1, -1], [1, .001, -1])
        self.assertEqual(row["score_pct"], 75)
        self.assertEqual(row["pred_flat"], 1)
        single = scf.score([-2, -1], [-.001, -1])
        self.assertEqual(single["metric"], "Down_recall")
        self.assertIsNone(single["recall_up"])
        self.assertEqual(single["score_pct"], 50)
        with self.assertRaises(ValueError):
            scf.score([0], [1])

    def test_frozen_positions_and_repeated_masks(self):
        x = np.tile(np.array([1, 2, 0, 4, 5, 5], np.float32), (10, 1))
        present = np.array([True, True, True, False, False, False])
        visits = []
        def negative(values, measured, mask):
            self.assertFalse(mask[:, 3:].any())
            visits.append(mask.numpy().copy())
            return torch.full_like(values, -2)
        y, means, digest = scf.simulate(x, present, 8, "cpu", negative, np.array([0, 1]))
        actual = np.vstack([np.sum(visits[:16], axis=0), np.sum(visits[16:], axis=0)])
        self.assertTrue(actual.any())
        np.testing.assert_allclose(y, x * .9 ** actual, atol=.003)
        np.testing.assert_array_equal(y[:, 3:], x[:, 3:])
        np.testing.assert_allclose(means[-1], y[:, :2].mean(0))
        for name in ("early_mean", "scalar"):
            base = scf.baseline(x, present, name, "cpu")
            self.assertEqual(scf.simulate(x, present, 8, "cpu", base, np.array([0]))[2], digest)

    def test_decoder_and_encoder(self):
        x = torch.tensor([[1., 2., 0., 0., 4., 4.]])
        measured = torch.tensor([True, True, True, False, False, False])
        mask = torch.tensor([[False, True, True, False, False, False]])
        def gather(data, keep, pad):
            return data[keep].view(1, -1), torch.zeros((1, 3), dtype=torch.bool)
        def model(**kw):
            self.assertEqual(kw["encoder_position_gene_ids"].tolist(), [[0, 4, 5]])
            self.assertEqual(kw["decoder_data"].tolist(), [[1, 102, 102, 0, 4, 4]])
            return x
        scf.forward(model, gather, x, measured, mask)

    def test_pipeline_export_and_ties(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            frame = pd.DataFrame([[1, 1, 5], [1, 1, 1], [0, 1, 0], [1, 2, 1], [2, 3, 3]],
                                 index=list("ABCDE"), columns=list("xyz"))
            time = p / "pt.csv"
            time.write_text("cell,time\nz,2\nx,0\ny,1\n")
            vocab = list("ABCDEF")
            data = scf.prepare(frame, frame.iloc[:4], time, vocab, "toy")
            self.assertEqual(data[-1]["evaluated"], 1)
            self.assertEqual(data[-1]["selection_sha256"], hashlib.sha256(b"A").hexdigest())
            self.assertAlmostEqual(np.expm1(data[0][0, :-2]).sum(), 10000, delta=.01)
            np.testing.assert_allclose(data[0][0, -2:], np.log10([6, 6]))
            dest = p / "run"
            res = scf.save_run(dest, data, 8, "cpu", scf.baseline(*data[:2], "scalar", "cpu"))
            self.assertEqual(res["prediction_sha256"], scf.sha(dest / "predictions_full.npy"))
            f = pd.read_csv(dest / "gene_delta_compare.csv")
            self.assertEqual(f[f.in_eval_set].gene.tolist(), ["A"])
            self.assertEqual(len(f), 4)
            self.assertEqual(pd.read_csv(dest / "trajectory.csv").shape, (16, 2))
            frame.loc["B"] = frame.loc["A"]
            with self.assertRaisesRegex(ValueError, "ambiguous"):
                scf.prepare(frame, frame.iloc[:4], time, vocab, "toy")

    def test_profiles(self):
        panels = json.loads(scf.PROTOCOL.read_text())
        self.assertEqual(len(panels), 6)
        for row in panels.values():
            self.assertEqual(row["panel_mapped"] * 3 // 10, row["evaluated"])
            self.assertEqual(row["up"] + row["down"], row["evaluated"])


if __name__ == "__main__":
    unittest.main()
