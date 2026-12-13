"""CPU-only fixtures for fixed-budget TF evaluation and public direction targets."""
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "upstream/dynamics"))
import evaluate_shared_direction as direction

spec = importlib.util.spec_from_file_location("fixed_tf", ROOT / "upstream/evaluation/evaluate_tf_fixed_budget.py")
tf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tf)


class FixedTFTests(unittest.TestCase):
    def fixture(self):
        truth = {name: {f"{name}_{i:02d}" for i in range(n)} for name, n in [("A", 25), ("B", 40), ("C", 25)]}
        ref = pd.DataFrame([(a, b) for a, values in truth.items() for b in sorted(values)], columns=["Gene1", "Gene2"])
        frames = {}
        for method in tf.METHODS:
            pairs = [("A", f"A_{i:02d}", 100-i) for i in range(10)]
            pairs += [("A", f"B_{i:02d}", -90+i) for i in range(10)]
            pairs += [("B", f"B_{i:02d}", 100-i) for i in range(20)]
            if method == "cos_tok":
                pairs += [("C", f"C_{i:02d}", 100-i) for i in range(20)]
            pairs += [("A", "A_00", 1), ("A", "A", 1000)]
            frames[method] = pd.DataFrame(pairs, columns=["Gene1", "Gene2", "EdgeWeight"])
        return ref, frames

    def test_same_tfs_budget_macro_f1_and_coverage(self):
        ref, frames = self.fixture()
        result = tf.evaluate(ref, frames, [20, 50], 42)
        z = result["summary"].query("universe == 'reference_universe' and cohort == 'budget_specific_common'")
        self.assertEqual(len(z), 3)
        self.assertTrue(z.n_tfs.eq(2).all())
        np.testing.assert_allclose(z.macro_precision, .75)
        np.testing.assert_allclose(z.macro_recall, .45)
        np.testing.assert_allclose(z.macro_f1, (20/45 + 40/60)/2)
        self.assertNotAlmostEqual(z.macro_f1.iloc[0], 2*.75*.45/(.75+.45))
        coverage = result["coverage"].query("universe == 'reference_universe' and k == 20").set_index("method")
        self.assertEqual(coverage.loc["cos_tok", "coverage"], 1)
        self.assertAlmostEqual(coverage.loc["attn", "coverage"], 2/3)
        self.assertTrue(coverage.common_tf_count.eq(2).all())
        self.assertFalse(result["per_tf"].pred_total.ne(20).any())

    def test_ties_do_not_depend_on_input_order_or_reference_hits(self):
        frame = pd.DataFrame({"Gene1": ["A"]*30, "Gene2": [f"G{i}" for i in range(30)], "EdgeWeight": [1.]*30})
        first = tf.rank_edges(frame, {"A"}, set(frame.Gene2), 42).head(20).Gene2.tolist()
        second = tf.rank_edges(frame.sample(frac=1, random_state=19), {"A"}, set(frame.Gene2), 42).head(20).Gene2.tolist()
        self.assertEqual(first, second)

    def test_original_evaluator_remains_available_for_baseline(self):
        ref, frames = self.fixture()
        with tempfile.TemporaryDirectory() as temp:
            p = Path(temp)
            ref.to_csv(p/"ref.csv", index=False)
            paths = {}
            for method, frame in frames.items():
                paths[method] = p/(method+".tsv")
                frame.to_csv(paths[method], sep="\t", index=False)
            summaries, details = tf.legacy(p/"ref.csv", paths, ROOT/"plots/fig04b_tf_f1_hESC.py")
            self.assertEqual(len(summaries), 6)
            self.assertFalse(details.empty)


class DirectionTests(unittest.TestCase):
    def test_imbalanced_classes_are_macro_averaged(self):
        result = direction.strict_scores(np.ones(4), np.array([1, 1, 1, -1]))
        self.assertEqual(result["ordinary_accuracy"], .75)
        self.assertEqual(result["balanced_accuracy"], .5)

    def test_zero_and_missing_predictions_stay_in_denominator(self):
        result = direction.strict_scores(np.array([1, 0, -1, np.nan]), np.array([1, 1, -1, -1]))
        self.assertEqual(result["n_scored"], 4)
        self.assertEqual(result["balanced_accuracy"], .5)
        self.assertEqual(result["n_predictions_neutral"], 1)
        self.assertEqual(result["n_predictions_missing"], 1)
        self.assertEqual(result["direction_prediction_coverage"], .5)

    def test_single_class_is_not_two_class_balanced_accuracy(self):
        result = direction.strict_scores(np.array([-1., 0]), np.array([-1., -1.]))
        self.assertIsNone(result["balanced_accuracy"])
        self.assertEqual(result["macro_recall_present_classes"], .5)
        self.assertEqual(result["metric_label"], "Down_recall_only")

    def test_native_rank_sorts_all_genes_before_oov_filter(self):
        x = np.zeros((2, 32), dtype=np.float32)
        x[1, :3] = [2, 3, 1]
        mask = np.arange(32) % 2 == 0
        ids = np.arange(32)+1
        delta, coverage = direction.observed_rank_delta(x, mask, ids, np.array([True, False]), np.array([False, True]), 6)
        expected = []
        for row in np.log1p(x):
            order = np.argsort(-row)
            chosen = order[mask[order]][:6]
            positions = {ids[g]: i for i, g in enumerate(chosen)}
            expected.append(np.array([positions.get(ids[g], len(chosen)) for g in np.flatnonzero(mask)]))
        np.testing.assert_allclose(delta[mask], expected[0]-expected[1])
        np.testing.assert_array_equal(coverage[mask], expected[0] < 6)

    def write_inputs(self, root, second_budget=16):
        genes = list("ABCDEF")
        matrix = pd.DataFrame({"early1": [1,9,2,3,0,0], "early2": [1,9,2,3,0,0],
                               "late1": [9,1,3,3,10,10], "late2": [9,1,3,3,10,10]}, index=genes)
        matrix.to_csv(root/"expression.csv")
        pd.DataFrame({"cell": matrix.columns, "pt": [0, .1, .9, 1]}).to_csv(root/"pt.csv", index=False)
        pd.DataFrame({"gene": genes, "is_mapped": True, "in_eval": True,
                      "delta_pred": [1,-1,1,0,1,1], "delta_true": [8,-8,1,0,10,10]}).to_csv(root/"one.csv", index=False)
        pd.DataFrame({"gene": genes[:5], "mapped": [True]*4+[False], "in_eval_set": True,
                      "pred_delta": [1,-1,1,0,1], "true_delta": [8,-8,1,0,10]}).to_csv(root/"two.csv", index=False)
        manifest = {"datasets": {"test": {"expression_csv": "expression.csv", "pseudotime_csv": "pt.csv",
                     "predictions": [{"model": "first", "format": "scgpt", "path": "one.csv", "iterations": 16},
                                     {"model": "second", "format": "scfoundation", "path": "two.csv", "iterations": second_budget}]}}}
        path = root/"manifest.json"
        path.write_text(json.dumps(manifest), encoding="utf-8")
        return path

    def test_prepare_freezes_same_genes_and_top_list_with_missing_rows(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            manifest = self.write_inputs(root)
            direction.prepare(manifest, root/"prepared", fraction=.5)
            public = pd.read_csv(root/"prepared/public_genes.csv")
            self.assertEqual(set(public.loc[public.in_common, "gene"]), set("ABCD"))
            self.assertEqual(set(public.loc[public.in_common_top30, "gene"]), set("AB"))
            result = direction.score_frozen(root/"prepared/public_genes.csv", root/"prepared/native_gene_features.csv", root/"scores")
            scores = result[result.scenario == "common_top30_public_labels"]
            self.assertEqual(len(scores), 2)
            self.assertTrue(scores.balanced_accuracy.eq(1).all())
            self.assertTrue(scores.n_selected.eq(2).all())

    def test_mixed_iterations_require_explicit_opt_in_and_are_preserved(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            manifest = self.write_inputs(root, second_budget=4)
            with self.assertRaisesRegex(ValueError, "Mixed iteration"):
                direction.prepare(manifest, root/"rejected")
            self.assertFalse((root/"rejected").exists())
            direction.prepare(manifest, root/"prepared", fraction=.5, allow_mixed=True)
            result = direction.score_frozen(root/"prepared/public_genes.csv", root/"prepared/native_gene_features.csv", root/"scores")
            self.assertEqual(set(result.saved_iterations), {4, 16})

    def test_missing_prediction_file_fails_without_fabricating_model(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            manifest = self.write_inputs(root)
            (root/"two.csv").unlink()
            with self.assertRaises(FileNotFoundError):
                direction.prepare(manifest, root/"prepared")
            self.assertFalse((root/"prepared").exists())

    def test_numeric_looking_cell_ids_align_with_expression_headers(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            pd.DataFrame({"0": [1.], "1": [2.], "2": [3.], "3": [4.]},
                         index=["A"]).to_csv(root/"expression.csv")
            pd.DataFrame({"cell": [0, 1, 2, 3], "pt": [0, .1, .9, 1]}).to_csv(root/"pt.csv", index=False)
            public, cells, _, _, _, meta = direction.read_public_expression(root/"expression.csv", root/"pt.csv")
            self.assertEqual(meta["n_cells"], 4)
            self.assertEqual(public.loc["A", "delta_public"], 3.)
            self.assertEqual(cells.cell.tolist(), ["0", "1", "2", "3"])


if __name__ == "__main__":
    unittest.main()
