import unittest

from benchmark_data import load_results, summarize, validate, hosted_runtime


class BenchmarkTests(unittest.TestCase):
    def setUp(self):
        self.data = load_results()

    def test_complete_design(self):
        self.assertEqual(len(self.data), 24)
        self.assertEqual(self.data["Model"].nunique(), 8)
        self.assertEqual(self.data["Method"].nunique(), 5)
        self.assertTrue((self.data.groupby("Model")["Test_cells"].sum() == 62160).all())

    def test_recorded_means(self):
        means = summarize(self.data).set_index("Model")
        self.assertAlmostEqual(means.loc["scGPT (50D)", "Accuracy_mean"], 0.8868448069850742)
        self.assertAlmostEqual(means.loc["scGPT (50D)", "Macro_F1_mean"], 0.8336146364325142)
        self.assertAlmostEqual(means.loc["PCA (50D)", "Accuracy_mean"], 0.8823668223214427)

    def test_reject_duplicate_fold(self):
        bad = self.data.copy()
        bad.loc[1] = bad.loc[0]
        with self.assertRaises(ValueError):
            validate(bad)

    def test_reject_invalid_score(self):
        bad = self.data.copy()
        bad.loc[0, "Accuracy"] = 1.2
        with self.assertRaises(ValueError):
            validate(bad)

    def test_hosted_runtime(self):
        r = hosted_runtime(self.data)
        self.assertEqual(set(r.index), {"scGPT", "Geneformer", "UCE"})
        self.assertAlmostEqual(r.loc["scGPT", "Native"] / r.loc["scGPT", "50D"], 13.03668, places=3)


if __name__ == "__main__":
    unittest.main()
