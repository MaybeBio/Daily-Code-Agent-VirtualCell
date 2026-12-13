"""Unit tests. Standard library only: python -m unittest -v"""
import io
import json
import os
import tempfile
import unittest

import cellgemma_abstain as ca


class TestStage1List(unittest.TestCase):
    def test_order_and_signs(self):
        self.assertEqual(ca.stage1_list("+A -B +C"), [("A", "+"), ("B", "-"), ("C", "+")])

    def test_deduplicates_keeping_first(self):
        # a repeated symbol must not be counted twice, and the first position is the one that counts
        self.assertEqual(ca.stage1_list("+A -B +A"), [("A", "+"), ("B", "-")])

    def test_truncated_trailing_token_is_dropped(self):
        # generations cut at the token cap often end in a bare sign
        self.assertEqual(ca.stage1_list("+A -B +"), [("A", "+"), ("B", "-")])

    def test_symbols_with_dots_and_dashes(self):
        self.assertEqual(ca.stage1_list("+MT-CO3 -HLA-DRB1 +C1.2"),
                         [("MT-CO3", "+"), ("HLA-DRB1", "-"), ("C1.2", "+")])

    def test_empty_and_none(self):
        self.assertEqual(ca.stage1_list(""), [])
        self.assertEqual(ca.stage1_list(None), [])


class TestVerdict(unittest.TestCase):
    def test_named_in_all_runs_is_specific(self):
        self.assertEqual(ca.verdict_for(3, 3), ca.SPECIFIC)

    def test_named_in_no_run_is_prior_only(self):
        self.assertEqual(ca.verdict_for(0, 3), ca.PRIOR_ONLY)

    def test_partially_named_is_unstable(self):
        self.assertEqual(ca.verdict_for(1, 3), ca.UNSTABLE)

    def test_zero_runs_does_not_claim_specific(self):
        self.assertEqual(ca.verdict_for(0, 0), ca.PRIOR_ONLY)


class TestAnalyse(unittest.TestCase):
    def setUp(self):
        self.prior = {"A": 0.5, "B": -0.25, "Z": 0.01}
        self.runs = [{"salida": "+A -B"}, {"salida": "+A +Q"}]

    def test_counts_positions_and_signs(self):
        rows = {r["gene"]: r for r in ca.analyse(self.runs, self.prior, ["A", "B", "Z"])}
        self.assertEqual(rows["A"]["named"], 2)
        self.assertEqual(rows["A"]["signs"], "++")
        self.assertEqual(rows["A"]["mean_position"], 1.0)
        self.assertEqual(rows["A"]["verdict"], ca.SPECIFIC)
        self.assertEqual(rows["B"]["named"], 1)
        self.assertEqual(rows["B"]["verdict"], ca.UNSTABLE)
        self.assertEqual(rows["Z"]["named"], 0)
        self.assertEqual(rows["Z"]["verdict"], ca.PRIOR_ONLY)
        self.assertIsNone(rows["Z"]["mean_position"])

    def test_gene_absent_from_prior_is_reported_not_crashed(self):
        rows = ca.analyse(self.runs, self.prior, ["Q"])
        self.assertIsNone(rows[0]["prior"])
        self.assertEqual(rows[0]["verdict"], ca.UNSTABLE)

    def test_fraction(self):
        rows = {r["gene"]: r for r in ca.analyse(self.runs, self.prior, ["A", "B"])}
        self.assertEqual(rows["A"]["fraction"], 1.0)
        self.assertEqual(rows["B"]["fraction"], 0.5)


class TestInputShapes(unittest.TestCase):
    def test_accepts_list_object_and_alternate_text_keys(self):
        with tempfile.TemporaryDirectory() as d:
            for payload, expected in (
                ([{"salida": "+A"}], 1),
                ({"runs": [{"output": "+A"}, {"text": "+A"}]}, 2),
                ({"salida": "+A"}, 1),
            ):
                p = os.path.join(d, "r.json")
                with open(p, "w", encoding="utf-8") as fh:
                    json.dump(payload, fh)
                self.assertEqual(len(ca.load_runs(p)), expected)

    def test_run_text_reads_each_key(self):
        self.assertEqual(ca.run_text({"output": "+A"}), "+A")
        self.assertEqual(ca.run_text({"nothing": 1}), "")
        self.assertEqual(ca.run_text("+A"), "+A")


class TestLongListsAbstainLess(unittest.TestCase):
    """Limit 2 of the README, asserted: list length drives the abstention rate."""

    def test_longer_list_names_more_genes(self):
        prior = {"G%03d" % i: 0.0 for i in range(100)}
        short = [{"salida": " ".join("+G%03d" % i for i in range(10))}]
        long = [{"salida": " ".join("+G%03d" % i for i in range(90))}]
        genes = list(prior)
        ab_short = sum(1 for r in ca.analyse(short, prior, genes) if r["verdict"] == ca.PRIOR_ONLY)
        ab_long = sum(1 for r in ca.analyse(long, prior, genes) if r["verdict"] == ca.PRIOR_ONLY)
        self.assertEqual(ab_short, 90)
        self.assertEqual(ab_long, 10)
        self.assertGreater(ab_short, ab_long)


class TestDegenerateRuns(unittest.TestCase):
    """Limit 4: the exact alternating +GENE -GENE loop is not a prediction."""

    def alternating(self, n):
        return " ".join(("+" if i % 2 == 0 else "-") + "G%04d" % i for i in range(n))

    def test_perfect_alternation_is_one(self):
        self.assertEqual(ca.alternation(self.alternating(100)), 1.0)

    def test_all_same_sign_is_zero_changes(self):
        text = " ".join("+G%04d" % i for i in range(100))
        self.assertEqual(ca.alternation(text), 0.0)

    def test_short_list_is_not_judged(self):
        # too few tokens to tell a loop from chance, so it must not be called degenerate
        self.assertEqual(ca.alternation("+A -B +C"), 0.0)
        self.assertFalse(ca.is_degenerate("+A -B +C"))

    def test_alternating_long_list_is_degenerate(self):
        self.assertTrue(ca.is_degenerate(self.alternating(2048)))

    def test_mixed_list_is_not_degenerate(self):
        # 50 ups then 50 downs: one sign change in 99 pairs
        text = " ".join("+G%04d" % i for i in range(50)) + " " + " ".join("-H%04d" % i for i in range(50))
        self.assertFalse(ca.is_degenerate(text))

    def test_alternation_is_measured_before_deduplication(self):
        """A loop that repeats genes still reads ~1.0; on the de-duplicated list it would not."""
        # every 5th token reuses a low-numbered gene, so de-duplication drops elements
        # irregularly and merges same-sign neighbours - which is what real loops do
        text = " ".join(("+" if i % 2 == 0 else "-") + ("G%03d" % (i % 23 if i % 5 == 0 else i))
                        for i in range(300))
        self.assertEqual(ca.alternation(text), 1.0)
        dedup_signs = [s for _g, s in ca.stage1_list(text)]
        changes = sum(1 for a, b in zip(dedup_signs, dedup_signs[1:]) if a != b)
        self.assertLess(changes / (len(dedup_signs) - 1), ca.DEGENERATE_ALTERNATION)
        self.assertTrue(ca.is_degenerate(text))

    def test_duplicate_fraction(self):
        self.assertEqual(ca.duplicate_fraction("+A -B +C"), 0.0)
        self.assertAlmostEqual(ca.duplicate_fraction("+A -B +A -B"), 0.5)
        self.assertEqual(ca.duplicate_fraction(""), 0.0)

    def test_split_runs_separates_them(self):
        good = {"salida": " ".join("+G%04d" % i for i in range(60)) + " " + " ".join("-H%04d" % i for i in range(60))}
        bad = {"salida": self.alternating(400)}
        usable, degenerate = ca.split_runs([good, bad, good])
        self.assertEqual(len(usable), 2)
        self.assertEqual(len(degenerate), 1)
        self.assertIs(degenerate[0], bad)

    def test_degenerate_run_would_have_faked_a_verdict(self):
        """The bug this guard fixes: in a loop almost every gene reads 'specific'."""
        prior = {"ATXN2": -0.012}
        loop = [{"salida": " ".join(
            ("+" if i % 2 == 0 else "-") + ("ATXN2" if i == 500 else "G%04d" % i) for i in range(2048))}]
        rows = ca.analyse(loop, prior, ["ATXN2"])
        self.assertEqual(rows[0]["verdict"], ca.SPECIFIC)   # what you would wrongly conclude
        usable, degenerate = ca.split_runs(loop)
        self.assertEqual(usable, [])                        # what the guard does instead
        self.assertEqual(len(degenerate), 1)


class TestCliRefusesWhenAllRunsAreDegenerate(unittest.TestCase):
    def test_exit_code_2_and_no_table(self):
        import contextlib
        with tempfile.TemporaryDirectory() as d:
            runs = os.path.join(d, "runs.json")
            with open(runs, "w", encoding="utf-8") as fh:
                json.dump([{"salida": " ".join(
                    ("+" if i % 2 == 0 else "-") + "G%04d" % i for i in range(400))}], fh)
            dec = os.path.join(d, "tahoe")
            os.makedirs(dec)
            with open(os.path.join(dec, "mean_delta_global.json"), "w", encoding="utf-8") as fh:
                json.dump({"APP": 0.045}, fh)
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                code = ca.main([runs, "--decoder-dir", dec, "--genes", "APP"])
            self.assertEqual(code, 2)
            self.assertIn("NO USABLE RUNS", buf.getvalue())
            self.assertNotIn("PRIOR ONLY", buf.getvalue())


if __name__ == "__main__":
    unittest.main()
