#!/usr/bin/env python3
"""
tests/test_standalone_cli.py
Automated unit & regression tests for tools/run_guardrail_standalone.py (v2.4.1).

Verifies:
  1. Strict three-way missing-gene semantics:
       - NOT_IN_DATASET_GENOME (only when --features supplied and symbol absent)
       - UNEXPORTED_IN_CSV_TABLE (omitted from filtered DE CSV, never mislabeled NOT_IN_DATASET_GENOME)
       - ABSENT / MEASURED_ZERO (explicitly measured at zero/floor, or implicit zero in full_matrix mode)
  2. Seurat FindAllMarkers & Scanpy rank_genes_groups minimal examples reproduce exact expected alerts
  3. 100% bit-for-bit alert parity against frozen bio_tools.py v2.2.1 across all 91 benchmark clusters
  4. Frozen tools/bio_tools.py SHA-256 integrity check
"""
import csv
import hashlib
import json
import sqlite3
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
TOOLS_DIR = REPO_ROOT / "tools"
sys.path.insert(0, str(TOOLS_DIR))

import bio_tools as bt  # noqa: E402
import run_guardrail_standalone as cli  # noqa: E402

DB_PATH = REPO_ROOT / "benchmark_v2" / "bio_sandbox_v2.sqlite"
EX_DIR = REPO_ROOT / "examples" / "minimal_seurat_scanpy_example"


class TestStandaloneCLIMissingness(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        conn = sqlite3.connect(str(DB_PATH))
        try:
            cls.blood_panel = bt.auto_extract_lineage_panel(conn, "Blood", top_n=10)
        finally:
            conn.close()
        cls.pbmc_features = cli.load_features_file(str(EX_DIR / "pbmc3k_hg19_features.txt"))

    def test_bio_tools_frozen_sha256_intact(self):
        digest = hashlib.sha256((TOOLS_DIR / "bio_tools.py").read_bytes()).hexdigest()
        self.assertTrue(
            digest.startswith("de1d36e464971090"),
            f"Frozen bio_tools.py SHA-256 changed unexpectedly: {digest}",
        )

    def test_no_features_never_emits_not_in_dataset_genome(self):
        """Filtered DE CSV without --features must mark absent rows UNEXPORTED_IN_CSV_TABLE, NEVER NOT_IN_DATASET_GENOME."""
        with tempfile.TemporaryDirectory() as tmp:
            csv_p = Path(tmp) / "tiny_de.csv"
            with open(csv_p, "w", encoding="utf-8", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(["cluster", "gene", "avg_log2FC", "pct.1", "pct.2"])
                # Only 3 T-cell markers exported; CD79A/MS4A1/TRAC all absent from CSV
                w.writerow(["C0", "CD3D", 2.1, 0.85, 0.12])
                w.writerow(["C0", "CD3E", 1.9, 0.80, 0.11])
                w.writerow(["C0", "IL7R", 1.7, 0.72, 0.15])
                # Explicitly measured zero row
                w.writerow(["C0", "MS4A1", 0.0, 0.0, 0.14])

            args = cli.build_parser().parse_args([
                "screen-csv", "--csv", str(csv_p), "--tissue", "Blood", "--db", str(DB_PATH), "--quiet"
            ])
            res = cli.cmd_screen_csv(args)

        self.assertEqual(res["input_mode_resolved"], "filtered_de")
        self.assertIsNone(res["n_assayed_features"])
        self.assertTrue(any("NO_FEATURES_FILE_SUPPLIED" in w for w in res["warnings"]))

        c0 = res["clusters"][0]
        self.assertEqual(c0["recommended_action"], "ROUTE_TO_STAGE2_SUBTYPING")
        self.assertEqual(c0["gene_missingness_summary"]["n_not_in_dataset_genome"], 0)
        self.assertGreater(c0["gene_missingness_summary"]["n_unexported_in_csv"], 0)
        self.assertIn("MS4A1", c0["panel_details"]["B_lineage"]["measured_absent_genes"])
        self.assertIn("CD79A", c0["panel_details"]["B_lineage"]["unexported_genes"])
        self.assertEqual(c0["panel_details"]["B_lineage"]["not_in_genome_genes"], [])

    def test_with_features_distinguishes_all_three_states(self):
        """With --features (hg19 PBMC lacking panel genes JCHAIN/SDC1/CCR3), distinguish unmeasured vs unexported vs measured-zero."""
        self.assertNotIn("JCHAIN", self.pbmc_features)
        self.assertNotIn("SDC1", self.pbmc_features)
        self.assertIn("CD79A", self.pbmc_features)
        self.assertIn("MS4A1", self.pbmc_features)

        with tempfile.TemporaryDirectory() as tmp:
            csv_p = Path(tmp) / "tiny_de.csv"
            with open(csv_p, "w", encoding="utf-8", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(["cluster", "gene", "avg_log2FC", "pct.1", "pct.2"])
                w.writerow(["C0", "CD3D", 2.1, 0.85, 0.12])
                w.writerow(["C0", "CD3E", 1.9, 0.80, 0.11])
                w.writerow(["C0", "MS4A1", 0.0, 0.0, 0.14])  # explicitly measured zero

            args = cli.build_parser().parse_args([
                "screen-csv",
                "--csv", str(csv_p),
                "--features", str(EX_DIR / "pbmc3k_hg19_features.txt"),
                "--tissue", "Blood",
                "--db", str(DB_PATH),
                "--quiet",
            ])
            res = cli.cmd_screen_csv(args)

        c0 = res["clusters"][0]
        self.assertEqual(res["input_mode_resolved"], "filtered_de")
        self.assertEqual(res["n_assayed_features"], len(self.pbmc_features))
        # State 1: NOT_IN_DATASET_GENOME (JCHAIN & SDC1 in B_lineage panel are absent from hg19 PBMC 3k)
        self.assertIn("JCHAIN", c0["panel_details"]["B_lineage"]["not_in_genome_genes"])
        self.assertIn("SDC1", c0["panel_details"]["B_lineage"]["not_in_genome_genes"])
        # State 2: UNEXPORTED_IN_CSV_TABLE (CD79A present in features, omitted from filtered DE CSV)
        self.assertIn("CD79A", c0["panel_details"]["B_lineage"]["unexported_genes"])
        self.assertNotIn("CD79A", c0["panel_details"]["B_lineage"]["not_in_genome_genes"])
        # State 3: ABSENT / MEASURED_ZERO (MS4A1 explicitly pct_in=0 in CSV)
        self.assertIn("MS4A1", c0["panel_details"]["B_lineage"]["measured_absent_genes"])

    def test_seurat_and_scanpy_minimal_examples_reproduce_expected_alerts(self):
        expected = {
            "Clean_B_Cell": ("ROUTE_TO_STAGE2_SUBTYPING", False, False, False),
            "Clean_Naive_CD4T": ("ROUTE_TO_STAGE2_SUBTYPING", False, False, False),
            "Doublet_CD4T_B": ("GATE_ABSTAIN_CONFLICT_OR_DOUBLET", True, False, False),
            "Artifact_HighMT": ("GATE_ABSTAIN_NO_LINEAGE_OR_ARTIFACT", False, True, False),
        }
        for fname in ("seurat_findallmarkers_example.csv", "scanpy_rank_genes_groups_example.csv"):
            proc = subprocess.run(
                [
                    sys.executable,
                    str(TOOLS_DIR / "run_guardrail_standalone.py"),
                    "screen-csv",
                    "--csv", str(EX_DIR / fname),
                    "--features", str(EX_DIR / "pbmc3k_hg19_features.txt"),
                    "--tissue", "Blood",
                    "--db", str(DB_PATH),
                ],
                capture_output=True,
                text=True,
                check=True,
            )
            payload = json.loads(proc.stdout)
            self.assertEqual(payload["input_mode_resolved"], "filtered_de")
            by_cl = {c["cluster_id"]: c for c in payload["clusters"]}
            self.assertEqual(set(by_cl.keys()), set(expected.keys()))
            for cid, (act, dbl, nol, mt) in expected.items():
                r = by_cl[cid]
                self.assertEqual(r["recommended_action"], act, f"{fname}:{cid}")
                self.assertEqual(r["doublet_conflict_alert"], dbl, f"{fname}:{cid}")
                self.assertEqual(r["no_specific_lineage_alert"], nol, f"{fname}:{cid}")
                self.assertEqual(r["mt_stress_alert"], mt, f"{fname}:{cid}")
                # Verify only genuinely unmeasured hg19 panel genes (JCHAIN, SDC1, CCR3) are marked NOT_IN_DATASET_GENOME
                self.assertEqual(
                    r["gene_missingness_summary"]["not_in_dataset_genome_genes"],
                    ["CCR3", "JCHAIN", "SDC1"],
                )
                self.assertNotIn("CD79A", r["gene_missingness_summary"]["not_in_dataset_genome_genes"])

    def test_full_matrix_parity_with_frozen_bio_tools_all_91_cases(self):
        """Verify 100% alert parity with frozen bio_tools.py across all 3 organs (91 cases)."""
        old_db = bt.DB_PATH
        old_bj = bt.BLINDED_JSON
        bt.DB_PATH = str(DB_PATH)
        bt.BLINDED_JSON = str(REPO_ROOT / "benchmark_v2" / "benchmark_cases_blinded.json")
        try:
            key_path = REPO_ROOT / "benchmark_v2" / "benchmark_answer_key.csv"
            with open(key_path, "r", encoding="utf-8-sig") as fh:
                key_rows = list(csv.DictReader(fh))

            by_ds = {
                "pbmc3k": ("Blood", REPO_ROOT / "benchmark_v2" / "cohorts" / "pbmc3k"),
                "pancreas_baron": ("Pancreas", REPO_ROOT / "benchmark_v2" / "cohorts" / "pancreas_baron"),
                "liver_macparland": ("Liver", REPO_ROOT / "benchmark_v2" / "cohorts" / "liver_macparland"),
            }
            n_checked = 0
            for ds, (tissue, cdir) in by_ds.items():
                args = cli.build_parser().parse_args([
                    "screen-csv",
                    "--csv", str(cdir / "cluster_gene_stats_raw.csv"),
                    "--features", str(cdir / "dataset_genes.txt"),
                    "--input-mode", "full_matrix",
                    "--tissue", tissue,
                    "--db", str(DB_PATH),
                    "--quiet",
                ])
                res = cli.cmd_screen_csv(args)
                by_orig = {c["cluster_id"]: c for c in res["clusters"]}
                for row in key_rows:
                    if row["dataset"] != ds:
                        continue
                    cid = row["case_id"]
                    oid = row["original_id"]
                    ref = bt.cmd_screen_lineage(cid, tissue=tissue)
                    got = by_orig[oid]
                    self.assertEqual(got["doublet_conflict_alert"], ref["doublet_conflict_alert"], f"{cid}/{oid}")
                    self.assertEqual(got["no_specific_lineage_alert"], ref["no_specific_lineage_alert"], f"{cid}/{oid}")
                    self.assertEqual(got["mt_stress_alert"], ref["mt_stress_alert"], f"{cid}/{oid}")
                    self.assertEqual(got["strong_lineages_detected"], ref["strong_lineages_detected"], f"{cid}/{oid}")
                    n_checked += 1
            self.assertEqual(n_checked, 91)
        finally:
            bt.DB_PATH = old_db
            bt.BLINDED_JSON = old_bj


if __name__ == "__main__":
    unittest.main(verbosity=2)
