"""Regression tests for the errors found in the December 2026 review (one test per fix)."""
import json
import sys
import unittest
import urllib.error
import urllib.request
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import Thread

from texmap import TexMap, integration
from texmap.cli import main as cli_main
from texmap.config import _load_simple_yaml, load_config
from texmap.demo import build_atlas
from texmap.ingest import build_reference
from texmap.io import read_counts, read_metadata, read_table, write_table
from texmap.pipeline import StageError, integrate, run
from texmap.projection import UNASSIGNED


class _Demo(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls._tmp = TemporaryDirectory()
        cls.out = Path(cls._tmp.name) / "tex_atlas"
        build_atlas(cls.out)
        cls.config = load_config(cls.out / "config.yaml")
        cls.config.output.directory = Path(cls._tmp.name) / "run"
        cls.tm = TexMap.from_config(cls.config)
        cls.counts = read_counts(cls.out / "query_counts.csv")
        cls.expected = {c: m["expected_label"] for c, m in read_metadata(cls.out / "query_metadata.csv").items()}

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()


class PipelineUsesProjectionEngineTest(_Demo):
    def test_pipeline_labels_equal_in_process_labels(self):
        run(self.config)
        tables = self.config.output.directory / "tables"
        emb = read_table(tables / "integrated_embedding.csv")
        pipe = {r["cell"]: r["predicted_label"] for r in emb if r["source"] == "query"}
        inproc = {c["cell"]: c["predicted_label"] for c in self.tm.project(self.counts)["cells"]}
        self.assertEqual(pipe, inproc)
        correct = sum(1 for c in pipe if pipe[c] == self.expected[c])
        self.assertGreaterEqual(correct, 14)     # was 6/17 when the pipeline used its own nearest-point rule
        self.assertGreater(len(set(pipe.values())), 1)

    def test_bulk_and_scatac_are_projected_onto_the_reference(self):
        run(self.config)
        tables = self.config.output.directory / "tables"
        ref_cells = set(self.tm.atlas.cells)
        for name in ("bulk_rna_projection.csv", "scatac_projection.csv"):
            rows = read_table(tables / name)
            self.assertTrue(rows, name)
            self.assertTrue(all(r["matched_reference_cell"] in ref_cells for r in rows), name)
        bulk = {r["cell"]: r["predicted_label"] for r in read_table(tables / "bulk_rna_projection.csv")}
        self.assertEqual(bulk["bulk_chronic"], "Tex-terminal")
        self.assertEqual(bulk["bulk_acute"], "Effector")
        self.assertGreater(len(set(bulk.values())), 1)

    def test_stage_out_of_order_gives_a_message(self):
        cfg = load_config(self.out / "config.yaml")
        with TemporaryDirectory() as tmp:
            cfg.output.directory = Path(tmp) / "fresh"
            with self.assertRaises(StageError) as ctx:
                integrate(cfg)
            self.assertIn("texmap analyze", str(ctx.exception))


class ReferenceScalingTest(_Demo):
    def test_result_does_not_depend_on_other_uploaded_cells(self):
        full = {c["cell"]: c for c in self.tm.project(self.counts)["cells"]}
        terminal = [c for c in self.counts if self.expected[c] == "Tex-terminal"]
        alone = self.tm.project({c: self.counts[c] for c in terminal})
        self.assertEqual(alone["scaling"], "reference")
        for cell in alone["cells"]:
            ref = full[cell["cell"]]
            self.assertEqual(cell["predicted_label"], ref["predicted_label"])
            self.assertEqual(cell["Exhaustion"], ref["Exhaustion"])
        one = self.tm.project({terminal[0]: self.counts[terminal[0]]})["cells"][0]
        self.assertEqual(one["predicted_label"], "Tex-terminal")

    def test_reference_reprojected_onto_itself_keeps_its_axes(self):
        scaling = json.loads((self.out / "reference_scaling.json").read_text())
        self.assertIn("TOX", scaling["genes"])
        self.assertEqual(set(scaling["axes"]), set(self.tm.atlas.axes[self.tm.atlas.cells[0]]))

    def test_uninformative_queries_are_unassigned(self):
        no_markers = self.tm.project({"c1": {"ACTB": 5.0, "GAPDH": 3.0}, "c2": {"ACTB": 1.0, "GAPDH": 9.0}})
        self.assertTrue(no_markers["warnings"])
        self.assertTrue(all(c["predicted_label"] == UNASSIGNED and c["projection_confidence"] == 0.0
                            for c in no_markers["cells"]))
        zero = self.tm.project({"z": {"TOX": 0.0, "PDCD1": 0.0}})
        self.assertEqual(zero["cells"][0]["predicted_label"], UNASSIGNED)

    def test_query_scaling_of_few_cells_warns(self):
        few = {c: self.counts[c] for c in list(self.counts)[:3]}
        res = self.tm.project(few, scaling="query")
        self.assertEqual(res["scaling"], "query")
        self.assertTrue(any("not informative" in w for w in res["warnings"]))

    def test_negative_input_is_rejected(self):
        with self.assertRaises(ValueError):
            self.tm.project({"c": {"TOX": -1.0, "PDCD1": 2.0}})


class MethodRegistryTest(_Demo):
    def test_result_names_the_engine_that_ran(self):
        res = integration.run("project_query", "scVI", self.counts, self.tm.atlas)
        self.assertEqual(res["method_used"], "texmap_axis")
        self.assertEqual(res["method_requested"], "scVI")
        self.assertIn("not implemented", res["note"])
        self.assertIn(res["note"], res["warnings"])
        default = integration.run("project_query", integration.DEFAULT_METHOD, self.counts, self.tm.atlas)
        self.assertTrue(default["implemented"])

    def test_unknown_method_and_mode_are_errors(self):
        with self.assertRaises(ValueError):
            integration.run("project_query", "not_a_method", self.counts, self.tm.atlas)
        with self.assertRaises(ValueError):
            integration.run("bogus_mode", "texmap_axis", self.counts, self.tm.atlas)


class ConfigAndInputTest(_Demo):
    def test_fallback_yaml_parser_strips_comments(self):
        parsed = _load_simple_yaml('a:\n  p: x.csv   # trailing comment\n  q: "quoted: # kept"\n  n: 5 # five\n')
        self.assertEqual(parsed, {"a": {"p": "x.csv", "q": "quoted: # kept", "n": 5}})

    def test_gene_column_reads_genes_as_rows(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "t.csv"
            genes = sorted(next(iter(self.counts.values())))
            write_table(path, [{"gene": g, **{c: self.counts[c][g] for c in self.counts}} for g in genes],
                        index_name="gene")
            self.assertEqual(read_counts(path, "csv", "gene"), self.counts)
            with self.assertRaises(ValueError):
                read_counts(path, "csv", "no_such_column")

    def test_unused_analysis_keys_warn_and_are_ignored(self):
        with TemporaryDirectory() as tmp:
            cfg = Path(tmp) / "c.yaml"
            cfg.write_text(f"input:\n  counts: {self.out / 'query_counts.csv'}\nanalysis:\n  n_pcs: 30\n  n_neighbors: 5\n")
            with self.assertWarns(UserWarning):
                loaded = load_config(cfg)
            self.assertEqual(loaded.analysis.n_neighbors, 5)


class BuildReferenceTest(_Demo):
    def test_generated_config_serves_and_pipeline_explains_itself(self):
        with TemporaryDirectory() as tmp:
            ref = Path(tmp) / "ref"
            cfg_path = build_reference(str(self.out / "query_counts.csv"), ref,
                                       metadata_path=str(self.out / "query_metadata.csv"),
                                       label_column="expected_label")
            self.assertTrue((ref / "reference_scaling.json").exists())
            # the same file parses identically with and without pyyaml (no inline comment trap)
            text = cfg_path.read_text()
            cfg = load_config(cfg_path)
            self.assertIsNone(cfg.input.counts)
            self.assertEqual(_load_simple_yaml(text)["reference"]["embedding"], "reference_embedding.csv")
            self.assertTrue(TexMap.from_config(cfg).atlas.has_axes)
            with self.assertRaises(StageError):
                run(cfg)
            self.assertEqual(cli_main(["run", "--config", str(cfg_path)]), 2)

    def test_missing_label_column_stops_the_build(self):
        with TemporaryDirectory() as tmp:
            with self.assertRaises(SystemExit) as ctx:
                build_reference(str(self.out / "query_counts.csv"), Path(tmp) / "ref",
                                metadata_path=str(self.out / "query_metadata.csv"), label_column="nope")
            self.assertIn("nope", str(ctx.exception))
            # without an explicit column the derived tex_state is used, as documented
            cfg = build_reference(str(self.out / "query_counts.csv"), Path(tmp) / "ref2")
            rows = read_table(Path(tmp) / "ref2" / "reference_metadata.csv")
            self.assertTrue(all(r["cell_type"] == r["tex_state"] for r in rows))
            self.assertTrue(cfg.exists())

    def test_h5ad_labels_and_umap_are_used(self):
        try:
            import anndata as ad
            import numpy as np
            import pandas as pd
        except ImportError:
            self.skipTest("anndata not installed")
        cells = list(self.counts)
        genes = sorted(self.counts[cells[0]])
        X = np.array([[self.counts[c][g] for g in genes] for c in cells])
        obs = pd.DataFrame({"cell_type": ["OBS_" + self.expected[c] for c in cells]}, index=cells)
        a = ad.AnnData(X, obs=obs, var=pd.DataFrame(index=genes))
        a.obsm["X_umap"] = np.arange(len(cells) * 2, dtype=float).reshape(len(cells), 2) * 10
        with TemporaryDirectory() as tmp:
            a.write_h5ad(Path(tmp) / "q.h5ad")
            cfg = build_reference(str(Path(tmp) / "q.h5ad"), Path(tmp) / "ref", label_column="cell_type")
            meta = read_table(Path(tmp) / "ref" / "reference_metadata.csv")
            self.assertTrue(all(r["cell_type"].startswith("OBS_") for r in meta))
            emb = read_table(Path(tmp) / "ref" / "reference_embedding.csv")
            self.assertEqual(float(emb[1]["UMAP1"]), 20.0)
            self.assertEqual(load_config(cfg).reference.layout, "user_embedding")

    def test_cli_reports_missing_files_without_traceback(self):
        self.assertEqual(cli_main(["run", "--config", "/no/such/config.yaml"]), 2)
        self.assertEqual(cli_main(["build-reference", "--counts", "/no/such.csv", "--out", "/tmp/unused_texmap"]), 2)


class ServerValidationTest(_Demo):
    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        from texmap.server import make_server
        cls.httpd, cls.state = make_server(cls.config, "127.0.0.1", 0)
        cls.base = f"http://127.0.0.1:{cls.httpd.server_address[1]}"
        cls.thread = Thread(target=cls.httpd.serve_forever, daemon=True)
        cls.thread.start()

    @classmethod
    def tearDownClass(cls):
        cls.httpd.shutdown()
        cls.httpd.server_close()
        super().tearDownClass()

    def _post(self, headers, body=None):
        body = body if body is not None else (self.out / "query_counts.csv").read_text()
        req = urllib.request.Request(self.base + "/api/project", data=body.encode(), method="POST",
                                     headers={"Content-Type": "text/csv", **headers})
        try:
            with urllib.request.urlopen(req, timeout=30) as r:
                return r.status, json.loads(r.read())
        except urllib.error.HTTPError as e:
            return e.code, json.loads(e.read())

    def test_default_method_is_the_implemented_engine(self):
        status, data = self._post({})
        self.assertEqual((status, data["method_used"], data["implemented"]), (200, "texmap_axis", True))

    def test_invalid_mode_and_method_return_400(self):
        self.assertEqual(self._post({"X-Mode": "bogus_mode"})[0], 400)
        self.assertEqual(self._post({"X-Method": "not_a_method"})[0], 400)

    def test_genes_as_rows_upload(self):
        genes = sorted(next(iter(self.counts.values())))
        cells = list(self.counts)
        text = "gene," + ",".join(cells) + "\n" + "\n".join(
            g + "," + ",".join(str(self.counts[c][g]) for c in cells) for g in genes) + "\n"
        status, data = self._post({}, text)
        self.assertEqual(status, 400)
        self.assertIn("genes as rows", data["error"])
        status, data = self._post({"X-Orientation": "genes_as_rows"}, text)
        self.assertEqual((status, data["n_cells"]), (200, len(cells)))

    def test_unknown_clinical_predictor_returns_400(self):
        with self.assertRaises(urllib.error.HTTPError) as ctx:
            urllib.request.urlopen(self.base + "/api/clinical?predictor=Nope", timeout=30)
        self.assertEqual(ctx.exception.code, 400)

    def test_texbench_marks_the_demo_as_synthetic(self):
        with urllib.request.urlopen(self.base + "/api/texbench", timeout=60) as r:
            bench = json.loads(r.read())
        self.assertTrue(bench["synthetic"])
        self.assertTrue(all(m["implemented"] == (m["key"] == "texmap_axis") for m in bench["methods"]))


class VersionTest(unittest.TestCase):
    def test_one_version_everywhere(self):
        import texmap
        root = Path(__file__).resolve().parents[1]
        self.assertIn('attr = "texmap._version.__version__"', (root / "pyproject.toml").read_text())
        self.assertIn(f"## v{texmap.__version__}", (root / "CHANGELOG.md").read_text())


class OfflineCatalogTest(unittest.TestCase):
    def test_fallback_entries_are_flagged_examples(self):
        from texmap import cellxgene
        res = cellxgene.search_datasets("cd8 exhaustion", timeout=0.001)
        if res["source"].startswith("live (CELLxGENE"):
            self.skipTest("live search answered")
        self.assertIn("unverified", res["source"])
        self.assertTrue(all(r["example"] and not r["verified"] and r["cell_count"] is None for r in res["results"]))


if __name__ == "__main__":
    unittest.main()
