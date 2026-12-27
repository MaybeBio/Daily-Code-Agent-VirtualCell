"""Offline checks for the catalogue reader and its source annotations."""
from copy import deepcopy
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from build_html import ACCESS, access_group, counts, read_json, reader_data, script_json  # noqa: E402


class Document(HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids = []
        self.hrefs = []
        self.data = []
        self.collect = False

    def handle_starttag(self, tag, attrs):
        values = dict(attrs)
        if "id" in values:
            self.ids.append(values["id"])
        if tag == "a":
            self.hrefs.append(values["href"])
        if tag == "script" and values.get("id") == "catalogue-data":
            self.collect = values.get("type") == "application/json"

    def handle_data(self, value):
        if self.collect:
            self.data.append(value)

    def handle_endtag(self, tag):
        if tag == "script":
            self.collect = False


class TestReader(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = read_json(ROOT / "models_final.json")
        cls.register = read_json(ROOT / "records_under_review.json")
        cls.links = read_json(ROOT / "reader_links.json")
        cls.body = (ROOT / "docs/index.html").read_text(encoding="utf-8")
        cls.doc = Document()
        cls.doc.feed(cls.body)
        cls.doc.close()

    def test_published_data_is_canonical(self):
        for name in ("models_final.json", "records_under_review.json", "records_under_review.schema.json",
                     "UNDER_REVIEW.md", "schema.json", "llms.txt", "metadata.jsonld"):
            self.assertEqual((ROOT / name).read_bytes(), (ROOT / "docs" / name).read_bytes(), name)
        self.assertEqual((ROOT / "biological_foundation_models_wiki.html").read_bytes(),
                         (ROOT / "docs/index.html").read_bytes())

    def test_embedded_data_includes_every_record_and_annotation(self):
        data = json.loads("".join(self.doc.data))
        self.assertEqual(data, reader_data(self.rows, self.register, self.links))
        self.assertEqual(data["rows"], self.rows)
        self.assertEqual(set(data["groups"]), {r["id"] for r in self.rows})
        self.assertTrue(set(data["groups"].values()) <= ACCESS.keys())
        self.assertNotRegex(self.body, r"__[A-Z][A-Z0-9_]*__")

    def test_supporting_files_work_in_both_locations(self):
        self.assertEqual(len(set(self.doc.ids)), len(self.doc.ids))
        for href in self.doc.hrefs:
            if href.startswith("#"):
                self.assertIn(href[1:], self.doc.ids)
            elif not href.startswith("https://"):
                for parent in (ROOT, ROOT / "docs"):
                    self.assertTrue((parent / href).is_file(), href)
        for folder in (ROOT, ROOT / "docs"):
            self.assertTrue((folder / "assets/fonts/SourceSans3-Variable.ttf").is_file())

    def test_local_script_and_json_safety(self):
        value = {"text": "</script> & <b> __READER_DATA__ \u2028 〈Example〉"}
        embedded = script_json(value)
        self.assertNotIn("<", embedded)
        self.assertEqual(json.loads(embedded), value)
        script = (ROOT / "index_reader.js").read_text(encoding="utf-8")
        self.assertIsNone(re.search(r"\b(?:fetch|XMLHttpRequest|sendBeacon|localStorage|sessionStorage)\b", script))

    def test_counts_use_only_published_rows(self):
        data = reader_data(self.rows, self.register, self.links)
        totals = counts(self.rows, data)
        self.assertEqual(totals["MODELS"] + totals["PLATFORMS"] + totals["BENCHMARKS"], len(self.rows))
        self.assertEqual(totals["HELD"], len(self.register["entries"]))
        self.assertEqual(totals["LIMITED"], sum(r["audit_state"] == "verified_with_limits" for r in self.rows))
        both = [r for r in self.rows if data["groups"][r["id"]] == "both"]
        self.assertEqual(totals["BOTH"], len(both))
        self.assertEqual(totals["RESTRICTED"], sum(r["noncommercial"] for r in both))
        for r in both:
            self.assertNotIn(r["modality"], ("benchmark", "platform"))
            self.assertIn(r["status"].split(";")[0].strip().lower(), ("public code + weights", "open code + weights"))

    def test_held_lookup_is_only_a_disposition(self):
        data = json.loads("".join(self.doc.data))
        active = {r["id"] for r in data["rows"]}
        index = {x["id"]: x for x in data["held"]}
        self.assertFalse(active & index.keys())
        self.assertEqual(len(index), self.register["record_count"])
        for entry in self.register["entries"]:
            record = entry["record"]
            hint = index[record["id"]]
            self.assertEqual(set(hint), {"id", "name", "aliases", "since", "reason"})
            self.assertEqual(hint["name"], record["name"])
            self.assertEqual(hint["aliases"], record.get("aliases", []))
            self.assertEqual(hint["since"], entry["review"]["hold_since"])

    def test_code_and_weights_is_a_narrow_statement(self):
        for text in ("Open code + weights", "  Public  code + weights ",
                     "Open code + weights; non-commercial terms apply to at least one artifact or access route"):
            self.assertEqual(access_group({"modality": "singlecell", "status": text}), "both")
        for text in ("Public code", "No weights", "Weights not released", "Model hub",
                     "Open code + weights for one version only", "No open code + weights",
                     "Open code + weights (gated)", "Open code, gated weights", "Weights by request",
                     "Open code + non-commercial weights", "Code repository only", "Empty model hub",
                     "Open code + weights; licence unclear"):
            self.assertNotEqual(access_group({"modality": "singlecell", "status": text}), "both", text)
        for group in ("benchmark", "platform"):
            self.assertNotEqual(access_group({"modality": group, "status": "Open code + weights"}), "both")

    def test_reader_labels_depend_on_wording(self):
        cases = {
            "Open weights, ungated": "terms",
            "Code only; gated=false": "terms",
            "Open code; weights not gated": "terms",
            "Open code, gated weights": "gated",
            "Model hub; terms differ by version": "hub",
            "Web/API only": "web",
            "Commercial web/API access only": "web",
            "Paper/preprint only": "paper",
            "Paper only; code expected": "paper",
            "No public web server": "terms",
            "Public code + weights (Apache-2.0), ungated": "terms",
        }
        for text, expected in cases.items():
            row = {"modality": "spatial", "status": text, "noncommercial": False,
                   "code_links": [{"label": "Hub", "url": "https://example.org"}]}
            self.assertEqual(access_group(row), expected, text)

    def test_stale_tasks_and_duplicate_examples_fail(self):
        for problem in ("bfm-wrong", self.register["entries"][0]["record"]["id"], None):
            links = deepcopy(self.links)
            task = links["tasks"][0]
            task["ids"].append(problem or task["ids"][0])
            with self.assertRaises(ValueError):
                reader_data(self.rows, self.register, links)

    def test_held_status_and_reserved_ids_are_checked(self):
        for problem in ("policy", "count", "overlap", "label"):
            register = deepcopy(self.register)
            if problem == "policy":
                register["policy"]["displayed_in_index"] = True
            elif problem == "count":
                register["record_count"] += 1
            elif problem == "overlap":
                register["entries"][0]["record"]["id"] = self.rows[0]["id"]
            else:
                register["entries"][0]["record"]["audit_state"] = "verified"
            with self.assertRaises(ValueError):
                reader_data(self.rows, register, self.links)

    def test_edition_hints_cannot_shadow_another_name(self):
        for change in ({"current_terms": [self.rows[0]["name"]]}, {"pending": self.rows[0]["id"]},
                       {"current": "bfm-unknown-record"}):
            links = deepcopy(self.links)
            links["review_pairs"][0].update(change)
            with self.assertRaises(ValueError):
                reader_data(self.rows, self.register, links)

    def test_unknown_or_unsafe_resources_fail(self):
        for field in ("paper_links", "code_links", "sources"):
            row = deepcopy(self.rows[0])
            bad = "javascript:alert(1)"
            row[field].append(bad if field == "sources" else {"url": bad, "label": "Bad link"})
            with self.assertRaises(ValueError):
                reader_data([row, *self.rows[1:]], self.register, self.links)
        for key in ("routes", "source_notes"):
            links = deepcopy(self.links)
            links[key]["bfm-unknown-record"] = []
            with self.assertRaises(ValueError):
                reader_data(self.rows, self.register, links)

    def test_benchmark_routes_require_a_source_and_a_valid_anchor(self):
        for override in ({"source": "https://example.org"}, {"label": ""},
                         {"url": "https://michalie.github.io.evil.invalid/life-science-benchmarks/index.html#item-x"},
                         {"url": "https://michalie.github.io/life-science-benchmarks/index.html#wrong"},
                         {"url": "https://michalie.github.io/life-science-benchmarks/index.html?q=x#item-x"}):
            links = deepcopy(self.links)
            route = next(r for items in links["routes"].values() for r in items if r["kind"] == "benchmark")
            route.update(override)
            with self.assertRaises(ValueError):
                reader_data(self.rows, self.register, links)

    def test_citation_notes_require_a_current_dated_source(self):
        for override in ({"source": "https://example.org"}, {"checked": "1999-01-01"},
                         {"text": " "}, {"unavailable": "false"}):
            links = deepcopy(self.links)
            key = next(iter(links["source_notes"]))
            links["source_notes"][key][0].update(override)
            with self.assertRaises(ValueError):
                reader_data(self.rows, self.register, links)


if __name__ == "__main__":
    unittest.main()
