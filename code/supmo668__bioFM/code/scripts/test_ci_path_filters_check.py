"""Tests for scripts/ci_path_filters_check.py: it must be able to fail before it is trusted.

Run: python scripts/test_ci_path_filters_check.py
"""

from __future__ import annotations

import contextlib
import io
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ci_path_filters_check as check

WORKFLOW = """
name: demo
on:
  push:
    branches: [main]
    paths: ["airdlc/context/**/approvals.md", "agency.yaml"]
  pull_request:
    paths:
      - "workstreams/demo/**"
      - "!docs/**"
  workflow_dispatch:
jobs: {}
"""
TRACKED = ["airdlc/context/demo/approvals.md", "agency.yaml", "docs/a.md"]


class FilterTest(unittest.TestCase):
    def test_glob_semantics(self):
        cases = [
            ("agency.yaml", "agency.yaml", True),
            ("agency.yaml", "agencyXyaml", False),
            ("a/**", "a/b/c.md", True),
            ("a/**", "ab/c.md", False),
            ("a/*.md", "a/b.md", True),
            ("a/*.md", "a/b/c.md", False),
            ("a/**/x.md", "a/x.md", True),
            ("a/**/x.md", "a/b/c/x.md", True),
            ("**/x.toml", "x.toml", True),
            ("**/x.toml", "p/q/x.toml", True),
            ("**/paper/**.tex", "p/paper/s/a.tex", True),
            ("**/paper/**.tex", "p/paper/a.bib", False),
            ("*.jsx?", "page.js", True),
            ("[ab].md", "a.md", True),
            ("[ab].md", "c.md", False),
            ("a+.md", "aaa.md", True),
            ("a+.md", "b.md", False),
            (r"a\*.md", "a*.md", True),
            (r"a\*.md", "ab.md", False),
            ("a[b.md", "a[b.md", True),
        ]
        for pattern, path, expected in cases:
            with self.subTest(pattern=pattern, path=path):
                found = check.filter_regex(pattern).fullmatch(path) is not None
                self.assertEqual(found, expected)

    def test_a_filter_on_a_moved_folder_is_reported(self):
        dead, count = check.dead_filters({"demo.yml": WORKFLOW}, TRACKED)
        self.assertEqual(count, 4)
        self.assertEqual(
            dead,
            [
                "demo.yml: pull_request.paths: 'workstreams/demo/**' matches no tracked file"
            ],
        )

    def test_every_filter_live(self):
        tracked = [*TRACKED, "workstreams/demo/PVR.md"]
        self.assertEqual(check.dead_filters({"demo.yml": WORKFLOW}, tracked), ([], 4))

    def test_a_filter_must_match_the_whole_path(self):
        """A folder moved under another one, or a longer file name, does not keep a filter alive."""
        text = 'on:\n  push:\n    paths: ["workstreams/demo/**", "agency.yaml"]\n'
        tracked = ["archive/workstreams/demo/x.md", "agency.yaml.bak"]
        dead, count = check.dead_filters({"x.yml": text}, tracked)
        self.assertEqual((len(dead), count), (2, 2))

    def test_paths_ignore_and_a_quoted_on_key_are_read(self):
        text = '"on":\n  push:\n    paths-ignore: ["gone/**"]\n'
        self.assertEqual(
            check.dead_filters({"x.yml": text}, TRACKED),
            (["x.yml: push.paths-ignore: 'gone/**' matches no tracked file"], 1),
        )

    def test_only_a_listed_filter_may_match_nothing(self):
        """The sealed folder of organ-chip-sim is never on main; its neighbours are not excused."""
        listed = "tests/sealed/organ-chip-sim/**"
        self.assertEqual(list(check.ABSENT_BY_DESIGN), [listed])
        text = f'on:\n  push:\n    paths: ["{listed}", "tests/sealed/other/**"]\n'
        self.assertEqual(
            check.dead_filters({"x.yml": text}, TRACKED),
            (["x.yml: push.paths: 'tests/sealed/other/**' matches no tracked file"], 2),
        )

    def test_a_workflow_without_filters_counts_nothing(self):
        for text in ("on: push\n", "on: [push]\n", "on:\n  push:\n", ""):
            self.assertEqual(check.dead_filters({"x.yml": text}, TRACKED), ([], 0))


class MainTest(unittest.TestCase):
    """The exit code is what fails the workflow, so it is tested on a real repository."""

    def run_main(self, workflows: dict[str, str]) -> tuple[int, str]:
        with tempfile.TemporaryDirectory() as tmp, contextlib.chdir(tmp):
            files = {"agency.yaml": "", "docs/a.md": ""}
            files |= {f".github/workflows/{n}": t for n, t in workflows.items()}
            for name, text in files.items():
                Path(name).parent.mkdir(parents=True, exist_ok=True)
                Path(name).write_text(text, encoding="utf-8")
            subprocess.run(["git", "init", "-q"], check=True)
            subprocess.run(["git", "add", "-A"], check=True)
            out = io.StringIO()
            with contextlib.redirect_stdout(out):
                code = check.main()
            return code, out.getvalue()

    def test_live_filters_exit_0(self):
        code, out = self.run_main({"a.yml": "on: {push: {paths: [agency.yaml]}}\n"})
        self.assertEqual(code, 0, out)
        self.assertIn("1 path filters in 1 workflows", out)

    def test_a_dead_filter_exits_1_in_either_file_suffix(self):
        for name in ("a.yml", "a.yaml"):
            with self.subTest(name=name):
                text = "on: {push: {paths: [agency.yaml, 'gone/**']}}\n"
                code, out = self.run_main({name: text})
                self.assertEqual(code, 1, out)
                self.assertIn(f"{name}: push.paths: 'gone/**'", out)
                self.assertIn("1 of 2 path filters match no tracked file", out)

    def test_nothing_to_check_exits_1(self):
        for workflows in ({}, {"a.yml": "on: push\n"}):
            with self.subTest(workflows=workflows):
                code, out = self.run_main(workflows)
                self.assertEqual(code, 1, out)
                self.assertIn("nothing was checked", out)


if __name__ == "__main__":
    unittest.main()
