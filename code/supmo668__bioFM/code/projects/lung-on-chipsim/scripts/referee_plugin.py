"""pytest plugin that reports the sealed suite in the referee's RESULT dialect.

Loaded only by ``sealed_suite_results.sh``, which stages this file from the sealed branch under a
per-run module name (HACA-498). It appends, to the file named by ``REFEREE_RESULTS_FILE``:

- ``PLAN <n>`` once, after collection, where ``<n>`` is the number of collected test items;
- exactly one ``RESULT pass|fail|skip <category>`` per item that ran, at session end.

The category is the first argument of the item's ``v2r_category`` marker. An item without
one reports under ``uncategorised``, so the register halts on an absent category instead of
silently filing the result somewhere else.

A collection error is NOT turned into a result: the plan then counts fewer items than the
suite holds, or the run emits ``RESULT fail collection`` with no plan slot for it, and the
referee refuses the report as unaccounted. A gate that could not collect its test must halt,
never read as a test that ran and failed.

No assertion text, traceback or test name is written; the referee contract allows the
implementer to see per-category totals only.

The lines go to a private file, not stdout: the runner discards pytest's stdout, so a ``RESULT``
line printed by a conftest, a plugin or the code under test never reaches the referee. Without
``REFEREE_RESULTS_FILE`` nothing is written, and the referee refuses the empty report.
"""

from __future__ import annotations

import os
import re

import pytest

UNCATEGORISED = "uncategorised"
_SAFE = re.compile(r"[^A-Za-z0-9_./-]")

_outcomes: dict[str, str] = {}
_categories: dict[str, str] = {}


def _category(item: pytest.Item) -> str:
    marker = item.get_closest_marker("v2r_category")
    if marker is None or not marker.args:
        return UNCATEGORISED
    # A category is untrusted text; keep it to one whitespace-free token.
    return _SAFE.sub("_", str(marker.args[0])) or UNCATEGORISED


def _emit(line: str) -> None:
    path = os.environ.get("REFEREE_RESULTS_FILE")
    if not path:
        return
    with open(path, "a", encoding="utf-8") as fh:
        fh.write(f"{line}\n")


def pytest_configure(config: pytest.Config) -> None:
    config.addinivalue_line("markers", "v2r_category(name): the register category of a sealed test")


@pytest.hookimpl(trylast=True)
def pytest_collection_finish(session: pytest.Session) -> None:
    for item in session.items:
        _categories[item.nodeid] = _category(item)
    _emit(f"PLAN {len(session.items)}")


def pytest_collectreport(report: pytest.CollectReport) -> None:
    if report.failed:
        _emit("RESULT fail collection")


def pytest_runtest_logreport(report: pytest.TestReport) -> None:
    nodeid = report.nodeid
    previous = _outcomes.get(nodeid, "pass")
    if report.failed:
        current = "fail"
    elif report.skipped:
        # A skip in setup or call is a skip; an xfail is reported as skipped by pytest and is
        # not evidence the code works, so it lands in the same bucket.
        current = "skip"
    else:
        current = "pass"
    rank = {"pass": 0, "skip": 1, "fail": 2}
    _outcomes[nodeid] = current if rank[current] > rank[previous] else previous


@pytest.hookimpl(trylast=True)
def pytest_sessionfinish(session: pytest.Session) -> None:
    # Emitted once, at the end, from the outcomes pytest itself reported. An item collected but
    # never reported (an interrupted run) emits nothing and is counted as unaccounted.
    for nodeid, category in _categories.items():
        if nodeid in _outcomes:
            _emit(f"RESULT {_outcomes[nodeid]} {category}")
