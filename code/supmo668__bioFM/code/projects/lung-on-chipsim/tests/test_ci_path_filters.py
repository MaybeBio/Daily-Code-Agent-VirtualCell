"""The CI path filters run the tests that read a file when that file alone changes (CONA-179, CONA-184).

agency.yaml: the chipsim suite's referee-key pin (test_referee_runner.py) reads it, and
perturb-seq-eval-tests.yml lists it ahead of the perturb-seq-eval pin that CONA-170 brings.
The workflows the chipsim suite reads: the sealed-dir guard's trust properties and this file's own
checks run only in chipsim-m1-inputs, so its filters must list those workflows too.
Dropping any of them would let a change land with no check run, silently, so these tests hold the
filters themselves.
"""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

WORKFLOWS = Path(__file__).resolve().parents[3] / ".github" / "workflows"
PINNED_WORKFLOWS = ("chipsim-m1-inputs.yml", "perturb-seq-eval-tests.yml")
# Workflows outside the project that the chipsim suite reads (test_referee_runner.py, this file).
WORKFLOWS_READ_BY_CHIPSIM = (
    ".github/workflows/sealed-dir-guard.yml",
    ".github/workflows/perturb-seq-eval-tests.yml",
)


def _paths(workflow: str, event: str) -> list[str]:
    wf = yaml.safe_load((WORKFLOWS / workflow).read_text())
    on = wf[True] if True in wf else wf["on"]  # YAML 1.1 reads a bare `on` key as True
    return on[event]["paths"]


@pytest.mark.parametrize("workflow", PINNED_WORKFLOWS)
@pytest.mark.parametrize("event", ("push", "pull_request"))
def test_agency_yaml_is_in_the_path_filter(workflow, event):
    assert "agency.yaml" in _paths(workflow, event), (
        f"{workflow}: agency.yaml missing from {event}.paths"
    )


@pytest.mark.parametrize("read", WORKFLOWS_READ_BY_CHIPSIM)
@pytest.mark.parametrize("event", ("push", "pull_request"))
def test_chipsim_filter_lists_the_workflows_its_suite_reads(read, event):
    assert read in _paths("chipsim-m1-inputs.yml", event), (
        f"chipsim-m1-inputs.yml: {read} missing from {event}.paths"
    )
