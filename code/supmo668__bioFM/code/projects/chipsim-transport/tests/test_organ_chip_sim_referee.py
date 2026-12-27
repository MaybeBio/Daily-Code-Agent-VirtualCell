"""The organ-chip-sim referee line and its CI workflow are pinned (CONA-292, AIR-4491).

A diff to a `tests.referee_command_*` key is a change to the referee, so the whole line is pinned: a
diff fails here until REVIEWED_STEPS changes in the same reviewed change. It must also stay the
chipsim-transport line with a different sealed branch, suite path and temp-dir name, because the two
test the same module and must build the same environment.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[3]
WORKFLOW = ".github/workflows/organ-chip-sim-sealed.yml"
SUITE_JOB = "organ-chip-sim-sealed-suite"
SUITE_STEP = "tests.referee_command_organ-chip-sim"

REVIEWED_STEPS = [
    "export GIT_NO_REPLACE_OBJECTS=1",
    "unset REFEREE_PYTHON",
    (
        'for v in $(env | sed -n -E "s/^((UV_|PYTHON|PYTEST_)[A-Za-z0-9_]*)=.*/\\1/p"); '
        'do unset "$v"; done'
    ),
    "export PYTHONSAFEPATH=1",
    'rd="$(mktemp -d "${TMPDIR:?}/referee-organ-chip-sim.XXXXXXXX")"',
    "trap 'rm -rf \"$rd\"' EXIT",
    'export UV_CACHE_DIR="$rd/cache" UV_PYTHON_INSTALL_DIR="$rd/python"',
    (
        "uv venv -q --no-config --no-project --managed-python --python 3.12 "
        '"$rd/venv" >/dev/null 2>&1'
    ),
    (
        'uv pip install -q --no-config --python "$rd/venv/bin/python" pytest==9.0.3 '
        '"setuptools<81" "numpy<2" "rdkit<2024.3.1" pandas scikit-learn PyTDC==0.4.17 '
        ">/dev/null 2>&1"
    ),
    'REFEREE_PYTHON="$rd/venv/bin/python"',
    "export REFEREE_PYTHON",
    "git fetch -q origin refs/heads/test/organ-chip-sim-sealed",
    (
        "git show FETCH_HEAD:tests/sealed/organ-chip-sim/_referee/sealed_suite_results.sh"
        " | sh -s -- FETCH_HEAD"
    ),
]
REVIEWED_COMMAND = " && ".join(REVIEWED_STEPS)


def _tests_config() -> dict:
    return yaml.safe_load((ROOT / "agency.yaml").read_text())["tests"]


def _workflow() -> dict:
    return yaml.safe_load((ROOT / WORKFLOW).read_text())


def test_the_configured_line_is_the_reviewed_one():
    assert _tests_config()["referee_command_organ-chip-sim"] == REVIEWED_COMMAND


def test_the_line_is_the_module_line_on_its_own_sealed_suite():
    tests = _tests_config()
    assert tests["referee_command_organ-chip-sim"] == (
        tests["referee_command_chipsim-transport"]
        .replace("referee-chipsim-transport.", "referee-organ-chip-sim.")
        .replace("chipsim-transport-poc", "organ-chip-sim")
    )


@pytest.mark.parametrize("event", ("push", "pull_request"))
def test_ci_runs_the_suite_when_the_module_or_the_wiring_changes(event):
    workflow = _workflow()
    on = workflow[True] if True in workflow else workflow["on"]  # YAML 1.1 reads `on` as True
    assert {
        "projects/chipsim-transport/**",
        "tests/sealed/organ-chip-sim/**",
        "agency.yaml",
        WORKFLOW,
    } <= set(on[event]["paths"])


def test_no_code_from_the_checkout_runs_before_the_suite():
    """A step that ran the PR's code first could replace uv or git's config and forge the result."""
    *before, suite = _workflow()["jobs"][SUITE_JOB]["steps"]
    assert suite["name"] == SUITE_STEP
    assert [s.get("uses", "").split("@")[0] for s in before] == [
        "actions/checkout",
        "astral-sh/setup-uv",
    ]


# ── The suite step, run ───────────────────────────────────────────────────────────────────────────

ENV_FILE = "projects/chipsim-transport/chipsim_transport/env/outcome.py"
ENSEMBLE = "projects/chipsim-transport/chipsim_transport/surrogate/ensemble.py"
ENGINE_FILE = "projects/chipsim-transport/chipsim_transport/surrogate/model.py"

PASSING = "PLAN 2\nRESULT pass a/x\nRESULT pass a/y\n"
FAILING = "PLAN 2\nRESULT pass a/x\nRESULT fail a/y\n"


class Checkout:
    """A repository as the job checks it out. The step's own script runs in it, with a stub uv that is
    only an interpreter and a referee line that prints the output a test gives it."""

    def __init__(self, tmp: Path):
        self.repo, self.temp, self.bin = tmp / "repo", tmp / "runner-temp", tmp / "bin"
        # Built from nothing: the caller's tokens, BASH_ENV, GIT_* and (in CI) GITHUB_* values stay out.
        self.env = {
            "PATH": f"{self.bin}:{os.defpath}",
            "HOME": str(self.temp),
            "RUNNER_TEMP": str(self.temp),
            "TMPDIR": str(self.temp),
            "GITHUB_STEP_SUMMARY": str(self.temp / "summary.md"),
            "GIT_CONFIG_GLOBAL": os.devnull,
            "GIT_CONFIG_NOSYSTEM": "1",
        }

    def create(self) -> None:
        for d in (self.repo, self.temp, self.bin):
            d.mkdir(parents=True)
        uv = self.bin / "uv"
        uv.write_text(
            '#!/bin/sh\nwhile [ "$1" != python ]; do shift; done; shift\n'
            f'exec "{sys.executable}" "$@"\n'
        )
        uv.chmod(0o755)
        self.git("init", "-q", "-b", "main")
        self.git("remote", "add", "origin", ".")
        config = {
            "referee_command_organ-chip-sim": 'cat "$RUNNER_TEMP/canned"',
            "referee_command_chipsim-transport": "echo PLAN 1; echo RESULT pass other/suite",
        }
        (self.repo / "agency.yaml").write_text(yaml.safe_dump({"tests": config}))
        self.commit()

    def git(self, *args: str) -> None:
        identity = ("-c", "user.name=t", "-c", "user.email=t@example.invalid")
        subprocess.run(["git", *identity, *args], cwd=self.repo, env=self.env, check=True)

    def commit(self, *files: str) -> None:
        for f in files:
            (self.repo / f).parent.mkdir(parents=True, exist_ok=True)
            (self.repo / f).write_text("x = 1\n")
        self.git("add", "-A")
        self.git("commit", "-q", "-m", "c")

    def run(self, referee_output: str, **env: str) -> tuple[int, str]:
        """The step's exit code, and all the text it shows (log and step summary)."""
        (self.temp / "canned").write_text(referee_output)
        script = _workflow()["jobs"][SUITE_JOB]["steps"][-1]["run"]
        done = subprocess.run(
            ["bash", "--noprofile", "--norc", "-eo", "pipefail", "-c", script],
            cwd=self.repo,
            env=self.env | env,
            capture_output=True,
            text=True,
            check=False,
        )
        summary = self.temp / "summary.md"
        shown = done.stdout + done.stderr + (summary.read_text() if summary.exists() else "")
        return done.returncode, shown


@pytest.fixture(scope="module")
def template(tmp_path_factory) -> Path:
    path = tmp_path_factory.mktemp("template") / "checkout"
    Checkout(path).create()
    return path


@pytest.fixture
def checkout(tmp_path: Path, template: Path) -> Checkout:
    return Checkout(shutil.copytree(template, tmp_path / "checkout"))


def test_the_log_shows_a_category_and_nothing_after_it(checkout):
    checkout.commit(ENV_FILE)
    code, shown = checkout.run(
        "PLAN 1\nRESULT fail a/x assert SEALED_TEXT == 3\nE   SEALED_TEXT in a traceback\n"
    )
    assert code == 1
    assert "fail a/x" in shown
    assert "SEALED_TEXT" not in shown


def test_a_branch_older_than_the_build_must_merge_the_base_first(checkout):
    """Judged on its own history, it would get the pre-build wiring check and pass on any failure."""
    checkout.git("branch", "pr")
    checkout.commit(ENV_FILE)
    checkout.git("update-ref", "refs/remotes/origin/main", "main")
    checkout.git("checkout", "-q", "pr")
    checkout.commit(ENGINE_FILE)
    code, shown = checkout.run(FAILING, GITHUB_BASE_REF="main")
    assert code == 1
    assert "merge main into this branch" in shown


def test_a_base_ref_that_is_missing_fails_the_step(checkout):
    assert checkout.run(FAILING, GITHUB_BASE_REF="main")[0] != 0


@pytest.mark.parametrize(
    ("output", "expected"),
    [
        (PASSING, 0),
        (FAILING, 1),
        ("PLAN 2\nRESULT pass a/x\nRESULT skip a/y\n", 1),
        ("PLAN 2\nRESULT pass a/x\n", 1),
        ("PLAN 1\nPLAN 1\nRESULT pass a/x\n", 1),
        ("RESULT pass a/x\n", 1),
        ("", 1),
    ],
    ids=["pass", "fail", "skip", "short", "two-plans", "no-plan", "empty"],
)
def test_once_built_only_a_complete_pass_is_green(checkout, output, expected):
    checkout.commit(ENV_FILE)
    assert checkout.run(output)[0] == expected


@pytest.mark.parametrize(
    ("output", "expected"),
    [
        ("PLAN 61\nRESULT fail collection/x\n", 0),
        ("PLAN 0\nRESULT fail collection/x\n", 1),
        ("RESULT fail referee-setup\n", 1),
        ("PLAN 61\n", 1),
        ("", 1),
    ],
    ids=["wired", "plan-0", "no-plan", "no-result", "empty"],
)
def test_before_the_build_only_the_wiring_is_checked(checkout, output, expected):
    code, shown = checkout.run(output)
    assert code == expected
    assert "Wiring check only" in shown


@pytest.mark.parametrize(
    ("path", "expected"),
    [(ENV_FILE, 1), (ENSEMBLE, 1), (ENGINE_FILE, 0)],
    ids=lambda v: str(v)[-11:],
)
def test_either_new_path_starts_built_mode(checkout, path, expected):
    checkout.commit(path)
    assert checkout.run(FAILING)[0] == expected


def test_deleting_the_environment_does_not_leave_built_mode(checkout):
    checkout.git("checkout", "-q", "-b", "side")
    checkout.commit(ENV_FILE)
    checkout.git("rm", "-q", "-r", str(Path(ENV_FILE).parent))
    checkout.commit("other.txt")
    checkout.git("checkout", "-q", "main")
    checkout.commit("more.txt")
    checkout.git("merge", "-q", "--no-edit", "side")
    assert checkout.run(FAILING)[0] == 1


def test_the_step_cannot_be_skipped_or_ignored_and_sees_the_history_of_the_pr_head():
    job = _workflow()["jobs"][SUITE_JOB]
    for part in (job, *job["steps"]):
        assert not {"if", "continue-on-error"} & set(part)
    assert job["steps"][0]["with"] == {
        "fetch-depth": 0,
        "persist-credentials": False,
        "ref": "${{ github.event.pull_request.head.sha || github.sha }}",
    }
