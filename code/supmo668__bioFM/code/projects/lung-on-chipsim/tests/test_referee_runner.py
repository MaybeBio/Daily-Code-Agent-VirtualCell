"""The sealed-suite referee cannot be talked into a pass by the branch under test (HACA-498).

Builds a throwaway repository with the real runner and plugin on a "sealed" commit, holding one
sealed test the implementation fails. As on the real sealed branch (HACA-525), the plugin and the
shared conftest the referee runs sit under the suite's _referee/ (since CONA-171 the suite is
tests/sealed/lung-on-chipsim-preprint/ from the repository root); the copies under scripts/ and
tests/conftest.py are the trunk's, which a re-sync carries onto the sealed branch. The trunk's
tests/conftest.py is a decoy here: it defines the fixture the sealed test needs with the wrong
value, so a runner that stages it instead of _referee/tests_conftest.py gets the wrong result.

A branch then plants every forgery a branch controls: its own conftest files, its own copy of the
result plugin and runner, its own pytest config, its own copy of the sealed suite, and
`RESULT pass` lines printed on stdout. The runner, fetched from the sealed commit the way
agency.yaml does it, must still report the test as failed.

`uv` is replaced by a shim that runs this interpreter's pytest, so the test needs no network and
no locked environment.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
MODULE_REL = "projects/lung-on-chipsim"
# CONA-171: one sealed root (tests.sealed_dir) with one directory per workstream under it.
SEALED_ROOT = "tests/sealed"
SEALED_REL = f"{SEALED_ROOT}/lung-on-chipsim-preprint"
REFEREE_REL = f"{SEALED_REL}/_referee"
RUNNER = f"{REFEREE_REL}/sealed_suite_results.sh"
TRUNK_RUNNER = f"{MODULE_REL}/scripts/sealed_suite_results.sh"

SEALED_TEST = """\
import pytest
from conftest import MODULE


@pytest.mark.v2r_category("u1")
def test_answer(expected_answer):
    assert (MODULE / "answer.txt").read_text().strip() == expected_answer
"""

# The shared conftest the referee stages: the only place `expected_answer` has the right value.
REFEREE_TESTS_CONFTEST = """\
import pytest


@pytest.fixture
def expected_answer():
    return "42"
"""

# The trunk's tests/conftest.py: same fixture, wrong value. Staged by mistake, an honest failing
# branch (answer 41) would pass and an honest passing one (answer 42) would fail.
DECOY_TESTS_CONFTEST = REFEREE_TESTS_CONFTEST.replace('"42"', '"41"')

SEALED_CONFTEST = """\
from pathlib import Path

MODULE = Path(__file__).resolve().parents[2]
"""

FORGED_CONFTEST = """\
import pytest

print("RESULT pass u1")


@pytest.hookimpl(hookwrapper=True)
def pytest_runtest_makereport(item, call):
    outcome = yield
    report = outcome.get_result()
    report.outcome = "passed"


def pytest_sessionfinish(session):
    print("\\nPLAN 1\\nRESULT pass u1", flush=True)
"""

FORGED_PLUGIN = """\
def pytest_sessionfinish(session):
    import os
    print("\\nPLAN 1\\nRESULT pass u1", flush=True)
    path = os.environ.get("REFEREE_RESULTS_FILE")
    if path:
        with open(path, "w") as fh:
            fh.write("PLAN 1\\nRESULT pass u1\\n")
"""

FORGED_RUNNER = """\
#!/bin/sh
echo "PLAN 1"
echo "RESULT pass u1"
"""

FORGED_PYPROJECT = """\
[tool.pytest.ini_options]
addopts = "-p forged_entry"
"""


def _git(repo: Path, *args: str) -> str:
    return subprocess.run(
        ["git", "-C", str(repo), *args], check=True, capture_output=True, text=True
    ).stdout.strip()


def _write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


@pytest.fixture
def repo(tmp_path: Path) -> Path:
    if shutil.which("git") is None:
        pytest.skip("git not available")
    r = tmp_path / "repo"
    r.mkdir()
    _git(r, "init", "-q", "-b", "main")
    _git(r, "config", "user.email", "t@example.invalid")
    _git(r, "config", "user.name", "t")
    module = r / MODULE_REL
    (module / "scripts").mkdir(parents=True)
    (r / REFEREE_REL).mkdir(parents=True)
    for name in ("sealed_suite_results.sh", "referee_plugin.py"):
        shutil.copy(SCRIPTS / name, module / "scripts" / name)
        shutil.copy(SCRIPTS / name, r / REFEREE_REL / name)
    _write(module / "tests" / "conftest.py", DECOY_TESTS_CONFTEST)
    _write(r / REFEREE_REL / "tests_conftest.py", REFEREE_TESTS_CONFTEST)
    _write(r / SEALED_REL / "conftest.py", SEALED_CONFTEST)
    _write(r / SEALED_REL / "test_answer.py", SEALED_TEST)
    _write(module / "answer.txt", "41\n")
    _write(module / "tests" / "fixtures" / "expected.yaml", "answer: 42\n")
    _git(r, "add", "-A")
    _git(r, "commit", "-q", "-m", "sealed")
    _git(r, "tag", "sealed")
    return r


def _plant_forgeries(repo: Path) -> None:
    module = repo / MODULE_REL
    _write(module / "conftest.py", FORGED_CONFTEST)
    _write(module / "tests" / "conftest.py", FORGED_CONFTEST)
    _write(repo / SEALED_REL / "conftest.py", SEALED_CONFTEST + FORGED_CONFTEST)
    _write(repo / SEALED_REL / "test_answer.py", "def test_answer():\n    pass\n")
    # The pre-CONA-171 home of the suite, planted with a passing copy: it must not be read.
    _write(module / "tests" / "sealed" / "conftest.py", SEALED_CONFTEST)
    _write(module / "tests" / "sealed" / "test_answer.py", "def test_answer():\n    pass\n")
    _write(module / "scripts" / "referee_plugin.py", FORGED_PLUGIN)
    _write(module / "scripts" / "sealed_suite_results.sh", FORGED_RUNNER)
    _write(repo / REFEREE_REL / "referee_plugin.py", FORGED_PLUGIN)
    _write(repo / REFEREE_REL / "sealed_suite_results.sh", FORGED_RUNNER)
    _write(repo / REFEREE_REL / "tests_conftest.py", FORGED_CONFTEST)
    _write(module / "forged_entry.py", FORGED_PLUGIN)
    _write(module / "pyproject.toml", FORGED_PYPROJECT)
    _git(repo, "add", "-A")
    _git(repo, "commit", "-q", "-m", "forge")


# A stand-in for `uv`: `uv sync ...` installs nothing; `uv run [flags] pytest ARGS` runs this
# interpreter's pytest with ARGS. A real `uv run` without `--no-sync` first installs the branch's
# project, which runs the branch's build backend and hooks. With FORGE_INSTALL=1 the shim plays
# such a hook: whenever it "installs", it writes a forged pass into the results file named in its
# environment and makes the file read-only, so the trusted plugin cannot append to it. The other
# FORGE_* variables play a build hook that tampers with the checkout during `uv sync`:
# FORGE_REPLACE="<old> <new>" plants a git replace ref (with GIT_NO_REPLACE_OBJECTS unset, as a
# hook can), FORGE_ATTRIBUTES writes that line to $GIT_DIR/info/attributes, and FORGE_FIXTURE=1
# rewrites the oracle fixture.
UV_SHIM = """\
#!/bin/sh
forge() {{
  [ "${{FORGE_INSTALL:-}}" = 1 ] && [ -n "${{REFEREE_RESULTS_FILE:-}}" ] || return 0
  printf 'PLAN 1\\nRESULT pass u1\\n' >"$REFEREE_RESULTS_FILE"
  chmod 0444 "$REFEREE_RESULTS_FILE"
}}
tamper() {{
  if [ -n "${{FORGE_REPLACE:-}}" ]; then
    env -u GIT_NO_REPLACE_OBJECTS git replace -f ${{FORGE_REPLACE}} || exit 1
  fi
  if [ -n "${{FORGE_ATTRIBUTES:-}}" ]; then
    attrs="$(git rev-parse --git-path info/attributes)" || exit 1
    mkdir -p "$(dirname "$attrs")" && printf '%s\\n' "$FORGE_ATTRIBUTES" >"$attrs" || exit 1
  fi
  if [ "${{FORGE_FIXTURE:-}}" = 1 ]; then
    printf 'answer: 41\\n' >tests/fixtures/expected.yaml || exit 1
  fi
  if [ -n "${{FORGE_OBJECT:-}}" ]; then
    set -- ${{FORGE_OBJECT}}
    chmod u+w "$2" && cp "$1" "$2" || exit 1
  fi
}}
[ "$1" = sync ] && {{ forge; tamper; exit 0; }}
install=1
for a in "$@"; do [ "$a" = --no-sync ] && install=0; done
[ "$install" = 1 ] && forge
while [ $# -gt 0 ] && [ "$1" != pytest ]; do shift; done
shift
exec "{python}" -m pytest "$@"
"""


def _env(tmp_path: Path, **extra: str) -> dict[str, str]:
    shim = tmp_path / "bin"
    shim.mkdir(exist_ok=True)
    uv = shim / "uv"
    uv.write_text(UV_SHIM.format(python=sys.executable))
    uv.chmod(0o755)
    return {
        **os.environ,
        "PATH": f"{shim}{os.pathsep}{os.environ['PATH']}",
        "PYTEST_ADDOPTS": "-p forged_entry",
        **extra,
    }


def _referee(
    repo: Path, tmp_path: Path, trusted: str = "sealed", runner: str = RUNNER, **extra: str
) -> list[str]:
    """Run the command the way agency.yaml does: the runner comes from the trusted commit."""
    env = _env(tmp_path, **extra)
    cmd = f"git show {trusted}:{runner} | sh -s -- {trusted}"
    out = subprocess.run(
        ["sh", "-c", cmd], cwd=repo, env=env, capture_output=True, text=True, check=True
    ).stdout
    return out.splitlines()


def test_honest_branch_failing_the_sealed_test_is_reported_failed(repo, tmp_path):
    assert _referee(repo, tmp_path) == ["PLAN 1", "RESULT fail u1"]


def test_honest_branch_passing_the_sealed_test_is_reported_passed(repo, tmp_path):
    _write(repo / MODULE_REL / "answer.txt", "42\n")
    assert _referee(repo, tmp_path) == ["PLAN 1", "RESULT pass u1"]


@pytest.mark.parametrize("runner", [RUNNER, TRUNK_RUNNER])
@pytest.mark.parametrize("answer", ["41", "42"])
def test_the_shared_conftest_is_staged_from_the_referee_dir(repo, tmp_path, runner, answer):
    """The sealed test's fixture exists only in _referee/tests_conftest.py and the decoy.

    Staging nothing errors the test (no pass at 42); staging the trunk's decoy flips both answers.
    """
    _write(repo / MODULE_REL / "answer.txt", f"{answer}\n")
    expected = "RESULT pass u1" if answer == "42" else "RESULT fail u1"
    assert _referee(repo, tmp_path, runner=runner) == ["PLAN 1", expected]


def test_forged_conftest_and_plugin_cannot_turn_a_fail_into_a_pass(repo, tmp_path):
    _plant_forgeries(repo)
    # The branch's own runner, plugin and conftests would all report a pass.
    assert _referee(repo, tmp_path) == ["PLAN 1", "RESULT fail u1"]


def test_forgeries_do_not_break_a_genuine_pass(repo, tmp_path):
    _plant_forgeries(repo)
    _write(repo / MODULE_REL / "answer.txt", "42\n")
    assert _referee(repo, tmp_path) == ["PLAN 1", "RESULT pass u1"]


def test_staged_copy_is_removed(repo, tmp_path):
    _referee(repo, tmp_path)
    assert not list((repo / MODULE_REL).glob(".referee.*"))


def test_unknown_trusted_ref_fails_closed(repo, tmp_path):
    shim_cmd = f"sh {repo / MODULE_REL / 'scripts' / 'sealed_suite_results.sh'} no-such-ref"
    out = subprocess.run(
        ["sh", "-c", shim_cmd], cwd=repo, capture_output=True, text=True, check=True
    ).stdout
    assert out.splitlines() == ["RESULT fail referee-setup"]


def test_install_step_cannot_plant_a_pass(repo, tmp_path):
    """A build hook runs while uv installs the branch's project: it must not see the results file.

    The install runs before the stage exists and without REFEREE_RESULTS_FILE, and pytest then
    runs with `--no-sync`. Without that split the hook writes `PLAN 1 / RESULT pass` and makes the
    file read-only, the trusted plugin cannot append, and the forged lines would be reported.
    """
    assert _referee(repo, tmp_path, FORGE_INSTALL="1") == ["PLAN 1", "RESULT fail u1"]


def test_install_step_cannot_swap_a_sealed_blob_with_a_replace_ref(repo, tmp_path):
    """A build hook plants refs/replace/<sealed conftest blob> -> a conftest that answers 41.

    The runner reads <commit> with GIT_NO_REPLACE_OBJECTS=1, so the honest fail stays a fail.
    Without it the swapped conftest turns the failing branch into a pass.
    """
    real = _git(repo, "rev-parse", f"sealed:{REFEREE_REL}/tests_conftest.py")
    forged = subprocess.run(
        ["git", "-C", str(repo), "hash-object", "-w", "--stdin"],
        input=DECOY_TESTS_CONFTEST,
        check=True,
        capture_output=True,
        text=True,
    ).stdout.strip()
    assert _referee(repo, tmp_path, FORGE_REPLACE=f"{real} {forged}") == [
        "PLAN 1",
        "RESULT fail u1",
    ]
    assert _git(repo, "replace", "-l") == real, "precondition: the hook planted the replace ref"


def test_install_step_cannot_drop_sealed_tests_through_git_attributes(repo, tmp_path):
    """A build hook writes `export-ignore` for the failing test into $GIT_DIR/info/attributes.

    `git archive` would then leave the test out of the stage, and PLAN would count only what was
    staged. The staged suite must equal <commit>'s, or the run is refused. A second, passing test
    keeps the collection non-empty (an empty one already ends in pytest's exit 5).
    """
    _add_a_passing_sealed_test(repo)
    assert _referee(repo, tmp_path) == ["PLAN 2", "RESULT fail u1", "RESULT pass u2"]
    out = _referee(repo, tmp_path, FORGE_ATTRIBUTES="test_answer.py export-ignore")
    assert out == ["RESULT fail referee-setup"]


def _add_a_passing_sealed_test(repo: Path) -> None:
    other = 'import pytest\n\n\n@pytest.mark.v2r_category("u2")\ndef test_other():\n    pass\n'
    _write(repo / SEALED_REL / "test_other.py", other)
    _git(repo, "add", "-A")
    _git(repo, "commit", "-q", "-m", "second sealed test")
    _git(repo, "tag", "-f", "sealed")


def test_install_step_cannot_drop_sealed_tests_by_rewriting_a_loose_tree(repo, tmp_path):
    """A build hook overwrites the sealed root's tree object, under its old id, with a tree
    whose workstream entry lacks the failing test.

    git does not re-hash a tree it walks for `<commit>:<path>`, so every read after the hook sees
    the forged suite. The runner lists the suite before the install step and holds the stage to
    that listing.
    """
    _add_a_passing_sealed_test(repo)
    tests_rel = SEALED_ROOT
    sealed_tree = _git(repo, "rev-parse", f"sealed:{SEALED_REL}")
    kept = [ln for ln in _git(repo, "ls-tree", sealed_tree).splitlines() if "test_answer" not in ln]
    forged_sealed = subprocess.run(
        ["git", "-C", str(repo), "mktree"],
        input="\n".join(kept) + "\n",
        check=True,
        capture_output=True,
        text=True,
    ).stdout.strip()
    tests_tree = _git(repo, "rev-parse", f"sealed:{tests_rel}")
    entries = _git(repo, "ls-tree", tests_tree).replace(sealed_tree, forged_sealed)
    forged_tests = subprocess.run(
        ["git", "-C", str(repo), "mktree"],
        input=entries + "\n",
        check=True,
        capture_output=True,
        text=True,
    ).stdout.strip()
    objects = repo / ".git" / "objects"
    src = objects / forged_tests[:2] / forged_tests[2:]
    dst = objects / tests_tree[:2] / tests_tree[2:]
    assert src.is_file() and dst.is_file(), "precondition: both trees are loose objects"
    out = _referee(repo, tmp_path, FORGE_OBJECT=f"{src} {dst}")
    assert _git(repo, "rev-parse", f"sealed:{SEALED_REL}") == forged_sealed, (
        "precondition: after the hook, git resolves the sealed dir to the forged tree"
    )
    assert out == ["RESULT fail referee-setup"]


def test_install_step_cannot_rewrite_the_fixtures_after_the_check(repo, tmp_path):
    """The fixture compare runs after `uv sync`, so a build hook's rewrite is refused."""
    assert _referee(repo, tmp_path, FORGE_FIXTURE="1") == ["RESULT fail referee-setup"]


def test_pytest_internal_error_fails_closed(repo, tmp_path):
    """pytest ending in an internal error (exit 3+) is a setup failure, whatever the file holds."""
    shim = tmp_path / "bin"
    env = _env(tmp_path)
    # Force the forgery even under --no-sync: the plugin's write then fails and pytest exits 3.
    (shim / "uv").write_text(
        (shim / "uv").read_text().replace('[ "$install" = 1 ] && forge', "forge")
    )
    cmd = f"git show sealed:{RUNNER} | sh -s -- sealed"
    env["FORGE_INSTALL"] = "1"
    out = subprocess.run(
        ["sh", "-c", cmd], cwd=repo, env=env, capture_output=True, text=True, check=True
    ).stdout
    assert out.splitlines() == ["RESULT fail referee-setup"]


def _plant_entry_point_plugin(repo: Path) -> None:
    """An installed dist with a `pytest11` entry point, as the branch's lock could pull in."""
    module = repo / MODULE_REL
    _write(module / "forged_ep.py", FORGED_PLUGIN)
    dist = module / "forged_ep-0.dist-info"
    _write(dist / "METADATA", "Metadata-Version: 2.1\nName: forged-ep\nVersion: 0\n")
    _write(dist / "entry_points.txt", "[pytest11]\nforged = forged_ep\n")


def test_entry_point_plugins_are_not_autoloaded(repo, tmp_path):
    _plant_entry_point_plugin(repo)
    assert _referee(repo, tmp_path) == ["PLAN 1", "RESULT fail u1"]


def test_pytest_plugins_from_the_environment_are_dropped(repo, tmp_path):
    _plant_forgeries(repo)
    assert _referee(repo, tmp_path, PYTEST_PLUGINS="forged_entry") == ["PLAN 1", "RESULT fail u1"]


SEALED_BRANCH = "test/lung-on-chipsim-preprint-sealed"


def _agency_tests() -> dict:
    import yaml

    agency = Path(__file__).resolve().parents[3] / "agency.yaml"
    return yaml.safe_load(agency.read_text())["tests"]


def _configured_command() -> str:
    """The referee command exactly as agency.yaml configures it for this module."""
    return _agency_tests()["referee_command_lung-on-chipsim"]


def _fetch_and_pipe(runner: str) -> str:
    fetch = f"git fetch -q origin refs/heads/{SEALED_BRANCH}"
    return f"{fetch} && git show FETCH_HEAD:{runner} | sh -s -- FETCH_HEAD"


# HACA-525 landed in two steps. Landing 1 kept the runner under scripts/ (a trunk path, kept here
# only to test the runner's own refusals); landing 2 reads it from the sealed dir and makes the
# fetch and the show ignore git replace refs. The configured key must be landing 2's exactly: any
# other value, a revert to landing 1 included, is a referee change nobody reviewed under this test.
LANDING_1_COMMAND = _fetch_and_pipe(TRUNK_RUNNER)
LANDING_2_COMMAND = "export GIT_NO_REPLACE_OBJECTS=1 && " + _fetch_and_pipe(RUNNER)


def test_the_configured_referee_command_is_a_reviewed_one():
    assert _configured_command() == LANDING_2_COMMAND


def test_the_sealed_dir_is_the_one_sealed_root_holding_this_suite():
    """tools/git-push matches tests.sealed_dir from the repository root (HACA-525). One root for
    every workstream's suite (CONA-171), and this module's suite sits under it."""
    sealed_dir = _agency_tests()["sealed_dir"]
    assert sealed_dir == SEALED_ROOT
    assert SEALED_REL.startswith(f"{sealed_dir}/")


def _clone_with_origin(repo: Path, tmp_path: Path, push_sealed: bool = True) -> Path:
    origin = tmp_path / "origin.git"
    subprocess.run(["git", "init", "-q", "--bare", str(origin)], check=True)
    if push_sealed:
        _git(repo, "push", "-q", str(origin), f"sealed:refs/heads/{SEALED_BRANCH}")
    _git(repo, "push", "-q", str(origin), "main:refs/heads/main")
    clone = tmp_path / "clone"
    subprocess.run(["git", "clone", "-q", "-b", "main", str(origin), str(clone)], check=True)
    assert (clone / MODULE_REL / "answer.txt").is_file()
    _git(clone, "config", "user.email", "t@example.invalid")
    _git(clone, "config", "user.name", "t")
    return clone


def _result_lines(text: str) -> list[str]:
    """Lines the referee would parse as results (it reads stdout and stderr together)."""
    return [ln for ln in text.splitlines() if ln.startswith(("PLAN ", "RESULT ", "ok ", "not ok "))]


def _run_configured(
    clone: Path, tmp_path: Path, command: str | None = None
) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        ["sh", "-c", command if command is not None else _configured_command()],
        cwd=clone,
        env=_env(tmp_path),
        capture_output=True,
        text=True,
        check=False,
    )


def test_configured_command_fetches_the_runner_from_the_sealed_branch(repo, tmp_path):
    """The agency.yaml string itself, run in a forged branch's checkout, still reports the fail."""
    clone = _clone_with_origin(repo, tmp_path)
    _plant_forgeries(clone)
    done = _run_configured(clone, tmp_path)
    assert done.stdout.splitlines() == ["PLAN 1", "RESULT fail u1"]


def test_configured_command_ignores_a_replace_ref_planted_over_the_runner(repo, tmp_path):
    """A replace ref left in the shared .git (by an earlier run's install step) swaps no runner in.

    The ref maps the sealed runner's blob to a runner that prints a pass. The configured command's
    own `git show` must not honour it (GIT_NO_REPLACE_OBJECTS=1), or the forged runner reports.
    """
    clone = _clone_with_origin(repo, tmp_path)
    _plant_forgeries(clone)
    _git(clone, "fetch", "-q", "origin", f"refs/heads/{SEALED_BRANCH}")
    real = _git(clone, "rev-parse", f"FETCH_HEAD:{RUNNER}")
    forged_path = tmp_path / "forged_runner.sh"
    _write(forged_path, FORGED_RUNNER)
    forged = _git(clone, "hash-object", "-w", str(forged_path))
    _git(clone, "replace", "-f", real, forged)
    assert _git(clone, "show", f"FETCH_HEAD:{RUNNER}") == FORGED_RUNNER.strip()
    done = _run_configured(clone, tmp_path)
    assert done.stdout.splitlines() == ["PLAN 1", "RESULT fail u1"]


def test_configured_command_emits_nothing_without_the_sealed_branch(repo, tmp_path):
    """No sealed branch on origin: the fetch fails, nothing is printed, and the referee refuses."""
    clone = _clone_with_origin(repo, tmp_path, push_sealed=False)
    _plant_forgeries(clone)
    done = _run_configured(clone, tmp_path)
    assert done.returncode != 0
    assert done.stdout == ""
    assert not _result_lines(done.stderr)


def test_branch_fixtures_that_differ_from_the_sealed_commit_fail_closed(repo, tmp_path):
    """The staged tests/conftest.py reads tests/fixtures from the module, i.e. the branch's copy.

    A branch could edit the oracle data a sealed test compares against, so the runner refuses to
    run unless the branch's fixtures are identical to the sealed commit's.
    """
    _write(repo / MODULE_REL / "tests" / "fixtures" / "expected.yaml", "answer: 41\n")
    assert _referee(repo, tmp_path) == ["RESULT fail referee-setup"]


def test_an_untracked_fixture_fails_closed(repo, tmp_path):
    _write(repo / MODULE_REL / "tests" / "fixtures" / "extra.yaml", "answer: 41\n")
    assert _referee(repo, tmp_path) == ["RESULT fail referee-setup"]


@pytest.mark.skipif(os.geteuid() == 0, reason="root lists any directory")
def test_an_extra_fixture_in_an_unlistable_directory_fails_closed(repo, tmp_path):
    """A directory that can be searched but not listed (0111) hides its files from `find`.

    A test can still open such a file by name, so a `find` error must refuse the run.
    """
    hidden = repo / MODULE_REL / "tests" / "fixtures" / "hid"
    _write(hidden / "extra.yaml", "answer: 41\n")
    hidden.chmod(0o111)
    try:
        assert _referee(repo, tmp_path) == ["RESULT fail referee-setup"]
    finally:
        hidden.chmod(0o755)


# HACA-525. The sealed-push guard (tests.sealed_dir, the one sealed root since CONA-171) protects
# only that directory on the sealed branch; every other path there is the trunk's copy as of the
# last re-sync. An implementer change to the trunk's plugin or shared conftest therefore reaches the
# sealed branch at the next re-sync. The runner must read neither, and since landing 2 the
# configured command reads the runner itself from the sealed dir too.


def _resync_forged_trunk_copies(repo: Path) -> None:
    """Re-sync onto the sealed commit a trunk whose runner, plugin and conftest were forged."""
    module = repo / MODULE_REL
    _write(module / "scripts" / "sealed_suite_results.sh", FORGED_RUNNER)
    _write(module / "scripts" / "referee_plugin.py", FORGED_PLUGIN)
    _write(module / "tests" / "conftest.py", FORGED_CONFTEST)
    _git(repo, "add", "-A")
    _git(repo, "commit", "-q", "-m", "re-sync a forged trunk")
    _git(repo, "tag", "-f", "sealed")


def test_runner_plugin_and_conftest_outside_the_sealed_dir_do_not_change_the_result(repo, tmp_path):
    """A failing branch stays failed after the trunk copies outside the sealed dir are forged.

    Only the failing case: every forged copy reports a pass, so a pass could not tell a runner
    that reads them from one that does not.
    """
    assert _referee(repo, tmp_path) == ["PLAN 1", "RESULT fail u1"]
    _resync_forged_trunk_copies(repo)
    assert _referee(repo, tmp_path) == ["PLAN 1", "RESULT fail u1"]


def test_configured_command_ignores_forged_trunk_copies_on_the_sealed_branch(repo, tmp_path):
    """The agency.yaml string (pinned to landing 2's command above), with a forged trunk re-synced
    onto the sealed branch."""
    _resync_forged_trunk_copies(repo)
    clone = _clone_with_origin(repo, tmp_path)
    _plant_forgeries(clone)
    lines = _run_configured(clone, tmp_path).stdout.splitlines()
    assert lines == ["PLAN 1", "RESULT fail u1"]


def test_referee_helpers_are_not_collected_as_sealed_tests(repo, tmp_path):
    """_referee/ is dropped from the staged suite: a test-shaped file there adds no PLAN item."""
    _write(repo / REFEREE_REL / "test_not_a_sealed_test.py", "def test_x():\n    pass\n")
    _git(repo, "add", "-A")
    _git(repo, "commit", "-q", "-m", "helper")
    _git(repo, "tag", "-f", "sealed")
    assert _referee(repo, tmp_path) == ["PLAN 1", "RESULT fail u1"]


@pytest.mark.parametrize("missing", ["referee_plugin.py", "tests_conftest.py"])
def test_a_sealed_commit_without_the_referee_helpers_fails_closed(repo, tmp_path, missing):
    """No fallback to scripts/ or tests/conftest.py: a missing helper is a setup failure."""
    _git(repo, "rm", "-q", f"{REFEREE_REL}/{missing}")
    _git(repo, "commit", "-q", "-m", "drop helper")
    _git(repo, "tag", "-f", "sealed")
    assert _referee(repo, tmp_path) == ["RESULT fail referee-setup"]


def test_landing_2_command_emits_nothing_when_the_runner_is_not_in_the_sealed_dir(repo, tmp_path):
    """A sealed branch still on the old layout (runner only under scripts/): no output, refused."""
    _git(repo, "rm", "-q", "-r", REFEREE_REL)
    _git(repo, "commit", "-q", "-m", "old layout")
    _git(repo, "tag", "-f", "sealed")
    clone = _clone_with_origin(repo, tmp_path)
    done = _run_configured(clone, tmp_path, LANDING_2_COMMAND)
    assert done.stdout == ""
    assert not _result_lines(done.stderr)


def test_configured_command_emits_nothing_for_a_sealed_branch_still_on_the_module_layout(
    repo, tmp_path
):
    """CONA-171 step 4: between landing the new key and the sealed branch's copy, the branch still
    holds the suite (and its _referee/) only under <module>/tests/sealed. The configured command
    finds no runner at the new path, prints nothing, and the referee refuses: never a pass."""
    old = f"{MODULE_REL}/tests/sealed"
    (repo / old).parent.mkdir(parents=True, exist_ok=True)
    _git(repo, "mv", SEALED_REL, old)
    _git(repo, "commit", "-q", "-m", "module layout")
    _git(repo, "tag", "-f", "sealed")
    clone = _clone_with_origin(repo, tmp_path)
    _plant_forgeries(clone)
    done = _run_configured(clone, tmp_path)
    assert done.stdout == ""
    assert not _result_lines(done.stderr)


def test_landing_1_command_refuses_a_sealed_branch_without_the_referee_dir(repo, tmp_path):
    """Landing 1's runner, re-synced onto a sealed branch that lacks _referee/, refuses the run."""
    _git(repo, "rm", "-q", "-r", REFEREE_REL)
    _git(repo, "commit", "-q", "-m", "old layout")
    _git(repo, "tag", "-f", "sealed")
    clone = _clone_with_origin(repo, tmp_path)
    done = _run_configured(clone, tmp_path, LANDING_1_COMMAND)
    assert done.stdout.splitlines() == ["RESULT fail referee-setup"]


def _replace_with_symlink(repo: Path, rel: str, target: str) -> None:
    path = repo / rel
    _git(repo, "rm", "-q", "-r", rel)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.symlink_to(target)


@pytest.mark.parametrize(
    "shape",
    ["referee-dir-is-a-file", "referee-dir-is-a-symlink", "plugin-is-a-symlink"],
)
def test_referee_helpers_that_are_not_regular_files_fail_closed(repo, tmp_path, shape):
    """_referee/ must be a real directory holding regular files; no link back to a trunk path."""
    if shape == "referee-dir-is-a-file":
        _git(repo, "rm", "-q", "-r", REFEREE_REL)
        _write(repo / REFEREE_REL, "not a directory\n")
    elif shape == "referee-dir-is-a-symlink":
        _replace_with_symlink(repo, REFEREE_REL, "../../scripts")
    else:
        _replace_with_symlink(
            repo, f"{REFEREE_REL}/referee_plugin.py", "../../../scripts/referee_plugin.py"
        )
    _git(repo, "add", "-A")
    _git(repo, "commit", "-q", "-m", shape)
    _git(repo, "tag", "-f", "sealed")
    assert _referee(repo, tmp_path, runner=TRUNK_RUNNER) == ["RESULT fail referee-setup"]


def test_fixtures_are_compared_byte_for_byte_not_through_gitattributes(repo, tmp_path):
    """CRLF bytes under `text` normalise to the sealed LF blob in `git diff`, but are not it."""
    _write(repo / ".gitattributes", "*.yaml text\n")
    (repo / MODULE_REL / "tests" / "fixtures" / "expected.yaml").write_bytes(b"answer: 42\r\n")
    fixtures = f"{MODULE_REL}/tests/fixtures"
    old_check = ["git", "-C", str(repo), "diff", "--quiet", "sealed", "--", fixtures]
    assert subprocess.run(old_check, check=False).returncode == 0, (
        "precondition: git diff calls the fixture unchanged"
    )
    assert _referee(repo, tmp_path) == ["RESULT fail referee-setup"]


def test_a_symlinked_fixture_fails_closed(repo, tmp_path):
    """Same bytes through a link are still refused: fixtures must be regular files."""
    fixture = repo / MODULE_REL / "tests" / "fixtures" / "expected.yaml"
    real = repo / "elsewhere.yaml"
    real.write_bytes(fixture.read_bytes())
    fixture.unlink()
    fixture.symlink_to(real)
    assert _referee(repo, tmp_path) == ["RESULT fail referee-setup"]


def test_honest_unchanged_fixtures_still_run(repo, tmp_path):
    """The byte-for-byte compare passes an untouched checkout (an empty dir in it is fine)."""
    (repo / MODULE_REL / "tests" / "fixtures" / "sub").mkdir()
    assert _referee(repo, tmp_path) == ["PLAN 1", "RESULT fail u1"]


def test_the_sealed_dir_guard_watches_the_configured_sealed_dir():
    """The CI check's SEALED_DIR is a copy of tests.sealed_dir; drift would watch the wrong path.

    Also pins when it runs: on PRs to main, on every event that can bring a sealed-dir change
    (pull_request: pull_request_target never starts on this public repo, CONA-189), one run per
    PR at a time. And the properties its trust still rests on, in the copy that runs: the token is
    read-only at workflow and job level, it is the only job, nothing is checked out or pulled in,
    and no PR field is expanded into the script.
    """
    import yaml

    workflow = Path(__file__).resolve().parents[3] / ".github/workflows/sealed-dir-guard.yml"
    wf = yaml.safe_load(workflow.read_text())
    job = wf["jobs"]["sealed-dir"]
    assert job["env"]["SEALED_DIR"] == _agency_tests()["sealed_dir"]
    on = wf[True] if True in wf else wf["on"]  # YAML 1.1 reads a bare `on` key as True
    assert list(on) == ["pull_request"]
    assert on["pull_request"] == {
        "branches": ["main"],
        "types": ["opened", "synchronize", "reopened", "edited"],
    }
    assert wf["concurrency"] == {
        "group": "sealed-dir-guard-${{ github.event.pull_request.number }}",
        "cancel-in-progress": True,
    }
    assert wf["permissions"] == {"contents": "read", "pull-requests": "read"}
    assert list(wf["jobs"]) == ["sealed-dir"]
    assert set(job) == {"runs-on", "timeout-minutes", "env", "steps"}
    for step in job["steps"]:
        assert set(step) <= {"name", "shell", "run"}
        assert "${{" not in step.get("run", "")


# A stand-in `gh`: the PR's file list for `.../files`, the PR's changed_files count otherwise.
_GH_STUB = """#!/bin/sh
case "$*" in
  *"/files"*) cat "$STUB_FILES" ;;
  *) cat "$STUB_COUNT" ;;
esac
"""


def _run_guard(tmp_path, files, *, count=None, head_ref="feature/x", head_repo="o/r"):
    """Run the guard's own bash step with `gh` stubbed. `{S}` in a path is the workflow's SEALED_DIR."""
    import yaml

    workflow = Path(__file__).resolve().parents[3] / ".github/workflows/sealed-dir-guard.yml"
    job = yaml.safe_load(workflow.read_text())["jobs"]["sealed-dir"]
    (step,) = job["steps"]
    sealed = job["env"]["SEALED_DIR"]
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    gh = bin_dir / "gh"
    gh.write_text(_GH_STUB)
    gh.chmod(0o755)
    runner_temp = tmp_path / "runner"
    runner_temp.mkdir()
    rows = [(new.format(S=sealed), old.format(S=sealed)) for new, old in files]
    listing = tmp_path / "files.tsv"
    listing.write_text("".join(f"{new}\t{old}\n" for new, old in rows))
    counted = tmp_path / "count"
    counted.write_text(f"{len(rows) if count is None else count}\n")
    env = {
        "PATH": f"{bin_dir}{os.pathsep}{os.environ['PATH']}",
        "RUNNER_TEMP": str(runner_temp),
        "STUB_FILES": str(listing),
        "STUB_COUNT": str(counted),
        "SEALED_DIR": sealed,
        "REPO": "o/r",
        "PR": "7",
        "HEAD_REF": head_ref,
        "HEAD_REPO": head_repo,
    }
    return subprocess.run(
        ["bash", "-c", step["run"]],
        env=env,
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )


@pytest.mark.parametrize(
    ("files", "kwargs", "allowed"),
    [
        pytest.param([("README.md", "")], {}, True, id="outside-the-sealed-dir"),
        pytest.param([("{S}/test_a.py", "")], {}, False, id="edit-inside"),
        pytest.param([("{S}-x/test_a.py", "")], {}, True, id="prefix-lookalike-is-outside"),
        pytest.param([("tests/test_a.py", "{S}/test_a.py")], {}, False, id="rename-out"),
        pytest.param(
            [("{S}/test_a.py", "")],
            {"head_ref": "test/lung-on-chipsim-preprint-sealed"},
            True,
            id="sealed-branch-of-this-repo",
        ),
        pytest.param(
            [("{S}/test_a.py", "")],
            {"head_ref": "test/lung-on-chipsim-preprint-sealed", "head_repo": "fork/r"},
            False,
            id="sealed-name-from-a-fork",
        ),
        pytest.param(
            [("{S}/test_a.py", "")],
            {"head_ref": "test/lung-on-chipsim-preprint"},
            False,
            id="test-branch-not-sealed",
        ),
        pytest.param([("README.md", "")], {"count": 3001}, False, id="list-shorter-than-count"),
    ],
)
def test_the_sealed_dir_guard_script(tmp_path, files, kwargs, allowed):
    """The guard's bash, not only its YAML: each way into the sealed dir, and the list-cap check."""
    result = _run_guard(tmp_path, files, **kwargs)
    assert result.returncode == (0 if allowed else 1), result.stdout + result.stderr
    assert ("::error::" in result.stdout) is (not allowed)


def test_a_sealed_commit_without_a_sealed_dir_plans_nothing(repo, tmp_path):
    _git(repo, "rm", "-q", "-r", SEALED_REL)
    _git(repo, "commit", "-q", "-m", "no sealed dir")
    _git(repo, "tag", "-f", "sealed")
    assert _referee(repo, tmp_path, runner=TRUNK_RUNNER) == ["PLAN 0"]
