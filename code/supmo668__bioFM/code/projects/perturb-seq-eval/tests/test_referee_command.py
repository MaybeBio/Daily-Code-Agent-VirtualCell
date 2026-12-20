"""The referee command for this module is pinned (CONA-170, AIR-4491).

`tools/referee run --module perturb-seq-eval` runs `tests.referee_command_perturb-seq-eval` from
agency.yaml. That line decides how the sealed suite of the perturb-seq-peer-review workstream
(CONA-169) is run, so any change to it is a change to the referee. This test pins its whole value:
a diff to the key fails here until the expected value below is changed in the same reviewed change.
The second group of tests runs the configured line itself, as `tools/referee` does, in a clone whose
origin carries a stub sealed runner, with a stub `uv` first on PATH (no real uv, no network, no pytest).

What the reviewed value does, in order (see the comment on the key in agency.yaml):
- ignores git replace refs and any REFEREE_PYTHON the caller exported;
- unsets every inherited UV_*, PYTHON* and PYTEST_* variable: uv's --no-config covers config files
  only, and a PYTHON* variable such as PYTHONOPTIMIZE would otherwise reach the pytest run;
- exports PYTHONSAFEPATH=1, so a pytest.py or yaml.py at the refereed checkout's root cannot load
  ahead of the env's packages (the runner starts `-m pytest` from the checkout root);
- builds its own env in a fresh dir under $TMPDIR (removed on exit) with a uv-managed Python 3.12
  and pinned pytest, pyyaml and requests, setting only UV_CACHE_DIR and UV_PYTHON_INSTALL_DIR;
- fetches the sealed branch and pipes the runner from the sealed dir, never from the branch under
  test; with $TMPDIR unset or a failed build or fetch no PLAN or RESULT line is printed, which the
  referee refuses.
"""

from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pytest
import yaml

KEY = "referee_command_perturb-seq-eval"
SEALED_BRANCH = "test/perturb-seq-peer-review-sealed"
RUNNER = "tests/sealed/perturb-seq-peer-review/_referee/sealed_suite_results.sh"

REVIEWED_COMMAND = " && ".join(
    [
        "export GIT_NO_REPLACE_OBJECTS=1",
        "unset REFEREE_PYTHON",
        'for v in $(env | sed -n -E "s/^((UV_|PYTHON|PYTEST_)[A-Za-z0-9_]*)=.*/\\1/p"); do unset "$v"; done',
        "export PYTHONSAFEPATH=1",
        'rd="$(mktemp -d "${TMPDIR:?}/referee-perturb-seq-eval.XXXXXXXX")"',
        "trap 'rm -rf \"$rd\"' EXIT",
        'export UV_CACHE_DIR="$rd/cache" UV_PYTHON_INSTALL_DIR="$rd/python"',
        'uv venv -q --no-config --no-project --managed-python --python 3.12 "$rd/venv" >/dev/null 2>&1',
        (
            'uv pip install -q --no-config --python "$rd/venv/bin/python"'
            " pytest==9.0.3 pyyaml==6.0.3 requests==2.34.2 >/dev/null 2>&1"
        ),
        'REFEREE_PYTHON="$rd/venv/bin/python"',
        "export REFEREE_PYTHON",
        f"git fetch -q origin refs/heads/{SEALED_BRANCH}",
        f"git show FETCH_HEAD:{RUNNER} | sh -s -- FETCH_HEAD",
    ]
)


def _agency_tests() -> dict:
    agency = Path(__file__).resolve().parents[3] / "agency.yaml"
    return yaml.safe_load(agency.read_text())["tests"]


def test_the_configured_referee_command_is_the_reviewed_one():
    assert _agency_tests()[KEY] == REVIEWED_COMMAND


# ── The line, run ─────────────────────────────────────────────────────────────────────────────────

SCRATCH_GLOB = "referee-perturb-seq-eval.*"

# What a refereed run could export to steer the referee. None of it may reach uv or the runner.
HOSTILE = {
    "REFEREE_PYTHON": "/bin/false",
    "PYTHONOPTIMIZE": "2",
    "PYTHONHOME": "/nonexistent",
    "PYTHONPATH": "/nonexistent/evil",
    "PYTHONSAFEPATH": "",
    "PYTHONSTARTUP": "/nonexistent/evil.py",
    "PYTEST_ADDOPTS": "-p evil",
    "PYTEST_PLUGINS": "evil",
    "UV_OVERRIDE": "/nonexistent/override.txt",
    "UV_INDEX_URL": "http://127.0.0.1:9/simple",
    "UV_PYTHON": "/bin/false",
}

STUB_UV = """#!/bin/sh
env > "{log}/uv.$$.env"
echo "$@" >> "{log}/uv.args"
[ -e "{log}/uv.fail" ] && exit 1
[ "$1" = pip ] && [ -e "{log}/uv.pip.fail" ] && exit 1
if [ "$1" = venv ]; then
  for a in "$@"; do last="$a"; done
  mkdir -p "$last/bin" && printf '#!/bin/sh\\nexit 0\\n' > "$last/bin/python" && chmod +x "$last/bin/python"
fi
exit 0
"""

STUB_RUNNER = """#!/bin/sh
env > "{log}/runner.env"
echo "PLAN 1"
echo "RESULT pass stub"
"""

# The same path on the branch under test (the clone's checked-out main). The line must never run it.
HOSTILE_RUNNER = """#!/bin/sh
touch "{log}/hostile.ran"
echo "PLAN 1"
echo "RESULT pass hostile"
"""

# The fixture's git ignores the developer's global and system config (hooks, gpgsign, defaultBranch).
GIT_ENV = {**os.environ, "GIT_CONFIG_GLOBAL": os.devnull, "GIT_CONFIG_NOSYSTEM": "1"}


def _git(cwd: Path, *args: str) -> str:
    return subprocess.run(
        ["git", *args], cwd=cwd, env=GIT_ENV, check=True, capture_output=True, text=True
    ).stdout.strip()


@pytest.fixture
def rig(tmp_path: Path) -> dict[str, Path]:
    """A clone of an origin whose sealed branch has the stub runner and whose main (checked out in
    the clone) has a hostile one at the same path; a stub uv; a scratch TMPDIR."""
    log = tmp_path / "log"
    stubs = tmp_path / "bin"
    tmpdir = tmp_path / "tmp"
    for d in (log, stubs, tmpdir):
        d.mkdir()
    uv = stubs / "uv"
    uv.write_text(STUB_UV.format(log=log))
    uv.chmod(0o755)

    origin = tmp_path / "origin.git"
    _git(tmp_path, "init", "-q", "--bare", str(origin))
    seed = tmp_path / "seed"
    _git(tmp_path, "init", "-q", str(seed))
    runner = seed / RUNNER
    runner.parent.mkdir(parents=True)
    runner.write_text(STUB_RUNNER.format(log=log))
    _git(seed, "add", "-A")
    _git(seed, "-c", "user.name=t", "-c", "user.email=t@t", "commit", "-q", "-m", "sealed")
    _git(seed, "push", "-q", str(origin), f"HEAD:refs/heads/{SEALED_BRANCH}")
    runner.write_text(HOSTILE_RUNNER.format(log=log))
    _git(seed, "-c", "user.name=t", "-c", "user.email=t@t", "commit", "-q", "-am", "under test")
    _git(seed, "push", "-q", str(origin), "HEAD:refs/heads/main")
    _git(origin, "symbolic-ref", "HEAD", "refs/heads/main")

    clone = tmp_path / "clone"
    _git(tmp_path, "clone", "-q", str(origin), str(clone))
    # The branch under test is checked out and carries the hostile runner (CONA-170 T3).
    _git(clone, "rev-parse", "--verify", "HEAD")
    assert "hostile" in (clone / RUNNER).read_text()
    return {"log": log, "stubs": stubs, "tmpdir": tmpdir, "clone": clone, "origin": origin}


def _run_line(rig: dict[str, Path], *, tmpdir: bool = True) -> subprocess.CompletedProcess[str]:
    """Run the configured line as tools/referee does: bash, eval from the checkout root, 2>&1."""
    env = {
        "PATH": f"{rig['stubs']}:/usr/bin:/bin",
        "HOME": str(rig["tmpdir"]),
        "GIT_CONFIG_GLOBAL": os.devnull,
        "GIT_CONFIG_NOSYSTEM": "1",
        **HOSTILE,
    }
    if tmpdir:
        env["TMPDIR"] = str(rig["tmpdir"])
    return subprocess.run(
        ["bash", "-c", 'eval "$1"', "referee", _agency_tests()[KEY]],
        cwd=rig["clone"],
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        check=False,
    )


def _env_file(path: Path) -> dict[str, str]:
    return dict(line.split("=", 1) for line in path.read_text().splitlines() if "=" in line)


def test_the_line_runs_the_sealed_runner_with_only_its_own_environment(rig):
    done = _run_line(rig)
    assert done.stdout.splitlines() == ["PLAN 1", "RESULT pass stub"], done.stdout
    assert not (rig["log"] / "hostile.ran").exists()

    runner = _env_file(rig["log"] / "runner.env")
    steered = sorted(k for k in runner if k.startswith(("UV_", "PYTHON", "PYTEST_")))
    assert steered == ["PYTHONSAFEPATH", "UV_CACHE_DIR", "UV_PYTHON_INSTALL_DIR"]
    assert runner["PYTHONSAFEPATH"] == "1"
    rd = Path(runner["REFEREE_PYTHON"]).parents[2]
    assert rd.parent == rig["tmpdir"] and rd.match(SCRATCH_GLOB)
    assert runner["REFEREE_PYTHON"] == f"{rd}/venv/bin/python"
    assert runner["UV_CACHE_DIR"] == f"{rd}/cache"
    assert runner["UV_PYTHON_INSTALL_DIR"] == f"{rd}/python"

    uv_envs = sorted(rig["log"].glob("uv.*.env"))
    assert len(uv_envs) == 2  # uv venv, uv pip install
    for path in uv_envs:
        uv_env = _env_file(path)
        assert not {k for k in HOSTILE if k in uv_env} - {"PYTHONSAFEPATH"}
        assert uv_env.get("PYTHONSAFEPATH") == "1"

    assert not list(rig["tmpdir"].glob(SCRATCH_GLOB))


@pytest.mark.parametrize("failure", ["no-tmpdir", "uv-fails", "pip-fails", "fetch-fails"])
def test_the_line_never_runs_the_runner_when_a_step_fails(rig, failure):
    if failure == "uv-fails":
        (rig["log"] / "uv.fail").touch()
    if failure == "pip-fails":
        (rig["log"] / "uv.pip.fail").touch()
    if failure == "fetch-fails":
        _git(rig["origin"], "update-ref", "-d", f"refs/heads/{SEALED_BRANCH}")

    done = _run_line(rig, tmpdir=failure != "no-tmpdir")

    assert done.returncode != 0
    assert not (rig["log"] / "runner.env").exists()
    assert not [line for line in done.stdout.splitlines() if line.startswith(("PLAN", "RESULT"))]
    if failure == "no-tmpdir":
        # ${TMPDIR:?} must be what stops the line, not a mktemp refused in / (CONA-170 T1).
        assert "TMPDIR: parameter null or not set" in done.stdout, done.stdout
        assert "mktemp" not in done.stdout, done.stdout
        assert not (rig["log"] / "uv.args").exists()
    if failure == "pip-fails":
        # uv venv succeeded, only the install failed (CONA-170 T2).
        calls = (rig["log"] / "uv.args").read_text().splitlines()
        assert (
            len(calls) == 2 and calls[0].startswith("venv ") and calls[1].startswith("pip install ")
        )
    assert not (rig["log"] / "hostile.ran").exists()
    assert not list(rig["tmpdir"].glob(SCRATCH_GLOB))
