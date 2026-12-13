"""Contract tests for scripts/check.sh routing and syntax."""

from __future__ import annotations

import os
from pathlib import Path
import subprocess

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPT = REPO_ROOT / "scripts" / "check.sh"


def _dry_run(args: list[str], changed_files: str | None = None) -> list[str]:
    env = {**os.environ, "CHECK_DRY_RUN": "1"}
    if changed_files is not None:
        env["CHECK_CHANGED_FILES"] = changed_files
    result = subprocess.run(
        ["bash", str(SCRIPT), *args],
        cwd=REPO_ROOT,
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    return result.stdout.splitlines()


def test_check_sh_bash_syntax() -> None:
    subprocess.run(["bash", "-n", str(SCRIPT)], check=True)


def test_changed_empty_is_noop() -> None:
    assert _dry_run(["changed"], changed_files="") == ["No changed files; nothing to run."]


def test_changed_docs_only_runs_lightweight_root_tests() -> None:
    lines = _dry_run(["changed"], changed_files="README.md\nCONTRIBUTING.md\n")
    assert len(lines) == 1
    assert "tests/test_check_sh.py tests/test_public_sanitization.py" in lines[0]


def test_changed_evalkit_routes_to_evalkit_and_lightweight_root_tests() -> None:
    lines = _dry_run(["changed"], changed_files="evalkit/src/evalkit/cli.py\n")
    joined = "\n".join(lines)
    assert "ruff check evalkit/src/evalkit/cli.py" in joined
    assert "pytest evalkit/tests -rs" in joined
    assert "pytest trainkit/tests -rs" not in joined
    assert "tests/test_public_sanitization.py" in joined


def test_changed_root_code_runs_full_pytest() -> None:
    lines = _dry_run(["changed"], changed_files="src/scipkit/cli.py\n")
    joined = "\n".join(lines)
    assert "ruff check src/scipkit/cli.py" in joined
    assert ".venv/bin/pytest tests evalkit/tests trainkit/tests -rs" in joined


def test_changed_ruff_config_escalates_to_all() -> None:
    lines = _dry_run(["changed"], changed_files="ruff.toml\n")
    joined = "\n".join(lines)
    assert "ruff check src evalkit trainkit tests" in joined
    assert ".venv/bin/pytest tests evalkit/tests trainkit/tests -rs" in joined


def test_changed_rejects_invalid_base_ref() -> None:
    env = {k: v for k, v in os.environ.items() if k != "CHECK_CHANGED_FILES"}
    env["CHECK_DRY_RUN"] = "1"
    result = subprocess.run(
        ["bash", str(SCRIPT), "changed", "refs/heads/does-not-exist-xyz"],
        cwd=REPO_ROOT,
        env=env,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 2
    assert "Unknown base ref" in result.stderr
