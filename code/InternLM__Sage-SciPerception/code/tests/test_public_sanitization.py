"""Verify tracked repository files contain no local paths, credentials, or private keys."""

from pathlib import Path
import subprocess

REPO_ROOT = Path(__file__).resolve().parents[1]
SELF_PATH = Path(__file__).resolve()

FORBIDDEN_PATTERNS = (
    "/Users/",
    "/home/",
    "/mnt/",
    ".credentials",
    "file://",
    "BEGIN PRIVATE KEY",
)


def test_tracked_text_files_pass_public_hygiene() -> None:
    raw = subprocess.check_output(["git", "ls-files", "-z"], cwd=REPO_ROOT)
    tracked = [Path(REPO_ROOT, entry.decode("utf-8")) for entry in raw.split(b"\x00") if entry]
    assert tracked

    violations: list[str] = []
    for path in tracked:
        if path.resolve() == SELF_PATH or not path.is_file():
            continue
        data = path.read_bytes()
        if b"\x00" in data:
            continue
        text = data.decode("utf-8", errors="ignore")
        for pattern in FORBIDDEN_PATTERNS:
            if pattern in text:
                violations.append(f"{path.relative_to(REPO_ROOT)}: matched {pattern!r}")

    assert not violations, "Public hygiene violations found in tracked files:\n" + "\n".join(violations)
