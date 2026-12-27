"""Fail when a path filter in a GitHub workflow matches no tracked file.

A `paths:` entry that matches nothing never triggers its workflow, and nothing reports it: the
check simply stops running. Moving or renaming a folder does exactly that to every filter naming
the old path (CONA-266 moved `workstreams/` to `airdlc/context/`).

Usage:
    python scripts/ci_path_filters_check.py

Rules, over every `.github/workflows/*.yml` and `*.yaml`, run from the repository root:
- Every `paths` and `paths-ignore` entry of every event matches at least one tracked file. A `!`
  entry is matched without its `!`. A filter listed in ABSENT_BY_DESIGN may match nothing.
- `*` stops at a `/`; `**` does not; `?` makes the character before it optional; `+` repeats it;
  `[...]` is a character class; a backslash makes the next character literal. This is GitHub's
  filter syntax, not the shell's.
- A repository with no workflow, or workflows with no path filter at all, fails: the check would
  have looked at nothing.
- Exit 0 when every filter matches, 1 with one line per filter that does not.
"""

from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

import yaml

WORKFLOWS = Path(".github/workflows")

# Filters that match nothing on purpose, exactly as written in the workflow -> why.
ABSENT_BY_DESIGN = {
    "tests/sealed/organ-chip-sim/**": "the sealed suite is only on test/organ-chip-sim-sealed "
    "(CONA-292); the filter starts the workflow if it ever reaches another branch",
}


def filter_regex(pattern: str) -> re.Pattern[str]:
    """Translate one GitHub path filter into a regular expression for a whole path."""
    out: list[str] = []
    i = 0
    while i < len(pattern):
        char = pattern[i]
        if pattern.startswith("**/", i) and (i == 0 or pattern[i - 1] == "/"):
            out.append("(?:.*/)?")
            i += 3
            continue
        if pattern.startswith("**", i):
            out.append(".*")
            i += 2
            continue
        if char == "*":
            out.append("[^/]*")
        elif char in "?+":
            out.append(char)
        elif char == "[" and "]" in pattern[i:]:
            end = pattern.index("]", i)
            out.append(pattern[i : end + 1])
            i = end
        elif char == "\\" and i + 1 < len(pattern):
            i += 1
            out.append(re.escape(pattern[i]))
        else:
            out.append(re.escape(char))
        i += 1
    return re.compile("".join(out))


def workflow_filters(text: str) -> list[tuple[str, str]]:
    """Return (event.key, pattern) for every path filter in one workflow file."""
    workflow = yaml.safe_load(text) or {}
    # YAML 1.1 reads a bare `on` key as True.
    events = workflow.get("on", workflow.get(True))
    if not isinstance(events, dict):
        return []
    return [
        (f"{event}.{key}", str(pattern))
        for event, settings in events.items()
        if isinstance(settings, dict)
        for key in ("paths", "paths-ignore")
        for pattern in settings.get(key) or []
    ]


def dead_filters(
    workflows: dict[str, str], tracked: list[str]
) -> tuple[list[str], int]:
    """Return (one line per filter that matches no tracked path, number of filters read)."""
    dead: list[str] = []
    count = 0
    matched: dict[str, bool] = {}
    for name, text in sorted(workflows.items()):
        for where, pattern in workflow_filters(text):
            count += 1
            bare = pattern.removeprefix("!")
            if bare not in matched:
                regex = filter_regex(bare)
                matched[bare] = any(regex.fullmatch(path) for path in tracked)
            if not matched[bare] and pattern not in ABSENT_BY_DESIGN:
                dead.append(f"{name}: {where}: {pattern!r} matches no tracked file")
    return dead, count


def main() -> int:
    """Check every workflow of the repository in the current directory."""
    files = sorted([*WORKFLOWS.glob("*.yml"), *WORKFLOWS.glob("*.yaml")])
    tracked = subprocess.run(
        ["git", "ls-files", "-z"], capture_output=True, text=True, check=True
    ).stdout.split("\0")
    dead, count = dead_filters(
        {str(f): f.read_text(encoding="utf-8") for f in files},
        [p for p in tracked if p],
    )
    if not count:
        print(f"no path filter found under {WORKFLOWS}: nothing was checked")
        return 1
    for line in dead:
        print(line)
    if dead:
        print(f"{len(dead)} of {count} path filters match no tracked file")
        return 1
    print(
        f"{count} path filters in {len(files)} workflows, each matches a tracked file "
        "or is listed as absent by design"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
