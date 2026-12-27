"""Check that a workstream's design documents agree with each other.

A design-only branch has no code, so no test suite says anything about it, but its pr-prep
receipt still needs a check that can fail on what the branch changed (CONA-267). This one checks
the build plan against the PVR and the A&D. It does not judge whether the design is good: that is
the reviewers' and the board's job.

Usage:
    python scripts/design_docs_check.py <workstream>

Rules, over `airdlc/context/<workstream>/`:
- PVR.md defines at least one requirement (`### R1: ...`), each id once.
- PLAN.md and AND.md come together. With neither (the define stage) only the PVR and the links
  are checked, and the output says so.
- PLAN.md defines at least one task (`**P1.2 Title**`), each id once, and each task has
  `Closes:`, `Blocked by:` and `Verify` text. A line that opens like a task but is not written
  that way (`**P1.2: Title**`, `### P1.2 Title`) fails.
- Every requirement a task closes exists, and every requirement is closed by a task that names
  it (`Closes: all` does not count: it would cover a requirement nobody planned; nor does an id
  in parentheses, such as `R4 (R3 lands in P5.4)`).
- A task is blocked only by tasks defined above it, so an unknown id or a cycle fails.
- Every resource id in PLAN.md (`rr-1`) is a row of the A&D's resource table.
- Every relative link resolves (scripts/hacp_linkcheck.py).
- Exit 0 when all hold, 1 with one line per problem, 2 on a usage error.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hacp_linkcheck

_REQUIREMENT = re.compile(r"^### (R\d+):", re.MULTILINE)
# Task ids are `[A-Z]?<phase>.<task>`, the form /design documents.
_TASK = re.compile(r"^\*\*([A-Z]?\d+\.\d+)\s", re.MULTILINE)
# A line that opens like a task but is not one: its fields would be read as the task above's.
_NOT_A_TASK = re.compile(
    r"^(?:#+\s+(?:\*\*)?([A-Z]?\d+\.\d+)\b|\*\*([A-Z]?\d+\.\d+)(?![\d\s]))",
    re.MULTILINE,
)
_HEADING = re.compile(r"^## ", re.MULTILINE)
# A field may wrap; it ends at `·`, the next bullet or a blank line.
_CLOSES = re.compile(r"Closes:((?:(?!\n\s*- |\n\s*\n)[^·])*)")
_BLOCKED = re.compile(r"Blocked by:((?:(?!\n\s*- |\n\s*\n)[^·])*)")
_ASIDE = re.compile(r"\([^)]*\)?")
_RESOURCE = re.compile(r"\brr-\d+\b")
_RESOURCE_ROW = re.compile(r"^\|\s*(rr-\d+)\s*\|", re.MULTILINE)


def _duplicates(ids: list[str]) -> list[str]:
    return sorted({i for i in ids if ids.count(i) > 1})


def _tasks(plan: str) -> list[tuple[str, str]]:
    """Return (task id, body); a body ends at the next task or `## ` heading."""
    starts = list(_TASK.finditer(plan))
    tasks = []
    for n, match in enumerate(starts):
        end = starts[n + 1].start() if n + 1 < len(starts) else len(plan)
        heading = _HEADING.search(plan, match.end(), end)
        tasks.append(
            (match.group(1), plan[match.end() : heading.start() if heading else end])
        )
    return tasks


def _field(pattern: re.Pattern[str], body: str) -> str | None:
    """Return the field's text without its parentheses: an id in an aside is not a claim."""
    match = pattern.search(body)
    return _ASIDE.sub("", match.group(1)) if match else None


def check_plan(requirements: list[str], plan: str, design: str) -> list[str]:
    """Return one line per disagreement between the plan, the requirements and the A&D."""
    tasks = _tasks(plan)
    if not tasks:
        return ["PLAN.md: no task found (`**P1.2 Title**`), so nothing can be checked"]
    problems = [
        f"PLAN.md: task {t} is defined twice"
        for t in _duplicates([t for t, _ in tasks])
    ]
    problems += [
        f"PLAN.md: {m.group(1) or m.group(2)} is not a task heading (`**P1.2 Title**`)"
        for m in _NOT_A_TASK.finditer(plan)
    ]
    closed: set[str] = set()
    above: set[str] = set()
    for task, body in tasks:
        closes, blocked = _field(_CLOSES, body), _field(_BLOCKED, body)
        if closes is None:
            problems.append(f"PLAN.md: {task} has no `Closes:`")
        else:
            ids = set(re.findall(r"\bR\d+\b", closes))
            if not ids and not re.match(r"\s*all\b", closes):
                problems.append(f"PLAN.md: {task} closes no requirement")
            problems += [
                f"PLAN.md: {task} closes {r}, which PVR.md does not define"
                for r in sorted(ids - set(requirements))
            ]
            closed |= ids
        if blocked is None:
            problems.append(f"PLAN.md: {task} has no `Blocked by:`")
        else:
            ids = set(re.findall(r"\b[A-Z]?\d+\.\d+\b", blocked))
            if not ids and not re.match(r"\s*none\b", blocked):
                problems.append(
                    f"PLAN.md: {task} is blocked by neither a task nor `none`"
                )
            problems += [
                f"PLAN.md: {task} is blocked by {b}, which is not a task above it"
                for b in sorted(ids - above)
            ]
        if not re.search(r"^- Verify\b[^:\n]*:[ \t]*\S", body, re.MULTILINE):
            problems.append(f"PLAN.md: {task} has no `- Verify` line with text")
        above.add(task)
    problems += [
        f"PLAN.md: no task closes {r}" for r in requirements if r not in closed
    ]
    rows = set(_RESOURCE_ROW.findall(design))
    problems += [
        f"PLAN.md: {r} is not a row of the A&D's resource table"
        for r in sorted(set(_RESOURCE.findall(plan)) - rows)
    ]
    return problems


def check(root: Path) -> tuple[list[str], str]:
    """Return (problems, one-line summary) for the workstream folder `root`."""
    pvr, plan, design = (root / name for name in ("PVR.md", "PLAN.md", "AND.md"))
    if not pvr.is_file():
        return [f"{pvr}: missing"], ""
    requirements = _REQUIREMENT.findall(pvr.read_text(encoding="utf-8"))
    problems = [f"PVR.md: {r} is defined twice" for r in _duplicates(requirements)]
    if not requirements:
        problems.append("PVR.md: no requirement found (`### R1: ...`)")
    problems += [
        f"{md}: dangling link `{target}`"
        for md, target, _ in hacp_linkcheck.check([root])
    ]
    summary = f"{len(requirements)} requirements"
    if plan.is_file() != design.is_file():
        problems.append("PLAN.md and AND.md must come together; one is missing")
    elif not plan.is_file():
        summary += ", PLAN-ABSENT (define stage: no plan to check)"
    else:
        text = plan.read_text(encoding="utf-8")
        problems += check_plan(requirements, text, design.read_text(encoding="utf-8"))
        summary += f" closed by {len(_tasks(text))} plan tasks"
    return problems, summary


def main(argv: list[str]) -> int:
    if len(argv) != 2 or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*", argv[1]):
        print("usage: design_docs_check.py <workstream>", file=sys.stderr)
        return 2
    problems, summary = check(Path("airdlc/context") / argv[1])
    for problem in problems:
        print(problem)
    if problems:
        print(f"design-docs: {argv[1]}: {len(problems)} problem(s)", file=sys.stderr)
        return 1
    print(f"design-docs: {argv[1]}: {summary}, every relative link resolves")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
