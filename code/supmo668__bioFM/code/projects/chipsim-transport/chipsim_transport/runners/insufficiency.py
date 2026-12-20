"""Insufficiency findings — the only thing that can authorise a Vertex leg.

The board's envelope: molab first, and a leg escalates to Vertex AI only after a
*measured, ledger-recorded* insufficiency finding of one of three kinds:

* **fit** — the model or batch exceeds 32 GB VRAM at batch size 1, after the
  standard memory reductions;
* **finish** — projected wall clock for the leg on molab exceeds 12 h, or a
  session limit truncates it and checkpoint-resume cannot carry it;
* **availability** — the runner is genuinely down, or quota is refused.

Cost is never one of them.

**Why findings live in `ledger.md` and are parsed back out of it, rather than
being a Python object someone constructs.** The envelope's real requirement is
not "a finding exists" but "a human-readable, reviewable record of the finding
exists before the money is spent". If the policy accepted a finding object, an
implementer under deadline could construct one inline and escalate; because the
policy only ever reads the ledger, escalating requires *writing a row in a file
the board reads*. The mechanism and the audit trail are the same act.

**Malformed rows raise.** A row with an unknown leg, an unknown kind or an
unparseable timestamp is an error, not something to skip. Skipping would read as
"no finding", which silently changes which runner is selected -- and silence in
exactly this place is what the whole arrangement exists to prevent.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from datetime import datetime
from enum import StrEnum
from pathlib import Path

from chipsim_transport.runners.base import GpuLeg


class InsufficiencyError(ValueError):
    """A finding row could not be parsed, or is not a valid finding."""


class FindingKind(StrEnum):
    FIT = "fit"
    FINISH = "finish"
    AVAILABILITY = "availability"


#: The ledger section findings live under.
FINDINGS_HEADING = "## Insufficiency findings"

#: Column order of a finding row: | leg | kind | measured_at | evidence |
_ROW = re.compile(r"^\|(?P<cells>.*)\|\s*$")


@dataclass(frozen=True)
class InsufficiencyFinding:
    """One measured reason a leg cannot run on molab."""

    leg: GpuLeg
    kind: FindingKind
    evidence: str
    measured_at: datetime

    def __post_init__(self) -> None:
        if not self.evidence or not self.evidence.strip():
            raise InsufficiencyError(
                f"finding for {self.leg} has no evidence. A finding without its "
                "measurement is an assertion, and an assertion cannot authorise spend"
            )

    def to_row(self) -> str:
        evidence = self.evidence.replace("|", "\\|").replace("\n", " ")
        return f"| {self.leg.value} | {self.kind.value} | {self.measured_at.isoformat()} | {evidence} |"


def parse_findings(ledger: Path) -> list[InsufficiencyFinding]:
    """Read every finding from the ledger's findings section.

    An absent file or an absent section means no findings -- which is the safe
    direction, since no findings means molab for every leg.

    Raises:
        InsufficiencyError: a row under the heading is malformed.
    """
    ledger = Path(ledger)
    if not ledger.is_file():
        return []

    lines = ledger.read_text(encoding="utf-8").splitlines()
    try:
        start = next(i for i, line in enumerate(lines) if line.strip() == FINDINGS_HEADING)
    except StopIteration:
        return []

    findings: list[InsufficiencyFinding] = []
    for raw in lines[start + 1 :]:
        line = raw.strip()
        if line.startswith("## "):
            break
        if not line.startswith("|"):
            continue

        match = _ROW.match(line)
        if match is None:
            # Starts with "|" but does not close. Malformed, and it must raise
            # for the same reason every other malformed row does: silently
            # ignoring it reads as "no finding", which changes which runner is
            # selected without saying so.
            raise InsufficiencyError(
                f"malformed finding row in {ledger}: row opens with '|' but does not "
                f"close with one: {line!r}"
            )

        # Split on unescaped pipes only. `to_row` escapes a pipe inside evidence
        # as '\|', so splitting on a raw '|' would count those as cell
        # separators and reject a row this module's own writer produced. The
        # escape is undone per-cell in `_parse_row`.
        cells = [c.strip() for c in re.split(r"(?<!\\)\|", match.group("cells"))]
        if len(cells) != 4:
            # Header and separator rows have the right shape; skip those two
            # specifically, and complain about anything else.
            if _is_table_furniture(cells):
                continue
            raise InsufficiencyError(
                f"malformed finding row in {ledger}: expected 4 cells "
                f"(leg | kind | measured_at | evidence), got {len(cells)}: {line!r}"
            )
        if _is_table_furniture(cells):
            continue
        findings.append(_parse_row(cells, ledger=ledger, line=line))

    return findings


def _is_table_furniture(cells: list[str]) -> bool:
    joined = "".join(cells).replace(" ", "")
    if set(joined) <= set("-:") and joined:
        return True
    return [c.lower() for c in cells[:2]] == ["leg", "kind"]


def _parse_row(cells: list[str], *, ledger: Path, line: str) -> InsufficiencyFinding:
    leg_s, kind_s, when_s, evidence = cells
    try:
        leg = GpuLeg(leg_s)
    except ValueError as exc:
        raise InsufficiencyError(
            f"unknown leg {leg_s!r} in {ledger}. Valid legs: "
            f"{[m.value for m in GpuLeg]}. Row: {line!r}"
        ) from exc
    try:
        kind = FindingKind(kind_s)
    except ValueError as exc:
        raise InsufficiencyError(
            f"unknown finding kind {kind_s!r} in {ledger}. Valid kinds: "
            f"{[m.value for m in FindingKind]} -- note that cost is deliberately "
            f"not among them. Row: {line!r}"
        ) from exc
    try:
        measured_at = datetime.fromisoformat(when_s)
    except ValueError as exc:
        raise InsufficiencyError(
            f"unparseable timestamp {when_s!r} in {ledger}; expected ISO-8601. Row: {line!r}"
        ) from exc

    return InsufficiencyFinding(
        leg=leg,
        kind=kind,
        evidence=evidence.replace("\\|", "|"),
        measured_at=measured_at,
    )


def append_finding(ledger: Path, finding: InsufficiencyFinding) -> None:
    """Append a finding to the ledger, creating the section if needed."""
    ledger = Path(ledger)
    text = ledger.read_text(encoding="utf-8") if ledger.is_file() else ""

    if FINDINGS_HEADING not in text:
        text = text.rstrip("\n") + (
            f"\n\n{FINDINGS_HEADING}\n\n"
            "<!-- Written by chipsim_transport.runners.insufficiency. A leg escalates\n"
            "     from molab to Vertex AI only with a row here, naming the measurement\n"
            "     behind it. Cost is never a finding kind. -->\n\n"
            "| leg | kind | measured_at | evidence |\n"
            "|---|---|---|---|\n"
        )

    ledger.write_text(text.rstrip("\n") + "\n" + finding.to_row() + "\n", encoding="utf-8")
