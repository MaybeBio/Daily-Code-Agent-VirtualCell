"""Read the staged findings ledgers without editing them (U-005, U-006).

The seven ledgers under ``airdlc/context/lung-on-chipsim/findings-staging/`` arrive byte-identical
from ``origin/lung-on-chipsim-staging``. Each carries its own ratification status in its front
matter (``status:``, ``exploratory:``). This module parses that status and, for the roster
re-audit, the per-row evidence bar the ledger assigns; it never rewrites a ledger.

Every file is opened read-only. Nothing here holds a biological value: the bars and the ruled
count are whatever the ledger says at build time.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Literal

import yaml

Ratification = Literal["ratified", "partly_ratified", "unratified"]

#: Repository-relative directory of the staged ledgers.
LEDGER_DIR = Path("airdlc/context/lung-on-chipsim/findings-staging")

#: The roster re-audit ledger the evidence-bar table is read from.
REAUDIT_LEDGER = LEDGER_DIR / "2026-11-02-roster-26-reaudit.md"

#: Repository-relative roster the re-audit rows are checked against.
ROSTER_PATH = Path("projects/lung-on-chipsim/configs/poc_compounds.yaml")

#: The three bars, named as the manuscript prints them. Keyed by the re-audit's section number.
BAR_MEASURED = "measured target-site exposure"
BAR_NOT_TARGET_SITE = "relevant, no target-site measurement"
BAR_WRONG_SOURCE = "wrong source (species or subject mismatch)"
_SECTION_BARS: dict[str, str] = {
    "2": BAR_MEASURED,
    "3": BAR_WRONG_SOURCE,
    "4": BAR_NOT_TARGET_SITE,
}

_FRONT_MATTER = re.compile(r"\A---[ \t]*\n(.*?)\n---[ \t]*(?:\n|\Z)", re.DOTALL)
_SECTION_HEADING = re.compile(r"^##\s+(\d+)\s*·", re.MULTILINE)
_SUBSECTION_HEADING = re.compile(r"^###\s", re.MULTILINE)
_TABLE_ROW = re.compile(r"^\|\s*([^|]+?)\s*\|\s*`([^`]+)`\s*\|")
#: A wrong-source paragraph opens ``**Compound — `doi`.**``.
_BOLD_ENTRY = re.compile(r"^\*\*([^*`]+?)\s+[—-]+\s+`([^`]+)`\.?\*\*", re.MULTILINE)
#: The ruled count sentence: ``... the count stands at 6.`` (bold or not).
_RULED_COUNT = re.compile(r"the count stands at\s+\**(\d+)\**", re.IGNORECASE)
#: The section-0 headline: ``6 of 26 survive``.
_HEADLINE = re.compile(r"^##\s+0\s*·.*?\b(\d+)\s+of\s+(\d+)\b", re.MULTILINE)


@dataclass(frozen=True)
class Ledger:
    """One staged ledger and the status it declares about itself."""

    path: Path
    slug: str
    ratification: Ratification
    exploratory: bool
    status_text: str


@dataclass(frozen=True)
class EvidenceBarRow:
    """One roster row as the re-audit ledger classifies it (a DRAFTED, unratified verdict)."""

    compound: str
    doi: str
    bar: str
    defect: bool


_TOP_KEY = re.compile(r"^([A-Za-z_][A-Za-z0-9_-]*):(?:[ \t]+(.*))?$")


def _front_matter(path: Path) -> dict[str, str]:
    """The front matter as ``key -> text``.

    The ledgers are carried byte-identical and their front matter is not strict YAML (a value may
    hold ``: ``), so it is read as top-level ``key: value`` lines, each followed by indented
    continuation lines, rather than by a YAML loader that would refuse it. A ``>``/``|`` block
    marker is dropped; continuation lines are joined by single spaces.
    """
    text = Path(path).read_text(encoding="utf-8")
    match = _FRONT_MATTER.match(text)
    if match is None:
        raise ValueError(f"{path}: no front matter; a ledger must declare its own status")
    out: dict[str, list[str]] = {}
    current: str | None = None
    for line in match.group(1).splitlines():
        if not line.strip():
            continue
        if line[0] in " \t":
            if current is None:
                raise ValueError(f"{path}: front matter starts with an indented line")
            out[current].append(line.strip())
            continue
        key = _TOP_KEY.match(line)
        if key is None:
            raise ValueError(f"{path}: front-matter line is not `key: value`: {line!r}")
        current = key.group(1)
        value = (key.group(2) or "").strip()
        out[current] = [] if value in (">", "|", ">-", "|-") else [value]
    return {k: " ".join(v).strip() for k, v in out.items()}


#: A negated ``RATIFIED``/``RULED`` ("not ratified", "NOT YET RULED", "awaiting RULED decision")
#: is no ratification; it is removed before the positive words are looked for.
_NEGATED_RATIFICATION = re.compile(
    r"\b(?:NOT|NO|NEVER|PENDING|AWAITING|YET\s+TO\s+BE)\b(?:\s+YET)?(?:\s+BEEN)?\s+(?:RATIFIED|RULED)\b"
)


def classify_status(status: str) -> Ratification:
    """Read a ledger's own ``status`` text into one of three states.

    ``UNRATIFIED`` alone is unratified; ``UNRATIFIED`` beside a ``RATIFIED``/``RULED`` part is
    partly ratified; a ``RATIFIED`` or ``RULED`` status with no unratified part is ratified.
    A status naming neither (``DRAFTED``, say) is unratified: ratification is never implied, and a
    negated ``RATIFIED``/``RULED`` (``not ratified``, ``NOT YET RULED``) counts as neither.
    """
    upper = " ".join(status.split()).upper()
    has_unratified = "UNRATIFIED" in upper
    rest = _NEGATED_RATIFICATION.sub(" ", upper.replace("UNRATIFIED", ""))
    has_ratified = bool(re.search(r"\bRATIFIED\b|\bRULED\b", rest))
    if has_unratified and has_ratified:
        return "partly_ratified"
    if has_ratified:
        return "ratified"
    return "unratified"


def load_ledger(path: Path) -> Ledger:
    """Parse one ledger's front matter; refuse a ledger with no ``status``."""
    path = Path(path)
    doc = _front_matter(path)
    status = doc.get("status")
    if status is None or not str(status).strip():
        raise ValueError(f"{path}: front matter has no `status`; refusing to infer one")
    status_text = " ".join(str(status).split())
    declared = doc.get("ratification")
    if declared is not None:
        if declared not in ("ratified", "partly_ratified", "unratified"):
            raise ValueError(f"{path}: unknown `ratification` value {declared!r}")
        ratification: Ratification = declared
    else:
        ratification = classify_status(status_text)
    flag = doc.get("exploratory", "").strip().lower() in ("true", "yes")
    exploratory = flag or "EXPLORATORY" in status_text.upper()
    return Ledger(
        path=path,
        slug=path.stem,
        ratification=ratification,
        exploratory=exploratory,
        status_text=status_text,
    )


def load_ledgers(directory: Path) -> tuple[Ledger, ...]:
    """Every ``*.md`` ledger in ``directory``, sorted by file name."""
    directory = Path(directory)
    if not directory.is_dir():
        raise ValueError(f"{directory}: ledger directory does not exist")
    return tuple(load_ledger(p) for p in sorted(directory.glob("*.md")))


def _sections(text: str) -> dict[str, str]:
    """``## N · ...`` sections by number. A ``###`` subsection stays inside its section, but
    only the part before the first ``###`` is read for rows (sub-sections are commentary)."""
    out: dict[str, str] = {}
    marks = list(_SECTION_HEADING.finditer(text))
    for i, mark in enumerate(marks):
        end = marks[i + 1].start() if i + 1 < len(marks) else len(text)
        body = text[mark.end() : end]
        sub = _SUBSECTION_HEADING.search(body)
        out[mark.group(1)] = body[: sub.start()] if sub else body
    return out


def _clean_name(raw: str) -> str:
    return raw.replace("*", "").strip()


def _rows_in(body: str, bar: str) -> list[EvidenceBarRow]:
    rows: list[EvidenceBarRow] = []
    defect = bar == BAR_WRONG_SOURCE
    for line in body.splitlines():
        match = _TABLE_ROW.match(line)
        if match and not set(match.group(1)) <= set("-: "):
            rows.append(EvidenceBarRow(_clean_name(match.group(1)), match.group(2), bar, defect))
    for match in _BOLD_ENTRY.finditer(body):
        rows.append(EvidenceBarRow(_clean_name(match.group(1)), match.group(2), bar, defect))
    return rows


def _roster_names(reaudit: Path) -> list[str] | None:
    """The roster's public names, found by walking up from the ledger to the repository root."""
    for parent in Path(reaudit).resolve().parents:
        candidate = parent / ROSTER_PATH
        if candidate.is_file():
            doc = yaml.safe_load(candidate.read_text(encoding="utf-8")) or {}
            return [str((e or {}).get("name") or "").strip() for e in doc.get("compounds") or []]
    return None


def ruled_measured_count(reaudit: Path) -> int:
    """The measured-target-site count as RULED (the ledger's own "the count stands at N")."""
    text = Path(reaudit).read_text(encoding="utf-8")
    match = _RULED_COUNT.search(text)
    if match is None:
        raise ValueError(f"{reaudit}: no ruled count ('the count stands at N') found")
    return int(match.group(1))


def evidence_bar_rows(reaudit: Path, roster: list[str] | None = None) -> tuple[EvidenceBarRow, ...]:
    """The roster rows of the re-audit ledger, one per compound, each with its bar.

    Refuses (raises ``ValueError`` naming the cause) unless every roster compound appears exactly
    once and the measured-target-site count equals the ratified claim.

    ``roster`` (public names) defaults to the tracked roster found above the ledger; when no
    roster can be found the ledger's own headline total ("N of M") is the cross-check instead.
    """
    reaudit = Path(reaudit)
    text = reaudit.read_text(encoding="utf-8")
    sections = _sections(text)
    rows: list[EvidenceBarRow] = []
    for number, bar in _SECTION_BARS.items():
        if number not in sections:
            raise ValueError(f"{reaudit}: section {number} ({bar}) not found")
        found = _rows_in(sections[number], bar)
        if not found:
            raise ValueError(f"{reaudit}: section {number} ({bar}) lists no rows")
        rows.extend(found)

    seen: dict[str, int] = {}
    for row in rows:
        seen[row.compound.casefold()] = seen.get(row.compound.casefold(), 0) + 1
    duplicated = sorted(name for name, n in seen.items() if n > 1)
    if duplicated:
        raise ValueError(f"{reaudit}: compound(s) classified more than once: {duplicated}")

    names = roster if roster is not None else _roster_names(reaudit)
    if names is not None:
        wanted = {n.casefold() for n in names}
        missing = sorted(n for n in names if n.casefold() not in seen)
        extra = sorted(r.compound for r in rows if r.compound.casefold() not in wanted)
        if missing or extra:
            raise ValueError(
                f"{reaudit}: rows do not match the roster one-to-one; "
                f"missing {missing}, not in roster {extra}"
            )
    else:
        headline = _HEADLINE.search(text)
        if headline is None or int(headline.group(2)) != len(rows):
            raise ValueError(
                f"{reaudit}: {len(rows)} rows parsed and no roster to check them against"
            )

    measured = sum(1 for r in rows if r.bar == BAR_MEASURED)
    ruled = ruled_measured_count(reaudit)
    if measured != ruled:
        raise ValueError(
            f"{reaudit}: {measured} rows at the measured-target-site bar, but the ruled count is "
            f"{ruled}"
        )
    return tuple(sorted(rows, key=lambda r: r.compound.casefold()))
