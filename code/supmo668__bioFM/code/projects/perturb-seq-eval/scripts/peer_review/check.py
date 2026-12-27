#!/usr/bin/env python3
"""Peer-review deliverable checker (C9 of airdlc/context/perturb-seq-peer-review/AND.md).

    check.py <deliverable> [--root DIR] [--pr-dir DIR] [--approvals FILE] [--today YYYY-MM-DD]
             [--pdf FILE] [--zip FILE]

Deliverables: lock, venues, review, changes, citations, caltech, anon, supplement, package,
evidence, all.
Exit 0 when the deliverable meets its contract; exit 1 with one line per violation on stdout.
A named deliverable whose file is missing fails; `all` skips deliverables whose file is absent and
always runs the lock check and the commit rule of `changes` (T2.3). `anon`, `package` and `evidence`
read the chosen venue (venues.yaml): `all` runs `anon` once the package manuscript exists and the venue
is double-blind, `package` once the package directory exists, `evidence` once its index exists.
`--pdf` (for `anon`, used by scripts/paper/build_anon.py) reads that PDF instead of the package's.
`supplement` checks the anonymised supplementary ZIP (`--zip`, default build/supplement/
supplementary.zip, built by scripts/paper/build_supplement.py) with the terms `anon` uses; `all`
runs it only when `--zip` names the ZIP (a local build left in build/ is not read).
"""

from __future__ import annotations

import argparse
import ast
import bz2
import datetime as dt
import gzip
import hashlib
import io
import json
import lzma
import re
import shutil
import subprocess
import sys
import unicodedata
import zipfile
import zlib
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import Any
from urllib.parse import urlsplit

import yaml

PROJECT_REL = "projects/perturb-seq-eval"
PR_REL = "paper/peer_review"
APPROVALS_REL = "airdlc/context/perturb-seq-peer-review/approvals.md"
BASE_TAG = "v0.6.3"

# AND.md, "lock check": no change against v0.6.3 under these project-relative paths.
LOCKED_PATHS = (
    "paper/PREREGISTRATION.md",
    "artifacts/v0.6.0/",
    "configs/runs/",
    "scripts/paper/fill_v060_numbers.py",
    "scripts/paper/fill_v060_exploratory.py",
    "scripts/paper/make_v060_figures.py",
    "paper/sections/generated_numbers.tex",
    "paper/sections/generated_exploratory.tex",
)
# Changes to a locked file that a ruling allows, each pinned by git blob hash: path -> (blob at
# BASE_TAG, the one other blob allowed, ruling). Any other content of the file is a violation.
RULED_LOCK_CHANGES = {
    "scripts/paper/fill_v060_numbers.py": (
        "abe839485a5954287c691c2dfc182851262004a2",
        "5b0c151c3f2bae1951ce2f33667fad99e6ad655c",
        "CONA-294: the default folder of the two archive manifests follows the move to airdlc/",
    ),
}
# The reproduction tests may change an expected string but may not lose an assert (T2.2).
REPRODUCTION_TESTS = (
    "tests/test_fill_v060_numbers.py",
    "tests/test_fill_v060_exploratory.py",
)

# T0.1: the PVR "No answer" rule covers K1, K1b, K2, K3 and K4, not K5.
STOPPABLE_CARDS = ("K1", "K1b", "K2", "K3", "K4")
NO_ANSWER_DAYS = 14
NOT_READ = "not read"


@dataclass
class Ctx:
    root: Path
    project: Path
    pr_dir: Path
    approvals: Path
    today: dt.date
    pdf: Path | None = None  # `anon --pdf`: the PDF T4.3 reads instead of the package manuscript
    zip: Path | None = None  # `supplement --zip`: the ZIP to read instead of the default build

    def rel(self, path: Path) -> str:
        try:
            return str(path.relative_to(self.root))
        except ValueError:
            return str(path)


# ---------------------------------------------------------------- shared helpers


def parse_date(value: Any) -> dt.date | None:
    if isinstance(value, dt.datetime):
        return value.date()
    if isinstance(value, dt.date):
        return value
    if isinstance(value, str):
        try:
            return dt.date.fromisoformat(value.strip())
        except ValueError:
            return None
    return None


def parse_datetime(value: Any) -> dt.datetime | None:
    """A UTC time. A date with no time is midnight UTC whether it is quoted or not (CR2)."""
    if isinstance(value, dt.datetime):
        return value if value.tzinfo else value.replace(tzinfo=dt.timezone.utc)
    if isinstance(value, dt.date):
        return dt.datetime(value.year, value.month, value.day, tzinfo=dt.timezone.utc)
    if isinstance(value, str):
        try:
            v = dt.datetime.fromisoformat(value.strip().replace("Z", "+00:00"))
        except ValueError:
            return None
        return v if v.tzinfo else v.replace(tzinfo=dt.timezone.utc)
    return None


def filled(value: Any) -> bool:
    if value is None:
        return False
    if isinstance(value, str):
        return value.strip() != ""
    if isinstance(value, (list, dict)):
        return len(value) > 0
    return True


def load_yaml(path: Path) -> tuple[Any, list[str]]:
    try:
        return yaml.safe_load(path.read_text()), []
    except yaml.YAMLError as exc:
        return None, [f"{path.name}: not valid YAML ({exc.__class__.__name__})"]


def check_stopped(stopped: Any, where: str, cards: tuple[str, ...] = STOPPABLE_CARDS) -> list[str]:
    """T0.1: a `stopped` item stands in for a card answer only with `card`, `raised` and
    `since`, `since` at least 14 days after `raised`, and only for K1, K1b, K2, K3 or K4;
    `cards` narrows it to the card that asks for this field (K1 for `chosen`, K2 for a
    blocking finding's acceptance)."""
    if not isinstance(stopped, dict):
        return [f"{where}: stopped must be a mapping with card, raised and since"]
    errs: list[str] = []
    card = stopped.get("card")
    if card not in STOPPABLE_CARDS or card not in cards:
        errs.append(f"{where}: stopped card {card!r} is not one of {', '.join(cards)}")
    raised, since = parse_date(stopped.get("raised")), parse_date(stopped.get("since"))
    if raised is None:
        errs.append(f"{where}: stopped needs a raised date (YYYY-MM-DD)")
    if since is None:
        errs.append(f"{where}: stopped needs a since date (YYYY-MM-DD)")
    if raised and since and (since - raised).days < NO_ANSWER_DAYS:
        errs.append(
            f"{where}: stopped since {since} is {(since - raised).days} days after raised "
            f"{raised}; the No-answer rule needs {NO_ANSWER_DAYS}"
        )
    return errs


def approval_rows(path: Path) -> dict[int, list[str]]:
    """Rows of an approvals.md table, keyed by row number; each value is the row's cells."""
    rows: dict[int, list[str]] = {}
    if not path.is_file():
        return rows
    for line in path.read_text().splitlines():
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if line.lstrip().startswith("|") and cells and cells[0].isdigit():
            rows[int(cells[0])] = cells
    return rows


def is_row(value: Any, rows: dict[int, list[str]]) -> bool:
    """An approvals row reference: an integer (not a bool) that is a row of the log."""
    return type(value) is int and value in rows


def stray_stopped(doc: Any, allowed: Callable[[tuple], bool], name: str) -> list[str]:
    """CR5: a `stopped` item stands only on a card answer's field; one anywhere else fails."""
    errs: list[str] = []

    def walk(node: Any, path: tuple) -> None:
        if isinstance(node, dict):
            if "stopped" in node and not allowed(path):
                where = ".".join(str(p) for p in path) or "top level"
                errs.append(f"{name}: stopped at {where} is not a card answer's field (T0.1, CR5)")
            for k, v in node.items():
                walk(v, (*path, k))
        elif isinstance(node, list):
            for i, v in enumerate(node):
                walk(v, (*path, i))

    walk(doc, ())
    return errs


# ---------------------------------------------------------------- lock check (T2.4, T2.2)


def _git(ctx: Ctx, *args: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        ["git", "-C", str(ctx.root), *args], capture_output=True, text=True, check=False
    )


def _assert_counts(source: str) -> dict[str, int]:
    counts: dict[str, int] = {}
    for node in ast.walk(ast.parse(source)):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            counts[node.name] = sum(isinstance(n, ast.Assert) for n in ast.walk(node))
    return counts


def _ruled_lock_change(ctx: Ctx, prefix: str, path: str) -> bool:
    """True when the locked file differs from BASE_TAG by exactly a ruled change: in the commit
    and in the working tree it has the ruled blob, and BASE_TAG has the pinned one."""
    ruled = RULED_LOCK_CHANGES.get(path.removeprefix(f"{prefix}/"))
    if ruled is None or not (ctx.root / path).is_file():
        return False
    before = _git(ctx, "rev-parse", "--verify", "--quiet", f"{BASE_TAG}:{path}").stdout.strip()
    head = _git(ctx, "rev-parse", "--verify", "--quiet", f"HEAD:{path}").stdout.strip()
    now = _git(ctx, "hash-object", "--", path).stdout.strip()
    return (before, head, now) == (ruled[0], ruled[1], ruled[1])


def check_lock(ctx: Ctx) -> list[str]:
    if _git(ctx, "rev-parse", "--verify", "--quiet", f"{BASE_TAG}^{{commit}}").returncode:
        return [f"lock: base tag {BASE_TAG} not found; the lock check cannot run"]
    prefix = ctx.project.relative_to(ctx.root).as_posix()
    specs = [f"{prefix}/{p}" for p in LOCKED_PATHS]
    errs: list[str] = []
    changed = _git(ctx, "diff", "--name-only", BASE_TAG, "--", *specs).stdout.split()
    untracked = _git(ctx, "ls-files", "--others", "--exclude-standard", "--", *specs).stdout
    for path in sorted(set(changed) | set(untracked.split())):
        if _ruled_lock_change(ctx, prefix, path):
            continue
        errs.append(f"lock: {path} changed against {BASE_TAG} (locked path)")
    for rel in REPRODUCTION_TESTS:
        path = ctx.project / rel
        old = _git(ctx, "show", f"{BASE_TAG}:{prefix}/{rel}")
        if old.returncode:
            continue
        if not path.is_file():
            errs.append(f"lock: {prefix}/{rel} deleted (reproduction test)")
            continue
        try:
            before, after = _assert_counts(old.stdout), _assert_counts(path.read_text())
        except SyntaxError as exc:
            errs.append(f"lock: {prefix}/{rel} does not parse ({exc.msg}, line {exc.lineno})")
            continue
        for fn, n in sorted(before.items()):
            if after.get(fn, 0) < n:
                errs.append(
                    f"lock: {prefix}/{rel}::{fn} has {after.get(fn, 0)} asserts, {n} at {BASE_TAG}"
                )
    return errs


# ---------------------------------------------------------------- captures (T3.1, T5.1)


def https_host(url: Any) -> str | None:
    if not isinstance(url, str):
        return None
    try:
        parts = urlsplit(url.strip())
        host = parts.hostname
    except ValueError:  # e.g. an unclosed IPv6 bracket: not a usable URL
        return None
    if parts.scheme != "https" or not host or "@" in parts.netloc:
        return None
    return host.lower()


def host_in(host: str, domains: list[str]) -> bool:
    return any(host == d or host.endswith("." + d) for d in domains)


def check_capture(ctx: Ctx, cap: Any, where: str, domains: list[str] | None = None) -> list[str]:
    """A capture is {url, captured_at, file, sha256}: the file exists under the PR dir and its
    sha256 matches; with `domains`, the URL's host is one of them or a subdomain of one."""
    if not isinstance(cap, dict):
        return [f"{where}: capture is {cap!r}, not {{url, captured_at, file, sha256}}"]
    errs: list[str] = []
    host = https_host(cap.get("url"))
    if host is None:
        errs.append(f"{where}: url must be https://")
    elif domains is not None and not host_in(host, domains):
        errs.append(f"{where}: url host {host} is not one of the venue's domains {domains}")
    if parse_datetime(cap.get("captured_at")) is None:
        errs.append(f"{where}: captured_at must be a UTC ISO 8601 time")
    rel = cap.get("file")
    path = ctx.pr_dir / rel if isinstance(rel, str) and rel else None
    if path is None or not path.is_file() or not path.resolve().is_relative_to(ctx.pr_dir):
        errs.append(f"{where}: capture file {rel!r} not found under {ctx.rel(ctx.pr_dir)}")
    elif hashlib.sha256(path.read_bytes()).hexdigest() != str(cap.get("sha256", "")).lower():
        errs.append(f"{where}: sha256 of {rel} does not match")
    return errs


# ---------------------------------------------------------------- venues (R3: T3.1 to T3.6)

VENUE_FIELDS = (
    "slug", "name", "domains", "type", "fit", "fee", "prior_publication",
    "prior_publication_source", "preprint_policy", "anonymised_copy_with_public_version",
    "first_decision_time", "next_deadline", "indexing", "blind", "proof",
)  # fmt: skip
MIN_SHORTLIST = 5


def _not_read_fields(value: Any, path: str = "") -> list[str]:
    if isinstance(value, str) and value.strip().lower() == NOT_READ:
        return [path]
    if isinstance(value, dict):
        return [p for k, v in value.items() for p in _not_read_fields(v, f"{path}.{k}".strip("."))]
    if isinstance(value, list):
        return [p for i, v in enumerate(value) for p in _not_read_fields(v, f"{path}[{i}]")]
    return []


def _venue_errors(ctx: Ctx, v: dict, where: str) -> tuple[list[str], list[str]]:
    """(why a shortlist venue does not count (T3.1), why it may not be shortlisted at all (T3.2,
    T3.5, T3.6)). A venue that does not count is a failure only when fewer than five count or
    when it is the chosen venue; one that may not be shortlisted always is."""
    errs = [f"{where}: {f} is empty" for f in VENUE_FIELDS if not filled(v.get(f))]
    barred: list[str] = []
    domains = v.get("domains")
    if not isinstance(domains, list) or not all(isinstance(d, str) and d for d in domains):
        errs.append(f"{where}: domains must be a list of hosts")
        domains = []
    domains = [d.lower() for d in domains]
    if v.get("blind") not in ("single", "double", "none", NOT_READ):
        errs.append(f"{where}: blind must be single, double, none or not read")
    anon = v.get("anonymised_copy_with_public_version")
    if anon not in ("allows", "forbids", NOT_READ, "n/a"):
        errs.append(
            f"{where}: anonymised_copy_with_public_version must be allows, forbids, not read or n/a"
        )
    if v.get("blind") == "double" and anon != "allows":
        barred.append(
            f"{where}: double-blind venue needs anonymised_copy_with_public_version: allows "
            f"(is {anon!r}); exclude it with that reason (T3.5)"
        )
    if v.get("prior_publication") != "allows":
        barred.append(
            f"{where}: prior_publication is {v.get('prior_publication')!r}; a shortlist venue "
            "needs allows, otherwise exclude it with that reason (T3.6)"
        )
    if https_host(v.get("prior_publication_source")) is None:
        barred.append(f"{where}: prior_publication_source must be an https URL (T3.6)")
    if filled(v.get("predatory_signals")):
        barred.append(
            f"{where}: predatory signals {v['predatory_signals']}; move it to excluded (T3.2)"
        )
    proof = v.get("proof") if isinstance(v.get("proof"), dict) else {}
    for kind in ("peer_review", "editorial_board"):
        errs += check_capture(ctx, proof.get(kind), f"{where}: proof.{kind}", domains)
    return errs, barred


def check_venues(ctx: Ctx) -> list[str]:
    doc, errs = load_yaml(ctx.pr_dir / "venues.yaml")
    if errs:
        return errs
    if not isinstance(doc, dict):
        return ["venues.yaml: top level must be a mapping"]
    shortlist = doc.get("shortlist") or []
    excluded = doc.get("excluded") or []
    if not isinstance(shortlist, list) or not isinstance(excluded, list):
        return ["venues.yaml: shortlist and excluded must be lists"]

    by_slug: dict[str, dict] = {}
    uncounted: dict[str, list[str]] = {}  # slug -> why it does not count (T3.1)
    counting = 0
    for i, v in enumerate(shortlist):
        if not isinstance(v, dict):
            errs.append(f"venues.yaml: shortlist[{i}] is not a mapping")
            continue
        where = f"venues.yaml: shortlist {v.get('slug') or i}"
        if v.get("slug") in by_slug:
            errs.append(f"{where}: duplicate slug")
        by_slug[str(v.get("slug"))] = v
        not_counted, barred = _venue_errors(ctx, v, where)
        errs += barred
        uncounted[str(v.get("slug"))] = not_counted
        counting += not (not_counted or barred)
    if counting < MIN_SHORTLIST:
        errs += [e for es in uncounted.values() for e in es]
        errs.append(
            f"venues.yaml: {counting} shortlist venues count; at least {MIN_SHORTLIST} needed (T3.1)"
        )

    short_names = {str(v.get("name")) for v in shortlist if isinstance(v, dict)}
    excl_names = set()
    for i, e in enumerate(excluded):
        if not isinstance(e, dict) or not filled(e.get("name")) or not filled(e.get("reason")):
            errs.append(f"venues.yaml: excluded[{i}] needs a name and a reason (T3.2)")
            continue
        excl_names.add(str(e["name"]))
        if e["name"] in short_names:
            errs.append(f"venues.yaml: {e['name']} is in both shortlist and excluded")
    for name in doc.get("recommended_by_author") or []:
        if name not in short_names | excl_names:
            errs.append(
                f"venues.yaml: recommended outlet {name} is in neither shortlist nor excluded (T3.3)"
            )

    chosen = doc.get("chosen")
    chosen_venue = None
    if chosen is not None:
        if isinstance(chosen, dict) and "stopped" in chosen:
            errs += check_stopped(chosen["stopped"], "venues.yaml: chosen", ("K1",))
        elif not isinstance(chosen, dict):
            errs.append("venues.yaml: chosen must be {slug, approvals_row, date} or {stopped}")
        else:
            chosen_venue = by_slug.get(str(chosen.get("slug")))
            if chosen_venue is None:
                errs.append(
                    f"venues.yaml: chosen slug {chosen.get('slug')!r} is not in shortlist (T3.4)"
                )
            if not is_row(chosen.get("approvals_row"), approval_rows(ctx.approvals)):
                errs.append(
                    f"venues.yaml: chosen approvals_row {chosen.get('approvals_row')!r} "
                    f"not found in {ctx.rel(ctx.approvals)} (T3.4)"
                )
            if parse_date(chosen.get("date")) is None:
                errs.append("venues.yaml: chosen date must be YYYY-MM-DD")
            if counting >= MIN_SHORTLIST and uncounted.get(str(chosen.get("slug"))):
                errs += uncounted[str(chosen.get("slug"))]
                errs.append(
                    f"venues.yaml: chosen venue {chosen.get('slug')} does not count (T3.1, T3.4)"
                )
            for f in _not_read_fields(chosen_venue or {}):
                errs.append(
                    f"venues.yaml: chosen venue {chosen.get('slug')} has {f}: not read (T3.4b)"
                )

    timing = doc.get("archive_timing")
    if timing is not None:
        if isinstance(timing, dict) and "stopped" in timing:
            errs += check_stopped(timing["stopped"], "venues.yaml: archive_timing", ("K1",))
        elif timing not in ("before", "after"):
            errs.append("venues.yaml: archive_timing must be before or after")
        elif chosen_venue is None or chosen_venue.get("blind") != "double":
            errs.append("venues.yaml: archive_timing is set only for a chosen double-blind venue")

    for i, h in enumerate(doc.get("history") or []):
        if not (
            isinstance(h, dict)
            and filled(h.get("venue") or h.get("name"))
            and filled(h.get("reason"))
            and parse_date(h.get("date"))
        ):
            errs.append(f"venues.yaml: history[{i}] needs a venue, a date and a reason")
    errs += stray_stopped(doc, lambda p: p in (("chosen",), ("archive_timing",)), "venues.yaml")
    return errs


# ---------------------------------------------------------------- review report (R1: T1.1 to T1.3)

SECTIONS = ("findings_support", "statistics", "limits", "references", "language")
SEVERITIES = ("blocking", "major", "minor")
STATUSES = ("open", "fixed", "not_changed", "out_of_scope")
TICKET_RE = re.compile(r"^[A-Z][A-Z0-9]*-\d+$")
FINDING_ID_RE = re.compile(r"^F\d{2,}$")
CHANGE_ID_RE = re.compile(r"^CH\d{2,}$")
# R6: the only manuscript any review, change, package or preprint file names.
# CR8: the paper's DOIs are one set, listed in AND.md CR8 (CITATION.cff lists Figshare .v6 to .v9 and
# the article DOI, not .v1 to .v5), and T6.2 (caltech) and T8.1
# (citations) both read it from paper_dois(): the Zenodo concept DOI, the nine Zenodo version
# DOIs v1 to v9, and the Figshare DOI with its versions .v1 to .v9. Later versions join from
# publish.state.v064.json onward (T2.5).
ZENODO_CONCEPT_DOI = "10.5281/zenodo.19716140"
ZENODO_VERSION_DOIS = tuple(
    f"10.5281/zenodo.{n}"
    for n in (
        19716141,  # v1
        19721470,  # v2
        19748260,  # v3
        20060974,  # v4
        20074427,  # v5
        23422745,  # v6, 0.6.0
        24430429,  # v7, 0.6.1
        24518637,  # v8, 0.6.2
        24519260,  # v9, 0.6.3
    )
)
FIGSHARE_DOI = "10.6084/m9.figshare.32086920"
PAPER_DOIS = (
    ZENODO_CONCEPT_DOI,
    *ZENODO_VERSION_DOIS,
    FIGSHARE_DOI,
    *(f"{FIGSHARE_DOI}.v{i}" for i in range(1, 10)),
)
LATER_STATE_RE = re.compile(r"^publish\.state\.v(\d+)\.json$")
# CR11: the paper's title is the `title` in CITATION.cff; this is its value at 0.6.3, used only when
# the project has no CITATION.cff or its CITATION.cff has no title.
PAPER_TITLE = (
    "Does Multi-Agent Confidence Predict Task Difficulty, or Only React to It? "
    "A Pre-registered Test on Perturb-seq"
)


def _state_dois(doc: Any) -> set[str]:
    """The archive DOIs one publish state file records, in the shape submit_to_venues.py writes:
    the Zenodo version (and concept) DOI, and, once Figshare is published, its new public
    version, `<figshare DOI>.v<public_baseline[0] + 1>` (the file keeps only the base DOI).
    Only the paper's own Zenodo and Figshare records count; any other DOI in the file does not."""
    out: set[str] = set()
    if not isinstance(doc, dict):
        return out
    z = doc.get("zenodo")
    if isinstance(z, dict):
        for k in ("doi", "concept_doi"):
            d = str(z.get(k) or "").strip().lower()
            if d.startswith("10.5281/zenodo."):
                out.add(d)
    f = doc.get("figshare")
    base = FIGSHARE_DOI.lower()
    if isinstance(f, dict) and str(f.get("doi") or "").strip().lower().startswith(base):
        out.add(base)
        pb = f.get("public_baseline")
        if f.get("published") is True and isinstance(pb, list) and pb and type(pb[0]) is int:
            out.add(f"{base}.v{pb[0] + 1}")
    return out


def paper_dois(project: Path) -> set[str]:
    """CR8: the Perturb-seq paper's DOI set (lower case): PAPER_DOIS plus the archive DOIs of
    every publish.state.vNNN.json after 0.6.3 (v064 on). Exact members only; no suffix is implied."""
    dois = {d.lower() for d in PAPER_DOIS}
    for f in sorted(project.glob("publish.state.v*.json")):
        m = LATER_STATE_RE.match(f.name)
        if m and int(m.group(1)) > 63:
            dois |= _state_dois(json.loads(f.read_text()))
    return dois


def _norm(text: Any) -> str:
    return " ".join(str(text).split())


def paper_title(project: Path) -> str:
    """CR11: the paper's title, the `title` in CITATION.cff (whitespace folded); PAPER_TITLE when
    the project has none."""
    cff = project / "CITATION.cff"
    if cff.is_file():
        doc = yaml.safe_load(cff.read_text())
        if isinstance(doc, dict) and filled(doc.get("title")):
            return _norm(doc["title"])
    return PAPER_TITLE


def names_the_paper_title(project: Path, title: Any) -> bool:
    return _norm(title).startswith(paper_title(project))


def check_manuscript_subject(ctx: Ctx, doc: Any, where: str, required: bool = True) -> list[str]:
    """T6.2 / CR11: a `manuscript` block names the paper when it gives a `doi`, a `title` or both,
    and each one given matches: the `doi` is in CR8 and the `title` starts with the paper's title.
    A block with neither fails. With `required=False` a file may have no `manuscript` key at all;
    a key that is present, even empty, is a block and is checked."""
    present = isinstance(doc, dict) and "manuscript" in doc
    if not present:
        return [] if not required else [f"{where}: manuscript block missing"]
    m = doc["manuscript"]
    if m is None:
        m = {}  # `manuscript:` with no value: a block with neither a doi nor a title
    if not isinstance(m, dict):
        return [f"{where}: manuscript block missing"]
    errs: list[str] = []
    has_doi, has_title = filled(m.get("doi")), filled(m.get("title"))
    if not (has_doi or has_title):
        errs.append(f"{where}: manuscript block gives neither a doi nor a title (R6)")
    if has_doi:
        doi = str(m["doi"]).strip()
        if doi.lower() not in paper_dois(ctx.project):
            errs.append(f"{where}: manuscript doi {doi} is not a Perturb-seq DOI (R6)")
    if has_title and not names_the_paper_title(ctx.project, m["title"]):
        errs.append(
            f"{where}: manuscript title {_norm(m['title'])!r} is not the Perturb-seq paper (R6)"
        )
    return errs


def check_review(ctx: Ctx) -> list[str]:
    doc, errs = load_yaml(ctx.pr_dir / "review_report.yaml")
    if errs:
        return errs
    if not isinstance(doc, dict):
        return ["review_report.yaml: top level must be a mapping"]
    W = "review_report.yaml"
    errs += check_manuscript_subject(ctx, doc, W)
    raw_sections = doc.get("sections")
    names: list[str] = []
    none_found: set[str] = set()
    if not isinstance(raw_sections, list):
        errs.append(f"{W}: sections must be a list of the five sections (T1.1)")
        raw_sections = []
    for s in raw_sections:
        if isinstance(s, dict):  # {name, none_found: true}
            names.append(str(s.get("name")))
            if s.get("none_found") is True:
                none_found.add(str(s.get("name")))
        else:
            names.append(str(s))
    for s in SECTIONS:
        if s not in names:
            errs.append(f"{W}: section {s} missing (T1.1)")
    top = doc.get("none_found")
    if top is not None:
        if isinstance(top, list) and all(x in SECTIONS for x in top):
            none_found |= set(top)
        else:
            errs.append(f"{W}: none_found must be a list of section names (T1.1)")
    findings = doc.get("findings") or []
    if not isinstance(findings, list):
        errs.append(f"{W}: findings must be a list")
        findings = []
    rows = approval_rows(ctx.approvals)

    changes_doc = None
    cl = ctx.pr_dir / "change_list.yaml"
    if cl.is_file():
        changes_doc, cerrs = load_yaml(cl)
        errs += cerrs
    changes = (changes_doc or {}).get("changes") or [] if isinstance(changes_doc, dict) else []
    change_ids = {str(c.get("id")) for c in changes if isinstance(c, dict)}
    change_finding = {str(c.get("id")): c.get("finding") for c in changes if isinstance(c, dict)}

    seen: dict[str, dict] = {}
    for i, f in enumerate(findings):
        if not isinstance(f, dict):
            errs.append(f"{W}: findings[{i}] is not a mapping")
            continue
        fid = str(f.get("id"))
        where = f"{W}: {fid}"
        if not FINDING_ID_RE.match(fid):
            errs.append(f"{where}: id must be F followed by two or more digits")
        if fid in seen:
            errs.append(f"{where}: duplicate id")
        seen[fid] = f
        if f.get("section") not in SECTIONS:
            errs.append(
                f"{where}: section {f.get('section')!r} is not one of {', '.join(SECTIONS)}"
            )
        for field in ("location", "finding", "proposed_fix"):
            if not filled(f.get(field)):
                errs.append(f"{where}: {field} is empty (T1.2)")
        if f.get("severity") not in SEVERITIES:
            errs.append(
                f"{where}: severity {f.get('severity')!r} is not blocking, major or minor (T1.2)"
            )
        status = f.get("status")
        if status not in STATUSES:
            errs.append(f"{where}: status {status!r} is not one of {', '.join(STATUSES)}")
        if status == "fixed":
            ids = f.get("change_ids")
            if not filled(ids):
                errs.append(f"{where}: fixed needs change_ids")
            elif changes_doc is not None:
                if not isinstance(ids, list):
                    errs.append(f"{where}: change_ids must be a list")
                    ids = []
                for c in ids:
                    if str(c) not in change_ids:
                        errs.append(f"{where}: change {c} not in change_list.yaml")
                    elif change_finding.get(str(c)) != fid:
                        errs.append(
                            f"{where}: change {c} is for finding {change_finding.get(str(c))!r}, not {fid}"
                        )
        if status == "not_changed":
            if not filled(f.get("reason")):
                errs.append(f"{where}: not_changed needs a reason")
            if f.get("severity") == "blocking":
                if "stopped" in f:
                    errs += check_stopped(f["stopped"], where, ("K2",))
                elif not is_row(f.get("accepted_row"), rows):
                    errs.append(
                        f"{where}: blocking not_changed needs an accepted_row in "
                        f"{ctx.rel(ctx.approvals)} (K2) or a stopped item"
                    )
        if status == "out_of_scope" and not TICKET_RE.match(str(f.get("ticket", ""))):
            errs.append(f"{where}: out_of_scope needs a ticket (T1.3)")
        locked = f.get("needs_new_experiment_or_locked_change") is True
        locked_wording = status == "not_changed" and f.get("reason") == "locked generator output"
        if locked and status != "out_of_scope" and not locked_wording:
            errs.append(
                f"{where}: a fix that needs a new experiment or a locked change is out_of_scope "
                "with a ticket, or not_changed as locked generator output (T1.3)"
            )
    for s in SECTIONS:
        has = any(f.get("section") == s for f in seen.values())
        if s not in none_found and not has:
            errs.append(f"{W}: section {s} has no finding and no none_found (T1.1)")
        if s in none_found and has:
            errs.append(f"{W}: section {s} is none_found but has findings (T1.1)")
    for c in changes:
        if isinstance(c, dict) and c.get("finding") in seen:
            if seen[c["finding"]].get("status") == "out_of_scope":
                errs.append(
                    f"change_list.yaml: {c.get('id')} points at out_of_scope finding {c['finding']} (T1.3)"
                )
        elif isinstance(c, dict):
            errs.append(
                f"change_list.yaml: {c.get('id')} names unknown finding {c.get('finding')!r}"
            )

    def k2_field(path: tuple) -> bool:  # a blocking not_changed finding (K2 acceptance)
        if len(path) != 2 or path[0] != "findings" or type(path[1]) is not int:
            return False
        f = findings[path[1]] if path[1] < len(findings) else None
        return (
            isinstance(f, dict)
            and f.get("severity") == "blocking"
            and f.get("status") == "not_changed"
        )

    errs += stray_stopped(doc, k2_field, W)
    return errs


# ---------------------------------------------------------------- change list (R2: T2.1 to T2.3)

# T2.3: the manuscript source (project-relative). A path ending in "/" is a directory. The two
# generated files are covered by the lock check (T2.4), not here; every other path is outside the rule.
MANUSCRIPT_SOURCE = (
    "paper/paper.tex",
    "paper/sections/",
    "paper/references.bib",
    "paper/figures/",
    "paper/tables/",
    *REPRODUCTION_TESTS,
)
GENERATED = ("paper/sections/generated_numbers.tex", "paper/sections/generated_exploratory.tex")
CHANGE_FIELDS = ("location", "finding", "files", "commit")


def _project_rel(ctx: Ctx, path: Any) -> str:
    """A change's file name, project-relative; a repo-relative name under the project is accepted."""
    prefix = ctx.project.relative_to(ctx.root).as_posix() + "/"
    text = str(path).strip()
    return text.removeprefix("./").removeprefix(prefix)


def is_manuscript_source(rel: str) -> bool:
    if rel in GENERATED:
        return False
    return any(rel == m or (m.endswith("/") and rel.startswith(m)) for m in MANUSCRIPT_SOURCE)


def _range_commits(ctx: Ctx) -> list[tuple[str, bool]] | None:
    """Commits of v0.6.3..HEAD as (sha, is a merge), merges included, oldest first; None when the
    base tag is missing."""
    if _git(ctx, "rev-parse", "--verify", "--quiet", f"{BASE_TAG}^{{commit}}").returncode:
        return None
    out = _git(ctx, "rev-list", "--reverse", "--parents", f"{BASE_TAG}..HEAD")
    return [(line.split()[0], len(line.split()) > 2) for line in out.stdout.splitlines() if line]


def _git_bytes(ctx: Ctx, *args: str | bytes) -> bytes:
    return subprocess.run(
        ["git", "-C", str(ctx.root), *args], capture_output=True, check=False
    ).stdout


def _merge_edits(ctx: Ctx, sha: str, name: bytes) -> bool:
    """Whether merge `sha` itself edits path `name`: its combined diff (`--cc`) keeps a hunk."""
    cmd = ("--literal-pathspecs", "diff-tree", "--no-commit-id", "--cc", "-p", sha, "--", name)
    return bool(_git_bytes(ctx, *cmd).strip())


def _merge_own_paths(ctx: Ctx, sha: str) -> list[bytes] | None:
    """The paths a two-parent merge edits itself, judged against git's own merge of its parents
    (`git merge-tree`): a path whose result differs from that automatic merge is the merge's
    edit, unless git left it conflicted and the merge resolved it hunk by hunk from the parents
    (no `--cc` hunk). So a clean merge (renames included) edits nothing, and a merge whose result
    takes an older parent's manuscript (one at or before the base) is charged with that revert.
    None when there is no automatic merge to compare with (an octopus merge, or an old git)."""
    parents = _git(ctx, "rev-list", "--parents", "-n", "1", sha).stdout.split()[1:]
    if len(parents) != 2:
        return None
    r = subprocess.run(
        ["git", "-C", str(ctx.root), "merge-tree", "--write-tree", "-z", "--name-only", *parents],
        capture_output=True,
        check=False,
    )
    if r.returncode not in (0, 1):
        return None
    fields = r.stdout.split(b"\0")
    auto, conflicted = fields[0].decode(), set()
    for name in fields[1:]:
        if not name:
            break
        conflicted.add(name)
    own = _git_bytes(ctx, "diff-tree", "-z", "--no-commit-id", "--name-only", "-r", auto, sha)
    return [n for n in own.split(b"\0") if n and (n not in conflicted or _merge_edits(ctx, sha, n))]


def _commit_files(ctx: Ctx, sha: str, merge: bool = False) -> list[str]:
    """Project-relative paths a commit touches (paths outside the project keep their repo path).

    A merge touches only the paths it edits itself (`_merge_own_paths`): a conflict resolution
    written anew, a line added in the merge, or a result that takes an older parent's version.
    A clean merge, or a resolution that keeps one side, touches nothing itself; the commits it
    brings in are in the range on their own. With no automatic merge to compare with, git's
    combined diff (`--cc`) decides: a path with a hunk taken from no parent."""
    # -z: git otherwise quotes a name with a non-ASCII or special character ("paper/sections/r\303...")
    # and the quoted form would never match the manuscript source.
    # bytes, decoded with backslashreplace: with -z git prints a name's raw bytes, and one that is
    # not UTF-8 must be reported (as r\xe9.tex), not crash the deliverable.
    names = _merge_own_paths(ctx, sha) if merge else None
    if names is None:
        names = _git_bytes(
            ctx, "diff-tree", "-z", "--no-commit-id", "--name-only", "-r", "--root", "--cc", sha
        ).split(b"\0")
        if merge:
            names = [n for n in names if n and _merge_edits(ctx, sha, n)]
    return [_project_rel(ctx, n.decode("utf-8", "backslashreplace")) for n in names if n]


def check_commits(ctx: Ctx, changes: list) -> list[str]:
    """T2.3 over the commits: every commit in v0.6.3..HEAD that touches the manuscript source is
    listed in a change; a listed commit touches no manuscript-source file its entries do not
    name (CR15) and fixes one finding; a change's commit is in the range."""
    commits = _range_commits(ctx)
    if commits is None:
        return [f"changes: base tag {BASE_TAG} not found; the commit rule (T2.3) cannot run"]
    in_range = {sha for sha, _ in commits}
    W = "change_list.yaml"
    errs: list[str] = []
    named: dict[str, set[str]] = {}  # full sha -> files its entries name
    findings_of: dict[str, set[str]] = {}  # full sha -> findings its entries fix
    for c in changes:
        if not isinstance(c, dict) or not filled(c.get("commit")):
            continue
        ref = str(c["commit"]).strip()
        sha = ""
        if re.fullmatch(r"[0-9a-fA-F]{7,40}", ref):
            sha = _git(ctx, "rev-parse", "--verify", "--quiet", f"{ref}^{{commit}}").stdout.strip()
        if sha not in in_range:
            errs.append(
                f"{W}: {c.get('id')} commit {ref} is not a commit in {BASE_TAG}..HEAD (T2.3)"
            )
            continue
        files = c.get("files") if isinstance(c.get("files"), list) else []
        named.setdefault(sha, set()).update(_project_rel(ctx, f) for f in files)
        findings_of.setdefault(sha, set()).add(str(c.get("finding")))
    for sha, merge in commits:
        touched = _commit_files(ctx, sha, merge)
        if sha in named:
            # CR15: "touches only the files its entry names" counts the manuscript source only;
            # every other path is outside T2.3 by name, so a listed commit may also touch one.
            for f in touched:
                if is_manuscript_source(f) and f not in named[sha]:
                    errs.append(
                        f"{W}: commit {sha[:8]} touches {f}, which no change entry for it names (T2.3)"
                    )
            if len(findings_of[sha]) > 1:
                errs.append(
                    f"{W}: commit {sha[:8]} is listed for findings "
                    f"{', '.join(sorted(findings_of[sha]))}; a commit is one finding's fix (T2.3)"
                )
        elif any(is_manuscript_source(f) for f in touched):
            src = ", ".join(f for f in touched if is_manuscript_source(f))
            errs.append(
                f"changes: commit {sha[:8]} touches the manuscript source ({src}) "
                f"and no change lists it (T2.3)"
            )
    return errs


def check_changes(ctx: Ctx) -> list[str]:
    """T2.1 (once the change list exists, CR16) and T2.3; T2.2's assert count is in the lock check."""
    W = "change_list.yaml"
    path = ctx.pr_dir / W
    if not path.is_file():
        return check_commits(ctx, [])
    doc, errs = load_yaml(path)
    if errs:
        return errs
    if not isinstance(doc, dict):
        return [f"{W}: top level must be a mapping"]
    if doc.get("base") != BASE_TAG:
        errs.append(f"{W}: base must be {BASE_TAG}")
    errs += check_manuscript_subject(ctx, doc, W, required=False)
    changes = doc.get("changes")
    if changes is None:
        changes = []
    if not isinstance(changes, list):
        errs.append(f"{W}: changes must be a list")
        changes = []
    seen: set[str] = set()
    for i, c in enumerate(changes):
        if not isinstance(c, dict):
            errs.append(f"{W}: changes[{i}] is not a mapping")
            continue
        cid = str(c.get("id"))
        if not CHANGE_ID_RE.match(cid):
            errs.append(
                f"{W}: changes[{i}] id {c.get('id')!r} must be CH followed by two or more digits"
            )
        if cid in seen:
            errs.append(f"{W}: {cid} duplicate id")
        seen.add(cid)
        for field in CHANGE_FIELDS:
            if not filled(c.get(field)):
                errs.append(f"{W}: {cid} names no {field} (T2.3)")
        files = c.get("files")
        if files is not None and not isinstance(files, list):
            errs.append(f"{W}: {cid} files must be a list (T2.3)")
    errs += check_commits(ctx, changes)

    rdoc, rerrs = load_yaml(ctx.pr_dir / "review_report.yaml")
    if rerrs:
        return errs + rerrs
    findings = rdoc.get("findings") if isinstance(rdoc, dict) else None
    for f in findings if isinstance(findings, list) else []:
        if (
            isinstance(f, dict)
            and f.get("severity") in ("blocking", "major")
            and f.get("status") == "open"
        ):
            errs.append(
                f"review_report.yaml: {f.get('id')} is a {f.get('severity')} finding still "
                "open; it must end fixed or not_changed (T2.1)"
            )
    return errs


# ---------------------------------------------------------------- citation log (R8: T8.1 to T8.3)

FIRST_MONTH = "2026-12"
MONTH_RE = re.compile(r"^\d{4}-(0[1-9]|1[0-2])$")


def _month_add(month: str, n: int) -> str:
    y, m = map(int, month.split("-"))
    y, m = divmod(y * 12 + (m - 1) + n, 12)
    return f"{y:04d}-{m + 1:02d}"


def month_last_day(month: str) -> dt.date:
    return dt.date.fromisoformat(_month_add(month, 1) + "-01") - dt.timedelta(days=1)


def check_citations(ctx: Ctx) -> list[str]:
    doc, errs = load_yaml(ctx.pr_dir / "citations.yaml")
    if errs:
        return errs
    W = "citations.yaml"
    if not isinstance(doc, dict):
        return [f"{W}: top level must be a mapping"]
    known = paper_dois(ctx.project)
    tracked = doc.get("tracked") or []
    keys = set()
    for t in tracked if isinstance(tracked, list) else []:
        if not isinstance(t, dict) or not filled(t.get("key")) or not filled(t.get("dois")):
            errs.append(f"{W}: each tracked paper needs a key, a title and dois")
            continue
        keys.add(t["key"])
        dois = {str(d).strip().lower() for d in t["dois"]}
        for d in sorted(known - dois):
            errs.append(f"{W}: tracked {t['key']} lacks the paper's DOI {d} (T8.1)")
    if not keys:
        errs.append(f"{W}: tracked must list the Perturb-seq paper (T8.1)")

    # CR4: the delivery month of T8.2 is the calendar month (UTC) in which check.py runs.
    delivery = ctx.today.strftime("%Y-%m")
    seen: set[tuple[str, str]] = set()
    months_by_paper: dict[str, set[str]] = {k: set() for k in keys}
    for i, e in enumerate(doc.get("entries") or []):
        if not isinstance(e, dict):
            errs.append(f"{W}: entries[{i}] is not a mapping")
            continue
        month, paper = str(e.get("month", "")), e.get("paper")
        where = f"{W}: {paper} {month}"
        if not MONTH_RE.match(month) or month < FIRST_MONTH:
            errs.append(f"{where}: month must be YYYY-MM from {FIRST_MONTH}")
            continue
        if paper not in keys:
            errs.append(f"{where}: paper is not a tracked key")
            continue
        if (paper, month) in seen:
            errs.append(f"{where}: second entry for the month")
        seen.add((paper, month))
        months_by_paper[paper].add(month)
        made = parse_datetime(e.get("made_at"))
        if made is None:
            errs.append(f"{where}: made_at must be a UTC ISO 8601 time")
        elif e.get("partial") is True:
            if month != delivery:
                errs.append(
                    f"{where}: partial is allowed only in the delivery month ({delivery}) (T8.2)"
                )
        elif made.astimezone(dt.timezone.utc).date() < month_last_day(month):
            errs.append(f"{where}: made_at {made.date()} is before the month's last day (T8.2)")
        sources = e.get("sources") or []
        if not sources:
            errs.append(f"{where}: no sources")
        for s in sources:
            if not isinstance(s, dict):
                errs.append(f"{where}: a source is not a mapping")
                continue
            name = s.get("source")
            sw = f"{where}: {name}"
            if "stopped" in s:
                errs.append(
                    f"{sw}: a stopped item is not accepted for K5; leave the source not read (T0.1)"
                )
                continue
            count = s.get("count")
            ok_count = count == NOT_READ or (
                isinstance(count, int) and not isinstance(count, bool) and count >= 0
            )
            if not ok_count:
                errs.append(f"{sw}: count must be a non-negative integer or 'not read' (T8.2)")
            if https_host(s.get("verify_url")) is None:
                errs.append(f"{sw}: verify_url must be an https URL (T8.2)")
            if name == "google_scholar" and count != NOT_READ:
                cap = s.get("capture_file")
                path = ctx.pr_dir / cap if isinstance(cap, str) and cap else None
                if path is None or not path.is_file():
                    errs.append(f"{sw}: a count needs a capture_file that exists (T8.3)")
                elif not path.resolve().is_relative_to(ctx.pr_dir):
                    errs.append(
                        f"{sw}: capture_file {cap!r} is outside {ctx.rel(ctx.pr_dir)} (T8.3)"
                    )

    # One entry per tracked paper for each month from FIRST_MONTH through the delivery month,
    # the month check.py runs in (T8.2, CR4).
    # An entry after the delivery month is named; it does not stretch the range.
    for paper, months in months_by_paper.items():
        for later in sorted(x for x in months if x > delivery):
            errs.append(
                f"{W}: {paper} has an entry for {later}, after the delivery month {delivery} (T8.2)"
            )
        m = FIRST_MONTH
        while m <= delivery:
            if m not in months:
                errs.append(f"{W}: {paper} has no entry for {m} (T8.2)")
            m = _month_add(m, 1)
    # K5 has no No-answer rule: no stopped anywhere here (a source's own is reported above).
    errs += stray_stopped(doc, lambda p: len(p) == 4 and p[0] == "entries" and p[2] == "sources", W)
    return errs


# ---------------------------------------------------------------- Caltech left out (R6: T6.1, T6.2)

CALTECH_ROW = 6


def check_caltech(ctx: Ctx) -> list[str]:
    errs: list[str] = []
    row = approval_rows(ctx.approvals).get(CALTECH_ROW)
    if row is None:
        errs.append(
            f"caltech: approvals row {CALTECH_ROW} (the Caltech paper is left out) not found (T6.1)"
        )
    else:
        if parse_date(row[1] if len(row) > 1 else None) is None:
            errs.append(f"caltech: approvals row {CALTECH_ROW} has no date (T6.1)")
        if not re.search(
            r"[0-9a-f]{8}(-[0-9a-f]{4}){3}-[0-9a-f]{12}|\b[0-9a-f]{8}\b", " ".join(row)
        ):
            errs.append(f"caltech: approvals row {CALTECH_ROW} names no card id (T6.1)")
    errs += _caltech_citations(ctx)
    subject_files = [
        ("review_report.yaml", True),
        ("change_list.yaml", False),
        ("preprint.yaml", False),  # its own doi and url are the preprint's, not checked (CR11)
        *(
            (str(f.relative_to(ctx.pr_dir)), False)
            for f in sorted(ctx.pr_dir.glob("package/*/receipt.yaml"))
        ),
    ]
    for name, required in subject_files:
        f = ctx.pr_dir / name
        if not f.is_file():
            continue
        doc, yerrs = load_yaml(f)
        if yerrs:  # load_yaml names only the file's base name; a package receipt needs its slug
            errs += [
                f"caltech: {name}: not valid YAML" if "/" in name else f"caltech: {e}"
                for e in yerrs
            ]
        else:
            errs += [f"caltech: {e}" for e in check_manuscript_subject(ctx, doc, name, required)]
    return errs


def _caltech_citations(ctx: Ctx) -> list[str]:
    """CR11: citations.yaml tracks exactly one paper, the Perturb-seq paper (its title, CR8 DOIs),
    and every entry is that paper's."""
    cit = ctx.pr_dir / "citations.yaml"
    if not cit.is_file():
        return []
    W = "caltech: citations.yaml"
    doc, yerrs = load_yaml(cit)
    if yerrs:
        return [f"caltech: {e}" for e in yerrs]
    if not isinstance(doc, dict):
        return [f"{W}: top level must be a mapping (T6.2)"]
    errs: list[str] = []
    tracked = doc.get("tracked")
    tracked = tracked if isinstance(tracked, list) else []
    if len(tracked) != 1:
        names = ", ".join(str(t.get("key")) for t in tracked if isinstance(t, dict)) or "none"
        errs.append(
            f"{W} tracks {len(tracked)} papers ({names}); exactly one, the Perturb-seq paper (T6.2)"
        )
    known = paper_dois(ctx.project)
    for t in tracked:
        if not isinstance(t, dict):
            errs.append(f"{W}: a tracked paper is not a mapping (T6.2)")
            continue
        if not names_the_paper_title(ctx.project, t.get("title") or ""):
            errs.append(
                f"{W}: tracked {t.get('key')} title {_norm(t.get('title') or '')!r} is not the Perturb-seq paper (T6.2)"
            )
        dois = t.get("dois")
        if dois is not None and not isinstance(dois, list):
            errs.append(f"{W}: tracked {t.get('key')} dois must be a list (T6.2)")
            dois = []
        for d in dois or []:
            if str(d).strip().lower() not in known:
                errs.append(f"{W} tracks DOI {d}, not a Perturb-seq DOI (T6.2)")
    entries = doc.get("entries")
    if entries is not None and not isinstance(entries, list):
        errs.append(f"{W}: entries must be a list (T6.2)")
        entries = []
    if len(tracked) == 1 and isinstance(tracked[0], dict):
        key = tracked[0].get("key")
        if not filled(key):
            errs.append(f"{W}: the tracked paper has no key, so no entry can be its (T6.2)")
        for i, e in enumerate(entries or []):
            paper = e.get("paper") if isinstance(e, dict) else None
            if paper != key:
                errs.append(
                    f"{W}: entries[{i}] is for {paper!r}, not the tracked paper {key!r} (T6.2)"
                )
    return errs


# ---------------------------------------------------------------- anonymised copy (R4: T4.3)

# The manuscript file of a venue package (C4); T4.3 reads it for a double-blind venue.
MANUSCRIPT_PDF = "manuscript.pdf"
_HYPHENS = "-\u00ad\u2010\u2011\u2012\u2013"


def _anon_norm(text: str) -> str:
    """Compare text as pdftotext may break it: compatibility forms (ligatures), case, every
    whitespace and every hyphen dropped, so "Mang-\\nyin" and "MANG-YIN" both read "mangyin"."""
    text = unicodedata.normalize("NFKC", text).casefold()
    return "".join(ch for ch in text if not ch.isspace() and ch not in _HYPHENS)


def anon_terms(project: Path) -> dict[str, str]:
    """T4.3: what the anonymised PDF must not hold, each with a label for the report. Read from
    CITATION.cff (every author's full name in both orders, affiliation, e-mail and ORCID; the
    repository URL and the GitHub handle in it) and the paper's DOIs (CR8). A family name alone
    is not a term: it would match ordinary words."""
    terms: dict[str, str] = {d: "a paper DOI" for d in paper_dois(project)}
    cff = project / "CITATION.cff"
    doc = yaml.safe_load(cff.read_text()) if cff.is_file() else None
    doc = doc if isinstance(doc, dict) else {}
    for a in doc.get("authors") or []:
        if not isinstance(a, dict):
            continue
        given, family = a.get("given-names"), a.get("family-names")
        if filled(given) and filled(family):
            terms[f"{given} {family}"] = "the author's name"
            terms[f"{family}, {given}"] = "the author's name"
        for key, label in (("affiliation", "the affiliation"), ("email", "the e-mail")):
            if filled(a.get(key)):
                terms[str(a[key])] = label
        if filled(a.get("orcid")):
            terms[str(a["orcid"]).rstrip("/").rsplit("/", 1)[-1]] = "the ORCID"
    repo_url = doc.get("repository-code")
    if filled(repo_url):
        terms[str(repo_url)] = "the repository URL"
        parts = urlsplit(str(repo_url))
        path = [x for x in parts.path.split("/") if x]
        terms[f"{parts.hostname}/{'/'.join(path)}"] = "the repository URL"
        if path:
            terms[f"{parts.hostname}/{path[0]}"] = "the GitHub handle"
            terms[path[0]] = "the GitHub handle"
        if len(path) >= 2:
            terms[path[-1].removesuffix(".git")] = "the repository name"
    return {t: label for t, label in terms.items() if _anon_norm(t)}


def anon_violations(text: str, where: str, terms: dict[str, str]) -> list[str]:
    """T4.3 on one text (the PDF's text or its metadata): one line per term found."""
    body = _anon_norm(text)
    found = sorted({label for t, label in terms.items() if _anon_norm(t) in body})
    return [f"anon: {where} holds {label} (T4.3)" for label in found]


def chosen_slug(ctx: Ctx) -> str | None:
    """venues.yaml's chosen slug; None while there is no file, no choice or a stopped one."""
    if not (ctx.pr_dir / "venues.yaml").is_file():
        return None
    doc, errs = load_yaml(ctx.pr_dir / "venues.yaml")
    chosen = doc.get("chosen") if not errs and isinstance(doc, dict) else None
    slug = chosen.get("slug") if isinstance(chosen, dict) else None
    return str(slug) if filled(slug) else None


def chosen_is_double_blind(ctx: Ctx) -> bool:
    """T4.3 applies to a double-blind venue. A chosen venue missing from the shortlist, or with
    no `blind` value, counts as double-blind (the check runs rather than being skipped)."""
    slug = chosen_slug(ctx)
    doc, errs = load_yaml(ctx.pr_dir / "venues.yaml")
    for v in (doc.get("shortlist") or []) if not errs and isinstance(doc, dict) else []:
        if isinstance(v, dict) and v.get("slug") == slug and v.get("blind") in ("single", "none"):
            return False
    return True


def anon_pdf(ctx: Ctx) -> Path | None:
    """The PDF T4.3 reads: `--pdf`, else the chosen venue's package manuscript."""
    if ctx.pdf is not None:
        return ctx.pdf
    slug = chosen_slug(ctx)
    return ctx.pr_dir / "package" / slug / MANUSCRIPT_PDF if slug else None


def check_anon(ctx: Ctx) -> list[str]:
    """T4.3: the anonymised PDF's text (pdftotext) and metadata (pdfinfo) hold none of the terms.
    A missing tool fails closed; it is never skipped."""
    if ctx.pdf is None and chosen_slug(ctx) and not chosen_is_double_blind(ctx):
        return []  # T4.3 is for a double-blind venue only
    pdf = anon_pdf(ctx)
    if pdf is None:
        return ["anon: venues.yaml names no chosen venue, so there is no package manuscript (T4.3)"]
    if not pdf.is_file():
        return [f"anon: {ctx.rel(pdf)} missing; T4.3 reads the built anonymised PDF"]
    missing = [t for t in ("pdftotext", "pdfinfo") if shutil.which(t) is None]
    if missing:
        return [f"anon: {t} not found on PATH; T4.3 cannot read {ctx.rel(pdf)}" for t in missing]
    terms = anon_terms(ctx.project)
    if "the author's name" not in terms.values():
        # fail closed: with no author in CITATION.cff only the DOIs would be checked
        return [
            f"anon: {ctx.rel(ctx.project / 'CITATION.cff')} names no author; T4.3 has no name to look for"
        ]
    errs: list[str] = []
    for what, cmd in (
        ("text", ["pdftotext", "-enc", "UTF-8", str(pdf), "-"]),
        ("metadata", ["pdfinfo", "-enc", "UTF-8", str(pdf)]),
    ):
        r = subprocess.run(cmd, capture_output=True, check=False)
        if r.returncode:
            errs.append(f"anon: {cmd[0]} failed on {ctx.rel(pdf)} (exit {r.returncode}) (T4.3)")
            continue
        out = r.stdout.decode("utf-8", "replace")
        errs += anon_violations(out, f"{ctx.rel(pdf)} {what}", terms)
    # Link targets, XMP and other objects pdftotext does not print: the PDF's own bytes with
    # every FlateDecode stream inflated and every hex and UTF-16 string decoded.
    raw, bad = pdf_streams_text(pdf.read_bytes())
    errs += [f"anon: {ctx.rel(pdf)} {b} (T4.3)" for b in bad]
    errs += anon_violations(raw, f"{ctx.rel(pdf)} objects and streams", terms)
    return errs


_PDF_STREAM_RE = re.compile(rb">>\s*stream\r?\n")


def pdf_streams_text(data: bytes) -> tuple[str, list[str]]:
    """A PDF's bytes as text with each FlateDecode stream replaced by its inflated content, then
    its hex, UTF-16 and escaped literal strings decoded and appended, and one line per FlateDecode
    stream that does not inflate (read nothing from it: fail closed). Other filters (ASCII85,
    ASCIIHex, LZW, RunLength, DCT and the rest) are read as their raw bytes."""
    out: list[bytes] = []
    bad: list[str] = []
    pos = 0
    for m in _PDF_STREAM_RE.finditer(data):
        if m.start() < pos:
            continue
        end = data.find(b"endstream", m.end())
        if end < 0:
            bad.append("has a stream with no endstream; it could not be read")
            break
        head = data[max(0, data.rfind(b"obj", 0, m.start())) : m.start()]
        body = data[m.end() : end]
        out.append(data[pos : m.end()])
        if b"/FlateDecode" in head:
            try:
                out.append(zlib.decompressobj().decompress(body, _SUPP_INFLATE_MAX + 1))
            except zlib.error:
                bad.append(f"has a FlateDecode stream at byte {m.end()} that could not be read")
        else:
            out.append(body)
        pos = end
    out.append(data[pos:])
    joined = b"".join(out)
    strings = pdf_strings_text(joined)
    if b"\\" in joined:  # the escapes of every literal string decoded (`Ex\\141mple`, `Jos\\351`)
        strings.append(_PDF_ESCAPE_RE.sub(_pdf_unescape, joined).decode("latin-1"))
    return joined.decode("latin-1") + ("\n" + "\n".join(strings) if strings else ""), bad


# A hex string: `<` (not a dictionary's `<<`), hex digits and white space, `>`. One character
# class, so a long unclosed run backtracks linearly; an all-white-space match decodes to nothing.
_PDF_HEX_RE = re.compile(rb"(?<!<)<([0-9A-Fa-f\s]+)>")
# A literal string that opens with a byte-order mark, as raw bytes or as octal escapes.
_PDF_BOM_LITERAL_RE = re.compile(rb"\((?:\xfe\xff|\xff\xfe|\\376\\377|\\377\\376)")
_PDF_LITERAL_MAX = 1 << 16  # a literal string is read up to this many bytes of the file
_PDF_ESCAPES = {ord("n"): 10, ord("r"): 13, ord("t"): 9, ord("b"): 8, ord("f"): 12}
# One escape of a literal string (PDF 32000-1 7.3.4.2): up to three octal digits, a line
# continuation, or any other byte. Decoded over the whole file, not per string, so the pass is
# linear and needs no parse of where each literal starts; the raw bytes are matched as well.
_PDF_ESCAPE_RE = re.compile(rb"\\([0-7]{1,3}|\r\n|.)", re.DOTALL)


def _pdf_unescape(m: re.Match[bytes]) -> bytes:
    e = m.group(1)
    if e[:1].isdigit():
        return bytes([int(e, 8) & 0xFF])
    if e in (b"\r\n", b"\r", b"\n"):
        return b""
    return bytes([_PDF_ESCAPES.get(e[0], e[0])])


def pdf_strings_text(data: bytes) -> list[str]:
    """T4.3 and T4.6 (CONA-212): the PDF strings a byte search cannot read, decoded. Every hex string
    (`<4164...>`), and every literal string that opens with a UTF-16 byte-order mark (FEFF, raw
    or as `\\376\\377`), as text: UTF-16 when it opens with a BOM, UTF-8 with the UTF-8 BOM,
    else Latin-1. A plain literal string's escapes are decoded by pdf_streams_text."""
    found = [_pdf_text_string(_pdf_hex(m.group(1))) for m in _PDF_HEX_RE.finditer(data)]
    # The next search starts where the literal ended, so each byte is read once (QG SEC-1): a
    # BOM inside a literal is part of that literal's text, already decoded with it.
    pos = 0
    while m := _PDF_BOM_LITERAL_RE.search(data, pos):
        body, pos = _pdf_literal(data, m.start() + 1)
        found.append(_pdf_text_string(body))
    return [s for s in found if s.strip()]


def _pdf_hex(digits: bytes) -> bytes:
    """A hex string's bytes; an odd last digit takes an implied 0 (PDF 32000-1 7.3.4.3)."""
    digits = re.sub(rb"\s+", b"", digits)
    return bytes.fromhex((digits + b"0" * (len(digits) % 2)).decode("ascii"))


def _pdf_literal(data: bytes, i: int) -> tuple[bytes, int]:
    """The bytes of the literal string whose `(` is at i - 1 (PDF 32000-1 7.3.4.2), and the
    index just past it: escapes decoded, a backslash before an end of line dropped with it,
    balanced parentheses kept. An unterminated string is read to _PDF_LITERAL_MAX bytes."""
    out = bytearray()
    depth = 1
    stop = min(len(data), i + _PDF_LITERAL_MAX)
    while i < stop:
        c = data[i]
        i += 1
        if c == 0x5C and i < stop:  # backslash
            e = data[i]
            i += 1
            if 0x30 <= e <= 0x37:  # up to three octal digits
                n, k = e - 0x30, 1
                while k < 3 and i < stop and 0x30 <= data[i] <= 0x37:
                    n, k, i = n * 8 + data[i] - 0x30, k + 1, i + 1
                out.append(n & 0xFF)
            elif e in (0x0A, 0x0D):  # line continuation
                if e == 0x0D and i < stop and data[i] == 0x0A:
                    i += 1
            else:
                out.append(_PDF_ESCAPES.get(e, e))
            continue
        if c == 0x28:
            depth += 1
        elif c == 0x29:
            depth -= 1
            if depth == 0:
                break
        out.append(c)
    return bytes(out), i


def _pdf_text_string(b: bytes) -> str:
    """A PDF text string's bytes as text, by its byte-order mark; Latin-1 without one."""
    if b.startswith(b"\xfe\xff"):
        return b[2:].decode("utf-16-be", "replace")
    if b.startswith(b"\xff\xfe"):
        return b[2:].decode("utf-16-le", "replace")
    if b.startswith(b"\xef\xbb\xbf"):
        return b[3:].decode("utf-8", "replace")
    return b.decode("latin-1")


def anon_present(ctx: Ctx) -> bool:
    pdf = anon_pdf(ctx)
    return pdf is not None and pdf.is_file() and chosen_is_double_blind(ctx)


# ---------------------------------------------------------------- supplementary ZIP (R4: T4.6)

# TMLR's author guide: "up to 100MB of supplementary material ... in PDF or ZIP format ... must be
# anonymized". Read as decimal megabytes, the stricter reading.
SUPPLEMENT_MAX_BYTES = 100_000_000
SUPPLEMENT_ZIP = Path("build") / "supplement" / "supplementary.zip"
# A compressed member is read inflated up to this size; a member larger than _SUPP_MEMBER_MAX is
# not read. Either is a violation, never a skip.
_SUPP_INFLATE_MAX = 1_000_000_000
_SUPP_MEMBER_MAX = 200_000_000
# A ZIP inside a ZIP is read this many levels down; deeper is a violation.
_SUPP_MAX_DEPTH = 3
HOME_RE = re.compile(r"(?:/home|/Users)/(?!anon\b)[A-Za-z0-9._-]+|[A-Za-z]:\\Users\\[^\\\s\"']+")
_HEX_RE = re.compile(r"(?<![0-9A-Za-z])[0-9a-f]{7,40}(?![0-9A-Za-z])")


def repo_commits(root: Path) -> tuple[set[str] | None, str | None]:
    """Every commit of the repository (`git rev-list --all`), or None and the reason it could
    not be read: a shallow clone hides commits, so it is a reason too."""
    r = subprocess.run(
        ["git", "-C", str(root), "rev-parse", "--is-shallow-repository"],
        capture_output=True,
        text=True,
        check=False,
    )
    if r.returncode:
        return None, "the repository's commits could not be read (git rev-parse failed)"
    if r.stdout.strip() == "true":
        return None, "the clone is shallow, so its commit hashes cannot all be read"
    r = subprocess.run(
        ["git", "-C", str(root), "rev-list", "--all"], capture_output=True, text=True, check=False
    )
    if r.returncode:
        return None, "the repository's commits could not be read (git rev-list failed)"
    return set(r.stdout.split()), None


def commit_tokens(text: str, commits: set[str]) -> list[str]:
    """The hex strings in `text` (7 to 40 characters) that are a commit of the repository or the
    start of one. A string of digits only counts from 12 characters, so dates and counts in run
    files are not taken for hashes."""
    by7: dict[str, list[str]] = {}
    for c in commits:
        by7.setdefault(c[:7], []).append(c)
    found = []
    for m in _HEX_RE.finditer(text):
        t = m.group(0)
        if t.isdigit() and len(t) < 12:
            continue
        if any(c.startswith(t) for c in by7.get(t[:7], ())):
            found.append(t)
    return found


def supplement_text_violations(
    text: str, what: str, terms: dict[str, str], commits: set[str]
) -> list[str]:
    """T4.6 on one text: the T4.3 terms, a home-directory path and a commit hash of the
    repository."""
    errs = [
        e.replace("anon: ", "supplement: ", 1).replace("(T4.3)", "(T4.6)")
        for e in anon_violations(text, what, terms)
    ]
    if HOME_RE.search(text):
        errs.append(f"supplement: {what} holds a home-directory path (T4.6)")
    if commit_tokens(text, commits):
        errs.append(f"supplement: {what} holds a commit hash of the repository (T4.6)")
    return errs


def _supp_read(name: str, data: bytes, depth: int) -> tuple[list[tuple[str, bytes]], list[str]]:
    """What a member holds, read by its content, not its name: [(name, text bytes)] and the
    reasons a part could not be read (each one a violation). A ZIP is opened (up to
    _SUPP_MAX_DEPTH levels), gzip, bzip2 and xz are inflated, a PDF is read as T4.3 reads it
    (pdf_streams_text: FlateDecode streams inflated, hex, UTF-16 and escaped literal strings
    decoded), UTF-16 with a byte-order mark is decoded; other bytes that are not UTF-8 are not
    read."""
    if data[:4] == b"PK\x03\x04" or data[:4] == b"PK\x05\x06":
        if depth >= _SUPP_MAX_DEPTH:
            return [], [f"{name} is a ZIP nested deeper than {_SUPP_MAX_DEPTH} levels; not read"]
        try:
            with zipfile.ZipFile(io.BytesIO(data)) as z:
                return _supp_zip(z, f"{name}!", depth + 1)
        except (zipfile.BadZipFile, OSError, EOFError, RuntimeError) as exc:
            return [], [f"{name} could not be read as a ZIP ({exc.__class__.__name__})"]
    for magic, opener, kind in (
        (b"\x1f\x8b", lambda b: gzip.GzipFile(fileobj=b), "gzip"),
        (b"BZh", bz2.BZ2File, "bzip2"),
        (b"\xfd7zXZ\x00", lzma.LZMAFile, "xz"),
    ):
        if data.startswith(magic):
            try:
                with opener(io.BytesIO(data)) as f:
                    inner = f.read(_SUPP_INFLATE_MAX + 1)
            except (OSError, EOFError, lzma.LZMAError) as exc:
                return [], [f"{name} could not be read as {kind} ({exc.__class__.__name__})"]
            if len(inner) > _SUPP_INFLATE_MAX:
                return [], [f"{name} inflates past {_SUPP_INFLATE_MAX} bytes; not read"]
            return _supp_read(f"{name}!", inner, depth)
    if data.startswith(b"%PDF"):
        text, bad = pdf_streams_text(data)
        return [(name, text.encode("utf-8", "surrogatepass"))], [f"{name} {b}" for b in bad]
    if data[:2] in (b"\xff\xfe", b"\xfe\xff"):
        try:
            return [(name, data.decode("utf-16").encode("utf-8"))], []
        except UnicodeDecodeError:
            return [], [f"{name} could not be read as UTF-16"]
    try:
        data.decode("utf-8")
        text = b"\x00" not in data  # text files hold no NUL bytes; a tar or binary format does
    except UnicodeDecodeError:
        text = False
    if not text:
        return [], [f"{name} is not text and not a format the check reads; not read"]
    return [(name, data)], []


def _supp_zip(
    z: zipfile.ZipFile, prefix: str, depth: int
) -> tuple[list[tuple[str, bytes]], list[str]]:
    texts: list[tuple[str, bytes]] = []
    bad: list[str] = []
    if z.comment:
        texts.append((f"{prefix}(archive comment)", z.comment))
    for info in z.infolist():
        name = f"{prefix}{info.filename}"
        texts.append((f"{name} (name)", info.filename.encode("utf-8")))
        if ".git" in re.split(r"[/!]", info.filename):
            bad.append(f"{name} is in a .git directory")
        if info.comment:
            texts.append((f"{name} (comment)", info.comment))
        if info.is_dir():
            continue
        if info.file_size > _SUPP_MEMBER_MAX:
            bad.append(f"{name} is larger than {_SUPP_MEMBER_MAX} bytes; not read")
            continue
        try:
            data = z.read(info)
        except (zipfile.BadZipFile, OSError, EOFError, RuntimeError, zlib.error) as exc:
            bad.append(f"{name} could not be read ({exc.__class__.__name__})")
            continue
        t, b = _supp_read(name, data, depth)
        texts += t
        bad += b
    return texts, bad


def supplement_violations(
    zpath: Path, where: str, terms: dict[str, str], commits: set[str]
) -> list[str]:
    """T4.6: the ZIP is at most SUPPLEMENT_MAX_BYTES; it holds no `.git` directory at any depth;
    no member's name, comment or content holds a T4.3 term, the repository's name, a
    home-directory path or a commit hash of the repository; and every member is read (a member
    the check cannot read is a violation, never a pass)."""
    errs: list[str] = []
    size = zpath.stat().st_size
    if size > SUPPLEMENT_MAX_BYTES:
        errs.append(
            f"supplement: {where} is {size} bytes, over TMLR's 100 MB limit "
            f"({SUPPLEMENT_MAX_BYTES} bytes) (T4.6)"
        )
    try:
        z = zipfile.ZipFile(zpath)
    except (zipfile.BadZipFile, OSError) as exc:
        return errs + [
            f"supplement: {where} is not a readable ZIP ({exc.__class__.__name__}) (T4.6)"
        ]
    with z:
        texts, bad = _supp_zip(z, "", 0)
    errs += [f"supplement: {where} member {b} (T4.6)" for b in bad]
    for name, data in texts:
        text = data.decode("utf-8", "replace")
        errs += supplement_text_violations(text, f"{where} member {name}", terms, commits)
    return errs


def supplement_zip(ctx: Ctx) -> Path:
    return ctx.zip if ctx.zip is not None else ctx.project / SUPPLEMENT_ZIP


def check_supplement(ctx: Ctx) -> list[str]:
    zpath = supplement_zip(ctx)
    if not zpath.is_file():
        builder = "scripts/paper/build_supplement.py"
        return [f"supplement: {ctx.rel(zpath)} missing; {builder} builds it (T4.6)"]
    terms = anon_terms(ctx.project)
    if "the author's name" not in terms.values():
        cff = ctx.rel(ctx.project / "CITATION.cff")
        return [f"supplement: {cff} names no author; there is no name to look for (T4.6)"]
    commits, why = repo_commits(ctx.root)
    if commits is None:
        return [f"supplement: {why}; T4.6 cannot check for them"]
    return supplement_violations(zpath, ctx.rel(zpath), terms, commits)


def supplement_present(ctx: Ctx) -> bool:
    """`all` checks the ZIP it is given (`--zip`); a local build left in build/ is not read,
    so `all` gives the same answer on every checkout."""
    return ctx.zip is not None


# ---------------------------------------------------------------- package (R4: T4.1, T4.2)

STATEMENT_KEYS = (
    "data_and_code_availability",
    "prior_versions",
    "preregistration",
    "language_model_assistance",
    "competing_interests",
)
PACKAGE_TEXT_FILES = ("cover_letter.md", "form_guide.md")
# abstract.txt is the abstract the author pastes into the submission form (CONA-221). It is not
# one of T4.1's required files: it is checked when the package has it (CR22).
ABSTRACT_FILE = "abstract.txt"
# The build record of the package manuscript (CI run, commit, sha256; CONA-206).
PROVENANCE = "manuscript.provenance.yaml"
DOI_RE = re.compile(r"10\.\d{4,9}/[^\s\"'<>()\]\[,;]+", re.IGNORECASE)


def chosen_dir(ctx: Ctx, sub: str) -> Path | None:
    slug = chosen_slug(ctx)
    return ctx.pr_dir / sub / slug if slug else None


def _statement_text(value: Any) -> str:
    """A statement is text, or a mapping whose `text` is the statement (other keys, such as the
    author's confirmation, describe it)."""
    if isinstance(value, dict):
        value = value.get("text")
    return value.strip() if isinstance(value, str) else ""


# ------------------------------------------------- the plain-text abstract (T4.1; CONA-221)

# The abstract field of OpenReview's journal submission form, which TMLR runs on: `maxLength`
# 5000 in openreview-py openreview/journal/invitation.py (evidence/tmlr/, the pinned commit).
ABSTRACT_MAX_CHARS = 5000
# The generated-number macros: scripts/paper/fill_v060_*.py name them \resX... and \explX...
_GENERATED_NAME_RE = re.compile(r"\\(?:res|expl)[A-Z][A-Za-z]*")
_ABSTRACT_RE = re.compile(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", re.DOTALL)
# A TeX comment also eats its line end and the next line's leading blanks.
_TEX_COMMENT_RE = re.compile(r"(?<!\\)%[^\n]*(?:\n[ \t]*)?")
_CITE_RE = re.compile(r"~?\\cite[A-Za-z]*\*?(?:\[[^\]]*\])*\{[^{}]*\}")
_TEXTSC_RE = re.compile(r"\\textsc\{([^{}]*)\}")
_MATH_NUMBER_RE = re.compile(r"\$(\d+(?:\.\d+)?)\$")
# A value may hold one level of braces: a negative number is written \ensuremath{-0.715}.
_NEWCOMMAND_RE = re.compile(r"\\newcommand\{\\([A-Za-z]+)\}\{((?:[^{}\n]|\{[^{}\n]*\})*)\}")
_ENSUREMATH_RE = re.compile(r"\\ensuremath\{([^{}]*)\}")
_MACRO_USE_RE = re.compile(r"\\([A-Za-z]+)(\{\})?")
# What is not plain text outside math: a command, a TeX escape (\%, \&, ...) or a brace.
_NOT_PLAIN_RE = re.compile(r"\\[A-Za-z]+|\\.|[{}]")
_INLINE_MATH_RE = re.compile(r"\$[^$]*\$")


class AbstractError(ValueError):
    """paper.tex's abstract cannot be written as the plain text the form takes."""


def generated_macros(project: Path) -> dict[str, str]:
    """The generated numbers: each `\\newcommand{\\name}{value}` of the generated sections."""
    macros: dict[str, str] = {}
    for rel in GENERATED:
        f = project / rel
        if f.is_file():
            text = f.read_text(encoding="utf-8", errors="replace")
            for name, value in _NEWCOMMAND_RE.findall(text):
                macros[name] = _ENSUREMATH_RE.sub(r"\1", value)
    return macros


def abstract_plain_text(project: Path) -> str:
    """The abstract environment of paper.tex as the plain text the author pastes into the form:
    comments and citation marks removed, small capitals unwrapped, a bare number in math taken
    out of it, each generated number written out, ties and line breaks one space. Formulas stay
    TeX, which the form accepts. Raises AbstractError when what is left is not plain text: a
    generated number that is not defined, or a command, TeX escape or brace outside math."""
    tex_path = project / "paper" / "paper.tex"
    if not tex_path.is_file():
        raise AbstractError("paper/paper.tex not found")
    tex = _TEX_COMMENT_RE.sub("", tex_path.read_text(encoding="utf-8", errors="replace"))
    found = _ABSTRACT_RE.findall(tex)
    if len(found) != 1:
        raise AbstractError(
            "paper/paper.tex has no abstract environment"
            if not found
            else f"paper/paper.tex has {len(found)} abstract environments, not one"
        )
    body = _CITE_RE.sub("", found[0])
    body = _TEXTSC_RE.sub(r"\1", body)
    body = _MATH_NUMBER_RE.sub(r"\1", body)
    macros = generated_macros(project)
    body = _MACRO_USE_RE.sub(lambda m: macros.get(m.group(1), m.group(0)), body)
    text = " ".join(body.replace("~", " ").split())
    undefined = _GENERATED_NAME_RE.findall(text)
    if undefined:
        raise AbstractError(
            f"paper/paper.tex's abstract uses {', '.join(sorted(set(undefined)))}, which no "
            "generated section defines"
        )
    outside = _NOT_PLAIN_RE.findall(_INLINE_MATH_RE.sub(" ", text))
    if outside:
        raise AbstractError(
            f"paper/paper.tex's abstract keeps {', '.join(sorted(set(outside)))} outside math, "
            "not plain text"
        )
    return text


def _abstract_errors(ctx: Ctx, d: Path, W: str) -> list[str]:
    """T4.1 (CONA-221): abstract.txt is paper.tex's abstract as plain text, generated numbers
    written out, within the form's character limit."""
    got = (d / ABSTRACT_FILE).read_text(encoding="utf-8", errors="replace").rstrip("\n")
    errs: list[str] = []
    if len(got) > ABSTRACT_MAX_CHARS:
        errs.append(
            f"package: {W}/{ABSTRACT_FILE} is {len(got)} characters, over the form's "
            f"{ABSTRACT_MAX_CHARS:,} (T4.1)"
        )
    try:
        want = abstract_plain_text(ctx.project)
    except AbstractError as exc:
        return errs + [f"package: {W}/{ABSTRACT_FILE} cannot be checked: {exc} (T4.1)"]
    if got != want:
        i = next((k for k, (a, b) in enumerate(zip(got, want)) if a != b), min(len(got), len(want)))
        errs.append(
            f"package: {W}/{ABSTRACT_FILE} is not the abstract of "
            f"{ctx.rel(ctx.project / 'paper' / 'paper.tex')} with the generated numbers written "
            f"out, from character {i + 1}: the file has {got[i : i + 40]!r}, paper.tex gives "
            f"{want[i : i + 40]!r} (T4.1)"
        )
    return errs


def check_package(ctx: Ctx) -> list[str]:
    """T4.1: the chosen venue's package holds the manuscript PDF, the cover letter, the form
    guide and the five statements, and its plain-text abstract, when it has one, is paper.tex's
    (CR22); T4.2: every checklist item has an https source and is met."""
    d = chosen_dir(ctx, "package")
    if d is None:
        return ["package: venues.yaml names no chosen venue, so there is no package (T4.1)"]
    W = ctx.rel(d)
    errs: list[str] = []
    if not (d / MANUSCRIPT_PDF).is_file():
        errs.append(
            f"package: {W}/{MANUSCRIPT_PDF} missing, the manuscript in the venue's format (T4.1)"
        )
    elif (d / PROVENANCE).is_file():
        rec, lerrs = load_yaml(d / PROVENANCE)
        want = rec.get("sha256") if not lerrs and isinstance(rec, dict) else None
        got = hashlib.sha256((d / MANUSCRIPT_PDF).read_bytes()).hexdigest()
        if lerrs:
            errs.extend(f"package: {W}/{e} (T4.1)" for e in lerrs)
        elif not isinstance(rec, dict):
            errs.append(f"package: {W}/{PROVENANCE} is not a mapping (T4.1)")
        elif not isinstance(want, str) or not want.strip():
            errs.append(f"package: {W}/{PROVENANCE} has no sha256 of the manuscript (T4.1)")
        elif want != got:
            errs.append(
                f"package: {W}/{MANUSCRIPT_PDF} sha256 {got[:12]} is not the {PROVENANCE} "
                f"sha256 ({str(want)[:12]}): the manuscript is not the build its record names (T4.1)"
            )
    for name in PACKAGE_TEXT_FILES:
        f = d / name
        if not f.is_file():
            errs.append(f"package: {W}/{name} missing (T4.1)")
        elif not f.read_text(encoding="utf-8", errors="replace").strip():
            errs.append(f"package: {W}/{name} is empty (T4.1)")
    abstract = d / ABSTRACT_FILE
    if abstract.is_file():
        if not abstract.read_text(encoding="utf-8", errors="replace").strip():
            errs.append(f"package: {W}/{ABSTRACT_FILE} is empty (T4.1)")
        else:
            errs += _abstract_errors(ctx, d, W)

    if not (d / "statements.yaml").is_file():
        errs.append(f"package: {W}/statements.yaml missing (T4.1)")
    else:
        doc, lerrs = load_yaml(d / "statements.yaml")
        if lerrs or not isinstance(doc, dict):
            errs += lerrs or [f"package: {W}/statements.yaml top level must be a mapping (T4.1)"]
        else:
            for key in STATEMENT_KEYS:
                if not _statement_text(doc.get(key)):
                    errs.append(f"package: {W}/statements.yaml {key} is missing or empty (T4.1)")
            prior = _statement_text(doc.get("prior_versions"))
            dois = paper_dois(ctx.project)
            if prior and not any(m.rstrip(".").lower() in dois for m in DOI_RE.findall(prior)):
                errs.append(
                    f"package: {W}/statements.yaml prior_versions gives no DOI of the paper (T4.1)"
                )

    if not (d / "checklist.yaml").is_file():
        errs.append(f"package: {W}/checklist.yaml missing (T4.2)")
        return errs
    doc, lerrs = load_yaml(d / "checklist.yaml")
    if lerrs:
        return errs + lerrs
    items = doc.get("items") if isinstance(doc, dict) else None
    if not isinstance(items, list) or not items:
        return errs + [f"package: {W}/checklist.yaml lists no author-guideline item (T4.2)"]
    for i, it in enumerate(items):
        if not isinstance(it, dict):
            errs.append(f"package: {W}/checklist.yaml items[{i}] is not a mapping (T4.2)")
            continue
        name = it.get("item") if filled(it.get("item")) else f"items[{i}]"
        if https_host(it.get("source_url")) is None:
            errs.append(f"package: checklist item {name!r} needs an https:// source_url (T4.2)")
        if it.get("met") is not True:
            errs.append(
                f"package: checklist item {name!r} is not met (met: {it.get('met')!r}) (T4.2)"
            )
    return errs


def package_present(ctx: Ctx) -> bool:
    d = chosen_dir(ctx, "package")
    return d is not None and d.is_dir()


# ---------------------------------------------------------------- evidence (R5: T5.1, T5.2)

EVIDENCE_KINDS = ("policy", "board", "receipt", "editor", "review", "decision", "other")
CAPTURED_KINDS = ("policy", "board")  # T5.1: a capture of a venue page
MESSAGE_KINDS = ("receipt", "editor", "review", "decision")  # T5.2: a venue message, dated


def _venue_domains(ctx: Ctx, slug: str) -> list[str] | None:
    doc, errs = load_yaml(ctx.pr_dir / "venues.yaml")
    for v in (doc.get("shortlist") or []) if not errs and isinstance(doc, dict) else []:
        if isinstance(v, dict) and v.get("slug") == slug and isinstance(v.get("domains"), list):
            return [str(x).lower() for x in v["domains"]]
    return None


def _item_date(it: dict) -> dt.date | None:
    if "date" in it:
        return parse_date(it.get("date"))
    t = parse_datetime(it.get("captured_at"))
    return t.date() if t else None


def check_evidence(ctx: Ctx) -> list[str]:
    """T5.1: the chosen venue's index holds a policy and a board item, each a capture (URL,
    capture time, file whose sha256 matches); T5.2: each venue message is an item with its kind
    and date, and items are in date order."""
    d = chosen_dir(ctx, "evidence")
    if d is None:
        return ["evidence: venues.yaml names no chosen venue, so there is no evidence index (T5.1)"]
    W = f"{ctx.rel(d)}/index.yaml"
    if not (d / "index.yaml").is_file():
        return [f"evidence: {W} missing (T5.1)"]
    doc, errs = load_yaml(d / "index.yaml")
    if errs:
        return errs
    items = doc.get("items") if isinstance(doc, dict) else None
    if not isinstance(items, list):
        return [f"evidence: {W} items must be a list (T5.1)"]
    domains = _venue_domains(ctx, d.name)
    if domains is None:
        errs.append(
            f"evidence: venues.yaml gives no domains for the chosen venue {d.name}, so no "
            "capture's host can be checked (T5.1)"
        )
        domains = []
    kinds: set[str] = set()
    last: dt.date | None = None
    for i, it in enumerate(items):
        where = f"evidence: {W} items[{i}]"
        if not isinstance(it, dict):
            errs.append(f"{where} is not a mapping (T5.1)")
            continue
        kind = it.get("kind")
        if kind not in EVIDENCE_KINDS:
            errs.append(f"{where} kind {kind!r} is not one of {', '.join(EVIDENCE_KINDS)} (T5.2)")
            continue
        kinds.add(kind)
        where = f"{where} ({kind})"
        if kind in CAPTURED_KINDS:
            cap = {**it, "url": it.get("source_url")}
            errs += [f"{e} (T5.1)" for e in check_capture(ctx, cap, where, domains)]
        else:
            if kind in MESSAGE_KINDS and parse_date(it.get("date")) is None:
                errs.append(f"{where} needs its date (T5.2)")
            rel = it.get("file")
            path = ctx.pr_dir / rel if isinstance(rel, str) and rel else None
            if path is None or not path.is_file() or not path.resolve().is_relative_to(ctx.pr_dir):
                errs.append(f"{where}: file {rel!r} not found under {ctx.rel(ctx.pr_dir)} (T5.2)")
            elif hashlib.sha256(path.read_bytes()).hexdigest() != str(it.get("sha256", "")).lower():
                errs.append(f"{where}: sha256 of {rel} does not match (T5.2)")
        when = _item_date(it)
        if when is not None:
            if last is not None and when < last:
                errs.append(
                    f"{where} dated {when} comes after an item dated {last}: items must be in date order (T5.2)"
                )
            last = max(last, when) if last else when
    for kind in CAPTURED_KINDS:
        if kind not in kinds:
            errs.append(f"evidence: {W} holds no {kind} item (T5.1)")
    return errs


def evidence_present(ctx: Ctx) -> bool:
    d = chosen_dir(ctx, "evidence")
    return d is not None and (d / "index.yaml").is_file()


# ---------------------------------------------------------------- dispatch


@dataclass
class Deliverable:
    name: str
    files: tuple[str, ...]  # PR-dir-relative files that make the deliverable present
    run: Callable[[Ctx], list[str]]
    named_files: tuple[str, ...] = ()  # files required only when the deliverable is named
    present: Callable[[Ctx], bool] | None = None  # for `all`, in place of `files`


def deliverables() -> dict[str, Deliverable]:
    return {
        "lock": Deliverable("lock", (), check_lock),
        "venues": Deliverable("venues", ("venues.yaml",), check_venues),
        "review": Deliverable("review", ("review_report.yaml",), check_review),
        "changes": Deliverable("changes", (), check_changes, ("change_list.yaml",)),
        "citations": Deliverable("citations", ("citations.yaml",), check_citations),
        "caltech": Deliverable("caltech", (), check_caltech),
        "anon": Deliverable("anon", (), check_anon, present=anon_present),
        "supplement": Deliverable("supplement", (), check_supplement, present=supplement_present),
        "package": Deliverable("package", (), check_package, present=package_present),
        "evidence": Deliverable("evidence", (), check_evidence, present=evidence_present),
    }


def main(argv: list[str] | None = None, out: Callable[[str], None] = print) -> int:
    table = deliverables()
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("deliverable", choices=[*table, "all"])
    ap.add_argument("--root", type=Path, help="repository root (default: git top level)")
    ap.add_argument("--pr-dir", type=Path, help="peer-review directory")
    ap.add_argument("--approvals", type=Path, help="approvals.md of the workstream")
    ap.add_argument("--today", type=dt.date.fromisoformat, help="date the check runs as")
    ap.add_argument("--pdf", type=Path, help="anon: the PDF to read (default: the package's)")
    ap.add_argument("--zip", type=Path, help="supplement: the ZIP to read (default: the build's)")
    args = ap.parse_args(argv)

    if args.root is None:
        top = subprocess.run(
            ["git", "rev-parse", "--show-toplevel"], capture_output=True, text=True, check=False
        ).stdout.strip()
        args.root = Path(top or ".")
    root = args.root.resolve()
    project = root / PROJECT_REL
    ctx = Ctx(
        root=root,
        project=project,
        pr_dir=(args.pr_dir or project / PR_REL).resolve(),
        approvals=(args.approvals or root / APPROVALS_REL).resolve(),
        today=args.today or dt.datetime.now(dt.timezone.utc).date(),
        pdf=args.pdf.resolve() if args.pdf else None,
        zip=args.zip.resolve() if args.zip else None,
    )

    def run(d: Deliverable) -> list[str]:
        """A deliverable's violations; malformed input that a rule did not anticipate is one
        violation line, never a traceback."""
        try:
            return d.run(ctx)
        except Exception as exc:  # noqa: BLE001
            return [f"{d.name}: malformed input ({exc.__class__.__name__}: {exc})"]

    errs: list[str] = []
    if args.deliverable == "all":
        for d in table.values():
            if d.present is not None:
                if d.present(ctx):
                    errs += run(d)
            elif all((ctx.pr_dir / f).exists() for f in d.files) or not d.files:
                errs += run(d)
    else:
        d = table[args.deliverable]
        missing = [f for f in (*d.files, *d.named_files) if not (ctx.pr_dir / f).exists()]
        errs = [f"{d.name}: {ctx.rel(ctx.pr_dir / f)} missing" for f in missing] or run(d)
    for e in errs:
        out(e)
    return 1 if errs else 0


if __name__ == "__main__":
    sys.exit(main())
