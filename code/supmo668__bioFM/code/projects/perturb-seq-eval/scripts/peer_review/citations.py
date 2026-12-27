#!/usr/bin/env python3
"""Citation collector (C8 of airdlc/context/perturb-seq-peer-review/AND.md, R8).

    citations.py collect --month YYYY-MM [--file PR/citations.yaml] [--dry-run] [--partial]
                         [--sources openalex,datacite,...] [--scholar-count N --scholar-capture FILE]

Reads open citation sources for every DOI of each tracked paper and appends one entry per tracked
paper for the month. A source that fails, rate-limits after three tries, or knows none of the DOIs
is recorded `not read` (T8.4); the run still exits 0. Google Scholar is never fetched: its count
comes only from the author's dated profile capture (K5), otherwise it is `not read`.
A count is the sum over the paper's DOIs of the source's citation count for each DOI.
"""

from __future__ import annotations

import argparse
import datetime as dt
import re
import sys
import time
from collections.abc import Callable
from pathlib import Path
from urllib.parse import quote

import requests
import yaml

PR_DEFAULT = Path(__file__).resolve().parents[2] / "paper" / "peer_review"
NOT_READ = "not read"
TRIES = 3
TIMEOUT = 20
USER_AGENT = "perturb-seq-eval-citations/1.0 (open citation log; contact via repository issues)"


class Retryable(Exception):
    """A rate limit or server error: worth another try."""


def _get(session: requests.Session, url: str) -> dict | list | None:
    r = session.get(url, timeout=TIMEOUT)
    if r.status_code == 404:
        return None
    if r.status_code == 429 or r.status_code >= 500:
        raise Retryable(f"HTTP {r.status_code} from {url}")
    r.raise_for_status()
    return r.json()


# Each source: (doi, session) -> None when the source does not know the DOI, or
#   (count, verify_url)                 a per-DOI count, summed over the DOIs;
#   (count, verify_url, work_id: str)   counted once per work (OpenAlex and Semantic Scholar map every
#                                       version and Figshare DOI of the paper to one work);
#   (count, verify_url, citing: list)   the union of citing records over all DOIs, without the
#                                       paper's own records (DataCite lists the paper's Figshare
#                                       versions as citations of its Zenodo concept DOI).
def openalex(doi: str, session) -> tuple[int, str, str] | None:
    url = f"https://api.openalex.org/works/doi:{quote(doi)}"
    j = _get(session, url)
    return None if j is None else (int(j["cited_by_count"]), url, str(j["id"]))


def datacite(doi: str, session) -> tuple[int, str, list[str]] | None:
    url = f"https://api.datacite.org/dois/{quote(doi)}"
    j = _get(session, url)
    if j is None:
        return None
    rel = (j["data"].get("relationships") or {}).get("citations") or {}
    citing = [str(c.get("id")) for c in rel.get("data") or []]
    return int(j["data"]["attributes"].get("citationCount") or 0), url, citing


def opencitations(doi: str, session) -> tuple[int, str, list[str]] | None:
    url = f"https://api.opencitations.net/index/v2/citations/doi:{quote(doi)}"
    j = _get(session, url)
    if j is None:
        return None
    citing = []
    for row in j:  # "citing" holds space-separated ids, e.g. "omid:br/... doi:10.x/y"
        ids = str(row.get("citing", "")).split()
        doi_ids = [i[4:] for i in ids if i.startswith("doi:")]
        citing.append(doi_ids[0] if doi_ids else (ids[0] if ids else str(row.get("oci"))))
    return len(citing), url, citing


def crossref(doi: str, session) -> tuple[int, str] | None:
    url = f"https://api.crossref.org/works/{quote(doi)}"
    j = _get(session, url)
    return None if j is None else (int(j["message"].get("is-referenced-by-count") or 0), url)


def semantic_scholar(doi: str, session) -> tuple[int, str, str] | None:
    url = f"https://api.semanticscholar.org/graph/v1/paper/DOI:{quote(doi)}?fields=citationCount,paperId"
    j = _get(session, url)
    return None if j is None else (int(j.get("citationCount") or 0), url, str(j.get("paperId")))


SOURCES: dict[str, Callable] = {
    "openalex": openalex,
    "datacite": datacite,
    "opencitations": opencitations,
    "crossref": crossref,
    "semantic_scholar": semantic_scholar,
}
VERIFY_URL = {  # where a person checks the figure, by the paper's first DOI
    "openalex": "https://api.openalex.org/works/doi:{doi}",
    "datacite": "https://api.datacite.org/dois/{doi}",
    "opencitations": "https://api.opencitations.net/index/v2/citations/doi:{doi}",
    "crossref": "https://api.crossref.org/works/{doi}",
    "semantic_scholar": "https://api.semanticscholar.org/graph/v1/paper/DOI:{doi}?fields=citationCount,paperId",
    "google_scholar": "https://scholar.google.com/scholar?q={doi}",
}


def _call(fn: Callable, doi: str, session) -> tuple[int, str] | None:
    for attempt in range(TRIES):
        try:
            return fn(doi, session)
        except Retryable:
            if attempt == TRIES - 1:
                raise
            time.sleep(2**attempt)
    return None


def own_record(doi: str, dois: list[str]) -> bool:
    d = re.sub(r"\.v\d+$", "", doi.strip().lower())
    return d in {re.sub(r"\.v\d+$", "", x.lower()) for x in dois}


def read_source(name: str, fn: Callable, dois: list[str], session) -> dict:
    """One source's count for a paper over all its DOIs (see the source contract above); any
    failure makes the whole source `not read` (T8.4)."""
    verify = VERIFY_URL.get(name, "https://doi.org/{doi}").format(doi=quote(dois[0]))
    summed, known = 0, 0
    works: dict[str, int] = {}
    citing: set[str] = set()
    own_dropped: set[str] = set()
    try:
        for doi in dois:
            got = _call(fn, doi, session)
            if got is None:
                continue
            known += 1
            if len(got) > 2 and isinstance(got[2], str):
                works[got[2]] = int(got[0])
            elif len(got) > 2:
                for c in got[2]:
                    key = str(c).strip().lower()
                    (own_dropped if own_record(key, dois) else citing).add(key)
            else:
                summed += int(got[0])
    except Exception as exc:  # noqa: BLE001 - every failure is recorded, never raised (T8.4)
        return {
            "source": name,
            "count": NOT_READ,
            "verify_url": verify,
            "note": f"{exc.__class__.__name__}: {str(exc)[:160]}",
        }
    if known == 0:
        return {
            "source": name,
            "count": NOT_READ,
            "verify_url": verify,
            "note": "no tracked DOI known to the source",
        }
    result = {
        "source": name,
        "count": summed + sum(works.values()) + len(citing),
        "verify_url": verify,
        "dois_known": known,
    }
    if works:
        result["works"] = len(works)
    if own_dropped:
        result["own_records_dropped"] = len(own_dropped)
    return result


def write_entries(text: str, want: list[dict]) -> str:
    """The file's text with its `entries` list set to `want`, keeping every comment above it
    (the header, the per-DOI notes): `entries:` is the file's last key, and only that section
    is rewritten. Falls back to a full dump only if the result does not read back as `want`."""
    old = yaml.safe_load(text) or {}
    block = yaml.safe_dump(want, sort_keys=False, allow_unicode=True, width=110) if want else "[]\n"
    m = re.search(r"(?m)^entries:.*$", text)
    candidate = ""
    if m:
        candidate = text[: m.start()] + "entries:" + ("\n" + block if want else " []\n")
    try:
        got = yaml.safe_load(candidate) if candidate else None
        if (
            isinstance(got, dict)
            and got.get("entries", []) == want
            and {k: v for k, v in got.items() if k != "entries"}
            == {k: v for k, v in old.items() if k != "entries"}
        ):
            return candidate
    except yaml.YAMLError:
        pass
    old["entries"] = want
    return yaml.safe_dump(old, sort_keys=False, allow_unicode=True, width=110)


MONTH_RE = re.compile(r"^\d{4}-(0[1-9]|1[0-2])$")


def collect(args, out: Callable[[str], None]) -> int:
    if not MONTH_RE.match(args.month):
        out(f"--month {args.month!r} is not YYYY-MM")
        return 2
    if args.now is not None:
        try:
            now = dt.datetime.fromisoformat(args.now.replace("Z", "+00:00"))
        except ValueError:
            now = None
        if now is None or now.tzinfo is None:
            out(f"--now {args.now!r} is not a UTC ISO 8601 time")
            return 2
    path: Path = args.file
    text = path.read_text()
    doc = yaml.safe_load(text) or {}
    entries = doc.get("entries") or []
    names = [n.strip() for n in args.sources.split(",")] if args.sources else list(SOURCES)
    # CR9: the entry lists exactly the named open sources, so a name that is not a source is a
    # usage error (nothing is written); google_scholar may be named and is written once anyway.
    unknown = [n for n in names if n not in SOURCES and n != "google_scholar"]
    if unknown:
        out(
            f"--sources: unknown source {', '.join(repr(n) for n in unknown)}; "
            f"choose from {','.join([*SOURCES, 'google_scholar'])}"
        )
        return 2
    made_at = args.now or dt.datetime.now(dt.timezone.utc).replace(
        microsecond=0
    ).isoformat().replace("+00:00", "Z")
    session = requests.Session()
    session.headers["User-Agent"] = USER_AGENT
    new: list[dict] = []
    replaced: list[dict] = []
    for paper in doc.get("tracked") or []:
        same = [
            e for e in entries if e.get("month") == args.month and e.get("paper") == paper["key"]
        ]
        if any(e.get("partial") is not True for e in same):
            out(f"{paper['key']} {args.month}: an entry exists; not collected again")
            return 1
        replaced += same  # a partial entry (the delivery month's) is replaced by the new one
        dois = [str(d) for d in paper.get("dois") or []]
        if not dois:
            out(f"{paper['key']}: no DOIs tracked; every source is not read")
        sources = (
            [read_source(n, SOURCES[n], dois, session) for n in names if n in SOURCES]
            if dois
            else [
                {
                    "source": n,
                    "count": NOT_READ,
                    "verify_url": "https://doi.org/",
                    "note": "no DOIs tracked",
                }
                for n in names
                if n in SOURCES
            ]
        )
        gs = {
            "source": "google_scholar",
            "count": NOT_READ,
            "verify_url": VERIFY_URL["google_scholar"].format(doi=quote(dois[0] if dois else "")),
        }
        if args.scholar_count is not None and args.scholar_capture:
            gs.update(count=args.scholar_count, capture_file=args.scholar_capture)
        sources.append(gs)
        entry = {"month": args.month, "paper": paper["key"], "made_at": made_at}
        if args.partial:
            entry["partial"] = True
        entry["sources"] = sources
        new.append(entry)
        for s in sources:
            out(
                f"{paper['key']} {args.month} {s['source']}: {s['count']}"
                + (f" ({s['note']})" if s.get("note") else "")
            )
    if args.dry_run:
        out("dry run: nothing written")
        return 0
    kept = [e for e in entries if not any(e is r for r in replaced)]
    path.write_text(write_entries(text, kept + new))
    if replaced:
        out(f"replaced {len(replaced)} partial entr{'y' if len(replaced) == 1 else 'ies'}")
    out(f"wrote {len(new)} entr{'y' if len(new) == 1 else 'ies'} to {path}")
    return 0


def main(argv: list[str] | None = None, out: Callable[[str], None] = print) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("collect")
    c.add_argument("--month", required=True, help="YYYY-MM")
    c.add_argument("--file", type=Path, default=PR_DEFAULT / "citations.yaml")
    c.add_argument("--dry-run", action="store_true")
    c.add_argument("--partial", action="store_true", help="the delivery month's entry (T8.2)")
    c.add_argument("--sources", help="comma-separated subset of " + ",".join(SOURCES))
    c.add_argument("--now", help="made_at to record (UTC ISO 8601); default now")
    c.add_argument("--scholar-count", type=int)
    c.add_argument(
        "--scholar-capture", help="PR-relative path of the author's dated Scholar capture (K5)"
    )
    args = ap.parse_args(argv)
    return collect(args, out)


if __name__ == "__main__":
    sys.exit(main())
