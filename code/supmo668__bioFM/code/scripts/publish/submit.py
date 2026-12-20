#!/usr/bin/env python3
"""Publish to Zenodo / Figshare / OSF from a single ``publish.yml``.

Usage (run from repo root unless ``--config`` overrides path):

    python scripts/publish/submit.py validate
    python scripts/publish/submit.py zenodo          [--dry-run] [--sandbox] [--draft]
    python scripts/publish/submit.py zenodo-replace-files --confirm-replace <deposit_id> [--sandbox]
    python scripts/publish/submit.py zenodo-publish  --confirm-publish <deposit_id> [--sandbox]
    python scripts/publish/submit.py figshare        [--dry-run]
    python scripts/publish/submit.py osf             [--dry-run]
    python scripts/publish/submit.py all             [--dry-run] [--sandbox]

All commands honour ``--config path/to/publish.yml`` (default: ``./publish.yml``).

Tokens read from env vars (or a ``.env`` file at repo root via python-dotenv):

    ZENODO_TOKEN   — Zenodo personal access token (scopes: deposit:write, deposit:actions)
    ZENODO_SANDBOX_TOKEN — sandbox token used when ``--sandbox``
    FIGSHARE_TOKEN — Figshare personal token
    OSF_TOKEN      — OSF personal access token (scope: osf.full_write)

Outputs:
    artifacts/publish/dois.json  — accumulated DOIs + URLs per venue (when publish.yml names
                                   no ``state_file``)
    <state_file>                 — publish.yml's ``state_file`` (relative to publish.yml): the
                                   tracked deposit record, written instead of dois.json

Zenodo draft (``zenodo --draft``): create the deposition with a reserved DOI, upload the files,
attach the metadata and STOP — the publish action is never called (a published record cannot be
deleted). The deposit id and reserved DOI go to the state file. ``venues.zenodo.draft_only: true``
makes a production run without ``--draft`` refuse before any call; the sandbox is exempt.
``venues.<figshare|osf>.dry_run_only: true`` makes any run of that venue without ``--dry-run``
refuse before any call, and ``all`` refuses a real run while any enabled venue is guarded.

The recorded draft (HACA-520). Both commands act on the deposit the state file records and never
create one; each needs a confirm flag naming that deposit id, and refuses before any call without
it. With ``--sandbox`` they take only ``ZENODO_SANDBOX_TOKEN``, never the production token.

* ``zenodo-replace-files`` deletes the draft's files and uploads the config's artifacts to the same
  deposit (same reserved DOI), then rewrites the state file's ``files`` from the bytes it sent. The
  list is emptied and ``replace_pending`` set before the first delete, so an interrupted replace
  blocks ``zenodo-publish`` until a rerun completes it.
* ``zenodo-publish`` publishes the recorded draft. ``draft_only`` guards the ordinary ``zenodo``
  run only; this command is gated by ``--confirm-publish``. It refuses unless the record carries
  a reserved DOI, the deposit is ``unsubmitted``, its reserved DOI is the recorded one, and the files on it (downloaded and
  hashed) are exactly the recorded SHA-256 list. On success it records the DOI, ``published: true``
  and the record URL. This is the irreversible step: a published record cannot be deleted.

Design invariants:
    * Idempotent where the venue allows it (OSF: create-if-missing; Zenodo/Figshare: one-shot only).
    * Tokens never logged; redacted in exceptions.
    * Dry-run actually hits GET endpoints for validation but skips POST/PUT/PATCH/DELETE.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

try:
    import httpx
except ImportError:
    sys.exit("install httpx: poetry add httpx or pip install httpx")

try:
    import yaml
except ImportError:
    sys.exit("install pyyaml: poetry add pyyaml or pip install pyyaml")


# ---------------------------------------------------------------------------
# Config
# ---------------------------------------------------------------------------


@dataclass
class Author:
    name: str
    orcid: str | None = None
    affiliation: str | None = None


@dataclass
class ArtifactFile:
    path: Path
    description: str = ""


@dataclass
class VenueConfig:
    enabled: bool = False
    extra: dict[str, Any] = field(default_factory=dict)


@dataclass
class PublishConfig:
    title: str
    description: str
    authors: list[Author]
    keywords: list[str]
    license: str
    version: str
    artifacts: list[ArtifactFile]
    venues: dict[str, VenueConfig]
    related_url: str | None = None
    state_file: Path | None = None

    @classmethod
    def load(cls, path: Path) -> "PublishConfig":
        with path.open() as f:
            d = yaml.safe_load(f)
        return cls(
            title=d["title"],
            description=d["description"],
            authors=[Author(**a) for a in d["authors"]],
            keywords=list(d.get("keywords", [])),
            license=d["license"],
            version=d["version"],
            artifacts=[
                ArtifactFile(path=Path(a["path"]), description=a.get("description", ""))
                for a in d["artifacts"]
            ],
            venues={
                name: VenueConfig(
                    enabled=bool(body.get("enabled", False)),
                    extra={k: v for k, v in body.items() if k != "enabled"},
                )
                for name, body in d.get("venues", {}).items()
            },
            related_url=d.get("related_url"),
            state_file=(path.parent / d["state_file"]) if d.get("state_file") else None,
        )


def _redact(token: str | None) -> str:
    if not token:
        return "(missing)"
    return f"{token[:4]}…{token[-4:]}" if len(token) > 8 else "(short)"


# ---------------------------------------------------------------------------
# State + DOI log
# ---------------------------------------------------------------------------


STATE_PATH = Path("artifacts/publish/state.json")
DOIS_PATH = Path("artifacts/publish/dois.json")


def _load_json(path: Path) -> dict:
    if not path.exists():
        return {}
    return json.loads(path.read_text())


def _save_json(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")


def _record_doi(venue: str, doi: str, url: str, extra: dict[str, Any] | None = None) -> None:
    dois = _load_json(DOIS_PATH)
    dois[venue] = {"doi": doi, "url": url, "recorded_at": int(time.time())}
    if extra:
        dois[venue].update(extra)
    _save_json(DOIS_PATH, dois)


def _record(cfg: PublishConfig, venue: str, payload: dict[str, Any]) -> None:
    """Record a venue's outcome in the config's state file, or in dois.json without one."""
    if cfg.state_file is None:
        doi = payload.get("doi") or payload.get("reserved_doi", "")
        _record_doi(venue, doi, payload.get("url", ""), extra=payload)
        return
    state = _load_json(cfg.state_file)
    state[venue] = {**payload, "recorded_at": int(time.time())}
    _save_json(cfg.state_file, state)


def _dry_run_only_refusal(cfg: PublishConfig, venue: str, dry: bool) -> str | None:
    """The refusal message when ``venue`` is guarded as dry-run only and this run is real."""
    if not dry and cfg.venues.get(venue, VenueConfig()).extra.get("dry_run_only"):
        return (f"ERROR: venues.{venue}.dry_run_only is set: only --dry-run may run "
                "(a published record cannot be deleted)")
    return None


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ---------------------------------------------------------------------------
# Validation
# ---------------------------------------------------------------------------


def cmd_validate(cfg: PublishConfig, args: argparse.Namespace) -> int:  # noqa: ARG001
    problems: list[str] = []
    for art in cfg.artifacts:
        if not art.path.exists():
            problems.append(f"missing artifact: {art.path}")
        elif art.path.stat().st_size == 0:
            problems.append(f"empty artifact: {art.path}")
    for name, venue in cfg.venues.items():
        if not venue.enabled:
            continue
        env_key = {
            "zenodo": "ZENODO_TOKEN",
            "zenodo_sandbox": "ZENODO_SANDBOX_TOKEN",
            "figshare": "FIGSHARE_TOKEN",
            "osf": "OSF_TOKEN",
        }.get(name)
        if env_key and not os.environ.get(env_key):
            problems.append(f"{name} enabled but env var {env_key} unset")
    if problems:
        print("VALIDATION FAILED:")
        for p in problems:
            print(f"  - {p}")
        return 1
    print(f"VALIDATION OK — {len(cfg.artifacts)} artifacts, "
          f"{sum(1 for v in cfg.venues.values() if v.enabled)} venues enabled.")
    for art in cfg.artifacts:
        size_mb = art.path.stat().st_size / (1024 * 1024)
        print(f"  • {art.path} ({size_mb:.2f} MB)")
    return 0


# ---------------------------------------------------------------------------
# Zenodo
# ---------------------------------------------------------------------------


def _zenodo_base(sandbox: bool) -> tuple[str, str]:
    if sandbox:
        return "https://sandbox.zenodo.org/api", os.environ.get(
            "ZENODO_SANDBOX_TOKEN", os.environ.get("ZENODO_TOKEN", ""),
        )
    return "https://zenodo.org/api", os.environ.get("ZENODO_TOKEN", "")


def _zenodo_metadata(cfg: PublishConfig, *, reserve_doi: bool = False) -> dict[str, Any]:
    extra = cfg.venues.get("zenodo", VenueConfig()).extra
    meta: dict[str, Any] = {
        "title": cfg.title,
        "description": cfg.description,
        "upload_type": extra.get("upload_type", "publication"),
        "publication_type": extra.get("publication_type", "preprint"),
        "creators": [
            {
                "name": a.name,
                **({"orcid": a.orcid} if a.orcid else {}),
                **({"affiliation": a.affiliation} if a.affiliation else {}),
            }
            for a in cfg.authors
        ],
        "keywords": cfg.keywords,
        "license": extra.get("zenodo_license", cfg.license.lower().replace(" ", "-")),
        "version": cfg.version,
    }
    if reserve_doi:
        meta["prereserve_doi"] = True
    if "related_identifiers" in extra:
        meta["related_identifiers"] = extra["related_identifiers"]
    elif cfg.related_url:
        meta["related_identifiers"] = [
            {"identifier": cfg.related_url, "relation": "isSupplementTo",
             "resource_type": "software"}
        ]
    return {"metadata": meta}


def cmd_zenodo(cfg: PublishConfig, args: argparse.Namespace) -> int:
    base, token = _zenodo_base(args.sandbox)
    if not token:
        print(f"ERROR: ZENODO_TOKEN unset (sandbox={args.sandbox})")
        return 1
    headers = {"Authorization": f"Bearer {token}"}
    dry = args.dry_run
    draft = getattr(args, "draft", False)
    venue_key = "zenodo_sandbox" if args.sandbox else "zenodo"
    extra = cfg.venues.get("zenodo", VenueConfig()).extra
    if extra.get("draft_only") and not args.sandbox and not draft and not dry:
        print("ERROR: venues.zenodo.draft_only is set: a production run must use --draft "
              "(a published record cannot be deleted)")
        return 1
    if draft and not dry and cfg.state_file is None:
        print("ERROR: --draft needs publish.yml's state_file: the draft must be recorded")
        return 1
    if draft and not dry:
        recorded = _load_json(cfg.state_file).get(venue_key, {})
        if recorded.get("deposit_id"):
            print(f"ERROR: {cfg.state_file} already records {venue_key} deposit "
                  f"{recorded['deposit_id']}; refusing to create a second draft")
            return 1
    print(f"[zenodo] base={base} token={_redact(token)} dry_run={dry} draft={draft}")

    with httpx.Client(base_url=base, headers=headers, timeout=60.0) as c:
        if dry:
            r = c.get("/deposit/depositions", params={"size": 1})
            r.raise_for_status()
            print(f"[zenodo] dry-run GET ok, status={r.status_code}")
            return 0

        # 1. Create deposition
        r = c.post("/deposit/depositions", json={})
        r.raise_for_status()
        dep = r.json()
        dep_id = dep["id"]
        bucket = dep["links"]["bucket"]
        print(f"[zenodo] created deposition {dep_id}")
        if draft:
            # Recorded before any upload: a failure below leaves a recorded draft, never an
            # unrecorded one that a rerun would duplicate.
            _record(cfg, venue_key, {"deposit_id": dep_id, "published": False,
                                     "state": "created; files and metadata pending",
                                     "sandbox": bool(args.sandbox)})

        # 2. Upload files via bucket API
        for art in cfg.artifacts:
            with art.path.open("rb") as f:
                upload_url = f"{bucket}/{art.path.name}"
                # httpx doesn't accept absolute URLs as relative paths; use a fresh client
                with httpx.Client(headers=headers, timeout=600.0) as bc:
                    r = bc.put(upload_url, content=f.read())
                    r.raise_for_status()
            print(f"[zenodo]   uploaded {art.path.name}")

        # 3. Attach metadata
        r = c.put(f"/deposit/depositions/{dep_id}",
                  json=_zenodo_metadata(cfg, reserve_doi=draft))
        r.raise_for_status()

        if draft:
            body = r.json()
            reserved = body.get("metadata", {}).get("prereserve_doi", {}).get("doi", "")
            if not reserved:
                print(f"ERROR: deposition {dep_id} returned no reserved DOI; it is left as an "
                      "unpublished draft")
            _record(cfg, venue_key, {
                "deposit_id": dep_id,
                "reserved_doi": reserved,
                "published": False,
                "state": body.get("state", "unsubmitted"),
                "url": body.get("links", {}).get("html", ""),
                "sandbox": bool(args.sandbox),
                "files": [{"name": a.path.name, "sha256": _sha256(a.path)} for a in cfg.artifacts],
            })
            print(f"[zenodo] DRAFT (unpublished)  deposit={dep_id}  reserved_doi={reserved}")
            return 0 if reserved else 1

        # 4. Publish → mints DOI
        r = c.post(f"/deposit/depositions/{dep_id}/actions/publish")
        r.raise_for_status()
        published = r.json()
        doi = published["doi"]
        url = published["links"]["latest_html"]
        print(f"[zenodo] PUBLISHED  doi={doi}  url={url}")
        _record(cfg, venue_key, {"doi": doi, "url": url, "deposit_id": dep_id,
                                 "published": True, "sandbox": bool(args.sandbox)})
    return 0


# ---------------------------------------------------------------------------
# Zenodo: the recorded draft (HACA-520)
# ---------------------------------------------------------------------------


def _recorded_draft(cfg: PublishConfig, args: argparse.Namespace,
                    confirm: str | None, flag: str) -> tuple[str, dict[str, Any]] | None:
    """The (venue key, record) of the recorded, unpublished draft; None after printing a refusal.

    Every check here is local: a refusal makes no call.
    """
    venue_key = "zenodo_sandbox" if args.sandbox else "zenodo"
    if cfg.state_file is None:
        print("ERROR: publish.yml names no state_file: there is no recorded draft")
        return None
    record = _load_json(cfg.state_file).get(venue_key, {})
    dep_id = record.get("deposit_id")
    if not dep_id:
        print(f"ERROR: {cfg.state_file} records no {venue_key} deposit")
        return None
    if confirm is None:
        print(f"ERROR: {flag} {dep_id} is required (the recorded {venue_key} deposit)")
        return None
    if str(confirm) != str(dep_id):
        print(f"ERROR: {flag} {confirm} does not name the recorded {venue_key} deposit {dep_id}")
        return None
    if record.get("published"):
        print(f"ERROR: {cfg.state_file} records {venue_key} deposit {dep_id} as published")
        return None
    if not record.get("reserved_doi"):
        print(f"ERROR: {cfg.state_file} records no reserved DOI for {venue_key} deposit {dep_id}; "
              "the draft was not completed")
        return None
    return venue_key, record


def _draft_token(sandbox: bool) -> tuple[str, str]:
    """(base, token) for the recorded-draft commands: the sandbox takes only its own token,
    never the production ``ZENODO_TOKEN``."""
    if sandbox:
        return "https://sandbox.zenodo.org/api", os.environ.get("ZENODO_SANDBOX_TOKEN", "")
    return "https://zenodo.org/api", os.environ.get("ZENODO_TOKEN", "")


def _check_unsubmitted(c: Any, dep_id: int, record: dict[str, Any]) -> dict[str, Any] | None:
    """GET the deposition; None (after printing why) unless it is the recorded unsubmitted draft."""
    r = c.get(f"/deposit/depositions/{dep_id}")
    r.raise_for_status()
    dep = r.json()
    if dep.get("state") != "unsubmitted" or dep.get("submitted"):
        print(f"ERROR: deposit {dep_id} is state={dep.get('state')!r} "
              f"submitted={dep.get('submitted')!r}, not an unsubmitted draft")
        return None
    reserved = dep.get("metadata", {}).get("prereserve_doi", {}).get("doi", "")
    if reserved != record["reserved_doi"]:
        print(f"ERROR: deposit {dep_id} reserves {reserved!r}, the state file records "
              f"{record['reserved_doi']!r}")
        return None
    return dep


def _list_files(c: Any, dep_id: int) -> list[dict[str, Any]]:
    r = c.get(f"/deposit/depositions/{dep_id}/files")
    r.raise_for_status()
    return list(r.json())


def cmd_zenodo_replace_files(cfg: PublishConfig, args: argparse.Namespace) -> int:
    guard = _recorded_draft(cfg, args, args.confirm_replace, "--confirm-replace")
    if guard is None:
        return 1
    venue_key, record = guard
    dep_id = record["deposit_id"]
    missing = [str(a.path) for a in cfg.artifacts if not a.path.is_file()
               or a.path.stat().st_size == 0]
    if missing:
        print(f"ERROR: missing or empty artifact(s), nothing touched: {', '.join(missing)}")
        return 1
    names = [a.path.name for a in cfg.artifacts]
    if len(set(names)) != len(names):
        print("ERROR: two artifacts share a file name; a deposit keys files by name")
        return 1
    base, token = _draft_token(args.sandbox)
    if not token:
        print(f"ERROR: {'ZENODO_SANDBOX_TOKEN' if args.sandbox else 'ZENODO_TOKEN'} unset")
        return 1
    headers = {"Authorization": f"Bearer {token}"}
    print(f"[zenodo] base={base} token={_redact(token)} replace files on draft {dep_id}")

    with httpx.Client(base_url=base, headers=headers, timeout=60.0) as c:
        dep = _check_unsubmitted(c, dep_id, record)
        if dep is None:
            return 1
        bucket = dep.get("links", {}).get("bucket")
        if not bucket:
            print(f"ERROR: deposit {dep_id} returned no bucket link")
            return 1
        existing = _list_files(c, dep_id)
        # Recorded before the first delete: an interrupted replace leaves a record that the
        # publish check refuses, never a stale file list that a partial deposit could match.
        _record(cfg, venue_key, {**record, "files": [], "replace_pending": True})
        for row in existing:
            r = c.delete(row["links"]["self"])
            r.raise_for_status()
            print(f"[zenodo]   deleted {row.get('filename', row.get('id'))}")
        uploaded: list[dict[str, str]] = []
        with httpx.Client(headers=headers, timeout=600.0) as bc:
            for art in cfg.artifacts:
                raw = art.path.read_bytes()
                r = bc.put(f"{bucket}/{art.path.name}", content=raw)
                r.raise_for_status()
                sent_md5 = hashlib.md5(raw).hexdigest()  # noqa: S324 - Zenodo reports MD5
                got = str(r.json().get("checksum", "")).removeprefix("md5:")
                if got and got != sent_md5:
                    # replace_pending stays set: publishing refuses until a rerun completes.
                    print(f"ERROR: {art.path.name}: the deposit stored md5 {got}, sent "
                          f"{sent_md5}; rerun zenodo-replace-files")
                    return 1
                uploaded.append({"name": art.path.name, "sha256": hashlib.sha256(raw).hexdigest()})
                print(f"[zenodo]   uploaded {art.path.name}")
    done = {k: v for k, v in record.items() if k != "replace_pending"}
    _record(cfg, venue_key, {**done, "files": uploaded})
    print(f"[zenodo] REPLACED {len(uploaded)} file(s) on draft {dep_id} "
          f"(reserved_doi={record.get('reserved_doi', '')}); not published")
    return 0


def cmd_zenodo_publish(cfg: PublishConfig, args: argparse.Namespace) -> int:
    guard = _recorded_draft(cfg, args, args.confirm_publish, "--confirm-publish")
    if guard is None:
        return 1
    venue_key, record = guard
    dep_id = record["deposit_id"]
    if record.get("replace_pending"):
        print(f"ERROR: a file replace on deposit {dep_id} did not finish; rerun "
              "zenodo-replace-files first")
        return 1
    expected = {f["name"]: f["sha256"] for f in record.get("files", [])}
    if not expected:
        print(f"ERROR: {cfg.state_file} records no files for deposit {dep_id}")
        return 1
    base, token = _draft_token(args.sandbox)
    if not token:
        print(f"ERROR: {'ZENODO_SANDBOX_TOKEN' if args.sandbox else 'ZENODO_TOKEN'} unset")
        return 1
    headers = {"Authorization": f"Bearer {token}"}
    print(f"[zenodo] base={base} token={_redact(token)} publish draft {dep_id}")

    with httpx.Client(base_url=base, headers=headers, timeout=60.0) as c:
        if _check_unsubmitted(c, dep_id, record) is None:
            return 1
        rows = _list_files(c, dep_id)
        on_deposit = {row.get("filename", ""): row for row in rows}
        if len(on_deposit) != len(rows) or set(on_deposit) != set(expected):
            print(f"ERROR: deposit {dep_id} holds {sorted(on_deposit)}, the state file records "
                  f"{sorted(expected)}")
            return 1
        with httpx.Client(headers=headers, timeout=600.0) as dc:
            for name, row in sorted(on_deposit.items()):
                link = row.get("links", {}).get("download")
                if not link:
                    print(f"ERROR: {name}: the deposit gives no download link to verify")
                    return 1
                r = dc.get(link)
                r.raise_for_status()
                got = hashlib.sha256(r.content).hexdigest()
                if got != expected[name]:
                    print(f"ERROR: {name}: deposited sha256 {got} is not the recorded "
                          f"{expected[name]}")
                    return 1
                print(f"[zenodo]   verified {name}")

        r = c.post(f"/deposit/depositions/{dep_id}/actions/publish")
        r.raise_for_status()
        published = r.json()
    links = published.get("links", {})
    doi = published.get("doi", "")
    url = links.get("record_html") or links.get("latest_html") or links.get("html", "")
    if doi != record["reserved_doi"]:
        print(f"WARNING: published DOI {doi!r} is not the reserved {record['reserved_doi']!r}")
    _record(cfg, venue_key, {**record, "doi": doi, "url": url, "published": True,
                             "state": published.get("state", "done")})
    print(f"[zenodo] PUBLISHED  deposit={dep_id}  doi={doi}  url={url}")
    return 0


# ---------------------------------------------------------------------------
# Figshare
# ---------------------------------------------------------------------------


def _figshare_md5(path: Path) -> str:
    h = hashlib.md5()  # noqa: S324 - Figshare API requires MD5
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def cmd_figshare(cfg: PublishConfig, args: argparse.Namespace) -> int:
    refusal = _dry_run_only_refusal(cfg, "figshare", args.dry_run)
    if refusal:
        print(refusal)
        return 1
    token = os.environ.get("FIGSHARE_TOKEN", "")
    if not token:
        print("ERROR: FIGSHARE_TOKEN unset")
        return 1
    base = "https://api.figshare.com/v2"
    headers = {"Authorization": f"token {token}"}
    dry = args.dry_run
    extra = cfg.venues.get("figshare", VenueConfig()).extra
    print(f"[figshare] base={base} token={_redact(token)} dry_run={dry}")

    with httpx.Client(base_url=base, headers=headers, timeout=60.0) as c:
        if dry:
            r = c.get("/account/articles", params={"page_size": 1})
            r.raise_for_status()
            print(f"[figshare] dry-run GET ok, status={r.status_code}")
            return 0

        # 1. Create article
        article_body: dict[str, Any] = {
            "title": cfg.title,
            "description": cfg.description,
            "tags": cfg.keywords,
            "defined_type": extra.get("defined_type", "preprint"),
            "categories": extra.get("categories", []),
            "authors": [
                {"name": a.name, **({"orcid_id": a.orcid} if a.orcid else {})}
                for a in cfg.authors
            ],
            "license": extra.get("figshare_license_id", 1),  # 1 = CC-BY; 7 = Apache-2.0
        }
        r = c.post("/account/articles", json=article_body)
        r.raise_for_status()
        article_url = r.json()["location"]
        article_id = int(article_url.rstrip("/").split("/")[-1])
        print(f"[figshare] created article {article_id}")

        # 2. Upload each file (multi-part)
        for art in cfg.artifacts:
            size = art.path.stat().st_size
            md5 = _figshare_md5(art.path)
            r = c.post(f"/account/articles/{article_id}/files",
                       json={"name": art.path.name, "size": size, "md5": md5})
            r.raise_for_status()
            file_url = r.json()["location"]
            file_id = int(file_url.rstrip("/").split("/")[-1])
            # Fetch upload plan
            r = c.get(f"/account/articles/{article_id}/files/{file_id}")
            r.raise_for_status()
            plan = r.json()
            upload_url = plan["upload_url"]
            # plan lists parts via a separate GET
            r = httpx.get(upload_url, headers=headers, timeout=60.0)
            r.raise_for_status()
            parts = r.json()["parts"]
            with art.path.open("rb") as f:
                for part in parts:
                    start, end = part["startOffset"], part["endOffset"]
                    f.seek(start)
                    chunk = f.read(end - start + 1)
                    pu = httpx.put(
                        f"{upload_url}/{part['partNo']}",
                        content=chunk, headers=headers, timeout=600.0,
                    )
                    pu.raise_for_status()
            # Complete
            r = c.post(f"/account/articles/{article_id}/files/{file_id}")
            r.raise_for_status()
            print(f"[figshare]   uploaded {art.path.name}")

        # 3. Reserve DOI
        r = c.post(f"/account/articles/{article_id}/reserve_doi")
        r.raise_for_status()
        reserved_doi = r.json().get("doi", "")

        # 4. Publish
        r = c.post(f"/account/articles/{article_id}/publish")
        r.raise_for_status()
        print(f"[figshare] PUBLISHED article_id={article_id}  doi={reserved_doi}")
        _record(cfg, "figshare", {"doi": reserved_doi,
                                  "url": f"https://figshare.com/articles/preprint/{article_id}",
                                  "article_id": article_id, "published": True})
    return 0


# ---------------------------------------------------------------------------
# OSF (incl BioHackrXiv)
# ---------------------------------------------------------------------------


def cmd_osf(cfg: PublishConfig, args: argparse.Namespace) -> int:
    refusal = _dry_run_only_refusal(cfg, "osf", args.dry_run)
    if refusal:
        print(refusal)
        return 1
    token = os.environ.get("OSF_TOKEN", "")
    if not token:
        print("ERROR: OSF_TOKEN unset")
        return 1
    base = "https://api.osf.io/v2"
    headers = {
        "Authorization": f"Bearer {token}",
        "Content-Type": "application/vnd.api+json",
    }
    dry = args.dry_run
    extra = cfg.venues.get("osf", VenueConfig()).extra
    provider = extra.get("provider", "osf")  # osf, biohackrxiv, metaarxiv, etc.
    subjects = extra.get("subjects", ["Bioinformatics"])
    print(f"[osf] base={base} provider={provider} token={_redact(token)} dry_run={dry}")

    with httpx.Client(base_url=base, headers=headers, timeout=60.0) as c:
        if dry:
            r = c.get("/preprints/", params={"page[size]": 1})
            r.raise_for_status()
            print(f"[osf] dry-run GET ok, status={r.status_code}")
            return 0

        # 1. Create project node
        project_body = {
            "data": {
                "type": "nodes",
                "attributes": {
                    "title": cfg.title,
                    "description": cfg.description,
                    "category": "project",
                    "public": True,
                },
            }
        }
        r = c.post("/nodes/", json=project_body)
        r.raise_for_status()
        project_id = r.json()["data"]["id"]
        print(f"[osf] created project {project_id}")

        # 2. Upload files (primary PDF assumed = first artifact)
        primary = cfg.artifacts[0]
        file_id = None
        for art in cfg.artifacts:
            with art.path.open("rb") as f:
                r = httpx.put(
                    f"https://files.osf.io/v1/resources/{project_id}/providers/osfstorage/",
                    params={"kind": "file", "name": art.path.name},
                    content=f.read(),
                    headers={"Authorization": f"Bearer {token}"},
                    timeout=600.0,
                )
                r.raise_for_status()
                uploaded = r.json()
                if art == primary:
                    file_id = uploaded.get("data", {}).get("id") or uploaded.get("id")
                print(f"[osf]   uploaded {art.path.name}")

        if not file_id:
            print("ERROR: could not resolve primary_file_id")
            return 1

        # 3. Create preprint linked to the project + primary file
        preprint_body = {
            "data": {
                "type": "preprints",
                "attributes": {
                    "title": cfg.title,
                    "description": cfg.description,
                    "subjects": [[s] for s in subjects],
                    "tags": cfg.keywords,
                },
                "relationships": {
                    "node": {"data": {"type": "nodes", "id": project_id}},
                    "primary_file": {"data": {"type": "primary_files", "id": file_id}},
                    "provider": {"data": {"type": "preprint_providers", "id": provider}},
                },
            }
        }
        r = c.post("/preprints/", json=preprint_body)
        r.raise_for_status()
        preprint_id = r.json()["data"]["id"]
        url = f"https://osf.io/preprints/{provider}/{preprint_id}/"
        doi = r.json()["data"]["attributes"].get("doi", "")
        print(f"[osf] PUBLISHED preprint {preprint_id}  doi={doi}  url={url}")
        _record_doi("osf", doi or f"osf:{preprint_id}", url,
                    extra={"preprint_id": preprint_id, "project_id": project_id, "provider": provider})
    return 0


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------


def cmd_all(cfg: PublishConfig, args: argparse.Namespace) -> int:
    if not args.dry_run:
        guarded = [name for name, v in cfg.venues.items()
                   if v.enabled and (v.extra.get("draft_only") or v.extra.get("dry_run_only"))]
        if guarded:
            print(f"ERROR: `all` refuses a real run while {', '.join(guarded)} is guarded "
                  "(draft_only / dry_run_only); run each venue on its own")
            return 1
    for venue_name, handler in (("zenodo", cmd_zenodo),
                                ("figshare", cmd_figshare),
                                ("osf", cmd_osf)):
        if not cfg.venues.get(venue_name, VenueConfig()).enabled:
            print(f"[all] skipping {venue_name} (disabled in publish.yml)")
            continue
        print(f"[all] === {venue_name} ===")
        rc = handler(cfg, args)
        if rc != 0:
            print(f"[all] {venue_name} FAILED (rc={rc}); skipping rest")
            return rc
    print("[all] DONE — see artifacts/publish/dois.json")
    return 0


# ---------------------------------------------------------------------------
# CLI entry
# ---------------------------------------------------------------------------


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("command", choices=["validate", "zenodo", "zenodo-replace-files",
                                       "zenodo-publish", "figshare", "osf", "all"])
    p.add_argument("--config", type=Path, default=Path("publish.yml"))
    p.add_argument("--dry-run", action="store_true",
                   help="GET the venue's index but skip POST/PUT/PATCH")
    p.add_argument("--sandbox", action="store_true",
                   help="Zenodo only: route to sandbox.zenodo.org")
    p.add_argument("--draft", action="store_true",
                   help="Zenodo only: create the deposit with a reserved DOI and stop (never publish)")
    p.add_argument("--confirm-publish", metavar="DEPOSIT_ID",
                   help="zenodo-publish: the recorded deposit id, to confirm the irreversible publish")
    p.add_argument("--confirm-replace", metavar="DEPOSIT_ID",
                   help="zenodo-replace-files: the recorded deposit id, to confirm the replace")
    args = p.parse_args(argv)
    if args.draft and args.command != "zenodo":
        print("ERROR: --draft applies to the zenodo command only")
        return 2
    if args.confirm_publish is not None and args.command != "zenodo-publish":
        print("ERROR: --confirm-publish applies to the zenodo-publish command only")
        return 2
    if args.confirm_replace is not None and args.command != "zenodo-replace-files":
        print("ERROR: --confirm-replace applies to the zenodo-replace-files command only")
        return 2
    if args.dry_run and args.command in ("zenodo-publish", "zenodo-replace-files"):
        print(f"ERROR: {args.command} has no --dry-run; without its confirm flag it makes no call")
        return 2

    # Load .env from repo root if python-dotenv is installed.
    try:
        from dotenv import load_dotenv  # type: ignore[import-not-found]
        load_dotenv()
    except ImportError:
        pass

    if not args.config.exists():
        print(f"ERROR: config not found: {args.config}")
        return 1
    cfg = PublishConfig.load(args.config)

    handlers = {
        "validate": cmd_validate,
        "zenodo": cmd_zenodo,
        "zenodo-replace-files": cmd_zenodo_replace_files,
        "zenodo-publish": cmd_zenodo_publish,
        "figshare": cmd_figshare,
        "osf": cmd_osf,
        "all": cmd_all,
    }
    return handlers[args.command](cfg, args)


if __name__ == "__main__":
    sys.exit(main())
