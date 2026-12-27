#!/usr/bin/env python3
"""Resolve every catalog URL and write a provenance-preserving TSV audit.

This verifies network resolution and captures page titles. It does not by itself
prove that a page supports every catalog claim; flagged rows require source
appraisal.

Some hosts refuse or rate-limit page requests from shared runners. For those the
audit asks the host's own data service instead and says so in the row:

- Hugging Face repository, collection, organisation and paper pages are checked
  at ``huggingface.co/api/...``; ``/blob/`` file pages at ``/raw/``.
- bioRxiv/medRxiv article pages are checked by their DOI at the doi.org handle
  service; a ``doi.org`` link whose publisher refuses the page falls back to the
  same service.

``checked_via`` names the address actually asked and ``note`` says what that
answer does and does not show. ``reachable`` through a data service means the
repository or identifier exists; the human-facing page was not opened.
"""
from __future__ import annotations

import argparse
import csv
import html
import json
import os
import re
import ssl
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fair_metadata import load_resource_metadata

USER_AGENT = (
    "Mozilla/5.0 (compatible; CatalogFairAudit/1.0; "
    "+https://github.com/MichaLie)"
)
TITLE_RE = re.compile(r"<title[^>]*>(.*?)</title>", re.IGNORECASE | re.DOTALL)
TAG_RE = re.compile(r"<[^>]+>")
SPACE_RE = re.compile(r"\s+")


def sanitize_url(value: str) -> str:
    """Keep redirect provenance without persisting query values or fragments."""
    if not value:
        return ""
    parsed = urllib.parse.urlsplit(value)
    return urllib.parse.urlunsplit((parsed.scheme, parsed.netloc, parsed.path, "", ""))


def sanitize_error(exc: BaseException) -> str:
    """Record the failure class, never exception text that may contain a URL or secret."""
    return type(exc).__name__


def occurrences(profile: str, records: list[dict]) -> list[dict]:
    rows: list[dict] = []
    for record in records:
        common = {"record_id": record["id"], "record_name": record["name"]}
        if profile == "foundation-models":
            fields = ("paper_links", "code_links")
            for field in fields:
                for index, link in enumerate(record.get(field, [])):
                    rows.append({**common, "field": f"{field}[{index}]", "url": link["url"]})
            for index, url in enumerate(record.get("sources", [])):
                rows.append({**common, "field": f"sources[{index}]", "url": url})
        elif profile == "autonomous-agents":
            fields = ("paper_links", "repo_links")
            for field in fields:
                for index, link in enumerate(record.get(field, [])):
                    rows.append({**common, "field": f"{field}[{index}]", "url": link["url"]})
        elif profile == "coding-agents":
            for field, url in record.get("links", {}).items():
                if url:
                    rows.append({**common, "field": f"links.{field}", "url": url})
            for index, url in enumerate(record.get("sources", [])):
                rows.append({**common, "field": f"sources[{index}]", "url": url})
        else:
            raise ValueError(f"unknown profile {profile!r}")
    return rows


MAX_BYTES = 131072
MAX_LISTING_BYTES = 1024 * 1024
MAX_REDIRECTS = 5
REDIRECT_CODES = {301, 302, 303, 307, 308}

HF_HOSTS = {"huggingface.co", "www.huggingface.co"}
# First path segments that are site sections, never an owner name.
HF_RESERVED = {
    "api", "blog", "chat", "collections", "datasets", "docs", "enterprise", "join",
    "learn", "login", "models", "new", "notifications", "organizations", "papers",
    "posts", "pricing", "privacy", "search", "settings", "spaces", "tasks",
    "terms-of-service", "users", "welcome",
}
PREPRINT_HOSTS = {"www.biorxiv.org", "biorxiv.org", "www.medrxiv.org", "medrxiv.org"}
DOI_HOSTS = {"doi.org", "dx.doi.org", "www.doi.org"}
GITHUB_API_HOST = "api.github.com"
PREPRINT_DOI_RE = re.compile(
    r"^/content/(10\.\d{4,9}/(?:\d{4}\.\d{2}\.\d{2}\.\d+|\d{6}))"
    r"(?:v\d+)?(?:\.(?:full|full-text|full\.pdf|abstract|supplementary-material|"
    r"figures-only|article-info|article-metrics))?/?$"
)
DOI_PATH_RE = re.compile(r"^/(10\.\d{4,9}/\S+)$")
RATELIMIT_RE = re.compile(r'"(?P<bucket>[^"]+)"\s*;\s*r=(?P<remaining>\d+)\s*;\s*t=(?P<reset>\d+)')

RATE_SINGLE_WAIT_CAP = 330.0   # never sleep longer than one Hugging Face window (300 s) plus slack
RATE_RETRIES = 3
_rate_lock = threading.Lock()
_rate_resume_at: dict[tuple[str, str], float] = {}
_rate_state = {"budget": 1200.0, "spent": 0.0}


def _host(url: str) -> str:
    return urllib.parse.urlsplit(url).netloc.casefold()


def handle_url(doi: str) -> str:
    return "https://doi.org/api/handles/" + urllib.parse.quote(doi, safe="/:;()._-")


def route(url: str) -> tuple[str, list[str]]:
    """Decide how one catalog address is asked.

    Returns (kind, addresses):
      "page"        ask the address itself, as before
      "data"        the catalog address already is a data service
      "hf"          Hugging Face page -> data-route candidates, tried in order
      "hf-file"     Hugging Face /blob/ file page -> /raw/ file address
      "handle"      preprint page -> doi.org handle service first, page as fallback
      "doi"         doi.org link -> page first, handle service if the publisher refuses
    """
    parts = urllib.parse.urlsplit(url)
    host = parts.netloc.casefold()
    segments = [segment for segment in parts.path.split("/") if segment]

    if host == GITHUB_API_HOST:
        return "data", [url]
    if host in DOI_HOSTS:
        if segments[:2] == ["api", "handles"]:
            return "data", [url]
        match = DOI_PATH_RE.match(urllib.parse.unquote(parts.path))
        if match:
            return "doi", [handle_url(match.group(1))]
        return "page", [url]
    if host in PREPRINT_HOSTS:
        match = PREPRINT_DOI_RE.match(parts.path)
        if match:
            return "handle", [handle_url(match.group(1))]
        return "page", [url]
    if host not in HF_HOSTS or not segments:
        return "page", [url]

    base = "https://huggingface.co"
    if segments[0] == "api":
        return "data", [url]
    kind = "models"
    rest = segments
    if segments[0] in {"datasets", "spaces"}:
        kind, rest = segments[0], segments[1:]
    elif segments[0] == "collections":
        if len(segments) == 3:
            return "hf", [f"{base}/api/collections/{segments[1]}/{segments[2]}"]
        return "page", [url]
    elif segments[0] == "papers":
        if len(segments) == 2:
            return "hf", [f"{base}/api/papers/{segments[1]}"]
        return "page", [url]
    elif segments[0] in HF_RESERVED:
        return "page", [url]

    if kind == "models" and len(rest) == 1:
        name = rest[0]
        return "hf", [
            f"{base}/api/organizations/{name}/overview",
            f"{base}/api/users/{name}/overview",
            f"{base}/api/models/{name}",
        ]
    if len(rest) == 2:
        return "hf", [f"{base}/api/{kind}/{rest[0]}/{rest[1]}"]
    if len(rest) >= 5 and rest[2] == "blob":
        prefix = "" if kind == "models" else f"/{kind}"
        return "hf-file", [f"{base}{prefix}/{rest[0]}/{rest[1]}/raw/" + "/".join(rest[3:])]
    if len(rest) >= 4 and rest[2] == "tree":
        return "hf", [f"{base}/api/{kind}/{rest[0]}/{rest[1]}/tree/" + "/".join(rest[3:])]
    return "page", [url]


def hf_file_listing(raw_address: str) -> tuple[str, str] | None:
    """For a Hugging Face /raw/ file address: (address of the repository's file list, file path)."""
    segments = [segment for segment in urllib.parse.urlsplit(raw_address).path.split("/") if segment]
    kind = "models"
    if segments and segments[0] in {"datasets", "spaces"}:
        kind, segments = segments[0], segments[1:]
    if len(segments) < 5 or segments[2] != "raw":
        return None
    owner, name, revision = segments[0], segments[1], segments[3]
    path = urllib.parse.unquote("/".join(segments[4:]))
    return f"https://huggingface.co/api/{kind}/{owner}/{name}/revision/{revision}", path


def rate_bucket(url: str) -> tuple[str, str]:
    """Hosts count requests per class; Hugging Face has api, resolvers and pages."""
    parts = urllib.parse.urlsplit(url)
    host = parts.netloc.casefold()
    if host in HF_HOSTS:
        if parts.path.startswith("/api/"):
            return host, "api"
        if "/raw/" in parts.path or "/resolve/" in parts.path:
            return host, "resolvers"
        return host, "pages"
    return host, ""


def parse_rate_headers(headers) -> tuple[int | None, float | None]:
    """Read (requests left, seconds until the window resets) from a reply."""
    if headers is None:
        return None, None
    remaining: int | None = None
    reset: float | None = None
    match = RATELIMIT_RE.search(headers.get("RateLimit", "") or "")
    if match:
        remaining = int(match.group("remaining"))
        reset = float(match.group("reset"))
    retry_after = (headers.get("Retry-After", "") or "").strip()
    if reset is None and retry_after.isdigit():
        reset = float(retry_after)
    return remaining, reset


def _reserve_wait(key: tuple[str, str], seconds: float) -> bool:
    """Book a pause for one host class; refuse when it is too long or the run's budget is spent."""
    if seconds > RATE_SINGLE_WAIT_CAP:
        return False
    with _rate_lock:
        now = time.monotonic()
        current = max(_rate_resume_at.get(key, 0.0), now)
        target = now + seconds
        if target <= current:
            return True
        extra = target - current
        if _rate_state["spent"] + extra > _rate_state["budget"]:
            return False
        _rate_state["spent"] += extra
        _rate_resume_at[key] = target
        return True


def _wait_for_window(key: tuple[str, str]) -> None:
    with _rate_lock:
        resume = _rate_resume_at.get(key, 0.0)
    delay = resume - time.monotonic()
    if delay > 0:
        time.sleep(delay)


def _token_for(url: str) -> str:
    """A token only ever travels to the host that issued it."""
    host = _host(url)
    if host in HF_HOSTS:
        return os.environ.get("HF_TOKEN", "").strip()
    if host == GITHUB_API_HOST:
        return os.environ.get("GITHUB_TOKEN", "").strip()
    return ""


class _NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        return None


def _blank(outcome: str, checked_at: str, error: str = "") -> dict:
    return {
        "outcome": outcome,
        "http_status": "",
        "final_url": "",
        "content_type": "",
        "page_title": "",
        "checked_at": checked_at,
        "error": error,
        "checked_via": "",
        "note": "",
    }


def classify_status(status: int) -> str:
    if 200 <= status < 300:
        return "reachable"
    if status in {401, 403, 429} or 300 <= status < 400:
        return "restricted"
    if status in {404, 410}:
        return "missing"
    return "http_error"


def _fetch_data_once(url: str, timeout: float, *, use_token: bool = True, byte_range: bool = False):
    """One request to a data service: no Range header, redirects followed by hand
    so a token is never forwarded to another host. Returns (result, headers, payload)."""
    checked_at = datetime.now(timezone.utc).replace(microsecond=0).isoformat()
    opener = urllib.request.build_opener(
        _NoRedirect, urllib.request.HTTPSHandler(context=ssl.create_default_context())
    )
    current = url
    for _hop in range(MAX_REDIRECTS + 1):
        headers = {"User-Agent": USER_AGENT, "Accept": "application/json,*/*;q=0.5"}
        if byte_range:
            headers["Range"] = f"bytes=0-{MAX_BYTES - 1}"
        token = _token_for(current) if use_token else ""
        if token:
            headers["Authorization"] = f"Bearer {token}"
        request = urllib.request.Request(current, headers=headers, method="GET")
        try:
            with opener.open(request, timeout=timeout) as response:
                read_limit = (
                    MAX_LISTING_BYTES
                    if not byte_range
                    and _host(current) in HF_HOSTS
                    and "/revision/" in urllib.parse.urlsplit(current).path
                    else MAX_BYTES
                )
                payload = response.read(read_limit)
                status = response.getcode() or 200
                result = _blank(classify_status(status), checked_at)
                result.update(
                    http_status=status,
                    final_url=sanitize_url(current),
                    content_type=response.headers.get("Content-Type", "").split(";", 1)[0],
                )
                return result, response.headers, payload
        except urllib.error.HTTPError as exc:
            location = exc.headers.get("Location", "") if exc.headers else ""
            if exc.code in REDIRECT_CODES and location:
                current = urllib.parse.urljoin(current, location)
                continue
            try:
                payload = exc.read(MAX_BYTES)
            except Exception:
                payload = b""
            result = _blank(classify_status(exc.code), checked_at, sanitize_error(exc))
            result.update(
                http_status=exc.code,
                final_url=sanitize_url(current),
                content_type=(exc.headers.get("Content-Type", "") if exc.headers else "").split(";", 1)[0],
            )
            return result, exc.headers, payload
        except Exception as exc:
            return _blank("network_error", checked_at, sanitize_error(exc)), None, b""
    result = _blank("restricted", checked_at, "TooManyRedirects")
    result["final_url"] = sanitize_url(current)
    return result, None, b""


def clean_title(payload: bytes, content_type: str) -> str:
    if "html" not in content_type.casefold():
        return ""
    text = payload.decode("utf-8", errors="replace")
    match = TITLE_RE.search(text)
    if not match:
        return ""
    value = TAG_RE.sub(" ", match.group(1))
    return SPACE_RE.sub(" ", html.unescape(value)).strip()[:500]


def _fetch_once(url: str, timeout: float) -> dict:
    checked_at = datetime.now(timezone.utc).replace(microsecond=0).isoformat()
    request = urllib.request.Request(
        url,
        headers={
            "User-Agent": USER_AGENT,
            "Accept": "text/html,application/xhtml+xml,application/json;q=0.9,*/*;q=0.5",
            "Range": f"bytes=0-{MAX_BYTES - 1}",
        },
        method="GET",
    )
    try:
        with urllib.request.urlopen(
            request,
            timeout=timeout,
            context=ssl.create_default_context(),
        ) as response:
            payload = response.read(MAX_BYTES)
            status = response.getcode() or 200
            content_type = response.headers.get("Content-Type", "").split(";", 1)[0]
            final_url = sanitize_url(response.geturl())
            outcome = "reachable" if 200 <= status < 400 else "http_error"
            return {
                "outcome": outcome,
                "http_status": status,
                "final_url": final_url,
                "content_type": content_type,
                "page_title": clean_title(payload, content_type),
                "checked_at": checked_at,
                "error": "",
                "checked_via": "",
                "note": "",
            }
    except urllib.error.HTTPError as exc:
        status = exc.code
        if status in {401, 403, 429} or 300 <= status < 400:
            outcome = "restricted"
        elif status in {404, 410}:
            outcome = "missing"
        else:
            outcome = "http_error"
        content_type = exc.headers.get("Content-Type", "").split(";", 1)[0]
        try:
            payload = exc.read(MAX_BYTES)
        except Exception:
            payload = b""
        return {
            "outcome": outcome,
            "http_status": status,
            "final_url": sanitize_url(exc.geturl() or url),
            "content_type": content_type,
            "page_title": clean_title(payload, content_type),
            "checked_at": checked_at,
            "error": sanitize_error(exc),
            "checked_via": "",
            "note": "",
        }
    except Exception as exc:
        return {
            "outcome": "network_error",
            "http_status": "",
            "final_url": "",
            "content_type": "",
            "page_title": "",
            "checked_at": checked_at,
            "error": sanitize_error(exc),
            "checked_via": "",
            "note": "",
        }


HOST_CONCURRENCY = 2
_host_semaphores: dict[str, threading.Semaphore] = {}
_host_semaphores_lock = threading.Lock()


def _host_gate(url: str) -> threading.Semaphore:
    """At most HOST_CONCURRENCY concurrent probes per host, so burst-induced
    429/5xx responses cannot masquerade as availability findings."""
    host = urllib.parse.urlsplit(url).netloc.casefold()
    with _host_semaphores_lock:
        gate = _host_semaphores.get(host)
        if gate is None:
            gate = threading.Semaphore(HOST_CONCURRENCY)
            _host_semaphores[host] = gate
    return gate


def fetch_page(url: str, timeout: float) -> dict:
    """Retry one transient network failure; never retry or soften HTTP outcomes."""
    with _host_gate(url):
        first = _fetch_once(url, timeout)
        if first["outcome"] != "network_error":
            return first
        time.sleep(0.5)
        second = _fetch_once(url, timeout)
    if second["outcome"] == "network_error":
        second["error"] = f"attempt 1: {first['error']}; attempt 2: {second['error']}"
    return second


def fetch_data(url: str, timeout: float, *, byte_range: bool = False):
    """Ask a data service. A "too many requests" answer that says how long to wait
    is obeyed (within the run's waiting budget) and the request is sent again; a
    rejected token falls back to an anonymous request. Returns (result, payload)."""
    key = rate_bucket(url)
    result: dict = {}
    payload = b""
    for _attempt in range(RATE_RETRIES + 1):
        _wait_for_window(key)
        with _host_gate(url):
            result, headers, payload = _fetch_data_once(url, timeout, byte_range=byte_range)
            if result["outcome"] == "network_error":
                first_error = result["error"]
                time.sleep(0.5)
                result, headers, payload = _fetch_data_once(url, timeout, byte_range=byte_range)
                if result["outcome"] == "network_error":
                    result["error"] = f"attempt 1: {first_error}; attempt 2: {result['error']}"
            if result["http_status"] == 401 and _token_for(url):
                result, headers, payload = _fetch_data_once(url, timeout, use_token=False, byte_range=byte_range)
                result["note"] = "token was rejected; asked again without it"
        remaining, reset = parse_rate_headers(headers)
        if result["http_status"] == 429:
            if reset is not None and _reserve_wait(key, reset + 1.0):
                continue
            result["note"] = "rate limited; no usable waiting time given or waiting budget spent"
            return result, payload
        if remaining == 0 and reset is not None:
            _reserve_wait(key, reset + 1.0)
        return result, payload
    result["note"] = "rate limited after repeated waits"
    return result, payload


def _join(*notes: str) -> str:
    return "; ".join(note for note in notes if note)


def check_handle(address: str, timeout: float) -> dict:
    """doi.org handle service: HTTP 200 with responseCode 1 means the DOI is registered."""
    result, payload = fetch_data(address, timeout)
    result["checked_via"] = sanitize_url(address)
    if result["outcome"] != "reachable":
        return result
    try:
        record = json.loads(payload.decode("utf-8", errors="replace"))
    except ValueError:
        record = {}
    if record.get("responseCode") != 1:
        # A truncated or unexpected reply is not a positive answer.
        result["outcome"] = "restricted"
        result["note"] = "handle service reply could not be read as a registered DOI"
        return result
    for value in record.get("values", []):
        target = value.get("data", {}).get("value") if isinstance(value.get("data"), dict) else None
        if value.get("type") == "URL" and isinstance(target, str):
            result["final_url"] = sanitize_url(target)
            break
    return result


def _annotate_hf_result(asked_url: str, result: dict) -> None:
    """Flag Hugging Face repository moves and 401 (deleted/private) answers."""
    if result["outcome"] == "reachable":
        asked = urllib.parse.urlsplit(asked_url).path.casefold().rstrip("/")
        landed = urllib.parse.urlsplit(result["final_url"]).path.casefold().rstrip("/")
        if landed and landed != asked:
            result["note"] = _join(f"moved: data route forwarded to {result['final_url']}", result["note"])
    elif result["http_status"] == 401:
        result["note"] = _join(
            "not public: Hugging Face answers 401 for a repository that was deleted or made private",
            result["note"],
        )


def _file_in_hf_listing(payload: bytes, target_path: str) -> bool:
    """Check whether target_path appears in a Hugging Face revision JSON listing.

    Parses JSON when complete (independent of whitespace or key order) and falls
    back to a regex search if a very large listing was truncated at MAX_LISTING_BYTES.
    """
    text = payload.decode("utf-8", errors="replace")
    try:
        record = json.loads(text)
    except ValueError:
        pattern = r'"rfilename"\s*:\s*' + re.escape(json.dumps(target_path))
        return bool(re.search(pattern, text))
    if not isinstance(record, dict):
        return False
    siblings = record.get("siblings")
    if not isinstance(siblings, list):
        return False
    return any(isinstance(item, dict) and item.get("rfilename") == target_path for item in siblings)


def fetch(url: str, timeout: float) -> dict:
    kind, addresses = route(url)
    if kind == "page":
        return fetch_page(url, timeout)
    if kind == "data":
        result, _payload = fetch_data(url, timeout)
        if _host(url) in HF_HOSTS:
            _annotate_hf_result(url, result)
        return result

    if kind == "handle":
        result = check_handle(addresses[0], timeout)
        if result["outcome"] == "reachable":
            result["note"] = _join("DOI registered at doi.org; preprint page not opened", result["note"])
            return result
        page = fetch_page(url, timeout)
        page["note"] = _join(
            f"doi.org handle service did not confirm the DOI ({result['http_status'] or result['error']})",
            page["note"],
        )
        return page

    if kind == "doi":
        page = fetch_page(url, timeout)
        if page["outcome"] != "restricted":
            return page
        result = check_handle(addresses[0], timeout)
        if result["outcome"] == "reachable":
            result["note"] = _join(
                f"publisher refused the page (HTTP {page['http_status']}); DOI registered at doi.org",
                result["note"],
            )
            return result
        page["note"] = _join(
            f"doi.org handle service did not confirm the DOI ({result['http_status'] or result['error']})",
            page["note"],
        )
        return page

    if kind == "hf-file":
        result, _payload = fetch_data(addresses[0], timeout, byte_range=True)
        result["checked_via"] = sanitize_url(addresses[0])
        result["note"] = _join("file address asked in place of the page", result["note"])
        if result["http_status"] == 401:
            # A gated repository serves file content only after sign-in but still lists its files.
            listing = hf_file_listing(addresses[0])
            if listing:
                listed, payload = fetch_data(listing[0], timeout)
                if listed["outcome"] == "reachable" and _file_in_hf_listing(payload, listing[1]):
                    listed["checked_via"] = sanitize_url(listing[0])
                    listed["note"] = "gated repository: the file is listed; its content needs sign-in"
                    return listed
            result["note"] = _join(result["note"], "sign-in required (gated or private repository)")
        return result

    # kind == "hf": data-route candidates in order; the first positive answer wins.
    result: dict = {}
    for address in addresses:
        result, _payload = fetch_data(address, timeout)
        result["checked_via"] = sanitize_url(address)
        if result["outcome"] == "reachable":
            _annotate_hf_result(address, result)
            return result
        if result["http_status"] not in {401, 404}:
            return result
    if len(addresses) > 1:
        # Owner pages: no organisation, user or model by that name; let the page itself answer.
        page = fetch_page(url, timeout)
        page["note"] = _join("no organisation, user or model found on the data route", page["note"])
        return page
    _annotate_hf_result(addresses[0], result)
    return result


def unsettled(result: dict) -> bool:
    """No answer at all, or the server reporting its own failure (HTTP 5xx)."""
    if result["outcome"] == "network_error":
        return True
    status = result["http_status"]
    return result["outcome"] == "http_error" and isinstance(status, int) and 500 <= status <= 599


def second_pass(results: dict[str, dict], timeout: float, delay: float, workers: int) -> int:
    """Ask every address that did not answer, or whose server reported its own
    failure (HTTP 5xx), once more after a pause at the end of the run."""
    pending = sorted(url for url, result in results.items() if unsettled(result))
    if not pending:
        return 0
    print(f"second pass: {len(pending)} address(es) did not answer or had a server failure; waiting {delay:.0f} s")
    time.sleep(delay)
    recovered = 0
    with ThreadPoolExecutor(max_workers=max(1, min(workers, len(pending)))) as executor:
        futures = {executor.submit(fetch, url, timeout): url for url in pending}
        for future in as_completed(futures):
            url = futures[future]
            again = future.result()
            if unsettled(again):
                first = results[url]
                before = first["error"] if first["outcome"] == "network_error" else f"HTTP {first['http_status']}"
                after = again["error"] if again["outcome"] == "network_error" else f"HTTP {again['http_status']}"
                again["error"] = f"{before}; second pass: {after}"
                results[url] = again
            else:
                again["note"] = _join("answered on the second pass", again["note"])
                results[url] = again
                recovered += 1
    print(f"second pass: {recovered} of {len(pending)} settled")
    return recovered


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", default="evidence/link_audit.tsv")
    parser.add_argument("--workers", type=int, default=12)
    parser.add_argument("--timeout", type=float, default=20.0)
    parser.add_argument(
        "--second-pass-delay", type=float, default=90.0,
        help="Seconds to wait before asking unanswered addresses again (negative: no second pass).",
    )
    parser.add_argument(
        "--max-rate-wait", type=float, default=1200.0,
        help="Most seconds the whole run may spend waiting out rate-limit windows.",
    )
    args = parser.parse_args()
    _rate_state["budget"] = args.max_rate_wait

    metadata = load_resource_metadata()
    records = json.loads(Path(metadata["data_file"]).read_text(encoding="utf-8"))
    rows = occurrences(metadata["profile"], records)
    urls = sorted({row["url"] for row in rows})
    results: dict[str, dict] = {}

    probe = sanitize_url("https://example.invalid/path?auth_token=secret&state=opaque#fragment")
    if probe != "https://example.invalid/path":
        raise SystemExit("redirect sanitization self-check failed")

    print(f"checking {len(urls)} unique URLs across {len(rows)} catalog link occurrences")
    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        futures = {executor.submit(fetch, url, args.timeout): url for url in urls}
        done = 0
        for future in as_completed(futures):
            url = futures[future]
            results[url] = future.result()
            done += 1
            if done % 100 == 0 or done == len(urls):
                print(f"checked {done}/{len(urls)}")

    if args.second_pass_delay >= 0:
        second_pass(results, args.timeout, args.second_pass_delay, args.workers)

    unsafe_results = [
        url for url, result in results.items()
        if any(
            result.get(field) and (
                urllib.parse.urlsplit(result[field]).query
                or urllib.parse.urlsplit(result[field]).fragment
            )
            for field in ("final_url", "checked_via")
        )
    ]
    if unsafe_results:
        raise SystemExit(f"refusing to write {len(unsafe_results)} unsanitized redirect URL(s)")

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "record_id",
        "record_name",
        "field",
        "url",
        "outcome",
        "http_status",
        "final_url",
        "content_type",
        "page_title",
        "error",
        "checked_at",
        "checked_via",
        "note",
    ]
    with output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in sorted(rows, key=lambda item: (item["record_id"], item["field"], item["url"])):
            writer.writerow({**row, **results[row["url"]]})

    counts: dict[str, int] = {}
    for result in results.values():
        counts[result["outcome"]] = counts.get(result["outcome"], 0) + 1
    via_data = sum(1 for result in results.values() if result["checked_via"])
    moved = sum(1 for result in results.values() if result["note"].startswith("moved:"))
    print(f"wrote {output}: {counts}")
    print(
        f"asked at a data service instead of the page: {via_data}; moved: {moved}; "
        f"waited for rate limits: {_rate_state['spent']:.0f} s"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
