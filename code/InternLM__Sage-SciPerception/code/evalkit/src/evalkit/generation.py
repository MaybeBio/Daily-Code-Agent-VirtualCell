"""Run a generation callable over evaluation IDs and append run-bound prediction records.

The caller supplies `generate(eval_id) -> record fields` (model adapter plus transport) and the run
identity (task, ordered inputs, model and weights, service, decoding). Resuming appends only to a file of
the same run, and one process at a time holds an output path through an exclusive `<name>.lock` file.
"""

from collections.abc import Callable, Iterable, Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import socket
import threading
import time
from typing import Any
from urllib.error import HTTPError
import urllib.parse
import urllib.request

from evalkit.contract import read_predictions, run_id, run_record_path


def question_seed(seed: int, eval_id: str, sample: int = 0) -> int:
    """Per-question sampling seed, identical to the historical evaluation runs."""
    digest = hashlib.sha256(json.dumps([seed, eval_id, sample], sort_keys=True, ensure_ascii=False).encode())
    return int(digest.hexdigest()[:8], 16) % (2**31)


def input_binding(eval_ids: Sequence[str], rows: int, content_sha256: str) -> dict[str, Any]:
    """Bind input content to its ordered ID-to-row mapping; IDs must be unique and cover every row."""
    if len(eval_ids) != rows:
        raise ValueError(f"{len(eval_ids)} eval_ids for {rows} input rows")
    if len(set(eval_ids)) != len(eval_ids):
        raise ValueError("eval_ids are not unique")
    ordered = hashlib.sha256(json.dumps(list(eval_ids), separators=(",", ":")).encode()).hexdigest()
    return {"rows": rows, "content_sha256": content_sha256, "ordered_eval_ids_sha256": ordered}


def service_identity(api_base: str, model: str) -> dict[str, str]:
    """Endpoint without credentials, query or fragment, plus the served model name."""
    parts = urllib.parse.urlsplit(api_base)
    netloc = f"{parts.hostname}:{parts.port}" if parts.port else str(parts.hostname)
    return {"api_base": urllib.parse.urlunsplit((parts.scheme, netloc, parts.path.rstrip("/"), "", "")),
            "model": model}


def completion(api_base: str, body: Mapping[str, Any], timeout: float) -> dict[str, Any]:
    """POST an OpenAI-compatible /completions request; transport failures become `api_error` records."""
    call = urllib.request.Request(api_base.rstrip("/") + "/completions", data=json.dumps(body).encode(),
                                  headers={"Content-Type": "application/json"})
    http_status = None
    try:
        with urllib.request.urlopen(call, timeout=timeout) as response:
            http_status = response.status
            payload = json.load(response)
        choice = payload["choices"][0]
    except (OSError, ValueError, KeyError, IndexError) as error:
        status_code = error.code if isinstance(error, HTTPError) else http_status
        return {"status": "api_error", "content": "", "http_status": status_code,
                "error": f"{type(error).__name__}: {error}"}
    return {"status": "truncated" if choice.get("finish_reason") == "length" else "ok",
            "content": choice.get("text") or "", "finish_reason": choice.get("finish_reason"),
            "http_status": http_status, "usage": payload.get("usage"),
            "system_fingerprint": payload.get("system_fingerprint")}


def bind_output(out: Path, identity: Mapping[str, Any]) -> tuple[str, set[str]]:
    """Return the run id and IDs already written; refuse a file that belongs to another or no run."""
    current = run_id(identity)
    record = run_record_path(out)
    done: set[str] = set()
    if out.exists():
        existing = read_predictions(out)
        if existing.unbound or existing.run_ids not in ((), (current,)):
            raise ValueError(f"{out} holds records of another run ({list(existing.run_ids)}, "
                             f"{existing.unbound} without run_id); write this run to a new output path")
        done = set(existing.latest)
    if not done:
        record.write_text(json.dumps({"run_id": current, "identity": identity}, indent=2, sort_keys=True) + "\n")
    return current, done


def run(eval_ids: Iterable[str], generate: Callable[[str], Mapping[str, Any]], out: Path,
        identity: Mapping[str, Any], *, workers: int = 16) -> dict[str, Any]:
    """Generate every pending ID once; existing records of the same run are kept and skipped.

    A leftover `<name>.lock` after a crash blocks the path until it is removed by hand.
    """
    out.parent.mkdir(parents=True, exist_ok=True)
    lock_path = out.with_suffix(".lock")
    try:
        handle = os.open(lock_path, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError:
        raise ValueError(f"{lock_path} exists: another generation holds {out}; "
                         "remove the lock only if no such process is running") from None
    try:
        os.write(handle, f"{socket.gethostname()} {os.getpid()}\n".encode())
        os.close(handle)
        return _run_locked(list(eval_ids), generate, out, identity, workers)
    finally:
        lock_path.unlink()


def _run_locked(wanted: list[str], generate: Callable[[str], Mapping[str, Any]], out: Path,
                identity: Mapping[str, Any], workers: int) -> dict[str, Any]:
    current, done = bind_output(out, identity)
    pending = [eval_id for eval_id in wanted if eval_id not in done]
    lock = threading.Lock()

    def one(eval_id: str) -> None:
        began = time.time()
        # The loop writes the reserved fields last, so a generator cannot override them.
        record = {**generate(eval_id), "seconds": round(time.time() - began, 3), "eval_id": eval_id, "run_id": current}
        with lock, out.open("a", encoding="utf-8") as stream:
            stream.write(json.dumps(record, ensure_ascii=False) + "\n")

    with ThreadPoolExecutor(workers) as pool:
        list(pool.map(one, pending))
    return {"run_id": current, "requested": len(wanted), "skipped_existing": len(wanted) - len(pending)}
