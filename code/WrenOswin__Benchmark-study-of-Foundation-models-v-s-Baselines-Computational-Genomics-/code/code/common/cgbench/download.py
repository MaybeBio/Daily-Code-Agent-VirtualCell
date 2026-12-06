"""Robust downloads for model checkpoints.

* streams to ``<dest>.part`` and only renames when the size checks out
* large files are fetched with several parallel HTTP range requests (S3/Zenodo throttle
  single connections), each piece retried independently
* ``extract_tar`` / ``extract_members`` unpack archives
"""
from __future__ import annotations

import tarfile
import threading
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

UA = {"User-Agent": "cgbench/1.0"}
PIECE = 64 * 2**20


def _probe(url: str) -> tuple[str, int | None, bool]:
    """Return (final_url, total_size, supports_ranges)."""
    req = urllib.request.Request(url, headers={**UA, "Range": "bytes=0-0"})
    with urllib.request.urlopen(req, timeout=120) as r:
        final = r.geturl()
        cr = r.headers.get("Content-Range")
        if r.status == 206 and cr and "/" in cr and not cr.endswith("/*"):
            return final, int(cr.rsplit("/", 1)[1]), True
        total = r.headers.get("content-length")
        return final, int(total) if total else None, False


def _fetch_range(url: str, start: int, end: int, f, lock, bar, retries: int = 6):
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers={**UA, "Range": f"bytes={start}-{end}"})
            with urllib.request.urlopen(req, timeout=300) as r:
                data = r.read()
            if len(data) != end - start + 1:
                raise OSError(f"short read {len(data)} for {start}-{end}")
            with lock:
                f.seek(start)
                f.write(data)
            bar.update(len(data))
            return
        except Exception:  # noqa: BLE001
            if attempt == retries:
                raise
            time.sleep(3 * attempt)


def download(url: str, dest: str | Path, min_bytes: int = 1, retries: int = 3,
             connections: int = 8) -> Path:
    """Download ``url`` to ``dest`` unless a big-enough copy is already there."""
    from tqdm.auto import tqdm

    dest = Path(dest)
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return dest
    if dest.exists():
        dest.unlink()  # empty/partial leftovers from an earlier failed attempt
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    for attempt in range(1, retries + 1):
        try:
            final_url, total, ranged = _probe(url)
            with tqdm(total=total, unit="B", unit_scale=True, desc=dest.name) as bar:
                if ranged and total and total > 2 * PIECE and connections > 1:
                    with open(part, "wb") as f:
                        f.truncate(total)
                        lock = threading.Lock()
                        spans = [(s, min(s + PIECE, total) - 1) for s in range(0, total, PIECE)]
                        with ThreadPoolExecutor(connections) as ex:
                            for fut in [ex.submit(_fetch_range, final_url, s, e, f, lock, bar)
                                        for s, e in spans]:
                                fut.result()
                else:
                    with urllib.request.urlopen(urllib.request.Request(url, headers=UA),
                                                timeout=600) as r, open(part, "wb") as f:
                        while chunk := r.read(1 << 22):
                            f.write(chunk)
                            bar.update(len(chunk))
            size = part.stat().st_size
            if size < min_bytes or (total and size != total):
                raise OSError(f"got {size} bytes (expected {total or f'>= {min_bytes}'})")
            part.replace(dest)
            return dest
        except Exception as e:  # noqa: BLE001
            print(f"  attempt {attempt}/{retries} failed: {e}")
            part.unlink(missing_ok=True)
            time.sleep(5 * attempt)
    raise RuntimeError(f"Could not download {url}.\nDownload it manually in a browser and save it as:\n  {dest}")


def extract_tar(archive: str | Path, into: str | Path, delete: bool = False) -> Path:
    archive, into = Path(archive), Path(into)
    into.mkdir(parents=True, exist_ok=True)
    with tarfile.open(archive) as t:
        try:
            t.extractall(into, filter="data")
        except TypeError:  # Python < 3.11.4
            t.extractall(into)
    if delete:
        archive.unlink()
    return into


def extract_members(archive: str | Path, into: str | Path, basenames: list[str]) -> list[Path]:
    """Extract only files whose basename is in ``basenames`` (flattened into ``into``)."""
    into = Path(into)
    into.mkdir(parents=True, exist_ok=True)
    got = []
    with tarfile.open(archive, "r|*") as t:
        for m in t:
            base = Path(m.name).name
            if m.isfile() and base in basenames and not (into / base).exists():
                with t.extractfile(m) as src, open(into / base, "wb") as dst:
                    while chunk := src.read(1 << 22):
                        dst.write(chunk)
                got.append(into / base)
                if all((into / b).exists() for b in basenames):
                    break
    return got
