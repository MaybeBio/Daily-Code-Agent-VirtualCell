#!/usr/bin/env python3
"""Fast, resumable 16-stream parallel downloader for official `google/cellgemma-e4b` BF16 shards.

Uses authenticated Hugging Face Hub redirect URLs (`us.aws.cdn.hf.co`) with byte-range chunks
and a sidecar `.progress.json` so downloads run 20-50x faster than throttled Xet and resume cleanly.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import os
import struct
import threading
import time
from pathlib import Path

import requests
from huggingface_hub import get_token

SHARDS = [
    "model-00001-of-00003.safetensors",
    "model-00002-of-00003.safetensors",
    "model-00003-of-00003.safetensors",
]


def resolve_cdn_url(repo_id: str, filename: str, token: str | None) -> tuple[str, int]:
    """Follow HF resolve redirect once to obtain direct CDN URL and exact Content-Length."""
    url = f"https://huggingface.co/{repo_id}/resolve/main/{filename}"
    headers = {"Authorization": f"Bearer {token}"} if token else {}
    resp = requests.head(url, headers=headers, allow_redirects=True, timeout=30)
    resp.raise_for_status()
    size = int(resp.headers["Content-Length"])
    return resp.url, size


def verify_safetensors_header(path: Path) -> int:
    """Verify valid safetensors JSON header and return tensor count."""
    with path.open("rb") as fh:
        hlen = struct.unpack("<Q", fh.read(8))[0]
        hdr = json.loads(fh.read(hlen).decode("utf-8"))
    return sum(1 for k in hdr if k != "__metadata__")


def download_shard_parallel(
    repo_id: str,
    filename: str,
    dest_dir: Path,
    token: str | None,
    workers: int = 16,
    chunk_mb: int = 16,
) -> None:
    dest_path = dest_dir / filename
    prog_path = dest_dir / f".{filename}.progress.json"

    cdn_url, total_bytes = resolve_cdn_url(repo_id, filename, token)
    chunk_bytes = chunk_mb * 1024 * 1024
    n_chunks = (total_bytes + chunk_bytes - 1) // chunk_bytes

    if dest_path.exists() and dest_path.stat().st_size == total_bytes and not prog_path.exists():
        n_tensors = verify_safetensors_header(dest_path)
        print(f"[SKIP] {filename} already complete ({total_bytes / 1e9:.2f} GB, {n_tensors} tensors).", flush=True)
        return

    done_chunks: set[int] = set()
    if prog_path.exists() and dest_path.exists() and dest_path.stat().st_size == total_bytes:
        done_chunks = set(json.loads(prog_path.read_text(encoding="utf-8")).get("done", []))
    else:
        # Pre-allocate sparse file of exact size
        dest_dir.mkdir(parents=True, exist_ok=True)
        with dest_path.open("wb") as fh:
            fh.truncate(total_bytes)
        prog_path.write_text(json.dumps({"total_bytes": total_bytes, "done": []}), encoding="utf-8")

    pending = [i for i in range(n_chunks) if i not in done_chunks]
    print(
        f"[START] {filename}: {total_bytes / 1e9:.2f} GB | {len(done_chunks)}/{n_chunks} chunks done | "
        f"fetching {len(pending)} chunks ({workers} streams x {chunk_mb} MB)...",
        flush=True,
    )

    lock = threading.Lock()
    state = {"cdn_url": cdn_url, "bytes_session": 0, "done": set(done_chunks)}
    t0 = time.perf_counter()

    # Open raw fd for thread-safe positional os.pwrite
    fd = os.open(str(dest_path), os.O_RDWR)
    local_tls = threading.local()

    def get_session() -> requests.Session:
        sess = getattr(local_tls, "session", None)
        if sess is None:
            sess = requests.Session()
            local_tls.session = sess
        return sess

    def fetch_chunk(idx: int) -> None:
        start = idx * chunk_bytes
        end = min(start + chunk_bytes - 1, total_bytes - 1)
        expected = end - start + 1
        sess = get_session()

        for attempt in range(6):
            url = state["cdn_url"]
            try:
                r = sess.get(url, headers={"Range": f"bytes={start}-{end}"}, timeout=60)
                if r.status_code in (401, 403):
                    with lock:
                        state["cdn_url"], _ = resolve_cdn_url(repo_id, filename, token)
                    continue
                r.raise_for_status()
                data = r.content
                if len(data) != expected:
                    raise IOError(f"Short read on chunk {idx}: {len(data)} != {expected}")
                # Positional write is thread-safe on macOS/POSIX
                written = 0
                while written < expected:
                    n = os.pwrite(fd, data[written:], start + written)
                    written += n
                with lock:
                    state["done"].add(idx)
                    state["bytes_session"] += expected
                    n_done = len(state["done"])
                    if n_done % 16 == 0 or n_done == n_chunks:
                        prog_path.write_text(
                            json.dumps({"total_bytes": total_bytes, "done": sorted(state["done"])}),
                            encoding="utf-8",
                        )
                        dt = max(time.perf_counter() - t0, 1e-3)
                        mb_s = state["bytes_session"] / dt / 1e6
                        pct = 100.0 * n_done / n_chunks
                        print(
                            f"  {filename}: {pct:5.1f}% ({n_done}/{n_chunks} chunks) | {mb_s:.2f} MB/s",
                            flush=True,
                        )
                return
            except Exception as exc:
                if attempt == 5:
                    raise RuntimeError(f"Chunk {idx} of {filename} failed after 6 attempts: {exc}") from exc
                time.sleep(min(2**attempt, 10))

    try:
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
            futs = [ex.submit(fetch_chunk, i) for i in pending]
            for fut in concurrent.futures.as_completed(futs):
                fut.result()
    finally:
        os.close(fd)

    if len(state["done"]) == n_chunks:
        prog_path.unlink(missing_ok=True)
        n_tensors = verify_safetensors_header(dest_path)
        dt = time.perf_counter() - t0
        print(
            f"[DONE] {filename} verified ({total_bytes / 1e9:.2f} GB, {n_tensors} tensors) "
            f"in {dt:.1f}s ({state['bytes_session'] / max(dt, 1e-3) / 1e6:.2f} MB/s)!",
            flush=True,
        )


def main() -> None:
    parser = argparse.ArgumentParser(description="Parallel resumable HF CDN downloader for CellGemma BF16.")
    parser.add_argument("--repo-id", default="google/cellgemma-e4b")
    parser.add_argument("--dest-dir", default="models/cellgemma-e4b")
    parser.add_argument("--workers", type=int, default=16)
    parser.add_argument("--chunk-mb", type=int, default=16)
    args = parser.parse_args()

    token = os.environ.get("HF_TOKEN") or get_token()
    dest = Path(args.dest_dir)
    dest.mkdir(parents=True, exist_ok=True)

    for shard in SHARDS:
        download_shard_parallel(
            repo_id=args.repo_id,
            filename=shard,
            dest_dir=dest,
            token=token,
            workers=args.workers,
            chunk_mb=args.chunk_mb,
        )
    print("ALL_BF16_SHARDS_READY", flush=True)


if __name__ == "__main__":
    main()
