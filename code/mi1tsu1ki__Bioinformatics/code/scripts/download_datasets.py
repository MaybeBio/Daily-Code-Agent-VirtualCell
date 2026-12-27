"""Download and SHA256-verify real multi-organ human scRNA-seq .h5ad benchmark datasets."""

from __future__ import annotations

import argparse
import hashlib
import os
import ssl
import sys
import time
import urllib.request
from pathlib import Path

# Allow running directly before editable install
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from scbridge_fm.configs import DATASET_FILES, HF_MIRROR_ENDPOINTS, RemoteDatasetFile
from scbridge_fm.paths import configure_local_caches

VALID_DATASET_KEYS = list(dict.fromkeys(f.dataset_key for f in DATASET_FILES))


def _build_ssl_context() -> ssl.SSLContext:
    try:
        import certifi

        return ssl.create_default_context(cafile=certifi.where())
    except Exception:
        return ssl.create_default_context()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while True:
            chunk = f.read(1024 * 1024)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def download_one(item: RemoteDatasetFile, raw_dir: Path, force: bool = False) -> Path:
    dest = raw_dir / item.local_relpath
    dest.parent.mkdir(parents=True, exist_ok=True)

    if dest.exists() and not force:
        digest = sha256_file(dest)
        if digest == item.sha256:
            print(f"[OK] Verified existing {item.local_relpath} ({dest.stat().st_size / 1e6:.1f} MB)")
            return dest
        print(f"[WARN] Checksum mismatch for {item.local_relpath}, re-downloading...")

    env_ep = os.environ.get("HF_ENDPOINT")
    endpoints = ([env_ep.rstrip("/")] if env_ep else []) + list(HF_MIRROR_ENDPOINTS)
    seen: set[str] = set()
    ordered_eps = [ep for ep in endpoints if not (ep in seen or seen.add(ep))]

    last_err: Exception | None = None
    tmp_path = dest.with_suffix(dest.suffix + ".part")
    ssl_ctx = _build_ssl_context()
    for ep in ordered_eps:
        url = f"{ep}/datasets/{item.repo_id}/resolve/main/{item.repo_path}"
        print(f"[DL] {item.local_relpath} ({item.size_bytes / 1e6:.1f} MB) <- {url}")
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "scBridge-FM/0.1"})
            t0 = time.time()
            with urllib.request.urlopen(req, timeout=60, context=ssl_ctx) as resp, tmp_path.open("wb") as out:
                downloaded = 0
                while True:
                    buf = resp.read(1024 * 1024)
                    if not buf:
                        break
                    out.write(buf)
                    downloaded += len(buf)
            elapsed = max(time.time() - t0, 1e-3)
            digest = sha256_file(tmp_path)
            if digest != item.sha256:
                raise ValueError(f"SHA256 mismatch: expected {item.sha256}, got {digest}")
            tmp_path.replace(dest)
            print(
                f"[DONE] {item.local_relpath} | {downloaded / 1e6:.1f} MB in {elapsed:.1f}s "
                f"({downloaded / 1e6 / elapsed:.1f} MB/s) | SHA256 OK"
            )
            return dest
        except Exception as exc:
            last_err = exc
            print(f"[FAIL] {ep}: {exc}")
            if tmp_path.exists():
                tmp_path.unlink(missing_ok=True)
    raise RuntimeError(f"Failed to download {item.local_relpath}: {last_err}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Download scBridge-FM multi-organ scRNA-seq datasets")
    parser.add_argument(
        "--datasets",
        nargs="+",
        choices=VALID_DATASET_KEYS,
        default=VALID_DATASET_KEYS,
        help="Dataset keys to download",
    )
    parser.add_argument("--force", action="store_true", help="Force re-download")
    args = parser.parse_args()

    paths = configure_local_caches()
    targets = [f for f in DATASET_FILES if f.dataset_key in set(args.datasets)]
    print(f"Downloading {len(targets)} verified .h5ad files into {paths.data_raw} ...")
    for item in targets:
        download_one(item, paths.data_raw, force=args.force)
    print("All requested datasets downloaded and SHA256-verified.")


if __name__ == "__main__":
    main()
