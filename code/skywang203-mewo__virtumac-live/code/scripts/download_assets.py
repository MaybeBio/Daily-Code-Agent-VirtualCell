#!/usr/bin/env python3
"""Download and verify VirtuMac-Live binary .npz assets from GitHub Releases.

Uses only the Python standard library (no third-party dependencies required).
Existing local files in ``assets/`` are automatically skipped unless ``--force``
is passed.

Examples:
    python scripts/download_assets.py
    python scripts/download_assets.py --repo skywang203-mewo/virtumac-live --tag v1.0.0
"""

from __future__ import annotations

import argparse
import hashlib
import os
import sys
import urllib.error
import urllib.request
from pathlib import Path
from typing import Dict

PROJECT_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_ASSETS_DIR = PROJECT_ROOT / "assets"
DEFAULT_REPO = os.environ.get("VIRTUMAC_GITHUB_REPO", "skywang203-mewo/virtumac-live")
DEFAULT_TAG = os.environ.get("VIRTUMAC_RELEASE_TAG", "v1.0.0")

# Expected SHA-256 digests for the v1.0.0 release assets
ASSET_SHA256: Dict[str, str] = {
    "model_bundle.npz": "aed4185536e05d77d76f122fcefa524f6e87cde631e4e292f12a46f90fc8f914",
    "gallery_6h.npz": "f301d80abd381ab5f9c7771259640af3a573a85d3c823933ea4ce012aee1a7c8",
    "demo_fovs.npz": "0a9087b03e9fd899486dabad6dc5e9e3ba99335785f73451b7f1cfd27913406b",
}


def compute_sha256(path: Path) -> str:
    """Return the hex SHA-256 checksum of a file."""
    hasher = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            hasher.update(chunk)
    return hasher.hexdigest()


def download_file(url: str, dest: Path) -> None:
    """Stream-download a remote file to a temporary path and atomically rename."""
    tmp_path = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(
        url,
        headers={"User-Agent": "virtumac-live-asset-downloader/1.0"},
    )
    try:
        with urllib.request.urlopen(req, timeout=60) as resp, open(tmp_path, "wb") as out:
            total = resp.headers.get("Content-Length")
            total_bytes = int(total) if total and total.isdigit() else 0
            downloaded = 0
            while True:
                chunk = resp.read(1 << 18)
                if not chunk:
                    break
                out.write(chunk)
                downloaded += len(chunk)
                if total_bytes > 0:
                    pct = downloaded * 100.0 / total_bytes
                    print(f"\r  Downloading {dest.name}: {pct:5.1f}%", end="", flush=True)
        print()
        tmp_path.replace(dest)
    except Exception:
        if tmp_path.exists():
            tmp_path.unlink()
        raise


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Download VirtuMac-Live .npz assets from GitHub Releases."
    )
    parser.add_argument(
        "--repo",
        type=str,
        default=DEFAULT_REPO,
        help="GitHub repository in 'owner/repo' format.",
    )
    parser.add_argument(
        "--tag",
        type=str,
        default=DEFAULT_TAG,
        help="GitHub Release tag (default: v1.0.0).",
    )
    parser.add_argument(
        "--assets-dir",
        type=Path,
        default=DEFAULT_ASSETS_DIR,
        help="Destination directory for .npz bundles (default: assets/).",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Re-download files even if they already exist locally.",
    )
    parser.add_argument(
        "--skip-verify",
        action="store_true",
        help="Skip SHA-256 integrity verification.",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    assets_dir = args.assets_dir.resolve()
    assets_dir.mkdir(parents=True, exist_ok=True)

    print(f"Target assets directory: {assets_dir}")
    failures = 0

    for filename, expected_sha in ASSET_SHA256.items():
        dest = assets_dir / filename

        if dest.is_file() and not args.force:
            if args.skip_verify:
                print(f"[SKIP] {filename} already exists locally.")
                continue
            actual_sha = compute_sha256(dest)
            if actual_sha == expected_sha:
                print(f"[SKIP] {filename} already exists and passed SHA-256 check.")
                continue
            print(
                f"[WARN] {filename} exists locally (checksum mismatch); keeping local file. "
                "Use --force to overwrite."
            )
            continue

        if "YOUR_GITHUB_USERNAME" in args.repo:
            print(
                f"[ERROR] Placeholder repository '{args.repo}' detected. "
                "Pass `--repo <owner>/<repo>` after creating your GitHub Release.",
                file=sys.stderr,
            )
            return 1

        url = f"https://github.com/{args.repo}/releases/download/{args.tag}/{filename}"
        print(f"[GET ] {url}")
        try:
            download_file(url, dest)
            if not args.skip_verify:
                actual_sha = compute_sha256(dest)
                if actual_sha != expected_sha:
                    print(
                        f"[FAIL] SHA-256 mismatch for {filename}\n"
                        f"       expected: {expected_sha}\n"
                        f"       actual:   {actual_sha}",
                        file=sys.stderr,
                    )
                    failures += 1
                    continue
            print(f"[OK  ] {filename} ready.")
        except urllib.error.URLError as exc:
            print(f"[FAIL] Could not download {filename}: {exc}", file=sys.stderr)
            failures += 1

    if failures:
        print(f"Completed with {failures} error(s).", file=sys.stderr)
        return 1

    print("All required .npz assets are ready.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
