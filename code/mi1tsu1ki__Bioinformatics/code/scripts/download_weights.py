"""Download pre-trained scBridge-FM checkpoints from GitHub Release with SHA256 verification."""

from __future__ import annotations

import argparse
import hashlib
import ssl
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from scbridge_fm.paths import configure_local_caches

# Updated automatically after experiments complete and GitHub Release is published
RELEASE_REPO = "mi1tsu1ki/Bioinformatics"
RELEASE_TAG = "v0.1.0"

WEIGHT_MANIFEST: dict[str, dict[str, str]] = {
    "scbridge_hpancreas_light.pt": {
        "sha256": "0fb4a7fb91dcd1713663707befbcdcb85aab4fc35127e81e627287de34201984",
        "desc": "Human Pancreas Light tier (512 genes, 4L, 1.22M, Mac 8GB / CPU)",
    },
    "scbridge_hpancreas_base.pt": {
        "sha256": "32dc8e98c277abf97fd0ba278055733cfa569be167d1c559e47ebdbd69b63364",
        "desc": "Human Pancreas Base tier (1024 genes, 6L, 6.83M, MPS 16GB+ / GPU)",
    },
    "scbridge_hpancreas_large.pt": {
        "sha256": "5bdbe802f1293510bdb42224383d30131975286fdfad8249515e6fa0b7cd40c4",
        "desc": "Human Pancreas Large tier (2048 genes, 8L, 20.07M, GPU)",
    },
    "scbridge_myeloid_base.pt": {
        "sha256": "8aa89c38e3042850448a3cfa7262d6ee016bee452c810f7da6fe31dd6d59d9f7",
        "desc": "Pan-Cancer Myeloid Base tier (1024 genes, 6L, 6.83M)",
    },
    "scbridge_ms_base.pt": {
        "sha256": "0257d6ce4c1624e5bb29b430ca5c99a537130bb484060488dfb00f1fa7b570a8",
        "desc": "Multiple Sclerosis CNS Base tier (1024 genes, 6L, 6.83M)",
    },
}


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


def main() -> None:
    parser = argparse.ArgumentParser(description="Download scBridge-FM Release checkpoints")
    parser.add_argument("--repo", default=RELEASE_REPO, help="GitHub owner/repo")
    parser.add_argument("--tag", default=RELEASE_TAG, help="Release tag")
    parser.add_argument("--files", nargs="*", default=None, help="Specific checkpoint filenames")
    args = parser.parse_args()

    paths = configure_local_caches()
    if args.files:
        targets = [f if f.endswith(".pt") else f"{f}.pt" for f in args.files]
        if args.repo == RELEASE_REPO:
            unknown = [f for f in targets if f not in WEIGHT_MANIFEST]
            if unknown:
                print(
                    f"[ERROR] Unknown checkpoint file(s): {', '.join(unknown)}. "
                    f"Available: {', '.join(WEIGHT_MANIFEST.keys())}",
                    file=sys.stderr,
                )
                raise SystemExit(1)
    else:
        targets = list(WEIGHT_MANIFEST.keys())

    ssl_ctx = _build_ssl_context()
    for fname in targets:
        meta = WEIGHT_MANIFEST.get(fname, {"sha256": "", "desc": fname})
        dest = paths.checkpoints / fname
        if dest.exists() and (not meta["sha256"] or sha256_file(dest) == meta["sha256"]):
            print(f"[OK] {fname} already verified at {dest}")
            continue
        url = f"https://github.com/{args.repo}/releases/download/{args.tag}/{fname}"
        print(f"[DL] {fname} ({meta['desc']}) <- {url}")
        tmp = dest.with_suffix(".pt.part")
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "scBridge-FM/0.1"})
            with urllib.request.urlopen(req, timeout=120, context=ssl_ctx) as resp, tmp.open("wb") as out:
                while True:
                    buf = resp.read(1024 * 1024)
                    if not buf:
                        break
                    out.write(buf)
            digest = sha256_file(tmp)
            if meta["sha256"] and digest != meta["sha256"]:
                raise ValueError(f"SHA256 mismatch for {fname}: expected {meta['sha256']}, got {digest}")
            tmp.replace(dest)
            print(f"[DONE] {fname} | sha256={digest}")
        except Exception as exc:
            tmp.unlink(missing_ok=True)
            print(f"[ERROR] Failed to download {fname}: {exc}", file=sys.stderr)
            raise SystemExit(1)


if __name__ == "__main__":
    main()
