"""Download and verify public cohorts into data/ with SHA-256 manifests.

Nothing in data/ is committed to git. This script uses Python's stdlib urllib.request (no extra
HTTP dependencies) to query official public APIs for the preregistered cohorts, prints exact file
names and sizes in --inspect mode, and downloads selected cohorts with streaming progress and a
MANIFEST.json record (date, URL, size, SHA-256).

Usage:
    python scripts/download_cohorts.py --inspect
    python scripts/download_cohorts.py --cohort burkina
    python scripts/download_cohorts.py --cohort onek1k
    python scripts/download_cohorts.py --cohort dong
    python scripts/download_cohorts.py --cohort all
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

try:
    from tqdm import tqdm
except ImportError:
    tqdm = None

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
sys.path.insert(0, str(ROOT / "src"))

from cellgemma_audit import config  # noqa: E402

HEADERS = {"User-Agent": "cellgemma-ancestry-audit/0.1 (+https://github.com/IdrisKulubi/cellgemma-ancestry-audit)"}


def _fmt_bytes(n: int | None) -> str:
    if n is None:
        return "unknown"
    val = float(n)
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if val < 1024 or unit == "TB":
            return f"{val:.1f} {unit}"
        val /= 1024
    return f"{val:.1f} TB"


def _http_json(url: str, timeout: float = 60.0):
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8"))


def _http_head_size(url: str, timeout: float = 30.0) -> int | None:
    req = urllib.request.Request(url, headers=HEADERS, method="HEAD")
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            cl = resp.headers.get("Content-Length")
            return int(cl) if cl and cl.isdigit() else None
    except urllib.error.URLError:
        return None


def resolve_burkina_files() -> list[dict]:
    """Resolve downloadable files for Burkina Faso (GEO GSE273781/GSE273785 + Zenodo 14719257)."""
    files: list[dict] = []
    for acc in config.COHORTS["burkina_faso_malaria"]["accessions"]:
        prefix = acc[:-3] + "nnn"
        url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{acc}/suppl/{acc}_RAW.tar"
        files.append({"name": f"{acc}_RAW.tar", "url": url, "size": _http_head_size(url), "source": f"GEO:{acc}"})

    data = _http_json("https://zenodo.org/api/records/14719257")
    for f in data.get("files", []):
        files.append(
            {
                "name": Path(f["key"]).name,
                "url": f["links"]["self"],
                "size": f.get("size"),
                "source": "Zenodo:14719257",
            }
        )
    return files


def resolve_onek1k_files() -> list[dict]:
    """Resolve the .h5ad asset URL(s) for OneK1K via the CZ CELLxGENE Discover Curation API."""
    cid = config.COHORTS["onek1k_western"]["cellxgene_collection"]
    data = _http_json(f"https://api.cellxgene.cziscience.com/curation/v1/collections/{cid}")
    files: list[dict] = []
    for ds in data.get("datasets", []):
        title = ds.get("title", ds.get("dataset_id", "onek1k"))
        for asset in ds.get("assets", []):
            if asset.get("filetype") == "H5AD":
                files.append(
                    {
                        "name": f"onek1k_{ds['dataset_id']}.h5ad",
                        "url": asset["url"],
                        "size": asset.get("filesize"),
                        "source": f"CELLxGENE:{cid} ({title})",
                    }
                )
    return files


def resolve_dong_files(*, all_files: bool = False) -> list[dict]:
    """Resolve Dryad file URLs for Dong PBMC cytokine screen (DOI 10.5061/dryad.4xgxd25g1).

    By default only selects `Integrated_raw.h5ad` (1.1 GB) and `README.md` instead of the
    ~4 GB of individual raw zips and rhinovirus files. Pass `all_files=True` to include all.
    """
    doi_encoded = "doi%3A10.5061%2Fdryad.4xgxd25g1"
    meta = _http_json(f"https://datadryad.org/api/v2/datasets/{doi_encoded}")
    ver_href = meta["_links"]["stash:version"]["href"]
    ver = _http_json(f"https://datadryad.org{ver_href}/files")
    keep = {"Integrated_raw.h5ad", "README.md"}
    files: list[dict] = []
    for f in ver.get("_embedded", {}).get("stash:files", []):
        if not all_files and f["path"] not in keep:
            continue
        dl = f["_links"]["stash:download"]["href"]
        files.append(
            {
                "name": f["path"],
                "url": f"https://datadryad.org{dl}",
                "size": f.get("size"),
                "source": "Dryad:10.5061/dryad.4xgxd25g1",
            }
        )
    return files


RESOLVERS = {
    "burkina": resolve_burkina_files,
    "onek1k": resolve_onek1k_files,
    "dong": resolve_dong_files,
}


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            chunk = f.read(1 << 20)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def download_file(
    url: str,
    dest: Path,
    *,
    expected_size: int | None = None,
    timeout: float = 120.0,
    max_retries: int = 8,
) -> tuple[int, str]:
    """Stream `url` to `dest` with HTTP Range resume, retries on transient timeouts, and SHA-256."""
    import time

    dest.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(1, max_retries + 1):
        existing = dest.stat().st_size if dest.exists() else 0
        if expected_size and existing == expected_size:
            break
        if expected_size and existing > expected_size:
            dest.unlink()
            existing = 0

        headers = dict(HEADERS)
        mode = "wb"
        if existing > 0:
            headers["Range"] = f"bytes={existing}-"
            mode = "ab"

        req = urllib.request.Request(url, headers=headers)
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                status = getattr(resp, "status", 200)
                if existing > 0 and status != 206:
                    # Server ignored Range; restart cleanly.
                    existing = 0
                    mode = "wb"
                cl = resp.headers.get("Content-Length")
                rem = int(cl) if cl and cl.isdigit() else None
                total = (existing + rem) if rem is not None else expected_size
                bar = (
                    tqdm(total=total, initial=existing, unit="B", unit_scale=True, desc=dest.name)
                    if tqdm
                    else None
                )
                try:
                    with open(dest, mode) as f:
                        while True:
                            chunk = resp.read(1 << 20)
                            if not chunk:
                                break
                            f.write(chunk)
                            if bar:
                                bar.update(len(chunk))
                finally:
                    if bar:
                        bar.close()
            if expected_size is None or dest.stat().st_size == expected_size:
                break
        except (TimeoutError, OSError, urllib.error.URLError) as exc:
            if attempt == max_retries:
                raise
            wait = min(30, 3 * attempt)
            print(f"  [retry {attempt}/{max_retries}] {dest.name}: {exc} — resuming in {wait}s...")
            time.sleep(wait)

    return dest.stat().st_size, _sha256_file(dest)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cohort", choices=[*RESOLVERS, "all"], default="all")
    ap.add_argument("--inspect", action="store_true", help="List available files and sizes without downloading.")
    args = ap.parse_args()

    targets = list(RESOLVERS) if args.cohort == "all" else [args.cohort]

    for name in targets:
        print(f"\n[{name}] querying remote manifest...")
        try:
            files = RESOLVERS[name]()
        except urllib.error.URLError as exc:
            print(f"  ERROR querying {name}: {exc}")
            continue
        for f in files:
            print(f"  - {f['name']} ({_fmt_bytes(f['size'])})  [{f['source']}]")
            print(f"    {f['url']}")

        if args.inspect:
            continue

        out_dir = DATA_DIR / name
        manifest = {"cohort": name, "utc": datetime.now(timezone.utc).isoformat(timespec="seconds"), "files": []}
        for f in files:
            dest = out_dir / f["name"]
            if dest.exists() and f["size"] and dest.stat().st_size == f["size"]:
                print(f"  [skip] {dest.relative_to(ROOT)} already present with matching size")
                sha = _sha256_file(dest)
                n_bytes = dest.stat().st_size
            else:
                n_bytes, sha = download_file(f["url"], dest, expected_size=f["size"])
            manifest["files"].append({**f, "local_path": str(dest.relative_to(ROOT)), "bytes": n_bytes, "sha256": sha})

        m_path = out_dir / "MANIFEST.json"
        m_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
        print(f"  wrote {m_path.relative_to(ROOT)}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
