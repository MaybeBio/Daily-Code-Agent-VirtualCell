#!/usr/bin/env python3
"""Download selected CELLxGENE datasets (h5ad) by title substring.

usage: gb_download_cxg.py "Tabula Muris Senis" "Lung - A single-cell" ["Spleen - ..."]
       first arg = collection key (Tabula Sapiens | Tabula Muris Senis), rest = title substrings
"""
import json
import os
import subprocess
import sys
import urllib.request

API = "https://api.cellxgene.cziscience.com/curation/v1/collections/"
COLLECTIONS = {
    "Tabula Sapiens": "e5f58829-1a66-40b5-a624-9046778e74f5",
    "Tabula Muris Senis": "0b9d8a04-bb9d-44da-aa27-705bb65b54eb",
}
OUT = "/root/autodl-tmp/gb/data/cxg"
os.makedirs(OUT, exist_ok=True)


def get(url, timeout=90):
    req = urllib.request.Request(url, headers={"Accept": "application/json"})
    return json.loads(urllib.request.urlopen(req, timeout=timeout).read().decode())


def slug(title):
    keep = [c for c in title if c.isalnum() or c in " -_"]
    return "".join(keep).strip().replace(" ", "_")[:60]


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        return 2
    key, subs = sys.argv[1], sys.argv[2:]
    col = get(API + COLLECTIONS[key])
    picked = []
    for ds in col.get("datasets", []):
        title = ds.get("title") or ""
        if not any(s.lower() in title.lower() for s in subs):
            continue
        h5ad = [a for a in ds.get("assets", []) if (a.get("filetype") or "").upper() == "H5AD"]
        if not h5ad:
            continue
        a = h5ad[0]
        picked.append((title, ds.get("cell_count") or 0, a.get("filesize") or 0, a["url"]))
    print(f"{len(picked)} dataset(s) matched")
    for title, cells, size, url in picked:
        name = slug(title) + ".h5ad"
        path = os.path.join(OUT, name)
        want = int(size)
        have = os.path.getsize(path) if os.path.exists(path) else 0
        print(f"- {title[:60]} | {cells:,} cells | {want/1e9:.2f} GB | have {have/1e9:.2f} GB")
        if want and have == want:
            print("  already complete")
            continue
        cmd = ["curl", "-sL", "--retry", "5", "--retry-delay", "3", "--max-time", "7200",
               "-C", "-", "-o", path, url]
        r = subprocess.run(cmd)
        now = os.path.getsize(path) if os.path.exists(path) else 0
        print(f"  curl rc={r.returncode} size {now/1e9:.2f} GB", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
