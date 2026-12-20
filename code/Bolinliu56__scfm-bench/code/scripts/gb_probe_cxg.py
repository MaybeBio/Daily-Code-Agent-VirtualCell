#!/usr/bin/env python3
"""Probe CELLxGENE collections for Tabula Sapiens / Muris: list datasets, assays, cells, h5ad sizes."""
import json
import urllib.request

API = "https://api.cellxgene.cziscience.com/curation/v1/collections/"
COLLECTIONS = {
    "Tabula Sapiens": "e5f58829-1a66-40b5-a624-9046778e74f5",
    "Tabula Muris Senis": "0b9d8a04-bb9d-44da-aa27-705bb65b54eb",
}


def get(url, timeout=60):
    req = urllib.request.Request(url, headers={"Accept": "application/json"})
    return json.loads(urllib.request.urlopen(req, timeout=timeout).read().decode())


for name, cid in COLLECTIONS.items():
    print("=" * 20, name, cid)
    try:
        col = get(API + cid)
    except Exception as e:
        print("  fetch failed:", e)
        continue
    rows = []
    for ds in col.get("datasets", []):
        cells = ds.get("cell_count") or 0
        assays = sorted({a.get("label", "") for a in ds.get("assay", [])})
        tissues = sorted({t.get("label", "") for t in ds.get("tissue", [])})
        h5ad = [a for a in ds.get("assets", []) if (a.get("filetype") or "").upper() == "H5AD"]
        if not h5ad:
            continue
        size = h5ad[0].get("filesize") or 0
        rows.append((cells, ds.get("title", "")[:70], "+".join(assays)[:38],
                     "+".join(tissues)[:34], round(size / 1e9, 2), h5ad[0].get("url")))
    rows.sort(reverse=True)
    print(f"  datasets with h5ad: {len(rows)}")
    for cells, title, assay, tissue, gb, url in rows[:14]:
        print(f"  {cells:>9,} cells | {gb:5.2f} GB | {assay:38s} | {tissue:34s} | {title}")
    print("  total GB of all listed:", round(sum(r[4] for r in rows), 1))
