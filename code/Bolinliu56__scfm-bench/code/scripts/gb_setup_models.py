#!/usr/bin/env python3
"""Download Geneformer V2-316M weights + token dictionaries into /root/autodl-tmp/gb/models/geneformer."""
import json
import os
import sys
import urllib.request

os.environ.setdefault("HF_ENDPOINT", "https://hf-mirror.com")
OUT = "/root/autodl-tmp/gb/models/geneformer"
os.makedirs(OUT, exist_ok=True)

try:
    from huggingface_hub import snapshot_download
except Exception as e:
    print("no huggingface_hub:", e)
    sys.exit(2)

req = urllib.request.Request("https://hf-mirror.com/api/models/ctheodoris/Geneformer",
                             headers={"Accept": "application/json"})
try:
    meta = json.loads(urllib.request.urlopen(req, timeout=40).read().decode())
    names = [s["rfilename"] for s in meta.get("siblings", [])]
except Exception as e:
    names = []
    print("listing failed:", e)

print("files in repo:", len(names))
for n in names:
    if "316M" in n or n.endswith(".pkl"):
        print("  ", n)

pats = ["Geneformer-V2-316M/*"]
pkls = [n for n in names if n.endswith(".pkl")]
pats += pkls
print("patterns:", pats)
path = snapshot_download(repo_id="ctheodoris/Geneformer", allow_patterns=pats,
                         local_dir=OUT, max_workers=4)
print("downloaded to", path)

for root, _dirs, files in os.walk(OUT):
    for f in files:
        p = os.path.join(root, f)
        print(f"{os.path.getsize(p)/1e6:9.1f} MB  {p}")
