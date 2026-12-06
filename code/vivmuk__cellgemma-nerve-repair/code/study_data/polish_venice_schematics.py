"""
Surgically fix 3 minor text typos in the Venice scientific schematics using
POST /api/v1/image/edit while keeping 100% of the visual layout intact.
"""

from __future__ import annotations

import base64
import json
import os
import time
import urllib.request
from pathlib import Path

FIG_DIR = Path(__file__).resolve().parent.parent / "paper_orchestra_bundle" / "figures"
API_KEY = os.environ["VENICE_API_KEY"]

# Discover available inpaint/edit model IDs first
req = urllib.request.Request(
    "https://api.venice.ai/api/v1/models?type=inpaint",
    headers={"Authorization": f"Bearer {API_KEY}"},
)
models = [m["id"] for m in json.loads(urllib.request.urlopen(req, timeout=15).read()).get("data", [])]
print("Available edit models:", models)
edit_model = "nano-banana-pro-edit" if "nano-banana-pro-edit" in models else (
    "nano-banana-2-edit" if "nano-banana-2-edit" in models else (
        "qwen-edit" if "qwen-edit" in models else models[0]
    )
)
print("Selected edit model:", edit_model)

EDITS = [
    (
        "fig1_methodology_workflow.png",
        "In the top-left of Panel A, fix the typo in the label 'Electrospun polyacry- ┘onitrile-co-methylacrylate (PAN-MA) nanofibers' so it reads cleanly as 'Electrospun PAN-MA nanofibers' on two crisp lines without any stray bracket symbol. Keep every other element, cell, conduit, chart, and text label in the entire figure completely identical.",
    ),
    (
        "fig2_cellular_mechanisms.png",
        "In the lower-left of Phase 1, fix the spelling of the label 'α-v-βeβ-1 integrin (ITGAV/ITGB1)' so it reads cleanly as 'αvβ1 integrin (ITGAV/ITGB1)'. Keep every other cell, receptor, arrow, myelin sheath, and text label in the entire figure completely identical.",
    ),
    (
        "fig6_sequential_conduit_design.png",
        "Change only two text labels in the lower-left of the conduit: change 'Elongated Teal Schwann Cells' to 'Migrating Schwann Cells', and change 'Sprouting Golden Regenerating Axons' to 'Regenerating Axons'. Keep all artwork, conduit, cells, myelin, colors, arrows, and all other labels completely identical.",
    ),
]

for fname, prompt in EDITS:
    fpath = FIG_DIR / fname
    b64_img = base64.b64encode(fpath.read_bytes()).decode("ascii")
    payload = {
        "model": edit_model,
        "prompt": prompt,
        "image": b64_img,
        "aspect_ratio": "16:9",
        "safe_mode": True,
    }
    req = urllib.request.Request(
        "https://api.venice.ai/api/v1/image/edit",
        data=json.dumps(payload).encode("utf-8"),
        headers={
            "Authorization": f"Bearer {API_KEY}",
            "Content-Type": "application/json",
        },
        method="POST",
    )
    t0 = time.time()
    print(f"Editing {fname} with {edit_model}...")
    with urllib.request.urlopen(req, timeout=180) as resp:
        out_bytes = resp.read()
    # Backup original once, then overwrite with clean edited version
    backup = FIG_DIR / f"_orig_{fname}"
    if not backup.exists():
        backup.write_bytes(fpath.read_bytes())
    fpath.write_bytes(out_bytes)
    print(f"  Updated {fname} ({len(out_bytes)/1024:.0f} KB) in {time.time() - t0:.1f}s")
