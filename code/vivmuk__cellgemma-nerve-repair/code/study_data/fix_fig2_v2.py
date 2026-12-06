"""
Fix all biological schematic inaccuracies in Figure 2 (`fig2_cellular_mechanisms.png`)
identified by Astra Pro and the independent local audit via Venice `nano-banana-pro-edit`.
"""

from __future__ import annotations

import base64
import json
import os
import time
import urllib.request
from pathlib import Path

FIG_PATH = Path(__file__).resolve().parent.parent / "paper_orchestra_bundle" / "figures" / "fig2_cellular_mechanisms.png"
API_KEY = os.environ["VENICE_API_KEY"]

prompt = (
    "Make four exact scientific corrections to this cellular illustration while keeping the overall layout, art style, colors, nanofibers, Schwann cells, and myelin sheath completely identical:\n"
    "1. In Phase 2 (top-right blue Schwann cell), replace the text 'GDNF activates GPR56 (ADGRG1)' with 'GDNF activates GFRα1/RET' and make the receptor beneath it a clean tyrosine kinase receptor dimer instead of a 7-transmembrane serpentine loop.\n"
    "2. In Phase 2 (top-right blue Schwann cell), replace the label '↓ERBB2/3' directly below the purple receptor with 'NRG1 / ERBB2/3' so the downward arrow cleanly shows canonical NRG1–ERBB2/3 signaling supporting 'SREBP lipid synthesis' and 'EGR2/NAB2/SOX10'.\n"
    "3. In Phase 1 (upper-left near the macrophages), change the blunt T-bar line from 'Day 5 TNF-α IL-1α IL-6' pointing toward the amber macrophage into a normal directional activation arrow (→), and change the blunt T-bar from the green IL-4 macrophage into a clean curved arrow pointing toward the Schwann cells/Fibronectin.\n"
    "4. In Phase 1 (lower-left), change 'αvβ1 integrin (ITGAV/ITGB1)' to 'αv integrins (ITGAV/ITGB1)' and add the umlaut to 'Bands of Büngner'.\n"
    "Keep every other cell, axon, myelin layer, label, and spelling crisp and clean on a pure white background."
)

payload = {
    "model": "nano-banana-pro-edit",
    "prompt": prompt,
    "image": base64.b64encode(FIG_PATH.read_bytes()).decode("ascii"),
    "aspect_ratio": "16:9",
    "safe_mode": True,
}

req = urllib.request.Request(
    "https://api.venice.ai/api/v1/image/edit",
    data=json.dumps(payload).encode("utf-8"),
    headers={"Authorization": f"Bearer {API_KEY}", "Content-Type": "application/json"},
    method="POST",
)
t0 = time.time()
print("Editing fig2_cellular_mechanisms.png via Venice nano-banana-pro-edit...")
with urllib.request.urlopen(req, timeout=180) as resp:
    out_bytes = resp.read()
FIG_PATH.write_bytes(out_bytes)
print(f"Updated {FIG_PATH.name} ({len(out_bytes)/1024:.0f} KB) in {time.time()-t0:.1f}s")
