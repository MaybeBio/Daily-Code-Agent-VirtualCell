"""
Final Round-2 peer-review schematic edits on Figures 1, 2, and 6 via Venice
`nano-banana-pro-edit` (3 parallel calls, $0.18 each = $0.54 total).
"""

from __future__ import annotations

import base64
import json
import os
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

FIG_DIR = Path(__file__).resolve().parent.parent / "paper_orchestra_bundle" / "figures"
API_KEY = os.environ["VENICE_API_KEY"]

EDITS = [
    (
        "fig1_methodology_workflow.png",
        (
            "Make four clean scientific text edits to this 3-panel workflow diagram while keeping the exact vector style, white background, and layout:\n"
            "1. In Panel B header, replace '(900 Cells)' with '(900 Virtual Draws)' and inside the central CellGemma box replace 'M=10 repeats' with 'M=10 Monte Carlo draws'.\n"
            "2. In Panel C header, replace 'Five-Axis Scoring & Two-Stage Design' with 'Multi-Axis Scoring & Hypothesis Design'.\n"
            "3. In Panel C inside the small Pareto schematic box, replace the smooth falling curve with discrete scattered data dots (coral, teal, blue) and label the box 'Conceptual Trade-Off Hypothesis'.\n"
            "4. In Panel C below the sequential conduit icon, change 'Stage 1 (Day 0-16) / Stage 2 (Week 4-20)' to 'Stage 1 (Days 1-16) / Stage 2 (Weeks 3-20)' and label the conduit 'Proposed Sequential Conduit (Hypothesis)'.\n"
            "Keep all other text, arrows, cells, and crisp typography completely identical."
        ),
    ),
    (
        "fig2_cellular_mechanisms.png",
        (
            "Make three exact scientific corrections to this cellular mechanism diagram while keeping the exact art style, colors, nanofibers, Schwann cells, and myelin sheath completely identical:\n"
            "1. In Phase 1 (upper center-left), completely REMOVE the black arrow pointing from 'Day 5 TNF-α IL-1α IL-6' toward the green 'IL-4 M2 pro-repair Macrophage' cluster, and remove any arrow connecting the green IL-4 cluster to the amber macrophage. Instead, label the green cluster 'IL-4 (Separate Comparator, Non-M1 / Proliferative)' with a subtle dashed divider separating it from the Day 5 amber M1-like macrophages.\n"
            "2. In Phase 1 (lower-left), replace the label 'αv integrins (ITGAV/ITGB1)' with 'αv-containing integrins'.\n"
            "3. In Phase 2 (top-right blue Schwann cell), remove the arrow going from 'SREBP lipid synthesis' downward into the 'EGR2/NAB2/SOX10' box, and instead draw a clean separate arrow from 'SREBP lipid synthesis' curving directly to the right toward the blue 'Myelin Sheath' lipid layers.\n"
            "Keep every other label, cell, receptor (GFRα1/RET, TrkB, TrkC, NRG1 / ERBB2/3), and spelling crisp and identical on a pure white background."
        ),
    ),
    (
        "fig6_sequential_conduit_design.png",
        (
            "Make four exact scientific updates to this biomedical schematic while keeping the exact conduit artwork, nanofibers, microtubes, cells, myelin, and clean vector style identical:\n"
            "1. In the top-left Stage 1 release label, replace 'NT-3 or Fasudil / LM22B-10' with 'NT-3 (ECM Tunneling)'.\n"
            "2. In the top-right Stage 2 release label, replace 'GDNF / BDNF or Miconazole / Clemastine / Tideglusib' with 'BDNF / GDNF or Exploratory Leads (Clemastine / LM22A-4 / Forskolin / Miconazole)'.\n"
            "3. On the bottom timeline bar, harmonize the two stage labels to 'STAGE 1 (Days 1-16)' (left) and 'STAGE 2 (Weeks 3-20)' (right), and change the sub-labels to 'Stage 1: Fast-Release Migration & ECM Tunneling' and 'Stage 2: Delayed Lipid-Microtube Myelination'.\n"
            "4. In the bottom-right callout box, REMOVE the checkmark circle icon and replace the entire box text with 'Prospective Hypothesis for In Vivo Testing: Can Staged Release Decouple Bridging & Remyelination?'.\n"
            "Keep all conduit anatomy, cells, axons, myelin, colors, and clean white background identical."
        ),
    ),
]


def run_edit(fname: str, prompt: str) -> str:
    fpath = FIG_DIR / fname
    payload = {
        "model": "nano-banana-pro-edit",
        "prompt": prompt,
        "image": base64.b64encode(fpath.read_bytes()).decode("ascii"),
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
    out = urllib.request.urlopen(req, timeout=180).read()
    fpath.write_bytes(out)
    msg = f"Updated {fname} ({len(out)/1024:.0f} KB) in {time.time()-t0:.1f}s"
    print(msg)
    return msg


def main():
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(lambda x: run_edit(*x), EDITS))
    print("All 3 schematic v3 edits complete!")


if __name__ == "__main__":
    main()
