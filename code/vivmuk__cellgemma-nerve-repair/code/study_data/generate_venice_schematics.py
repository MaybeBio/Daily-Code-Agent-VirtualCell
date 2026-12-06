"""
Generate 3 publication-grade scientific cellular mechanism & methodology figures
via the Venice API (nano-banana-pro, 2K resolution, 16:9 aspect ratio).
"""

from __future__ import annotations

import base64
import json
import os
import time
import urllib.request
from pathlib import Path

OUT_DIR = Path(__file__).resolve().parent.parent / "paper_orchestra_bundle" / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)

API_KEY = os.environ["VENICE_API_KEY"]

FIGURES = [
    {
        "filename": "fig1_methodology_workflow.png",
        "prompt": (
            "A clean, modern Nature Biotechnology publication-grade scientific workflow diagram on a pure white background, "
            "crisp vector-style biomedical illustration with flat pastel fills, fine navy ink outlines, and clean sans-serif labels. "
            "Three horizontal panels arranged left to right connected by clean directional arrows. "
            "LEFT PANEL titled 'A. 2011 Wet-Lab Nerve Conduit Paradigm': illustrates a translucent nerve guidance conduit bridging a 15 mm peripheral nerve gap "
            "containing aligned electrospun PAN-MA nanofibers coated with fibronectin, lipid microtubes releasing NT-3, migrating bipolar Schwann cells, "
            "and a small summary callout 'Day 16: 2x Migration' vs 'Week 20: Conduction Plateau (19.9 m/s)'. "
            "CENTER PANEL titled 'B. 2026 CellGemma Virtual Screening Pipeline (900 Cells)': shows primary human Schwann cell and macrophage icons feeding into a central neural network block labeled 'CellGemma E4B (Unconditioned, M=10 repeats)' "
            "receiving four neatly stacked input branches: 'Arm 1: CRISPRa Neurotrophins & Pairs (33)', 'Arm 2: CRISPRi Receptors & Integrins (17)', "
            "'Arm 3: Cytokine M1/M2 Calibration (14)', and 'Arm 4: SMILES Small-Molecule Screen (26)'. "
            "RIGHT PANEL titled 'C. Five-Axis Scoring & Two-Stage Design': shows a crisp schematic of a 2D Pareto trade-off chart labeled 'Migration vs. Myelination' "
            "with five color-coded pill badges 'Intrinsic Motility', 'Collective Guidance', 'Repair Program', 'Myelination', 'Macrophage M1/M2', "
            "leading to a bioengineered 'Sequential Two-Stage Conduit' icon. "
            "Clean scientific aesthetic, generous whitespace, high legibility, exact spelling, no cluttered text, no 3D glossy effects, no watermarks."
        ),
    },
    {
        "filename": "fig2_cellular_mechanisms.png",
        "prompt": (
            "A high-resolution Nature Reviews Neuroscience / Biomaterials style cellular and molecular mechanism illustration on a pure white background, "
            "split horizontally into two clear biological phases of peripheral nerve regeneration inside an aligned nanofiber nerve conduit. "
            "LEFT HALF titled 'Phase 1: Early Migration & ECM Tunneling (Days 1-16)': depicts parallel aligned polymer nanofibers at the bottom coated with golden fibronectin (FN) fibrils. "
            "Elongated spindle-shaped teal Schwann cells migrate collectively in aligned cords (labeled 'Bands of Bungner') linked cell-to-cell by N-cadherin (CDH2) and EphB2 junctions, "
            "anchoring to fibronectin via alpha-v-beta-1 integrin (ITGAV/ITGB1) focal adhesions signaling to FAK (PTK2) and actin/microtubules (STMN1, MAP1B). "
            "Above the Schwann cells, purple NT-3 ligands bind TrkC receptors triggering secreted Periostin (POSTN), MMP2, MMP9, and LOX remodeling the extracellular matrix. "
            "Nearby rounded amber macrophages respond to Day 5 TNF-alpha, IL-1alpha, IL-6 (clearing myelin debris and suppressing Schwann ERBB3) alongside green IL-4 M2 pro-repair macrophages. "
            "RIGHT HALF titled 'Phase 2: Radial Sorting & Functional Myelination (Weeks 3-20)': shows an axonal fiber being tightly wrapped in concentric spiral layers of compact blue-indigo myelin sheath by a mature Schwann cell. "
            "Intracellular signaling arrows highlight GDNF activating GPR56 (ADGRG1), BDNF activating TrkB (NTRK2), ERBB2/3 downregulation triggering SREBP lipid synthesis, and master transcription factors EGR2/NAB2/SOX10 driving MPZ, MBP, PMP22, and PLP1 myelin proteins. "
            "A subtle central divider arrow labeled 'Migration-Myelination Trade-Off' connects Phase 1 to Phase 2. "
            "Crisp scientific vector illustration, anatomically accurate Schwann cells, macrophages, axons, myelin spirals, and lipid bilayer receptors, clean sans-serif labels with exact spelling, pure white background, no clutter."
        ),
    },
    {
        "filename": "fig6_sequential_conduit_design.png",
        "prompt": (
            "A publication-grade Biomaterials / Science Translational Medicine biomedical engineering schematic on a pure white background showing a cross-section of a "
            "next-generation 'Two-Stage Sequential Nerve Guidance Conduit' bridging a 15 mm peripheral nerve gap between a proximal nerve stump (left) and distal nerve stump (right). "
            "Inside the translucent cylindrical polymer conduit runs a central thin film of aligned PAN-MA nanofibers coated with fibronectin fibrils, surrounded by embedded hollow lipid microtubes. "
            "Two clearly illustrated temporal release zones are shown along a bottom timeline bar: "
            "STAGE 1 (Days 1-14, coral-orange glow, labeled 'Stage 1: Fast-Release Migration & Collective Sorting'): rapid release from nanofiber surface coating of 'NT-3 or Fasudil / LM22B-10' plus 'CDH2 / FN Contact Guidance', "
            "showing chains of elongated teal Schwann cells rapidly migrating across the fibrin bridge ahead of sprouting golden regenerating axons with MMP2/POSTN ECM remodeling. "
            "STAGE 2 (Weeks 2-20, deep blue-teal glow, labeled 'Stage 2: Sustained Lipid-Microtube Myelination'): delayed controlled release from hollow lipid microtubes of 'GDNF / BDNF or Miconazole / Clemastine / Tideglusib', "
            "showing Schwann cells transitioning from migration to tightly wrapping thick concentric myelin sheaths around large-diameter axons reaching the distal stump, "
            "with a clean bottom-right outcome callout 'Breaks Single-Cue NT-3 Plateau: Accelerated Bridging + Restored Conduction Velocity'. "
            "Clean scientific vector medical illustration, crisp anatomy, accurate spelling, refined teal, navy, coral, and gold palette, pure white background, no clutter."
        ),
    },
]


def generate_image(spec: dict) -> None:
    payload = {
        "model": "nano-banana-pro",
        "prompt": spec["prompt"],
        "aspect_ratio": "16:9",
        "resolution": "2K",
        "format": "png",
        "return_binary": False,
        "hide_watermark": True,
        "safe_mode": True,
    }
    req = urllib.request.Request(
        "https://api.venice.ai/api/v1/image/generate",
        data=json.dumps(payload).encode("utf-8"),
        headers={
            "Authorization": f"Bearer {API_KEY}",
            "Content-Type": "application/json",
        },
        method="POST",
    )
    t0 = time.time()
    print(f"Generating {spec['filename']} via Venice nano-banana-pro (2K 16:9)...")
    with urllib.request.urlopen(req, timeout=180) as resp:
        data = json.loads(resp.read().decode("utf-8"))
    img_b64 = data["images"][0]
    out_path = OUT_DIR / spec["filename"]
    out_path.write_bytes(base64.b64decode(img_b64))
    print(f"  Saved {out_path} ({out_path.stat().st_size / 1024:.0f} KB) in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    for spec in FIGURES:
        generate_image(spec)
    print("All Venice scientific schematics generated!")
