"""
Final tiny polish on fig2_cellular_mechanisms.png: change the remaining diagonal
blunt T-bar below 'IL-6' pointing toward the central amber macrophage into a clean
normal activation arrow (→).
"""
import base64, json, os, time, urllib.request
from pathlib import Path

FIG_PATH = Path(__file__).resolve().parent.parent / "paper_orchestra_bundle" / "figures" / "fig2_cellular_mechanisms.png"
payload = {
    "model": "nano-banana-pro-edit",
    "prompt": (
        "Make ONE single tiny edit in Phase 1 (upper center-left): below the text 'Day 5 TNF-α IL-1α IL-6', "
        "change the short diagonal line ending in a flat T-bar pointing down-right toward the amber macrophage "
        "into a standard pointed arrowhead (→) so it depicts activation rather than inhibition. "
        "Keep every single other pixel, text label, receptor, cell, and arrow in the entire image 100% identical."
    ),
    "image": base64.b64encode(FIG_PATH.read_bytes()).decode("ascii"),
    "aspect_ratio": "16:9",
    "safe_mode": True,
}
req = urllib.request.Request(
    "https://api.venice.ai/api/v1/image/edit",
    data=json.dumps(payload).encode("utf-8"),
    headers={"Authorization": f"Bearer {os.environ['VENICE_API_KEY']}", "Content-Type": "application/json"},
    method="POST",
)
t0 = time.time()
out = urllib.request.urlopen(req, timeout=180).read()
FIG_PATH.write_bytes(out)
print(f"Polished fig2 T-bar ({len(out)/1024:.0f} KB) in {time.time()-t0:.1f}s")
