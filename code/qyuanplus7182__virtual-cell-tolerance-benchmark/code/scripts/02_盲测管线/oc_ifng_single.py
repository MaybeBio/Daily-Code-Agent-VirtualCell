# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")

"""判别实验: OrbitCell IFNG 单药(pbmc预设) — 看它单药下抬不抬ISG。"""
import json
import os
import time
import urllib.error
import urllib.request

BASE = "https://api.orbitcell.cn"
KEY = open(r"orbitcell_key.txt",
           encoding="utf-8").read().strip()
OUT = os.path.join(LOCAL_RUNTIME, "orbitcell_crossval")

payload = {
    "actions": [{"type": "cytokine", "name": "IFN-gamma"}],
    "hours": 24.0,
    "reference_mode": "paired_control",
    "time_steps": 1,
    "sampling_steps": 0,
    "top_k": 50,
    "return_full_panel": False,
    "response_format": "json",
    "compact_wire": True,
    "preset_name": "pbmc",
}
req = urllib.request.Request(
    BASE + "/v1/perturbation/predict",
    data=json.dumps(payload).encode("utf-8"),
    headers={"Content-Type": "application/json",
             "Authorization": "Bearer " + KEY,
             "User-Agent": "crossval/0.1"},
    method="POST")
t0 = time.time()
try:
    with urllib.request.urlopen(req, timeout=420) as r:
        res = json.loads(r.read().decode("utf-8", "replace"))
    print(f"HTTP {r.status}, {time.time()-t0:.1f}s")
except urllib.error.HTTPError as e:
    print("HTTP", e.code, e.read().decode("utf-8", "replace")[:400])
    raise SystemExit(1)

path = os.path.join(OUT, "IFNG_single_pbmc.json")
json.dump(res, open(path, "w", encoding="utf-8"),
          ensure_ascii=False, indent=1)
print("saved:", path)

s = res["summary"]
print(f"delta_l2={s['delta_l2']} max_up={s['delta_max_up']} "
      f"max_down={s['delta_max_down']} viability={s['viability_mean']}")
print("\nTOP UP 30:")
for g in res["top_upregulated"][:30]:
    print(f"  #{res['top_upregulated'].index(g)+1:2d} {g['symbol']:10s} "
          f"basal={g['basal_mean']:.3f} -> {g['pred_mean']:.3f} "
          f"(d={g['delta_mean']:+.3f})")
print("\nTOP DOWN 30:")
for i, g in enumerate(res["top_downregulated"][:30], 1):
    print(f"  #{i:2d} {g['symbol']:10s} "
          f"basal={g['basal_mean']:.3f} -> {g['pred_mean']:.3f} "
          f"(d={g['delta_mean']:+.3f})")
