# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
import os
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")

"""测试 OrbitCell top_k=1324 全面板: 若接受则拿到完整基因级delta向量。"""
import json
import time
import urllib.error
import urllib.request

BASE = "https://api.orbitcell.cn"
KEY = open(r"orbitcell_key.txt",
           encoding="utf-8").read().strip()

JOBS = [
    ("IFNG_full", [{"type": "cytokine", "name": "IFN-gamma"}]),
    ("IL10_full", [{"type": "cytokine", "name": "IL-10"}]),
    ("IFNG_IL10_full", [{"type": "cytokine", "name": "IFN-gamma"},
                        {"type": "cytokine", "name": "IL-10"}]),
]

for name, actions in JOBS:
    payload = {"actions": actions, "hours": 24.0,
               "reference_mode": "paired_control", "time_steps": 1,
               "sampling_steps": 0, "top_k": 1324,
               "return_full_panel": False, "response_format": "json",
               "compact_wire": True, "preset_name": "pbmc"}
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
        n_up = len(res.get("top_upregulated", []))
        n_dn = len(res.get("top_downregulated", []))
        path = os.path.join(LOCAL_RUNTIME, f"orbitcell_crossval/{name}.json")
        json.dump(res, open(path, "w", encoding="utf-8"),
                  ensure_ascii=False, indent=1)
        print(f"{name}: HTTP {r.status} {time.time()-t0:.1f}s  "
              f"up={n_up} down={n_dn} -> {path}")
    except urllib.error.HTTPError as e:
        print(f"{name}: HTTP {e.code}  {e.read().decode('utf-8','replace')[:300]}")
