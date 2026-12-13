# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
import os
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")

"""精简补跑: 只跑IL-10/IFN-gamma/TGF-beta1三个判据项。"""
import json
import time
import urllib.error
import urllib.request

import numpy as np
from scipy import stats

OCX = os.path.join(LOCAL_RUNTIME, "orbitcell_crossval")
BASE = "https://api.orbitcell.cn"
KEY = open(r"orbitcell_key.txt",
           encoding="utf-8").read().strip()

truth = json.load(open(rf"{OCX}\t2v3_blind_truth.json", encoding="utf-8"))
tb = truth["tot_bpar_full"]
ts = truth["tot_sta_full"]
screen = json.load(open(rf"{OCX}\t2v3_blindscreen.json", encoding="utf-8"))


def predict(name):
    payload = {"actions": [{"type": "cytokine", "name": name}],
               "hours": 24.0, "reference_mode": "paired_control",
               "time_steps": 1, "sampling_steps": 0, "top_k": 1324,
               "return_full_panel": False, "response_format": "json",
               "compact_wire": True, "preset_name": "pbmc"}
    req = urllib.request.Request(
        BASE + "/v1/perturbation/predict",
        data=json.dumps(payload).encode("utf-8"),
        headers={"Content-Type": "application/json",
                 "Authorization": "Bearer " + KEY,
                 "User-Agent": "t2v3lean/0.1"}, method="POST")
    try:
        with urllib.request.urlopen(req, timeout=60) as r:
            d = json.loads(r.read().decode("utf-8", "replace"))
        return {e["symbol"]: float(e["delta_mean"])
                for e in d["top_upregulated"]}
    except urllib.error.HTTPError as e:
        return {"_err": f"HTTP{e.code}"}
    except Exception as e:
        return {"_err": f"{type(e).__name__}"}


for name in ["IL-10", "IFN-gamma", "TGF-beta1"]:
    v = predict(name)
    if "_err" in v:
        print(f"{name}: {v['_err']}, 等45s重试一次")
        time.sleep(45)
        v = predict(name)
    if "_err" in v:
        print(f"{name}: 仍失败, 跳过")
        continue
    sh = [g for g in v if g in tb]
    p = np.array([v[g] for g in sh])
    t1 = np.array([tb[g] for g in sh])
    t2 = np.array([ts[g] for g in sh])
    screen[name] = {"corr_TOT_BPAR":
                    round(float(stats.spearmanr(p, t1).statistic), 3),
                    "corr_TOT_STA":
                    round(float(stats.spearmanr(p, t2).statistic), 3),
                    "n_shared": len(sh)}
    print(f"{name}: 推力vs盲测耐受方向 BPAR={screen[name]['corr_TOT_BPAR']:+.3f} "
          f"STA={screen[name]['corr_TOT_STA']:+.3f} (n={len(sh)})")
    time.sleep(8)

json.dump(screen, open(rf"{OCX}\t2v3_blindscreen.json", "w",
                       encoding="utf-8"), ensure_ascii=False, indent=1)
rk = sorted(screen.items(), key=lambda kv: -kv[1]["corr_TOT_BPAR"])
print(f"\n== 当前完整排名(共{len(rk)}) ==")
for i, (n, s) in enumerate(rk, 1):
    mark = " ←" if n in ("IL-10", "IFN-gamma", "TNF-alpha", "IL-27",
                         "IL-21", "TGF-beta1") else ""
    print(f"#{i:3d} {n:14s} {s['corr_TOT_BPAR']:+8.3f}{mark}")
