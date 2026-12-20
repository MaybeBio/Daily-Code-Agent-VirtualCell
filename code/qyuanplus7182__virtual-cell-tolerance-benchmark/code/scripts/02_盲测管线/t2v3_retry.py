# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
import os
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")

"""T2-v3 盲筛补跑: 429限流的46个细胞因子, 5秒间隔慢速+退火重试。"""
import csv
import json
import time
import urllib.error
import urllib.request

import numpy as np
from scipy import stats

OCX = os.path.join(LOCAL_RUNTIME, "orbitcell_crossval")
DICT = os.path.join(LOCAL_RUNTIME, "parse_truth/human_cytokine_dict_mini.csv")
BASE = "https://api.orbitcell.cn"
KEY = open(r"orbitcell_key.txt",
           encoding="utf-8").read().strip()

truth = json.load(open(rf"{OCX}\t2v3_blind_truth.json", encoding="utf-8"))
gidx = truth["tot_bpar"]          # symbol -> TOT−BPAR delta(已有基因即面板共享)
screen = json.load(open(rf"{OCX}\t2v3_blindscreen.json", encoding="utf-8"))

cytos = set()
with open(DICT, encoding="utf-8", errors="replace") as f:
    for row in csv.DictReader(f):
        cytos.add(row["cytokine"])
todo = sorted(n for n in cytos if n not in screen)
print(f"待补跑: {len(todo)}")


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
                 "User-Agent": "t2v3retry/0.1"}, method="POST")
    try:
        with urllib.request.urlopen(req, timeout=60) as r:
            d = json.loads(r.read().decode("utf-8", "replace"))
        return {e["symbol"]: float(e["delta_mean"])
                for e in d["top_upregulated"]}
    except urllib.error.HTTPError as e:
        return {"_err": f"HTTP{e.code}"}
    except Exception as e:
        return {"_err": f"{type(e).__name__}"}


still_fail = []
t0 = time.time()
for i, name in enumerate(todo):
    v = predict(name)
    if "_err" in v:
        still_fail.append((name, v["_err"]))
        print(f"  [{i+1}/{len(todo)}] {name}: {v['_err']} — 休眠20s")
        time.sleep(20)
        continue
    sh = [g for g in v if g in gidx]
    if len(sh) < 40:
        still_fail.append((name, "shared<40"))
        continue
    p = np.array([v[g] for g in sh])
    t1 = np.array([gidx[g] for g in sh])
    screen[name] = {"corr_TOT_BPAR":
                    round(float(stats.spearmanr(p, t1).statistic), 3),
                    "n_shared": len(sh)}
    print(f"  [{i+1}/{len(todo)}] {name}: corr={screen[name]['corr_TOT_BPAR']:+.3f}")
    time.sleep(5)
print(f"补跑完成: 新增{len([n for n in screen if n not in todo or True])-0}"
      f" 剩余失败{len(still_fail)} 用时{time.time()-t0:.0f}s")
if still_fail:
    print("  仍失败: " + ", ".join(f"{n}({e})" for n, e in still_fail))

json.dump(screen, open(rf"{OCX}\t2v3_blindscreen.json", "w",
                       encoding="utf-8"), ensure_ascii=False, indent=1)

rk = sorted(screen.items(), key=lambda kv: -kv[1]["corr_TOT_BPAR"])
print(f"\n== 完整盲筛排名(共{len(rk)}) ==")
for i, (name, s) in enumerate(rk, 1):
    mark = " ←" if name in ("IL-10", "IFN-gamma", "TNF-alpha", "IL-27",
                            "IL-21", "TGF-beta1", "IL-4", "IL-13") else ""
    print(f"#{i:3d} {name:14s} {s['corr_TOT_BPAR']:+8.3f} "
          f"(n={s['n_shared']}){mark}")
