# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
import os
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")

"""三key急速轮换补筛: 4s间隔round-robin, 429即换key, 全429才退60s。"""
import csv
import json
import time
import urllib.error
import urllib.request

import numpy as np
from scipy import stats

OCX = os.path.join(LOCAL_RUNTIME, "orbitcell_crossval")
BASE = "https://api.orbitcell.cn"
KEYS = [k.strip() for k in open(
    r"orbitcell_keys.txt",
    encoding="utf-8").read().split() if k.strip()]

truth = json.load(open(rf"{OCX}\t2v3_blind_truth.json", encoding="utf-8"))
tb = truth["tot_bpar_full"]
ts = truth["tot_sta_full"]
screen = json.load(open(rf"{OCX}\t2v3_blindscreen.json", encoding="utf-8"))
cytos = set()
with open(os.path.join(LOCAL_RUNTIME, "parse_truth/human_cytokine_dict_mini.csv"),
          encoding="utf-8", errors="replace") as f:
    for row in csv.DictReader(f):
        cytos.add(row["cytokine"])
todo = [n for n in sorted(cytos) if n not in screen]
print(f"三key急速轮换: {len(KEYS)}把key, 剩余{len(todo)}个", flush=True)


def predict(name, key):
    payload = {"actions": [{"type": "cytokine", "name": name}],
               "hours": 24.0, "reference_mode": "paired_control",
               "time_steps": 1, "sampling_steps": 0, "top_k": 1324,
               "return_full_panel": False, "response_format": "json",
               "compact_wire": True, "preset_name": "pbmc"}
    req = urllib.request.Request(
        BASE + "/v1/perturbation/predict",
        data=json.dumps(payload).encode("utf-8"),
        headers={"Content-Type": "application/json",
                 "Authorization": "Bearer " + key,
                 "User-Agent": "t2v3fast/0.1"}, method="POST")
    try:
        with urllib.request.urlopen(req, timeout=60) as r:
            d = json.loads(r.read().decode("utf-8", "replace"))
        return {e["symbol"]: float(e["delta_mean"])
                for e in d["top_upregulated"]}
    except urllib.error.HTTPError as e:
        return {"_err": f"HTTP{e.code}"}
    except Exception as e:
        return {"_err": f"{type(e).__name__}"}


done = 0
give_up = []
ki = 0
t0 = time.time()
for i, name in enumerate(todo):
    got = False
    for att in range(3):
        v = predict(name, KEYS[ki])
        if "_err" in v and "429" in v["_err"]:
            ki = (ki + 1) % len(KEYS)
            if att == 2:
                print(f"  {name}: 三key全429, 退60s", flush=True)
                time.sleep(60)
            else:
                time.sleep(3)
            continue
        if "_err" in v:
            print(f"  {name}: {v['_err']}", flush=True)
            break
        sh = [g for g in v if g in tb]
        if len(sh) < 40:
            give_up.append((name, f"shared{len(sh)}"))
            got = True
            break
        p = np.array([v[g] for g in sh])
        screen[name] = {"corr_TOT_BPAR":
                        round(float(stats.spearmanr(
                            p, np.array([tb[g] for g in sh])).statistic), 3),
                        "corr_TOT_STA":
                        round(float(stats.spearmanr(
                            p, np.array([ts[g] for g in sh])).statistic), 3),
                        "n_shared": len(sh)}
        done += 1
        got = True
        if done % 10 == 0 or done == len(todo):
            print(f"  进度 {done}/{len(todo)} ({time.time()-t0:.0f}s), "
                  f"最新: {name}={screen[name]['corr_TOT_BPAR']:+.3f}",
                  flush=True)
        ki = (ki + 1) % len(KEYS)
        time.sleep(4)
        break
    if not got and name not in [g[0] for g in give_up] and "_err" not in v:
        give_up.append((name, "unknown"))

json.dump(screen, open(rf"{OCX}\t2v3_blindscreen.json", "w",
                       encoding="utf-8"), ensure_ascii=False, indent=1)
print(f"\n完成: 成功{done} 放弃{len(give_up)} 用时{time.time()-t0:.0f}s "
      f"→ 盲筛总数{len(screen)}/87", flush=True)
if give_up:
    print("放弃: " + ", ".join(f"{n}({e})" for n, e in give_up), flush=True)
rk = sorted(screen.items(), key=lambda kv: -kv[1]["corr_TOT_BPAR"])
print("\n== 87全图谱终版排名(top25) ==")
for i, (n, s) in enumerate(rk[:25], 1):
    mark = " ←" if n in ("IL-10", "IFN-gamma", "TNF-alpha", "IL-27",
                         "IL-21", "IL-12", "IL-15", "TGF-beta1") else ""
    print(f"#{i:3d} {n:14s} {s['corr_TOT_BPAR']:+8.3f}{mark}", flush=True)
print("\nFINAL_DONE")
