# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
import os
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")

"""后台v2: 先探活(每5分钟一 probe, 最多24次=2小时), 探活成功才开始批跑。"""
import csv
import json
import time
import urllib.error
import urllib.request

import numpy as np
from scipy import stats

OCX = os.path.join(LOCAL_RUNTIME, "orbitcell_crossval")
LOG = os.path.join(LOCAL_RUNTIME, "t2v3_backfill_log.txt")
BASE = "https://api.orbitcell.cn"
KEY = open(r"orbitcell_key.txt",
           encoding="utf-8").read().strip()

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


def log(msg):
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(line + "\n")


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
                 "User-Agent": "t2v3bg2/0.1"}, method="POST")
    try:
        with urllib.request.urlopen(req, timeout=60) as r:
            d = json.loads(r.read().decode("utf-8", "replace"))
        return {e["symbol"]: float(e["delta_mean"])
                for e in d["top_upregulated"]}
    except urllib.error.HTTPError as e:
        return {"_err": f"HTTP{e.code}"}
    except Exception as e:
        return {"_err": f"{type(e).__name__}"}


# ---- 探活门: 等限流窗口重置 ----
log(f"探活开始(剩余{len(todo)}项待跑): 每5分钟probe一次, 最多2小时")
probe = predict(todo[0])
waited = 0
while "_err" in probe and waited < 7200:
    log(f"  probe {todo[0]}: {probe['_err']}, 等300s")
    time.sleep(300)
    waited += 300
    probe = predict(todo[0])
if "_err" in probe:
    log(f"探活2小时仍失败, 放弃本轮: {probe['_err']}")
    raise SystemExit(0)
log("探活成功! 窗口已重置, 开始批跑(间隔60s)")
time.sleep(30)

# 处理探活成功的那一个
name = todo[0]
sh = [g for g in probe if g in tb]
if len(sh) >= 40:
    p = np.array([probe[g] for g in sh])
    screen[name] = {"corr_TOT_BPAR":
                    round(float(stats.spearmanr(
                        p, np.array([tb[g] for g in sh])).statistic), 3),
                    "corr_TOT_STA":
                    round(float(stats.spearmanr(
                        p, np.array([ts[g] for g in sh])).statistic), 3),
                    "n_shared": len(sh)}
    log(f"  {name}: BPAR={screen[name]['corr_TOT_BPAR']:+.3f} ✓")

done = 1
give_up = []
for i, name in enumerate(todo[1:]):
    v = predict(name)
    attempts = 1
    while "_err" in v and attempts <= 3:
        log(f"  {name}: {v['_err']}, 退避300s (第{attempts}次)")
        time.sleep(300)
        v = predict(name)
        attempts += 1
    if "_err" in v:
        give_up.append((name, v["_err"]))
        log(f"  {name}: 放弃")
        continue
    sh = [g for g in v if g in tb]
    if len(sh) < 40:
        give_up.append((name, f"shared{len(sh)}"))
        continue
    p = np.array([v[g] for g in sh])
    screen[name] = {"corr_TOT_BPAR":
                    round(float(stats.spearmanr(
                        p, np.array([tb[g] for g in sh])).statistic), 3),
                    "corr_TOT_STA":
                    round(float(stats.spearmanr(
                        p, np.array([ts[g] for g in sh])).statistic), 3),
                    "n_shared": len(sh)}
    done += 1
    log(f"  {name}: BPAR={screen[name]['corr_TOT_BPAR']:+.3f} ✓ ({done}/{len(todo)})")
    json.dump(screen, open(rf"{OCX}\t2v3_blindscreen.json", "w",
                           encoding="utf-8"), ensure_ascii=False, indent=1)
    time.sleep(60)

log(f"批跑结束: 累计成功{done} 放弃{len(give_up)}")
rk = sorted(screen.items(), key=lambda kv: -kv[1]["corr_TOT_BPAR"])
log(f"最终排名(共{len(rk)}), 前10:")
for i, (n, s) in enumerate(rk[:10], 1):
    log(f"  #{i:3d} {n:14s} {s['corr_TOT_BPAR']:+8.3f}")
log("DONE")
