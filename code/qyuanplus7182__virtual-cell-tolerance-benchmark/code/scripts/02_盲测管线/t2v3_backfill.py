# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
import os
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")

"""后台慢速批跑: 补齐盲筛剩余全部细胞因子(60s间隔, 429退避120s),
每成功一个立即写盘, 跑完输出最终排名。"""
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
                 "User-Agent": "t2v3bg/0.1"}, method="POST")
    try:
        with urllib.request.urlopen(req, timeout=60) as r:
            d = json.loads(r.read().decode("utf-8", "replace"))
        return {e["symbol"]: float(e["delta_mean"])
                for e in d["top_upregulated"]}
    except urllib.error.HTTPError as e:
        return {"_err": f"HTTP{e.code}"}
    except Exception as e:
        return {"_err": f"{type(e).__name__}"}


log(f"后台批跑开始: 剩余{len(todo)}个, 间隔60s")
done = 0
give_up = []
for i, name in enumerate(todo):
    v = predict(name)
    attempts = 1
    while "_err" in v and "429" in v["_err"] and attempts <= 4:
        log(f"  {name}: 429, 退避120s (第{attempts}次)")
        time.sleep(120)
        v = predict(name)
        attempts += 1
    if "_err" in v:
        give_up.append((name, v["_err"]))
        log(f"  {name}: 放弃 ({v['_err']})")
        time.sleep(60)
        continue
    sh = [g for g in v if g in tb]
    if len(sh) < 40:
        give_up.append((name, f"shared{len(sh)}"))
        log(f"  {name}: 共享基因不足({len(sh)})")
        continue
    p = np.array([v[g] for g in sh])
    t1 = np.array([tb[g] for g in sh])
    t2 = np.array([ts[g] for g in sh])
    screen[name] = {"corr_TOT_BPAR":
                    round(float(stats.spearmanr(p, t1).statistic), 3),
                    "corr_TOT_STA":
                    round(float(stats.spearmanr(p, t2).statistic), 3),
                    "n_shared": len(sh)}
    done += 1
    log(f"  {name}: BPAR={screen[name]['corr_TOT_BPAR']:+.3f} ✓ "
        f"({done}/{len(todo)})")
    json.dump(screen, open(rf"{OCX}\t2v3_blindscreen.json", "w",
                           encoding="utf-8"), ensure_ascii=False, indent=1)
    time.sleep(60)

log(f"批跑结束: 成功{done} 放弃{len(give_up)}")
if give_up:
    log("放弃清单: " + ", ".join(f"{n}({e})" for n, e in give_up))
rk = sorted(screen.items(), key=lambda kv: -kv[1]["corr_TOT_BPAR"])
log(f"最终排名(共{len(rk)}):")
for i, (n, s) in enumerate(rk[:20], 1):
    log(f"  #{i:3d} {n:14s} {s['corr_TOT_BPAR']:+8.3f}")
log("DONE")
