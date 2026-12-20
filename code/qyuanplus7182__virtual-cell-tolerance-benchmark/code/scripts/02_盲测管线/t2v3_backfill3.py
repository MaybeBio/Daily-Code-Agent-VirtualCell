# -*- coding: utf-8 -*-


"""后台批跑v3: 双key轮换补齐剩余细胞因子(60s间隔)。"""
# --- portable path configuration (2026-12-12) ---
import os
import os
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")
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
import os
KEYS = [k.strip() for k in os.environ.get("ORBITCELL_KEYS", "").split(",") if k.strip()]
if not KEYS:
    raise SystemExit("set ORBITCELL_KEYS=k1,k2 (never commit real keys)")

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
                 "User-Agent": "t2v3bg3/0.1"}, method="POST")
    try:
        with urllib.request.urlopen(req, timeout=60) as r:
            d = json.loads(r.read().decode("utf-8", "replace"))
        return {e["symbol"]: float(e["delta_mean"])
                for e in d["top_upregulated"]}
    except urllib.error.HTTPError as e:
        return {"_err": f"HTTP{e.code}"}
    except Exception as e:
        return {"_err": f"{type(e).__name__}"}


log(f"后台v3(双key轮换)开始: 剩余{len(todo)}个")
done = 0
give_up = []
ki = 0
for i, name in enumerate(todo):
    got = False
    for att in range(2):
        v = predict(name, KEYS[ki])
        if "_err" in v and "429" in v["_err"]:
            log(f"  {name}: key{ki+1} 429, 换key+等90s (第{att+1}次)")
            ki = (ki + 1) % len(KEYS)
            time.sleep(90)
            continue
        if "_err" in v:
            log(f"  {name}: {v['_err']}")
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
        log(f"  {name}: BPAR={screen[name]['corr_TOT_BPAR']:+.3f} ✓ "
            f"({done}/{len(todo)})")
        json.dump(screen, open(rf"{OCX}\t2v3_blindscreen.json", "w",
                               encoding="utf-8"), ensure_ascii=False,
                  indent=1)
        break
    if not got:
        give_up.append((name, " Exhausted"))
    time.sleep(60)

log(f"批跑结束: Success{done} Abandoned{len(give_up)}")
rk = sorted(screen.items(), key=lambda kv: -kv[1]["corr_TOT_BPAR"])
log(f"Final screen (total {len(rk)}), top10:")
for i, (n, s) in enumerate(rk[:10], 1):
    log(f"  #{i:3d} {n:14s} {s['corr_TOT_BPAR']:+8.3f}")
log("DONE")
