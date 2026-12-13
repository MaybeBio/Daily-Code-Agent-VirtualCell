# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
import os
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")

"""A1(OC版): TGFB1参与的组合 forward 验证 + 非加性(交互)分析。
条件: TGFB1单药 / TGFB1+IL10 / TGFB1+IFNG(新跑3条, 各~2秒)
已有: IL10_full / IFNG_full。
分析: ①每条件的耐受三臂分数(清扫↑臂/B调节臂/警报↓臂)
      ②组合 vs 单药加性预期 → 逐基因交互项(combo − a − b)。
"""
import json
import time
import urllib.error
import urllib.request

BASE = "https://api.orbitcell.cn"
KEY = open(r"orbitcell_key.txt",
           encoding="utf-8").read().strip()
OC = os.path.join(LOCAL_RUNTIME, "orbitcell_crossval")

NEW = [("TGFB1", [{"type": "cytokine", "name": "TGF-beta1"}]),
       ("TGFB1_IL10", [{"type": "cytokine", "name": "TGF-beta1"},
                       {"type": "cytokine", "name": "IL-10"}]),
       ("TGFB1_IFNG", [{"type": "cytokine", "name": "TGF-beta1"},
                       {"type": "cytokine", "name": "IFN-gamma"}])]

for name, actions in NEW:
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
                 "User-Agent": "a1/0.1"}, method="POST")
    t0 = time.time()
    try:
        with urllib.request.urlopen(req, timeout=420) as r:
            res = json.loads(r.read().decode("utf-8", "replace"))
        json.dump(res, open(rf"{OC}\{name}_full.json", "w",
                            encoding="utf-8"), ensure_ascii=False, indent=1)
        print(f"{name}: {time.time()-t0:.1f}s saved")
    except urllib.error.HTTPError as e:
        print(f"{name}: HTTP {e.code} {e.read().decode('utf-8','replace')[:200]}")

def vec(name):
    d = json.load(open(rf"{OC}\{name}_full.json", encoding="utf-8"))
    return {e["symbol"]: float(e["delta_mean"]) for e in d["top_upregulated"]}

V = {n: vec(n) for n in ["IFNG", "IL10", "TGFB1", "TGFB1_IL10",
                         "TGFB1_IFNG"]}
UP_ARM = ["F13A1", "CD163", "MERTK", "MARCO", "HMOX1", "IL1R2",
          "MS4A1", "BANK1", "IL2RA", "FOXP3"]
ALARM = ["CXCL9", "CXCL10", "CXCL11", "GBP1", "IFIT3", "RSAD2", "ISG15",
         "IDO1", "TNFSF10"]
print("\n== 耐受三臂分数 (每臂=基因delta均值) ==")
print(f"{'条件':14s} {'清扫臂':>8s} {'B调节臂':>8s} {'警报臂(越负越好)':>16s}")
for n in V:
    sc = [V[n].get(g) for g in UP_ARM if g in V[n]]
    breg = [V[n].get(g) for g in ["MS4A1", "BANK1", "IL2RA", "FOXP3"]
            if g in V[n]]
    al = [V[n].get(g) for g in ALARM if g in V[n]]
    print(f"{n:14s} {sum(sc)/len(sc):+8.3f} {sum(breg)/len(breg):+8.3f} "
          f"{sum(al)/len(al):+16.3f}")

print("\n== 非加性分析: 交互项 = combo − (TGFB1 + partner) ==")
from scipy import stats
for combo, a, b in [("TGFB1_IL10", "TGFB1", "IL10"),
                    ("TGFB1_IFNG", "TGFB1", "IFNG")]:
    shared = sorted(set(V[combo]) & set(V[a]) & set(V[b]))
    inter = {g: V[combo][g] - V[a][g] - V[b][g] for g in shared}
    vals = np.array([inter[g] for g in shared])
    add = np.array([V[a][g] + V[b][g] for g in shared])
    com = np.array([V[combo][g] for g in shared])
    r = stats.spearmanr(com, add).statistic
    print(f"\n[{combo}] corr(combo,加性预期)={r:+.3f}  "
          f"n={len(shared)}  |交互|均值={float(np.mean(np.abs(vals))):.3f}")
    top_pos = sorted(inter.items(), key=lambda kv: -kv[1])[:12]
    top_neg = sorted(inter.items(), key=lambda kv: kv[1])[:12]
    print("  超加性UP: " + ", ".join(f"{g}(+{v:.2f})" for g, v in top_pos))
    print("  亚加性DN: " + ", ".join(f"{g}({v:.2f})" for g, v in top_neg))
    json.dump(inter, open(rf"{OC}\interaction_{combo}.json", "w",
                          encoding="utf-8"), ensure_ascii=False, indent=1)
import numpy as np
print("\nA1-OC 完成")
