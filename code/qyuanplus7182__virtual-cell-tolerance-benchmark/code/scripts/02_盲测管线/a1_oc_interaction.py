# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
import os
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")

"""A1-OC 交互分析(数据已存盘, 纯分析): 交互项 = combo − (TGFB1 + partner)。"""
import json

import numpy as np
from scipy import stats

OC = os.path.join(LOCAL_RUNTIME, "orbitcell_crossval")

def vec(name):
    d = json.load(open(rf"{OC}\{name}_full.json", encoding="utf-8"))
    return {e["symbol"]: float(e["delta_mean"]) for e in d["top_upregulated"]}

V = {n: vec(n) for n in ["IFNG", "IL10", "TGFB1", "TGFB1_IL10",
                         "TGFB1_IFNG"]}

for combo, a, b in [("TGFB1_IL10", "TGFB1", "IL10"),
                    ("TGFB1_IFNG", "TGFB1", "IFNG")]:
    shared = sorted(set(V[combo]) & set(V[a]) & set(V[b]))
    inter = {g: V[combo][g] - V[a][g] - V[b][g] for g in shared}
    vals = np.array([inter[g] for g in shared])
    add = np.array([V[a][g] + V[b][g] for g in shared])
    com = np.array([V[combo][g] for g in shared])
    r = stats.spearmanr(com, add).statistic
    print(f"\n[{combo}] corr(combo, 加性预期)={r:+.3f}  n={len(shared)}  "
          f"|交互|均值={float(np.mean(np.abs(vals))):.3f}")
    top_pos = sorted(inter.items(), key=lambda kv: -kv[1])[:12]
    top_neg = sorted(inter.items(), key=lambda kv: kv[1])[:12]
    print("  超加性UP(top12): " + ", ".join(f"{g}(+{v:.2f})" for g, v in top_pos))
    print("  亚加性DN(top12): " + ", ".join(f"{g}({v:.2f})" for g, v in top_neg))
    json.dump(inter, open(rf"{OC}\interaction_{combo}.json", "w",
                          encoding="utf-8"), ensure_ascii=False, indent=1)

# 逐臂再看组合 vs IL10单药 的差(哪些基因被TGFB1拖累/增强)
print("\n== TGFB1_IL10 相对 IL10单药 的差异 top15 ==")
diff = {g: V["TGFB1_IL10"][g] - V["IL10"][g]
        for g in set(V["TGFB1_IL10"]) & set(V["IL10"])}
sd = sorted(diff.items(), key=lambda kv: -kv[1])
print("  增强UP: " + ", ".join(f"{g}(+{v:.2f})" for g, v in sd[:15]))
print("  拖累DN: " + ", ".join(f"{g}({v:.2f})" for g, v in sd[-15:]))
print("\n分析完成, 交互表已存盘")
