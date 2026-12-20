# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
import os
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")

"""T2-v3 成绩单: 逆推引擎排名(基于GSE217762靶) vs 盲筛相关性排名(基于
GSE224445)的一致性 —— 逆推引擎好不好用,用没见过的队列判卷。"""
import json

from scipy import stats

OCX = os.path.join(LOCAL_RUNTIME, "orbitcell_crossval")

ret = json.load(open(rf"{OCX}\t2v3_cytokines.json", encoding="utf-8"))
ret_rank = {c["name"]: c["rank"] for c in ret.get("candidates", [])}
ret_score = {c["name"]: c["score"] for c in ret.get("candidates", [])}
blind = json.load(open(rf"{OCX}\t2v3_blindscreen.json", encoding="utf-8"))

shared = [n for n in ret_rank if n in blind]
print(f"逆推top30 ∩ 盲筛已测: {len(shared)} 个")
if len(shared) >= 8:
    rr = [ret_rank[n] for n in shared]
    bb = [blind[n]["corr_TOT_BPAR"] for n in shared]
    r = stats.spearmanr(rr, [-v for v in bb])  # 盲筛corr越高=盲测排名越前
    print(f"Spearman(逆推排名, 盲测排名) = {r.statistic:+.3f}")

# 逐个对照表
print(f"\n{'细胞因子':12s} {'逆推排名':>8s} {'盲测排名':>8s} {'盲测corr':>9s}")
table = sorted(shared, key=lambda n: ret_rank[n])
for n in table:
    brank = sorted(blind, key=lambda k: -blind[k]["corr_TOT_BPAR"]).index(n) + 1
    mark = ""
    if n in ("IL-10", "IFN-gamma", "IL-27", "IL-21", "IL-4", "IL-23",
             "TL1A", "CD40L"):
        mark = " ←"
    print(f"{n:12s} #{ret_rank[n]:>6d}  #{brank:>6d}  "
          f"{blind[n]['corr_TOT_BPAR']:+9.3f}{mark}")

# 关键判决项在各榜的位置
print("\n== 判决项小结 ==")
for n in ["IL-10", "IFN-gamma", "IL-27", "IL-21", "IL-12", "IL-15",
          "TGF-beta1", "TNF-alpha"]:
    b = blind.get(n)
    print(f"  {n:12s} 盲测corr={b['corr_TOT_BPAR']:+.3f}" if b
          else f"  {n:12s} 未筛")
print("\n判读: 盲测排名=模型推力与'真实耐受vs排斥方向'的吻合度;")
print("逆推排名=引擎给'通往GSE217762耐受靶'的排序。两者相关=引擎有跨队列泛化力。")
