# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
import os
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")

"""T2-v2: 重构靶态(真值+Tamura背书的髓系清扫耐受程序)后重新反推。
靶向量v2 = 髓系清扫耐受(EDNRB/F13A1/CD163/MERTK/MARCO/HMOX1/IL1R2↑,
           CLEC12A↓) + B调节幸存臂(MS4A1/BANK1/IL2RA/FOXP3↑)
           + 排斥警报撤退(CXCL9/10/11/GBP1↓, CD83↓)。
另: crispri 同步重试(depth=100<128异步阈值); 全榜单里定位关键免疫抑制剂。
"""
import json
import time
import urllib.error
import urllib.request

BASE = "https://api.orbitcell.cn"
KEY = open(r"orbitcell_key.txt",
           encoding="utf-8").read().strip()
OC = os.path.join(LOCAL_RUNTIME, "orbitcell_crossval")

panel = {e["symbol"] for e in json.load(
    open(OC + r"\IFNG_full.json", encoding="utf-8"))["top_upregulated"]}

UP = {"EDNRB": 2.0, "F13A1": 2.0, "CD163": 1.5, "MERTK": 1.5,
      "MARCO": 1.5, "HMOX1": 1.5, "IL1R2": 1.0, "MS4A1": 1.5,
      "BANK1": 1.0, "IL2RA": 1.5, "FOXP3": 1.5}
DN = {"CXCL9": -1.5, "CXCL10": -1.5, "CXCL11": -1.5, "GBP1": -1.5,
      "CLEC12A": -1.0, "CD83": -1.0}
TARGET = {}
print("== v2 靶向量构建 ==")
for g, v in list(UP.items()) + list(DN.items()):
    ok = g in panel
    if ok:
        TARGET[g] = v
    print(f"  {g:9s} {'OK ' if ok else 'MISS'} {v:+.1f}")
print(f"有效: {len(TARGET)} 基因: {TARGET}")


def retrieve(space, depth, top_k=30):
    payload = {"candidate_space": space, "max_combo": 1,
               "search_depth": int(depth), "refinement_steps": 2,
               "viability_floor": -1.2, "top_k": top_k,
               "target_gene_deltas": {k: float(v) for k, v in
                                      TARGET.items()},
               "preset_name": "pbmc"}
    req = urllib.request.Request(
        BASE + "/v1/retrieval/targets",
        data=json.dumps(payload).encode("utf-8"),
        headers={"Content-Type": "application/json",
                 "Authorization": "Bearer " + KEY,
                 "User-Agent": "t2/0.2"},
        method="POST")
    t0 = time.time()
    try:
        with urllib.request.urlopen(req, timeout=600) as r:
            return json.loads(r.read().decode("utf-8", "replace")), time.time() - t0
    except urllib.error.HTTPError as e:
        print(f"  HTTP {e.code}: {e.read().decode('utf-8','replace')[:250]}")
        return None, time.time() - t0


WATCH = {"cytokines": ["IL-10", "TGF-beta", "IL-37", "IL-27", "IL-35",
                       "IFN-gamma", "TNF-alpha", "BAFF", "APRIL"],
         "drugs": ["Tacrolimus", "Cyclosporine", "Sirolimus",
                   "Everolimus", "Mycophenolate", "Prednisolone",
                   "Dexamethasone", "Belatacept", "Abatacept",
                   "Dimethyl fumarate", "Rapamycin", "Methotrexate"]}

for space, depth in [("cytokines", 91), ("drugs", 392)]:
    print(f"\n>>> v2 retrieve space={space}")
    res, dt = retrieve(space, depth)
    if not res:
        continue
    cands = res.get("candidates", [])
    rank_map = {c["name"]: c["rank"] for c in cands}
    print(f"  {dt:.1f}s, 共{len(cands)}条候选")
    for row in cands[:15]:
        print(f"  #{row['rank']:2d} {row['name']:26s} "
              f"score={row['score']:.4f}")
    print("  -- 关键参照物排名 --")
    for w in WATCH[space]:
        hit = [n for n in rank_map if n.lower().find(w.lower()) >= 0]
        if hit:
            print(f"     {w:18s} -> #{rank_map[hit[0]]} {hit[0]}")
        else:
            print(f"     {w:18s} -> 未进top{len(cands)}")
    json.dump(res, open(os.path.join(LOCAL_RUNTIME, f"t2v2_{space}.json"),
                        "w", encoding="utf-8"), ensure_ascii=False, indent=1)

# crispri 同步 (depth<128)
print("\n>>> v2 retrieve space=crispri_genes depth=100 (同步)")
res, dt = retrieve("crispri_genes", 100, top_k=30)
if res:
    print(f"  {dt:.1f}s")
    for row in res.get("candidates", [])[:20]:
        print(f"  #{row['rank']:2d} {row['name']:26s} score={row['score']:.4f}")
    print("  -- 关键基因排名 --")
    rank_map = {c["name"]: c["rank"] for c in res.get("candidates", [])}
    for w in ["IFNG", "IL2RA", "CTLA4", "STAT3", "IL10", "TGFB1", "STAT1",
              "PRKCD", "BTK", "CD40"]:
        hit = [n for n in rank_map if n.upper() == w.upper()]
        print(f"     {w:8s} -> {'#'+str(rank_map[hit[0]]) if hit else '未进top'}")
    json.dump(res, open(os.path.join(LOCAL_RUNTIME, "t2v2_crispri.json"), "w",
                        encoding="utf-8"), ensure_ascii=False, indent=1)
print("\nT2-v2 完成")
