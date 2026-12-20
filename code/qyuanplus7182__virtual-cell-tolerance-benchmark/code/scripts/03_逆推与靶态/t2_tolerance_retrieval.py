# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
import os
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")

"""T2: 移植耐受干预排序 (v0)。
靶态 = B细胞操作耐受(Brouard BOT: TCL1A/MS4A1/CD79B/FCRLA↑)
      + Treg臂(LGALS1/IL2RA/CTLA4/FOXP3↑, Azim2023 LGALS1=1.54)
      + 排斥警报撤退(CXCL9/10/11, GBP1, STAT1↓)
      + 活化/增殖撤退(CD69/CD83/HLA-DRB5/HMGB2↓, Azim SOC-high基因)
方法 = OrbitCell retrieve(反推): 给定目标表型 → 排序干预。
空间 = cytokines(91) / drugs(392核) / all(含19021个crispri基因, 走异步)。
"""
import json
import time
import urllib.error
import urllib.request

BASE = "https://api.orbitcell.cn"
KEY = open(r"orbitcell_key.txt",
           encoding="utf-8").read().strip()
OC = os.path.join(LOCAL_RUNTIME, "orbitcell_crossval")

# ---- 0. 面板成员检查 ----
panel = set()
d = json.load(open(OC + r"\IFNG_full.json", encoding="utf-8"))
for e in d["top_upregulated"]:
    panel.add(e["symbol"])
TARGET = {}
UP_ARM = {"TCL1A": 2.0, "MS4A1": 2.0, "CD79B": 1.5, "FCRLA": 1.5,
          "LGALS1": 1.5, "IL2RA": 1.5, "CTLA4": 1.5, "FOXP3": 1.5,
          "CD27": 1.0, "BANK1": 1.0}
DN_ARM = {"CXCL9": -1.5, "CXCL10": -1.5, "CXCL11": -1.5, "GBP1": -1.5,
          "STAT1": -1.0, "CD69": -1.0, "CD83": -1.0, "HLA-DRB5": -1.0,
          "HMGB2": -1.0}
print("== 靶基因在1324面板? ==")
for g, v in list(UP_ARM.items()) + list(DN_ARM.items()):
    ok = g in panel
    if ok:
        TARGET[g] = v
    print(f"  {g:9s} {'OK ' if ok else 'MISS'} {v:+.1f}")
print(f"\n有效靶向量: {len(TARGET)} 个基因")

# ---- 1. retrieve ----
def retrieve(space, depth, top_k=25, max_wait=900):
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
                 "User-Agent": "t2/0.1"},
        method="POST")
    t0 = time.time()
    try:
        with urllib.request.urlopen(req, timeout=max_wait) as r:
            return json.loads(r.read().decode("utf-8", "replace")), time.time() - t0
    except urllib.error.HTTPError as e:
        print(f"  HTTP {e.code}: {e.read().decode('utf-8','replace')[:300]}")
        return None, time.time() - t0

results = {}
for space, depth in [("cytokines", 91), ("drugs", 392)]:
    print(f"\n>>> retrieve space={space} depth={depth}")
    res, dt = retrieve(space, depth)
    if res is None:
        continue
    results[space] = res
    print(f"  {dt:.1f}s")
    for row in res.get("candidates", [])[:15]:
        print(f"  #{row['rank']:2d} {row['name']:24s} score={row['score']:.4f}")
    path = os.path.join(LOCAL_RUNTIME, f"t2_{space}.json")
    json.dump(res, open(path, "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print("  saved:", path)

# ---- 2. 基因敲低空间(异步作业) ----
print("\n>>> retrieve space=crispri_genes depth=1024 (异步)")
payload = {"candidate_space": "crispri_genes", "max_combo": 1,
           "search_depth": 1024, "refinement_steps": 2,
           "viability_floor": -1.2, "top_k": 25,
           "target_gene_deltas": {k: float(v) for k, v in TARGET.items()},
           "preset_name": "pbmc"}
req = urllib.request.Request(
    BASE + "/v1/jobs/retrieval",
    data=json.dumps(payload).encode("utf-8"),
    headers={"Content-Type": "application/json",
             "Authorization": "Bearer " + KEY,
             "User-Agent": "t2/0.1"},
    method="POST")
try:
    with urllib.request.urlopen(req, timeout=120) as r:
        meta = json.loads(r.read().decode("utf-8", "replace"))
    job_id = meta["job_id"]
    print("  job:", job_id[:24], "...")
    for i in range(240):
        time.sleep(3)
        st_req = urllib.request.Request(
            BASE + f"/v1/jobs/{job_id}",
            headers={"Authorization": "Bearer " + KEY})
        with urllib.request.urlopen(st_req, timeout=30) as r:
            st = json.loads(r.read().decode("utf-8", "replace"))
        if st["status"] in ("succeeded", "failed"):
            break
        if i % 10 == 0:
            print(f"  [{i*3}s] {st['status']}")
    if st["status"] == "succeeded":
        rr = urllib.request.Request(
            BASE + f"/v1/jobs/{job_id}/result",
            headers={"Authorization": "Bearer " + KEY})
        with urllib.request.urlopen(rr, timeout=60) as r:
            res = json.loads(r.read().decode("utf-8", "replace"))
        results["crispri_genes"] = res
        for row in res.get("candidates", [])[:15]:
            print(f"  #{row['rank']:2d} {row['name']:24s} "
                  f"score={row['score']:.4f}")
        json.dump(res, open(os.path.join(LOCAL_RUNTIME, "t2_crispri.json"),
                            "w", encoding="utf-8"),
                  ensure_ascii=False, indent=1)
        print("  saved: t2_crispri.json")
    else:
        print("  FAILED:", st.get("error"))
except Exception as e:
    print("  job error:", type(e).__name__, str(e)[:200])

print("\nT2-v0 retrieval 完成")
