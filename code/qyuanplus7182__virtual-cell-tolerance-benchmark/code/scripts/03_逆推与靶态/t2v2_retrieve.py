# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
import os
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")

"""T2-v2 retrieval: 靶v4(单核分辨·数据驱动239基因) → OrbitCell逆推。
对照: 同时跑参考靶v2(清扫内型复合靶)看两靶的推荐是否一致。
"""
import json
import time
import urllib.error
import urllib.request

BASE = "https://api.orbitcell.cn"
KEY = open(r"orbitcell_key.txt",
           encoding="utf-8").read().strip()
OCX = os.path.join(LOCAL_RUNTIME, "orbitcell_crossval")

T4 = json.load(open(rf"{OCX}\t2v4_target.json", encoding="utf-8"))
T2REF = {"F13A1": 2.0, "CD163": 1.5, "MERTK": 1.5, "MARCO": 1.5,
         "HMOX1": 1.5, "IL1R2": 1.0, "MS4A1": 1.0, "IL2RA": 1.5,
         "FOXP3": 1.5, "CXCL9": -1.5, "CXCL10": -1.5, "CXCL11": -1.5,
         "GBP1": -1.5, "CD83": -1.0}

WATCH_CYTO = ["IL-10", "TGF-beta", "IL-37", "IL-27", "IL-4", "IL-13",
              "IFN-gamma", "TNF-alpha", "BAFF", "CD40L", "IL-34"]
WATCH_DRUG = ["Tacrolimus", "Dimethyl fumarate", "Pexidartinib",
              "Ribociclib", "Cilostazol", "Sirolimus", "Zileuton"]


def retrieve(tgt, space, depth, top_k=30):
    payload = {"candidate_space": space, "max_combo": 1,
               "search_depth": int(depth), "refinement_steps": 2,
               "viability_floor": -1.2, "top_k": top_k,
               "target_gene_deltas": tgt, "preset_name": "pbmc"}
    req = urllib.request.Request(
        BASE + "/v1/retrieval/targets",
        data=json.dumps(payload).encode("utf-8"),
        headers={"Content-Type": "application/json",
                 "Authorization": "Bearer " + KEY,
                 "User-Agent": "t2v2/0.1"}, method="POST")
    try:
        with urllib.request.urlopen(req, timeout=600) as r:
            return json.loads(r.read().decode("utf-8", "replace"))
    except urllib.error.HTTPError as e:
        print(f"  HTTP {e.code}: {e.read().decode('utf-8','replace')[:200]}")
        return None


for tag, tgt in [("v4_monoData", T4), ("v2_refComposite", T2REF)]:
    for space, depth in [("cytokines", 91), ("drugs", 392)]:
        print(f"\n=== retrieve [{tag}] space={space} ===")
        res = retrieve(tgt, space, depth)
        if not res:
            continue
        cands = res.get("candidates", [])
        for row in cands[:12]:
            print(f"  #{row['rank']:2d} {row['name']:26s} "
                  f"score={row['score']:.4f}")
        rank_map = {c["name"]: c["rank"] for c in cands}
        w = WATCH_CYTO if space == "cytokines" else WATCH_DRUG
        for name in w:
            hit = [n for n in rank_map if n.lower().find(name.lower()) >= 0]
            print(f"  [{name:18s}] {'#'+str(rank_map[hit[0]]) if hit else '未进top'}")
        json.dump(res, open(rf"{OCX}\t2v4_{tag}_{space}.json", "w",
                            encoding="utf-8"), ensure_ascii=False, indent=1)

print("\nT2-v2 retrieval 完成")
