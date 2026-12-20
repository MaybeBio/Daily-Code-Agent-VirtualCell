# -*- coding: utf-8 -*-


r"""
collect_combo_vectors.py — 研究侧最后3发: 组合因子今日后端重跑(2026-12-11)
==========================================================================
3个组合因子(TGFB1_IL10/TGFB1_IFNG/IFNG_IL10)今日后端重预测, 参数逐字照存档
(双cytokine action, hours24/paired_control/top1324/full_panel=false/pbmc),
向量落 factor_vectors\, 漂移表补三行旧vs新(旧corr从存档full向量重算, 因组合
不在单因子盲筛表)。只算不判。
"""
import io
import json
import os
import random
import time
import urllib.error
import urllib.request

from scipy.stats import spearmanr

# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")
LOCAL_WORKSPACE = os.environ.get("VCTB_LOCAL_WORKSPACE", "./local_workspace")
BASE = "https://api.orbitcell.cn"
KEY_FILE = r"orbitcell_keys.txt"
OCX = os.path.join(LOCAL_RUNTIME, "orbitcell_crossval")
FV = os.path.join(LOCAL_WORKSPACE, "research_work/results/factor_vectors")
DRIFT = os.path.join(LOCAL_WORKSPACE, "research_work/results/drift_table.json")
keys = [ln.strip() for ln in io.open(KEY_FILE, encoding="utf-8") if ln.strip()][1:]

COMBOS = {
    "TGFB1_IL10":  ["TGF-beta1", "IL-10"],
    "TGFB1_IFNG":  ["TGF-beta1", "IFN-gamma"],
    "IFNG_IL10":   ["IFN-gamma", "IL-10"],
}
# 存档 action 顺序逐字对齐(实测存档 TGFB1_IL10=[TGF-beta1,IL-10] 等)


def predict(names, timeout=60):
    payload = {"actions": [{"type": "cytokine", "name": n} for n in names],
               "hours": 24.0, "reference_mode": "paired_control",
               "time_steps": 1, "sampling_steps": 0, "top_k": 1324,
               "return_full_panel": False, "response_format": "json",
               "compact_wire": True, "preset_name": "pbmc"}
    order = list(keys); random.shuffle(order)
    consec = 0
    for key in order * 2:
        req = urllib.request.Request(
            BASE + "/v1/perturbation/predict", data=json.dumps(payload).encode(),
            headers={"Content-Type": "application/json", "Authorization": "Bearer " + key,
                     "User-Agent": "t2v3/0.1"}, method="POST")
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                d = json.loads(r.read().decode("utf-8", "replace"))
            return {e["symbol"]: float(e["delta_mean"]) for e in (d.get("top_upregulated") or [])}, d
        except urllib.error.HTTPError as e:
            e.read(150)
            if e.code == 429:
                consec += 1
                if consec >= 2:
                    raise RuntimeError("CONSEC_429x2_PAUSE")
                time.sleep(90); continue
            consec = 0
            if e.code in (502, 503, 504, 524):
                time.sleep(5); continue
            raise
    raise RuntimeError("EXHAUSTED")


T = json.load(io.open(OCX + r"\t2v3_blind_truth.json", encoding="utf-8"))
TB, G = T["tot_bpar_full"], {g: i for i, g in enumerate(T["genes"])}


def corr_bpar(vec):
    sh = [g for g in vec if g in G]
    return round(float(spearmanr([vec[g] for g in sh], [TB[g] for g in sh]).statistic), 3), len(sh)


drift = json.load(io.open(DRIFT, encoding="utf-8"))
drift.setdefault("factors", {})

for tag, names in COMBOS.items():
    print(f"=== {tag}: predict {names} ===", flush=True)
    newv, raw = predict(names)
    path = os.path.join(FV, f"{tag}.json")
    json.dump({"factor": tag, "n_symbols": len(newv), "vector": newv,
               "backend": "20261211", "actions": raw.get("actions")},
              io.open(path, "w", encoding="utf-8"), ensure_ascii=False)
    print(f"  落盘 {path} ({len(newv)} symbols)", flush=True)

    # 旧 corr = 存档 full 向量按同管线重算
    arch = json.load(io.open(OCX + "\\" + tag + "_full.json", encoding="utf-8"))
    oldv = {e["symbol"]: float(e["delta_mean"]) for e in arch["top_upregulated"]}
    old_c, old_n = corr_bpar(oldv)
    new_c, new_n = corr_bpar(newv)
    sh = sorted(set(oldv) & set(newv))
    diffs = sorted(((g, oldv[g], newv[g], abs(oldv[g] - newv[g])) for g in sh),
                   key=lambda x: -x[3])
    drift["factors"][tag] = {
        "old_corr_TOT_BPAR_from_archive": old_c, "old_n": old_n,
        "new_corr_TOT_BPAR": new_c, "new_n": new_n,
        "note": "组合不在单因子盲筛表; 旧corr=存档full向量同管线重算",
        "vector_max_abs_diff": round(diffs[0][3], 4) if diffs else None,
        "vector_n_identical": sum(1 for g, a, b, d in diffs if d < 1e-9),
        "vector_n_shared": len(sh),
        "top_movers": [{"gene": g, "old": round(a, 3), "new": round(b, 3)}
                       for g, a, b, d in diffs[:8]],
    }
    print(f"  旧corr(存档)={old_c}(n{old_n}) 新corr={new_c}(n{new_n}) "
          f"向量逐字同={drift['factors'][tag]['vector_n_identical']}/{len(sh)}", flush=True)

drift["spec"]["backend_note"] = "旧=backend-1210存档(组合旧corr由存档full向量重算), 新=backend-20261211重跑"
json.dump(drift, io.open(DRIFT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print("DRIFT_TABLE_UPDATED", DRIFT, flush=True)
print("COMBO_COLLECT_DONE", flush=True)
