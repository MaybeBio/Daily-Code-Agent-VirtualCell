# -*- coding: utf-8 -*-


r"""
drift_step0.py — 步0 漂移定量(2026-12-11): 今日后端重预测 IL-10/TGFB1 并对拍旧值
================================================================================
裁决包: 用今日后端重预测 IL-10 与 TGFB1(参数与存档逐字一致), 走对应管线打分:
  - IL-10: t1_scorecard 管线 → Parse 字典真值(spearman, all 跨细胞类型均值), 旧 +0.494
  - TGFB1: t2v3_blindscreen 管线 → GSE224445 TOT-BPAR 真值(spearman), 旧 0.087
检查 headline 因子在新后端下是否稳: IL-10 若大跌 → T1 "OC胜CG" 加 as-of backend-1210 限定。
结果 → results\drift_table.json。2 发 API。只算不判。
"""
import collections
import csv
import io
import json
import os
import random
import time
import urllib.error
import urllib.request

import numpy as np
from scipy.stats import spearmanr

# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")
LOCAL_WORKSPACE = os.environ.get("VCTB_LOCAL_WORKSPACE", "./local_workspace")
BASE = "https://api.orbitcell.cn"
KEY_FILE = r"orbitcell_keys.txt"
SRC = os.path.join(LOCAL_RUNTIME, "orbitcell_crossval")
DICT = os.path.join(LOCAL_RUNTIME, "parse_truth/human_cytokine_dict_mini.csv")
OUT = os.path.join(LOCAL_WORKSPACE, "research_work/results/drift_table.json")
keys = [ln.strip() for ln in io.open(KEY_FILE, encoding="utf-8") if ln.strip()][1:]  # key2/3


def predict(name, timeout=60):
    # 与 t2v3_blind.py / t1 存档 predict 逐字一致的 payload
    payload = {"actions": [{"type": "cytokine", "name": name}],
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
            return {e["symbol"]: float(e["delta_mean"]) for e in (d.get("top_upregulated") or [])}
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


def parse_truth_all(cy):
    data = collections.defaultdict(list)
    with open(DICT, encoding="utf-8", errors="replace") as f:
        for row in csv.DictReader(f):
            if row["cytokine"] == cy:
                try:
                    data[row["gene"]].append(float(row["log_fc"]))
                except ValueError:
                    pass
    return {g: float(np.mean(v)) for g, v in data.items()}


def spear(pred, truth):
    sh = sorted(set(pred) & set(truth))
    return float(spearmanr([pred[g] for g in sh], [truth[g] for g in sh]).statistic), len(sh)


report = {
    "spec": {
        "backend": "20261211 (今日新后端)",
        "predict_payload": "hours24/paired_control/timesteps1/sampling0/top1324/full_panel=false/json/compact/pbmc (逐字对齐存档)",
        "note": "只算不判; T1限定语/headline结论归主会话",
    },
    "factors": {},
}

# --- IL-10: t1_scorecard 管线 (Parse 真值, all) ---
print("=== IL-10 新后端重预测 → T1 管线 ===", flush=True)
il10_new = predict("IL-10")
truth_il10 = parse_truth_all("IL-10")
rho_new, n_new = spear(il10_new, truth_il10)
# 旧值(存档 IL10_full.json 同管线)
arch = json.load(io.open(SRC + r"\IL10_full.json", encoding="utf-8"))
il10_old = {e["symbol"]: float(e["delta_mean"]) for e in arch["top_upregulated"]}
rho_old, n_old = spear(il10_old, truth_il10)
old_sc = json.load(io.open(os.path.join(LOCAL_RUNTIME, "parse_truth/scorecard.json"), encoding="utf-8"))
sc_old = old_sc["scorecard"]["IL10@all"]["OrbitCell"]["spearman"]
report["factors"]["IL-10"] = {
    "pipeline": "t1_scorecard vs Parse truth (all)",
    "old_value_scorecard": sc_old,
    "old_recomputed_from_IL10_full": round(rho_old, 3), "old_n": n_old,
    "new_backend_rho": round(rho_new, 3), "new_n": n_new,
    "headline": "OC胜CG(as of backend-1210)",
    "stable": (round(rho_new, 3) == sc_old),
}
print(f"  IL-10: 旧scorecard={sc_old} / 旧存档重算={rho_old:.3f}(n{n_old}) / 新后端={rho_new:.3f}(n{n_new})", flush=True)

# --- TGFB1: t2v3_blindscreen 管线 (GSE224445 TOT-BPAR) ---
print("=== TGFB1 新后端重预测 → 盲筛管线 ===", flush=True)
tgfb_new = predict("TGF-beta1")
T = json.load(io.open(SRC + r"\t2v3_blind_truth.json", encoding="utf-8"))
TB, G = T["tot_bpar_full"], {g: i for i, g in enumerate(T["genes"])}


def corr_bpar(vec):
    sh = [g for g in vec if g in G]
    return float(spearmanr([vec[g] for g in sh], [TB[g] for g in sh]).statistic), len(sh)


rho_t_new, n_t_new = corr_bpar(tgfb_new)
arch_t = json.load(io.open(SRC + r"\TGFB1_full.json", encoding="utf-8"))
tgfb_old = {e["symbol"]: float(e["delta_mean"]) for e in arch_t["top_upregulated"]}
rho_t_old, n_t_old = corr_bpar(tgfb_old)
blind = json.load(io.open(SRC + r"\t2v3_blindscreen.json", encoding="utf-8"))
old_c = blind["TGF-beta1"]["corr_TOT_BPAR"]
report["factors"]["TGF-beta1"] = {
    "pipeline": "t2v3_blindscreen vs GSE224445 TOT-BPAR",
    "old_value_blindscreen": old_c,
    "old_recomputed_from_TGFB1_full": round(rho_t_old, 3), "old_n": n_t_old,
    "new_backend_rho": round(rho_t_new, 3), "new_n": n_t_new,
    "stable": (round(rho_t_new, 3) == old_c),
}
print(f"  TGF-beta1: 旧盲筛={old_c} / 旧存档重算={rho_t_old:.3f}(n{n_t_old}) / 新后端={rho_t_new:.3f}(n{n_t_new})", flush=True)

json.dump(report, io.open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print("WROTE", OUT, flush=True)
print("DRIFT_STEP0_DONE", flush=True)
