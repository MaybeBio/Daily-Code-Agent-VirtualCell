# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
import os
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")
LOCAL_WORKPLACE = os.environ.get("VCTB_LOCAL_WORKPLACE", "./local_workplace")

"""公平性补丁: CellGemma 只在它自己列出的DEG基因上对真值打分。
CG输出=排名列表(无数值), 指标:
  ①方向命中率: CG列出的up基因中, 真值也up / 真值down / 真值无信号(幽灵)的比例
  ②列表对齐: CG top100∩真值top100
  ③IL10分歧焦点基因在CD14_Mono里的真值方向
"""
import csv
import collections
import json

import numpy as np

DICT = os.path.join(LOCAL_RUNTIME, "parse_truth/human_cytokine_dict_mini.csv")
CG_DIR = os.path.join(LOCAL_WORKPLACE, "cellgemma/results")
CGJ = {"IFNG": "20261208_180447_parse.json",
       "IL10": "20261208_181904_parse.json"}

# ---- 字典 ----
data = collections.defaultdict(dict)
with open(DICT, encoding="utf-8", errors="replace") as f:
    for row in csv.DictReader(f):
        cy = row["cytokine"]
        if cy in ("IFN-gamma", "IL-10"):
            try:
                data[cy].setdefault(row["gene"], {})[row["celltype"]] = \
                    float(row["log_fc"])
            except ValueError:
                pass

def ref_all(cy):
    return {g: float(np.mean(list(v.values()))) for g, v in data[cy].items()}

T_IFNG, T_IL10 = ref_all("IFN-gamma"), ref_all("IL-10")

def audit(cg_json, truth, label):
    d = json.load(open(CG_DIR + "\\" + cg_json, encoding="utf-8"))
    up, dn = d["up_genes"], d["down_genes"]
    n_up = len(up)
    print(f"\n===== {label}: CG列表 up={len(up)} down={len(dn)} =====")
    for side, lst in [("UP", up), ("DN", dn)]:
        t_up = t_dn = t_abs = 0
        for g in lst:
            if g not in truth:
                t_abs += 1
            elif truth[g] > 0:
                t_up += 1
            else:
                t_dn += 1
        tot = len(lst)
        print(f"  CG-{side}({tot}): 真值同向={t_up}({t_up/tot:.0%})  "
              f"反向={t_dn}({t_dn/tot:.0%})  真值无信号(幽灵)={t_abs}({t_abs/tot:.0%})")
    # top100 交集
    t_sorted = sorted(truth.items(), key=lambda kv: -kv[1])
    t_top100 = {g for g, v in t_sorted[:100]}
    c_top100 = set(up[:100])
    inter = t_top100 & c_top100
    print(f"  CG_upTop100 ∩ 真值_upTop100: {len(inter)}/100  "
          f"{sorted(inter)[:12]}")
    return d, truth

audit(CGJ["IFNG"], T_IFNG, "IFNG vs 字典真值")
audit(CGJ["IL10"], T_IL10, "IL10 vs 字典真值")

# ---- CG的B细胞程序幻影检查 ----
print("\n===== CG的IL10 B细胞程序基因在真值里的状态 =====")
BC = ["MZB1", "CD79A", "VPREB3", "CD79B", "TCL1A", "CD27", "FCRLA",
      "POU2AF1", "BANK1", "CD72"]
for g in BC:
    in_il10 = g in data["IL-10"]
    in_ifng = g in data["IFN-gamma"]
    detail = ""
    if in_il10:
        per = data["IL-10"][g]
        detail = " ".join(f"{k.split('_')[0]}:{v:+.1f}" for k, v in
                          sorted(per.items())[:6])
    print(f"  {g:9s} IL10真值={in_il10} IFNG真值={in_ifng}  {detail}")

# ---- IL10×IFN轴分歧基因: CD14_Mono真值 ----
print("\n===== 分歧焦点基因 @ CD14_Mono 真值 log_fc =====")
print(f"{'gene':9s} {'IFNG真':>8s} {'IL10真':>8s} | CG_IFNG/IL10 | OC_IFNG/IL10")
import numpy as np
CG = {}
for cond, fn in CGJ.items():
    z = np.load(CG_DIR + "\\" + fn.replace(".json", ".npz"), allow_pickle=True)
    CG[cond] = {g: float(v) for g, v in zip(z["genes"], z["predicted_lfc"])}
OC = {}
for cond, fn in [("IFNG", "IFNG_full.json"), ("IL10", "IL10_full.json")]:
    d = json.load(open(os.path.join(LOCAL_RUNTIME, "orbitcell_crossval/") + fn,
                       encoding="utf-8"))
    OC[cond] = {e["symbol"]: float(e["delta_mean"])
                for e in d["top_upregulated"]}
for g in ["GBP1", "IFIT3", "RSAD2", "ISG15", "STAT1", "CD74", "HLA-DRA",
          "HLA-DRB1", "CIITA"]:
    t1 = data["IFN-gamma"].get(g, {}).get("CD14_Mono")
    t2 = data["IL-10"].get(g, {}).get("CD14_Mono")
    c = (CG["IFNG"].get(g), CG["IL10"].get(g))
    o = (OC["IFNG"].get(g), OC["IL10"].get(g))
    f_ = lambda v: f"{v:+8.2f}" if v is not None else "       —"
    print(f"{g:9s} {f_(t1)} {f_(t2)} | {f_(c[0])}/{f_(c[1])} | "
          f"{f_(o[0])}/{f_(o[1])}")
