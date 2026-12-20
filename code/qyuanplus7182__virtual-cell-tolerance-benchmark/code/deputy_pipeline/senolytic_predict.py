# -*- coding: utf-8 -*-


"""A 预测: senolytic 盲测(主会话书面规格 2026-12-10 深夜).

复用 LOCAL_RUNTIME/oc_wire_upload.py,
但补两处规格差异(原 CLI 不支持):
  1) action 带 dose_uM: {"type":"drug","name":"Navitoclax","dose_uM":1.0}
  2) 只用 key2/key3(key1 日配额烧尽), 跳过第一个 key
基线 CSV = gse173879_baseline.py 产物(每细胞 CP10k->log1p->组内均值),
运行 --normalize none(输入已是 log1p 尺度)。

跑法(5 发核心):
  主对 OIS_3p_veh x [navitoclax, D+Q 双action, fisetin]
  复验 navitoclax x [OIS_5p_veh, DDIS_veh]
hours=72, top_k=1324, return_full_panel=false。结果存 results\senolytic\。
只算不判: 不做阈值/方向定性, 只保存预测原档。
"""
import importlib.util
import json
import os
import sys

# 加载主会话的 wire 模块(只读, 不修改)
# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")
spec = importlib.util.spec_from_file_location("ocw", os.path.join(LOCAL_RUNTIME, "oc_wire_upload.py"))
ocw = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ocw)

import numpy as np

OUT = "D:/zai workspace 1/research_work/results/senolytic"
os.makedirs(OUT, exist_ok=True)
KEYS = ocw.load_keys()[1:]  # 跳过 key1(日配额烧尽), 只用 key2/key3
SYM2I, VOCAB_N = ocw.load_vocab()
print("keys used =", len(KEYS), "(key2/key3); vocab =", VOCAB_N, flush=True)

# 剂量: 裁决书给 Navitoclax 1.0uM(=实验真值), D+Q=dasatinib 2.5uM+quercetin 50uM(Zhu2015)
# fisetin 剂量证据表未给体外 uM, 先用 50uM 并在报告注明来源待裁决
ACTIONS = {
    "nav":   [{"type": "drug", "name": "Navitoclax", "dose_uM": 1.0}],
    "dq":    [{"type": "drug", "name": "Dasatinib", "dose_uM": 2.5},
              {"type": "drug", "name": "Quercetin", "dose_uM": 50.0}],
    "fisetin": [{"type": "drug", "name": "Fisetin", "dose_uM": 50.0}],
}
HOURS = 72.0
TOP_K = 1324


def load_baseline(label):
    """读基线 CSV -> (fids, mat[1 x n], feature_names). 与 CLI main 同序(去重同 idx 取均值)."""
    import io
    path = "%s/baseline_%s.csv" % (OUT, label)
    lines = io.open(path, encoding="utf-8-sig").read().strip().splitlines()
    header = lines[0].split(",")
    genes = header[1:]
    rows = [ln.split(",") for ln in lines[1:] if ln.strip()]
    X = np.array([[float(x) for x in r[1:]] for r in rows], dtype=np.float64)
    col_fids, keep = [], []
    for j, g in enumerate(genes):
        i = SYM2I.get(g.upper())
        if i is not None:
            col_fids.append(i)
            keep.append(j)
    agg = {}
    for j, i in zip(keep, col_fids):
        agg.setdefault(i, []).append(j)
    fids = sorted(agg)
    Xsub = X[:, [agg[i][0] for i in fids]]
    Xn = ocw.normalize_matrix(Xsub, None, "none")  # 已是 log1p 尺度
    return fids, Xn, [genes[agg[i][0]] for i in fids], len(genes) - len(fids)


RUNS = [
    ("OIS_3p_veh", "nav"),
    ("OIS_3p_veh", "dq"),
    ("OIS_3p_veh", "fisetin"),
    ("OIS_5p_veh", "nav"),
    ("DDIS_veh", "nav"),
]

log = []
for base, cond in RUNS:
    tag = "%s__%s" % (base, cond)
    print("\n=== %s ===" % tag, flush=True)
    fids, Xn, fnames, nmiss = load_baseline(base)
    print("  baseline: %d 映射基因 / 未映射 %d; shape=%s" % (len(fids), nmiss, Xn.shape), flush=True)
    resp = ocw.predict_upload(ACTIONS[cond], Xn, fids, fnames, KEYS, VOCAB_N,
                              hours=HOURS, top_k=TOP_K)
    out = "%s/pred_%s.json" % (OUT, tag)
    with open(out, "w", encoding="utf-8") as f:
        json.dump(resp, f, ensure_ascii=False, indent=1)
    up = resp.get("top_upregulated") or []
    dn = resp.get("top_downregulated") or []
    print("  OK -> %s  up%d/down%d" % (out, len(up), len(dn)), flush=True)
    log.append({"tag": tag, "baseline": base, "condition": cond,
                "actions": ACTIONS[cond], "hours": HOURS, "top_k": TOP_K,
                "mapped_genes": len(fids), "unmapped_genes": nmiss,
                "out": out, "n_up": len(up), "n_down": len(dn)})
    with open(OUT + "/run_log.json", "w", encoding="utf-8") as f:
        json.dump(log, f, ensure_ascii=False, indent=1)

print("\nSENOLYTIC_PREDICT_DONE  runs=%d" % len(log), flush=True)
