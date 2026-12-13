# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")

"""任务10: v2 五发预测(Ensembl-ID 基线) + 新旧预测 delta Spearman.

基线 CSV = gse173879_v2_truth_baseline.py 产物(基因列=features.tsv 第1列 Ensembl ID),
走新版 oc_wire_upload 双映射(ens2i), 旧版保留作对照。同样 5 发, key2/3,
hours=72/top_k=1324。结果存 results\senolytic\v2\。

每发: 读旧 pred_*.json 与 v2 pred_*.json 的 top_up+top_down 的
(symbol → delta_mean), 取共享 symbol 算 Spearman(旧 delta, 新 delta) + n。
只算不判: 相关数仅上报, 不做阈值/方向定性。
"""
import importlib.util
import io
import json
import math
import os

spec = importlib.util.spec_from_file_location("ocw", os.path.join(LOCAL_RUNTIME, "oc_wire_upload.py"))
ocw = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ocw)
import numpy as np
from scipy import stats

OUT = "D:/zai workspace 1/research_work/results/senolytic"
OUT2 = OUT + "/v2"
os.makedirs(OUT2, exist_ok=True)
KEYS = ocw.load_keys()[1:]  # key2/key3
SYM2I, ENS2I, VOCAB_N = ocw.load_vocab_full()
print("keys=%d vocab=%d keyset" % (len(KEYS), VOCAB_N), flush=True)

ACTIONS = {
    "nav": [{"type": "drug", "name": "Navitoclax", "dose_uM": 1.0}],
    "dq": [{"type": "drug", "name": "Dasatinib", "dose_uM": 2.5},
           {"type": "drug", "name": "Quercetin", "dose_uM": 50.0}],
    "fisetin": [{"type": "drug", "name": "Fisetin", "dose_uM": 50.0}],
}
HOURS, TOP_K = 72.0, 1324
RUNS = [("OIS_3p_veh", "nav"), ("OIS_3p_veh", "dq"), ("OIS_3p_veh", "fisetin"),
        ("OIS_5p_veh", "nav"), ("DDIS_veh", "nav")]


def load_baseline_v2(label):
    path = OUT2 + "/baseline_%s.csv" % label
    lines = io.open(path, encoding="utf-8-sig").read().strip().splitlines()
    genes = lines[0].split(",")[1:]
    rows = [ln.split(",") for ln in lines[1:] if ln.strip()]
    X = np.array([[float(x) for x in r[1:]] for r in rows], dtype=np.float64)
    fids, agg, st = ocw.map_features(genes, SYM2I, ENS2I)
    Xsub = np.stack([X[:, agg[i]].mean(axis=1) for i in fids], axis=1).astype(np.float32)
    Xn = ocw.normalize_matrix(Xsub, None, "none")
    return fids, Xn, st


def delta_map(path):
    d = json.load(open(path, encoding="utf-8"))
    out = {}
    for k in ("top_upregulated", "top_downregulated"):
        for rec in (d.get(k) or []):
            s = rec.get("symbol")
            if s:
                out[s] = float(rec.get("delta_mean", 0.0))
    return out


log = []
for base, cond in RUNS:
    tag = "%s__%s" % (base, cond)
    print("\n=== v2 %s ===" % tag, flush=True)
    fids, Xn, st = load_baseline_v2(base)
    total = float(0)
    print("  mapped fids=%d (ens=%d/sym=%d/unmapped=%d) shape=%s" %
          (len(fids), st["by_ensembl"], st["by_symbol"], st["unmapped"], Xn.shape),
          flush=True)
    fnames = ["fid%d" % i for i in fids]
    resp = ocw.predict_upload(ACTIONS[cond], Xn, fids, fnames, KEYS, VOCAB_N,
                              hours=HOURS, top_k=TOP_K)
    out = OUT2 + "/pred_%s.json" % tag
    json.dump(resp, open(out, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    up, dn = resp.get("top_upregulated") or [], resp.get("top_downregulated") or []

    # 新旧预测 delta Spearman(按 symbol 对齐)
    oldp = OUT + "/pred_%s.json" % tag
    sp, n = None, 0
    if os.path.exists(oldp):
        a, b = delta_map(oldp), delta_map(out)
        common = sorted(set(a) & set(b))
        n = len(common)
        if n >= 3:
            sp = float(stats.spearmanr([a[s] for s in common],
                                       [b[s] for s in common]).statistic)
    print("  OK up%d/down%d; old-vs-new Spearman=%s n=%d" %
          (len(up), len(dn), sp, n), flush=True)
    log.append({"tag": tag, "baseline": base, "condition": cond,
                "actions": ACTIONS[cond], "hours": HOURS, "top_k": TOP_K,
                "mapped_fids": len(fids), "by_ensembl": st["by_ensembl"],
                "by_symbol": st["by_symbol"], "unmapped": st["unmapped"],
                "n_up": len(up), "n_down": len(dn),
                "spearman_old_vs_new": sp, "spearman_n": n,
                "out": out})
    json.dump(log, open(OUT2 + "/run_log.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)

print("\nSENOLYTIC_PREDICT_V2_DONE runs=%d" % len(log), flush=True)
