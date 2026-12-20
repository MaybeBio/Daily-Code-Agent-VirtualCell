# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
import os
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")
LOCAL_WORKPLACE = os.environ.get("VCTB_LOCAL_WORKPLACE", "./local_workplace")

"""T2-v1: 从GSE217762真实耐受scRNA构建数据驱动靶态 → OrbitCell逆推v3
+ forward检验: 各细胞因子预测推力 与 Tol−SoC耐受方向 的相关性。
流程:
  1. 读3样本10x mtx → 伪bulk求和 → CP10k → log1p
  2. 差异 = Tol − SoC (耐受方向), 参考 Tol − HC
  3. 映射OC面板(1324) → target_gene_deltas v3 → retrieve(cytokines/drugs)
  4. corr(模型单药delta, Tol−SoC真值方向) on shared genes — 直接检验
"""
import gzip
import json
import time
import urllib.error
import urllib.request

import numpy as np
from scipy import io, stats

DL = os.path.join(LOCAL_WORKPLACE, "downloads/GSE217762")
OCX = os.path.join(LOCAL_RUNTIME, "orbitcell_crossval")
BASE = "https://api.orbitcell.cn"
KEY = open(r"orbitcell_key.txt",
           encoding="utf-8").read().strip()


def load_sample(tag):
    barcodes = gzip.open(rf"{DL}\GSM6725864_{tag}_barcodes.tsv.gz".replace(
        "GSM6725864", {"HC": "GSM6725862", "SoC": "GSM6725863",
                       "Tol": "GSM6725864"}[tag]), "rt").read().split()
    feats = []
    for line in gzip.open(rf"{DL}\GSM6725864_{tag}_features.tsv.gz".replace(
        "GSM6725864", {"HC": "GSM6725862", "SoC": "GSM6725863",
                       "Tol": "GSM6725864"}[tag]), "rt"):
        p = line.rstrip("\n").split("\t")
        feats.append(p[1])  # gene symbol
    m = io.mmread(rf"{DL}\GSM6725864_{tag}_matrix.mtx.gz".replace(
        "GSM6725864", {"HC": "GSM6725862", "SoC": "GSM6725863",
                       "Tol": "GSM6725864"}[tag]))
    m = m.tocsr().astype(np.float64)
    pb = np.asarray(m.sum(axis=1)).ravel()          # 伪bulk求和(基因数,)
    n_cells = m.shape[1]
    cp10k = np.log1p(pb / max(pb.sum(), 1) * 1e4)   # 库大小归一 → log1p
    print(f"  {tag}: {n_cells} cells, {len(feats)} genes, "
          f"pseudobulk sum={pb.sum():.3e}")
    return feats, cp10k


print("== 1. 读样本(伪bulk) ==")
feats_hc, hc = load_sample("HC")
feats, soc = load_sample("SoC")
assert feats == feats_hc
tol_f, tol = load_sample("Tol")
assert tol_f == feats
genes = feats

d_tol_soc = tol - soc
d_tol_hc = tol - hc
print(f"\n== 2. Tol−SoC 全基因top ==")
order = np.argsort(-d_tol_soc)
print("  UP15: " + ", ".join(f"{genes[i]}({d_tol_soc[i]:+.2f})"
                             for i in order[:15]))
print("  DN15: " + ", ".join(f"{genes[i]}({d_tol_soc[i]:+.2f})"
                             for i in order[-15:]))

# ---- OC 面板映射 ----
panel_d = json.load(open(rf"{OCX}\IFNG_full.json", encoding="utf-8"))
panel_syms = [e["symbol"] for e in panel_d["top_upregulated"]]
gidx = {g: i for i, g in enumerate(genes)}
TARGET = {}
for g in panel_syms:
    if g in gidx:
        v = float(d_tol_soc[gidx[g]])
        if abs(v) >= 0.15:   # 有信号幅度门槛
            TARGET[g] = round(v, 3)
print(f"\n== 3. 数据驱动靶向量(面板∩|Δ|≥0.15): {len(TARGET)} 基因 ==")
print("  " + json.dumps(dict(sorted(TARGET.items(),
                                     key=lambda kv: -abs(kv[1]))[:20]),
                         ensure_ascii=False))


def retrieve(space, depth, top_k=30):
    payload = {"candidate_space": space, "max_combo": 1,
               "search_depth": int(depth), "refinement_steps": 2,
               "viability_floor": -1.2, "top_k": top_k,
               "target_gene_deltas": TARGET, "preset_name": "pbmc"}
    req = urllib.request.Request(
        BASE + "/v1/retrieval/targets",
        data=json.dumps(payload).encode("utf-8"),
        headers={"Content-Type": "application/json",
                 "Authorization": "Bearer " + KEY,
                 "User-Agent": "t2v1/0.1"}, method="POST")
    try:
        with urllib.request.urlopen(req, timeout=600) as r:
            return json.loads(r.read().decode("utf-8", "replace"))
    except urllib.error.HTTPError as e:
        print(f"  HTTP {e.code}: {e.read().decode('utf-8','replace')[:200]}")
        return None


for space, depth in [("cytokines", 91), ("drugs", 392)]:
    print(f"\n== 4. v3 retrieve space={space} (靶=真实耐受病人) ==")
    res = retrieve(space, depth)
    if not res:
        continue
    for row in res.get("candidates", [])[:15]:
        print(f"  #{row['rank']:2d} {row['name']:26s} "
              f"score={row['score']:.4f}")
    json.dump(res, open(rf"{OCX}\t2v3_{space}.json", "w",
                        encoding="utf-8"), ensure_ascii=False, indent=1)

# ---- 5. forward 检验: 单药推力 vs 耐受方向 ----
print("\n== 5. forward检验: 模型单药delta vs Tol−SoC真值 (面板1324基因上) ==")
panel_set = {g: gidx.get(g) for g in panel_syms if g in gidx}
pidx = [panel_set[g] for g in panel_syms if g in gidx]
truth = d_tol_soc[pidx]
for cond in ["IFNG", "IL10", "TGFB1", "TGFB1_IL10", "TGFB1_IFNG"]:
    try:
        d = json.load(open(rf"{OCX}\{cond}_full.json", encoding="utf-8"))
    except FileNotFoundError:
        continue
    pred = np.array([e["delta_mean"] for e in d["top_upregulated"]])
    keep = np.isfinite(pred) & np.isfinite(truth)
    r = stats.spearmanr(pred[keep], truth[keep])
    print(f"  {cond:12s} corr(pred, Tol−SoC) = {r.statistic:+.3f} "
          f"(n={int(keep.sum())})")
# Tol−HC 参考
truth_hc = d_tol_hc[pidx]
d = json.load(open(rf"{OCX}\IL10_full.json", encoding="utf-8"))
pred = np.array([e["delta_mean"] for e in d["top_upregulated"]])
keep = np.isfinite(pred)
print(f"  [参考] IL10 vs Tol−HC = "
      f"{stats.spearmanr(pred[keep], truth_hc[keep]).statistic:+.3f}")
json.dump({"target_v3": TARGET}, open(rf"{OCX}\t2v3_target.json", "w",
                                      encoding="utf-8"),
          ensure_ascii=False, indent=1)
print("\nT2-v1 完成")
