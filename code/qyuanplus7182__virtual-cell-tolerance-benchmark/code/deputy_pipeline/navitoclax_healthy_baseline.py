# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")

r"""
navitoclax_healthy_baseline.py — W4b 健康基线 navitoclax 方向对照(2026-12-11)
============================================================================
目的: GSE173879 增殖对照 4 样本(GSM5282307/2308/2309/2310, 全3prime)按
  "每细胞 CP10k -> log1p -> 组内均值"造健康基线(Ensembl ID 列, v2 双映射口径),
  跑 predict(navitoclax 1uM, hours=72, top_k=1324), 看 BCL2L1/BCL2 预测方向。
  - 若健康基线上 BCL2L1/BCL2 也↑ → 药理反转系统性(独立于衰老基线)
  - 若健康基线↓ → 反转归因于衰老态
两种结果都有用, 照实报。只算不判: 方向定性归主会话。

复用 gse173879_v2_truth_baseline.py 的 RAW 解析 + oc_wire_upload 双映射。
结果存 results\senolytic\healthy\。无新 key, 用 key2/3(load_keys()[1:])。
"""
import csv
import importlib.util
import io
import json
import os
import tarfile

import numpy as np
from scipy import io as scio

spec = importlib.util.spec_from_file_location("ocw", os.path.join(LOCAL_RUNTIME, "oc_wire_upload.py"))
ocw = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ocw)

RAW = "D:/zai workplace 1/downloads/GSE173879/GSE173879_RAW.tar"
OUT = "D:/zai workspace 1/research_work/results/senolytic/healthy"
os.makedirs(OUT, exist_ok=True)

PROLIF = [
    ("GSM5282307", "GSM5282307_Proliferating_Clone_1_BioRep1.tar.gz"),
    ("GSM5282308", "GSM5282308_Proliferating_Clone_2_BioRep1.tar.gz"),
    ("GSM5282309", "GSM5282309_Proliferating_Clone_1_BioRep2.tar.gz"),
    ("GSM5282310", "GSM5282310_Proliferating_Clone_2_BioRep2.tar.gz"),
]
KEYS = ocw.load_keys()[1:]  # key2/key3
SYM2I, ENS2I, VOCAB_N = ocw.load_vocab_full()


def read_sample(tar, member):
    inner = tar.extractfile(member).read()
    with tarfile.open(fileobj=io.BytesIO(inner), mode="r:gz") as it:
        gm = next(m for m in it.getmembers() if m.name.endswith("genes.tsv"))
        mm = next(m for m in it.getmembers() if m.name.endswith("matrix.mtx"))
        rows = [ln.rstrip("\n").split("\t") for ln in
                io.TextIOWrapper(it.extractfile(gm), encoding="utf-8")]
        ens = [r[0] for r in rows]
        sym = [r[1] for r in rows]
        mat = scio.mmread(io.BytesIO(it.extractfile(mm).read())).tocsr().astype(np.float64)
    return ens, sym, mat.T.tocsr()  # cells x genes


def pseudobulk(mat):
    from scipy import sparse
    cs = np.asarray(mat.sum(axis=1)).ravel()
    cs[cs == 0] = 1
    cp = sparse.diags(1e4 / cs).dot(mat).tocsr()
    cp.data = np.log1p(cp.data)
    return np.asarray(cp.mean(axis=0)).ravel()


# 1) 读 4 样本, 每样本 pseudobulk(log1p-CP10k), 收集 {ens_base: (sym, vec)}
genome = {}
order0 = None
with tarfile.open(RAW, "r") as tar:
    for gsm, member in PROLIF:
        ens, sym, mat = read_sample(tar, member)
        vec = pseudobulk(mat)
        if order0 is None:
            order0 = [e.split(".")[0] for e in ens]
            sym0 = sym
        d = {e.split(".")[0]: (sym[i], float(vec[i])) for i, e in enumerate(ens)}
        genome[gsm] = d
        print("%s: cells=%d genes=%d" % (gsm, mat.shape[0], mat.shape[1]), flush=True)

# 2) 4 样本按 Ensembl 对齐取均值(健康基线=4 增殖样本组内均值)
ens_list = order0
vec_mean = np.array([np.mean([genome[g][e][1] if e in genome[g] else 0.0
                              for g, _ in PROLIF]) for e in ens_list])
# 基因集一致性检查
set0 = set(order0)
inconsistent = {g: len(set(genome[g]) - set0) for g, _ in PROLIF
                if (set(genome[g]) - set0)}

# 3) 写基线 CSV(Ensembl ID 列)
csv_path = OUT + "/baseline_healthy_prolif.csv"
with open(csv_path, "w", encoding="utf-8", newline="") as f:
    w = csv.writer(f)
    w.writerow(["healthy_prolif"] + ens_list)
    w.writerow(["healthy_prolif"] + ["%.10g" % v for v in vec_mean])
print("baseline CSV ->", csv_path, "genes=", len(ens_list),
      "extra_genes_per_sample=", inconsistent, flush=True)

# 4) 双映射 -> wire 上传 predict
lines = io.open(csv_path, encoding="utf-8-sig").read().strip().splitlines()
genes = lines[0].split(",")[1:]
X = np.array([[float(x) for x in lines[1].split(",")[1:]]], dtype=np.float64)
fids, agg, st = ocw.map_features(genes, SYM2I, ENS2I)
Xsub = np.stack([X[:, agg[i]].mean(axis=1) for i in fids], axis=1).astype(np.float32)
Xn = ocw.normalize_matrix(Xsub, None, "none")
fnames = ["fid%d" % i for i in fids]
print("mapped fids=%d (ens=%d/sym=%d/unmapped=%d)" %
      (len(fids), st["by_ensembl"], st["by_symbol"], st["unmapped"]), flush=True)

ACTION = [{"type": "drug", "name": "Navitoclax", "dose_uM": 1.0}]
resp = ocw.predict_upload(ACTION, Xn, fids, fnames, KEYS, VOCAB_N,
                          hours=72.0, top_k=1324)
resp_path = OUT + "/predict_healthy_nav.json"
json.dump(resp, open(resp_path, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print("predict ->", resp_path, flush=True)

# 5) 提取 BCL2 家族方向 + 与衰老基线对比
def delta_map(d):
    out = {}
    for k in ("top_upregulated", "top_downregulated"):
        for r in (d.get(k) or []):
            s = r.get("symbol")
            if s:
                out[s] = float(r.get("delta_mean", 0.0))
    return out

dm = delta_map(resp)
watch = ["BCL2L1", "BCL2", "BAX", "BAX/BCL2L1", "MCL1", "BCL2A1"]
healthy_hits = {g: dm.get(g) for g in watch}

# 衰老基线(v2 nav 三发)对比
sen = {}
for tag in ["OIS_3p_veh__nav", "OIS_5p_veh__nav", "DDIS_veh__nav"]:
    p = "D:/zai workspace 1/research_work/results/senolytic/v2/pred_%s.json" % tag
    if os.path.exists(p):
        d2 = delta_map(json.load(open(p, encoding="utf-8")))
        sen[tag] = {g: d2.get(g) for g in watch}

report = {
    "spec": {
        "samples": [g for g, _ in PROLIF],
        "chemistry": "3prime (all)",
        "baseline": "4 proliferating samples, per-cell CP10k->log1p->group mean, Ensembl-ID columns, v2 double-map",
        "extra_genes_per_sample": inconsistent,
        "action": ACTION, "hours": 72.0, "top_k": 1324,
        "note": "只算不判; 药理反转归因定性归主会话",
    },
    "mapping": {"n_fids": len(fids), "by_ensembl": st["by_ensembl"],
                "by_symbol": st["by_symbol"], "unmapped": st["unmapped"]},
    "healthy_BCL2_direction": healthy_hits,
    "senescent_BCL2_direction_v2": sen,
    "n_up": len(resp.get("top_upregulated") or []),
    "n_down": len(resp.get("top_downregulated") or []),
    "summary": resp.get("summary"),
}
json.dump(report, open(OUT + "/healthy_report.json", "w", encoding="utf-8"),
          ensure_ascii=False, indent=1)

print("\n=== BCL2 家族方向(健康基线 navitoclax) ===")
for g, v in healthy_hits.items():
    print("  %-10s %s" % (g, ("%+.5f" % v) if v is not None else "None(不在top1324)"))
print("=== 衰老基线 v2 对照 ===")
for tag, dd in sen.items():
    print(" ", tag, {g: (round(v, 5) if v is not None else None) for g, v in dd.items()})
print("HEALTHY_NAV_DONE", flush=True)
