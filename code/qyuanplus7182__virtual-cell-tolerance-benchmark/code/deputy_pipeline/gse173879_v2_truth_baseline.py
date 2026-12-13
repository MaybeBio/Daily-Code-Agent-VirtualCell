# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")

"""任务10/12 前置: 从 GSE173879 RAW.tar 重建 Ensembl-ID 基线 + 3 对真值 delta.

- v2 基线 CSV: 基因列改用 features.tsv 第1列(Ensembl ID, 带版本号), 走新版
  oc_wire_upload 双映射(ENS 去版本号→ens 词表)。存 results\senolytic\v2\。
- 真值 delta(3 对): Nav 与 veh 各自 "每细胞 CP10k→log1p→组内均值" pseudobulk,
  delta = Nav − veh (与预测同 log1p-CP10k 空间), 全基因向量存
  results\senolytic\truth_{pair}.json (键=去版本号 Ensembl ID, 值含 symbol+delta)。
- 本地表达覆盖度(不调 API): 旧 CSV(符号列) 与 v2 CSV(ENS列) 各用新模块
  map_features 统计 行数覆盖 + 表达覆盖(已映射列值和/总和)。
只读 RAW, 不读 key, 不调 API。
"""
import csv
import io
import json
import os
import tarfile

import numpy as np
from scipy import io as scio, sparse
import importlib.util

spec = importlib.util.spec_from_file_location("ocw", os.path.join(LOCAL_RUNTIME, "oc_wire_upload.py"))
ocw = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ocw)

RAW = "D:/zai workplace 1/downloads/GSE173879/GSE173879_RAW.tar"
OUT = "D:/zai workspace 1/research_work/results/senolytic"
OUT2 = OUT + "/v2"
os.makedirs(OUT2, exist_ok=True)

SAMPLES = {
    "OIS_3p_veh": ("GSM5282312_OIS_Clone_1.tar.gz", "GSM5282312"),
    "OIS_5p_veh": ("GSM5282314_OIS_Clone_1_5Prime.tar.gz", "GSM5282314"),
    "DDIS_veh": ("GSM5282316_DDIS_Clone_1.tar.gz", "GSM5282316"),
    "OIS_3p_nav": ("GSM5282313_OIS_Nav_Clone_1.tar.gz", "GSM5282313"),
    "OIS_5p_nav": ("GSM5282315_OIS_Nav_Clone_1_5Prime.tar.gz", "GSM5282315"),
    "DDIS_nav": ("GSM5282317_DDIS_Nav_Clone_1.tar.gz", "GSM5282317"),
}
PAIRS = [("OIS_3p", "OIS_3p_nav", "OIS_3p_veh"),
         ("OIS_5p", "OIS_5p_nav", "OIS_5p_veh"),
         ("DDIS", "DDIS_nav", "DDIS_veh")]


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
    cs = np.asarray(mat.sum(axis=1)).ravel()
    cs[cs == 0] = 1
    cp = sparse.diags(1e4 / cs).dot(mat).tocsr()
    cp.data = np.log1p(cp.data)
    return np.asarray(cp.mean(axis=0)).ravel()


genome = {}
with tarfile.open(RAW, "r") as tar:
    for label, (member, gsm) in SAMPLES.items():
        ens, sym, mat = read_sample(tar, member)
        vec = pseudobulk(mat)
        genome[label] = (ens, sym, vec)
        print("%s: cells=%d genes=%d" % (label, mat.shape[0], mat.shape[1]), flush=True)

# v2 基线 CSV(Ensembl ID 列)
for label in ["OIS_3p_veh", "OIS_5p_veh", "DDIS_veh"]:
    ens, sym, vec = genome[label]
    path = OUT2 + "/baseline_%s.csv" % label
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow([label] + ens)
        w.writerow([label] + ["%.10g" % v for v in vec])
    print("v2 CSV ->", path, flush=True)

# 真值 delta(3 对)
for name, nav, veh in PAIRS:
    ens, sym, vn = genome[nav]
    _, _, vv = genome[veh]
    delta = vn - vv
    d = {}
    for i, e in enumerate(ens):
        k = e.split(".")[0]
        d[k] = {"symbol": sym[i], "delta": round(float(delta[i]), 6),
                "ensembl": k}
    path = OUT + "/truth_%s.json" % name
    json.dump({"pair": name, "nav": nav, "veh": veh, "space": "log1p-CP10k",
               "direction": "Nav - veh", "n_genes": len(d), "genes": d},
              open(path, "w", encoding="utf-8"), ensure_ascii=False)
    print("truth ->", path, "genes=", len(d), flush=True)

# 本地覆盖度统计(新旧两版), 不调 API
sym2i, ens2i, vN = ocw.load_vocab_full()
cov = {}
for label in ["OIS_3p_veh", "OIS_5p_veh", "DDIS_veh"]:
    cov[label] = {}
    for ver, path in [("old_symbol", OUT + "/baseline_%s.csv" % label),
                      ("v2_ensembl", OUT2 + "/baseline_%s.csv" % label)]:
        lines = io.open(path, encoding="utf-8-sig").read().strip().splitlines()
        genes = lines[0].split(",")[1:]
        vals = np.array([float(x) for x in lines[1].split(",")[1:]], dtype=np.float64)
        fids, agg, st = ocw.map_features(genes, sym2i, ens2i)
        mapped_cols = [c for cols in agg.values() for c in cols]
        total = float(vals.sum())
        covered = float(vals[mapped_cols].sum())
        cov[label][ver] = {"n_input": st["n_input"], "mapped_cols": len(mapped_cols),
                           "n_fids": len(fids), "by_ensembl": st["by_ensembl"],
                           "by_symbol": st["by_symbol"], "unmapped": st["unmapped"],
                           "row_coverage_pct": round(len(mapped_cols)/len(genes)*100, 2),
                           "expr_coverage_pct": round(covered/max(total,1e-9)*100, 2)}
        print("%s %-11s: fids=%d byENS=%d bySYM=%d unmapped=%d rowcov=%.1f%% exprcov=%.1f%%" %
              (label, ver, len(fids), st["by_ensembl"], st["by_symbol"],
               st["unmapped"], cov[label][ver]["row_coverage_pct"],
               cov[label][ver]["expr_coverage_pct"]), flush=True)
json.dump(cov, open(OUT2 + "/coverage_stats.json", "w", encoding="utf-8"),
          ensure_ascii=False, indent=1)
print("V2_BASELINE_TRUTH_DONE", flush=True)
