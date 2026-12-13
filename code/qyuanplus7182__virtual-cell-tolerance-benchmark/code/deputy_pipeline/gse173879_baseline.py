# -*- coding: utf-8 -*-
"""A3 补完 + A 基线构造: 从 GSE173879 RAW.tar 读 6 个样本(3 veh + 3 Nav)矩阵.

- 数值形态五件套(min/max/中位数/负值个数/是否整数) + 平台类型
- 基线 CSV: 每样本按 "每细胞 CP10k -> log1p -> 组内均值" 造单行
  (与官方 --pseudobulk 同序; 运行时 --normalize none)
- 组名: OIS_3p_veh(GSM5282312) / OIS_5p_veh(GSM5282314) / DDIS_veh(GSM5282316)
  Nav 配对(仅备真值对拍, 不入基线 CSV): 2313/2315/2317
只读 RAW, 产物写 results\senolytic\。不调 API, 不读 key。
"""
import csv
import io
import json
import os
import tarfile

import numpy as np
from scipy import io as scio

RAW = "D:/zai workplace 1/downloads/GSE173879/GSE173879_RAW.tar"
OUT = "D:/zai workspace 1/research_work/results/senolytic"
os.makedirs(OUT, exist_ok=True)

SAMPLES = {
    "OIS_3p_veh": ("GSM5282312_OIS_Clone_1.tar.gz", "GSM5282312"),
    "OIS_5p_veh": ("GSM5282314_OIS_Clone_1_5Prime.tar.gz", "GSM5282314"),
    "DDIS_veh":   ("GSM5282316_DDIS_Clone_1.tar.gz", "GSM5282316"),
    "OIS_3p_nav": ("GSM5282313_OIS_Nav_Clone_1.tar.gz", "GSM5282313"),
    "OIS_5p_nav": ("GSM5282315_OIS_Nav_Clone_1_5Prime.tar.gz", "GSM5282315"),
    "DDIS_nav":   ("GSM5282317_DDIS_Nav_Clone_1.tar.gz", "GSM5282317"),
}


def read_sample(tar, member_name):
    """从外层 RAW.tar 的 member(内层 tar.gz) 读 (genes, cell x gene counts)."""
    inner_bytes = tar.extractfile(member_name).read()
    with tarfile.open(fileobj=io.BytesIO(inner_bytes), mode="r:gz") as it:
        mtx_member = next(m for m in it.getmembers() if m.name.endswith("matrix.mtx"))
        gene_member = next(m for m in it.getmembers() if m.name.endswith("genes.tsv"))
        genes = [ln.rstrip("\n").split("\t")[1] for ln in
                 io.TextIOWrapper(it.extractfile(gene_member), encoding="utf-8")]
        mat = scio.mmread(io.BytesIO(it.extractfile(mtx_member).read())).tocsr().astype(np.float64)
    return genes, mat.T.tocsr()  # cells x genes


def five_number(a):
    arr = np.asarray(a)
    return {
        "min": float(np.min(arr)),
        "max": float(np.max(arr)),
        "median": float(np.median(arr)),
        "n_negative": int(np.count_nonzero(arr < 0)),
        "all_integer": bool(np.all(np.equal(arr, np.floor(arr)))),
        "n_elements": int(arr.size),
    }


report = {}
genome = {}
with tarfile.open(RAW, "r") as tar:
    for label, (member, gsm) in SAMPLES.items():
        print("=== %s (%s) ===" % (label, gsm), flush=True)
        genes, mat = read_sample(tar, member)
        print("  shape(cells x genes) =", mat.shape, flush=True)
        # 五件套: 从原始 counts 非零元素 + 全矩阵
        rep = five_number(mat.data)
        rep["shape_cells"] = int(mat.shape[0])
        rep["shape_genes"] = int(mat.shape[1])
        rep["platform"] = "GPL20301 / 10x 3prime v2 (5prime samples use VDJ chemistry)"
        report[label] = rep
        print("  five_number:", rep, flush=True)

        # 每细胞 CP10k -> log1p -> 组内均值
        cell_sums = np.asarray(mat.sum(axis=1)).ravel()
        cell_sums[cell_sums == 0] = 1
        # 用 CSR 按行缩放: mat.multiply(1e4/cell_sums)
        scale = sparse_diag = None
        from scipy import sparse
        cp10k = sparse.diags(1e4 / cell_sums).dot(mat).tocsr()
        cp10k.data = np.log1p(cp10k.data)
        mean_vec = np.asarray(cp10k.mean(axis=0)).ravel()
        genome[label] = (genes, mean_vec)

json.dump(report, open(OUT + "/GSE173879_five_number.json", "w", encoding="utf-8"),
          ensure_ascii=False, indent=1)

# 基线 CSV: 首列组名, 其余基因符号列
for label in ["OIS_3p_veh", "OIS_5p_veh", "DDIS_veh"]:
    genes, vec = genome[label]
    path = OUT + "/baseline_%s.csv" % label
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow([label] + genes)
        w.writerow([label] + ["%.10g" % v for v in vec])
    print("CSV ->", path, "genes=", len(genes), flush=True)

print("BASELINE_DONE out=%s" % OUT)
