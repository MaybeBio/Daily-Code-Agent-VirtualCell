# -*- coding: utf-8 -*-
"""E1 第②路: 5GB final_total.h5ad 侦察(只读, 不分解).

对象 = GSE276742_final_total.h5ad (5,387,235,866 B, superblock EOF 自洽, h5py 可开)。
提取: obs 全部列名 + 每个分类列的类别与计数(重点细胞类型/分组/供者/时间点),
X dtype/稀疏结构/数值范围线索, layers/obsm/uns 概览, var 基因数。
只侦察, 不做组成分解。产物写 results\GSE276742_recon_v2.json。
"""
import json

import h5py
import numpy as np

P = "D:/zai workplace 1/downloads/GSE276742/GSE276742_final_total.h5ad"
OUT = "D:/zai workspace 1/research_work/results/GSE276742_recon_v2.json"

rep = {"file": P, "n_cells": None, "n_genes": None}


def cat_counts(ds):
    """读 h5ad 字符串列 → 唯一值计数(h5py 字符串或分区字符串)."""
    try:
        arr = ds[:]
    except Exception as e:
        return {"error": str(e)[:120]}
    flat = []
    for x in np.asarray(arr).ravel():
        if isinstance(x, bytes):
            flat.append(x.decode("utf-8", "replace"))
        else:
            flat.append(str(x))
    vals, cnt = np.unique(flat, return_counts=True)
    order = np.argsort(-cnt)
    top = [{"value": str(vals[i]), "n": int(cnt[i])} for i in order[:30]]
    return {"n_unique": int(len(vals)), "top": top}


with h5py.File(P, "r") as f:
    # X 稀疏结构
    X = f["X"]
    indptr = X["indptr"][:]
    rep["n_cells"] = int(len(indptr) - 1)
    rep["X"] = {"format": "CSR", "data_dtype": str(X["data"].dtype),
                "indices_dtype": str(X["indices"].dtype),
                "indptr_dtype": str(X["indptr"].dtype),
                "nnz": int(X["data"].shape[0])}
    d = X["data"][:200000]
    rep["X"]["data_sample_min"] = float(np.min(d))
    rep["X"]["data_sample_max"] = float(np.max(d))
    rep["X"]["data_sample_median"] = float(np.median(d))
    # var 基因数
    v = f["var"]
    gid = v["gene_ids"] if "gene_ids" in v else v["_index"]
    rep["n_genes"] = int(gid.shape[0])
    rep["var_keys"] = list(v.keys())
    # layers / obsm
    rep["layers"] = {k: {"shape": tuple(f["layers"][k].shape),
                         "dtype": str(f["layers"][k].dtype)}
                     if isinstance(f["layers"][k], h5py.Dataset)
                     else {"group": True, "keys": list(f["layers"][k].keys())}
                     for k in f["layers"].keys()}
    rep["obsm"] = {k: tuple(f["obsm"][k].shape) for k in f["obsm"].keys()}
    # obs 全部列
    obs = f["obs"]
    rep["obs_all_columns"] = list(obs.keys())
    cat = {}
    for k in obs.keys():
        obj = obs[k]
        if isinstance(obj, h5py.Dataset) and obj.shape[0] == rep["n_cells"]:
            cat[k] = cat_counts(obj)
    rep["obs_category_counts"] = cat
    # uns 顶层键
    rep["uns_keys"] = list(f["uns"].keys()) if isinstance(f["uns"], h5py.Group) else "dataset"

json.dump(rep, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1,
          default=str)
print("RECON_V2_DONE ->", OUT, flush=True)
print("cells=", rep["n_cells"], "genes=", rep["n_genes"], "nnz=", rep["X"]["nnz"], flush=True)
for k in ["celltype", "celltype_0", "celltype_1", "assignment", "Group", "group",
          "status", "Donor", "Timepoint", "Sample", "Pair"]:
    if k in rep["obs_category_counts"]:
        c = rep["obs_category_counts"][k]
        print("  %-12s n_unique=%s top=%s" % (k, c.get("n_unique"),
              [(t["value"], t["n"]) for t in c.get("top", [])[:8]]), flush=True)
