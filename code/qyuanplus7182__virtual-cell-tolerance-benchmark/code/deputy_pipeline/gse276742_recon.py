# -*- coding: utf-8 -*-
"""E1: GSE276742_final_total_cell.h5ad 侦察(不做分解).

输出: obs 全部列名 + 每个分类列的类别与计数(重点找细胞类型标签列 /
Post-AR vs Post-NR 分组列 / 供者 / 时间点), X 的 dtype 与数值范围线索
(counts vs 已归一), var 信息, 与 5GB final_total.h5ad 的关系推断。
只读 h5ad, 产出 JSON 到 results\。
"""
import json
import os

import anndata as ad
import numpy as np
import pandas as pd

H5AD = "D:/zai workplace 1/downloads/GSE276742/GSE276742_final_total_cell.h5ad"
OUT = "D:/zai workspace 1/research_work/results/gse276742_recon.json"

print("loading:", H5AD, flush=True)
a = ad.read_h5ad(H5AD)
rep = {
    "shape": list(a.shape),
    "obs_columns": list(a.obs.columns),
    "var_columns": list(a.var.columns),
    "n_obs": int(a.n_obs),
    "n_vars": int(a.n_vars),
}

# 分类列的类别与计数(全部列都试, 分类/低基数列完整列出)
cat_report = {}
for col in a.obs.columns:
    s = a.obs[col]
    nunique = int(s.nunique(dropna=False))
    if nunique <= 60 or pd.api.types.is_categorical_dtype(s) or s.dtype == object:
        vc = s.astype(str).value_counts(dropna=False)
        cat_report[col] = {
            "dtype": str(s.dtype),
            "nunique": nunique,
            "counts": {str(k): int(v) for k, v in vc.items()},
        }
    else:
        cat_report[col] = {
            "dtype": str(s.dtype), "nunique": nunique,
            "sample": [str(x) for x in s.dropna().head(5).tolist()],
        }
rep["obs_detail"] = cat_report

# X dtype 与数值范围
X = a.X
rep["X_type"] = type(X).__name__
rep["X_dtype"] = str(getattr(X, "dtype", "unknown"))
rep["X_sparse"] = bool(hasattr(X, "toarray"))
if hasattr(X, "data"):
    d = np.asarray(X.data)
else:
    d = np.asarray(X).ravel()
rep["X_stats"] = {
    "min": float(np.min(d)), "max": float(np.max(d)),
    "mean": float(np.mean(d)), "median": float(np.median(d)),
    "n_negative": int(np.count_nonzero(d < 0)),
    "n_noninteger": int(np.count_nonzero(d != np.floor(d))),
    "n_elements": int(d.size),
    "n_nonzero": int(np.count_nonzero(d != 0)),
}
# 行和分布(判断 counts vs 归一): 抽 1000 行
sub = X[:1000]
rowsum = np.asarray(sub.sum(axis=1)).ravel() if hasattr(sub, "sum") else None
if rowsum is not None:
    rep["X_stats"]["rowsum_min"] = float(np.min(rowsum))
    rep["X_stats"]["rowsum_max"] = float(np.max(rowsum))
    rep["X_stats"]["rowsum_median"] = float(np.median(rowsum))

# layers / uns
rep["layers"] = list(a.layers.keys())
rep["uns_keys"] = list(a.uns.keys())
rep["obsm_keys"] = list(a.obsm.keys())

# 与 5GB 文件的关系(文件大小 + 本文件 shape; 关系为推断, 标注)
rep["relation_note"] = ("final_total_cell.h5ad 380.5MB vs final_total.h5ad 5.0GB(同 series 两文件); "
                        "推测前者为细胞级子集/降采样版本, 后者为全量; 需主会话裁决是否用 5GB 版")

with open(OUT, "w", encoding="utf-8") as f:
    json.dump(rep, f, ensure_ascii=False, indent=1, default=str)

print("E1_RECON_DONE ->", OUT, flush=True)
print("shape:", rep["shape"], flush=True)
print("obs columns:", rep["obs_columns"], flush=True)
print("X:", rep["X_type"], rep["X_dtype"], rep["X_stats"], flush=True)
