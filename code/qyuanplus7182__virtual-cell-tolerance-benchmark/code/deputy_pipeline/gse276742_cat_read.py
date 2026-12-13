# -*- coding: utf-8 -*-
"""E1: 正确读取 5GB h5ad 的 anndata 分类列(codes+categories)的实际计数.

只侦察, 不分解。重点: 细胞类型标签(celltype/celltype_0/celltype_1/assignment)
与分组列(Group/group/status/Donor/Timepoint/Sample/Pair)。
"""
import json

import h5py
import numpy as np

P = "D:/zai workplace 1/downloads/GSE276742/GSE276742_final_total.h5ad"
OUT = "D:/zai workspace 1/research_work/results/GSE276742_cat_counts.json"

CAT_COLS = ["celltype", "celltype_0", "celltype_0_org", "celltype_1",
            "assignment", "group", "Group", "status", "Donor", "Timepoint",
            "Sample", "Pair", "leiden", "phase", "_scvi_labels"]


def s(x):
    return x.decode("utf-8", "replace") if isinstance(x, bytes) else str(x)


res = {}
with h5py.File(P, "r") as f:
    n = len(f["X"]["indptr"][:]) - 1
    for col in CAT_COLS:
        o = f["obs"][col]
        if not isinstance(o, h5py.Group):
            continue
        codes = o["codes"][:]
        cats = [s(x) for x in o["categories"][:]]
        vals, cnt = np.unique(codes, return_counts=True)
        entries = []
        for c, k in zip(vals, cnt):
            ci = int(c)
            label = cats[ci] if 0 <= ci < len(cats) else "<?>"
            entries.append({"code": ci, "label": label, "n": int(k)})
        entries.sort(key=lambda e: -e["n"])
        res[col] = {"n_categories": len(cats), "categories": cats,
                    "counts": entries}
        print("=== %s (%d cats) ===" % (col, len(cats)), flush=True)
        for e in entries[:20]:
            print("   %-28s n=%d" % (e["label"][:28], e["n"]), flush=True)

json.dump(res, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print("CAT_READ_DONE ->", OUT, flush=True)
