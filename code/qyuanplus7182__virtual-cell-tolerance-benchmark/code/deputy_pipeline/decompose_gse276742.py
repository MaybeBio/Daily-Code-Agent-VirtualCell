# -*- coding: utf-8 -*-
"""E2: GSE276742 两水平组成vs表达分解(照 decompose_gse224445.py 同款公式).

裁决 E2 语义:
  排斥轴 = PostOP-BPR vs PostOP-Non (组内同时间点)
  次轴   = Non 组内 PreOP−PostOP (移植手术+免疫抑制足迹轴)
  类型   = celltype_1(23类含Treg) 为主, celltype_0(9类) 复核稳健性
  表达   = layers['logcounts'] (已验证 = X, log1p-CP10k 同族)

分解(每基因):
  comp = Σ_t (f_A,t − f_B,t) × (mu_A,t + mu_B,t)/2   # 组成项
  expr = Σ_t f_pool,t × (mu_A,t − mu_B,t)             # 表达项
  f = 供者内类型占比; mu = (供者,类型)均值表达再按组取均值; MIN_C=30
输出: decomposition_postop.json / decomposition_prepost.json + 控制台每类型 n 表。
只算不判, 不设阈值/显著性结论。
"""
import json

import h5py
import numpy as np

P = "D:/zai workplace 1/downloads/GSE276742/GSE276742_final_total.h5ad"
OUT = "D:/zai workspace 1/research_work/results"
MIN_C = 30


def s(x):
    return x.decode("utf-8", "replace") if isinstance(x, bytes) else str(x)


def cat_col(f, name):
    g = f["obs"][name]
    codes = np.asarray(g["codes"][:], dtype=np.int64)
    cats = [s(x) for x in g["categories"][:]]
    return np.array([cats[c] if 0 <= c < len(cats) else "<?>" for c in codes])


# ── 1. 一次性读 logcounts CSR + 分组标签 ──
with h5py.File(P, "r") as f:
    Xg = f["layers"]["logcounts"]
    indptr = np.asarray(Xg["indptr"][:], dtype=np.int64)
    indices = np.asarray(Xg["indices"][:], dtype=np.int32)
    data = np.asarray(Xg["data"][:], dtype=np.float32)
    n_gene = f["var"]["gene_ids"].shape[0]
    gene_ids = [s(x) for x in f["var"]["gene_ids"][:]]
    try:
        gene_sym = [s(x) for x in f["var"]["_index"][:]]
    except Exception:
        gene_sym = gene_ids
    group = cat_col(f, "group")       # PreOP-BPR/PostOP-Non/PostOP-BPR/PreOP-Non
    donor = cat_col(f, "Donor")
    c1 = cat_col(f, "celltype_1")
    c0 = cat_col(f, "celltype_0")

n_cell = len(indptr) - 1
print("cells=%d genes=%d nnz=%d" % (n_cell, n_gene, len(data)), flush=True)
print("X/logcounts 尺度: data min=%.3f max=%.3f median=%.3f (log1p-CP10k 同族)" %
      (data.min(), data.max(), np.median(data)), flush=True)

# 构建 CSR 行→(row_ptr) 便于按细胞取; 用 scipy sparse
from scipy import sparse
X = sparse.csr_matrix((data, indices, indptr), shape=(n_cell, n_gene))


def decompose(gA, gB, type_labels, tag):
    """gA/gB = group 字符串; 返回分解结果 dict."""
    A_cells = np.where(group == gA)[0]
    B_cells = np.where(group == gB)[0]
    types = sorted(set(type_labels))
    # (donor,type)->sum, cnt; donor->type->n
    dsum, dcnt = {}, {}
    dtot = {}
    for idx in np.concatenate([A_cells, B_cells]):
        grp = "A" if group[idx] == gA else "B"
        d, t = donor[idx], type_labels[idx]
        dtot.setdefault((grp, d), {}).setdefault(t, 0)
        dtot[(grp, d)][t] += 1
        k = (grp, d, t)
        if k not in dsum:
            dsum[k] = np.zeros(n_gene, dtype=np.float64)
            dcnt[k] = 0
        dsum[k] += np.asarray(X[idx].todense()).ravel()
        dcnt[k] += 1

    # 供者内 fraction
    frac = {}
    for (grp, d), tc in dtot.items():
        tot = sum(tc.values())
        for t, n in tc.items():
            frac[(grp, d, t)] = n / tot
    # 组均值 fraction + (供者,类型)均值表达
    donors_A = sorted({d for (grp, d) in dtot if grp == "A"})
    donors_B = sorted({d for (grp, d) in dtot if grp == "B"})
    ff, mu = {}, {}
    for t in types:
        for grp, donors in [("A", donors_A), ("B", donors_B)]:
            fs = [frac[(grp, d, t)] for d in donors if (grp, d, t) in frac]
            vs = [dsum[(grp, d, t)] / dcnt[(grp, d, t)]
                  for d in donors if (grp, d, t) in dsum and dcnt[(grp, d, t)] >= MIN_C]
            if fs and vs:
                ff[(grp, t)] = float(np.mean(fs))
                mu[(grp, t)] = np.mean(vs, axis=0)

    comp = np.zeros(n_gene, dtype=np.float64)
    expr = np.zeros(n_gene, dtype=np.float64)
    both = [t for t in types if ("A", t) in mu and ("B", t) in mu]
    for t in both:
        f_pool = (ff[("A", t)] + ff[("B", t)]) / 2
        comp += (ff[("A", t)] - ff[("B", t)]) * (mu[("A", t)] + mu[("B", t)]) / 2
        expr += f_pool * (mu[("A", t)] - mu[("B", t)])

    # 每类型 n 表(供者级明细 + 组计)
    n_table = {}
    for t in types:
        n_table[t] = {"A_n": int(np.sum((group == gA) & (type_labels == t))),
                      "B_n": int(np.sum((group == gB) & (type_labels == t))),
                      "in_both_donors": ("A", t) in mu and ("B", t) in mu}

    v_c, v_e = float(np.var(comp)), float(np.var(expr))
    share = v_c / (v_c + v_e) * 100 if (v_c + v_e) > 0 else None
    # TOP 列表
    gi = {g: i for i, g in enumerate(gene_sym)}
    top_comp = sorted([(gene_sym[i], round(float(comp[i]), 4), round(float(expr[i]), 4))
                       for i in range(n_gene)], key=lambda x: -abs(x[1]))[:20]
    top_expr = sorted([(gene_sym[i], round(float(expr[i]), 4), round(float(comp[i]), 4))
                       for i in range(n_gene)], key=lambda x: -abs(x[1]))[:20]
    print("\n=== %s: %s vs %s ===" % (tag, gA, gB), flush=True)
    print("  A_cells=%d B_cells=%d donors_A=%d donors_B=%d types_both=%d" %
          (len(A_cells), len(B_cells), len(donors_A), len(donors_B), len(both)), flush=True)
    print("  方差占比: comp=%.4f expr=%.4f comp_pct=%s" %
          (v_c, v_e, round(share, 1) if share is not None else None), flush=True)
    print("  top组成驱动:", [(g, c, e) for g, c, e in top_comp[:8]], flush=True)
    print("  top表达驱动:", [(g, e, c) for g, e, c in top_expr[:8]], flush=True)

    return {"axis": tag, "group_A": gA, "group_B": gB,
            "n_cells_A": int(len(A_cells)), "n_cells_B": int(len(B_cells)),
            "n_donors_A": len(donors_A), "n_donors_B": len(donors_B),
            "types_used": both, "type_n_table": n_table,
            "variance_share": {"composition": round(v_c, 4),
                               "expression": round(v_e, 4),
                               "composition_pct": round(share, 1) if share is not None else None},
            "composition": {g: round(float(comp[i]), 4) for g, i in gi.items()},
            "expression": {g: round(float(expr[i]), 4) for g, i in gi.items()},
            "top_composition": top_comp, "top_expression": top_expr}


def run_type_level(type_labels, label):
    post = decompose("PostOP-BPR", "PostOP-Non", type_labels,
                     "postop_BPR_vs_Non__" + label)
    pre = decompose("PreOP-Non", "PostOP-Non", type_labels,
                    "Non_preOP_minus_postOP__" + label)
    json.dump(post, open(OUT + "/decomposition_postop.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    json.dump(pre, open(OUT + "/decomposition_prepost.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    # 每类型 n 表打印全
    print("\n--- 每细胞类型 n (%s) 排斥轴 ---" % label, flush=True)
    for t, v in post["type_n_table"].items():
        print("  %-24s A=%5d B=%5d both=%s" %
              (t, v["A_n"], v["B_n"], v["in_both_donors"]), flush=True)


print("\n########## 主: celltype_1 (23类含Treg) ##########", flush=True)
run_type_level(c1, "celltype_1")
print("\n########## 复核: celltype_0 (9类) ##########", flush=True)
# 复核结果另存, 不覆盖主文件
res_c0_post = decompose("PostOP-BPR", "PostOP-Non", c0, "postop__celltype_0_check")
res_c0_pre = decompose("PreOP-Non", "PostOP-Non", c0, "prepost__celltype_0_check")
json.dump({"postop": res_c0_post, "prepost": res_c0_pre},
          open(OUT + "/decomposition_celltype0_check.json", "w", encoding="utf-8"),
          ensure_ascii=False, indent=1)
print("\nDECOMPOSE_GSE276742_DONE", flush=True)
