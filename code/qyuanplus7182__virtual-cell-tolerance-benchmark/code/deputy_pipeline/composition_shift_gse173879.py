# -*- coding: utf-8 -*-
"""任务F: 组成位移假设直接检验(GSE173879, 无API).

对每对 veh/nav 样本逐细胞打三程序分(每细胞 CP10k->log1p 后取基因集基因的表达均值):
  ECM     = COL1A1/FN1/SPARC/LOX/THBS1
  线粒体   = 全部 MT- 基因(37)的均分
  凋亡引信 = BAX/BIK/PMAIP1(NOXA)/BBC3(PUMA)
比较两群分布: 均值/中位数/分位数(p10/25/50/75/90)/占比位移
  - 高表达细胞占比: 以 veh 群 p75 为阈值, 报 veh/nav 各自 >阈值 的比例
  - ECM-high 细胞(>veh p75)在 nav 群是否显著减少 → 组成位移证据
统计: Mann-Whitney U (veh vs nav), 报 p 与效应方向。脚本只算不判, 结论主会话下。
产物写 results\senolytic\composition_shift.json。
"""
import io
import json
import tarfile

import numpy as np
from scipy import io as scio, sparse
from scipy import stats

RAW = "D:/zai workplace 1/downloads/GSE173879/GSE173879_RAW.tar"
OUT = "D:/zai workspace 1/research_work/results/senolytic/composition_shift.json"

PAIRS = [("OIS_3p", "GSM5282312_OIS_Clone_1.tar.gz", "GSM5282313_OIS_Nav_Clone_1.tar.gz"),
         ("OIS_5p", "GSM5282314_OIS_Clone_1_5Prime.tar.gz", "GSM5282315_OIS_Nav_Clone_1_5Prime.tar.gz"),
         ("DDIS",   "GSM5282316_DDIS_Clone_1.tar.gz", "GSM5282317_DDIS_Nav_Clone_1.tar.gz")]
ECM = ["COL1A1", "FN1", "SPARC", "LOX", "THBS1"]
APO = ["BAX", "BIK", "PMAIP1", "BBC3"]  # NOXA=PMAIP1, PUMA=BBC3


def read_sample(tar, member):
    inner = tar.extractfile(member).read()
    with tarfile.open(fileobj=io.BytesIO(inner), mode="r:gz") as it:
        gm = next(m for m in it.getmembers() if m.name.endswith("genes.tsv"))
        mm = next(m for m in it.getmembers() if m.name.endswith("matrix.mtx"))
        rows = [ln.rstrip("\n").split("\t") for ln in
                io.TextIOWrapper(it.extractfile(gm), encoding="utf-8")]
        sym = [r[1] for r in rows]
        mat = scio.mmread(io.BytesIO(it.extractfile(mm).read())).tocsr().astype(np.float64)
    return sym, mat.T.tocsr()  # cells x genes


def program_scores(sym, mat):
    idx = {g: i for i, g in enumerate(sym)}
    mt_idx = [i for i, g in enumerate(sym) if g.startswith("MT-")]
    sets = {"ECM": [idx[g] for g in ECM if g in idx],
            "Mito": mt_idx,
            "Apoptosis": [idx[g] for g in APO if g in idx]}
    cs = np.asarray(mat.sum(axis=1)).ravel()
    cs[cs == 0] = 1
    cp = sparse.diags(1e4 / cs).dot(mat).tocsr()
    cp.data = np.log1p(cp.data)
    out = {}
    for name, cols in sets.items():
        if not cols:
            continue
        sub = cp[:, cols]
        # 每细胞该程序基因集的表达均值(仅对表达的基因求均值更稳健, 但保留全基因均值口径)
        out[name] = np.asarray(sub.mean(axis=1)).ravel()
    out["_set_sizes"] = {k: len(v) for k, v in sets.items()}
    return out


res = {"spec": {"program_sets": {"ECM": ECM, "Mito": "all MT- genes (37)",
                                 "Apoptosis": APO + ["NOXA=PMAIP1", "PUMA=BBC3"]},
                "score": "per-cell mean of log1p(CP10k) over program genes",
                "high_fraction_threshold": "veh group p75; fraction of cells > threshold in each group",
                "test": "Mann-Whitney U (veh vs nav)",
                "note": "只算不判: 组成位移结论由主会话下"},
       "pairs": {}}

with tarfile.open(RAW, "r") as tar:
    for name, veh_m, nav_m in PAIRS:
        print("\n=== %s ===" % name, flush=True)
        sv, mv = read_sample(tar, veh_m)
        sn, mn = read_sample(tar, nav_m)
        pv, pn = program_scores(sv, mv), program_scores(sn, mn)
        pair = {"veh_member": veh_m, "nav_member": nav_m,
                "n_veh_cells": int(mv.shape[0]), "n_nav_cells": int(mn.shape[0]),
                "set_sizes": pv["_set_sizes"], "programs": {}}
        for prog in ["ECM", "Mito", "Apoptosis"]:
            a, b = pv[prog], pn[prog]
            thr = float(np.percentile(a, 75))
            frac_a = float(np.mean(a > thr))
            frac_b = float(np.mean(b > thr))
            u = stats.mannwhitneyu(a, b, alternative="two-sided")
            rec = {"veh_mean": round(float(a.mean()), 4),
                   "nav_mean": round(float(b.mean()), 4),
                   "delta_mean_nav_minus_veh": round(float(b.mean() - a.mean()), 4),
                   "veh_median": round(float(np.median(a)), 4),
                   "nav_median": round(float(np.median(b)), 4),
                   "veh_pct": {p: round(float(np.percentile(a, p)), 4)
                               for p in [10, 25, 50, 75, 90]},
                   "nav_pct": {p: round(float(np.percentile(b, p)), 4)
                               for p in [10, 25, 50, 75, 90]},
                   "veh_p75_threshold": round(thr, 4),
                   "frac_above_p75_veh": round(frac_a, 4),
                   "frac_above_p75_nav": round(frac_b, 4),
                   "frac_shift_nav_minus_veh": round(frac_b - frac_a, 4),
                   "mannwhitney_p": float(u.pvalue),
                   "direction": "nav_higher" if b.mean() > a.mean() else "veh_higher"}
            pair["programs"][prog] = rec
            print("  %-10s veh=%.3f nav=%.3f Δ=%+.3f  frac>p75 veh=%.3f nav=%.3f Δ=%+.3f  p=%.2g" %
                  (prog, rec["veh_mean"], rec["nav_mean"],
                   rec["delta_mean_nav_minus_veh"], frac_a, frac_b,
                   rec["frac_shift_nav_minus_veh"], u.pvalue), flush=True)
        res["pairs"][name] = pair

json.dump(res, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print("\nCOMPOSITION_SHIFT_DONE ->", OUT, flush=True)
